#' ---
#' title: sc2Assign package
#' @author M. Malmir, Y. Chen, Y. Jin
#' @seealso See iScience 2024 paper.
#' @name sc2Assign_package
# Load necessary libraries
#' @importFrom stats cor quantile
#' @importFrom Seurat Embeddings
#' @importFrom Matrix Matrix
NULL  # This is necessary to document package-level imports

#' WAffinity_Score Function
#'
#' This function calculates the WAffinity score for each cell based on marker gene expression.
#'
#' @param count.matrix A sparse matrix of gene expression counts (rows = genes, columns = cells).
#' @param count.matrix.markers A sparse matrix of gene expression counts for marker genes.
#' @param weight A numeric vector representing weights for each marker gene.
#'
#' @return A numeric vector of WAffinity scores for each cell.
#' @export
#' @name WAffinity_Score
WAffinity_Score <- function(count.matrix, count.matrix.markers, weight) {
  weight <- unname(weight)
  numGenes <- nrow(count.matrix.markers)
  if (numGenes == 0) {
    stop("WAffinity_Score: No genes found in count.matrix.markers.")
  }
  
  count.matrix.genes.weighted <- count.matrix.markers * weight
  wa_score <- Matrix::colSums(count.matrix.genes.weighted)
  cpmi <- Matrix::colSums(count.matrix)
  wa_score <- log10((wa_score * 1e6) / (cpmi * numGenes) + 1)
  return(wa_score)
}

#' WAffinity_Weight Function
#'
#' This function calculates the WAffinity weights using the Pearson correlation coefficient between marker genes.
#'
#' @param norm.matrix.markers A normalized sparse matrix of marker genes' expression data.
#' @param gene.markers A vector of marker genes.
#'
#' @return A numeric vector of gene scores (weights) for the marker genes.
#' @export
#' @name WAffinity_Weight
WAffinity_Weight <- function(norm.matrix.markers, gene.markers) {
  if (nrow(norm.matrix.markers) == 0) {
    stop("WAffinity_Weight: norm.matrix.markers is empty (no matching genes).")
  }
  if (nrow(norm.matrix.markers) == 1) {
    return(1)
  }
  
  
  # convert sparse to dense for correlation if needed
  if (inherits(norm.matrix.markers, "dgCMatrix")) {
    norm.matrix.markers <- as.matrix(norm.matrix.markers)
  }
  
  correlation_matrix <- cor(t(norm.matrix.markers))
  diag(correlation_matrix) <- 1
  gene_scores <- rowSums(correlation_matrix, na.rm = TRUE) /
    max(rowSums(correlation_matrix, na.rm = TRUE))
  gene_scores[gene_scores < 0] <- 0
  return(gene_scores)
}

#' SC_WAffinity Function
#'
#' This function computes the WAffinity scores for all cell types based on marker gene expression and weighted scores.
#'
#' @param count.matrix A sparse matrix containing gene expression counts (rows = genes, columns = cells).
#' @param norm.matrix A sparse matrix of normalized gene expression values for the same genes and cells.
#' @param marker.genes A list of marker genes for each cell type.
#'
#' @return A list containing WAffinity score table, predictions, and the gene weights used for each cell type.
#' @export
#' @name SC_WAffinity
SC_WAffinity <- function(count.matrix, norm.matrix, marker.genes) {
  wa_score_table <- matrix(nrow = length(marker.genes), ncol = ncol(count.matrix))
  colnames(wa_score_table) <- colnames(count.matrix)
  rownames(wa_score_table) <- names(marker.genes)
  
  weight_list <- vector("list", length(marker.genes))
  names(weight_list) <- names(marker.genes)
  
  for (i in seq_along(marker.genes)) {
    gene.markers <- marker.genes[[i]]
    gene.markers <- gene.markers[gene.markers %in% rownames(count.matrix)]
    
    
    if (length(gene.markers) == 0) {
      next
    }
    
    count.matrix.markers <- count.matrix[gene.markers, , drop = FALSE]
    norm.matrix.markers <- norm.matrix[gene.markers, , drop = FALSE]
    
    if (length(gene.markers) <= 1) {
      weight <- 1
    } else {
      weight <- WAffinity_Weight(norm.matrix.markers, gene.markers)
    }
    
    weight_list[[i]] <- weight
    wa_score_table[i, ] <- WAffinity_Score(count.matrix, count.matrix.markers, weight)
  }
  
  WAffinity_predict <- rownames(wa_score_table)[apply(wa_score_table, 2, which.max)]
  WAffinity_predict <- ifelse(apply(wa_score_table, 2, max) > 0, WAffinity_predict, "unknown")
  
  return(list(score = wa_score_table, predict = WAffinity_predict, weight = weight_list))
}


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

# Highest and second-highest score per cell (columns of a cell-type x cell matrix).
# Ties go to the cell type listed first, as with order(decreasing = TRUE).
.top_two <- function(score) {
  ranked <- t(score)
  ranked[is.na(ranked)] <- -Inf
  first <- max.col(ranked, ties.method = "first")
  ranked[cbind(seq_len(nrow(ranked)), first)] <- -Inf
  second <- max.col(ranked, ties.method = "first")
  cell <- seq_len(ncol(score))
  list(first  = rownames(score)[first],
       second = rownames(score)[second],
       diff   = score[cbind(first, cell)] - score[cbind(second, cell)])
}

# Dimensions used for neighbour distances: explicit `nn_dims`, else the dims of
# the FindNeighbors() call on `nn_reduction`, else all dimensions.
.nn_dims <- function(scData, nn_reduction, nn_dims) {
  n_avail <- ncol(Embeddings(scData, reduction = nn_reduction))
  if (is.null(nn_dims)) {
    cmds <- grep(paste0("^FindNeighbors\\..+\\.", nn_reduction, "$"), names(scData@commands), value = TRUE)
    if (length(cmds)) nn_dims <- scData@commands[[cmds[length(cmds)]]]@params$dims
  }
  if (is.null(nn_dims)) nn_dims <- seq_len(n_avail)
  nn_dims[nn_dims <= n_avail]
}

# Label each target cell with the majority label of its neighbours in `graph`.
# Ties are broken by the smallest mean distance (in `emb`) to the tied neighbours.
# Neighbours that are unlabelled (NA) or "unknown" do not vote; targets with no
# voting neighbour are retried for up to `n_iter` rounds, then left "unknown".
.vote_neighbors <- function(labels, targets, graph, emb, n_iter) {
  nb <- as.data.frame(Matrix::summary(graph))
  nb <- nb[targets[nb$i] & nb$i != nb$j & nb$x > 0, c("i", "j")]
  dist <- sqrt(rowSums((emb[nb$i, , drop = FALSE] - emb[nb$j, , drop = FALSE])^2))

  for (iter in seq_len(n_iter)) {
    lab_j <- labels[nb$j]
    use <- is.na(labels[nb$i]) & !is.na(lab_j) & lab_j != "unknown"
    if (!any(use)) break
    i <- nb$i[use]; lab <- lab_j[use]
    grp <- match(paste(i, lab, sep = "\r"), unique(paste(i, lab, sep = "\r")))
    first <- match(seq_len(max(grp)), grp)
    votes <- data.frame(i = i[first], label = lab[first], n = tabulate(grp),
                        mean_dist = as.vector(rowsum(dist[use], grp, reorder = TRUE)) / tabulate(grp),
                        stringsAsFactors = FALSE)
    votes <- votes[order(votes$i, -votes$n, votes$mean_dist, votes$label), ]
    winner <- votes[!duplicated(votes$i), ]
    labels[winner$i] <- winner$label
  }
  out <- labels[targets]
  out[is.na(out)] <- "unknown"
  out
}

.check_sc2Assign_inputs <- function(WAffinity_tabel, scData, percentile, reduction,
                                    zero_marker, nn_graph, nn_reduction, n_iter) {
  if (!inherits(scData, "Seurat")) stop("`scData` must be a Seurat object.")
  if (!is.numeric(percentile) || length(percentile) != 1 || percentile < 0 || percentile > 1)
    stop("`percentile` must be a single number between 0 and 1.")
  if (nrow(WAffinity_tabel) < 2) stop("At least two cell types are needed.")
  if (!all(colnames(WAffinity_tabel) %in% rownames(scData@meta.data)))
    stop("All cells in the WAffinity table must be present in `scData`.")
  if (!"WAffinity" %in% colnames(scData@meta.data))
    stop("`scData` must contain a 'WAffinity' metadata column (see SC_WAffinity()).")
  if (!reduction %in% names(scData@reductions))
    stop(sprintf("Reduction '%s' not found in `scData`.", reduction))
  if (zero_marker == "knn") {
    if (!nn_graph %in% names(scData@graphs))
      stop(sprintf("Graph '%s' not found in `scData@graphs`. Run Seurat::FindNeighbors() first, or use zero_marker = 'none'.", nn_graph))
    if (!nn_reduction %in% names(scData@reductions))
      stop(sprintf("Reduction '%s' (nn_reduction) not found in `scData`.", nn_reduction))
    if (!is.numeric(n_iter) || length(n_iter) != 1 || n_iter < 1) stop("`n_iter` must be a positive integer.")
  }
  invisible(TRUE)
}

#' SC_sc2Assign Function
#'
#' This function refines the WAffinity predictions by reassigning cells using the difference between the top two cell type scores.
#' Cells whose score gap falls in the lowest \code{percentile} are reassigned to whichever of their two
#' highest-scoring cell types has the nearer centroid (computed from the remaining cells) in \code{reduction}.
#'
#' @param WAffinity_tabel A matrix of WAffinity scores for all cells (cell types x cells).
#' @param scData A Seurat object containing cell data, a \code{WAffinity} metadata column and dimensionality reduction results.
#' @param percentile The percentile threshold used for identifying uncertain cell assignments.
#' @param reduction A string specifying the dimensionality reduction method (e.g., 'tsne', 'pca').
#' @param zero_marker How to handle zero-marker cells, i.e. cells with no counts for any marker gene, whose
#'   WAffinity scores are all zero. \code{"none"} (default) keeps the original behaviour. \code{"knn"} labels each
#'   zero-marker cell by the majority label of its nearest neighbours in \code{nn_graph}; see Details.
#' @param nn_graph Name of the k-nearest-neighbour graph in \code{scData@graphs} (from \code{Seurat::FindNeighbors()}).
#'   Used only when \code{zero_marker = "knn"}. Default \code{"RNA_nn"}.
#' @param nn_reduction Reduction used to measure neighbour distances for breaking ties. Default \code{"pca"}.
#' @param nn_dims Dimensions of \code{nn_reduction} used for distances. If \code{NULL} (default), the dimensions
#'   of the \code{FindNeighbors()} call on \code{nn_reduction} are used, or all dimensions if none is recorded.
#' @param n_iter Maximum number of voting rounds for zero-marker cells whose neighbours are all zero-marker cells. Default 3.
#'
#' @details
#' Zero-marker cells have a score gap of zero, so they always fall below the percentile threshold. With
#' \code{zero_marker = "none"} they are reassigned like other low-confidence cells, between the first two cell
#' types in \code{marker.genes}. With \code{zero_marker = "knn"} the threshold and centroids are unchanged and
#' only zero-marker cells are handled differently: after the low-confidence cells are reassigned, each zero-marker cell takes the most frequent label
#' among its neighbours in \code{nn_graph} (zero-marker and "unknown" neighbours do not vote). Ties are broken by
#' the smallest mean distance to the tied neighbours in \code{nn_reduction}. Cells with no voting neighbour after
#' \code{n_iter} rounds remain "unknown".
#'
#' @return A list containing:
#' \describe{
#'   \item{misclassified_cells}{Low-confidence cells reassigned using the reduction.}
#'   \item{reassigned_types}{Named vector of new cell types for all reassigned cells (including zero-marker cells when \code{zero_marker = "knn"}).}
#'   \item{zero_marker_cells}{Cells with no counts for any marker gene.}
#' }
#' @export
#' @name SC_sc2Assign
SC_sc2Assign <- function(WAffinity_tabel, scData, percentile, reduction = 'tsne',
                         zero_marker = c("none", "knn"), nn_graph = "RNA_nn",
                         nn_reduction = "pca", nn_dims = NULL, n_iter = 3) {
  zero_marker <- match.arg(zero_marker)
  .check_sc2Assign_inputs(WAffinity_tabel, scData, percentile, reduction,
                          zero_marker, nn_graph, nn_reduction, n_iter)

  score <- as.matrix(WAffinity_tabel)
  cells <- colnames(score)
  waffinity <- as.character(scData@meta.data[cells, "WAffinity"])

  # Confidence = gap between the two highest WAffinity scores
  top <- .top_two(score)
  zero <- colSums(score > 0, na.rm = TRUE) == 0
  valid <- !is.na(top$diff)
  threshold <- quantile(top$diff[valid], percentile)
  low <- valid & top$diff <= threshold & (zero_marker == "none" | !zero)
  misclassified_cells <- cells[low]

  if (length(misclassified_cells) == 0 && !(zero_marker == "knn" && any(zero))) {
    stop("No misclassified cells found based on the given percentile threshold.")
  }

  new_types <- waffinity[low]
  if (any(low)) {
    # Centroids of the confident cells for each WAffinity cell type
    coords <- Embeddings(scData, reduction = reduction)[cells, 1:2, drop = FALSE]
    confident <- !low & (zero_marker == "none" | !zero)
    types <- unique(waffinity[confident])
    grp <- match(waffinity[confident], types)
    centroids <- vapply(1:2, function(k) as.vector(tapply(coords[confident, k], grp, mean)), numeric(length(types)))
    centroids <- matrix(centroids, ncol = 2, dimnames = list(types, NULL))

    # Low-confidence cells move to the nearer of their two top-scoring types
    type1 <- top$first[low]; type2 <- top$second[low]
    known <- type1 %in% types & type2 %in% types
    x <- coords[low, , drop = FALSE][known, , drop = FALSE]
    dist1 <- sqrt(rowSums((x - centroids[type1[known], , drop = FALSE])^2))
    dist2 <- sqrt(rowSums((x - centroids[type2[known], , drop = FALSE])^2))
    new_types[known] <- ifelse(dist1 < dist2, type1[known], type2[known])
  }
  reassigned_types <- stats::setNames(new_types, misclassified_cells)

  # Zero-marker cells: majority label of their nearest neighbours
  if (zero_marker == "knn" && any(zero)) {
    labels <- waffinity
    labels[low] <- new_types
    labels[zero] <- NA
    graph <- scData@graphs[[nn_graph]][cells, cells]
    emb <- Embeddings(scData, reduction = nn_reduction)[cells, .nn_dims(scData, nn_reduction, nn_dims), drop = FALSE]
    zero_types <- .vote_neighbors(labels, zero, graph, emb, n_iter)
    reassigned_types <- c(reassigned_types, stats::setNames(zero_types, cells[zero]))
  }

  return(list(misclassified_cells = misclassified_cells, reassigned_types = reassigned_types,
              zero_marker_cells = cells[zero]))
}

#' sc2Assign Function
#'
#' This function performs cell type assignment using WAffinity and sc2Assign methods.
#'
#' @param count.matrix A sparse matrix containing gene expression counts where rows represent genes and columns represent cells.
#' @param norm.matrix A sparse matrix containing normalized gene expression data for the same genes and cells.
#' @param marker.genes A list where each element is a vector of marker genes corresponding to a particular cell type.
#' @param scData A Seurat object containing cell metadata and dimensional reduction results.
#' @param percentile A numeric value specifying the threshold percentile for sc2Assign (default is 0.25).
#' @param reduction A string indicating the dimensionality reduction method to use (default is 'tsne').
#' @inheritParams SC_sc2Assign
#'
#' @return A list containing:
#' \describe{
#'   \item{WAffinity}{A vector of WAffinity-based cell type predictions.}
#'   \item{sc2Assign}{A vector of cell type predictions refined by the sc2Assign method.}
#'   \item{zero_marker_cells}{Cells with no counts for any marker gene.}
#' }
#' @export
#'
#' @examples
#' \dontrun{
#' # Original behaviour
#' res <- sc2Assign(count.matrix, norm.matrix, marker.genes, scData)
#'
#' # Label zero-marker cells from their nearest neighbours (needs Seurat::FindNeighbors())
#' res <- sc2Assign(count.matrix, norm.matrix, marker.genes, scData, zero_marker = "knn")
#' }
#' @name sc2Assign
sc2Assign <- function(count.matrix, norm.matrix, marker.genes, scData, percentile = 0.25, reduction = 'tsne',
                      zero_marker = c("none", "knn"), nn_graph = "RNA_nn", nn_reduction = "pca",
                      nn_dims = NULL, n_iter = 3) {
  zero_marker <- match.arg(zero_marker)

  # Ensure all marker genes are included in the count matrix
  geneNames <- rownames(count.matrix)
  marker.genes <- lapply(marker.genes, FUN = function(x) {x[x %in% geneNames]})

  # WAffinity computation
  WAffinity_Score_result <- SC_WAffinity(count.matrix, norm.matrix, marker.genes)
  WAffinity_tabel <- WAffinity_Score_result[["score"]]

  # Assign WAffinity prediction to Seurat object
  scData$WAffinity <- WAffinity_Score_result$predict

  # sc2Assign prediction
  sc2Assign_results <- SC_sc2Assign(WAffinity_tabel, scData, percentile, reduction,
                                    zero_marker = zero_marker, nn_graph = nn_graph,
                                    nn_reduction = nn_reduction, nn_dims = nn_dims, n_iter = n_iter)
  reassigned_types <- sc2Assign_results$reassigned_types

  # Update the reassigned cell types in Seurat object
  scData$sc2Assign <- scData$WAffinity
  idx <- match(names(reassigned_types), rownames(scData@meta.data))
  scData@meta.data$sc2Assign[idx] <- unname(reassigned_types)

  # Return both WAffinity and sc2Assign predictions
  return(list(WAffinity = scData$WAffinity, sc2Assign = scData$sc2Assign,
              zero_marker_cells = sc2Assign_results$zero_marker_cells))
}
