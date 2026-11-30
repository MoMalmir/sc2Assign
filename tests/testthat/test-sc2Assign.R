# Small synthetic Seurat object: 3 cell types x 30 cells, plus 6 cells with no marker counts.
make_toy <- function() {
  set.seed(1)
  types <- rep(c("A", "B", "C"), each = 30)
  markers <- list(A = c("a1", "a2"), B = c("b1", "b2"), C = c("c1", "c2"))
  genes <- c(unlist(markers), paste0("g", 1:20))
  n <- length(types) + 6
  counts <- matrix(rpois(length(genes) * n, 1), nrow = length(genes),
                   dimnames = list(genes, paste0("cell", seq_len(n))))
  counts[unlist(markers), ] <- 0
  for (t in c("A", "B", "C")) counts[markers[[t]], which(types == t)] <- rpois(2 * 30, 5)
  obj <- suppressWarnings(SeuratObject::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE)))
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  # Known layout: each type sits at its own corner of the embedding; zero-marker cells 91-92 sit
  # with type A and 93-96 with type B
  centre <- rbind(A = c(0, 0), B = c(10, 0), C = c(0, 10))
  pos <- c(types, "A", "A", "B", "B", "B", "B")
  emb <- centre[pos, ] + matrix(rnorm(2 * n, sd = 0.5), ncol = 2)
  dimnames(emb) <- list(colnames(obj), c("PC_1", "PC_2"))
  obj[["pca"]] <- SeuratObject::CreateDimReducObject(embeddings = emb, key = "PC_", assay = "RNA")
  colnames(emb) <- c("tSNE_1", "tSNE_2")
  obj[["tsne"]] <- SeuratObject::CreateDimReducObject(embeddings = emb, key = "tSNE_", assay = "RNA")
  # 6-nearest-neighbour graph (including self) in the embedding
  d <- as.matrix(stats::dist(emb))
  nn <- t(apply(d, 1, function(r) as.numeric(rank(r, ties.method = "first") <= 6)))
  dimnames(nn) <- list(colnames(obj), colnames(obj))
  obj[["RNA_nn"]] <- SeuratObject::as.Graph(Matrix::Matrix(nn, sparse = TRUE))
  list(obj = obj, markers = markers,
       counts = SeuratObject::LayerData(obj, layer = "counts"),
       norm = SeuratObject::LayerData(obj, layer = "data"))
}

test_that("default mode keeps zero-marker cells and returns them", {
  toy <- make_toy()
  res <- sc2Assign(toy$counts, toy$norm, toy$markers, toy$obj)
  expect_named(res, c("WAffinity", "sc2Assign", "zero_marker_cells"))
  expect_setequal(res$zero_marker_cells, paste0("cell", 91:96))
  expect_true(all(res$WAffinity[91:96] == "unknown"))
})

test_that("knn mode labels zero-marker cells from their neighbours", {
  toy <- make_toy()
  res <- sc2Assign(toy$counts, toy$norm, toy$markers, toy$obj, zero_marker = "knn")
  expect_equal(unname(res$sc2Assign[91:92]), c("A", "A"))
  expect_equal(unname(res$sc2Assign[93:96]), rep("B", 4))
})

test_that("knn mode only changes zero-marker cells when there are none", {
  toy <- make_toy()
  keep <- setdiff(colnames(toy$obj), paste0("cell", 91:96))
  obj <- subset(toy$obj, cells = keep)
  a <- sc2Assign(toy$counts[, keep], toy$norm[, keep], toy$markers, obj)
  b <- sc2Assign(toy$counts[, keep], toy$norm[, keep], toy$markers, obj, zero_marker = "knn")
  expect_identical(a$sc2Assign, b$sc2Assign)
})

test_that("neighbour vote breaks ties by distance", {
  labels <- c(NA, "X", "Y", "X", "Y")
  graph <- Matrix::sparseMatrix(i = rep(1, 4), j = 2:5, x = 1, dims = c(5, 5))
  emb <- cbind(c(0, 1, 5, 1, 5), 0)   # X neighbours are closer than Y neighbours
  expect_equal(sc2Assign:::.vote_neighbors(labels, c(TRUE, FALSE, FALSE, FALSE, FALSE), graph, emb, 3), "X")
})

test_that("top-two ranking matches order() including ties", {
  m <- matrix(c(1, 1, 0,  0, 2, 2,  3, 1, 2,  0, 0, 0), nrow = 3, dimnames = list(c("A", "B", "C"), NULL))
  top <- sc2Assign:::.top_two(m)
  ref <- apply(m, 2, function(x) rownames(m)[order(x, decreasing = TRUE)[1:2]])
  expect_equal(top$first, ref[1, ]); expect_equal(top$second, ref[2, ])
})

test_that("informative errors", {
  toy <- make_toy()
  expect_error(sc2Assign(toy$counts, toy$norm, toy$markers, toy$obj, percentile = 2), "percentile")
  expect_error(sc2Assign(toy$counts, toy$norm, toy$markers, toy$obj, reduction = "umap"), "umap")
  expect_error(sc2Assign(toy$counts, toy$norm, toy$markers, toy$obj, zero_marker = "knn", nn_graph = "none_nn"),
               "FindNeighbors")
})

test_that("knn mode changes only zero-marker cells", {
  toy <- make_toy()
  a <- sc2Assign(toy$counts, toy$norm, toy$markers, toy$obj)
  b <- sc2Assign(toy$counts, toy$norm, toy$markers, toy$obj, zero_marker = "knn")
  other <- !names(a$sc2Assign) %in% a$zero_marker_cells
  expect_identical(a$sc2Assign[other], b$sc2Assign[other])
})
