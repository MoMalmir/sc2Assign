# sc2Assign v0.2.0
**sc2Assign** is a novel algorithm designed for robust and accurate cell type assignment in single-cell RNA sequencing (scRNA-seq) data. By leveraging weighted affinity scores and cell-cell distance metrics, sc2Assign enhances the identification of known and rare cell types in heterogeneous scRNA-seq datasets. This approach integrates non-marker gene expression data to refine cell type assignment, overcoming the limitations of traditional clustering and marker-gene-based methods.

![](Images/sc2Assign_blockdiagram.png)

This is the official Github repository of the sc2Assign package presented in the Article 

# What's new in v0.2.0
- **Optional handling of zero-marker cells** (`zero_marker = 'knn'`). Cells with no counts for any marker gene can now be labelled from their nearest neighbours instead of being treated as low-confidence cells. This helps most on large, shallowly sequenced datasets.
- **Faster reassignment.** The reassignment step is vectorised. Results with the default settings are identical to v0.1.0 and run 2-35x faster (about 3 s instead of 94 s on 66,000 cells).
- **New output** `zero_marker_cells`, input checks with clear error messages, and unit tests.

See [NEWS.md](NEWS.md) for the full list of changes.

# Installation
For installing our package you first need to install devtoools following the steps below: 
```
install.packages("devtools")
library(devtools)
```
Next you can use the command below to install sc2Assign: 
```
devtools::install_github("momalmir/sc2Assign")
library(sc2Assign)
```

# Data input
You need to provide the algorithm with a sparse count matrix, a sparse normalized matrix, the marker gene set and a Seurat object with a dimensionality reduction (and, for `zero_marker = 'knn'`, the neighbour graph from `FindNeighbors()`).

# Output
The predicted cell type of each cell from WAffinity and from sc2Assign, plus the names of the zero-marker cells.

# Usage
```
# Default settings (same results as v0.1.0)
pred_results <- sc2Assign(count.matrix, norm.matrix, marker.genes, scData, percentile = 0.25, reduction = 'tsne')

# Large or shallow datasets: label zero-marker cells from their nearest neighbours
# (needs the neighbour graph from Seurat::FindNeighbors())
pred_results <- sc2Assign(count.matrix, norm.matrix, marker.genes, scData,
                          percentile = 0.40, reduction = 'tsne', zero_marker = 'knn')
```

*in which*

- **count.matrix:** A sparse matrix containing raw gene expression counts. The rows represent genes, and the columns represent individual cells.

- **norm.matrix:**  A sparse matrix of normalized gene expression values, with the same dimensions as the count.matrix.

- **marker.genes:** A list where each element is a vector of marker genes associated with specific cell types. Each entry in the list corresponds to a particular cell type, and the marker genes are used to identify and assign cells to their respective types based on their expression profiles.

- **scData:** A Seurat object that contains cell metadata, including expression data and dimensionality reduction results (e.g., tSNE, UMAP or PCA). This object is used for storing additional information such as cell-type predictions and performing tasks like cell reassignment based on WAffinity and sc2Assign scores.

- **percentile (default = 0.25):** A numeric value between 0 and 1 that sets which cell assignments count as uncertain. For each cell, sc2Assign takes the gap between its two highest WAffinity scores; cells whose gap is in the lowest `percentile` of all cells are reassigned. The default of 0.25 reassigns the 25% least confident cells. This is an optional, dataset-dependent parameter that users can tune. In our analyses we used 0.25 for hPBMCs, hPancreas and mBrain, 0.20 for mLung, and 0.40 for the large Zheng 68K PBMC dataset (with `zero_marker = 'knn'`).

- **reduction (default = 'tsne'):**  A string specifying the dimensionality reduction method to use when reassigning uncertain cells. Options can include 'tsne', 'umap', 'pca', or other methods available in the Seurat object.

- **zero_marker (default = 'none'):** How to handle *zero-marker cells*, i.e. cells with no counts for any marker gene, so all their WAffinity scores are zero. These are common in shallow datasets (28% of cells in Zheng 68K). With `'none'` the original behaviour is kept: they are treated as low-confidence cells, and since all their scores tie, their two candidate types are simply the first two in `marker.genes`. With `'knn'`, only zero-marker cells are handled differently: each one is assigned the majority label of its nearest neighbours in the k-nearest-neighbour graph built by `Seurat::FindNeighbors()` (by default 20 neighbours in PCA space). Zero-marker and "unknown" neighbours do not vote, and ties are broken by the smallest mean distance to the tied neighbours.

- **nn_graph (default = 'RNA_nn'):** Name of the neighbour graph in `scData@graphs` used when `zero_marker = 'knn'`.

- **nn_reduction (default = 'pca'), nn_dims (default = NULL):** Reduction and dimensions used to measure neighbour distances for tie-breaking. If `nn_dims` is `NULL`, the dimensions used in `FindNeighbors()` are used.

- **n_iter (default = 3):** Maximum number of voting rounds for zero-marker cells whose neighbours are also zero-marker cells.

The returned list contains `WAffinity`, `sc2Assign` and `zero_marker_cells` (the names of cells with no marker counts).

# Tutorial
A comprehensive tutorial explaining how to use the **sc2Assign** function for cell type assignment is provided in the **Tutorial** directory of this package. The tutorial includes detailed instructions, example code, and step-by-step guidance to help you understand and apply the **sc2Assign** method to your own datasets.

To access the tutorial, navigate to the **Tutorial** folder in the package directory, or click [here](https://figshare.com/account/articles/27208077?file=58550638) to view the tutorial files.

# Authors
- **Mostafa Malmir** - malmir.edumail@gmail.com
- **Yufang Jin** - yufang.jin@utsa.edu
- **Yidong Chen** - ChenY8@uthscsa.edu

# Cite sc2Assign
