# sc2Assign v0.2.0
**sc2Assign** is a novel algorithm designed for robust and accurate cell type assignment in single-cell RNA sequencing (scRNA-seq) data. By leveraging weighted affinity scores and cell-cell distance metrics, sc2Assign enhances the identification of known and rare cell types in heterogeneous scRNA-seq datasets. This approach integrates non-marker gene expression data to refine cell type assignment, overcoming the limitations of traditional clustering and marker-gene-based methods.

![](Images/sc2Assign_blockdiagram.png)

This is the official Github repository of the sc2Assign package presented in the Article 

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
You need to provide the algorithm with sparse count matrix, sparse nomalized matrix and the gene marker set

# Output files
The ouput files are sc2Assign and WAffinity prediicted cell type for each single cell

# Usage
```
pred_results <- sc2Assign(count.matrix, norm.matrix, marker.genes, scData, percentile = 0.25, reduction = 'tsne')

# Optional: label zero-marker cells from their nearest neighbours
pred_results <- sc2Assign(count.matrix, norm.matrix, marker.genes, scData, zero_marker = 'knn')
```

*in which*

- **count.matrix:** A sparse matrix containing raw gene expression counts. The rows represent genes, and the columns represent individual cells.

- **norm.matrix:**  A sparse matrix of normalized gene expression values, with the same dimensions as the count.matrix.

- **marker.genes:** A list where each element is a vector of marker genes associated with specific cell types. Each entry in the list corresponds to a particular cell type, and the marker genes are used to identify and assign cells to their respective types based on their expression profiles.

- **scData:** A Seurat object that contains cell metadata, including expression data and dimensionality reduction results (e.g., tSNE, UMAP or PCA). This object is used for storing additional information such as cell-type predictions and performing tasks like cell reassignment based on WAffinity and sc2Assign scores.

- **percentile (default = 0.25):** A numeric value between 0 and 1 that specifies the threshold for identifying uncertain cell assignments. Cells with WAffinity scores that fall below this percentile are considered less confident and are subject to reassignment using the sc2Assign method. The default value of 0.25 means that the lowest 25% of cells (in terms of confidence) will be considered for reassignment.

- **reduction (default = 'tsne'):**  A string specifying the dimensionality reduction method to use when reassigning uncertain cells. Options can include 'tsne', 'umap', 'pca', or other methods available in the Seurat object.

- **zero_marker (default = 'none'):** How to handle *zero-marker cells*, i.e. cells with no counts for any marker gene (all WAffinity scores are zero). These are common in shallow datasets. With `'none'` the original behaviour is kept. With `'knn'`, only zero-marker cells are handled differently: each one is assigned the majority label of its nearest neighbours in the k-nearest-neighbour graph built by `Seurat::FindNeighbors()`. Ties are broken by the smallest mean distance to the tied neighbours.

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
