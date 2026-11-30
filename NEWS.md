# sc2Assign 0.2.0

* New `zero_marker` option in `sc2Assign()` and `SC_sc2Assign()`. With
  `zero_marker = "knn"`, cells with no counts for any marker gene are labelled by
  the majority label of their nearest neighbours in the `FindNeighbors()` graph
  (ties broken by the smallest mean distance in PCA space). The default
  (`"none"`) keeps the original behaviour.
* New arguments `nn_graph`, `nn_reduction`, `nn_dims` and `n_iter` to control
  the neighbour step.
* `sc2Assign()` now also returns `zero_marker_cells`.
* The reassignment step is vectorised (no per-cell `sapply()` or `for` loop).
  Results are identical to 0.1.0 and run much faster on large datasets.
* Input checks with informative error messages.
* `SC_sc2Assign()` now has its own help page.

# sc2Assign 0.1.0

* Initial release.
