# Changelog

## MarchR 1.0.0 (Initial Beta Release)

### New features

- `save_project(copy = FALSE)` saves a lightweight checkpoint that
  points at stored data instead of copying it. Cell or feature subsets,
  fragment operations and lazy tile matrices are saved as recipes, and
  [`load_project()`](https://greenleaflab.github.io/MarchR/reference/load_project.md)
  reports when it loads one.
- `add_tile_matrix(materialize = FALSE)` Keeps tile matrix lazy. Reads
  recomputed from fragments.
- Printing a project marks assays that are computed when read (lazy).

### Behavior changes

- [`add_gene_score_matrix()`](https://greenleaflab.github.io/MarchR/reference/add_gene_score_matrix.md)
  stores gene scores under the project directory instead of reading a
  temporary file.
- `save_project(copy = FALSE)` keeps the project’s working directory,
  never deletes data when saving over a checkpoint, and still copies
  data stored in R’s temporary directory, including UMAP models and
  linkage matrices.
- [`load_project()`](https://greenleaflab.github.io/MarchR/reference/load_project.md)
  rejects changed dimensions or reordered or renamed matrix rows, matrix
  columns, fragment cells, and chromosomes in newly saved checkpoints.
- [`add_tile_matrix()`](https://greenleaflab.github.io/MarchR/reference/add_tile_matrix.md)
  errors on arguments it does not use instead of ignoring them.
- Export only documented functions. Internal helpers such as the
  `assert_*()` checks, test fixtures, and Rcpp wrappers are no longer
  exported.
- The hematopoiesis and multiome tutorials keep the project under
  `cache_dir` instead of R’s temporary directory.
- [`plot_embedding()`](https://greenleaflab.github.io/MarchR/reference/plot_embedding.md)
  and
  [`plot_doublet_scores()`](https://greenleaflab.github.io/MarchR/reference/plot_doublet_scores.md)
  gain `legend_labels = "value"`, which labels the continuous color bar
  in data units instead of quantiles.

## MarchR 0.3.0

### New features

- Reworked progress logging across modules, with per-step and total
  elapsed times. set `options(MarchR.verbose = TRUE)` to enable
  `verbose` logging in session globally.
- [`write_sce2g_inputs()`](https://greenleaflab.github.io/MarchR/reference/write_sce2g_inputs.md)
  exports project data for the scE2G enhancer-gene linkage pipeline.
- [`add_background_peaks()`](https://greenleaflab.github.io/MarchR/reference/add_background_peaks.md)
  reimplements betterChromVAR on BPCells streaming, with chunked on-disk
  output to cap memory.
- [`get_tutorial_data()`](https://greenleaflab.github.io/MarchR/reference/get_tutorial_data.md)
  downloads the hematopoiesis tutorial fragment files.
- New tutorials: scE2G, ChromBPNet pseudobulk export, and multiome (work
  in progress).

### Performance

- `TileMatrix` is stored column-major by default, speeding up
  IterativeLSI.
- Per-assay feature totals are stored and reused by doublet scoring and
  IterativeLSI, and are updated when cells are removed.

### Behavior changes

- UMAP uses
  [`uwot::umap2()`](https://jlmelville.github.io/uwot/reference/umap2.html)
  and accepts `batch`; requires uwot \>= 0.2.5.
- An assay must use one storage order across datasets;
  [`add_matrix()`](https://greenleaflab.github.io/MarchR/reference/add_matrix.md)
  errors otherwise.
- [`get_values()`](https://greenleaflab.github.io/MarchR/reference/get_values.md)
  returns a single assay.
- Default doublet simulation trials are now
  `5 * max(floor(n_cells / n_doublets), 1)`.
- [`project()`](https://greenleaflab.github.io/MarchR/reference/DimReduction.md),
  [`project_bulk_atac()`](https://greenleaflab.github.io/MarchR/reference/project_bulk_atac.md),
  [`add_module_score()`](https://greenleaflab.github.io/MarchR/reference/add_module_score.md),
  and
  [`add_gene_integration_matrix()`](https://greenleaflab.github.io/MarchR/reference/add_gene_integration_matrix.md)
  run their BPCells matrix passes single-threaded by default.

### Bug fixes

- Gene tracks merge exons within the plotting window and warn when a
  gene has no exon annotations.
- [`add_marker_features()`](https://greenleaflab.github.io/MarchR/reference/add_marker_features.md)
  bias matching now searches `k` neighbors (capped at the background
  pool size); previously it used the KNN method’s own default (10 for
  [`knn_hnsw()`](https://bnprks.github.io/BPCells/reference/knn.html)).
