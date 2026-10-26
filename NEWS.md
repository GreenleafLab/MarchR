# MarchR 0.3.0

## New features

* Reworked progress logging across modules, with per-step and total elapsed times. set `options(MarchR.verbose = TRUE)` to enable `verbose` logging in session globally.
* `write_sce2g_inputs()` exports project data for the scE2G enhancer-gene linkage pipeline.
* `add_background_peaks()` reimplements betterChromVAR on BPCells streaming, with chunked on-disk output to cap memory.
* `get_tutorial_data()` downloads the hematopoiesis tutorial fragment files.
* New tutorials: scE2G, ChromBPNet pseudobulk export, and multiome (work in progress).

## Performance

* `TileMatrix` is stored column-major by default, speeding up IterativeLSI.
* Per-assay feature totals are stored and reused by doublet scoring and IterativeLSI, and are updated when cells are removed.

## Behavior changes

* UMAP uses `uwot::umap2()` and accepts `batch`; requires uwot >= 0.2.5.
* An assay must use one storage order across datasets; `add_matrix()` errors otherwise.
* `get_values()` returns a single assay.
* Default doublet simulation trials are now `5 * max(floor(n_cells / n_doublets), 1)`.
* `project()`, `project_bulk_atac()`, `add_module_score()`, and `add_gene_integration_matrix()`
  run their BPCells matrix passes single-threaded by default.

## Bug fixes

* Gene tracks merge exons within the plotting window and warn when a gene has no exon annotations.
* `add_marker_features()` bias matching now searches `k` neighbors (capped at the background pool size); previously it used the KNN method's own default (10 for `knn_hnsw()`).
