# MarchR (development version)

## Bug fixes

* `add_motif_annotations()`, `add_peak_annotations()`, `custom_enrichment()` and `add_peak_gc()` no longer include the base before each peak.
* Peak types: minus-strand promoters are no longer mirrored, and peaks in exons are labelled Exonic when an `"exons"` annotation exists.
* `IterativeLSI()` works with `cluster_graph_seurat()`.

## Behavior changes

* `add_group_coverages()` builds missing replicates as ArchR does (leftovers topped up to `min_cells`) instead of halving the group.
* `add_reproducible_peak_set()` docs note where the default MACS settings differ from ArchR's (`-q`, genome size).
* `set_threads()` defaults to 1 thread and caps at session cores.

# MarchR 1.0.1

## New features

* `import_fragments_10x()` writes 10x fragment files to BPCells' on-disk format inside the project and adds each one as its own dataset, importing files in parallel (`threads`).

## Behavior changes

* Stored tile matrices do not contain tile names (about 145 MB per hg38 dataset) and rebuild on reload.
* Stored gene score matrices are halved to 32-bit floats. Scores differ from earlier versions by less than 1e-7 relative.
* `qc_fragments()` on a project QCs every dataset with fragments by default, and accepts several `dataset_name`s.
* Deduplicate `IterativeLSI()` storage of `fitted_params$feature_means`.

## Performance

* `qc_fragments()`, `add_tile_matrix()` and `add_gene_score_matrix()` gain `threads`, processing datasets in parallel with one forked worker per dataset. `qc_fragments()` defaults to `get_threads()`; the matrix functions default to `1`. Memory grows with `threads`.
* `add_gene_score_matrix()` reimplements `BPCells::gene_score_archr()`, building the gene weights once per call and sharing them across datasets. Scores are unchanged.
* `add_matrix()` checks cell alignment only for the dataset being added.
* `save_project()` copies unmodified stored matrices and fragments file by file instead of re-encoding them.
* `align_cells()` leaves pre-aligned fragments for direct `save_project()` copy.

## Documentation

* New Performance Benchmarks article comparing MarchR and ArchR on an 817,000-cell atlas.
* `DESCRIPTION` lists the documentation site and issue tracker (`URL`, `BugReports`).

# MarchR 1.0.0 (Initial Beta Release)

## New features

* `save_project(copy = FALSE)` saves a lightweight checkpoint that points at stored data instead of copying it. Cell or feature subsets, fragment operations and lazy tile matrices are saved as recipes, and `load_project()` reports when it loads one.
* `add_tile_matrix(materialize = FALSE)` Keeps tile matrix lazy. Reads recomputed from fragments.
* Printing a project marks assays that are computed when read (lazy).

## Behavior changes

* `add_gene_score_matrix()` stores gene scores under the project directory instead of reading a temporary file.
* `save_project(copy = FALSE)` keeps the project's working directory, never deletes data when saving over a checkpoint, and still copies data stored in R's temporary directory, including UMAP models and linkage matrices.
* `load_project()` rejects changed dimensions or reordered or renamed matrix rows, matrix columns, fragment cells, and chromosomes in newly saved checkpoints.
* `add_tile_matrix()` errors on arguments it does not use instead of ignoring them.
* Export only documented functions. Internal helpers such as the `assert_*()` checks, test fixtures, and Rcpp wrappers are no longer exported.
* The hematopoiesis and multiome tutorials keep the project under `cache_dir` instead of R's temporary directory.
* `plot_embedding()` and `plot_doublet_scores()` gain `legend_labels = "value"`, which labels the continuous color bar in data units instead of quantiles.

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
