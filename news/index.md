# Changelog

## MarchR 1.0.1

### New features

- [`import_fragments_10x()`](https://greenleaflab.github.io/MarchR/reference/import_fragments_10x.md)
  writes 10x fragment files to BPCells’ on-disk format inside the
  project and adds each one as its own dataset, importing files in
  parallel (`threads`).

### Behavior changes

- Stored tile matrices do not contain tile names (about 145 MB per hg38
  dataset) and rebuild on reload.
- Stored gene score matrices are halved to 32-bit floats. Scores differ
  from earlier versions by less than 1e-7 relative.
- [`qc_fragments()`](https://greenleaflab.github.io/MarchR/reference/qc_fragments.md)
  on a project QCs every dataset with fragments by default, and accepts
  several `dataset_name`s.
- Deduplicate
  [`IterativeLSI()`](https://greenleaflab.github.io/MarchR/reference/IterativeLSI.md)
  storage of `fitted_params$feature_means`.

### Performance

- [`qc_fragments()`](https://greenleaflab.github.io/MarchR/reference/qc_fragments.md),
  [`add_tile_matrix()`](https://greenleaflab.github.io/MarchR/reference/add_tile_matrix.md)
  and
  [`add_gene_score_matrix()`](https://greenleaflab.github.io/MarchR/reference/add_gene_score_matrix.md)
  gain `threads`, processing datasets in parallel with one forked worker
  per dataset.
  [`qc_fragments()`](https://greenleaflab.github.io/MarchR/reference/qc_fragments.md)
  defaults to
  [`get_threads()`](https://greenleaflab.github.io/MarchR/reference/get_threads.md);
  the matrix functions default to `1`. Memory grows with `threads`.
- [`add_gene_score_matrix()`](https://greenleaflab.github.io/MarchR/reference/add_gene_score_matrix.md)
  reimplements
  [`BPCells::gene_score_archr()`](https://bnprks.github.io/BPCells/reference/gene_scores.html),
  building the gene weights once per call and sharing them across
  datasets. Scores are unchanged.
- [`add_matrix()`](https://greenleaflab.github.io/MarchR/reference/add_matrix.md)
  checks cell alignment only for the dataset being added.
- [`save_project()`](https://greenleaflab.github.io/MarchR/reference/save_project.md)
  copies unmodified stored matrices and fragments file by file instead
  of re-encoding them.
- [`align_cells()`](https://greenleaflab.github.io/MarchR/reference/align_cells.md)
  leaves pre-aligned fragments for direct
  [`save_project()`](https://greenleaflab.github.io/MarchR/reference/save_project.md)
  copy.

### Documentation

- New Performance Benchmarks article comparing MarchR and ArchR on an
  817,000-cell atlas.
- `DESCRIPTION` lists the documentation site and issue tracker (`URL`,
  `BugReports`).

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
