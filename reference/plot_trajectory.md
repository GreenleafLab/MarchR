# Plot a trajectory on an embedding

Plot a trajectory on an embedding

## Usage

``` r
plot_trajectory(
  proj,
  trajectory = "trajectory",
  embedding = "UMAP",
  color_by = "cell_metadata",
  col_name = trajectory,
  log2_norm = NULL,
  impute_weights = NULL,
  continuous_set = "horizonExtra",
  discrete_set = "stallion",
  size = 0.2,
  add_arrow = TRUE,
  smooth_window = 5L,
  quant_cut = c(0.01, 0.99),
  plot_as = NULL,
  rastr = FALSE
)
```

## Arguments

- proj:

  (MarchRProject) Project with a fitted trajectory.

- trajectory:

  (character) Pseudotime column name. Default "trajectory".

- embedding:

  (character) Embedding name. Default "UMAP".

- color_by:

  (character) "cell_metadata" or an assay name. Default "cell_metadata".

- col_name:

  (character) Metadata column or feature name. Default `trajectory`.

- log2_norm:

  (logical/NULL) log2 feature values; auto for GeneScoreMatrix if NULL.
  Default NULL.

- impute_weights:

  (list/NULL) Impute weights from
  [`get_impute_weights()`](https://greenleaflab.github.io/MarchR/reference/get_impute_weights.md).
  Default NULL.

- continuous_set:

  (character) Continuous palette. Default "horizonExtra".

- discrete_set:

  (character) Discrete palette. Default "stallion".

- size:

  (numeric) Point size. Default 0.2.

- add_arrow:

  (logical) Overlay a smoothed pseudotime arrow. Default TRUE.

- smooth_window:

  (integer) Arrow centroid smoothing window. Default 5.

- quant_cut:

  (numeric/NULL) Quantile clip for feature coloring. Default c(0.01,
  0.99).

- plot_as:

  (character/NULL) Passed to `plot_embedding.default`. Default NULL.

- rastr:

  (logical) Rasterize points. Default FALSE.

## Value

A `ggplot`.

## Details

Ports ArchR's `plotTrajectory`. Returns only the embedding panel (ArchR
also returns a pseudotime-vs-value panel). Imputation is opt-in via
`impute_weights`.
