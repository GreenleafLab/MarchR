# Fit a supervised pseudotime trajectory

Fit a supervised pseudotime trajectory

## Usage

``` r
add_trajectory(
  proj,
  trajectory,
  name = "trajectory",
  group_by = "clusters",
  reduced_dims = "IterativeLSI",
  embedding = NULL,
  pre_filter_quantile = 0.9,
  post_filter_quantile = 0.9,
  use_all = FALSE,
  dof = 250L,
  spar = 1,
  knn_method = knn_hnsw(k = 3L),
  force = FALSE,
  seed = 1L,
  verbose = getOption("MarchR.verbose", FALSE)
)
```

## Arguments

- proj:

  (MarchRProject) Project with a reduced-dims assay or 2D embedding.

- trajectory:

  (character) Ordered group labels defining the path.

- name:

  (character) Cell-metadata column to write. Default "trajectory".

- group_by:

  (character) Cell-metadata column of group labels. Default "clusters".

- reduced_dims:

  (character) Reduced-dims assay name. Default "IterativeLSI".

- embedding:

  (character/NULL) 2D embedding name; overrides reduced_dims. Default
  NULL.

- pre_filter_quantile:

  (numeric) Per-group centroid-distance keep quantile. Default 0.9.

- post_filter_quantile:

  (numeric) Spline-distance keep quantile. Default 0.9.

- use_all:

  (logical) Also align cells outside `trajectory` groups. Default FALSE.

- dof:

  (integer) Degrees of freedom for the per-dimension spline. Default
  250; capped at the number of unique trajectory time points.

- spar:

  (numeric) Smoothing parameter for the spline. Default 1.

- knn_method:

  (function) BPCells KNN partial. Default `knn_hnsw(k = 3L)`.

- force:

  (logical) Allow \< 3 groups and overwrite existing column. Default
  FALSE.

- seed:

  (integer) RNG seed. Default 1.

- verbose:

  (logical) Print progress messages. Default
  `getOption("MarchR.verbose", FALSE)`.

## Value

The project with a 0-100 pseudotime column (`NA` off-trajectory).

## Details

Ports ArchR's `addTrajectory`. Deviations: uses BPCells KNN instead of
`nabor::knn`; writes a full named vector over all cells so datasets with
no retained trajectory cells receive `NA` rather than erroring on the
metadata split.
