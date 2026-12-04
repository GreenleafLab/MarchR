# Rank motifs by cross-cell variance of z-scores

Rank motifs by cross-cell variance of z-scores

## Usage

``` r
# S3 method for class 'MarchRProject'
get_var_deviations(
  proj,
  matrix_name = "Motif",
  dataset_name = NULL,
  n = 25L,
  ...
)
```

## Arguments

- proj:

  (MarchRProject)

- matrix_name:

  (character) Base name (e.g., `"Motif"` for `MotifZScore`). Default
  `"Motif"`.

- dataset_name:

  (character or NULL) Dataset to inspect. Auto-selects the only dataset
  with the requested assay; errors on ambiguity.

- n:

  (integer) Top-N rows to return. Default 25 (matches ArchR).

- ...:

  Unused.

## Value

`tibble` with columns `name`, `variance`, `rank`.

## Details

Equivalent to ArchR's `getVarDeviations()`.
