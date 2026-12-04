# MarkerResult S3 class

Lightweight container for marker feature results, following the
`DimReduction` constructor pattern. Holds statistical results, the
matrix used for testing, group assignments, and parameters.

## Usage

``` r
MarkerResult(results, matrix, groups, params = list())
```

## Arguments

- results:

  (tibble) Statistical results with columns: `foreground`, `background`,
  `feature`, `p_val_raw`, `foreground_mean`, `background_mean`,
  `p_val_adj`, `log2_fc`.

- matrix:

  (IterableMatrix) The (possibly normalized) matrix used for testing.

- groups:

  (named character) Cell-to-group mapping used for testing.

- params:

  (list) Parameters used for the computation: `assay_name`, `method`,
  `bias`, `scale_to`.

## Value

A `MarkerResult` object.
