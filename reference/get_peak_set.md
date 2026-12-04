# Retrieve the stored peak set

Retrieve the stored peak set

## Usage

``` r
get_peak_set(proj)
```

## Arguments

- proj:

  (MarchRProject) Project with a stored peak set from
  [`add_reproducible_peak_set()`](https://greenleaflab.github.io/MarchR/reference/add_reproducible_peak_set.md).

## Value

A tibble with columns `chr`, `start`, `end` (0-based, end-exclusive) and
peak metadata.
