# Variance scatter plot of motif deviations

Plots rank vs. variance for the ranked output of
[`get_var_deviations()`](https://greenleaflab.github.io/MarchR/reference/get_var_deviations.md).
Top `n` motifs are highlighted.

## Usage

``` r
plot_var_deviations(var_deviations, n = 25L)
```

## Arguments

- var_deviations:

  (tibble) Output of
  [`get_var_deviations()`](https://greenleaflab.github.io/MarchR/reference/get_var_deviations.md)
  with columns `name`, `variance`, `rank`.

- n:

  (integer) Number of top motifs to highlight. Default 25.

## Value

A `ggplot` object.

## Details

Equivalent to ArchR's `plotVarDeviations()`.
