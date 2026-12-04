# Get imputation weights from a MarchRProject

Retrieves the MAGIC diffusion weight matrices stored by
[`add_impute_weights()`](https://greenleaflab.github.io/MarchR/reference/add_impute_weights.md).

## Usage

``` r
get_impute_weights(proj)
```

## Arguments

- proj:

  (MarchRProject) Project with imputation weights.

## Value

The impute weights list, or NULL if not computed.
