# Retrieve the stored background peaks

Retrieve the stored background peaks

## Usage

``` r
# S3 method for class 'MarchRProject'
get_background_peaks(proj, ...)
```

## Arguments

- proj:

  (MarchRProject)

- ...:

  Unused.

## Value

Peak x n_iterations integer matrix (`"chromVAR"`, `"bpcells"`), a
`MarchRBinBackground` list (`"betterChromVAR"`), or NULL if not
computed.
