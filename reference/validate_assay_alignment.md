# Check whether assays in a MarchRProject have the same features

Check whether assays in a MarchRProject have the same features

## Usage

``` r
validate_assay_alignment(proj, assays = NULL)
```

## Arguments

- proj:

  (MarchRProject) Object with matrices inserted into datasets.

- assays:

  (character) Vector of assay names to check.

## Value

(list) A list with assay names as keys and boolean values indicating
whether the assays are aligned.
