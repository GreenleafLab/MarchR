# Zero fill a matrix to have all cells in `all_cells`, including ordering.

Zero fill a matrix to have all cells in `all_cells`, including ordering.

## Usage

``` r
.zero_iterable(nrow, ncol, type)
```

## Arguments

- mat:

  (IterableMatrix) The matrix to zero fill.

- all_feats:

  (character vector) A vector of all features that should be in the
  output matrix. If there are features in `all_feats` that are not in
  `mat`, they will be added with zero values.

- all_cells:

  (character vector) A vector of all cells that should be in the output
  matrix. If there are cells in `all_cells` that are not in `mat`, they
  will be added with zero values.

## Value

(IterableMatrix) The zero filled matrix.
