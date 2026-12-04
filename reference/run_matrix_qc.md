# Run quality control on matrices based on read depth per cell and feature prevalence. Returns both the filtered matrix and the qc metrics.

Run quality control on matrices based on read depth per cell and feature
prevalence. Returns both the filtered matrix and the qc metrics.

## Usage

``` r
run_matrix_qc(mat, read_depth = 1000, min_cells_per_feature = 3)
```

## Arguments

- mat:

  (IterableMatrix) Input matrix to perform QC on.

- read_depth:

  (numeric) Minimum read depth threshold for cell filtering. Default is
  1000.

- min_cells_per_feature:

  (numeric) Minimum number of cells that must express each feature for
  the feature to be retained. Default is 3.

## Value

List containing filtered matrix and QC metrics.
