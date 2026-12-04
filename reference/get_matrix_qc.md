# Get matrix qc metrics

Get matrix qc metrics

## Usage

``` r
# S3 method for class 'MarchRDataset'
get_matrix_qc(proj, assay_name = character(0))

# S3 method for class 'MarchRProject'
get_matrix_qc(proj, dataset_name = character(0), assay_name = character(0))
```

## Arguments

- proj:

  (MarchRProject; MarchRDataset) The project/dataset to get the qc
  metrics from.

- assay_name:

  (character) The name of the matrix to get the qc metrics from.

- dataset_name:

  (character) The dataset that the matrix is in.

## Value

(data.frame) A data frame with the qc metrics for the matrix.
