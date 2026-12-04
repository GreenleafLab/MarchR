# Get a matrix object from a MarchRDataset or MarchRProject

Get a matrix object from a MarchRDataset or MarchRProject

## Usage

``` r
get_matrix(proj, assay_name = character(0), ...)

# S3 method for class 'MarchRDataset'
get_matrix(proj, assay_name = character(0))

# S3 method for class 'MarchRProject'
get_matrix(proj, dataset_name = character(0), assay_name = character(0))
```

## Arguments

- proj:

  (MarchRDataset; MarchRProject) The project or dataset to get the
  matrix from.

- assay_name:

  (character) The name of the matrix/assay to get.

- dataset_name:

  (character) For MarchRProject: The name of the dataset to get the
  matrix from.

## Value

(IterableMatrix) The matrix object.
