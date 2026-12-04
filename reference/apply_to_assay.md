# Apply a function to matrices in an assay

Can either return the modified dataset/project with the new assay, or
return the resulting matrices. Helps to provide a consistent interface
with operations that can be applied across entire assays, such as
normalizations.

## Usage

``` r
# S3 method for class 'MarchRDataset'
apply_to_assay(
  x,
  FUN,
  assay_name = character(0),
  output_assay_name = character(0),
  return_matrix = FALSE,
  ...
)

# S3 method for class 'MarchRProject'
apply_to_assay(
  x,
  FUN,
  assay_name = character(0),
  dataset_names = character(0),
  output_assay_name = character(0),
  return_matrix = FALSE,
  apply_as_single_matrix = FALSE,
  ...
)
```

## Arguments

- x:

  ([`MarchR::MarchRDataset`](https://greenleaflab.github.io/MarchR/reference/MarchRDataset.md),
  or
  [`MarchR::MarchRProject`](https://greenleaflab.github.io/MarchR/reference/MarchRProject.md))
  Input to apply the function to.

- FUN:

  (function) Function to apply to the matrices in the assay. The
  function should take a matrix as input and return a matrix.

- assay_name:

  (character) Name of the assay to apply the function to. If not
  provided, defaults to the first assay in the dataset.

- output_assay_name:

  (character) Name of the assay to store the results in. If not
  provided, overwrites the original assay with the results.

- return_matrix:

  (logical) If `TRUE`, returns the resulting matrices instead of
  modifying the dataset/project

- dataset_names:

  (character) Names of the datasets to apply the function to. If not
  provided, defaults to all datasets in the project.

- apply_as_single_matrix:

  (logical) If `TRUE`, applies `FUN` on the entire assay as a single
  matrix, rather than being applied on each matrix separately. This is
  useful for functions that require information across multiple matrices
  in an assay such as `rowMeans` or `rowVars`. Requires all specified
  datasets for the assay to have the same features (rows).
