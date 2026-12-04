# Add DimReduction embeddings as assays to datasets

Add DimReduction embeddings as assays to datasets

## Usage

``` r
add_dimred_embeddings_as_assays(
  x,
  cell_embeddings,
  dataset_names,
  assay_name,
  output_assay_name,
  overwrite = FALSE
)
```

## Arguments

- x:

  (MarchRProject) MarchRProject object

- cell_embeddings:

  (IterableMatrix, dgCMatrix, matrix) Matrix of embeddings of shape
  `(cells x n_dimensions)`

- dataset_names:

  (character) Names of datasets to add assays to

- assay_name:

  (character) Name of the original assay used for dimensionality
  reduction

- output_assay_name:

  (character) Name for the new assay containing embeddings

- overwrite:

  (logical) Whether to overwrite existing assays

## Value

Modified MarchRProject object
