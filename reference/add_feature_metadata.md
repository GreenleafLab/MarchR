# Add feature metadata to a project.

Add feature metadata to a project.

## Usage

``` r
# S3 method for class 'MarchRProject'
add_feature_metadata(
  proj,
  metadata,
  assay_name = character(0),
  overwrite = FALSE
)
```

## Arguments

- proj:

  (MarchRDataset or MarchRProject) Object to add metadata to.

- metadata:

  (data.frame or matrix) Metadata to add.

- overwrite:

  (logical) Whether to overwrite existing metadata with the same names.

- ...:

  Additional arguments passed to specific methods.
