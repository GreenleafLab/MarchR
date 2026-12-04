# Get all feature names

Get all feature names

## Usage

``` r
# S3 method for class 'MarchRDataset'
get_feature_names(proj, assay_names = character(0))

# S3 method for class 'MarchRProject'
get_feature_names(proj, assay_names = character(0))
```

## Arguments

- proj:

  (MarchRDataset or MarchRProject) Object to get feature names from.

- assay_names:

  (character) Names of assays to get feature names from. If empty, all
  assays are used.

## Value

A list of feature names for each assay in the project or dataset. with
names as dataset names and values as feature names for each assay.

## Details

Requires the matrices in the project or dataset to have the same feature
names, if they have the same assay name.
