# Get assay names from a MarchRProject or MarchRDataset.

Get assay names from a MarchRProject or MarchRDataset.

## Usage

``` r
# S3 method for class 'MarchRDataset'
get_assay_names(proj)

# S3 method for class 'MarchRProject'
get_assay_names(proj, datasets = NULL, as_list = FALSE)
```

## Arguments

- proj:

  (MarchRDataset or MarchRProject) Object to query.

- datasets:

  (character) Which datasets to retrieve assay names from. If NULL
  return assay names within all datasets.

- as_list:

  (logical) If TRUE, return a list of assay names for each dataset.
  Else, return a single vector of unique assay names across all
  datasets.
