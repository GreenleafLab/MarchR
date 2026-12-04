# Retrieve simulated doublet UMAP from a dataset

Retrieve simulated doublet UMAP from a dataset

## Usage

``` r
get_doublet_umap(proj, ...)

# S3 method for class 'MarchRDataset'
get_doublet_umap(proj)

# S3 method for class 'MarchRProject'
get_doublet_umap(proj, dataset_name = character(0))
```

## Arguments

- proj:

  (MarchRProject or MarchRDataset)

- ...:

  Additional arguments passed to methods.

- dataset_name:

  (character) For MarchRProject only.

## Value

UMAP doublet embedding matrix
