# Remove doublet_umap matrix from a dataset

Called automatically by `filter_doublets` to remove stale doublet
embeddings from project after cells have been removed.

## Usage

``` r
remove_doublet_umap(proj, ...)

# S3 method for class 'MarchRDataset'
remove_doublet_umap(proj)

# S3 method for class 'MarchRProject'
remove_doublet_umap(proj, dataset_name = character(0))
```

## Arguments

- proj:

  (MarchRProject or MarchRDataset)

- ...:

  Additional arguments passed to methods.

- dataset_name:

  (character) For MarchRProject only.

## Value

Modified MarchRDataset or MarchRProject without doublet UMAP matrix
