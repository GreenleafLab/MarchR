# Get all cell names in an aligned dataset/project.

Get all cell names in an aligned dataset/project.

## Usage

``` r
cell_names(proj, include_matrices = TRUE, include_fragments = TRUE, ...)
```

## Arguments

- proj:

  (MarchRDataset, MarchRProject) The project/dataset of interest.

- include_matrices:

  (logical) Whether to include matrices in cell name search.

- include_fragments:

  (logical) Whether to include fragments in cell names search.

## Value

if proj is a `MarchRDataset`, return a character vector with all cell
names in the project. If proj is a `MarchRProject`, return a named list
with names corresponding to datasets, and values as a character vector
with all cell names in a project.

## Details

Requires cell alignment in proj
