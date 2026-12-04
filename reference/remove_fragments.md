# Remove fragments from a MarchRDataset or MarchRProject

Remove fragments from a MarchRDataset or MarchRProject

## Usage

``` r
# S3 method for class 'MarchRDataset'
remove_fragments(proj, frags_name = character(0))

# S3 method for class 'MarchRProject'
remove_fragments(proj, dataset_name = character(0), frags_name = character(0))
```

## Arguments

- proj:

  (MarchRDataset; MarchRProject) The project or dataset to remove the
  fragments from.

- frags_name:

  (character) The name of the fragments to remove.

- dataset_name:

  (character) The name of the dataset to remove the fragments from.
