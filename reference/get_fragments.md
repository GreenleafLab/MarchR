# Get a fragment object from a MarchRDataset or MarchRProject

Get a fragment object from a MarchRDataset or MarchRProject

## Usage

``` r
# S3 method for class 'MarchRDataset'
get_fragments(proj, frags_name = character(0))

# S3 method for class 'MarchRProject'
get_fragments(proj, dataset_name = character(0), frags_name = character(0))
```

## Arguments

- proj:

  (MarchRDataset; MarchRProject) The project or dataset to get the
  fragments from.

- frags_name:

  (character) The name of the fragments to get.

- dataset_name:

  (character) The name of the dataset to get the fragments from.

## Value

(IterableFragments) The fragments object.
