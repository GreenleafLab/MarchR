# Get fragment qc metrics

Get fragment qc metrics

## Usage

``` r
# S3 method for class 'MarchRDataset'
get_fragment_qc(proj, frags_name = character(0))

# S3 method for class 'MarchRProject'
get_fragment_qc(proj, dataset_name = character(0), frags_name = character(0))
```

## Arguments

- proj:

  (MarchRProject; MarchRDataset) The project to get the qc metrics from.

- frags_name:

  (character) The name of the fragments to get the qc metrics from.

- dataset_name:

  (character) The dataset that the fragments are in.

## Value

(data.frame) A data frame with the qc metrics for the fragments.
