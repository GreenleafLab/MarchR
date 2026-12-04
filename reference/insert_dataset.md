# Insert a dataset to a MarchRProject object.

Insert a dataset to a MarchRProject object.

## Usage

``` r
insert_dataset(
  proj,
  dataset = MarchRDataset(),
  dataset_name = character(0),
  overwrite = FALSE
)
```

## Arguments

- dataset:

  (MarchRDataset) The dataset to insert.

- dataset_name:

  (character) The name of the dataset to insert.

- overwrite:

  (logical) If TRUE, overwrite any dataset with the same name in the
  project.
