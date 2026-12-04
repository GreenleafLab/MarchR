# Smart selection for a dataset name in a MarchRProject object.

Smart selection for a dataset name in a MarchRProject object.

Smart selection for multiple dataset names.

## Usage

``` r
select_dataset_name(proj, dataset_name = character(0))

select_dataset_names(proj, dataset_names = character(0))
```

## Arguments

- proj:

  (MarchRProject) The project to select the dataset from.

- dataset_name:

  (character) The name of the dataset to select. If not provided, and
  there is only one dataset in the project, that dataset will be
  selected.

- dataset_names:

  (character) The names of the datasets to select. If not provided, all
  dataset names in the project will be selected.

## Value

(character) The name of the selected dataset.

(character) The names of the selected datasets.

## Details

`select_dataset_name()`: Will error out in the following cases:

- If there are multiple datasets in the project and no dataset name is
  provided.

- If the provided dataset name does not match any dataset in the project

- If there are no datasets in the project

`select_dataset_names()`: Will error out in the following cases:

- If any of the provided dataset names do not match any dataset in the
  project

- If there are no datasets in the project
