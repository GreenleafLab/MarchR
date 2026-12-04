# Smart selection for an assay name in a BPCellsProject, Dataset object.

Smart selection for an assay name in a BPCellsProject, Dataset object.

## Usage

``` r
select_assay_name(proj, assay_name = character(0))
```

## Arguments

- proj:

  (MarchRDataset \| MarchRProject) The project or dataset to select the
  assay from.

- assay_name:

  (character) The name of the assay to select. If not provided, and
  there is only one assay in the project or dataset, that assay will be
  selected.

## Value

(character) The name of the selected assay.

## Details

Will error out in the following cases:

- If there are multiple assays in the project or dataset and no assay
  name is provided.

- If the provided assay name does not match any assay in the project or
  dataset

- If there are no assays in the project or dataset
