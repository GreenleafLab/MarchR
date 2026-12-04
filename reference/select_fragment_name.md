# Smart selection for an fragment name in a BPCellsProject, Dataset object.

Smart selection for an fragment name in a BPCellsProject, Dataset
object.

## Usage

``` r
select_fragment_name(proj, frags_name = character(0))
```

## Arguments

- proj:

  (MarchRDataset \| MarchRProject) The project or dataset to select the
  assay from.

- frags_name:

  (character) The name of the fragments to select.

## Value

(character) The name of the selected fragments.

## Details

Will error out in the following cases:

- If there are multiple fragments in the project or dataset and no
  fragment name is provided.

- If the provided fragment name does not match any fragment in the
  project or dataset

- If there are no fragments in the project or dataset
