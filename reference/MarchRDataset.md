# Create a MarchR dataset

`MarchRDataset()` represents one biological dataset within a
[`MarchRProject()`](https://greenleaflab.github.io/MarchR/reference/MarchRProject.md).
It stores aligned assay matrices, fragment objects, per-cell metadata,
and quality-control results. Most users create an empty dataset through
[`insert_dataset()`](https://greenleaflab.github.io/MarchR/reference/insert_dataset.md)
and then add matrices or fragments with
[`add_matrix()`](https://greenleaflab.github.io/MarchR/reference/add_matrix.md)
and
[`add_fragments()`](https://greenleaflab.github.io/MarchR/reference/add_fragments.md).

## Usage

``` r
MarchRDataset(
  matrices = list(),
  fragments = list(),
  cell_metadata = NULL,
  qc_frags = list(),
  qc_matrices = list(),
  doublet_data = NULL
)
```

## Arguments

- matrices:

  A named list of feature-by-cell matrix assays.

- fragments:

  A named list of BPCells fragment objects.

- cell_metadata:

  A data frame of per-cell metadata whose row names are cell
  identifiers, or `NULL`.

- qc_frags:

  A named list of fragment quality-control results.

- qc_matrices:

  A named list of matrix quality-control results.

- doublet_data:

  Doublet-scoring results created by
  [`add_doublet_scores()`](https://greenleaflab.github.io/MarchR/reference/add_doublet_scores.md),
  or `NULL`.

## Value

A validated object of class `MarchRDataset`.

## See also

Other core classes:
[`Genome`](https://greenleaflab.github.io/MarchR/reference/Genome.md),
[`MarchRProject()`](https://greenleaflab.github.io/MarchR/reference/MarchRProject.md)

## Examples

``` r
dataset <- MarchRDataset()
dataset
#> MarchRDataset Object
#> 0 cells:
#>   
#> 0 Assays
#> 0 Fragment objects
```
