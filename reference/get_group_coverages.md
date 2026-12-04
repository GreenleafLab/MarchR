# Retrieve stored pseudobulk replicate groups

Retrieve stored pseudobulk replicate groups

## Usage

``` r
get_group_coverages(proj, group_by = character(0))
```

## Arguments

- proj:

  (MarchRProject or MarchRDataset) Object with stored group coverages.

- group_by:

  (character) Name of the grouping variable used when
  [`add_group_coverages()`](https://greenleaflab.github.io/MarchR/reference/add_group_coverages.md)
  was called. If not specified and only one grouping exists, it is
  auto-selected.

## Value

A named list (one entry per group) of lists of character vectors (cell
names per replicate), or `NULL` if not found.
