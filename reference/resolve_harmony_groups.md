# Resolve Harmony grouping inputs

Aligns group annotations with the embedding matrix by either pulling
values from project metadata or validating a user-supplied vector.

## Usage

``` r
resolve_harmony_groups(x, cell_ids, group_by, group_values)
```

## Arguments

- x:

  (MarchRDataset or MarchRProject) Object containing the metadata used
  to assign Harmony groups.

- cell_ids:

  (character) Cell identifiers taken from the embeddings that must
  receive group assignments.

- group_by:

  (character) Optional metadata column name (length 1) to map onto
  Harmony groups.

- group_values:

  (vector) Optional named or unnamed vector of group assignments
  supplied directly by the caller.

## Value

(vector) Named group assignments ordered to match `cell_ids`.
