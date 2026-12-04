# Extract a metadata column across datasets

Retrieves a metadata column from a dataset or project, coercing factor
values to character and ensuring the result is named by cell
identifiers.

## Usage

``` r
extract_metadata_column(x, column)
```

## Arguments

- x:

  (MarchRDataset or MarchRProject) Object providing cell metadata.

- column:

  (character) Metadata column name to extract.

## Value

(vector) Named column values concatenated across all relevant cells.
