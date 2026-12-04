# Subset MarchR datasets and projects using `[` and `[[`.

These S3 methods delegate to `subset_project()` helpers to perform the
subsetting. The `[` methods return an object of the same class, while
the `[[` variants return concatenated matrix values (or lists of
matrices when appropriate).

## Usage

``` r
# S3 method for class 'MarchRDataset'
x[i, j, by_assay = TRUE, ...]

# S3 method for class 'MarchRDataset'
x[[i, j, by_assay = TRUE, ...]]

# S3 method for class 'MarchRProject'
x[i, j, by_assay = TRUE, by_dataset = TRUE, ...]

# S3 method for class 'MarchRProject'
x[[i, j, by_assay = TRUE, by_dataset = TRUE, ...]]
```

## Arguments

- x:

  (MarchRDataset or MarchRProject) Object to subset.

- i:

  (character; logical; numeric; list) Feature/assay selection. When
  `by_assay = TRUE`, supply assay names. Otherwise, provide a list
  mapping assay names to feature selections.

- j:

  (character; logical; numeric; list) Cell selection. For project
  methods with `by_dataset = TRUE`, supply dataset names. Otherwise,
  provide a list mapping dataset names to cell selections.

- by_assay:

  (logical) Subset by assay (matrix) name (`TRUE`) or by feature name
  (`FALSE`).

- ...:

  Additional arguments passed to `subset_project()`.

- by_dataset:

  (logical) For project methods, subset by dataset (`TRUE`) or by cell
  names (`FALSE`). Ignored for dataset methods.

## Functions

- `[`: Subset a `MarchRDataset`, returning another dataset.

- `[[`: Subset a `MarchRDataset`, returning concatenated matrix values.

- `[`: Subset a `MarchRProject`, returning another project.

- `[[`: Subset a `MarchRProject`, returning concatenated matrix values
  (or a list of matrices when `by_dataset = TRUE`).
