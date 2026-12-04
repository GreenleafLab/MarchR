# Strip dataset prefix from cell names added when inserting into `MarchRProject`

Strip dataset prefix from cell names added when inserting into
`MarchRProject`

## Usage

``` r
strip_cell_prefix(cell_names, sep = "#")
```

## Arguments

- cell_names:

  (character) Cell names, potentially prefixed with `dataset_name<sep>`.

- sep:

  (character) Separator between dataset name and barcode. Default `#`

## Value

Character vector with prefixes removed. Names without the separator are
returned unchanged.
