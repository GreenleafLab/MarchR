# Retrieve per-annotation motif profiles

Retrieve per-annotation motif profiles

## Usage

``` r
# S3 method for class 'MarchRProject'
get_motifs(proj, name, anno = NULL, ...)
```

## Arguments

- proj:

  (MarchRProject)

- name:

  (character) Annotation name.

- anno:

  (character or NULL) Optional partial / case-insensitive match pattern,
  applied exactly as in
  [`get_positions()`](https://greenleaflab.github.io/MarchR/reference/get_positions.md).
  If NULL (default), returns every stored profile.

- ...:

  Currently unused.

## Value

A `PWMatrixList`, `PFMatrixList`, or plain list of profile matrices, in
the same order as
[`get_positions()`](https://greenleaflab.github.io/MarchR/reference/get_positions.md)
and the columns of
[`get_matches()`](https://greenleaflab.github.io/MarchR/reference/get_matches.md).

## Details

Corresponds to ArchR's `peakAnnotation[[name]]$motifs`.
