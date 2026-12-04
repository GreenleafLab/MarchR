# Retrieve the peak x annotation match matrix

Retrieve the peak x annotation match matrix

## Usage

``` r
# S3 method for class 'MarchRProject'
get_matches(proj, name, ...)
```

## Arguments

- proj:

  (MarchRProject)

- name:

  (character) Annotation name.

- ...:

  Currently unused.

## Value

`Matrix::dgCMatrix` of dimensions n_peaks x n_annotations.
