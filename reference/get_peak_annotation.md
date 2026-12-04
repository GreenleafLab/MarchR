# Retrieve a stored peak annotation

Retrieve a stored peak annotation

## Usage

``` r
# S3 method for class 'MarchRProject'
get_peak_annotation(proj, name, ...)
```

## Arguments

- proj:

  (MarchRProject) Project with stored annotations.

- name:

  (character) Annotation name.

- ...:

  Currently unused.

## Value

A list with elements `name`, `type`, `matches`, `positions`, and (for
`type = "motif"`) `motif_summary` and `pwm_source`.
