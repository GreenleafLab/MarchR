# Retrieve stored marker feature results

Retrieve stored marker feature results

## Usage

``` r
get_marker_features(proj, assay_name = character(0))
```

## Arguments

- proj:

  (MarchRProject) Project with stored marker results.

- assay_name:

  (character) Name of the marker result to retrieve. Uses smart
  selection when only one result exists.

## Value

A
[`MarkerResult`](https://greenleaflab.github.io/MarchR/reference/MarkerResult.md)
object.

## See also

[`add_marker_features`](https://greenleaflab.github.io/MarchR/reference/add_marker_features.md)
for computing markers
