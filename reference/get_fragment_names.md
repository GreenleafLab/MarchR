# Get all fragment names

Get all fragment names

## Usage

``` r
# S3 method for class 'MarchRDataset'
get_fragment_names(proj)

# S3 method for class 'MarchRProject'
get_fragment_names(proj, datasets = character(0), as_list = FALSE)
```

## Arguments

- proj:

  (MarchRDataset; MarchRProject) Object with fragments to enumerate.

- datasets:

  (character) A vector of dataset names to get fragment names from

- as_list:

  (logical) If `TRUE`, return a list of fragment names for each dataset.
  If `FALSE`, return a single vector of fragment names.

## Value

**get_fragment_names**: A character vector of fragment names in the
dataset.

**get_fragment_names**: If `as_list = FALSE`, a character vector of all
fragment names in the project. If `as_list = TRUE`, a named list with
dataset names as keys and character vectors of fragment names as values.
