# Download tutorial fragment files

Downloads the fragment files used by ArchR's tutorial, skipping files
already present in `dir`.

## Usage

``` r
get_tutorial_data(
  tutorial = "hematopoiesis",
  dir = "HemeFragments",
  timeout = 300
)
```

## Arguments

- tutorial:

  (character) Tutorial dataset. Only `"hematopoiesis"` is currently
  available.

- dir:

  (character) Directory to download into. Default `"HemeFragments"`.

- timeout:

  (numeric) Download timeout in seconds per file. Default 300.

## Value

(character) Named vector of fragment file paths, named by sample.

## Details

Equivalent to ArchR's `getTutorialData("Hematopoiesis")`.

## See also

[`add_fragments()`](https://greenleaflab.github.io/MarchR/reference/add_fragments.md)
