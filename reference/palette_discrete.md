# ArchR-compatible discrete color palettes

Wrapper around
[`BPCells::discrete_palette()`](https://bnprks.github.io/BPCells/reference/palettes.html)
for naming consistency with
[`palette_continuous()`](https://greenleaflab.github.io/MarchR/reference/palette_continuous.md).

## Usage

``` r
palette_discrete(set = "stallion", n = NULL, reverse = FALSE)
```

## Arguments

- set:

  (character) Palette name. Default `"stallion"`.

- n:

  (integer) Number of colors. NULL returns full palette. If `n` exceeds
  palette length, interpolates via `colorRampPalette`.

- reverse:

  (logical) Reverse palette order. Default FALSE.

## Value

A character vector of hex color codes.
