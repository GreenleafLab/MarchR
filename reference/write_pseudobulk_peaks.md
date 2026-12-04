# Write pseudobulk peaks in narrowPeak format

Write pseudobulk peaks in narrowPeak format

## Usage

``` r
write_pseudobulk_peaks(
  pb,
  dir,
  scope = c("both", "group", "union"),
  verbose = getOption("MarchR.verbose", FALSE)
)
```

## Arguments

- pb:

  (MarchRPseudobulk) Output of
  [`pseudobulk_fragments()`](https://greenleaflab.github.io/MarchR/reference/pseudobulk_fragments.md).

- dir:

  (character) Output directory. Files land in `<dir>/peaks/`.

- scope:

  (character) Which peak sets to write. One of `"both"`, `"group"`,
  `"union"`. Default `"both"`.

- verbose:

  (logical) Print progress messages. Default
  `getOption("MarchR.verbose", FALSE)`.

## Value

`pb` with a `peaks_path` column added to its manifest.

## Details

Column 10 of narrowPeak is the summit offset from `start`. It is taken
from the stored `summit_pos` rather than assumed to be half the peak
width, because peaks clamped at a chromosome start are not centered on
their summit.

## See also

Other pseudobulk:
[`pseudobulk_fragments()`](https://greenleaflab.github.io/MarchR/reference/pseudobulk_fragments.md),
[`write_pseudobulk_bigwig()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_bigwig.md),
[`write_pseudobulk_chrom_sizes()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_chrom_sizes.md),
[`write_pseudobulk_coverage()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_coverage.md),
[`write_pseudobulk_fragments()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_fragments.md),
[`write_pseudobulk_manifest()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_manifest.md),
[`write_sce2g_inputs()`](https://greenleaflab.github.io/MarchR/reference/write_sce2g_inputs.md)
