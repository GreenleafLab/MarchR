# Write one fragment file per pseudobulk group

Emits a 10x-style `chr/start/end/barcode` TSV per group, the format
sequence-to-signal models consume as their reads input.

## Usage

``` r
write_pseudobulk_fragments(
  pb,
  dir,
  append_5th_column = FALSE,
  verbose = getOption("MarchR.verbose", FALSE)
)
```

## Arguments

- pb:

  (MarchRPseudobulk) Output of
  [`pseudobulk_fragments()`](https://greenleaflab.github.io/MarchR/reference/pseudobulk_fragments.md).

- dir:

  (character) Output directory. Files land in `<dir>/fragments/`.

- append_5th_column:

  (logical) Write a 5th column. BPCells fills it with a literal `0`, not
  a duplicate count. Default `FALSE`.

- verbose:

  (logical) Print progress messages. Default
  `getOption("MarchR.verbose", FALSE)`.

## Value

`pb` with a `fragments_path` column added to its manifest.

## Details

Fragment coordinates are written in their native convention. Tn5 shift
correction is deliberately not applied here: downstream model tooling
generally detects and normalizes the input's existing shift itself, and
pre-shifting would put two independent corrections on the same
coordinate.

## See also

Other pseudobulk:
[`pseudobulk_fragments()`](https://greenleaflab.github.io/MarchR/reference/pseudobulk_fragments.md),
[`write_pseudobulk_bigwig()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_bigwig.md),
[`write_pseudobulk_chrom_sizes()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_chrom_sizes.md),
[`write_pseudobulk_coverage()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_coverage.md),
[`write_pseudobulk_manifest()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_manifest.md),
[`write_pseudobulk_peaks()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_peaks.md),
[`write_sce2g_inputs()`](https://greenleaflab.github.io/MarchR/reference/write_sce2g_inputs.md)
