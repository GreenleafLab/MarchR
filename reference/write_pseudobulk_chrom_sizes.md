# Write a chrom.sizes file for the pseudobulk export

Serializes chromosome sizes as the 2-column, headerless TSV that genome
tools and sequence-to-signal models expect.

## Usage

``` r
write_pseudobulk_chrom_sizes(pb, dir, chrom_sizes)
```

## Arguments

- pb:

  (MarchRPseudobulk) Output of
  [`pseudobulk_fragments()`](https://greenleaflab.github.io/MarchR/reference/pseudobulk_fragments.md).

- dir:

  (character) Output directory. The file lands at `<dir>/chrom.sizes`.

- chrom_sizes:

  (data.frame or GRanges) Chromosome sizes with `chr` and `end`, e.g.
  `get_chrom_sizes(proj)`.

## Value

`pb` with `params$chrom_sizes_path` set.

## Details

Warns when the exported fragments carry a chromosome absent from
`chrom_sizes`. Tools that take both files together fail on that
mismatch, and the failure surfaces far from its cause.

## See also

Other pseudobulk:
[`pseudobulk_fragments()`](https://greenleaflab.github.io/MarchR/reference/pseudobulk_fragments.md),
[`write_pseudobulk_bigwig()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_bigwig.md),
[`write_pseudobulk_coverage()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_coverage.md),
[`write_pseudobulk_fragments()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_fragments.md),
[`write_pseudobulk_manifest()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_manifest.md),
[`write_pseudobulk_peaks()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_peaks.md),
[`write_sce2g_inputs()`](https://greenleaflab.github.io/MarchR/reference/write_sce2g_inputs.md)
