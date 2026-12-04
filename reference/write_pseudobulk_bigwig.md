# Convert pseudobulk coverage bedGraphs to bigWig

Wraps the UCSC `bedGraphToBigWig` utility, writing the chrom.sizes file
it needs so the chromosome names match the coverage tracks.

## Usage

``` r
write_pseudobulk_bigwig(
  pb,
  dir,
  chrom_sizes,
  executable = "bedGraphToBigWig",
  keep_bedgraph = TRUE,
  verbose = getOption("MarchR.verbose", FALSE)
)
```

## Arguments

- pb:

  (MarchRPseudobulk) Must already have run
  [`write_pseudobulk_coverage()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_coverage.md).

- dir:

  (character) Output directory. Files land in `<dir>/coverage/`.

- chrom_sizes:

  (data.frame or GRanges) Chromosome sizes with `chr` and `end`.

- executable:

  (character) Path or name of the converter. Default
  `"bedGraphToBigWig"`.

- keep_bedgraph:

  (logical) Retain the source bedGraphs. Default `TRUE`.

- verbose:

  (logical) Print progress messages. Default
  `getOption("MarchR.verbose", FALSE)`.

## Value

`pb` with a `bigwig_path` column added to its manifest, `NA` for any
group whose conversion was skipped or failed.

## Details

Conversion is a soft dependency, kept out of
[`write_pseudobulk_coverage()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_coverage.md)
so an absent binary cannot make coverage writing look like it failed.
When the executable is missing this warns, leaves the bedGraphs in
place, and returns, so the rest of the export still completes.

## See also

Other pseudobulk:
[`pseudobulk_fragments()`](https://greenleaflab.github.io/MarchR/reference/pseudobulk_fragments.md),
[`write_pseudobulk_chrom_sizes()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_chrom_sizes.md),
[`write_pseudobulk_coverage()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_coverage.md),
[`write_pseudobulk_fragments()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_fragments.md),
[`write_pseudobulk_manifest()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_manifest.md),
[`write_pseudobulk_peaks()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_peaks.md),
[`write_sce2g_inputs()`](https://greenleaflab.github.io/MarchR/reference/write_sce2g_inputs.md)
