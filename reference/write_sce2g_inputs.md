# Write pseudobulk inputs for the scE2G enhancer-gene pipeline

Writes the per-cluster fragment files, optional RNA matrices, and
cluster table that the scE2G Snakemake pipeline
(<https://github.com/EngreitzLab/scE2G>) takes as input. Each group in
`pb` becomes one scE2G cell cluster.

## Usage

``` r
write_sce2g_inputs(
  pb,
  dir,
  rna = NULL,
  model = NULL,
  verbose = getOption("MarchR.verbose", FALSE)
)
```

## Arguments

- pb:

  (MarchRPseudobulk) Output of
  [`pseudobulk_fragments()`](https://greenleaflab.github.io/MarchR/reference/pseudobulk_fragments.md),
  built with `blacklist = FALSE` (see Details).

- dir:

  (character) Output directory. Files land in `<dir>/fragments/`,
  `<dir>/rna/`, and `<dir>/config_cell_clusters.tsv`.

- rna:

  (IterableMatrix or NULL) Raw-count gene x cell matrix for multiome
  data, e.g. `proj[["RNA", by_dataset = FALSE]]`. `NULL` for ATAC-only.
  Default `NULL`.

- model:

  (character) scE2G model folder names under its `models/` directory.
  Default `"multiome_powerlaw_v3"` when `rna` is given, else
  `"scATAC_powerlaw_v3"`.

- verbose:

  (logical) Print progress messages. Default
  `getOption("MarchR.verbose", FALSE)`.

## Value

`pb` with `fragments_path` (and `rna_path` when `rna` is given) added to
its manifest, and `params$sce2g_config_path` set to the cluster table.

## Details

Requires the optional `Rsamtools` package.

Build `pb` with `blacklist = FALSE`; this warns otherwise. scE2G removes
blocklisted candidate regions itself and then adds gene promoters back,
so fragments already filtered by MarchR leave any promoter inside a
blocklisted region with no signal.

scE2G's models are trained on human data. Its default references are
hg38; hg19 data runs by pointing its config at the hg19 reference files
in its ABC submodule.

## References

Sheth MU, Qiu W-L, Ma XR, et al. (2026). Mapping enhancer-gene
regulatory interactions from single-cell data. *Nature Genetics* 58(8),
1941-1952.
[doi:10.1038/s41588-026-02695-8](https://doi.org/10.1038/s41588-026-02695-8)

## See also

[`pseudobulk_fragments`](https://greenleaflab.github.io/MarchR/reference/pseudobulk_fragments.md)

Other pseudobulk:
[`pseudobulk_fragments()`](https://greenleaflab.github.io/MarchR/reference/pseudobulk_fragments.md),
[`write_pseudobulk_bigwig()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_bigwig.md),
[`write_pseudobulk_chrom_sizes()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_chrom_sizes.md),
[`write_pseudobulk_coverage()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_coverage.md),
[`write_pseudobulk_fragments()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_fragments.md),
[`write_pseudobulk_manifest()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_manifest.md),
[`write_pseudobulk_peaks()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_peaks.md)

## Examples

``` r
if (FALSE) { # \dontrun{
pb <- pseudobulk_fragments(proj, group_by = "clusters", blacklist = FALSE)
pb <- write_sce2g_inputs(pb, "sce2g_inputs")

# Multiome
pb <- write_sce2g_inputs(pb, "sce2g_inputs", rna = proj[["RNA", by_dataset = FALSE]])
} # }
```
