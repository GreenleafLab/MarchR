# Compute Tn5 k-mer bias tables per pseudobulk replicate

Compute Tn5 k-mer bias tables per pseudobulk replicate

## Usage

``` r
# S3 method for class 'MarchRProject'
add_kmer_bias(
  proj,
  group_by = "clusters",
  k = 6L,
  n_sample = 2000000L,
  bsgenome = NULL,
  dataset_name = NULL,
  threads = 1L,
  seed = 1L,
  overwrite = FALSE,
  verbose = getOption("MarchR.verbose", FALSE),
  ...
)
```

## Arguments

- proj:

  (MarchRProject) Project with group_coverages.

- group_by:

  (character) Name keyed under proj\$group_coverages. Default
  "clusters".

- k:

  (integer) K-mer length. Default 6L.

- n_sample:

  (integer or NULL) Insertions sampled per replicate. Default 2e6L. NULL
  uses all insertions.

- bsgenome:

  (BSgenome or DNAStringSet or NULL) Reference genome. NULL resolves
  from proj\$genome\$sequence.

- dataset_name:

  (character or NULL) ATAC dataset. NULL auto-selects.

- threads:

  (integer) Parallelism over replicates. Default 1L.

- seed:

  (integer) Random seed. Default 1L.

- overwrite:

  (logical) Replace existing entry. Default FALSE.

- verbose:

  (logical) Print progress messages. Default
  `getOption("MarchR.verbose", FALSE)`.

- ...:

  Unused.

## Value

Modified MarchRProject with `proj$kmer_bias[[group_by]]` populated.

## Details

Caches per-pseudobulk-replicate observed k-mer frequencies under
insertion sites alongside a genome-wide expected k-mer frequency vector.
Required upstream of
[`get_footprints()`](https://greenleaflab.github.io/MarchR/reference/get_footprints.md)
when `norm_method != "none"`.
