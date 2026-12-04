# Set the BSgenome reference for a Genome or MarchRProject object

Set the BSgenome reference for a Genome or MarchRProject object

## Usage

``` r
# S3 method for class 'Genome'
set_genome_sequence(x, genome = NULL, package = NULL, ...)

# S3 method for class 'MarchRProject'
set_genome_sequence(x, genome = NULL, package = NULL, ...)
```

## Arguments

- x:

  (Genome or MarchRProject) The object to set the sequence reference
  for.

- genome:

  (character or NULL) Shortcut for common assemblies (`"hg19"`,
  `"hg38"`, `"mm9"`, `"mm10"`, `"mm39"`). Resolved to the matching
  `BSgenome.*` package name.

- package:

  (character or NULL) Direct BSgenome package name (e.g.
  `"BSgenome.Hsapiens.UCSC.hg38"`). Use this for assemblies not covered
  by `genome`. Mutually exclusive with `genome`.

## Details

Stores the BSgenome package name as a string in `proj$genome$sequence`.
The actual BSgenome object is loaded on demand by downstream callers
([`add_peak_gc()`](https://greenleaflab.github.io/MarchR/reference/add_peak_gc.md),
[`add_motif_annotations()`](https://greenleaflab.github.io/MarchR/reference/add_motif_annotations.md)).
