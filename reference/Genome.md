# Create a MarchR genome reference

`Genome()` creates the reference-genome component stored in a
[`MarchRProject()`](https://greenleaflab.github.io/MarchR/reference/MarchRProject.md).
In most workflows, start with an empty genome and populate it with
[`set_chrom_sizes()`](https://greenleaflab.github.io/MarchR/reference/set_chrom_sizes.md),
[`set_gene_annotations()`](https://greenleaflab.github.io/MarchR/reference/set_gene_annotations.md),
[`set_blacklist()`](https://greenleaflab.github.io/MarchR/reference/set_blacklist.md),
and
[`set_genome_sequence()`](https://greenleaflab.github.io/MarchR/reference/set_genome_sequence.md).

## Usage

``` r
Genome(chromosome_size = list(), annotations = list(), sequence = character(0))
```

## Arguments

- chromosome_size:

  A data frame with `chr`, `start`, and `end` columns, or an empty list
  for an unconfigured genome.

- annotations:

  A named list of genome annotation tables, typically populated with
  [`set_gene_annotations()`](https://greenleaflab.github.io/MarchR/reference/set_gene_annotations.md).

- sequence:

  A character vector naming the configured `BSgenome` package, or
  `character(0)` when no sequence reference is configured.

## Value

A validated object of class `Genome`.

## See also

Other core classes:
[`MarchRDataset()`](https://greenleaflab.github.io/MarchR/reference/MarchRDataset.md),
[`MarchRProject()`](https://greenleaflab.github.io/MarchR/reference/MarchRProject.md)

## Examples

``` r
genome <- Genome(
  chromosome_size = data.frame(
    chr = "chr1",
    start = 0,
    end = 248956422
  )
)
genome
#> Genome object: 
#>   Chromosomes: 
#>     chr1
```
