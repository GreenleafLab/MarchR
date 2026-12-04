# Set chromosome sizes for a Genome or MarchRProject object

Set chromosome sizes for a Genome or MarchRProject object

## Usage

``` r
# S3 method for class 'Genome'
set_chrom_sizes(x, genome = "hg38", dir_name = character(0))

# S3 method for class 'MarchRProject'
set_chrom_sizes(x, genome = "hg38", dir_name = character(0))
```

## Arguments

- x:

  (Genome or MarchRProject) The object to set chromosome sizes for.

- genome:

  (character) The genome assembly to use. Default is "hg38".

- dir_name:

  (character) The directory where the chromosome sizes file is stored.
  If not provided, defaults to a temporary directory.

## Details

Wraps
[`BPCells::read_ucsc_chrom_sizes()`](https://bnprks.github.io/BPCells/reference/read_ucsc_chrom_sizes.html).
