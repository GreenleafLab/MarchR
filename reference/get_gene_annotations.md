# Get gene annotations from a Genome or MarchRProject object.

Get gene annotations from a Genome or MarchRProject object.

## Usage

``` r
# S3 method for class 'Genome'
get_gene_annotations(x, name = character(0), ...)

# S3 method for class 'MarchRProject'
get_gene_annotations(x, name = character(0), ...)
```

## Arguments

- x:

  (Genome or MarchRProject) The object to get gene annotations from.

- name:

  (character) The name of the gene annotations to retrieve. If not
  given, will first check for "transcripts" and then "genes".
