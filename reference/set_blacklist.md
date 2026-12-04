# Add a blacklist to an object

Add a blacklist to an object

## Usage

``` r
# S3 method for class 'Genome'
set_blacklist(x, genome = "hg38", name = "blacklist", dir_name = character(0))

# S3 method for class 'MarchRProject'
set_blacklist(x, genome = "hg38", name = "blacklist", dir_name = character(0))
```

## Arguments

- x:

  (Genome or MarchRProject) The object to add the blacklist to.

- genome:

  (character) The genome assembly to use. Default is "hg38".

- name:

  (character) The name of the blacklist. Default is "blacklist".

- dir_name:

  (character) The directory where the blacklist file is stored. If not
  provided, defaults to a temporary directory.

- ...:

  Additional arguments for future extensibility.
