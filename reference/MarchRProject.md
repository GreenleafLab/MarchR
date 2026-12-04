# Create a MarchR project

`MarchRProject()` is the top-level container for one or more
[`MarchRDataset()`](https://greenleaflab.github.io/MarchR/reference/MarchRDataset.md)
objects plus their shared genome, dimensional reductions, metadata, and
analysis results.

## Usage

``` r
MarchRProject(
  dir = tempdir(),
  genome = Genome(),
  datasets = list(),
  feature_metadata = list(),
  dim_reductions = list(),
  embeddings = list(),
  marker_results = list(),
  group_coverages = list(),
  peak_set = NULL,
  peak_annotations = list(),
  background_peaks = NULL,
  kmer_bias = list(),
  impute_weights = NULL,
  co_accessibility = NULL,
  peak2gene_links = NULL,
  threads = numeric(0)
)
```

## Arguments

- dir:

  Directory used for disk-backed project artifacts. Defaults to
  [`tempdir()`](https://rdrr.io/r/base/tempfile.html) for
  temporary/example projects.

- genome:

  A
  [`Genome()`](https://greenleaflab.github.io/MarchR/reference/Genome.md)
  object shared by the project.

- datasets:

  A named list of
  [`MarchRDataset()`](https://greenleaflab.github.io/MarchR/reference/MarchRDataset.md)
  objects.

- feature_metadata:

  A named list of per-assay feature metadata.

- dim_reductions:

  A named list of fitted dimensional-reduction objects.

- embeddings:

  A named project-level registry of fitted embedding models.

- marker_results:

  A named list of marker-analysis results.

- group_coverages:

  A named list of pseudobulk group coverages.

- peak_set:

  A peak-set data frame or `NULL`.

- peak_annotations:

  A named list of peak annotations.

- background_peaks:

  A background-peak matrix, a `MarchRBinBackground` bins list, or
  `NULL`.

- kmer_bias:

  A named list of k-mer bias results.

- impute_weights:

  Imputation weights or `NULL`.

- co_accessibility:

  A co-accessibility result data frame or `NULL`.

- peak2gene_links:

  A peak-to-gene result data frame or `NULL`.

- threads:

  Optional project-level thread setting. Use
  [`set_threads()`](https://greenleaflab.github.io/MarchR/reference/set_threads.md)
  for the session-global default.

## Value

A validated object of class `MarchRProject`.

## Details

Supply a durable `dir` for real analyses. The default
[`tempdir()`](https://rdrr.io/r/base/tempfile.html) is useful for
examples and tests, but its contents can disappear when the R session
ends. Use
[`save_project()`](https://greenleaflab.github.io/MarchR/reference/save_project.md)
to create a self-contained saved project.

## See also

[`insert_dataset()`](https://greenleaflab.github.io/MarchR/reference/insert_dataset.md),
[`save_project()`](https://greenleaflab.github.io/MarchR/reference/save_project.md),
[`load_project()`](https://greenleaflab.github.io/MarchR/reference/load_project.md)

Other core classes:
[`Genome`](https://greenleaflab.github.io/MarchR/reference/Genome.md),
[`MarchRDataset()`](https://greenleaflab.github.io/MarchR/reference/MarchRDataset.md)

## Examples

``` r
project_dir <- tempfile("marchr-project-")
dir.create(project_dir)
project <- MarchRProject(dir = project_dir)
project <- insert_dataset(project, dataset_name = "sample1")
project
#> MarchRProject Object
#> Directory: /tmp/RtmprP1Ws4/marchr-project-1b04447bbb721
#> 1 Dataset:
#>   sample1:
#>     0 cells: 
#> All datasets aligned.
#> Empty genome object
```
