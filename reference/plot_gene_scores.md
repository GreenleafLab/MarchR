# Plot gene scores on a UMAP embedding

Extracts gene scores, optionally applies MAGIC imputation and log2
transformation, then delegates rendering to
[`plot_embedding`](https://greenleaflab.github.io/MarchR/reference/plot_embedding.md).

## Usage

``` r
plot_gene_scores(x, ...)

# S3 method for class 'MarchRProject'
plot_gene_scores(
  x,
  genes,
  embedding = "UMAP",
  assay_name = "GeneScoreMatrix",
  impute = TRUE,
  log_transform = TRUE,
  limits = NULL,
  patchwork = FALSE,
  verbose = getOption("MarchR.verbose", FALSE),
  ...
)
```

## Arguments

- x:

  (MarchRProject) Project with embeddings and gene scores.

- ...:

  Passed to
  [`plot_embedding`](https://greenleaflab.github.io/MarchR/reference/plot_embedding.md)
  (e.g. `plot_as`, `colors_continuous`, `size`, `rastr`, `quant_cut`).

- genes:

  (character) Gene names to plot.

- embedding:

  (character) Embedding prefix. Default `"UMAP"`.

- assay_name:

  (character) Gene score assay. Default `"GeneScoreMatrix"`.

- impute:

  (logical) Apply MAGIC imputation if weights available. Default TRUE.

- log_transform:

  (logical) Apply `log2(x + 1)`. Default TRUE.

- limits:

  Absolute value clipping: `c(min, max)` or `"range"`.

- patchwork:

  (logical) Returns multi-gene output as patchwork object if TRUE.
  Default FALSE.

- verbose:

  (logical) Print progress messages. Default
  `getOption("MarchR.verbose", FALSE)`.

## Value

A named list of ggplot objects, keyed by gene name.

## Details

Default `colors_continuous` is `palette_continuous("blueYellow")`.
Override via `...`.

**ArchR correspondence**:
`plotEmbedding(colorBy = "GeneScoreMatrix", imputeWeights = getImputeWeights(proj))`

## See also

[`plot_embedding`](https://greenleaflab.github.io/MarchR/reference/plot_embedding.md),
[`add_gene_score_matrix`](https://greenleaflab.github.io/MarchR/reference/add_gene_score_matrix.md),
[`impute_matrix`](https://greenleaflab.github.io/MarchR/reference/impute_matrix.md)
