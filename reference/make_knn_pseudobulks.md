# Build low-overlap KNN metacell groups from an embedding

Samples anchor cells, finds each anchor's k nearest neighbors in
`embedding`, then greedily drops groups that overlap an already accepted
group by more than `floor(overlap_cutoff * k)` cells.

## Usage

``` r
make_knn_pseudobulks(
  embedding,
  knn_iteration = 500L,
  k = 100L,
  overlap_cutoff = 0.8,
  knn_method = knn_hnsw(),
  seed = 1L,
  verbose = getOption("MarchR.verbose", FALSE)
)
```

## Arguments

- embedding:

  (matrix) Cells x dims embedding; rownames are cell names.

- knn_iteration:

  (integer) Anchor cells to sample. Default 500L.

- k:

  (integer) Neighbors per anchor (cells per group). Default 100L.

- overlap_cutoff:

  (numeric) Drop a group sharing more than `floor(overlap_cutoff * k)`
  cells with any accepted group. Default 0.8.

- knn_method:

  (function) KNN engine (BPCells partial-app). Default
  [`knn_hnsw()`](https://bnprks.github.io/BPCells/reference/knn.html).

- seed:

  (integer) Random seed for anchor sampling. Default 1L.

- verbose:

  (logical) Print progress messages. Default
  `getOption("MarchR.verbose", FALSE)`.

## Value

A list of character vectors (cell names per accepted group).

## Details

Mirrors ArchR's random-KNN aggregation (`.computeKNN` +
`determineOverlapCpp`); uses BPCells `knn_hnsw` (approximate NN) in
place of ArchR's exact `nabor::knn`.
