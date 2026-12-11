# Performance Benchmarks

These performance benchmarks compare MarchR’s single-cell ATAC analysis
workflow with ArchR (Granja *et al.*, 2021), given identical compute
resources and matched parameters. We analyzed an 817,477-cell fetal
atlas, the Human Development Multiomic Atlas (HDMA; Liu *et al.*, 2026),
with both tools, from importing the fragment files to downstream
analyses, and timed and benchmarked each step. The sections below cover
each part of the analysis and how both tools scale across dataset sizes
and compute resources.

These numbers are just a snapshot of tool performance as of December
2026, so we encourage you to check performance on your own datasets with
the latest versions of all software packages to get the most up-to-date
results. See [Efficiency
Tips](https://greenleaflab.github.io/MarchR/articles/efficiency_tips.md)
for more information on how to optimize MarchR for your analyses.

## Test System

|  |  |
|:---|:---|
| CPU | 16 of 32 cores (AMD EPYC 7502), on a node of Stanford’s Sherlock cluster |
| Memory | Allocation of 120 GB (DDR4) |
| Storage | Sherlock’s shared filesystem (Lustre). Local SSD total time fluctuation is \<3%. |
| Dataset | [Human Development Multiomic Atlas](https://github.com/GreenleafLab/HDMA) (Liu *et al.*, 2026): hg38, 12 organs, 74 samples, 817,477 cells, 272 GB of gzipped fragment files |

## Importing, QC, and storing fragments

[`import_fragments_10x()`](https://greenleaflab.github.io/MarchR/reference/import_fragments_10x.md)
reads each sample’s 10x `fragments.tsv.gz` file, keeps the listed cells,
and writes the fragments in BPCells’ compressed format.
[`qc_fragments()`](https://greenleaflab.github.io/MarchR/reference/qc_fragments.md)
then computes each cell’s fragment count and TSS enrichment. BPCells’
bitpacking compression is compact enough to keep fragments sorted by
genome position, so a file can be written as it is read. ArchR instead
re-sorts the fragments by cell ([BPCells benchmarks: Fragment
alignments](https://bnprks.github.io/BPCells/articles/web-only/benchmarks.html#fragment-alignments-atac)).
Both functions process one sample per worker on total 16 threads.

![](benchmarks_files/figure-html/fig-import-1.png)

**Figure 1.** Importing all 74 fragment files (272 GB, gzipped) and
computing per-cell QC metrics, with 16 threads. *Disk storage* is the
size of MarchR’s fragment files or ArchR’s Arrow files.

MarchR imported the fragments and ran QC in 25 min, 7.7× faster than
ArchR. Its peak memory was 3.6× lower, and its fragment files take 2.0×
less disk space than ArchR’s Arrow files.

## Building feature matrices

[`add_tile_matrix()`](https://greenleaflab.github.io/MarchR/reference/add_tile_matrix.md)
counts Tn5 insertions in 500-bp tiles across the genome and
[`add_gene_score_matrix()`](https://greenleaflab.github.io/MarchR/reference/add_gene_score_matrix.md)
estimates each gene’s activity from local accessiblity, replicating
ArchR’s functionality. BPCells computes both from the fragments on a
single thread ([BPCells benchmarks: ATAC-seq overlap
calculations](https://bnprks.github.io/BPCells/articles/web-only/benchmarks.html#atac-seq-overlap-calculations)).
By default, MarchR builds the matrices one sample at a time. With
`threads = n`, it builds up to *n* samples at once, drastically
decreasing runtime, but with greater memory overhead.

![](benchmarks_files/figure-html/fig-matrices-1.png)

**Figure 2.** Building the tile matrix and gene scores for all 817,477
cells with 16 threads. *MarchR* builds one sample at a time (the
default); *MarchR (parallelized matrix build)* builds up to 16 at once.

With the default, MarchR’s two matrix steps took 54 min, and the tile
matrix peaked at 5.0 GB. ArchR took 30 min with 16 threads, and its tile
matrix peaked at 36.7 GB. Built in parallel, MarchR’s matrices took 9.5
min with a 35.5 GB peak.

Because MarchR splits matrix building by dataset, more threads help only
up to the number of samples. **Figure 3** shows a 93,680-cell subset
with 7 samples.

![](benchmarks_files/figure-html/fig-par-1.png)![](benchmarks_files/figure-html/fig-par-2.png)

**Figure 3.** Benchmarks for combined tile matrix and gene scores
operations on 93,680 cells (7 samples), by number of threads. With
default settings, MarchR builds one sample at a time (regardless of
thread count), noting a constant runtime and memory usage. Built in
parallel, MarchR runs one worker/thread per sample (same as ArchR), so
performance plateaus at 7 samples. Each extra worker added about 2 GB of
peak memory.

Set `threads` to at most the number of samples, and allow about 2 GB of
free memory for each worker. On this subset, MarchR’s default of one
sample at a time (5.5 min) was already faster than ArchR on 16 threads
(7.4 min). Simplu adding `threads` may not be most optimal for your
use-case.

Show the numbers

| Threads |  MarchR | MarchR (parallelized matrix build) |    ArchR |
|--------:|--------:|-----------------------------------:|---------:|
|       1 | 5.5 min |                            5.5 min |        – |
|       2 | 5.5 min |                            3.5 min |   18 min |
|       4 | 5.5 min |                            2.3 min | 10.0 min |
|       8 | 5.5 min |                            1.7 min |  7.4 min |
|      16 | 5.5 min |                            1.7 min |  7.4 min |

Wall time, tile matrix and gene scores {.table}

| Threads | MarchR | MarchR (parallelized matrix build) |   ArchR |
|--------:|-------:|-----------------------------------:|--------:|
|       1 | 4.1 GB |                             4.1 GB |       – |
|       2 | 4.1 GB |                             5.6 GB |  4.8 GB |
|       4 | 4.1 GB |                             9.7 GB |  7.6 GB |
|       8 | 4.1 GB |                            15.8 GB | 11.4 GB |
|      16 | 4.1 GB |                            15.8 GB | 11.1 GB |

Peak memory {.table}

## Doublets, dimensionality reduction and clustering

[`add_doublet_scores()`](https://greenleaflab.github.io/MarchR/reference/add_doublet_scores.md)
scores each cell against simulated doublets.
[`IterativeLSI()`](https://greenleaflab.github.io/MarchR/reference/IterativeLSI.md)
reduces the tile matrix to a low-dimensional embedding,
[`add_clusters()`](https://greenleaflab.github.io/MarchR/reference/add_clusters.md)
groups the cells with the Leiden/Louvain algorithms, and
[`add_umap()`](https://greenleaflab.github.io/MarchR/reference/add_umap.md)
computes a 2-D layout for embedding plotting. These steps are core to
scATAC-seq analysis and run on matrices that BPCells streams from disk.
Memory primarily depends on analysis cell-count and execution speed
tends to scale with the number of non-zero entries in a matrix ([BPCells
benchmarks: RNA-seq normalization +
PCA](https://bnprks.github.io/BPCells/articles/web-only/benchmarks.html#rna-seq-normalization-pca)).

![](benchmarks_files/figure-html/fig-analysis-1.png)

**Figure 4.** Doublet scoring, Iterative LSI, clustering and UMAP on all
817,477 cells with 16 threads. These steps are the same in both MarchR
variants.

Iterative LSI peaked at 13.3 GB in MarchR, compared with 54.6 GB in
ArchR, where it was the most memory-hungry step of the analysis.
Clustering took 12 min in MarchR and 156 min in ArchR. Doublet scoring
took 130 min and 185 min.

## Scaling benchmarks

We ran the whole analysis, from building the feature matrices to UMAP,
on growing subsets of the atlas, adding whole samples in one fixed
random order, from 9,402 to 817,477 cells.

![](benchmarks_files/figure-html/fig-ladder-1.png)![](benchmarks_files/figure-html/fig-ladder-2.png)

**Figure 5.** The whole analysis on growing subsets of the atlas, with
16 threads. Both axes of the time plot use a log scale.

MarchR was faster than ArchR at every size, and its memory grew more
slowly: from 3.6 GB to 17.2 GB, while ArchR’s grew from 16.0 GB to 54.6
GB.

Show the numbers

|   Cells |  MarchR |   ArchR |
|--------:|--------:|--------:|
|   9,402 | 2.8 min | 7.5 min |
|  56,761 |  12 min |  24 min |
|  93,680 |  20 min |  34 min |
| 250,481 |   1.0 h |   1.4 h |
| 495,976 |   2.1 h |   2.9 h |
| 817,477 |   3.6 h |   6.6 h |

Wall time, whole analysis {.table}

|   Cells |  MarchR |   ArchR |
|--------:|--------:|--------:|
|   9,402 |  3.6 GB | 16.0 GB |
|  56,761 |  4.1 GB | 19.9 GB |
|  93,680 |  4.7 GB | 23.6 GB |
| 250,481 |  7.0 GB | 32.0 GB |
| 495,976 | 10.4 GB | 40.2 GB |
| 817,477 | 17.2 GB | 54.6 GB |

Peak memory {.table}

## Multithreading

We ran the whole analysis on the 93,680-cell subset with 1 to 16
threads, set with
[`set_threads()`](https://greenleaflab.github.io/MarchR/reference/set_threads.md)
in MarchR and `addArchRThreads()` in ArchR.

![](benchmarks_files/figure-html/fig-threads-1.png)![](benchmarks_files/figure-html/fig-threads-2.png)

**Figure 6.** The whole analysis on 93,680 cells by number of threads.
ArchR was not run on 1 thread (due to cluster runtime limitations of
running replicates). ArchR builds its tile matrix and gene scores one
sample per thread, so with 7 samples those two steps were no faster on
16 threads than on 8.

From 1 to 16 threads, MarchR’s time fell from 44 min to 20 min, while
its peak memory stayed between 4.1 GB and 4.7 GB. ArchR’s time fell from
53 min on 2 threads to 34 min on 16, while its peak memory rose from 7.7
GB to 23.6 GB.

Steps that split their arithmetic across threads gained the most: going
from 1 to 16 threads made Iterative LSI 4.0× faster (5.7 min to 1.4 min)
and UMAP 5.2× faster (4.5 min to 0.9 min), while their peak memory rose
by less than 1 GB. Clustering (1.1 min to 1.0 min) took about the same
time on any number of threads, as did the tile matrix and gene scores at
their default `threads = 1` (see [Efficiency
Tips](https://greenleaflab.github.io/MarchR/articles/efficiency_tips.html#how-each-step-uses-threads)).

Show the numbers

| Threads | MarchR |  ArchR |
|--------:|-------:|-------:|
|       1 | 44 min |      – |
|       2 | 31 min | 53 min |
|       4 | 26 min | 40 min |
|       8 | 23 min | 35 min |
|      16 | 20 min | 34 min |

Wall time, whole analysis {.table}

| Threads | MarchR |   ArchR |
|--------:|-------:|--------:|
|       1 | 4.1 GB |       – |
|       2 | 4.2 GB |  7.7 GB |
|       4 | 4.3 GB | 10.3 GB |
|       8 | 4.5 GB | 14.5 GB |
|      16 | 4.7 GB | 23.6 GB |

Peak memory {.table}

## Summary

![](benchmarks_files/figure-html/fig-overview-1.png)

**Figure 7.** MarchR and ArchR on the full atlas (74 samples, 817,477
cells), with a maximum of 16 threads. **a**, Importing the fragment
files and computing per-cell QC metrics: wall time, peak memory and the
size of the imported fragments on disk. **b**, Each step of the analysis
that follows import, from building the feature matrices to UMAP. By
default, MarchR builds the tile matrix and gene scores one sample at a
time; the lighter bars (\*) show them built in parallel with
`threads = 16`, and their fold changes compare ArchR with those bars.
**c, d**, Time and peak memory of the whole analysis on growing subsets
of the atlas. **e, f**, The same on a 93,680-cell subset of 7 samples,
with 1 to 16 threads; shaded bands span the 3 repeats.

## References

- Granja JM, Corces MR, Pierce SE, *et al.* ArchR is a scalable software
  package for integrative single-cell chromatin accessibility analysis.
  *Nature Genetics* 53, 403–411 (2021).
  [doi:10.1038/s41588-021-00790-6](https://doi.org/10.1038/s41588-021-00790-6)
- Liu BB, Jessa S, Kim SH, *et al.* Multiomics and deep learning dissect
  regulatory syntax in human development. *Nature* 653, 1240–1253
  (2026).
  [doi:10.1038/s41586-026-10326-9](https://doi.org/10.1038/s41586-026-10326-9)
- Parks B, Greenleaf WJ. Scalable high-performance single cell data
  analysis with BPCells. *bioRxiv* (2025).
  [doi:10.1101/2025.03.27.645853](https://doi.org/10.1101/2025.03.27.645853)

## Update log

- December 2026: first version (MarchR 1.0.1, ArchR 1.0.3).
