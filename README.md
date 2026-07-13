# MarchR

## Multi-Assay Multi-Dataset Disk-Backed Analysis

MarchR is an R package for analyzing large-scale multi-omics datasets with disk-backed storage, built on top of [BPCells](https://github.com/bnprks/BPCells).  It provides object-oriented interfaces for managing genomic datasets containing matrices (gene expression, ATAC-seq), fragments (ATAC-seq), and associated metadata.

### Features
*TODO: I will make this into a diagram soon...*

- **Disk-backed storage**: Handle datasets larger than memory using BPCells' on-disk matrix and fragment backends
- **Multi-assay support**: Integrate gene expression, ATAC-seq, and other omics data within a unified project
- **Project persistence**: Save and load self-contained, disk-backed projects
- **Quality control**: Per-cell QC for matrices (read depth, feature prevalence) and fragments (TSS enrichment, fragment size)
- **Doublet detection**: Simulation-based doublet scoring with filtering
- **Dimensionality reduction**: LSI, Iterative LSI, and PCA with projection support for new data
- **Batch correction**: Harmony integration for multi-sample experiments
- **Clustering**: Graph-based clustering with outlier reassignment and cluster merging
- **Embeddings**: UMAP and t-SNE for single-cell visualization
- **Gene scores**: Gene activity and tile matrices computed from ATAC fragments
- **Marker detection**: Differential marker testing with bias-matched background selection
- **Imputation**: MAGIC diffusion-based imputation for smoothing sparse signals
- **scRNA integration**: Align scATAC gene scores to an scRNA reference for cross-modality label and expression transfer
- **Module scores**: Gene-set signature scoring across cells
- **Pseudobulk replicates**: Group coverages for reproducible, replicate-aware downstream analysis
- **Peak calling**: Pseudobulk reproducible peak sets with MACS2 integration
- **Motif and feature enrichment**: Hypergeometric enrichment of motifs and peak annotations in marker peaks, with bias-matched backgrounds
- **ChromVAR deviations**: Per-cell TF motif accessibility deviations with variable-deviation ranking
- **Footprinting**: Tn5 bias-corrected TF footprinting
- **Visualization**: Embedding plots, marker heatmaps, genome browser tracks, TSS profiles, enrichment heatmaps, and ArchR-style themes

### Installation

Install the development version from GitHub:

```r
remotes::install_github("GreenleafLab/MarchR")
```

### Quick Start

```r
library(MarchR)

# Create a project with genome annotations
proj <- MarchRProject() %>%
  set_gene_annotations() %>%
  set_blacklist() %>%
  set_chrom_sizes()

# Add matrices and fragments
rna_mat <- get_demo_mat(filter_qc = FALSE, subset = FALSE)
frags <- get_demo_frags(filter_qc = FALSE, subset = FALSE)
proj <- proj %>%
  add_matrix(rna_mat, dataset_name = "pbmc", mat_name = "RNA") %>%
  add_fragments(frags, dataset_name = "pbmc", frags_name = "ATAC")

# Fragment QC plots
proj <- qc_fragments(proj) %>%
  align_cells()
plot_tss_scatter(proj) + plot_fragment_length(proj)

# Dimensionality reduction and clustering
proj <- LSI(proj, dataset_name = "pbmc", assay_name = "RNA") %>%
  add_umap() %>%
  add_clusters()

# Visualize clusters and project structure
plot_embedding(proj, col_name = "clusters", size=1)
print(proj)
```

### Core Architecture

MarchR is built around three main classes:

- **`MarchRProject`**: Top-level container managing multiple datasets, genome annotations, dimensionality reductions, and analysis results
- **`MarchRDataset`**: Single dataset containing aligned matrices, fragments, cell metadata, QC results, and doublet scores
- **`Genome`**: Reference genome information - chromosome sizes, gene/transcript annotations, blacklist regions

### Documentation

- [Getting Started Tutorial](articles/marchr_hematopoiesis.html) - Hematopoiesis scATAC-seq workflow
- [Function Reference](reference/index.html)
- [GitHub Repository](https://github.com/GreenleafLab/MarchR)

### Citation

If you use MarchR in your research, please cite:

```
Abdi, I. (2025). MarchR: Multi-Assay Multi-Dataset Disk-Backed Analysis.
R package version 0.0.1. https://github.com/GreenleafLab/MarchR
```
