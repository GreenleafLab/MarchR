# MarchR

<!-- badges: start -->
[![R-CMD-check](https://github.com/GreenleafLab/MarchR/workflows/R-CMD-check/badge.svg)](https://github.com/GreenleafLab/MarchR/actions)
<!-- badges: end -->

## Multi-Assay Multi-Dataset Disk-Backed Analysis

MarchR is an R package for analyzing large-scale multi-omics datasets with disk-backed storage, built on top of [BPCells](https://github.com/bnprks/BPCells). It provides object-oriented interfaces for managing genomic datasets containing matrices (gene expression, ATAC-seq), fragments (ATAC-seq), and associated metadata.

### Key Features

- **Disk-backed storage**: Handle datasets larger than memory using BPCells
- **Multi-assay support**: Integrate gene expression, ATAC-seq, and other omics data
- **Project-level organization**: Manage multiple related datasets together
- **Cell alignment**: Ensure consistent cell identities across matrices and fragments
- **Quality control**: Built-in QC metrics for matrices and fragments
- **Dimensionality reduction**: LSI, Iterative LSI, and Harmony integration
- **Feature selection**: Multiple strategies for identifying informative features

### Installation

Install the development version from GitHub:

```
# Install MarchR
remotes::install_github("GreenleafLab/MarchR")
```

### Quick Start

```r
library(dplyr)
library(MarchR)


# Create a new MarchR project
project <- MarchRProject()

# Add a genome to the project
project <- project %>% 
  set_gene_annotations() %>% 
  set_blacklist() %>% 
  set_chrom_sizes()

# Add matrices and fragments to datasets
rna_mat <- get_demo_mat(filter_qc = FALSE, subset = FALSE)
frags <- get_demo_frags(filter_qc = FALSE, subset = FALSE)
project <- project %>%
  add_matrix(rna_mat, dataset_name = "pbmc", mat_name = "RNA") %>%
  add_fragments(frags, dataset_name = "pbmc", frags_name = "ATAC")

# Run quality control
project <- project %>%
  qc_matrix() %>%
  qc_fragments() %>% 
  align_cells()

# Perform dimensionality reduction
project <- project %>%
  LSI(dataset_name = "pbmc", assay_name = "RNA", output_assay_name = "LSI")
# Get clusters
clusts <- BPCells::cluster_cells_graph(as.matrix(t(project[["LSI",]])))

# Add cell metadata to project
project <- project %>% add_cell_metadata_col(clusts, "RNA_Clusts", dataset_name = "pbmc")

head(get_cell_metadata(project, dataset_names = "pbmc", add_dataset_column = FALSE))

# Visualize project structure
project
```

### Core Architecture

MarchR is built around three main classes:

- **`MarchRProject`**: Top-level container for multiple datasets
- **`MarchRDataset`**: Single dataset containing aligned matrices, fragments, and metadata  
- **`Genome`**: Reference genome information and annotations

### Documentation

- [Getting Started Tutorial](articles/marchr_pbmc3k.html)
- [Function Reference](reference/index.html)
- [GitHub Repository](https://github.com/GreenleafLab/MarchR)

### Citation

If you use MarchR in your research, please cite:

```
Abdi, I. (2025). MarchR: Multi-Assay Multi-Dataset Disk-Backed Analysis. 
R package version 0.0.1. https://github.com/GreenleafLab/MarchR
```
