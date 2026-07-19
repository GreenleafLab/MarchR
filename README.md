# MarchR

## Multi-Assay Multi-Dataset Disk-Backed Analysis

MarchR is an R package for analyzing large-scale multi-omics datasets with disk-backed storage, built on top of [BPCells](https://github.com/bnprks/BPCells).  It provides object-oriented interfaces for managing genomic datasets containing matrices (gene expression, ATAC-seq), fragments (ATAC-seq), and associated metadata.

### Features

![MarchR features and workflow diagram](man/figures/MarchR_Diagram.svg)

### Installation

#### System requirements

- R >= 4.0.0
- A C++20-capable compiler (MarchR compiles C++ via Rcpp). On Linux use
  GCC >= 10 or Clang >= 11; on macOS install the Xcode command-line tools.
- The HDF5 C library, required by [BPCells](https://github.com/bnprks/BPCells):
  ```sh
  # Debian/Ubuntu
  sudo apt install libhdf5-dev

  # macOS
  brew install hdf5
  ```

#### Required dependencies

Installing MarchR from GitHub will install required dependencies:
```r
# install.packages("remotes")
remotes::install_github("GreenleafLab/MarchR")
```

#### Optional dependencies (feature-gated)

Many MarchR features are optional and their packages are only loaded on demand.
Install just the groups/packages you need.

From CRAN:

```r
install.packages(c(
  "harmony",      # batch correction / integration
  "uwot",         # UMAP embeddings
  "Rtsne",        # t-SNE embeddings
  "RcppHNSW",     # approximate KNN
  "igraph",       # graph-based clustering
  "circlize",     # heatmap color scales
  "patchwork",    # multi-panel plot composition
  "scattermore",  # fast embedding scatter plots
  "ggrepel",      # non-overlapping plot labels
  "Seurat",       # scRNA integration
  "MASS", "dplyr", "tidyr"
))
```

From Bioconductor:

```r
# install.packages("BiocManager")
BiocManager::install(c(
  "ComplexHeatmap",              # marker / enrichment heatmaps
  "chromVAR", "motifmatchr",     # TF motif deviations & matching
  "TFBSTools", "JASPAR2020",     # motif databases
  "BSgenome", "Biostrings",      # genome sequence access
  "BSgenome.Hsapiens.UCSC.hg19", # hg19 reference (swap for your genome)
  "GenomicRanges", "IRanges",
  "SummarizedExperiment", "S4Vectors"
))
```

From GitHub:

```r
# Curated motif sets used by motif enrichment / chromVAR
remotes::install_github("GreenleafLab/chromVARmotifs")
```

#### External tools

- **Peak calling** requires [MACS](https://github.com/macs3-project/MACS)
  (MACS3 preferred, MACS2 supported) on your `PATH`. Install via
  `pip install macs3`.

#### Development setup

To work on MarchR from a local clone, `package_setup_script.R` bootstraps a
development environment (dev tools + BPCells, then `devtools::load_all()`). Install the following libraries first:

```sh
# Debian/Ubuntu
sudo apt install libcurl4-openssl-dev libssl-dev libxml2-dev \
  libfontconfig1-dev libfreetype-dev libuv1-dev libharfbuzz-dev \
  libfribidi-dev libpng-dev libtiff-dev libjpeg-dev libwebp-dev

# macOS
brew install curl openssl libxml2 freetype fontconfig libuv harfbuzz \
  fribidi libpng libtiff jpeg webp
```

```r
source("package_setup_script.R")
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
Liu E, Abdi I. (2026). MarchR: Multi-Assay Multi-Dataset Disk-Backed Analysis.
R package version 0.0.1. https://github.com/GreenleafLab/MarchR
```
