# MarchR

<!-- badges: start -->
[![R-CMD-check](https://github.com/GreenleafLab/MarchR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/GreenleafLab/MarchR/actions/workflows/R-CMD-check.yaml)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

## Multi-Assay Multi-Dataset Disk-Backed Analysis

MarchR is an R package for analyzing large-scale multi-omics datasets with disk-backed storage, built on top of [BPCells](https://github.com/bnprks/BPCells), and feature-rich [ArchR](https://github.com/GreenleafLab/ArchR) functionality. It provides object-oriented interfaces for managing genomic datasets containing matrices (gene expression, ATAC-seq), fragments (ATAC-seq), and associated metadata.

> **Public Beta.** MarchR is under active development and the API may change.
> Install a tagged release for reproducible analyses.

<hr>

![MarchR features and workflow diagram](man/figures/MarchR_Diagram.svg)
<hr>

## Installation

### Requirements

MarchR requires **R>=4.4.0**, a **C++20 compiler**, and the **HDF5 C library** for BPCells.

On Debian or Ubuntu, install the build tools and libraries needed to build
MarchR and its R dependencies from source.

```sh
sudo apt update
sudo apt install build-essential gfortran pkg-config \
  libhdf5-dev libcurl4-openssl-dev libpng-dev
```

On macOS, install the Xcode Command Line Tools and HDF5 via Homebrew.
On Apple Silicon, use arm64 builds of R and HDF5.
[BPCells installation guide](https://bnprks.github.io/BPCells/)

```sh
xcode-select --install
brew install hdf5
```

### Install MarchR

In R, install the beta release and its required packages. `remotes` installs
BPCells from GitHub and the other dependencies from CRAN and Bioconductor.

```r
install.packages(c("remotes", "BiocManager"), repos = "https://cloud.r-project.org")
options(repos = BiocManager::repositories())  # CRAN + Bioconductor
remotes::install_github("GreenleafLab/MarchR@v1.0.0")
```

Open a fresh R session to check that MarchR loads and can create a project.

```r
library(MarchR)
packageVersion("MarchR")
MarchRProject()
```


### Optional dependencies

Install the packages for the workflows you use.

```r
install.packages(c(
  "harmony",      # batch correction / integration
  "Seurat",       # RNA integration
  "Rtsne",        # t-SNE embeddings
  "ggseqlogo"     # motif sequence logos (plot_motif_logo)
))
```

Genomic ranges, motif analysis, and export packages are available from Bioconductor.

```r
BiocManager::install(c(
  "chromVAR", "motifmatchr",     # TF motif deviations & matching
  "TFBSTools", "JASPAR2020",     # motif databases
  "BSgenome", "Biostrings",      # genome sequence access
  "BSgenome.Hsapiens.UCSC.hg19",  # use the reference for your genome assembly
  "GenomicRanges", "IRanges",
  "SummarizedExperiment", "S4Vectors",
  "Rsamtools"                   # bgzip and Tabix export
))
```

Install curated motif sets from GitHub for motif enrichment or chromVAR.

```r
remotes::install_github("GreenleafLab/chromVARmotifs")
```

#### External tools

- **Peak calling** requires [MACS](https://github.com/macs3-project/MACS)
  (MACS3 preferred, MACS2 supported) on your `PATH`. Install via
  `pip install macs3`.

#### Troubleshooting large Leiden graphs

If Leiden clustering with igraph 2.3.4 fails with a memory allocation error
on a large dataset, install igraph 2.2.2 and restart R before loading MarchR.
[Upstream igraph fix](https://github.com/igraph/rigraph/pull/2627)

```r
remotes::install_version("igraph", version = "2.2.2")
```

#### Development setup

To work on MarchR from a local clone, install the system requirements and run
the setup script from the repository root.

```r
source("package_setup_script.R")
```

### Core Architecture

MarchR is built around three main classes:

- **`MarchRProject`**: Top-level container managing multiple datasets, genome annotations, dimensionality reductions, and analysis results
- **`MarchRDataset`**: Single dataset containing aligned matrices, fragments, cell metadata, QC results, and doublet scores
- **`Genome`**: Reference genome information - chromosome sizes, gene/transcript annotations, blacklist regions

### Documentation

- [Hematopoiesis tutorial](vignettes/marchr_hematopoiesis.Rmd) for a first scATAC-seq analysis
- [Multiome tutorial](vignettes/marchr_multiome.Rmd) for joint ATAC and RNA analysis (work in progress)
- [Function documentation](man/)
- [Release notes](NEWS.md)

Developers can build and preview the rendered tutorials and function reference locally.

```r
install.packages("pkgdown")
pkgdown::build_site()
pkgdown::preview_site()
```

The first tutorial build downloads the hematopoiesis fragment files and runs the complete analysis.

### Feedback

Report beta bugs and installation problems on GitHub. Include the command that
failed, the full error, and the output of `sessionInfo()`.
[MarchR issues](https://github.com/GreenleafLab/MarchR/issues)

### Citation

If you use MarchR in your research, please cite:

```
Liu E, Abdi I. (2026). MarchR: Multi-Assay Multi-Dataset Disk-Backed Analysis.
R package version 1.0.0. https://github.com/GreenleafLab/MarchR
```
