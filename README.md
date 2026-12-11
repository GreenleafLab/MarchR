<h1 align="center"><a href="https://greenleaflab.github.io/MarchR/"><img src="man/figures/MarchR_Logo.svg" alt="MarchR" width="350"></a></h1>

<!-- badges: start -->
[![R-CMD-check](https://github.com/GreenleafLab/MarchR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/GreenleafLab/MarchR/actions/workflows/R-CMD-check.yaml)
[![GitHub release](https://img.shields.io/github/v/release/GreenleafLab/MarchR)](https://github.com/GreenleafLab/MarchR/releases/latest)
[![docs](https://img.shields.io/badge/docs-pkgdown-blue.svg)](https://greenleaflab.github.io/MarchR/)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

## Multi-Modal Multi-Dataset Disk-Backed Analysis

MarchR is feature-rich R package for large-scale single-cell multi-omic processing and analysis. Built on top of [BPCells](https://github.com/bnprks/BPCells) disk-backed streaming and extended [ArchR](https://github.com/GreenleafLab/ArchR) functionality. It provides user-friendly object-oriented interfaces for managing genomic datasets, matrices, fragments, and associated metadata.


> **Public Beta.** MarchR is under active development and the API may change.
> Install a tagged release for reproducible analyses.

<hr>

<img src="man/figures/MarchR_Diagram.svg" alt="MarchR features and workflow diagram">
<hr>

## Installation

### Requirements

- **R>=4.4.0**
- **C++20 compiler**
- **HDF5 C library** for BPCells.

<details>
<summary><b>Debian / Ubuntu Linux</b></summary>

On Debian or Ubuntu, install the build tools and libraries needed to build
MarchR and its R dependencies from source.

```sh
sudo apt update
sudo apt install build-essential gfortran pkg-config \
  libhdf5-dev libcurl4-openssl-dev libpng-dev
```

</details>

<details>
<summary><b>macOS</b></summary>

On macOS, install the Xcode Command Line Tools and HDF5 via Homebrew.
On Apple Silicon, use arm64 builds of R and HDF5.
[BPCells installation guide](https://bnprks.github.io/BPCells/)

```sh
xcode-select --install
brew install hdf5
```

</details>

### Install MarchR

In R, install the beta release and its required packages. `remotes` installs
BPCells from GitHub and the other dependencies from CRAN and Bioconductor.

```r
install.packages(c("remotes", "BiocManager"), repos = "https://cloud.r-project.org")
options(repos = BiocManager::repositories())  # CRAN + Bioconductor
remotes::install_github("GreenleafLab/MarchR@v1.0.1")
```

Open a fresh R session to check that MarchR loads and can create a project.

```r
library(MarchR)
packageVersion("MarchR")
MarchRProject()
```


### Optional dependencies

Install the packages for the workflows you use.

<b>Optional R packages</b>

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

</details>

### External tools

- **Peak calling** requires [MACS](https://github.com/macs3-project/MACS)
  (MACS3 preferred, MACS2 supported) on your `PATH`. Install via
  `pip install macs3`.

## Troubleshooting

### Known Issues
<details>
<summary><b>igraph 2.3.4 - Leiden clustering fails with a memory allocation error on a large dataset</b></summary>

If Leiden clustering with igraph 2.3.4 fails with a memory allocation error
on a large dataset, install igraph 2.2.2 and restart R before loading MarchR.
[Upstream igraph fix](https://github.com/igraph/rigraph/pull/2627)

```r
remotes::install_version("igraph", version = "2.2.2")
```

</details>


### Feedback

Report beta bugs and installation problems on GitHub. Include the command that
failed, the full error, and the output of `sessionInfo()`.
[MarchR issues](https://github.com/GreenleafLab/MarchR/issues)


## Documentation

- [Hematopoiesis Tutorial](https://greenleaflab.github.io/MarchR/articles/marchr_hematopoiesis.html) for a first scATAC-seq analysis
- [Multiome Tutorial](https://greenleaflab.github.io/MarchR/articles/marchr_multiome.html) for joint ATAC and RNA analysis
- [Function Documentation](https://greenleaflab.github.io/MarchR/reference/index.html)
- [Release Notes](https://greenleaflab.github.io/MarchR/news/index.html)

### Citation

If you use MarchR in your research, please cite:

```
Liu ESX, Abdi I, Granja JM, Corces MR, Greenleaf WJ (2026). MarchR: Multi-Assay
Multi-Dataset Disk-Backed Analysis. R package version 1.0.1. https://greenleaflab.github.io/MarchR/
```
