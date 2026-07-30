#!/usr/bin/env Rscript
pkgs <- c(
  "devtools",
  "BiocManager",
  "Rcpp",
  "RcppAnnoy",
  "RcppHNSW",
  "assertthat",
  "circlize",
  "ggplot2",
  "igraph",
  "magrittr",
  "MASS",
  "patchwork",
  "tibble",
  "dplyr",
  "purrr",
  "rlang",
  "Matrix",
  "scales",
  "Seurat",
  "uwot"
)
install.packages(pkgs, repos = "https://cloud.r-project.org")

BiocManager::install("ComplexHeatmap", ask = FALSE, update = FALSE)

# Install BPCells from the GitHub branch
devtools::install_github(
  "bnprks/BPCells/r"
)

# Load MarchR from the local directory (adjust path if needed)
devtools::load_all(".", dependencies = TRUE)
