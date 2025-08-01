#!/usr/bin/env Rscript
pkgs <- c(
  "devtools",
  "Rcpp",
  "assertthat",
  "magrittr",
  "tibble",
  "dplyr",
  "purrr",
  "rlang",
  "Matrix"
)
install.packages(pkgs, repos = "https://cloud.r-project.org")

# Install BPCells from the GitHub branch
devtools::install_github(
  "bnprks/BPCells",
  ref = "ia/partials-and-clustering-changes"
)

# Install BPCellsProjects from the local directory (adjust path if needed)
devtools::install_local(".", dependencies = TRUE)
