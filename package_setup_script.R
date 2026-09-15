#!/usr/bin/env Rscript
install.packages(c("devtools", "BiocManager"), repos = "https://cloud.r-project.org")
options(repos = BiocManager::repositories())
devtools::install_deps(dependencies = TRUE, upgrade = "never")
devtools::load_all(".")
