# Copyright 2025 BPCellsProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

user_data_dir <- file.path(
  tools::R_user_dir("BPcells", which = "data"),
  'test_data'
)


#' Create a small test project, with no datasets or assays.
#' @param add_genome (logical) Whether to provide hg38 genome,
#' with blacklist, chrom_sizes, and gene annotations
create_test_project <- function(add_genome = TRUE) {
  proj <- BPCellsProject()
  if (!add_genome) return(proj)
  time <- Sys.time()
  proj <- set_gene_annotations(proj, dir_name = user_data_dir)
  old <- Sys.time() - time
  time <- Sys.time()
  print("gene annotation time")
  print(old)
  proj <- set_blacklist(proj, dir_name = user_data_dir)
  old <- Sys.time() - time
  time <- Sys.time()
  print("blacklist time")
  print(old)
  proj <- set_chrom_sizes(proj, dir_name = user_data_dir)
  old <- Sys.time() - time
  time <- Sys.time()
  print('chrom size time')
  print(old)
  return(proj)
}

test_project <- create_test_project(add_genome = FALSE)
test_project_with_genome <- create_test_project()
