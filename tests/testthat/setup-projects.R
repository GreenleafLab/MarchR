# Copyright 2025 MarchRProjects contributors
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
create_demo_project <- function(add_genome = TRUE) {
  proj <- MarchRProject()
  if (!add_genome) {
    return(proj)
  }
  proj <- set_gene_annotations(proj, dir_name = user_data_dir)
  proj <- set_blacklist(proj, dir_name = user_data_dir)
  proj <- set_chrom_sizes(proj, dir_name = user_data_dir)
  return(proj)
}

demo_project <- create_demo_project(add_genome = FALSE)
# demo_project_with_genome <- create_demo_project()
