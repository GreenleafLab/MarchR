# Copyright 2025 BPCellsProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

########################################################################
# Genome Definition
########################################################################
new_Genome <- function(
  chromosome_size = list(),
  annotations = list(),
  sequence = character(0)
) {
  genome_object <- list(
    chromosome_size = chromosome_size,
    annotations = annotations,
    sequence = sequence
  )
  return(structure(genome_object, class = c("Genome")))
}

validate_Genome <- function(x) {
  # Check chromosome_size
  chromosome_size <- x$chromosome_size
  assert_for(x$chromosome_size, "numeric")
  if (length(x$chromosome_size) > 0) {
    assertthat::assert_that(!is.null(names(x$chromosome_size)))
    assertthat::assert_that(all(x$chromosome_size > 0))
  }
  return(x)
}

Genome <- function(
  chromosome_size = list(),
  annotations = list(),
  sequence = character(0)
) {
  genome_object <- new_Genome(chromosome_size, annotations, sequence)
  return(validate_Genome(genome_object))
}

#' @export
print.Genome <- function(x, ...) {
  cat("Genome object: \n")
  if (length(x$chromosome_size) > 0) {
    cat("\t Chromosomes: \n")
    cat(pretty_print_vector(
      unique(x$genome$chromosome_size$chr),
      prefix = "\t\t "
    ))
    cat("\n")
  }
  if (length(x$annotations) > 0) {
    cat("\t Annotation names: \n")
    cat(pretty_print_vector(
      names(x$annotations),
      prefix = "\t\t "
    ))
    cat("\n")
  }
  if (length(x$sequence) > 0) {
    cat("\t Sequence: \n")
    cat(paste0("\t ", x$sequence))
    cat("\n")
  }
}

########################################################################
# BPCellsDataset Definition
########################################################################
new_BPCellsDataset <- function(
  matrices = list(),
  fragments = list(),
  cell_metadata = NULL,
  qc_frags = list(),
  qc_matrices = list()
) {
  dataset_object <- list(
    matrices = matrices,
    fragments = fragments,
    cell_metadata = cell_metadata,
    qc_frags = qc_frags,
    qc_matrices = qc_matrices,
    cells_matching = TRUE
  )
  return(structure(dataset_object, class = c("BPCellsDataset")))
}

validate_BPCellsDataset <- function(x) {
  x
}

BPCellsDataset <- function(
  matrices = list(),
  fragments = list(),
  cell_metadata = NULL,
  qc_frags = list(),
  qc_matrices = list()
) {
  bpcells_dataset_object <- new_BPCellsDataset(
    matrices = matrices,
    fragments = fragments,
    cell_metadata = cell_metadata,
    qc_frags = qc_frags,
    qc_matrices = qc_matrices
  )
  return(validate_BPCellsDataset(bpcells_dataset_object))
}

########################################################################
# BPCellsProject Definition
########################################################################
new_BPCellsProject <- function(
  dir,
  genome = Genome(),
  datasets = list(),
  feature_metadata = list(),
  threads = numeric(0)
) {
  project_object <- list(
    dir = dir,
    genome = genome,
    datasets = datasets,
    feature_metadata = feature_metadata,
    project_attr = list(
      threads = threads,
      cells_matching = list(),
      feats_matching = list()
    )
  )
  return(structure(project_object, class = c("BPCellsProject")))
}

validate_BPCellsProject <- function(x) {
  # Check genomes
  assert_for(x$genome, c("Genome", "NULL"))

  # Check datasets
  assert_for(x$datasets, "BPCellsDataset")
  assert_for(x$feature_metadata, "list")
  return(x)
}

BPCellsProject <- function(
  dir = tempdir(),
  genome = Genome(),
  datasets = list(),
  feature_metadata = list(),
  threads = numeric(0)
) {
  project_object <- new_BPCellsProject(
    dir = dir,
    genome = genome,
    datasets = datasets,
    feature_metadata = feature_metadata,
    threads = threads
  )
  return(validate_BPCellsProject(project_object))
}
