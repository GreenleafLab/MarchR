# Copyright 2025 MarchRProjects contributors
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
# MarchRDataset Definition
########################################################################
new_MarchRDataset <- function(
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
  return(structure(dataset_object, class = c("MarchRDataset")))
}

validate_MarchRDataset <- function(x) {
  x
}

MarchRDataset <- function(
  matrices = list(),
  fragments = list(),
  cell_metadata = NULL,
  qc_frags = list(),
  qc_matrices = list()
) {
  bpcells_dataset_object <- new_MarchRDataset(
    matrices = matrices,
    fragments = fragments,
    cell_metadata = cell_metadata,
    qc_frags = qc_frags,
    qc_matrices = qc_matrices
  )
  return(validate_MarchRDataset(bpcells_dataset_object))
}

#' @export
print.MarchRDataset <- function(x) {
  cat("MarchRDataset Object\n")
  # Return the number of cells in the dataset
  cell_alignment_status <- validate_cell_alignment(x)
  if (!cell_alignment_status) {
    cat("Cells unaligned, consider using `align_matrix()` \n")
  } else {
    cat(paste0(length(cell_names(x)), " cells:\n"))
    cat(paste0("  ", pretty_print_vector(cell_names(x), max_len = 5), "\n"))
  }
  cat(paste0(
    length(x$matrices),
    " Assays",
    ifelse(length(x$matrices) > 0, ":", ""),
    "\n"
  ))
  # If assays is defined
  if (length(x$matrices) > 0) {
    for (mat_name in names(x$matrices)) {
      cat(sprintf(
        "  %s: %s features %s\n",
        mat_name,
        nrow(x$matrices[[mat_name]]),
        ifelse(
          cell_alignment_status,
          "",
          paste0("with ", ncol(x$matrices[[mat_name]]), " cells")
        )
      ))
    }
  }
  cat(paste0(
    length(x$fragments),
    ifelse(length(x$fragments) == 1, " Fragment object", " Fragment objects"),
    ifelse(length(x$fragments) > 0, ":", ""),
    "\n"
  ))
  if (length(x$fragments) > 0) {
    for (frags_name in names(x$fragments)) {
      cat(sprintf(
        "  %s: %s chromosome%s %s\n",
        mat_name,
        length(chrNames(x$fragments[[frags_name]])),
        ifelse(length(chrNames(x$fragments[[frags_name]])) == 1, "", "s"),
        ifelse(
          cell_alignment_status,
          "",
          paste0(
            "with ",
            length(cellNames(x$fragments[[frags_name]])),
            " cells"
          )
        )
      ))
    }
  }
  if (!is.null(x$cell_metadata)) {
    cat(paste0("Metadata with ", ncol(x$cell_metadata), " features\n"))
    cat(paste0("\t", pretty_print_vector(colnames(x$cell_metadata), "\n")))
  }
}

########################################################################
# MarchRProject Definition
########################################################################
new_MarchRProject <- function(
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
  return(structure(project_object, class = c("MarchRProject")))
}

validate_MarchRProject <- function(x) {
  # Check genomes
  assert_for(x$genome, c("Genome", "NULL"))

  # Check datasets
  assert_for(x$datasets, "MarchRDataset")
  assert_for(x$feature_metadata, "list")
  return(x)
}

MarchRProject <- function(
  dir = tempdir(),
  genome = Genome(),
  datasets = list(),
  feature_metadata = list(),
  threads = numeric(0)
) {
  project_object <- new_MarchRProject(
    dir = dir,
    genome = genome,
    datasets = datasets,
    feature_metadata = feature_metadata,
    threads = threads
  )
  return(validate_MarchRProject(project_object))
}
