# Copyright 2025 BPCellsProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

#' Run quality control on matrices based on read depth per cell.
#' Returns both the filtered matrix and the qc metrics.
#' @export
qc_matrix <- function(
    mat,
    read_depth = 1000) {
  assert_for(mat, "IterableMatrix")
  mat_qc <- tibble::tibble(
    cellName = colnames(mat),
    readDepth = Matrix::colSums(mat)
  )
  pass_qc <- mat_qc %>%
    dplyr::filter(readDepth > read_depth) %>%
    dplyr::pull(cellName)
  if (identical(pass_qc, character(0))) {
    rlang::abort(
      "All cells filtered during qc.  Consider setting read depth lower."
    )
  }
  mat <- mat[, pass_qc]
  res <- list(mat = mat, qc = mat_qc)
  return(res)
}


########################################################################
# add_matrix() method definition
########################################################################

#' @export
add_matrix <- function(proj, ...) {
  UseMethod("add_matrix")
}

#' Add a matrix to a BPCellsDataset
#'
#' @export
add_matrix.BPCellsDataset <- function(
    proj,
    mat,
    mat_name = character(0),
    matrix_qc = qc_matrix,
    align_cells = TRUE,
    overwrite = FALSE) {
  assert_for(mat, "IterableMatrix")
  assert_for(mat_name, "character")
  assertthat::assert_that(length(mat_name) == 1)

  if ((mat_name %in% names(proj$matrices)) && (!overwrite)) {
    rlang::abort(sprintf(
      "matrix with name %s already exists in dataset",
      mat_name
    ))
  }

  if (!is.null(matrix_qc)) {
    qc_res <- matrix_qc(
      mat
    )
    mat <- qc_res$mat
    qc <- qc_res$qc
    proj$qc_matrices[[mat_name]] <- qc
  }

  proj$matrices[[mat_name]] <- mat
  # Check to see all matrices have the same cells
  for (m in names(proj$matrices)) {
    if (
      length(intersect(colnames(mat), proj$matrices[[m]])) !=
        length(colnames(mat))
    ) {
      # Clean up cells if intersect_cells, else note in attr
      # that we have mismatching cell names
      if (!align_cells) {
        proj$cells_matching <- FALSE
      } else {
        proj <- align_cells(proj)
      }
      break
    }
  }
  return(proj)
}

#' Add a matrix to a BPCellsProject
#'
#' @export
add_matrix.BPCellsProject <- function(
    proj,
    mat,
    mat_name = character(0),
    dataset_name = character(0),
    matrix_qc = qc_matrix,
    align_cells = TRUE,
    align_assay = TRUE,
    overwrite = FALSE) {
  # Validate data
  assert_for(proj, "BPCellsProject")
  assert_for(mat, "IterableMatrix")
  assert_for(mat_name, "character")
  assert_for(dataset_name, "character")

  # Determine which dataset to use
  if (identical(dataset_name, character(0))) {
    assertthat::assert_that(
      length(proj$datasets) < 2,
      msg = "`frags_name` must be defined if there is more than one dataset in `proj`"
    )
    if (length(proj$datasets) == 1) {
      dataset_name <- names(proj$datasets)[1]
    } else {
      dataset_name <- "dataset_1"
      proj <- add_dataset(proj, dataset_name = dataset_name)
    }
  }
  if (!(dataset_name %in% names(proj$datasets))) {
    dataset_name <- dataset_name
    proj <- add_dataset(proj, dataset_name = dataset_name)
  }
  proj$datasets[[dataset_name]] <- add_matrix(
    proj$datasets[[dataset_name]],
    mat,
    mat_name,
    matrix_qc,
    align_cells = align_cells,
    overwrite = overwrite
  )
  # get feature intersect of all matrices with the same assay name
  if (align_assay) {
    row_names <- c()
    for (dset_name in names(proj$datasets)) {
      if (mat_name %in% names(proj$datasets[[dset_name]]$matrices)) {
        row_names <- c(row_names, rownames(proj$datasets[[dset_name]]$matrices))
      }
    }
    row_names <- unique(row_names)
    # Align features across all datasets
    if (length(intersect(row_names, rownames(mat))) != nrow(mat)) {
      if (!align_assay) {
        proj$project_attr[[feats_matching]][[mat_name]] <- FALSE
      } else {
        proj <- align_assays(proj, assays = mat_name)
      }
    }
  }
  validate_BPCellsProject(proj)
  return(proj)
}


########################################################################
# align_cells() method definition
########################################################################

#' Coerce all matrices in datasets to use the same cells
#' @export
align_cells <- function(proj, align_fragments, ...) {
  UseMethod("align_cells")
}

#' Coerce all matrices in dataset to use the same cells
#' @export
align_cells.BPCellsDataset <- function(proj, align_fragments = FALSE) {
  cell_sets <- c()
  assert_for(align_fragments, c("logical", "NULL"))
  all_cells <- purrr::reduce(purrr::map(proj$matrices, colnames), intersect)
  proj$matrices <- purrr::map(proj$matrices, ~ .x[, all_cells])
  return(proj)
}

#' Coerce all matrices in all projects to use the same cells
#' @export
align_cells.BPCellsProject <- function(
    proj,
    datasets = NULL,
    align_fragments = FALSE) {
  assert_for(datasets, c("character", "NULL"))
  assert_for(align_fragments, c("logical", "NULL"))
  datasets <- ifelse(is(datasets, NULL), names(pproj$datasets), datasets)
  proj$datasets[datasets] <- purrr::map(
    datasets,
    ~ align_cells(proj$datasets[[.x]], align_fragments = align_fragments)
  )
  return(proj)
}
