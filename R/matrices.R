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
  read_depth = 10000000
) {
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

  browser()
  mat <- mat[, pass_qc]
  res <- list(mat = mat, qc = pass_qc)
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
  overwrite = FALSE
) {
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
    proj$qc_frags[[mat_name]] <- qc
  }

  proj$matrices[[mat_name]] <- mat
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
  overwrite = FALSE
) {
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
      dataset_name = names(proj$datasets)[1]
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
    overwrite = overwrite
  )
  validate_BPCellsProject(proj)
  return(proj)
}
