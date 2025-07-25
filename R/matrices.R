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
  read_depth = 1000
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
  mat <- mat[, pass_qc]
  res <- list(mat = mat, qc = mat_qc)
  return(res)
}

#' Get matrix qc metrics
#' @param proj (BPCellsProject) The project to get the qc metrics from.
#' @param dataset_name (character) The dataset that the matrix is in.
#' @param mat_name (character) The name of the matrix to get the qc metrics from.
#' @return (data.frame) A data frame with the qc metrics for the matrix.
#' @export
get_matrix_qc <- function(
  proj,
  dataset_name = character(0),
  mat_name = character(0)
) {
  assert_for(proj, "BPCellsProject")
  assert_for(dataset_name, "character")
  assert_for(mat_name, "character")
  assertthat::assert_that(length(dataset_name) == 1)
  assertthat::assert_that(length(mat_name) == 1)

  if (identical(dataset_name, character(0))) {
    dataset_name <- names(proj$datasets)[1]
  }
  if (!(dataset_name %in% names(proj$datasets))) {
    rlang::abort(sprintf(
      "dataset %s not found in project",
      dataset_name
    ))
  }
  if (!(mat_name %in% names(proj$datasets[[dataset_name]]$qc_matrices))) {
    rlang::abort(sprintf(
      "matrix %s not found in dataset %s",
      mat_name,
      dataset_name
    ))
  }
  return(proj$datasets[[dataset_name]]$qc_matrices[[mat_name]])
}

#' Zero fill a matrix to have all cells in `all_cells`, including ordering.
#'
#' @param mat (IterableMatrix) The matrix to zero fill.
#' @param all_feats (character vector) A vector of all features that should be in the output matrix.
#' If there are features in `all_feats` that are not in `mat`, they will be added with zero values.
#' @param all_cells (character vector) A vector of all cells that should be in the output matrix.
#' If there are cells in `all_cells` that are not in `mat`, they will be added with zero values.
#' @return (IterableMatrix) The zero filled matrix.
zero_fill_matrix <- function(mat, all_feats, all_cells) {
  assert_for(mat, "IterableMatrix")
  if (!rlang::is_missing(all_cells)) {
    assert_for(all_cells, "character")
    # Ensure all cells are in the matrix
    missing_cells <- setdiff(all_cells, colnames(mat))
    if (length(missing_cells) > 0) {
      zeros <- matrix(0, nrow = nrow(mat), ncol = length(missing_cells)) %>%
        as("IterableMatrix")
      colnames(zeros) <- missing_cells
      mat <- cbind(mat, zeros)
    }
    # reorder cols
    mat <- mat[, all_cells, drop = FALSE]
  }

  if (!rlang::is_missing(all_feats)) {
    assert_for(all_feats, "character")
    # Ensure all features are in the matrix
    missing_feats <- setdiff(all_feats, rownames(mat))
    if (length(missing_feats) > 0) {
      zeros <- matrix(0, nrow = length(missing_feats), ncol = ncol(mat)) %>%
        as("IterableMatrix")
      rownames(zeros) <- missing_feats
      mat <- rbind(mat, zeros)
    }
    # reorder rows
    mat <- mat[all_feats, drop = FALSE]
  }
  return(mat)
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
  matrix_qc = NULL, # can be qc_matrix instead
  align_cells = FALSE,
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
    qc_res <- matrix_qc(mat)
    mat <- qc_res$mat
    qc <- qc_res$qc
    proj$qc_matrices[[mat_name]] <- qc
  }

  proj$matrices[[mat_name]] <- mat
  # Check to see all matrices have the same cells, then make them align if `align_cells`
  if ((!validate_cell_alignment(proj)) && (align_cells)) {
    proj <- align_cells(proj)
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
  matrix_qc = NULL, # can be qc_matrix instead
  align_cells = FALSE,
  align_assay = FALSE,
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
      msg = "`dataset_name` must be defined if there is more than one dataset in `proj`"
    )
    if (length(proj$datasets) == 1) {
      dataset_name <- names(proj$datasets)[1]
    } else {
      dataset_name <- "dataset_1"
      proj <- insert_dataset(proj, dataset_name = dataset_name)
    }
  }
  if (!(dataset_name %in% names(proj$datasets))) {
    dataset_name <- dataset_name
    proj <- insert_dataset(proj, dataset_name = dataset_name)
  }
  proj$datasets[[dataset_name]] <- add_matrix(
    proj$datasets[[dataset_name]],
    mat,
    mat_name,
    matrix_qc,
    align_cells = align_cells,
    overwrite = overwrite
  )
  # Align all matrices across datasets with the same assay name
  assays_aligned <- validate_assay_alignment(proj, assays = mat_name)[[
    mat_name
  ]]
  proj$project_attr$feats_matching[[mat_name]] <- assays_aligned
  if ((!proj$project_attr$feats_matching[[mat_name]]) && align_assay) {
    proj <- align_assays(proj, assays = mat_name)
  }
  validate_BPCellsProject(proj)
  return(proj)
}

########################################################################
# get_values() method definition
########################################################################

#' Retrieve the concatenated matrix values for a given project or dataset.
#' @param proj (BPCellsProject or BPCellsDataset) The project or dataset to retrieve values from.
#' @param ... Additional arguments passed to specific methods.
#' @return (IterableMatrix) A matrix containing the concatenated values from all matrices in the project or dataset.
#' @export
get_values <- function(proj, ...) {
  UseMethod("get_values")
}

#' @export
get_values.BPCellsDataset <- function(proj) {
  # Concatenate all matrices in the dataset
  if (length(proj$matrices) == 0) {
    rlang::abort("No matrices found in dataset.")
  }
  if (!validate_cell_alignment(proj)) {
    rlang::abort(
      "Matrices in dataset are not aligned. Please run `align_cells()` first."
    )
  }
  values <- do.call(
    rbind,
    proj$matrices
  )
  return(values)
}

#' @export
get_values.BPCellsProject <- function(proj) {
  # Concatenate all matrices in the project
  if (length(proj$datasets) == 0) {
    rlang::abort("No datasets found in project.")
  }
  if (!all(validate_assay_alignment(proj))) {
    rlang::abort(
      "Assays in project are not aligned. Please run align_assays() first."
    )
  }
  values <- purrr::map(proj$datasets, get_values)
  values <- do.call(cbind, values)
  return(values)
}
