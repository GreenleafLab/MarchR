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
  matrix_qc = qc_matrix,
  align_cells = TRUE,
  align_assay = TRUE,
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
  if (length(proj$datasets) == 0) rlang::abort("No datasets found in project.")

  if (!validate_assay_alignment(proj)) {
    rlang::abort(
      "Assays in project are not aligned. Please run align_assays() first."
    )
  }
  values <- purrr::map(proj$datasets, get_values)
  values <- do.call(cbind, values)
  return(values)
}

########################################################################
# align_cells() method definition
########################################################################

#' Coerce all matrices in datasets to use the same cells
#' @export
align_cells <- function(proj, ...) {
  UseMethod("align_cells")
}


#' Coerce all matrices in dataset to use the same cells
#' @export
align_cells.BPCellsDataset <- function(proj) {
  cell_sets <- c()
  # Check matrices
  all_cells <- purrr::reduce(purrr::map(proj$matrices, colnames), intersect)
  # Also check on fragments
  cells_frags <- purrr::reduce(
    purrr::map(proj$fragments, cellNames),
    intersect
  )
  all_cells <- intersect(all_cells, cells_frags)
  proj$fragsments <- purrr::map(
    proj$fragments,
    ~ subset_cells(.x, all_cells)
  )
  proj$matrices <- purrr::map(proj$matrices, ~ .x[, all_cells])
  return(proj)
}

#' Coerce all matrices and fragments to all have matching cells within each dataset specified.
#' @param datasets (character vector) A vector of dataset names to align.
#' @export
align_cells.BPCellsProject <- function(
  proj,
  datasets = NULL
) {
  assert_for(datasets, c("character", "NULL"))
  datasets <- ifelse(is(datasets, NULL), names(pproj$datasets), datasets)
  proj$datasets[datasets] <- purrr::map(
    datasets,
    ~ align_cells(proj$datasets[[.x]])
  )
  return(proj)
}


########################################################################
# validate_cell_alignment() method definition
########################################################################

#' Check matrices and fragments to see if they all have the same cells.
#' For `BPCellsDataset`, this means checking every matrix/fragments for having the same cells.
#' For `BPCellsProject`, this means checking a specific dataset(s),
#' or all datasets that for each dataset, all matrices have the same cells.
#' @return If proj is a `BPCellsDataset`, return TRUE if aligned, else FALSE.
#' If proj is a `BPCellsProject` return a named list, with names as dataset names and values as TRUE/FALSE.
#' @export
validate_cell_alignment <- function(proj, ...) {
  UseMethod("validate_cell_alignment")
}

#' @export
validate_cell_alignment.BPCellsDataset <- function(proj) {
  # Datasets with one or less matrices are guaranteed to be cell-aligned
  if (length(proj$matrices) < 2) {
    return(TRUE)
  }
  mat_names <- names(proj$matrices)
  mat_1 <- proj$matrices[[1]]

  # Check cell intersection for every matrix in dataset
  for (mat_name_idx in seq(2, length(mat_names))) {
    m <- mat_names[mat_name_idx]
    if (
      length(intersect(colnames(mat_1), colnames(proj$matrices[[m]]))) !=
        length(colnames(mat_1))
    ) {
      return(FALSE)
    }
  }
  # Do the same for fragments
  for (frag_name in names(proj$fragments)) {
    frag <- proj$fragments[[frag_name]]
    if (
      length(intersect(cellNames(frag), colnames(mat_1))) !=
        length(colnames(mat_1))
    ) {
      return(FALSE)
    }
  }
  return(TRUE)
}

#' Validate cell alignment across datasets
#' @param datasets (character vector) A vector of dataset names to check for alignment.
#' If `NULL`, check all datasets for alignment.
#' @returns (list) A named list, with names representing dataset names and values as TRUE/FALSE.
#' @param lazy (logical) If TRUE, use the stored information for cell alignment, instead of recalculating.  Avoid if directly modifying dataset matrices and fragments.
#' @export
validate_cell_alignment.BPCellsProject <- function(
  proj,
  datasets = NULL,
  lazy = FALSE
) {
  assert_for(datasets, c("NULL", "character"))
  if (is.null(datasets)) datasets <- names(proj$datasets)
  # Use stored information for cell alignment
  if (lazy) {
    res <- list()
    res <- purrr::map(datasets, ~ proj$project_attr$cells_matching[[.x]])
  } else {
    # Recalculate cell alignment for datasets provided
    res <- purrr::map(datasets, ~ validate_cell_alignment(proj$datasets[[.x]]))
  }
  return(res)
}
