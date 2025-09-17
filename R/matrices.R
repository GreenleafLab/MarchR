# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

#' Run quality control on matrices based on read depth per cell.
#' Returns both the filtered matrix and the qc metrics.
#' @export
run_matrix_qc <- function(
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

#' @export
qc_matrix <- function(proj, mat_name, ...) {
  UseMethod("qc_matrix")
}
#' @export
qc_matrix.MarchRDataset <- function(
  proj,
  assay_name = character(0),
  read_depth = 1000
) {
  assert_for(assay_name, "character")
  # Choose which dataset to use
  assay_name <- select_assay_name(proj, assay_name)
  qc_res <- run_matrix_qc(
    proj$matrices[[assay_name]],
    read_depth = read_depth
  )

  proj$matrices[[assay_name]] <- qc_res$mat
  proj$qc_matrices[[assay_name]] <- qc_res$qc
  if (!validate_cell_alignment(proj)) {
    proj$cells_matching <- FALSE
  }
  return(proj)
}
#' @export
qc_matrix.MarchRProject <- function(
  proj,
  assay_name = character(0),
  dataset_name = character(0),
  read_depth = 1000
) {
  assert_for(assay_name, "character")
  assert_for(dataset_name, "character")
  # Choose which dataset to use
  dataset_name <- select_dataset_name(proj, dataset_name)
  assay_name <- select_assay_name(proj$datasets[[dataset_name]], assay_name)
  proj$datasets[[dataset_name]] <- qc_matrix(
    proj$datasets[[dataset_name]],
    assay_name = assay_name,
    read_depth = read_depth
  )
  return(proj)
}
#' Get matrix qc metrics
#' @param proj (MarchRProject; MarchRDataset) The project/dataset to get the qc metrics from.
#' @param assay_name (character) The name of the matrix to get the qc metrics from.
#' @return (data.frame) A data frame with the qc metrics for the matrix.
#' @name get_matrix_qc
NULL

#' @export
#' @noRd
get_matrix_qc <- function(proj, ...) {
  UseMethod("get_matrix_qc")
}
#' @rdname get_matrix_qc
#' @export
get_matrix_qc.MarchRDataset <- function(
  proj,
  assay_name = character(0)
) {
  assert_for(assay_name, "character")
  assay_name <- select_assay_name(proj, assay_name)
  if (!(assay_name %in% names(proj$qc_matrices))) {
    rlang::abort(sprintf(
      "matrix %s not found in dataset",
      assay_name
    ))
  }
  return(proj$qc_matrices[[assay_name]])
}
#' @rdname get_matrix_qc
#' @param dataset_name (character) The dataset that the matrix is in.
#' @export
get_matrix_qc.MarchRProject <- function(
  proj,
  dataset_name = character(0),
  assay_name = character(0)
) {
  assert_for(proj, "MarchRProject")
  assert_for(dataset_name, "character")
  assert_for(assay_name, "character")

  dataset_name <- select_dataset_name(proj, dataset_name)
  return(get_matrix_qc(
    proj$datasets[[dataset_name]],
    assay_name = assay_name
  ))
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

#' Plots QC read count rank vs. number of reads on a log-log scale.
#'
#' Caller to `BPCells::plot_read_count_knee()`.
#' @param values (data.frame; numeric vector; BPCells) A data frame with read counts in column `readDepth`.
#' Can be obtained from running `get_matrix_qc()` on a Project/Dataset after running `qc_matrix()`.
#' Can also be a numeric vector of read counts.
#' @param return_data (logical) If `TRUE`, return data from just before plotting rather than a plot.
#' @param apply_styling (logical) If `FALSE`, return a plot without pretty styling applied
#' @name plot_knee
NULL

#' @export
#' @noRd
plot_knee <- function(
  values,
  return_data = FALSE,
  apply_styling = TRUE,
  ...
) {
  UseMethod("plot_knee")
}
#' @export
plot_knee.numeric <- function(
  values,
  return_data = FALSE,
  apply_styling = TRUE,
  ...
) {
  res <- BPCells::plot_read_count_knee(
    values,
    return_data = return_data,
    apply_styling = apply_styling
  )
  return(res)
}
#' @export
plot_knee.data.frame <- function(
  x,
  return_data = FALSE,
  apply_styling = TRUE,
  ...
) {
  assertthat::assert_that(
    "readDepth" %in% colnames(x),
    msg = "values must contain a column named 'readDepth'"
  )
  x <- x$readDepth
  res <- plot_knee(
    x,
    return_data = return_data,
    apply_styling = apply_styling,
    ...
  )
  return(res)
}
#' @export
plot_knee.MarchRDataset <- function(
  x,
  assay_name = character(0),
  return_data = FALSE,
  apply_styling = TRUE,
  ...
) {
  assert_for(assay_name, "character")
  # Choose which dataset to use
  assay_name <- select_assay_name(x, assay_name)
  x <- get_matrix_qc(x, assay_name = assay_name)
  res <- plot_knee(
    x,
    return_data = return_data,
    apply_styling = apply_styling,
    ...
  )
  return(res)
}
#' @export
plot_knee.MarchRProject <- function(
  x,
  assay_name = character(0),
  dataset_name = character(0),
  return_data = FALSE,
  apply_styling = TRUE,
  ...
) {
  assert_for(assay_name, "character")
  assert_for(dataset_name, "character")
  dataset_name <- select_dataset_name(x, dataset_name)
  res <- plot_knee(
    x$datasets[[dataset_name]],
    assay_name = assay_name,
    return_data = return_data,
    apply_styling = apply_styling,
    ...
  )
  return(res)
}


########################################################################
# add_matrix() method definition
########################################################################

#' Add a matrix.
#' @param proj (MarchRProject or MarchRDataset) The project or dataset to add the matrix to.
#' @param mat (IterableMatrix) The matrix to add.
#' @param mat_name (character) The name of the matrix to add.
#' @param overwrite (logical) If `TRUE`, overwrite the matrix if it already exists.
#' If `FALSE`, an error will be raised if the matrix already exists.
#' @name add_matrix
NULL

#' @export
#' @noRd
add_matrix <- function(proj, mat, mat_name, overwrite = FALSE, ...) {
  UseMethod("add_matrix")
}
#' @export
#' @rdname add_matrix
add_matrix.MarchRDataset <- function(
  proj,
  mat,
  mat_name = character(0),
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
  proj$matrices[[mat_name]] <- mat
  # Check to see all matrices have the same cells, then set cells_matching
  if (!validate_cell_alignment(proj)) {
    proj$cells_matching <- FALSE
  }
  return(proj)
}
#' @rdname add_matrix
#' @export
add_matrix.MarchRProject <- function(
  proj,
  mat,
  mat_name = character(0),
  dataset_name = character(0),
  overwrite = FALSE
) {
  # Validate data
  assert_for(proj, "MarchRProject")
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
    overwrite = overwrite
  )
  # Check alignment status of cells and assays
  cells_matching <- validate_cell_alignment(proj)[[dataset_name]]
  proj$datasets[[dataset_name]]$cells_matching <- cells_matching
  proj$project_attr$cells_matching[[dataset_name]] <- cells_matching
  assays_aligned <- validate_assay_alignment(proj, assays = mat_name)[[
    mat_name
  ]]
  proj$project_attr$feats_matching[[mat_name]] <- assays_aligned
  validate_MarchRProject(proj)
  return(proj)
}

########################################################################
# get_values() method definition
########################################################################

#' Retrieve the concatenated matrix values for a given project or dataset.
#' @param proj (MarchRProject or MarchRDataset) The project or dataset to retrieve values from.
#' @param ... Additional arguments passed to specific methods.
#' @return (IterableMatrix) A matrix containing the concatenated values from all matrices in the project or dataset.
#' @name get_values
NULL

#' @export
#' @noRd
get_values <- function(proj, ...) {
  UseMethod("get_values")
}
#' @export
get_values.MarchRDataset <- function(proj) {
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
get_values.MarchRProject <- function(proj) {
  # Concatenate all matrices in the project
  if (length(proj$datasets) == 0) {
    rlang::abort("No datasets found in project.")
  }
  if (!all(unlist(validate_assay_alignment(proj)))) {
    rlang::abort(
      "Assays in project are not aligned. Please run align_assays() first."
    )
  }
  values <- purrr::map(proj$datasets, get_values)
  values <- do.call(cbind, values)
  return(values)
}
