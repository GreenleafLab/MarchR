# Copyright 2025 BPCellsProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

########################################################################
# subset_cells() definition
########################################################################

#' Subset cells in a BPCellsDataset/BPCellsProject object.
#' @param proj (BPCellsDataset, BPCellsProject) The project/dataset to subset.
#' @param cell_subset (character vector; logical vector; numeric vector) A subset of cells to keep in the matrices. Requires that
#' the matrices are cell aligned if provided.
#' @param subset_fragments (logical) If TRUE, subset fragments to only include the cells in `cell_subset`.
#' @param subset_metadata (logical) If TRUE, subset metadata to only include the cells in `cell_subset`.
#' @param values_only (logical) If TRUE, return the matrices concatenated together.
#' @export
subset_cells <- function(proj, ...) {
  UseMethod("subset_cells")
}
#' @inheritParams subset_cells
#' @export
subset_cells.BPCellsDataset <- function(
  proj,
  cell_subset,
  subset_fragments = TRUE,
  subset_metadata = TRUE,
  values_only = FALSE
) {
  if (!rlang::is_missing(cell_subset)) {
    assert_for(cell_subset, c("character", "logical", "numeric", "NULL"))
  }
  if (!validate_cell_alignment(proj)) {
    rlang::abort(
      "Matrices in dataset are not aligned.  Please run align_cells() first."
    )
  }
  # Skip if cell subset not given
  if (rlang::is_missing(cell_subset) || is.null(cell_subset)) {
    if (values_only) {
      proj <- get_values(proj)
    }
    return(proj)
  }
  # logic for matrices
  for (matrix_name in names(proj$matrices)) {
    mat <- proj$matrices[[matrix_name]]
    mat <- mat[, cell_subset, drop = FALSE]
    proj$matrices[[matrix_name]] <- mat
  }
  # ops that are only done if we're returning more than matrix values
  # fragment subsetting
  if (subset_fragments) {
    for (fragment_name in names(proj$fragments)) {
      frag <- proj$fragments[[fragment_name]]
      proj$fragments[[fragment_name]] <- select_cells(frag, cell_subset)
    }
  }
  # metadata subsetting
  if (subset_metadata) {
    if (is.data.frame(proj$cell_metadata)) {
      proj$cell_metadata <- proj$cell_metadata[, cell_subset, drop = FALSE]
    } else if (!is.null(proj$cell_metadata)) {
      rlang::abort("cell_metadata must be a data frame to subset by cells")
    }
  }
  if (values_only) {
    proj <- get_values(proj)
  }
  return(proj)
}

#' @inheritParams subset_cells
#' @export
subset_cells.BPCellsProject <- function(
  proj,
  cell_subset,
  subset_fragments = TRUE,
  subset_metadata = TRUE,
  by_dataset = TRUE,
  values_only = FALSE
) {
  if (!rlang::is_missing(cell_subset)) {
    assert_for(cell_subset, c("character", "logical", "numeric", "NULL"))
  }
  if (!all(unlist(validate_cell_alignment(proj), use.names = FALSE))) {
    rlang::abort(
      "Datasets in project are not aligned.  Please run align_cells() first."
    )
  }
  if (rlang::is_missing(cell_subset) || is.null(cell_subset)) {
    if (values_only) {
      proj <- get_values(proj)
    }
    return(proj)
  }
  if (by_dataset) {
    assert_for(cell_subset, c("character", "logical", "numeric"))
    assert_that(
      all(cell_subset %in% names(proj$datasets)),
      msg = "Datasets requested that do not exist in the dataset"
    )
    for (dataset_name in names(proj$datasets)) {
      proj$datasets[[dataset_name]] <- subset_cells(
        proj$datasets[[dataset_name]],
        cell_subset = cell_subset,
        subset_fragments = subset_fragments,
        subset_metadata = subset_metadata
      )
    }
  } else {
    # Builds a list with names of each dataset, and values corresponding to which features to keep
    assert_for(cell_subset, c("logical", "numeric", "list", "character"))
    all_cells <- cell_names(proj)
    if (is(cell_subset, "character")) {
      # Get a list with names as dataset names, and values as the selection vector
      # used for subsetting a dataset
      unique_colnames <- all_cells %>%
        purrr::flatten_chr() %>%
        unique()
      assert_that(
        length(setdiff(cell_subset, unique_colnames)) == 0,
        msg = "subset_cells(): Cells requested that do not exist in any dataset"
      )
      cell_subset <- get_subset_from_character_selection_rcpp(
        cell_subset,
        all_cells
      )
    } else {
      cell_sums_rcpp <- purrr::map_int(all_cells, length)
      if (is(cell_subset, "numeric")) {
        cell_subset <- get_subset_from_integer_selection_rcpp(
          cell_subset,
          cell_sums_rcpp
        )
      } else if (is(cell_subset, "logical")) {
        cell_subset <- get_subset_from_logical_selection_rcpp(
          cell_subset,
          cell_sums_rcpp
        )
      }
    }
    for (dataset_name in names(proj$datasets)) {
      # Remove matrix if we do not keep any cells from that dataset
      if (dataset_name %in% names(cell_subset)) {
        cells <- cell_subset[[dataset_name]]
        assert_for(cells, c("character", "logical", "numeric"))
        proj$datasets[[dataset_name]] <- subset_cells(
          proj$datasets[[dataset_name]],
          subset_fragments = subset_fragments,
          subset_metadata = subset_metadata
        )
      } else {
        proj$datasets[[dataset_name]] <- NULL
      }
    }
  }
  if (values_only) {
    return(get_values(proj))
  }
  return(proj)
}

########################################################################
# subset_assays() definition
########################################################################

#' @export
subset_assays <- function(proj, ...) {
  UseMethod("subset_assays")
}
#' Subset features/assays in a BPCellsDataset object.
#' @param proj (BPCellsDataset) The dataset to subset.
#' @param feature_subset (character vector; logical vector; numeric vector; list) If `by_assay` is TRUE, which matrices to keep in the dataset.
#' If `by_assay` is FALSE, a subset of features to keep in the matrices.
#' If a list, each element should be a character vector of features to keep for each matrix.
#' @param by_assay (logical) If TRUE, subset rows by matrix name.  If FALSE, subset by feature name.
#' @param values_only (logical) If TRUE, return the matrices concatenated together.
#' @export
subset_assays.BPCellsDataset <- function(
  proj,
  feature_subset,
  by_assay = TRUE,
  values_only = FALSE
) {
  # TODO: make multicore at some point
  if (!rlang::is_missing(feature_subset)) {
    assert_for(
      feature_subset,
      c("character", "logical", "numeric", "list", "NULL")
    )
  }
  # Skip if feature subset not given
  if (rlang::is_missing(feature_subset) || is.null(feature_subset)) {
    if (values_only) {
      proj <- get_values(proj)
    }
    return(proj)
  }
  if (by_assay) {
    assert_for(feature_subset, c("character", "logical", "numeric"))
    assert_that(
      all(feature_subset %in% names(proj$matrices)),
      msg = "Matrices requested that do not exist in the dataset"
    )
    proj$matrices <- proj$matrices[feature_subset]
  } else {
    assert_for(feature_subset, c("logical", "numeric", "list", "character"))
    # Each case converts feature_subset into a list with names as matrices
    # and values as indices selected within each matrix
    if (is(feature_subset, "character")) {
      feature_subset <- get_subset_from_character_selection_rcpp(
        feature_subset,
        purrr::map(proj$matrices, rownames)
      )
    } else {
      feature_sums_rcpp <- purrr::map_int(proj$matrices, nrow)
      if (is(feature_subset, "numeric")) {
        feature_subset <- get_subset_from_integer_selection_rcpp(
          feature_subset,
          feature_sums_rcpp
        )
      } else if (is(feature_subset, "logical")) {
        feature_subset <- get_subset_from_logical_selection_rcpp(
          feature_subset,
          feature_sums_rcpp
        )
      }
    }
    assert_that(all(names(feature_subset) %in% names(proj$matrices)))
    for (matrix_name in names(proj$matrices)) {
      # We remove the matrix if we do not keep any features from that assay
      if (matrix_name %in% names(feature_subset)) {
        features <- feature_subset[[matrix_name]]
        assert_for(features, c("character", "logical", "numeric"))
        proj$matrices[[matrix_name]] <- proj$matrices[[matrix_name]][features]
      } else {
        proj$matrices[[matrix_name]] <- NULL
      }
    }
  }
  if (values_only) {
    return(get_values(proj))
  }
  return(proj)
}


########################################################################
# subset_project() definition
########################################################################

#' @export
subset_project <- function(proj, ...) {
  UseMethod("subset_project")
}
#' Subset matrices in a BPCellsDataset object.
#' @param proj (BPCellsDataset) The dataset to subset.
#' @param cell_subset (character vector; logical vector; numeric vector) A subset of cells to keep in the matrices. Requires that
#' the matrices are cell aligned if this is given.
#' @param feature_subset (character vector; logical vector; numeric vector; list) If `by_assay` is TRUE, which matrices to keep in the dataset.
#' If `by_assay` is FALSE, a subset of features to keep in the matrices. If a list, each element should be a character vector of features to keep for each matrix.
#' @param by_assay (logical) If TRUE, subset rows by matrix name.  If FALSE, subset by feature name.
#' @export
subset_project.BPCellsDataset <- function(
  proj,
  cell_subset,
  feature_subset,
  by_assay = TRUE,
  values_only = FALSE
) {
  if (!rlang::is_missing(cell_subset)) {
    assert_for(cell_subset, c("character", "logical", "numeric", "NULL"))
  }
  if (!rlang::is_missing(feature_subset)) {
    assert_for(
      feature_subset,
      c("character", "logical", "numeric", "list", "NULL")
    )
  }

  # Subset cells
  if (!(rlang::is_missing(cell_subset)) && !(is.null(cell_subset))) {
    if (values_only) {
      proj <- subset_cells(
        proj,
        cell_subset = cell_subset,
        subset_fragments = FALSE,
        subset_metadata = FALSE
      )
    } else {
      proj <- subset_cells(
        proj,
        cell_subset = cell_subset,
        values_only = values_only
      )
    }
  }

  # Subset features using feature_subset
  # more complicated because each matrix can have different features
  proj <- subset_assays(
    proj,
    feature_subset = feature_subset,
    by_assay = by_assay
  )
  # If values_only is TRUE, return the matrices concatenated together
  if (values_only) {
    proj <- get_values(proj)
  }
  return(proj)
}


########################################################################
# subset operator methods
########################################################################

#' Subset a BPCellsDataset object.
#'
#' Calls `subset_project.BPCellsDataset()` for the backend subsetting logic.
#' @param x (BPCellsDataset) The dataset to subset.
#' @param i (character vector; logical vector; numeric vector) A subset of cells to keep in the matrices. Requires that
#' the matrices are cell aligned if this is given.
#' @param j (character vector; logical vector; numeric vector; list)
#' If `by_assay` is TRUE, which matrices to keep in the dataset.
#' If `by_assay` is FALSE, a subset of features to keep in the matrices.
#' If a list, each element should be a character vector of features to keep for each matrix.
#' @param by_assay (logical) If TRUE, subset rows by matrix name.  If FALSE, subset by feature name.
#' @param ... Additional arguments passed to `subset_project.BPCellsDataset()`.
#' @export
#' @inheritParams subset_project.BPCellsDataset
`[.BPCellsDataset` <- function(x, i, j, by_assay = TRUE, ...) {
  return(
    subset_project(
      x,
      cell_subset = i,
      feature_subset = j,
      by_assay = by_assay,
      ...
    )
  )
}

#' Subset a BPCellsDataset object, returning the values of the matrices concatenated together.
#'
#' Calls `subset_project.BPCellsDataset()` for the backend subsetting logic.
#' @param x (BPCellsDataset) The dataset to subset.
#' @param i (character vector; logical vector; numeric vector) A subset of cells to keep in the matrices. Requires that
#' the matrices are cell aligned if this is given.
#' @param j (character vector; logical vector; numeric vector; list)
#' If `by_assay` is TRUE, which matrices to keep in the dataset.
#' If `by_assay` is FALSE, a subset of features to keep in the matrices.
#' If a list, each element should be a character vector of features to keep for each matrix.
#' @param by_assay (logical) If TRUE, subset rows by matrix name.  If FALSE, subset by feature name.
#' @param ... Additional arguments passed to `subset_project.BPCellsDataset()`.
#' @export
#' @inheritParams `[.BPCellsDataset`
`[[.BPCellsDataset` <- function(x, i, j, by_assay = TRUE, ...) {
  return(
    subset_project(
      x,
      cell_subset = i,
      feature_subset = j,
      by_assay = by_assay,
      values_only = TRUE,
      ...
    )
  )
}
