# Copyright 2025 BPCellsProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.


########################################################################
# generic selection definitions
########################################################################

#' @export
subset_matrices <- function(proj, ...) {
  UseMethod("subset_matrices")
}

########################################################################
# subsetting functions for BPCellsDataset
########################################################################

#' Subset matrices in a BPCellsDataset object.
#' @param proj (BPCellsDataset) The dataset to subset.
#' @param cell_subset (character vector; logical vector; numeric vector) A subset of cells to keep in the matrices. Requires that 
#' the matrices are cell aligned if this is given.
#' @param feature_subset (character vector; logical vector; numeric vector; list) If `by_assay` is TRUE, which matrices to keep in the dataset.
#' If `by_assay` is FALSE, a subset of features to keep in the matrices. If a list, each element should be a character vector of features to keep for each matrix.
#' @param by_assay (logical) If TRUE, subset rows by matrix name.  If FALSE, subset by feature name.
#' @export
subset_matrices.BPCellsDataset <- function(
  proj,
  cell_subset,
  feature_subset,
  by_assay = TRUE,
  values_only = FALSE
) {
  if (!rlang::is_missing(cell_subset)) assert_for(cell_subset, c("character", "logical", "numeric", "NULL"))
  if (!rlang::is_missing(feature_subset)) assert_for(feature_subset, c("character", "logical", "numeric", "list", "NULL"))

  # Subset cells using cell_subset
  if ((rlang::is_missing(cell_subset)) || (is.null(cell_subset))) {
    # logic for matrices
    if (!validate_cell_alignment(proj)) {
      rlang::abort("Matrices in dataset are not aligned.  Please run align_cells() first.")
    }
    for (matrix_name in names(proj$matrices)) {
      mat <- proj$matrices[[matrix_name]]
      mat <- mat[, cell_subset, drop = FALSE]
      proj$matrices[[matrix_name]] <- mat
    }
    # logic for fragments
    # do not need to subset fragments if we're only getting the matrices anyways
    if ((!values_only) && (length(proj$fragments) > 0)) {
      for (fragment_name in names(proj$fragments)) {
        frag <- proj$fragments[[fragment_name]]
        proj$fragments[[fragment_name]] <- select_cells(frag, cell_subset)
      }
    }
  }
  
  # Subset features using feature_subset
  # more complicated because each matrix can have different features
  if (rlang::is_missing(feature_subset) || is.null(feature_subset)) {
  } else if (by_assay) {
    assert_for(feature_subset, c("character", "logical", "numeric"))
    proj$matrices <- proj$matrices[feature_subset]
  } else {
    assert_for(feature_subset, c("character", "logical", "numeric", "list"))
    # Accomodate the list case where each matrix can be referred to by name
    if (is(feature_subset, "list")) {
      assert_that(all(names(feature_subset) %in% names(proj$matrices)))
      for (matrix_name in names(feature_subset)) {
        features <- feature_subset[matrix_name]
        assert_for(features, c("character", "logical", "numeric"))
        proj$matrices[[matrix_name]] <- proj$matrices[[matrix_name]][features]
      }
    } else {
      all_names <- unlist(
        purrr::map(proj$matrices, rownames()),
        use.names = FALSE
      )
      if (!all(feature_subset %in% all_names)) {
        rlang::abort("Features requested that do not exist in a matrix")
      }
      for (matrix_name in names(proj$matrices)) {
        proj$matrices[[matrix_name]] <- proj$matrices[[matrix_name]][
          rownames(proj$matrices[[matrix_name]]) %in% feature_subset
        ]
      }
    }
  }
  # If values_only is TRUE, return the matrices concatenated together
  if (values_only) {
    proj <- do.call(rbind, proj$matrices)
  }
  return(proj)
}


#' Subset a BPCellsDataset object.
#' 
#' Calls `subset_matrices.BPCellsDataset()` for the backend subsetting logic.
#' @param x (BPCellsDataset) The dataset to subset.
#' @param i (character vector; logical vector; numeric vector) A subset of cells to keep in the matrices. Requires that 
#' the matrices are cell aligned if this is given.
#' @param j (character vector; logical vector; numeric vector; list)
#' If `by_assay` is TRUE, which matrices to keep in the dataset.
#' If `by_assay` is FALSE, a subset of features to keep in the matrices. 
#' If a list, each element should be a character vector of features to keep for each matrix.
#' @param by_assay (logical) If TRUE, subset rows by matrix name.  If FALSE, subset by feature name.
#' @param ... Additional arguments passed to `subset_matrices.BPCellsDataset()`.
#' @export
#' @inheritParams subset_matrices.BPCellsDataset
`[.BPCellsDataset` <- function(x, i, j, by_assay = TRUE, ...) {
  return(
    subset_matrices(x, cell_subset = i, feature_subset = j, by_assay = by_assay, ...)
  )
}

#' Subset a BPCellsDataset object, returning the values of the matrices concatenated together.
#' 
#' Calls `subset_matrices.BPCellsDataset()` for the backend subsetting logic.
#' @param x (BPCellsDataset) The dataset to subset.
#' @param i (character vector; logical vector; numeric vector) A subset of cells to keep in the matrices. Requires that 
#' the matrices are cell aligned if this is given.
#' @param j (character vector; logical vector; numeric vector; list)
#' If `by_assay` is TRUE, which matrices to keep in the dataset.
#' If `by_assay` is FALSE, a subset of features to keep in the matrices. 
#' If a list, each element should be a character vector of features to keep for each matrix.
#' @param by_assay (logical) If TRUE, subset rows by matrix name.  If FALSE, subset by feature name.
#' @param ... Additional arguments passed to `subset_matrices.BPCellsDataset()`.
#' @export
#' @inheritParams `[.BPCellsDataset`
`[[.BPCellsDataset` <- function(x, i, j, by_assay = TRUE, ...) {
  return(
    subset_matrices(
      x, cell_subset = i, feature_subset = j, by_assay = by_assay,
      values_only = TRUE, ...
    )
  )
}