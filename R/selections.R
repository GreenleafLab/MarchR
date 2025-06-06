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
  if (!rlang::is_missing(cell_subset))
    assert_for(cell_subset, c("character", "logical", "numeric", "NULL"))
  if (!validate_cell_alignment(proj)) {
    rlang::abort(
      "Matrices in dataset are not aligned.  Please run align_cells() first."
    )
  }
  # Skip if cell subset not given
  if (rlang::is_missing(cell_subset) || is.null(cell_subset)) {
    if (values_only) proj <- get_values(proj)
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
  if (values_only) proj <- get_values(proj)
  return(proj)
}
#' @inheritParams subset_cells
#' @export
subset_cells.BPCellsProject <- function(
  proj,
  cell_subset,
  subset_fragments = TRUE,
  subset_metadata = TRUE,
  values_only = FALSE
) {
  if (!rlang::is_missing(cell_subset))
    assert_for(cell_subset, c("character", "logical", "numeric", "NULL"))
  if (!validate_cell_alignment(proj)) {
    rlang::abort(
      "Matrices in dataset are not aligned.  Please run align_cells() first."
    )
  }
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
  if (!rlang::is_missing(feature_subset))
    assert_for(
      feature_subset,
      c("character", "logical", "numeric", "list", "NULL")
    )
  # Skip if feature subset not given
  if (rlang::is_missing(feature_subset) || is.null(feature_subset)) {
    if (values_only) proj <- get_values(proj)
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
    # and values as indices selected within each
    if (is(feature_subset, "character")) {
      all_names <- unlist(
        purrr::map(proj$matrices, rownames),
        use.names = FALSE
      )
      if (!all(feature_subset %in% all_names)) {
        rlang::abort("Features requested that do not exist in a matrix")
      }
      feature_subset_new <- list()
      for (matrix_name in names(proj$matrices)) {
        feats <- which(feature_subset %in% rownames(proj$matrices[[matrix_name]]))
        feature_subset_new[[matrix_name]] <- feature_subset[feats]
        # if (sum(feats) == 0) {
        #   proj$matrices[[matrix_name]] <- NULL
        # } else {
        #   proj$matrices[[matrix_name]] <- proj$matrices[[matrix_name]][
        #     rownames(proj$matrices[[matrix_name]]) %in% feature_subset
        #   ]
        # }
      }
      feature_subset <- feature_subset_new
    } else if (is(feature_subset, "numeric")) {
      # for integer indexing
      sorted_indices <- sort(feature_subset)
      bins <- cumsum(purrr::map(proj$matrices, nrow))
      names(bins) <- names(proj$matrices)
      # bin_map has keys of index and vals of name of  matrix it belongs to
      # convoluted way to ensure we don't lose original integer ordering they provide
      idx_map <- list()
      idx <- 1
      for (bin_idx in 1:length(bins)) {
        while ((idx <= length(feature_subset)) && (sorted_indices[[idx]] <= bins[[bin_idx]])) {
          idx_map[[sorted_indices[[idx]]]] <- names(bins)[[bin_idx]] #bins[[bin_idx]]
          idx <- idx + 1
        }
      }
      # now get integer indices for each matrix
      # feature_subset_new has keys as matrix names, vals as pre-ordered index vals
      feature_subset_new <- list()
      for (idx in feature_subset) {
        feature_subset_new[[idx_map[[idx]]]] <- c(feature_subset_new[[idx_map[[idx]]]], idx)
      }
      # remove the offset from integer indices
      offset <- 0
      for (bin_name in names(bins)) {
        if ((bin_name %in% names(feature_subset_new)) && (!length(feature_subset_new[[bin_name]]) == 0)) {
          feature_subset_new[[bin_name]] <- feature_subset_new[[bin_name]] - offset
        }
        offset <- offset + bins[[bin_name]]
      }
      feature_subset <- feature_subset_new
    } else if (is(feature_subset, "logical")) {
      assert_that(
        length(feature_subset) ==
          purrr::reduce(purrr::map(proj$matrices, nrow), sum)
      )
      bins <- cumsum(purrr::map(proj$matrices, nrow))
      feature_subset_new <- list()
      names(bins) <- names(proj$matrices)
      start <- 1
      # offset <- 0
      for (end_idx_name in names(bins)) {
        end <- bins[[end_idx_name]]
        if (any(feature_subset[start:end])) {
          feature_subset_new[[end_idx_name]] <- feature_subset[start:end] #- offset
        }
        start <- end + 1
        # offset <- offset + bins[[end_idx_nam]]
      }
      feature_subset <- feature_subset_new
    }
    assert_that(all(names(feature_subset) %in% names(proj$matrices)))
    for (matrix_name in names(proj$matrices)) {
      if (matrix_name %in% names(feature_subset)) {
        features <- feature_subset[[matrix_name]]
        assert_for(features, c("character", "logical", "numeric"))
        proj$matrices[[matrix_name]] <- proj$matrices[[matrix_name]][features]
      } else {
        proj$matrices[[matrix_name]] <- NULL
      }
    }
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
  if (!rlang::is_missing(cell_subset))
    assert_for(cell_subset, c("character", "logical", "numeric", "NULL"))
  if (!rlang::is_missing(feature_subset))
    assert_for(
      feature_subset,
      c("character", "logical", "numeric", "list", "NULL")
    )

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
  if (values_only) proj <- get_values(proj)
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
