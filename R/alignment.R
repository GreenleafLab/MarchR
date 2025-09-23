# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

########################################################################
# align_cells() method definition
########################################################################

#' Coerce all matrices in datasets to use the same cells
#' @param proj (MarchRDataset or MarchRProject) The project or dataset to align cells in.
#' @param how (character) Method to align cells. One of `intersect` or `zero_fill`.
#' `intersect` will keep only cells that are present in all matrices and fragments.
#' `zero_fill` will fill in missing cells with zeros.
#' @param ... Additional arguments for future extensibility.
#' @return (proj) The project or dataset with aligned cells.
#' @seealso `validate_cell_alignment()` `zero_fill_matrix()`
#' @name align_cells
NULL

#' @export
#' @noRd
align_cells <- function(proj, how = c("intersect", "zero_fill"), ...) {
  UseMethod("align_cells")
}
#' @rdname align_cells
#' @export
align_cells.MarchRDataset <- function(
  proj,
  how = c("intersect", "zero_fill")
) {
  how <- match.arg(how)
  if (how == "intersect") {
    cell_sets <- c()
    # Check matrices
    all_cells <- purrr::map(proj$matrices, colnames)
    # Do this so we don't crash while reducing
    if (length(unlist(all_cells)) == 0) {
      all_cells <- unlist(all_cells, use.names = FALSE)
    } else {
      all_cells <- purrr::reduce(all_cells, intersect)
    }
    # Also check on fragments
    cells_frags <- purrr::reduce(
      purrr::map(proj$fragments, cellNames),
      intersect,
      .init = all_cells
    )
    # when we have frags but no cells
    if ((length(all_cells) == 0) && (length(cells_frags) > 0)) {
      all_cells <- cells_frags
    } else {
      all_cells <- intersect(all_cells, cells_frags)
    }
    proj$fragments <- purrr::map(
      proj$fragments,
      ~ select_cells(.x, all_cells)
    )
  } else if (how == "zero_fill") {
    # Get all cells from all matrices
    all_cells <- purrr::reduce(purrr::map(proj$matrices, colnames), union)
    # Also check on fragments
    cells_frags <- purrr::reduce(
      purrr::map(proj$fragments, cellNames),
      union,
      .init = all_cells
    )
    all_cells <- union(all_cells, cells_frags)
    # Zero fill matrices
    proj$matrices <- purrr::map(
      proj$matrices,
      ~ zero_fill_matrix(.x, all_cells = all_cells)
    )
  } else {
    rlang::abort("Invalid method for aligning cells.")
  }
  proj$matrices <- purrr::map(proj$matrices, ~ .x[, all_cells])
  return(proj)
}
#' @rdname align_cells
#' @param datasets (character vector) A vector of dataset names to align.
#' @export
align_cells.MarchRProject <- function(
  proj,
  datasets = NULL,
  how = c("intersect", "zero_fill")
) {
  assert_for(datasets, c("character", "NULL"))
  datasets <- ifelse(is.null(datasets), names(proj$datasets), datasets)
  proj$datasets[datasets] <- purrr::map(
    datasets,
    ~ align_cells(proj$datasets[[.x]])
  )
  proj$project_attr$cells_matching[datasets] <-
    purrr::map(datasets, ~ validate_cell_alignment(proj$datasets[[.x]]))
  return(proj)
}


########################################################################
# validate_cell_alignment() method definition
########################################################################

#' Check matrices and fragments to see if they all have the same cells.
#'
#' For `MarchRDataset`, this means checking every matrix/fragments for having the same cells.
#' For `MarchRProject`, this means checking a specific dataset(s),
#' or all datasets that for each dataset, all matrices have the same cells.
#' @param proj (MarchRDataset or MarchRProject) The project or dataset to check for cell alignment.
#' @param lazy (logical) If TRUE, use the stored information for cell alignment, instead of recalculating.
#' Avoid if directly modifying dataset matrices and fragments.
#' @return If proj is a `MarchRDataset`, return TRUE if aligned, else FALSE.
#' If proj is a `MarchRProject` return a named list, with names as dataset names and values as TRUE/FALSE.
#' @name validate_cell_alignment
NULL

#' @export
#' @noRd
validate_cell_alignment <- function(proj, lazy = FALSE, ...) {
  UseMethod("validate_cell_alignment")
}
#' @rdname validate_cell_alignment
#' @export
validate_cell_alignment.MarchRDataset <- function(proj, lazy = FALSE, ...) {
  # Datasets with one or less matrices are guaranteed to be cell-aligned
  if ((length(proj$matrices) + length(proj$fragments)) < 2) {
    return(TRUE)
  }
  mat_names <- names(proj$matrices)
  mat_1 <- proj$matrices[[1]]

  # Check cell intersection for every matrix in dataset
  for (mat_name_idx in rlang::seq2(2, length(mat_names))) {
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
#' @rdname validate_cell_alignment
#' @param datasets (character vector) A vector of dataset names to check for alignment.
#' If `datasets` is empty, check all datasets in the project.
#' @export
validate_cell_alignment.MarchRProject <- function(
  proj,
  lazy = FALSE,
  datasets = character(0),
  ...
) {
  assert_for(datasets, c("character"))
  if (length(datasets) == 0) {
    datasets <- names(proj$datasets)
  }
  # Use stored information for cell alignment
  if (lazy) {
    res <- list()
    res <- purrr::map(datasets, ~ proj$project_attr$cells_matching[[.x]])
  } else {
    # Recalculate cell alignment for datasets provided
    res <- purrr::map(proj$datasets, validate_cell_alignment)
  }
  return(res)
}
