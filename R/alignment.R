########################################################################
# align_cells() method definition
########################################################################

#' Coerce all matrices in datasets to use the same cells
#' @param proj (MarchRDataset or MarchRProject) The project or dataset to align cells in.
#' @param how (character) Method to align cells. One of `intersect` or `zero_fill`.
#' `intersect` will keep only cells that are present in all matrices and fragments.
#' `zero_fill` will fill in missing cells with zeros.
#' Missing metadata entries are filled with NA. Fragment objects retain only
#' observed fragments, with empty cells included in their cell-name index.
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
  cell_sets <- .alignment_cell_sets(proj)
  if (!all(vapply(cell_sets, .valid_alignment_cells, logical(1)))) {
    rlang::abort("Matrices and fragments must have unique, non-missing cell names before alignment.")
  }
  if (!length(cell_sets)) return(proj)
  if (how == "intersect") {
    all_cells <- Reduce(intersect, cell_sets)
  } else {
    all_cells <- Reduce(union, cell_sets)
    proj$matrices <- purrr::map(
      proj$matrices,
      ~ zero_fill_matrix(.x, all_cells = all_cells)
    )
  }
  proj$matrices <- purrr::map(proj$matrices, ~ .x[, all_cells, drop = FALSE])
  # Name-based BPCells selection also represents cells with no fragments.
  proj$fragments <- purrr::map(proj$fragments, function(f) {
    if (identical(cellNames(f), all_cells)) f else select_cells(f, all_cells)
  })
  if (!is.null(proj$cell_metadata)) {
    # Cell IDs are row names; use a data.frame so tibble subsetting cannot
    # discard them or warn when the aligned row names are restored.
    meta <- as.data.frame(proj$cell_metadata)
    meta <- meta[match(all_cells, rownames(meta)), , drop = FALSE]
    rownames(meta) <- all_cells
    proj$cell_metadata <- meta
  }
  return(proj)
}

.alignment_cell_sets <- function(proj) {
  c(lapply(proj$matrices, function(mat) {
    cells <- colnames(mat)
    if (is.null(cells) && ncol(mat) == 0L) character(0) else cells
  }), lapply(proj$fragments, cellNames))
}

.valid_alignment_cells <- function(cells) {
  is.character(cells) && !anyNA(cells) && !anyDuplicated(cells) && all(nzchar(cells))
}
#' @rdname align_cells
#' @param datasets (character vector) A vector of dataset names to align.
#' @export
align_cells.MarchRProject <- function(
  proj,
  datasets = NULL,
  how = c("intersect", "zero_fill")
) {
  how <- match.arg(how)
  assert_for(datasets, c("character", "NULL"))
  if (is.null(datasets)) {
    datasets <- names(proj$datasets)
  }
  if (anyNA(datasets) || anyDuplicated(datasets) || !all(datasets %in% names(proj$datasets))) {
    rlang::abort("datasets must identify existing datasets without duplicates.")
  }
  proj$datasets[datasets] <- purrr::map(
    datasets,
    ~ align_cells(proj$datasets[[.x]], how = how)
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
  cell_sets <- .alignment_cell_sets(proj)
  if (!length(cell_sets)) return(TRUE)
  all(vapply(cell_sets, .valid_alignment_cells, logical(1))) &&
    all(vapply(cell_sets, identical, logical(1), cell_sets[[1]]))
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
  # Return a list named by dataset so callers can index res[[dataset_name]]
  if (lazy) {
    res <- stats::setNames(
      purrr::map(datasets, ~ proj$project_attr$cells_matching[[.x]]),
      datasets
    )
  } else {
    res <- purrr::map(proj$datasets[datasets], validate_cell_alignment)
  }
  return(res)
}
