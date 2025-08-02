# Functions for managing cell metadata

# internal helper to align cell metadata columns to a set of cells
.update_cell_metadata_cols <- function(dataset, cells) {
  if (is.null(dataset$cell_metadata)) {
    return(dataset)
  }
  assert_for(dataset$cell_metadata, c("data.frame", "matrix"))
  # add missing columns
  missing <- setdiff(cells, colnames(dataset$cell_metadata))
  if (length(missing) > 0) {
    na_mat <- matrix(
      NA,
      nrow = nrow(dataset$cell_metadata),
      ncol = length(missing)
    )
    colnames(na_mat) <- missing
    dataset$cell_metadata <- cbind(dataset$cell_metadata, na_mat)
  }
  dataset$cell_metadata <- dataset$cell_metadata[, cells, drop = FALSE]
  return(dataset)
}


########################################################################
# add_cell_metadata() method definition
########################################################################

#' Add cell metadata
#'
#' @param proj (BPCellsDataset or BPCellsProject) Object to add metadata to.
#' @param metadata (data.frame or matrix) Metadata to add, with one row per
#' metadata entry and one column per cell.
#' @param ... Additional arguments passed to specific methods.
#' @param overwrite (logical) If TRUE, overwrite existing metadata with the same
#'   name.
#' @details
#' This function adds metadata to a dataset or project.
#' The ordering of the metadata columns must match the cell names in the dataset. If only some cells are given in the metadata, the remaining cells
#' will be filled with 'NA', if they exist in the dataset.   Cells must be aligned across matrices and fragments.
#' @rdname add_cell_metadata
#' @export
add_cell_metadata <- function(
  proj,
  metadata,
  overwrite = FALSE,
  ...
) {
  UseMethod("add_cell_metadata")
}
#' @rdname add_cell_metadata
#' @export
add_cell_metadata.BPCellsDataset <- function(
  proj,
  metadata,
  overwrite = FALSE
) {
  assert_for(metadata_name, "character")
  if (!validate_cell_alignment(proj)) {
    stop(
      "Cells must be aligned across matrices and fragments before adding metadata."
    )
  }

  assert_for(metadata, c("data.frame", "matrix"))
  cells <- cell_names(proj)
  # Check that at least one of the metadata columns is a cell name
  if (!any(colnames(metadata) %in% cells)) {
    stop("Metadata must contain at least one column with cell names.")
  }

  missing <- setdiff(cells, colnames(dataset$cell_metadata))
  if (length(missing) > 0) {
    na_mat <- matrix(NA, nrow = nrow(metadata), ncol = length(missing))
    colnames(na_mat) <- missing
    metadata <- cbind(metadata, na_mat)
  }
  # Make metadata cells match dataset cell ordering
  metadata <- metadata[, cells, drop = FALSE]
  # continue working on this
}

#' @export
add_cell_metadata.BPCellsProject <- function(
  proj,
  metadata,
  metadata_name,
  dataset_name = character(0),
  overwrite = FALSE
) {
  dataset_name <- select_dataset_name(proj, dataset_name)
  proj$datasets[[dataset_name]] <- add_cell_metadata(
    proj$datasets[[dataset_name]],
    metadata,
    metadata_name,
    overwrite = overwrite
  )
  return(proj)
}

########################################################################
# remove_cell_metadata() method definition
########################################################################

#' Remove cell metadata
#'
#' @param proj (BPCellsDataset or BPCellsProject) Object to remove metadata from.
#' @param metadata_name (character) Metadata rows to remove.
#' @param ... Additional arguments passed to specific methods.
#' @export
remove_cell_metadata <- function(proj, metadata_name, ...) {
  UseMethod("remove_cell_metadata")
}

#' @export
remove_cell_metadata.BPCellsDataset <- function(
  proj,
  metadata_name
) {
  assert_for(metadata_name, "character")
  if (is.null(proj$cell_metadata)) {
    return(proj)
  }
  assert_for(proj$cell_metadata, c("data.frame", "matrix"))
  keep <- setdiff(rownames(proj$cell_metadata), metadata_name)
  proj$cell_metadata <- proj$cell_metadata[keep, , drop = FALSE]
  return(proj)
}

#' @export
remove_cell_metadata.BPCellsProject <- function(
  proj,
  metadata_name,
  dataset_name = character(0)
) {
  dataset_name <- select_dataset_name(proj, dataset_name)
  proj$datasets[[dataset_name]] <- remove_cell_metadata(
    proj$datasets[[dataset_name]],
    metadata_name
  )
  return(proj)
}
