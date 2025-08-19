# Functions for managing cell metadata

########################################################################
# add_cell_metadata() method definition
########################################################################

#' Add cell metadata
#'
#' @param proj (MarchRDataset or MarchRProject) Object to add metadata to.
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
add_cell_metadata.MarchRDataset <- function(
  proj,
  metadata,
  overwrite = FALSE
) {
  if (!validate_cell_alignment(proj)) {
    stop(
      "Cells must be aligned across matrices and fragments before adding metadata."
    )
  }
  assert_for(metadata, c("data.frame", "matrix"))
  cells <- cell_names(proj)
  # Check that at least one of the metadata columns is a cell name
  if (!any(rownames(metadata) %in% cells)) {
    stop(
      "Metadata must contain at least one column that exists in the cell names of the datasxet."
    )
  }
  # Check for overwriting
  if ((!overwrite) && !(is.null(proj$cell_metadata))) {
    stop(
      "Metadata already exists. Set `overwrite = TRUE` to overwrite existing metadata."
    )
  }
  # Handle cells that exist in dataset but not in metadata
  missing <- setdiff(cells, rownames(metadata))
  if (length(missing) > 0) {
    na_mat <- matrix(NA, ncol = ncol(metadata), nrow = length(missing))
    rownames(na_mat) <- missing
    colnames(na_mat) <- colnames(metadata)
    metadata <- rbind(metadata, na_mat)
  }
  # Make metadata cells match dataset cell ordering
  metadata <- metadata[cells, , drop = FALSE]
  proj$cell_metadata <- metadata
  return(proj)
}
#' @param dataset_name (character) Name of the dataset to add metadata to.
#' If not given, the first dataset in the project is used.
#' @rdname add_cell_metadata
#' @export
add_cell_metadata.MarchRProject <- function(
  proj,
  metadata,
  dataset_name = character(0),
  overwrite = FALSE
) {
  dataset_name <- select_dataset_name(proj, dataset_name)
  proj$datasets[[dataset_name]] <- add_cell_metadata(
    proj$datasets[[dataset_name]],
    metadata,
    overwrite = overwrite
  )
  return(proj)
}

########################################################################
# remove_cell_metadata() method definition
########################################################################

#' Remove cell metadata
#'
#' @param proj (MarchRDataset or MarchRProject) Object to remove metadata from.
#' @param metadata_name (character) Metadata cols to remove.
#' @param ... Additional arguments passed to specific methods.
#' @export
remove_cell_metadata <- function(proj, metadata_name, ...) {
  UseMethod("remove_cell_metadata")
}

#' @export
remove_cell_metadata.MarchRDataset <- function(
  proj,
  metadata_name
) {
  assert_for(metadata_name, "character")
  if (is.null(proj$cell_metadata)) {
    return(proj)
  }
  assert_for(proj$cell_metadata, c("data.frame", "matrix"))
  keep <- setdiff(rownames(proj$cell_metadata), metadata_name)
  proj$cell_metadata <- proj$cell_metadata[, keep, drop = FALSE]
  return(proj)
}

#' @export
remove_cell_metadata.MarchRProject <- function(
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


########################################################################
# get_cell_metadata() method definition
########################################################################

#' Get cell metadata
#'
#' @param proj (MarchRDataset or MarchRProject) Object to get metadata from.
#' @return (data.frame or matrix) Cell metadata.  If proj is a MarchRProject,
#' returns metadata concatted across all datasets.
#' @details
#' Requires the metadata from every dataset to have the same feature names.
#' @export
#' @rdname get_cell_metadata
get_cell_metadata <- function(proj, ...) {
  UseMethod("get_cell_metadata")
}
#' @export
#' @rdname get_cell_metadata
get_cell_metadata.MarchRDataset <- function(proj) {
  if (is.null(proj$cell_metadata)) {
    return(NULL)
  }
  assert_for(proj$cell_metadata, c("data.frame", "matrix"))
  return(proj$cell_metadata)
}
#' @param dataset_names (character) Names of datasets to get metadata from.
#' If not given, all datasets are used.
#' @param append_dataset_names (logical) If TRUE, append dataset names to cell names.  Helps to distinguish cells with
#' the same name across datasets.
#' @param add_dataset_column (logical) If TRUE, add a column with the dataset name to the metadata.
#' @rdname get_cell_metadata
get_cell_metadata.MarchRProject <- function(
  proj,
  dataset_names = character(0),
  add_dataset_column = TRUE,
  append_dataset_names = FALSE
) {
  assert_for(dataset_names, "character")
  if (length(dataset_names) == 0) {
    dataset_names <- names(proj$datasets)
  } else {
    # Make sure that all dataset_names are in the project
    assertthat::assert_that(
      all(dataset_names %in% names(proj$datasets)),
      msg = "Some dataset names are not in the project."
    )
  }
  res <- purrr::map(
    dataset_names,
    ~ get_cell_metadata(proj$datasets[[.x]])
  )
  # Add dataset name to each metadata data.frame as a feature
  for (dset_name in seq_along(res)) {
    if (is.null(res[[dset_name]])) {
      res[[dset_name]] <- NULL
    } else {
      res[[dset_name]] <- as.data.frame(res[[dset_name]])
      if (add_dataset_column) {
        res[[dset_name]]$dataset_name <- dset_name
      }
    }
  }
  if (append_dataset_names) {
    for (dset_name in seq_along(res)) {
      rownames(res[[dset_name]]) <- paste0(
        rownames(res[[dset_name]]),
        "_",
        dset_name
      )
    }
  }
  res <- do.call(cbind, res)
  if (is.null(res)) {
    return(NULL)
  }
  return(res)
}
