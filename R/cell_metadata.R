# Functions for managing cell metadata

########################################################################
# add_cell_metadata() method definition
########################################################################

#' Add cell metadata
#'
#' @param proj (MarchRDataset or MarchRProject) Object to add metadata to.
#' @param metadata (data.frame; matrix) Metadata to add, with one row per
#' metadata entry and one column per cell.
#' @param ... Additional arguments passed to specific methods.
#' @param overwrite (logical) If TRUE, overwrite existing metadata with the same
#'   name.
#' @details
#' This function adds metadata to a dataset or project.
#' The ordering of the metadata columns must match the cell names in the dataset. If only some cells are given in the metadata, the remaining cells
#' will be filled with 'NA', if they exist in the dataset.   Cells must be aligned across matrices and fragments.
#' @name add_cell_metadata
NULL

#' @export
#' @noRd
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
  # Check that at least one of the metadata rows is a cell name that exists in the dataset
  if (!any(rownames(metadata) %in% cells)) {
    stop(
      "Metadata must contain at least one cell that exists in the cell names of the dataset."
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
#' If not given, all datasets are used.
#' @details
#' If adding metadata to multiple datasets, the metadata will be split by dataset based on cell names.
#' This requires that cell names are unique across datasets.
#' @rdname add_cell_metadata
#' @export
add_cell_metadata.MarchRProject <- function(
  proj,
  metadata,
  dataset_name = character(0),
  overwrite = FALSE
) {
  if (length(dataset_name) == 1) {
    dataset_name <- select_dataset_name(proj, dataset_name)
    proj$datasets[[dataset_name]] <- add_cell_metadata(
      proj$datasets[[dataset_name]],
      metadata,
      overwrite = overwrite
    )
  } else {
    dataset_names <- select_dataset_names(proj, dataset_name)
    # Split metadata by dataset
    dataset_cell_names <- purrr::map(
      proj$datasets[dataset_names],
      ~ cell_names(.x)
    )
    for (dset in dataset_names) {
      cells_in_dset <- dataset_cell_names[[dset]]
      metadata_in_dset <- metadata[
        rownames(metadata) %in% cells_in_dset,
        ,
        drop = FALSE
      ]
      proj$datasets[[dset]] <- add_cell_metadata(
        proj$datasets[[dset]],
        metadata_in_dset,
        overwrite = overwrite
      )
    }
  }
  return(proj)
}

########################################################################
# add_cell_metadata_col() method definition
########################################################################

#' @export
#' @noRd
add_cell_metadata_col <- function(
  proj,
  values,
  col_name,
  overwrite = FALSE,
  ...
) {
  UseMethod("add_cell_metadata_col")
}

#' @describeIn add_cell_metadata Add a column to cell metadata
#' @param values (vector) Values to add as a new metadata column, with names set as cell names.
#' If names are not set, values will be matched to cells by order.  If the names are not set and the
#' length of values does not match the number of cells, an error will be thrown.
#' @param col_name (character) Name of the metadata column to add.
#' @export
add_cell_metadata_col.MarchRDataset <- function(
  proj,
  values,
  col_name,
  overwrite = FALSE
) {
  assert_for(col_name, "character")
  assert_for(values, c("numeric", "character", "factor", "logical", "integer"))
  if (length(col_name) != 1) {
    stop("col_name must be a single character string.")
  }
  if (
    !is.null(proj$cell_metadata) &&
      (col_name %in% colnames(proj$cell_metadata)) &&
      !overwrite
  ) {
    stop(
      "Metadata column already exists. Set `overwrite = TRUE` to overwrite existing metadata."
    )
  }
  cells <- cell_names(proj)
  if ((length(cells) != length(values)) && (is.null(names(values)))) {
    stop(
      "Length of values must match number of cells in dataset, or values must be named with cell names."
    )
  }
  if (!is.null(names(values))) {
    # Match values to cells by name
    if (!any(names(values) %in% cells)) {
      stop(
        "Values must contain at least one cell that exists in the cell names of the dataset."
      )
    }
    values <- values[cells]
    # Create NAs for cells that are missing in values
    missing <- setdiff(cells, names(values))
    if (length(missing) > 0) {
      na_vec <- rep(NA, length(missing))
      names(na_vec) <- missing
      values <- c(values, na_vec)
    }
    values <- values[cells]
  }
  new_metadata <- tibble::tibble(!!rlang::sym(col_name) := values)
  # If there is existing metadata, add to it
  if (!is.null(proj$cell_metadata)) {
    if (overwrite && col_name %in% colnames(proj$cell_metadata)) {
      proj$cell_metadata[[col_name]] <- values
    } else {
      proj$cell_metadata <- dplyr::bind_cols(
        proj$cell_metadata,
        new_metadata
      )
    }
  } else {
    suppressWarnings(rownames(new_metadata) <- cells)
    proj$cell_metadata <- new_metadata
  }
  return(proj)
}
#' @param dataset_name (character) Name of the dataset to add metadata column to.
#' If not given, all datasets are used.
#' @describeIn add_cell_metadata Add a column to cell metadata
#' @export
add_cell_metadata_col.MarchRProject <- function(
  proj,
  values,
  col_name,
  dataset_name = character(0),
  overwrite = FALSE
) {
  assert_for(col_name, "character")
  assert_for(values, c("numeric", "character", "factor", "logical", "integer"))
  if (length(col_name) != 1) {
    stop("col_name must be a single character string.")
  }

  if (length(dataset_name) == 1) {
    dataset_name <- select_dataset_name(proj, dataset_name)
    proj$datasets[[dataset_name]] <- add_cell_metadata_col(
      proj$datasets[[dataset_name]],
      values,
      col_name,
      overwrite = overwrite
    )
  } else {
    dataset_names <- select_dataset_names(proj, dataset_name)
    # Split values by dataset if named
    if (is.null(names(values))) {
      if (length(values) != length(cell_names(proj))) {
        stop(
          "When adding metadata column to multiple datasets, values must be named with cell names."
        )
      }
    }
    dataset_cell_names <- purrr::map(
      proj$datasets[dataset_names],
      ~ cell_names(.x)
    )
    for (dset in dataset_names) {
      cells_in_dset <- dataset_cell_names[[dset]]
      values_in_dset <- values[names(values) %in% cells_in_dset]
      proj$datasets[[dset]] <- add_cell_metadata_col(
        proj$datasets[[dset]],
        values_in_dset,
        col_name,
        overwrite = overwrite
      )
    }
  }
  return(proj)
}

########################################################################
# remove_cell_metadata() method definition
########################################################################

#' Remove cell metadata
#'
#' @param proj (MarchRDataset or MarchRProject) Object to remove metadata from.
#' @param col_name (character) Metadata cols to remove.  If not provided, removes all metadata.
#' @param ... Additional arguments passed to specific methods.
#' @export
remove_cell_metadata <- function(proj, col_name, ...) {
  UseMethod("remove_cell_metadata")
}
#' @export
remove_cell_metadata.MarchRDataset <- function(
  proj,
  col_name = character(0)
) {
  assert_for(col_name, "character")
  assert_for(proj$cell_metadata, c("data.frame", "matrix"))
  if (is.null(proj$cell_metadata)) {
    return(proj)
  }
  if (length(col_name) == 0) {
    proj$cell_metadata <- NULL
    return(proj)
  }
  keep <- setdiff(colnames(proj$cell_metadata), col_name)
  proj$cell_metadata <- proj$cell_metadata[, keep, drop = FALSE]
  return(proj)
}

#' @export
remove_cell_metadata.MarchRProject <- function(
  proj,
  col_name = character(0),
  dataset_name = character(0)
) {
  dataset_name <- select_dataset_name(proj, dataset_name)
  proj$datasets[[dataset_name]] <- remove_cell_metadata(
      proj$datasets[[dataset_name]],
      col_name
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
#' Requires the metadata from every dataset to have the same metadata feature names.
#' @name get_cell_metadata
NULL

#' @export
#' @noRd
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
  metadata <- proj$cell_metadata %>% as.data.frame()
  suppressWarnings(rownames(metadata) <- cell_names(proj))
  return(metadata)
}
#' @param dataset_names (character) Names of datasets to get metadata from.
#' If not given, all datasets are used.
#' @param append_dataset_names (logical) If TRUE, append dataset names to cell names.  Helps to distinguish cells with
#' the same name across datasets.
#' @param add_dataset_column (logical) If TRUE, add a column with the dataset name to the metadata.
#' @rdname get_cell_metadata
#' @export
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
  ) %>%
    rlang::set_names(dataset_names)
  # Add dataset name to each metadata data.frame as a feature

  for (dset_name in names(res)) {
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
  res <- dplyr::bind_rows(res)
  if (is.null(res)) {
    return(NULL)
  }
  return(res)
}
