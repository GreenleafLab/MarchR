# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

########################################################################
# add_feature_metadata() method definition
########################################################################

#' Add feature metadata to a  project.
#' @param proj (MarchRDataset or MarchRProject) Object to add metadata to.
#' @param metadata (data.frame or matrix) Metadata to add.
#' @param overwrite (logical) Whether to overwrite existing metadata with the same names.
#' @param ... Additional arguments passed to specific methods.
#' @name add_feature_metadata
NULL

#' @export
#' @noRd
add_feature_metadata <- function(
  proj,
  metadata,
  assay_name = character(0),
  overwrite = FALSE,
  ...
) {
  UseMethod("add_feature_metadata")
}

#' @export
#' @rdname add_feature_metadata
add_feature_metadata.MarchRProject <- function(
  proj,
  metadata,
  assay_name = character(0),
  overwrite = FALSE
) {
  assert_for(metadata, c("data.frame", "matrix"))
  assert_for(assay_name, "character")
  assay_name <- select_assay_name(proj, assay_name)
  # Check if assay_name is in the project's feature metadata
  if (assay_name %in% names(proj$feature_metadata)) {
    if (!overwrite) {
      rlang::abort(sprintf(
        "Feature metadata for assay '%s' already exists. Use `overwrite = TRUE` to replace it.",
        assay_name
      ))
    }
  }
  # Validate assay alignment
  if (!all(unlist(validate_assay_alignment(proj, assay_name)))) {
    rlang::abort(sprintf(
      "Features must be aligned in the assay '%s' before adding metadata.",
      assay_name
    ))
  }
  # Make sure that all metadata columns are present in the assay
  assay_feature_names <- get_feature_names(proj, assay_name)[[assay_name]]
  if (!all(rownames(metadata) %in% assay_feature_names)) {
    rlang::abort(sprintf(
      "Not all metadata columns are present in the assay '%s'. Please check the column names.",
      assay_name
    ))
  }
  # Reorder metadata to match the assay feature names, and fill missing features with NA
  missing <- setdiff(assay_feature_names, rownames(metadata))
  if (length(missing) > 0) {
    na_mat <- matrix(NA, nrow = nrow(metadata), ncol = length(missing))
    colnames(na_mat) <- missing
    metadata <- cbind(metadata, na_mat)
  }
  metadata <- metadata[assay_feature_names, , drop = FALSE]
  proj$feature_metadata[[assay_name]] <- metadata
  return(proj)
}

########################################################################
# get_feature_metadata() method definition
########################################################################

#' Get feature metadata
#'
#' @param proj (MarchRProject) Object to get metadata from.
#' @param assay_names (character) Names of assays to get metadata from.
#' If not given, all assayas are used.
#' @param add_assay_column (logical) If TRUE, add a column with the assays name to the metadata.
#' @param append_assay_names (logical) If TRUE, append assays names to cell names.  Helps to distinguish features with the
#' same name across multiple assays
#' @return (data.frame or matrix) Cell metadata.  If proj is a MarchRProject,
#' returns metadata concatted across all assays.
#' @details
#' Requires the metadata from every assay to have the same feature names.
#' @name get_feature_metadata
NULL

#' @export
#' @noRd
get_feature_metadata <- function(
  proj,
  assay_names = character(0),
  add_assay_column = TRUE,
  append_assay_names = FALSE,
  overwrite = TRUE,
  ...
) {
  UseMethod("get_feature_metadata")
}

#' @rdname get_feature_metadata
#' @export
get_feature_metadata.MarchRProject <- function(
  proj,
  assay_names = character(0),
  add_assay_column = TRUE,
  append_assay_names = FALSE,
  overwrite = TRUE,
  ...
) {
  assert_for(assay_names, "character")
  if (length(assay_names) == 0) {
    assay_names <- get_assay_names(proj)
  } else {
    # Make sure that all dataset_names are in the project
    assertthat::assert_that(
      all(assay_names %in% get_assay_names(proj)),
      msg = "Some dataset names are not in the project."
    )
  }
  res <- list()
  for (assay_name in assay_names) {
    if (assay_name %in% names(proj$feature_metadata)) {
      res[[assay_name]] <- as.data.frame(proj$feature_metadata[[assay_name]])
      if (add_assay_column) {
        res[[assay_name]]$assay_name <- assay_name
      }
    }
  }
  if (append_assay_names) {
    for (assay_name in seq_along(res)) {
      rownames(res[[assay_name]]) <- paste0(
        rownames(res[[assayname]]),
        "_",
        assay_name
      )
    }
  }
  names(res) <- NULL
  res <- do.call(rbind, res)
  if (is.null(res)) {
    return(NULL)
  }
  return(res)
}
