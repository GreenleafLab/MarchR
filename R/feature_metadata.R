# Copyright 2025 BPCellsProjects contributors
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
#' @param proj (BPCellsDataset or BPCellsProject) Object to add metadata to.
#' @param metadata (data.frame or matrix) Metadata to add.
#' @param overwrite (logical) Whether to overwrite existing metadata with the same names.
#' @param ... Additional arguments passed to specific methods.
#' @rdname add_feature_metadata
#' @export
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
add_feature_metadata.BPCellsProject <- function(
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
  if (!validate_assay_alignment(proj, assay_name)) {
    rlang::abort(sprintf(
      "Features must be aligned in the assay '%s' before adding metadata.",
      assay_name
    ))
  }
  # Make sure that all metadata columns are present in the assay
  assay_feature_names <- get_feature_names(proj, assay_name)[[assay_name]]
  if (!all(colnames(metadata) %in% assay_feature_names)) {
    rlang::abort(sprintf(
      "Not all metadata columns are present in the assay '%s'. Please check the column names.",
      assay_name
    ))
  }
  # Reorder metadata to match the assay feature names, and fill missing features with NA
  missing <- setdiff(assay_feature_names, colnames(metadata))
  if (length(missing) > 0) {
    na_mat <- matrix(NA, nrow = nrow(metadata), ncol = length(missing))
    colnames(na_mat) <- missing
    metadata <- cbind(metadata, na_mat)
  }
  metadata <- metadata[, assay_feature_names, drop = FALSE]
  proj$feature_metadata[[assay_name]] <- metadata
  return(proj)
}
