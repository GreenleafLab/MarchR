# Copyright 2025 BPCellsProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

########################################################################
# get_assay_names() method definition
########################################################################

#' @export
get_assay_names <- function(proj, ...) {
  UseMethod("get_assay_names")
}
#' Get all assay names
#' @export
get_assay_names.BPCellsDataset <- function(
  proj
) {
  return(names(proj$matrices))
}
#' Get all assay names
#' @param dataset (character) Which datasets to retrieve assay names from.  If NULL return assay names within all datasets.
#' @export
get_assay_names.BPCellsProject <- function(
  proj,
  datasets = NULL
) {
  assert_for(datasets, c("NULL", "character"))
  assay_names <- character(0)
  if (is(datasets, "NULL")) {
    datasets <- names(proj$datasets)
  }
  assay_names <- purrr::map(
    datasets,
    ~ get_assay_names(proj$datasets[[.x]])
  ) %>%
    unlist(use.names = FALSE)
  assay_names <- unique(assay_names)
  return(assay_names)
}


########################################################################
# align_assays() method definition
########################################################################

#' @export
align_assays <- function(proj, assays = NULL) {
  assert_for(assays, c("NULL", "character"))
  all_assays <- get_assay_names(proj)
  if (is(assays, NULL)) {
    assays <- get_assay_names(proj)
  } else {
    assert_that(
      all(assays %in% all_assays),
      msg = "Assay names not found in project."
    )
  }

  # Apply intersect to all matrices with the same assay name
  for (assay_name in assays) {
    feature_names <- list()
    # First loop gets the feature names for each dataset
    for (dataset_name in names(proj$datasets)) {
      # Ignore missing matrices
      if (!(assay_name %in% names(proj$datasets[[dataset_name]]$matrices))) {
        next
      }
      feature_names[[dataset_name]] <- rownames(proj$datasets[[
        dataset_name
      ]]$matrices[[assay_name]])
    }
    # Second loop subsets the matrices to the intersect of all features.
    feature_names <- purrr::reduce(feature_names, intersect)
    for (dataset_name in names(proj$datasets)) {
      # Ignore missing matrices
      if (!(assay_name %in% names(proj$datasets[[dataset_name]]$matrices))) {
        next
      }
      proj$datasets[[dataset_name]]$matrices[[assay_name]] <- proj$datasets[[
        dataset_name
      ]]$matrices[[assay_name]][feature_names, ]
    }
  }
  # Note in project object assays that have been aligned
  for (assay_name in assays) {
    proj$project_attr$feats_matching[[assay_name]] <- TRUE
  }
  return(proj)
}


#' Check whether assays in a BPCellsProject have the same features
#' @param proj (BPCellsProject) Object with matrices inserted into datasets.
#' @param assays (character) Vector of assay names to check.
validate_assay_alignment <- function(proj, assays = NULL) {
  assert_for(proj, "BPCellsProject")
  assert_for(assays, c("NULL", "character"))
  if (is.null(assays)) {
    assays <- get_assay_names(proj)
  }
  #if (is(assays, "character") || is(assays, "list")) {
  # if (is(assay, "list")) {
  #   # Get unique assay names from the list of character vectors
  #   assay <- unique(unlist(assays))
  # }
  #assays <- setNames(as.list(rep(FALSE, length(assays))), assays)
  #}
  assay_lengths <- list()
  res <- list()
  # Check each assay across all datasets
  for (assay_name in assays) {
    row_names <- list()
    # Compare each matrix's assay's rownames to the first matrix of this assay type
    # Assign false if the intersect is not equal
    first_matrix <- TRUE
    for (dset_name in names(proj$datasets)) {
      # Skip if a dataset doesn't have an assay
      if (!(assay_name %in% names(proj$datasets[[dset_name]]$matrices))) {
        next
      }
      curr_row_names <- rownames(proj$datasets[[dset_name]]$matrices[[
        assay_name
      ]])
      if (first_matrix) {
        row_names <- curr_row_names
        first_matrix <- FALSE
      } else if (
        # Comparison between length of intersect, and the length of first matrix rownames
        length(intersect(row_names, curr_row_names)) != length(row_names)
      ) {
        res[[assay_name]] <- FALSE
        break
      }
    }
    # Give that assay a TRUE alignment value if all intersections seemed reasonable
    res[[assay_name]] <- TRUE
  }
  return(res)
}
