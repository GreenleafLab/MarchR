# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

#' Smart selection for an assay name in a BPCells{Project, Dataset} object.
#' @param proj (MarchRDataset | MarchRProject) The project or dataset to select the assay from.
#' @param assay_name (character) The name of the assay to select.
#' If not provided, and there is only one assay in the project or dataset,
#' that assay will be selected.
#' @details
#' Will error out in the following cases:
#' - If there are multiple assays in the project or dataset and no assay name is provided.
#' - If the provided assay name does not match any assay in the project or dataset
#' - If there are no assays in the project or dataset
#' @return (character) The name of the selected assay.
#' @keywords internal
#' @export
select_assay_name <- function(
  proj,
  assay_name = character(0)
) {
  assert_for(proj, c("MarchRDataset", "MarchRProject"))
  assert_for(assay_name, "character")
  assertthat::assert_that(
    length(assay_name) <= 1,
    msg = "Can only select one assay at a time."
  )
  all_assays <- get_assay_names(proj)
  if (is(proj, "MarchRProject")) {
    all_assays <- unique(unlist(all_assays))
  }
  if (length(all_assays) == 0) {
    rlang::abort(
      "No assays found in project or dataset. Please insert an assay first."
    )
  } else if (length(all_assays) > 1) {
    if (identical(assay_name, character(0))) {
      rlang::abort(
        "Multiple assays found in project or dataset. Please specify `assay_name`."
      )
    } else if (!(assay_name %in% all_assays)) {
      rlang::abort(sprintf(
        "Assay %s not found in project or dataset.",
        assay_name
      ))
    }
  } else if (length(all_assays) == 1) {
    if (identical(assay_name, character(0))) {
      assay_name <- all_assays[1]
    } else if (!(assay_name %in% all_assays)) {
      rlang::abort(sprintf(
        "Assay %s not found in project or dataset.",
        assay_name
      ))
    }
  }
  return(assay_name)
}

########################################################################
# get_feature_names() method definition
########################################################################

#' Get all feature names
#' @param proj (MarchRDataset or MarchRProject) Object to get feature names from.
#' @param assay_names (character) Names of assays to get feature names from. If empty, all assays are used.
#' @return A list of feature names for each assay in the project or dataset.
#' with names as dataset names and values as feature names for each assay.
#' @details
#' Requires the matrices in the project or dataset to have the same feature names, if they have the same assay name.
#' @name get_feature_names
NULL

#' @export
#' @noRd
get_feature_names <- function(proj, assay_names = character(0), ...) {
  UseMethod("get_feature_names")
}

#' @export
#' @rdname get_feature_names
get_feature_names.MarchRDataset <- function(
  proj,
  assay_names = character(0)
) {
  assert_for(assay_names, c("character"))
  # If assay_names is empty, use all assays in the dataset
  if (length(assay_names) == 0) {
    assay_names <- get_assay_names(proj)
  } else {
    # Check that all assay names are valid
    assertthat::assert_that(
      all(assay_names %in% get_assay_names(proj)),
      msg = "Assay names not found in dataset."
    )
  }
  # Get feature names for each assay
  feature_names <- purrr::map(
    assay_names,
    ~ rownames(proj$matrices[[.x]])
  )
  return(feature_names)
}
#' @export
#' @rdname get_feature_names
get_feature_names.MarchRProject <- function(proj, assay_names = character(0)) {
  assert_for(assay_names, "character")
  if (length(assay_names) == 0) {
    assay_names <- get_assay_names(proj)
  } else {
    # Check that all assay names are valid
    assertthat::assert_that(
      all(assay_names %in% get_assay_names(proj)),
      msg = "Assay names not found in dataset."
    )
  }
  # Some assays will be missing in some datasets, so we need to check all
  # datasets to get the feature names of each assay.
  # If two datasets have matrices with the same assay name, they should have the same feature names.
  # We can skip the checking and just use the first non-empty dataset's feature names after validating assay alignment.
  if (!all(unlist(validate_assay_alignment(proj, assay_names)))) {
    rlang::abort(
      "Assays are not aligned across datasets. Please align assays first."
    )
  }
  feature_names <- list()
  for (assay_name in assay_names) {
    for (dataset_name in names(proj$datasets)) {
      # Check if the dataset has the
      # assay_name in its matrices
      if (assay_name %in% names(proj$datasets[[dataset_name]]$matrices)) {
        feature_names[[assay_name]] <- rownames(
          proj$datasets[[dataset_name]]$matrices[[assay_name]]
        )
        break # We can stop checking other datasets for this assay
      }
    }
    # If no feature names were found for this assay, return an error
    if (is.null(feature_names[[assay_name]])) {
      rlang::abort(sprintf(
        "Assay '%s' not found in any dataset.",
        assay_name
      ))
    }
  }
  return(feature_names)
}

########################################################################
# get_assay_names() method definition
########################################################################

#' Get assay names from a MarchRProject or MarchRDataset.
#' @param proj (MarchRDataset or MarchRProject) Object to query.
#' @name get_assay_names
NULL

#' @export
#' @noRd
get_assay_names <- function(proj, ...) {
  UseMethod("get_assay_names")
}
#' @export
#' @rdname get_assay_names
get_assay_names.MarchRDataset <- function(
  proj
) {
  return(names(proj$matrices))
}
#' @param datasets (character) Which datasets to retrieve assay names from.  If NULL return assay names within all datasets.
#' @param as_list (logical) If TRUE, return a list of assay names for each dataset.  Else, return a single vector of unique assay names across all datasets.
#' @export
#' @rdname get_assay_names
get_assay_names.MarchRProject <- function(
  proj,
  datasets = NULL,
  as_list = FALSE
) {
  assert_for(datasets, c("NULL", "character"))
  assay_names <- character(0)
  if (is(datasets, "NULL")) {
    datasets <- names(proj$datasets)
  }
  assay_names <- purrr::map(
    datasets,
    ~ get_assay_names(proj$datasets[[.x]])
  )
  if (as_list) {
    return(assay_names)
  }
  assay_names <- assay_names %>%
    unlist(use.names = FALSE) %>%
    unique()
  return(assay_names)
}

########################################################################
# align_assays() method definition
########################################################################

#' Align assays in a MarchRProject.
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


#' Check whether assays in a MarchRProject have the same features
#' @param proj (MarchRProject) Object with matrices inserted into datasets.
#' @param assays (character) Vector of assay names to check.
#' @return (list) A list with assay names as keys and boolean values
#' indicating whether the assays are aligned.
validate_assay_alignment <- function(proj, assays = NULL) {
  assert_for(proj, "MarchRProject")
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
