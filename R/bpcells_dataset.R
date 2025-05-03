# Copyright 2025 BPCellsProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

#' Insert a pre-existing dataset to a BPCellsProject object.
#' @export
insert_dataset <- function(
  proj,
  dataset,
  dataset_name = character(0),
  overwrite = FALSE
) {
  assert_for(proj, "BPCellsProject")
  assert_for(dataset, "BPCellsDataset")
  if ((dataset_name %in% names(proj$datasets)) && (!overwrite)) {
    rlang::abort(sprintf(
      "dataset with name %s already exists in project",
      dataset_name
    ))
  }
  proj$datasets[[dataset_name]] <- dataset
  return(proj)
}

#' Add an empty dataset to a BPCellsProject object.
#' @export
add_dataset <- function(
  proj,
  dataset_name = character(0),
  overwrite = FALSE
) {
  assert_for(proj, "BPCellsProject")
  if ((dataset_name %in% names(proj$datasets)) && (!overwrite)) {
    rlang::abort(sprintf(
      "dataset with name %s already exists in project",
      dataset_name
    ))
  }
  proj$datasets[[dataset_name]] <- BPCellsDataset()
  return(proj)
}

#' @export
subset_matrices <- function(proj, ...) {
  UseMethod("subset_matrices")
}
#' @export
subset_matrices.BPCellsDataset <- function(
  proj,
  feature_subset,
  by_assay = TRUE,
  values_only = FALSE
) {
  if (by_assay) {
    assert_for(feature_subset, c('character', 'logical', 'numeric'))
    proj$matrices <- proj$matrices[feature_subset]
  } else {
    assert_for(feature_subset, c('character', 'logical', 'numeric', 'list'))
    if (is(feature_subset, 'list')) {
      assert_that(all(names(feature_subset) %in% names(x$matrices)))
      for (matrix_name in names(features_subset)) {
        features <- feature_subset[matrix_name]
        assert_for(features, c('character', 'logical', 'numeric'))
        x$matrices[[matrix_name]] <- proj$matrices[[matrix_name]][features]
      }
    } else {
      all_names <- unlist(
        purrr::map(proj$matrices, rownames()),
        use.names = FALSE
      )
      if (!all(feature_subset %in% all_names)) {
        rlang::abort('Features requested that do not exist in a matrix')
      }
      for (matrix_name in names(proj$matrices)) {
        x$matrices[[matrix_name]] <- proj$matrices[[matrix_name]][
          rownames(mat) %in% feature_subset
        ]
      }
    }
  }
  return(x)
}
