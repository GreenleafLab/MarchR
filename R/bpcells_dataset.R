# Copyright 2025 BPCellsProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

#' Smart selection for a dataset name in a BPCellsProject object.
#' @param proj (BPCellsProject) The project to select the dataset from.
#' @param dataset_name (character) The name of the dataset to select.
#' If not provided, and there is only one dataset in the project,
#' that dataset will be selected.
#' @details
#' Will error out in the following cases:
#'  - If there are multiple datasets in the project and no dataset name is provided.
#'  - If the provided dataset name does not match any dataset in the project
#'  - If there are no datasets in the project
#' @return (character) The name of the selected dataset.
#' @keywords internal
#' @export
select_dataset_name <- function(
  proj,
  dataset_name = character(0)
) {
  assert_for(proj, "BPCellsProject")
  assert_for(dataset_name, "character")
  if (length(proj$datasets) == 0) {
    rlang::abort(
      "No datasets found in project. Please insert a dataset first."
    )
  } else if (length(proj$datasets) > 1) {
    if (identical(dataset_name, character(0))) {
      rlang::abort(
        "Multiple datasets found in project. Please specify `dataset_name`."
      )
    }
    if (!(dataset_name %in% names(proj$datasets))) {
      rlang::abort(sprintf(
        "Dataset %s not found in project.",
        dataset_name
      ))
    }
  } else if (length(proj$datasets) == 1) {
    if (identical(dataset_name, character(0))) {
      dataset_name <- names(proj$datasets)[1]
    } else if (!(dataset_name %in% names(proj$datasets))) {
      rlang::abort(sprintf(
        "Dataset %s not found in project.",
        dataset_name
      ))
    }
  }
  return(dataset_name)
}

#' Insert a dataset to a BPCellsProject object.
#' @param dataset (BPCellsDataset) The dataset to insert.
#' @param dataset_name (character) The name of the dataset to insert.
#' @param overwrite (logical) If TRUE, overwrite any dataset with the same name in the project.
#' @export
insert_dataset <- function(
  proj,
  dataset = BPCellsDataset(),
  dataset_name = character(0),
  overwrite = FALSE
) {
  assert_for(proj, "BPCellsProject")
  assert_for(dataset, "BPCellsDataset")
  assert_for(dataset_name, "character")
  if ((dataset_name %in% names(proj$datasets)) && (!overwrite)) {
    rlang::abort(sprintf(
      "dataset with name %s already exists in project",
      dataset_name
    ))
  }
  proj$datasets[[dataset_name]] <- dataset
  return(proj)
}


#' Select a dataset from a BPCellsProject.
#' @param proj (BPCellsProject) The project to select the dataset from.
#' @param dataset_name (character) The name of the dataset to select. If not provided, and there is only one dataset in the project,
#' that dataset will be selected.  If there are multiple datasets, an error will be thrown.
#' @details
#' Select a dataset from a BPCellsProject.  If there are no datasets in the project,
#' create a new dataset with the name `dataset_1`.
#' @return (list) A list containing the selected dataset under `dataset`, the project with any changes made under `proj`,
#' and the name of the dataset under `dataset_name`.
#' @export
select_dataset <- function(
  proj,
  dataset_name = character(0)
) {
  assert_for(proj, "BPCellsProject")
  assert_for(dataset_name, "character")
  if (length(proj$datasets) == 0) {
    if (length(dataset_name) == 0) {
      dataset_name <- "dataset_1"
    }
    proj$datasets[[dataset_name]] <- BPCellsDataset()
  } else if (length(proj$datasets) == 1) {
    if ((dataset_name %in% names(proj$datasets) || length(dataset_name) == 0)) {
      dataset_name <- names(proj$datasets)[1]
    } else {
      rlang::abort(sprintf(
        "dataset %s not found in project",
        dataset_name
      ))
    }
  } else {
    if (length(dataset_name) == 0) {
      rlang::abort(
        "multiple datasets in project, please specify a dataset name"
      )
    }
    if (!(dataset_name %in% names(proj$datasets))) {
      rlang::abort(sprintf(
        "dataset %s not found in project",
        dataset_name
      ))
    }
  }
  # Getting here means that we were able to match the dataset name
  return(list(
    dataset = proj$datasets[[dataset_name]],
    proj = proj,
    dataset_name = dataset_name
  ))
}
