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
