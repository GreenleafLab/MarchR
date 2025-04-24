# Copyright 2025 BPCellsProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

#' Add fragments to a BPCellsProject or a BPCellsDataset
#' @param proj (BPCellsProject, BPCellsDataset) Object that frags will be added to.
#' @param frags (IterableFragments) Pre-read fragments object that will be added to the object.
#' @param dataset (character) Which dataset in a BPCellsProject that the fragments will be added to.  Ignored if
#' `proj` is a `BPCellsDataset`
#' @param fragment_qc (function) Function that will filter for high-quality cells.  QC information will be written into
#' `proj` as well.
#' @export
add_fragments <- function(
  proj,
  frags,
  frags_name = character(0),
  dataset = character(0),
  fragment_qc = fragment_qc
) {
  # Validate data
  assert_for(proj, c("BPCellsProject", "BPCellsDataset"))
  assert_for(frags, "IterableFragments")
  assertthat::assert_that((is(dataset, "character")) && length(dataset == 1))
  assert_for(fragment_qc, "function")

  # Filter cells based on QC
  qc_res <- fragment_qc(frags, proj)
  frags <- qc_res$frags
  proj <- qc_res$proj

  # Add fragments to the project
  if (class(proj) == "BPCellsProject") {
    if (dataset %ni% names(proj(datasets))) {
      proj$datasets <- c(proj$datasets, BPCellsDataset(fragments = frags))
    } else {
      proj$datasets[[dataset]]$fragments <- append(
        proj$datasets[[dataset]]$fragments,
        frags_name,
        frags
      )
    }
    validate_BPCellsProject(proj)
    return(proj)
  }

  # Add fragments to the dataset
  proj$fragments <- c(proj$fragments, frags)
  validate_BPCellsDataset(proj)
  return(proj)
}

fragment_qc <- function(
  proj,
  frags
) {
  # Perform QC on fragments
}
