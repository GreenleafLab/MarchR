# Copyright 2025 BPCellsProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

#' Run pre-defined quality controls on frags that filters based on the number of frags and
#' tss enrichment on each cell.  Returns both the filtered fragments and the qc metrics.
#' @param frags (IterableFragments) Fragments to be filtered.
#' @param gene_annotations (data.frame-like) Table with at least chr, source, feature, start, end, score,
#' strand, frame, gene_id, and gene_type (See `BPCells::read_gencode_transcripts`)
#' @param blacklist (data.frame-like) Table with at least chr, start, end, and reason.  (See `BPCells::read_encode_blacklist`).
#' @param n_frags (numeric) Minimum threshold number of fragments in each cell for filtering `frags`.
#' @param tss_enrichment (numeric) Minimum threshold tss enrichment in each cell for filtering `frags`.
#' @export
qc_fragments <- function(
  frags,
  gene_annotations,
  blacklist,
  n_frags = 1000,
  tss_enrichment = 10
) {
  # Validate data
  assert_for(frags, "IterableFragments")
  assert_for(gene_annotations, "data.frame")
  assert_for(blacklist, "data.frame")
  assert_for(n_frags, "numeric")
  assert_for(tss_enrichment, "numeric")
  # Perform QC on fragments
  atac_qc <- BPCells::qc_scATAC(frags, gene_annotations, blacklist)
  pass_atac <- atac_qc %>%
    dplyr::filter(nFrags > n_frags, TSSEnrichment > tss_enrichment) %>%
    dplyr::pull(cellName)
  if (identical(pass_atac, character(0))) {
    rlang::abort(
      "All cells filtered during qc.  Consider setting read depth lower."
    )
  }

  frags <- frags %>% select_cells(pass_atac)
  res <- list(
    frags = frags,
    qc = atac_qc
  )
  return(res)
}


########################################################################
# add_fragments() method definition
########################################################################

#' @export
add_fragments <- function(proj, ...) {
  UseMethod("add_fragments")
}

#' Add fragments to a BPCellsDataset
#' @param proj (BPCellsDataset) Object that frags will be added to.
#' @param frags (IterableFragments) Pre-read fragments object that will be added to the object.
#' @param frags_name (character) What `frags` will be named in `proj`.
#' @param fragment_qc (function) Function that will filter for high-quality cells.  QC information will be written into
#' `proj` as well.  If `fragment_qc` is `NULL`, frags will not be filtered.  We recommend using qc_fragments for this step.
#' @param genome (Genome) Genome that is used for fragment qc.  If fragment qc is `NULL`, this will be unused.
#' @export
add_fragments.BPCellsDataset <- function(
  proj,
  frags,
  frags_name,
  fragment_qc = NULL, # can be qc_fragments instead
  genome = NULL
) {
  # Validate data
  assert_for(frags, "IterableFragments")
  assertthat::assert_that(
    (is(frags_name, "character")) && length(frags_name == 1)
  )
  assert_for(fragment_qc, c("function", "NULL"))
  if (is.function(fragment_qc)) {
    assert_for(genome, "Genome")
  }

  # Filter cells based on QC
  if (!is.null(fragment_qc)) {
    qc_res <- fragment_qc(
      frags,
      genome$annotations$transcripts,
      genome$annotations$blacklist
    )
    frags <- qc_res$frags
    qc <- qc_res$qc
    proj$qc_frags[[frags_name]] <- qc
  }

  # Add fragments to the dataset
  proj$fragments[[frags_name]] <- frags

  validate_BPCellsDataset(proj)
  return(proj)
}

#' Add fragments to a BPCellsProject or a BPCellsDataset
#' @param proj (BPCellsProject, BPCellsDataset) Object that frags will be added to.
#' @param frags (IterableFragments) Pre-read fragments object that will be added to the object.
#' @param dataset_name (character) Which dataset in a BPCellsProject that the fragments will be added to.  Ignored if
#' `proj` is a `BPCellsDataset`
#' @param fragment_qc (function) Function that will filter for high-quality cells.  QC information will be written into
#' `proj` as well.  If `fragment_qc` is `NULL`, frags will not be filtered.
#' @details
#' ** Fragment dataset placement **
#' `add_fragments()` attempts to route to the dataset with the same name as `dataset_name`.  In the case
#' that this dataset doesn't exist, this function will add in an empty dataset with name `dataset_name` for the frags
#' to be added to.  However, if dataset_name is `character(0)`, a new dataset will be created with a default name instead.
#' @export
add_fragments.BPCellsProject <- function(
  proj,
  frags,
  frags_name,
  dataset_name = character(0),
  fragment_qc = NULL # can be qc_fragments instead
) {
  # Validate data
  assert_for(proj, "BPCellsProject")
  assert_for(frags, "IterableFragments")
  assert_for(frags_name, "character")
  assert_for(dataset_name, "character")
  # assert_for(fragment_qc, c("function", "NULL"))
  # Determine which dataset to use
  if (identical(dataset_name, character(0))) {
    assertthat::assert_that(
      length(proj$datasets) < 2,
      msg = "`frags_name` must be defined if there is more than one dataset in `proj`"
    )
    if (length(proj$datasets) == 1) {
      dataset_name = names(proj$datasets)[1]
    } else {
      dataset_name <- "dataset_1"
      proj$datasets[[dataset_name]] <- BPCellsDataset()
    }
  }
  if (!(dataset_name %in% names(proj$datasets))) {
    dataset_name <- dataset_name
    proj$datasets[[dataset_name]] <- BPCellsDataset()
  }
  proj$datasets[[dataset_name]] <- add_fragments(
    proj$datasets[[dataset_name]],
    frags,
    frags_name,
    fragment_qc,
    proj$genome
  )
  validate_BPCellsProject(proj)
  return(proj)
}
