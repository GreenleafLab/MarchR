# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

#' Add a tile matrix/matrices given specified fragments
#'
#' @param proj MarchRProject/MarchRDataset
#' @param ranges (GRanges; optional) The genomic ranges to use for the tile matrix.
#' Ignores tile_size, blacklist, exclude_chr, and binarize if given.
#' @param blacklist (Granges; boolean) A set of genomic ranges to exclude from the tile matrix. If
#' is instead `TRUE`, uses the `blacklist` from the `Genome` object in the project.  If `FALSE`, no blacklist is applied.
#' @param chrom_sizes (data.frame; optional) A data frame with chromosome sizes to use for the tile matrix.
#' If not provided, uses the chromosome sizes from the `Genome` object in the project.
#' @param exclude_chr (character) A character vector of chromosome names to exclude from the tile matrix.
#' @param tile_size (numeric) The size of the tiles used for binning counts in the "TileMatrix".
#' @param mode (factor) One of `insertions` or `fragments`.  If `insertions`, start and end coordinates are separately overlapped with
#' each tile.  If `fragments`, the each fragment can contribute at most 1 count to each tile, even if both the start and end coordinates overlap.
#' @param return_matrix (boolean) If `TRUE`, returns the tile matrix as a `IterableMatrix` objects instead of adding it to the project/dataset.
#' Within the MarchRProject context, this will instead return a names list of `IterableMatrix` objects, one for each dataset.
#' @return
#' If `return_matrix` is `TRUE`, returns a `IterableMatrix` object containing the tile matrix. or a list of `IterableMatrix` objects if
#' proj is a `MarchRProject`.  Otherwise, returns `proj` with the tile matrix/matrices added as an assay.
#' @param ... Additional arguments passed to `BPCells::tile_matrix()`.
#' @return A `MarchRDataset`/`MarchRProject` object with a new assay containing the tile matrix.
#' @details
#' Calls `BPCells::tile_matrix()` to convert each `IterableMatrix` object into a tile matrix.
#' @name add_tile_matrix
NULL

#' @noRd
add_tile_matrix <- function(
  proj,
  ranges = NULL,
  blacklist = TRUE,
  chrom_sizes = NULL,
  exclude_chr = c("chrM", "chrY"),
  tile_size = 500,
  mode = c("insertions", "fragments"),
  return_matrix = FALSE,
  ...
) {
  UseMethod("add_tile_matrix")
}
#' @rdname add_tile_matrix
#' @param genome (Genome; optional) The genome object to use for grabbing chromosome sizes, and blacklist regions.
#' @param frags_name (character) The name of the fragment assay to use for the tile matrix.
#' If there is only one fragment assay in the dataset/project and `frag_name` is not provided, it will be used.
#' If there are multiple fragment assays, `frag_name` must be provided.
#' @param output_assay_name (character) Name of the assay to store the tile matrix in.
#' If not provided, defaults to "TileMatrix".
add_tile_matrix.MarchRDataset <- function(
  proj,
  frags_name = NULL,
  output_assay_name = "TileMatrix",
  genome = NULL,
  ranges = NULL,
  blacklist = TRUE,
  chrom_sizes = NULL,
  exclude_chr = c("chrM", "chrY"),
  tile_size = 500,
  mode = c("insertions", "fragments"),
  return_matrix = FALSE,
  ...
) {
  if (length(frags_name) == 0) {
    frags_name <- select_fragment_name(proj, frags_name = frags_name)
  }
  mode <- match.arg(mode)

  # If ranges is not given, try to build a range from chrom_sizes, exclude_chr
  if (is.null(ranges)) {
    if (is.null(chrom_sizes) && is(genome, "Genome")) {
      chrom_sizes <- get_chrom_sizes(proj)
    } else {
      assertthat::assert_that(
        is.data.frame(chrom_sizes),
        msg = "chrom_sizes must be given if ranges and genome are not provided."
      )
    }
    assert_for(exclude_chr, "character")
    if (length(exclude_chr) > 0) {
      chrom_sizes <- chrom_sizes[!chrom_sizes$seqnames %in% exclude_chr, ]
    }
    # todo: build ranges out of chrom_sizes, blacklist, exclude_chr, and tile_size
    ranges <- BPCells::normalize_ranges(chrom_sizes)
    ranges$tile_width <- tile_size
    # remove excluded chromosomes, blacklist regions
    ranges <- ranges[!ranges$seqnames %in% exclude_chr]
  }
  # Set up blacklist
  if (blacklist == TRUE) {
    assertthat::assert_that(
      is(genome, "Genome"),
      msg = "genome must be provided if blacklist is TRUE."
    )
    blacklist <- get_blacklist(genome)
  } else if (blacklist == FALSE) {
    blacklist = tibble::tibble(
      seqnames = character(0),
      start = integer(0),
      end = integer(0)
    )
  }
  assert_for(blacklist, c("GRanges", "logical"))
  frags <- get_fragments(proj, frags_name) %>%
    BPCells::select_chromosomes(as.character(ranges$chr)) %>%
    select_regions(blacklist, invert_selection = TRUE)
  tile_matrix <- BPCells::tile_matrix(
    frags,
    ranges = ranges,
    mode = mode,
    explicit_tile_names = TRUE
  )
  if (return_matrix) {
    return(tile_matrix)
  }
  # Put tile matrix into project
  proj <- add_matrix(
    proj,
    tile_matrix,
    assay_name = output_assay_name,
    mat_name = output_assay_name,
    overwrite = TRUE
  )
  return(proj)
}
#' @param dataset_names (character) A vector of dataset names to take the fragments from, and to
#' add the tile matrix to.  If not provided, uses all datasets in the project.
#' @rdname add_tile_matrix
#' @export
add_tile_matrix.MarchRProject <- function(
  proj,
  frags_name = NULL,
  dataset_names = character(0),
  output_assay_name = "TileMatrix",
  ranges = NULL,
  blacklist = TRUE,
  chrom_sizes = NULL,
  exclude_chr = c("chrM", "chrY"),
  tile_size = 500,
  mode = c("insertions", "fragments"),
  return_matrix = FALSE,
  ...
) {
  if (length(frags_name) == 0) {
    frags_name <- select_fragment_name(proj, frags_name = frags_name)
  }
  dataset_names <- select_dataset_names(proj, dataset_names = dataset_names)
  mode <- match.arg(mode)
  # If ranges is not given, try to build a range from chrom_sizes, exclude_chr
  if (is.null(ranges)) {
    if (is.null(chrom_sizes) && !is.null(proj$genome)) {
      chrom_sizes <- get_chrom_sizes(proj)
    } else {
      assertthat::assert_that(
        is.data.frame(chrom_sizes),
        msg = "chrom_sizes must be given if ranges is not provided and project's genome not created."
      )
    }
    chrom_sizes <- BPCells::normalize_ranges(chrom_sizes)
    assert_for(exclude_chr, "character")
    if (length(exclude_chr) > 0) {
      chrom_sizes <- chrom_sizes[!chrom_sizes$chr %in% exclude_chr, ]
    }
    ranges <- chrom_sizes
    # todo: build ranges out of chrom_sizes, blacklist, exclude_chr, and tile_size
    ranges$tile_width <- tile_size
    # remove excluded chromosomes, blacklist regions
    ranges <- ranges[!ranges$chr %in% exclude_chr, ]
  }
  # Set up blacklist
  if (blacklist == TRUE) {
    blacklist <- get_blacklist(proj)
  } else if (blacklist == FALSE) {
    blacklist = tibble::tibble(
      seqnames = character(0),
      start = integer(0),
      end = integer(0)
    )
  }
  assert_for(blacklist, c("GRanges", "logical", "data.frame"))
  # Iteratively rebuild tile matrix for each dataset
  return_mats = list()
  for (dataset_name in dataset_names) {
    # Skip if the fragments are not present in the dataset
    if (!frags_name %in% get_fragment_names(proj, dataset_name)) {
      next
    }
    frags <- get_fragments(proj, dataset_name = dataset_name, frags_name) %>%
      BPCells::select_chromosomes(as.character(ranges$chr)) %>%
      select_regions(blacklist, invert_selection = TRUE)
    tile_matrix <- BPCells::tile_matrix(
      frags,
      ranges = ranges,
      mode = mode,
      explicit_tile_names = TRUE
    )
    if (return_matrix) {
      return_mats[[dataset_name]] <- tile_matrix
      next
    }
    proj <- add_matrix(
      proj,
      tile_matrix,
      dataset_name = dataset_name,
      mat_name = output_assay_name,
      overwrite = TRUE
    )
  }
  if (return_matrix) {
    return(return_mats)
  }
  return(proj)
}
