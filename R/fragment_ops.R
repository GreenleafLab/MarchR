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
#' @return A `MarchRDataset`/`MarchRProject` object with a new assay containing the tile matrix.
#' @details
#' Calls `BPCells::tile_matrix()` to convert each `IterableMatrix` object into a tile matrix.
add_tile_matrix <- function(
  proj,
  ranges = NULL,
  blacklist = TRUE,
  chrom_sizes = NULL,
  exclude_chr = c("chrM", "chrY"),
  tile_size = 1000,
  mode = c("insertions", "fragments"),
  ...
) {
  UseMethod("add_tile_matrix")
}
#' @rdname add_tile_matrix
#' @param frags_name (character) The name of the fragment assay to use for the tile matrix.
#' If there is only one fragment assay in the dataset/project and `frag_name` is not provided, it will be used.
#' If there are multiple fragment assays, `frag_name` must be provided.
#' @param output_assay_name (character) Name of the assay to store the tile matrix in.
#' If not provided, defaults to "TileMatrix".
add_tile_matrix.MarchRDataset <- function(
  proj,
  frags_name = NULL,
  output_assay_name = "TileMatrix",
  ranges = NULL,
  blacklist = TRUE,
  chrom_sizes = NULL,
  exclude_chr = c("chrM", "chrY"),
  tile_size = 1000,
  mode = c("insertions", "fragments"),
  ...
) {
  if (is.null(frag_name)) {
    frags_name <- select_fragment_name(proj, frags_name = frags_name)
  }
  mode <- match.arg(mode)

  # If ranges is not given, try to build a range from blacklist, chrom_sizes, exclude_chr
  if (is.null(ranges)) {
    if (is.null(chrom_sizes)) {
      chrom_sizes <- get_chrom_sizes(proj)
    }
    assert_for(chrom_sizes, c("data.frame"))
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
    blacklist <- get_blacklist(proj$genome)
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
