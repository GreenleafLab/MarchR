# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

#' Add a gene score matrix to a MarchRProject or MarchRDataset
#'
#' Computes gene activity scores as a distance-weighted sum of per-tile
#' accessibility around each gene, following the ArchR gene score model.
#' The model uses an exponential decay function to weight tiles by their
#' distance from gene promoters, with gene boundary constraints to prevent
#' signal bleed from neighboring genes.
#'
#' @param proj (MarchRProject or MarchRDataset) The project or dataset to add
#'   gene scores to.
#' @param genes (data.frame; optional) Gene coordinates with columns `chr`,
#'   `start`, `end`, `strand`, and a gene name column. If not provided, uses
#'   gene annotations from the project's Genome object.
#' @param gene_name_column (character) Column in `genes` to use as gene names.
#'   Default is `"gene_name"`.
#' @param chromosome_sizes (data.frame; optional) Chromosome sizes with columns
#'   `chr`, `start`, `end`. If not provided, uses chromosome sizes from the
#'   project's Genome object.
#' @param blacklist (data.frame; logical; optional) Blacklist regions to exclude.
#'   If `TRUE` (default), uses the blacklist from the project's Genome object.
#'   If `FALSE`, no blacklist is applied. Can also be a data.frame/GRanges of
#'   regions to exclude.
#' @param tile_width (numeric) Width of tiles for binning insertions. Default is 500.
#' @param tile_max_count (numeric) Maximum count per tile (clipping ceiling).
#'   Default is 4, matching ArchR's `ceiling` parameter.
#' @param scale_factor (numeric) Depth normalization scaling factor. Default is
#'   10000, matching ArchR.
#' @param addArchRBug (logical) If `TRUE`, replicate ArchR's handling of nested
#'   genes (genes completely within another gene's body). Default is `FALSE`
#'   (corrected behavior). See `BPCells::gene_score_weights_archr()` for details.
#' @param output_assay_name (character) Name of the assay to store gene scores
#'   in. Default is `"GeneScoreMatrix"`.
#' @param overwrite (logical) If `TRUE`, overwrite an existing assay with the
#'   same name. Default is `FALSE`.
#' @param return_matrix (logical) If `TRUE`, returns the gene score matrix
#'   directly instead of adding it to the project. Default is `FALSE`.
#'
#' @return If `return_matrix` is `FALSE`, returns the project/dataset with
#'   gene scores added as a new assay. If `return_matrix` is `TRUE`, returns
#'   the gene score `IterableMatrix` (or named list for MarchRProject).
#'
#' @details
#' This function wraps `BPCells::gene_score_archr()`, which implements ArchR's
#' gene activity score model:
#'
#' \enumerate{
#'   \item Genome is tiled into bins (default 500bp)
#'   \item For each gene, tiles within 100kb are identified
#'   \item Tiles overlapping other gene bodies are excluded (gene boundary constraint)
#'   \item Remaining tiles are weighted by distance: \eqn{e^{-|d|/5000} + e^{-1}}
#'   \item Weighted tile counts are summed per gene and depth-normalized
#' }
#'
#' This corresponds to ArchR's `addGeneScoreMatrix()` with default parameters.
#'
#' @seealso
#' \code{\link{add_tile_matrix}} for creating tile matrices
#' \code{\link{set_gene_annotations}} for adding gene annotations
#' \code{BPCells::gene_score_archr} for the underlying implementation
#'
#' @name add_gene_score_matrix
NULL

#' @export
#' @noRd
add_gene_score_matrix <- function(
  proj,
  frags_name = NULL,
  dataset_names = character(0),
  genome = NULL,
  genes = NULL,
  gene_name_column = "gene_name",
  chromosome_sizes = NULL,
  blacklist = TRUE,
  tile_width = 500,
  tile_max_count = 4,
  scale_factor = 10000,
  addArchRBug = FALSE,
  output_assay_name = "GeneScoreMatrix",
  overwrite = FALSE,
  return_matrix = FALSE
) {
  UseMethod("add_gene_score_matrix")
}

#' @rdname add_gene_score_matrix
#' @param frags_name (character) Name of the fragment assay to use. If there is
#'   only one fragment assay, it will be auto-selected.
#' @param genome (Genome; optional) Genome object to use for gene annotations,
#'   chromosome sizes, and blacklist. Used for MarchRDataset method when the
#'   dataset is not part of a project.
#' @export
add_gene_score_matrix.MarchRDataset <- function(
  proj,
  frags_name = NULL,
  genome = NULL,
  genes = NULL,
  gene_name_column = "gene_name",
  chromosome_sizes = NULL,
  blacklist = TRUE,
  tile_width = 500,
  tile_max_count = 4,
  scale_factor = 10000,
  addArchRBug = FALSE,
  output_assay_name = "GeneScoreMatrix",
  overwrite = FALSE,
  return_matrix = FALSE
) {
  # Resolve which fragment object to use for tile counting
  if (is.null(frags_name) || length(frags_name) == 0) {
    frags_name <- select_fragment_name(proj, frags_name = character(0))
  }
  frags <- get_fragments(proj, frags_name)

  # Gene coordinates define the promoter anchors and body boundaries
  # for the distance-weighted scoring model
  if (is.null(genes)) {
    assertthat::assert_that(
      is(genome, "Genome"),
      msg = "genes or genome must be provided to compute gene scores."
    )
    genes <- get_gene_annotations(genome)
  }

  # Chromosome sizes define the tiling boundaries for the genome
  if (is.null(chromosome_sizes)) {
    assertthat::assert_that(
      is(genome, "Genome"),
      msg = "chromosome_sizes or genome must be provided to compute gene scores."
    )
    chromosome_sizes <- get_chrom_sizes(genome)
  }

  # Blacklist regions (e.g., centromeres, high-mappability artifacts) are
  # excluded so their spurious signal doesn't inflate nearby gene scores
  if (isTRUE(blacklist)) {
    if (is(genome, "Genome") && "blacklist" %in% names(genome$annotations)) {
      blacklist <- get_blacklist(genome)
    } else {
      blacklist <- NULL
    }
  } else if (isFALSE(blacklist)) {
    blacklist <- NULL
  }

  # Deduplicate genes by name (e.g., PAR genes appearing on both chrX and chrY).
  # BPCells gene_score_weights_archr uses max(gene_idx) for matrix dims
  # but assigns all gene_names as rownames, causing a dimension mismatch if
  # duplicate names exist.
  if (!is.null(gene_name_column) && gene_name_column %in% colnames(genes)) {
    genes <- genes[!duplicated(genes[[gene_name_column]]), ]
  }

  # Restrict to chromosomes present in both the reference and the fragment data.
  # gene_score_archr() internally reorders chromosome_sizes by chrNames(fragments),
  # so genes on chromosomes absent from fragments would cause index errors.
  valid_chrs <- intersect(unique(chromosome_sizes$chr), chrNames(frags))
  genes <- genes[genes$chr %in% valid_chrs, ]

  # Compute the distance-weighted gene activity score matrix:
  # tiles near the TSS get high weight (exponential decay with distance),
  # tiles inside neighboring gene bodies are excluded (boundary constraint),
  # and per-cell counts are depth-normalized by scale_factor
  gene_score_mat <- gene_score_archr(
    fragments = frags,
    genes = genes,
    chromosome_sizes = chromosome_sizes,
    blacklist = blacklist,
    tile_width = tile_width,
    gene_name_column = gene_name_column,
    tile_max_count = tile_max_count,
    scale_factor = scale_factor,
    addArchRBug = addArchRBug
  )

  if (return_matrix) {
    return(gene_score_mat)
  }

  # Store the lazy IterableMatrix as a named assay in the dataset
  proj <- add_matrix(
    proj,
    gene_score_mat,
    mat_name = output_assay_name,
    overwrite = overwrite
  )
  return(proj)
}

#' @rdname add_gene_score_matrix
#' @param dataset_names (character) Names of datasets to compute gene scores for.
#'   If not provided, uses all datasets that have fragments.
#' @export
add_gene_score_matrix.MarchRProject <- function(
  proj,
  frags_name = NULL,
  dataset_names = character(0),
  genes = NULL,
  gene_name_column = "gene_name",
  chromosome_sizes = NULL,
  blacklist = TRUE,
  tile_width = 500,
  tile_max_count = 4,
  scale_factor = 10000,
  addArchRBug = FALSE,
  output_assay_name = "GeneScoreMatrix",
  overwrite = FALSE,
  return_matrix = FALSE
) {
  # Resolve which fragment assay to use across datasets
  if (is.null(frags_name) || length(frags_name) == 0) {
    frags_name <- select_fragment_name(proj, frags_name = character(0))
  }
  dataset_names <- select_dataset_names(proj, dataset_names = dataset_names)

  # Gene annotations provide the TSS positions and gene body boundaries
  # that define the distance-decay weighting model
  if (is.null(genes)) {
    assertthat::assert_that(
      !is.null(proj$genome),
      msg = "genes must be provided or project must have gene annotations set via set_gene_annotations()."
    )
    genes <- get_gene_annotations(proj)
  }

  # Chromosome sizes define the genomic tiling boundaries
  if (is.null(chromosome_sizes)) {
    assertthat::assert_that(
      !is.null(proj$genome),
      msg = "chromosome_sizes must be provided or project must have chromosome sizes set via set_chrom_sizes()."
    )
    chromosome_sizes <- get_chrom_sizes(proj)
  }

  # Resolve blacklist
  if (isTRUE(blacklist)) {
    if (!is.null(proj$genome) && "blacklist" %in% names(proj$genome$annotations)) {
      blacklist <- get_blacklist(proj)
    } else {
      blacklist <- NULL
    }
  } else if (isFALSE(blacklist)) {
    blacklist <- NULL
  }

  # Deduplicate genes by name (e.g., PAR genes on chrX/chrY)
  if (!is.null(gene_name_column) && gene_name_column %in% colnames(genes)) {
    genes <- genes[!duplicated(genes[[gene_name_column]]), ]
  }

  # Compute gene scores per dataset
  return_mats <- list()
  for (dataset_name in dataset_names) {
    # Skip if fragments are not present
    if (!frags_name %in% get_fragment_names(proj, dataset_name)) {
      next
    }

    frags <- get_fragments(proj, dataset_name = dataset_name, frags_name)

    # Filter genes to chromosomes in both chromosome_sizes and this dataset's
    # fragments. gene_score_archr() reorders chromosome_sizes by
    # chrNames(fragments), so genes must only reference that intersection.
    valid_chrs <- intersect(unique(chromosome_sizes$chr), chrNames(frags))
    dataset_genes <- genes[genes$chr %in% valid_chrs, ]

    gene_score_mat <- gene_score_archr(
      fragments = frags,
      genes = dataset_genes,
      chromosome_sizes = chromosome_sizes,
      blacklist = blacklist,
      tile_width = tile_width,
      gene_name_column = gene_name_column,
      tile_max_count = tile_max_count,
      scale_factor = scale_factor,
      addArchRBug = addArchRBug
    )

    if (return_matrix) {
      return_mats[[dataset_name]] <- gene_score_mat
      next
    }

    proj <- add_matrix(
      proj,
      gene_score_mat,
      dataset_name = dataset_name,
      mat_name = output_assay_name,
      overwrite = overwrite
    )
  }

  if (return_matrix) {
    return(return_mats)
  }
  return(proj)
}
