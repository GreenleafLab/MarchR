########################################################################
# gene_region() helper
########################################################################

#' Get genomic region for a gene symbol
#'
#' Looks up a gene symbol in transcript annotations and returns a region
#' string suitable for BPCells trackplot functions.
#'
#' @param transcripts (data.frame) Transcript annotations with columns
#'   \code{gene_name}, \code{feature}, \code{chr}, \code{start}, \code{end},
#'   and (when \code{strand_aware = TRUE}) \code{strand}.
#' @param gene_symbol (character) Gene symbol to look up (e.g. \code{"CD34"}).
#' @param upstream (numeric) Base pairs to extend upstream of the TSS. Default 1e5.
#'   Used only when \code{strand_aware = TRUE}.
#' @param downstream (numeric) Base pairs to extend downstream of the TSS. Default 1e5.
#'   Used only when \code{strand_aware = TRUE}.
#' @param extend_bp (numeric) Base pairs to extend on each side of the gene body.
#'   Default 1e5. Used only when \code{strand_aware = FALSE}.
#' @param strand_aware (logical) If TRUE (default), anchor on the TSS
#'   (min(start) for + strand, max(end) for - strand) and extend by
#'   \code{upstream}/\code{downstream}. Matches ArchR's
#'   \code{resize(genes[sym], 1, "start")} + \code{extendGR()} behavior.
#'   If FALSE, extend \code{extend_bp} on each side of the full gene body
#'   (legacy behavior).
#' @return A region string in \code{"chr:start-end"} format (0-based, BED-style).
#' @export
gene_region <- function(transcripts, gene_symbol,
                        upstream = 1e5, downstream = 1e5,
                        extend_bp = 1e5, strand_aware = TRUE) {
  assertthat::assert_that(
    is.character(gene_symbol), length(gene_symbol) == 1
  )
  assertthat::assert_that(is.numeric(upstream), upstream >= 0)
  assertthat::assert_that(is.numeric(downstream), downstream >= 0)
  assertthat::assert_that(is.numeric(extend_bp), extend_bp >= 0)
  assertthat::assert_that(is.logical(strand_aware), length(strand_aware) == 1)

  hits <- transcripts[
    transcripts$gene_name == gene_symbol & transcripts$feature == "transcript",
  ]
  if (nrow(hits) == 0) {
    # Fallback: try without feature filter (some annotations only have "gene")
    hits <- transcripts[transcripts$gene_name == gene_symbol, ]
  }
  if (nrow(hits) == 0) {
    rlang::abort(sprintf(
      "Gene '%s' not found in transcript annotations.", gene_symbol
    ))
  }

  chr <- hits$chr[1]

  if (strand_aware) {
    # Resolve strand; default to "+" if column missing or ambiguous
    strand_val <- if ("strand" %in% colnames(hits)) hits$strand[1] else "+"
    if (strand_val == "-") {
      tss <- max(hits$end)
      region_start <- max(0, tss - downstream)
      region_end   <- tss + upstream
    } else {
      tss <- min(hits$start)
      region_start <- max(0, tss - upstream)
      region_end   <- tss + downstream
    }
  } else {
    region_start <- max(0, min(hits$start) - extend_bp)
    region_end   <- max(hits$end) + extend_bp
  }

  sprintf("%s:%d-%d", chr, as.integer(region_start), as.integer(region_end))
}


########################################################################
# plot_browser_track() method definition
########################################################################

#' Plot browser tracks for a genomic region
#'
#' Wrapper around BPCells' trackplot functions that extracts fragments,
#' cell groupings, and gene annotations from a MarchRProject to produce
#' a stacked genome browser view with coverage, gene models, and
#' optional loop/peak tracks.
#'
#' @param proj (MarchRProject) Project containing fragments, cell metadata,
#'   and genome annotations.
#' @param region (character or NULL) Genomic region as \code{"chr:start-end"}.
#'   If \code{NULL}, computed from \code{gene_symbol}.
#' @param gene_symbol (character or NULL) Gene symbol to center the view on.
#'   Used only if \code{region} is \code{NULL}.
#' @param group_by (character) Cell metadata column name for grouping cells
#'   into coverage tracks. Default is \code{"clusters"}.
#' @param use_groups (character or NULL) Subset of group labels to plot.
#'   \code{NULL} (default) plots all groups.
#' @param dataset_names (character) Names of datasets to include. Default
#'   is all datasets.
#' @param frags_name (character) Name of fragments to use. Auto-selected
#'   if only one exists.
#' @param tracks (character) Which track types to include. Options:
#'   \code{"coverage"}, \code{"gene"}, \code{"loop"}, \code{"scalebar"}.
#'   Default is \code{c("coverage", "gene", "scalebar")}.
#' @param bins (integer) Number of bins for coverage tiling. Default is 500.
#' @param norm_method (character) Normalization method for coverage tracks.
#'   \code{"nFrags"} (default) normalizes by total fragments per cell.
#'   \code{"ReadsInTSS"} normalizes by TSS-overlapping reads.
#'   \code{"nCells"} normalizes by number of cells per group (no per-cell
#'   scaling — pass a vector of ones).
#' @param annotation_name (character) Name of gene annotation in genome.
#'   Auto-selects \code{"transcripts"} if available.
#' @param loops (data.frame, GRanges, or NULL) Loop/interaction data with
#'   \code{chr}, \code{start}, \code{end} columns. Only used when
#'   \code{"loop"} is in \code{tracks}.
#' @param extend_bp (numeric) Base pairs to extend on each side when
#'   computing region from \code{gene_symbol}. Default is \code{1e5}.
#' @param colors (character or NULL) Color vector for groups. \code{NULL}
#'   uses BPCells' default palette.
#' @param title (character or NULL) Plot title.
#' @param verbose (logical) Print progress messages.
#'
#' @return A \code{patchwork} ggplot object with stacked tracks.
#'
#' @details
#' This function is analogous to ArchR's \code{plotBrowserTrack()}.
#' Coverage is computed lazily from fragments using BPCells'
#' \code{trackplot_coverage()} — no pre-computed BigWig or coverage
#' files are needed.
#'
#' Normalization uses IPKM (insertions per kilobase per million mapped
#' reads) via BPCells. The \code{norm_method} parameter controls which
#' per-cell metric is used as the denominator: \code{nFrags} (total
#' fragments), \code{ReadsInTSS} (TSS-overlapping reads, matching
#' ArchR's default), or \code{nCells} (uniform weighting).
#'
#' @seealso \code{BPCells::trackplot_coverage()},
#'   \code{BPCells::trackplot_gene()}, \code{BPCells::trackplot_loop()},
#'   \code{BPCells::trackplot_combine()}, \code{\link{gene_region}}
#'
#' @export
plot_browser_track <- function(
  proj,
  region = NULL,
  gene_symbol = NULL,
  group_by = "clusters",
  use_groups = NULL,
  dataset_names = character(0),
  frags_name = character(0),
  tracks = c("coverage", "gene", "scalebar"),
  bins = 500L,
  norm_method = c("nFrags", "ReadsInTSS", "nCells"),
  annotation_name = character(0),
  loops = NULL,
  extend_bp = 1e5,
  colors = NULL,
  title = NULL,
  verbose = FALSE
) {
  assert_for(proj, "MarchRProject")
  assert_is_character(group_by)
  assert_len(group_by, 1)
  assert_is_character(dataset_names)
  assert_is_character(frags_name)
  assert_is_character(tracks)
  norm_method <- match.arg(norm_method)

  # --- Resolve region ---
  if (is.null(region) && is.null(gene_symbol)) {
    rlang::abort("Provide either `region` or `gene_symbol`.")
  }
  if (!is.null(region) && !is.null(gene_symbol)) {
    rlang::abort("Provide only one of `region` or `gene_symbol`, not both.")
  }

  if (is.null(region)) {
    transcripts <- get_gene_annotations(proj, name = annotation_name)
    region <- gene_region(transcripts, gene_symbol, extend_bp = extend_bp)
    if (verbose) log_progress(sprintf("Region for %s: %s", gene_symbol, region))
    if (is.null(title)) title <- gene_symbol
  }

  # --- Select datasets ---
  dataset_names <- select_dataset_names(proj, dataset_names)

  # --- Merge fragments across datasets ---
  frag_list <- lapply(dataset_names, function(ds) {
    get_fragments(proj, dataset_name = ds, frags_name = frags_name)
  })
  if (length(frag_list) == 1) {
    merged_frags <- frag_list[[1]]
  } else {
    merged_frags <- do.call(c, frag_list)
  }
  frag_cells <- cellNames(merged_frags)

  # --- Build cell groups ---
  groups <- extract_metadata_column(proj, group_by)
  # Subset to cells present in fragments
  groups <- groups[names(groups) %in% frag_cells]

  if (!is.null(use_groups)) {
    groups <- groups[groups %in% use_groups]
  }

  if (length(groups) == 0) {
    rlang::abort(sprintf(
      "No cells found for group_by = '%s'. Check metadata column name.", group_by
    ))
  }

  # Align groups to fragment cell order
  groups <- groups[frag_cells[frag_cells %in% names(groups)]]

  # Subset fragments to cells that have group assignments
  merged_frags <- merged_frags %>% select_cells(names(groups))

  # --- Build cell read counts ---
  cell_read_counts <- .get_cell_read_counts(
    proj, dataset_names, frags_name, norm_method, names(groups), verbose
  )

  # --- Assemble tracks ---
  track_list <- list()

  if ("coverage" %in% tracks) {
    coverage_args <- list(
      fragments = merged_frags,
      region = region,
      groups = groups,
      cell_read_counts = cell_read_counts,
      bins = as.integer(bins)
    )
    if (!is.null(colors)) {
      coverage_args$colors <- colors
    }
    track_list$coverage <- do.call(trackplot_coverage, coverage_args)
  }

  if ("loop" %in% tracks && !is.null(loops)) {
    track_list$loop <- trackplot_loop(loops, region)
  }

  if ("gene" %in% tracks) {
    transcripts <- get_gene_annotations(proj, name = annotation_name)
    track_list$gene <- trackplot_gene(transcripts, region)
  }

  if ("scalebar" %in% tracks) {
    track_list$scalebar <- trackplot_scalebar(region)
  }

  if (length(track_list) == 0) {
    rlang::abort("No tracks to plot. Check `tracks` parameter.")
  }

  # --- Combine ---
  trackplot_combine(track_list, title = title)
}


########################################################################
# Internal: get per-cell read counts for normalization
########################################################################

#' @keywords internal
#' @noRd
.get_cell_read_counts <- function(
  proj, dataset_names, frags_name, norm_method, cell_names_ordered, verbose
) {
  if (norm_method == "nCells") {
    # Uniform weighting — all cells contribute equally
    counts <- rep(1, length(cell_names_ordered))
    names(counts) <- cell_names_ordered
    return(counts)
  }

  # Collect QC data across datasets
  qc_list <- lapply(dataset_names, function(ds) {
    get_fragment_qc(proj, dataset_name = ds, frags_name = frags_name)
  })
  qc_all <- do.call(rbind, qc_list)

  col_name <- norm_method
  if (!col_name %in% colnames(qc_all)) {
    rlang::abort(sprintf(
      "QC column '%s' not found. Available: %s",
      col_name, paste(colnames(qc_all), collapse = ", ")
    ))
  }

  # Match to ordered cell names
  idx <- match(cell_names_ordered, qc_all$cellName)
  counts <- qc_all[[col_name]][idx]
  names(counts) <- cell_names_ordered

  # Warn about missing values
  n_missing <- sum(is.na(counts))
  if (n_missing > 0) {
    if (verbose) {
      warning(sprintf(
        "%d cells missing QC data for '%s'. Using median as fallback.",
        n_missing, col_name
      ), call. = FALSE)
    }
    counts[is.na(counts)] <- stats::median(counts, na.rm = TRUE)
  }

  counts
}
