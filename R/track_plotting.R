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
#'   \code{upstream}/\code{downstream}. If FALSE, extend \code{extend_bp}
#'   on each side of the full gene body (legacy behavior).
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
#' @param tracks (character) Track types to include. Options:
#'   \code{"coverage"}, \code{"peaks"}, \code{"gene"}, \code{"loop"},
#'   \code{"scalebar"}. Default is \code{c("coverage", "peaks", "gene")}.
#' @param bins (integer) Number of bins for coverage tiling. Default is 500.
#'   Ignored when \code{tile_size} is set.
#' @param tile_size (integer or NULL) Fixed bin width in base pairs (ArchR's
#'   \code{tileSize}). When set, \code{bins} is derived as
#'   \code{region_width \%/\% tile_size}. \code{NULL} (default) uses \code{bins}.
#' @param norm_method (character) Normalization method for coverage tracks.
#'   \code{"nFrags"} (default) normalizes by total fragments per cell.
#'   \code{"ReadsInTSS"} normalizes by TSS-overlapping reads.
#'   \code{"nCells"} normalizes by number of cells per group (no per-cell
#'   scaling — pass a vector of ones).
#' @param norm_style (character) Coverage scaling formula. \code{"rpkm"}
#'   (default, BPCells) scales by \code{1e9 / (group_reads * bin_width)}
#'   (insertions per kilobase per normalized read). \code{"archr"} reproduces
#'   ArchR's \code{plotBrowserTrack} scaling, \code{1e4 / group_reads} (per-bin,
#'   not divided by bin width), yielding ArchR-comparable y-axis values.
#' @param annotation_name (character) Name of gene annotation stored in the
#'   project genome to use for the gene track. Defaults to \code{"transcripts"}
#'   (required shape for BPCells' \code{trackplot_gene()}). Only used when
#'   \code{gene_track_mode = "transcript"}.
#' @param gene_track_mode (character) Gene-track renderer. \code{"gene"}
#'   (default) draws one row per gene from the project's \code{"genes"}
#'   annotation, with merged exons from a stored \code{"exons"} annotation
#'   (or, as a fallback, exon rows filtered out of \code{"transcripts"}).
#'   \code{"transcript"} delegates to \code{BPCells::trackplot_gene()} and
#'   draws one row per transcript using the annotation named by
#'   \code{annotation_name} (default \code{"transcripts"}).
#' @param loops (data.frame, GRanges, or NULL) Loop/interaction data with
#'   \code{chr}, \code{start}, \code{end} columns. Only used when
#'   \code{"loop"} is in \code{tracks}.
#' @param loop_color_by (character or NULL) Name of a numeric \code{loops} column
#'   (e.g. correlation) to color arcs by. \code{NULL} (default) disables coloring.
#' @param loop_track_label (character) Y-axis label for the loop track. Default
#'   \code{"Links"}.
#' @param loop_within_region (logical) Keep only loops with both anchors inside
#'   the region (ArchR behavior). When FALSE, loops with one anchor in the region
#'   are drawn truncated. Default \code{TRUE}.
#' @param features (GRanges, data.frame, or NULL) Peak intervals for the
#'   \code{"peaks"} track. \code{NULL} (default) uses the project's stored
#'   peak set via \code{get_peak_set()}.
#' @param upstream (numeric) Base pairs to extend upstream of the TSS when resolving
#'   a region from \code{gene_symbol}. Default 5e4.
#' @param downstream (numeric) Base pairs to extend downstream of the TSS when
#'   resolving a region from \code{gene_symbol}. Default 5e4.
#' @param extend_bp (numeric) Base pairs to extend on each side when
#'   computing region from \code{gene_symbol}. Default is \code{1e5}.
#' @param base_size (numeric) Base font size (pt) for axis and strip text. Default 10.
#' @param strip_position (character) Side where per-group facet labels appear.
#'   One of \code{"right"} (default), \code{"left"}, \code{"top"}, \code{"bottom"}.
#' @param ylab_style (character) Y-axis label style. One of \code{"archr"}
#'   (default) or \code{"bpcells"}. See Details.
#' @param combine (character) How to assemble the stacked track plots.
#'   \code{"patchwork"} (default) uses \code{patchwork::wrap_plots()} so the
#'   X-axis renders under the coverage track. \code{"bpcells"} delegates to
#'   \code{BPCells::trackplot_combine()}, which strips the X-axis from
#'   non-bottom plots. \code{"none"} returns a named list
#'   (\code{tracks}, \code{title}, \code{region}) for the caller to compose.
#' @param colors (character or NULL) Color vector for groups. \code{NULL}
#'   uses BPCells' default palette.
#' @param title (character or NULL) Plot title.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#'
#' @return A \code{patchwork} ggplot object with stacked tracks.
#'
#' @details
#' Analogous to ArchR's \code{plotBrowserTrack()}. Coverage is computed
#' lazily from fragments using BPCells' \code{trackplot_coverage()}; no
#' pre-computed BigWig or coverage files are needed.
#'
#' Aesthetic alignment with ArchR (as of ArchR \code{plotBrowserTrack} in
#' \code{R/ArchRBrowser.R}):
#' \itemize{
#'   \item Title is prefixed with \code{"chr:start-end"} from the resolved
#'     region. ArchR uses \code{start(region) - 1} on its 1-based
#'     \code{GRanges}; MarchR builds the region as a 0-based string directly
#'     from BPCells annotations, so the displayed start is equivalent.
#'   \item Facet strips render on the \code{strip_position} side (default
#'     \code{"right"}) with a grey fill and black border.
#'   \item When \code{ylab_style = "archr"}, the Y-axis reads
#'     \code{"Coverage\\n(Norm. ATAC Signal by <norm_method>)"}; when
#'     \code{"bpcells"}, BPCells' own label is preserved.
#'   \item \code{upstream}/\code{downstream} match ArchR's semantics and
#'     are applied strand-aware around the TSS via \code{gene_region()}.
#'   \item The gene track defaults to \code{gene_track_mode = "gene"}, which
#'     draws one row per gene from the \code{"genes"} annotation with union
#'     from \code{"exons"} annotation.
#'   \item The \code{"peaks"} track renders reproducible peaks as blocks,
#'     mirroring ArchR's \code{featureTrack}.
#' }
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
  tracks = c("coverage", "peaks", "gene"),
  bins = 500L,
  tile_size = NULL,
  norm_method = c("nFrags", "ReadsInTSS", "nCells"),
  norm_style = c("rpkm", "archr"),
  annotation_name = character(0),
  gene_track_mode = c("gene", "transcript"),
  loops = NULL,
  loop_color_by = NULL,
  loop_track_label = "Links",
  loop_within_region = TRUE,
  features = NULL,
  upstream = 5e4,
  downstream = 5e4,
  extend_bp = 1e5,
  base_size = 10,
  strip_position = c("right", "left", "top", "bottom"),
  ylab_style = c("archr", "bpcells"),
  combine = c("patchwork", "bpcells", "none"),
  colors = NULL,
  title = NULL,
  verbose = getOption("MarchR.verbose", FALSE)
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(proj, "MarchRProject")
  assert_is_character(group_by)
  assert_len(group_by, 1)
  assert_is_character(dataset_names)
  assert_is_character(frags_name)
  assert_is_character(tracks)
  norm_method <- match.arg(norm_method)
  norm_style <- match.arg(norm_style)
  strip_position <- match.arg(strip_position)
  ylab_style <- match.arg(ylab_style)
  combine <- match.arg(combine)
  gene_track_mode <- match.arg(gene_track_mode)

  if (is.null(region) && is.null(gene_symbol)) {
    rlang::abort("Provide either `region` or `gene_symbol`.")
  }
  if (!is.null(region) && !is.null(gene_symbol)) {
    rlang::abort("Provide only one of `region` or `gene_symbol`, not both.")
  }

  if (is.null(region)) {
    # Use transcript annotations for TSS anchoring (strand info is per-transcript)
    transcripts <- get_gene_annotations(proj, name = "transcripts")
    region <- gene_region(transcripts, gene_symbol,
                          upstream = upstream, downstream = downstream,
                          extend_bp = extend_bp, strand_aware = TRUE)
  }

  # Merge fragments across datasets
  dataset_names <- select_dataset_names(proj, dataset_names)
  frag_list <- lapply(dataset_names, function(ds) {
    get_fragments(proj, dataset_name = ds, frags_name = frags_name)
  })
  if (length(frag_list) == 1) {
    merged_frags <- frag_list[[1]]
  } else {
    merged_frags <- do.call(c, frag_list)
  }
  frag_cells <- cellNames(merged_frags)

  # Build cell groups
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

  # Natural-sort cluster labels so facets render ordered
  lvl <- unique(as.character(groups))
  num <- suppressWarnings(as.numeric(sub("^[^0-9]*(\\d+).*", "\\1", lvl)))
  groups <- factor(groups, levels = lvl[order(is.na(num), num, lvl)])

  # Subset fragments to cells that have group assignments
  merged_frags <- merged_frags %>% select_cells(names(groups))

  if (verbose) {
    run <- .log_start("Browser track", sprintf(
      "%s%s, %s (%s)", if (is.null(gene_symbol)) "" else paste(gene_symbol, "at "), region,
      .log_plural(nlevels(groups), "group"), .log_plural(length(groups), "cell")
    ))
  }

  # Build cell read counts
  cell_read_counts <- .get_cell_read_counts(
    proj, dataset_names, frags_name, norm_method, names(groups)
  )

  # Assemble tracks
  track_list <- list()

  if ("coverage" %in% tracks) {
    # Resolve the effective bin count (tile_size overrides bins) and the bin
    # width BPCells will use, so the ArchR scaling below is exact.
    r <- .parse_region_string(region)
    region_width <- r$end - r$start
    if (!is.null(tile_size)) {
      bins <- max(region_width %/% as.integer(tile_size), 1L)
    }
    bin_width <- max(region_width %/% as.integer(bins), 1L)

    # BPCells normalizes as 1e9 / (group_reads * bin_width). ArchR normalizes as
    # 1e4 / group_reads. Scaling the per-cell read counts by 1e5 / bin_width
    # converts BPCells' RPKM output into ArchR's per-bin units exactly.
    coverage_read_counts <- cell_read_counts
    if (norm_style == "archr") {
      coverage_read_counts <- cell_read_counts * (1e5 / bin_width)
    }

    coverage_args <- list(
      fragments = merged_frags,
      region = region,
      groups = groups,
      cell_read_counts = coverage_read_counts,
      bins = as.integer(bins)
    )
    if (!is.null(colors)) {
      coverage_args$colors <- colors
    }
    t0 <- steady_clock_seconds_rcpp()
    coverage_plot <- do.call(trackplot_coverage, coverage_args)
    track_list$coverage <- .apply_archr_coverage_theme(
      coverage_plot,
      strip_position = strip_position,
      base_size = base_size,
      ylab_style = ylab_style,
      norm_method = norm_method
    )
    if (verbose) .log_step(sprintf("Computed coverage in %s bins", .log_count(bins)), since = t0)
  }

  if ("peaks" %in% tracks) {
    peak_input <- if (!is.null(features)) {
      features
    } else {
      tryCatch(
        get_peak_set(proj),
        error = function(e) NULL
      )
    }
    if (!is.null(peak_input)) {
      track_list$peaks <- .trackplot_peaks(peak_input, region, base_size = base_size)
    } else {
      rlang::warn("No peak set; skipped the peaks track.")
    }
  }

  if ("loop" %in% tracks && is.null(loops)) rlang::warn("No loops; skipped the loop track.")
  if ("loop" %in% tracks && !is.null(loops)) {
    if (loop_within_region) {
      # ArchR keeps only loops with both anchors inside the region.
      r <- .parse_region_string(region)
      if (methods::is(loops, "GRanges")) {
        loops <- loops[as.character(GenomicRanges::seqnames(loops)) == r$chr &
                         GenomicRanges::start(loops) >= r$start &
                         GenomicRanges::end(loops) <= r$end]
      } else {
        loops <- loops[loops$chr == r$chr & loops$start >= r$start &
                         loops$end <= r$end, , drop = FALSE]
      }
    }
    loop_track <- trackplot_loop(
      loops, region, color_by = loop_color_by, track_label = loop_track_label
    )
    # Render the label as a rotated y-axis title (dropping trackplot_loop's left
    # facet strip) so it sits in the same left band as the peaks/gene/coverage
    # track labels, and add a small vertical buffer so arcs clear the border.
    suppressMessages(
      loop_track <- loop_track +
        ggplot2::facet_null() +
        ggplot2::labs(y = loop_track_label) +
        ggplot2::scale_y_continuous(
          labels = NULL, breaks = NULL,
          expand = ggplot2::expansion(mult = c(0.08, 0.12))
        ) +
        ggplot2::theme(axis.title.y = ggplot2::element_text(
          angle = 90, size = base_size
        ))
    )
    track_list$loop <- loop_track
  }

  if ("gene" %in% tracks) {
    if (gene_track_mode == "gene") {
      genes <- tryCatch(
        get_gene_annotations(proj, name = "genes"),
        error = function(e) {
          rlang::abort(c(
            "Gene-level annotation 'genes' not found in project genome.",
            i = "Run: set_gene_annotations(proj, annotation_type = 'genes', name = 'genes')"
          ))
        }
      )
      # Prefer separate "exons" annotation, fallback to transcripts
      exon_anno <- tryCatch(
        get_gene_annotations(proj, name = "exons"),
        error = function(e) NULL
      )
      if (is.null(exon_anno)) {
        tx <- tryCatch(
          get_gene_annotations(proj, name = "transcripts"),
          error = function(e) NULL
        )
        exon_anno <- if (!is.null(tx) && "feature" %in% colnames(tx)) {
          tx[tx$feature == "exon", , drop = FALSE]
        } else {
          NULL
        }
      }
      if (is.null(exon_anno) || nrow(exon_anno) == 0) {
        rlang::warn(c(
          "No exon annotations found; the gene track will draw genes without exons.",
          i = "Run: set_gene_annotations(proj, annotation_type = 'exons', name = 'exons')"
        ))
      }
      track_list$gene <- .trackplot_gene_level(
        genes = genes,
        exons = exon_anno %||% genes[0, c("gene_name", "chr", "start", "end", "strand")],
        region = region,
        base_size = base_size
      )
    } else {
      tx_name <- if (length(annotation_name) > 0) annotation_name else "transcripts"
      tx_anno <- tryCatch(
        get_gene_annotations(proj, name = tx_name),
        error = function(e) {
          rlang::abort(c(
            sprintf("Gene annotation '%s' not found in project genome.", tx_name),
            i = sprintf(
              "Run: set_gene_annotations(proj, annotation_type = 'transcripts', name = '%s')",
              tx_name
            )
          ))
        }
      )
      track_list$gene <- trackplot_gene(tx_anno, region)
    }
  }

  if ("scalebar" %in% tracks) {
    track_list$scalebar <- trackplot_scalebar(region)
  }

  if (length(track_list) == 0) {
    rlang::abort("No tracks to plot. Check `tracks` parameter.")
  }

  # --- Combine ---
  # Prepend the resolved coordinate string to the title.
  suffix <- if (!is.null(title)) title else (gene_symbol %||% "")
  full_title <- trimws(sprintf("%s %s", region, suffix))

  if (combine == "patchwork" && !requireNamespace("patchwork", quietly = TRUE)) {
    rlang::abort(c(
      "Package 'patchwork' is required for the default combine method.",
      i = 'Install: install.packages("patchwork")',
      i = 'Or use combine = "bpcells" / combine = "none".'
    ))
  }
  if (verbose) {
    .log_finish(run, sprintf(
      "%s (%s)", .log_plural(length(track_list), "track"), paste(names(track_list), collapse = ", ")
    ))
  }

  if (combine == "none") {
    return(list(tracks = track_list, title = full_title, region = region))
  }

  if (combine == "bpcells") {
    return(trackplot_combine(track_list, title = full_title))
  }

  # Default: patchwork composition keeps the x-axis on the coverage track only.
  for (nm in names(track_list)) {
    if (nm == "coverage") next
    track_list[[nm]] <- track_list[[nm]] +
      ggplot2::theme(
        axis.text.x  = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank(),
        axis.title.x = ggplot2::element_blank()
      ) +
      ggplot2::labs(x = NULL)
  }

  heights <- vapply(names(track_list), function(nm) {
    switch(nm, coverage = 12, peaks = 1, loop = 3, gene = 2, scalebar = 0.5, 1)
  }, numeric(1))

  patchwork::wrap_plots(track_list, ncol = 1) +
    patchwork::plot_layout(heights = heights) +
    patchwork::plot_annotation(title = full_title)
}


########################################################################
# Internal: get per-cell read counts for normalization
########################################################################

#' @keywords internal
#' @noRd
.get_cell_read_counts <- function(
  proj, dataset_names, frags_name, norm_method, cell_names_ordered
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
    rlang::warn(sprintf(
      "%d cells missing QC data for '%s'. Using median as fallback.",
      n_missing, col_name
    ))
    counts[is.na(counts)] <- stats::median(counts, na.rm = TRUE)
  }

  counts
}


########################################################################
# Internal: merge exon intervals per gene
########################################################################

#' Merge exon intervals per gene
#'
#' @keywords internal
#' @noRd
.merged_exons_per_gene <- function(transcripts) {
  exons <- if ("feature" %in% colnames(transcripts)) {
    transcripts[transcripts$feature == "exon", , drop = FALSE]
  } else {
    transcripts
  }
  if (nrow(exons) == 0) {
    return(data.frame(
      gene_name = character(0), chr = character(0),
      start = integer(0), end = integer(0),
      strand = character(0), stringsAsFactors = FALSE
    ))
  }
  if (!requireNamespace("IRanges", quietly = TRUE)) {
    rlang::abort(c(
      "Package 'IRanges' is required to draw exons on the gene track.",
      i = 'Install: BiocManager::install("IRanges")'
    ))
  }
  by_gene <- split(seq_len(nrow(exons)), exons$gene_name)
  merged_list <- lapply(names(by_gene), function(gn) {
    idx <- by_gene[[gn]]
    ir <- IRanges::reduce(IRanges::IRanges(
      start = exons$start[idx], end = exons$end[idx]
    ))
    data.frame(
      gene_name = gn,
      chr       = exons$chr[idx][1],
      start     = BiocGenerics::start(ir),
      end       = BiocGenerics::end(ir),
      strand    = exons$strand[idx][1],
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, merged_list)
}


########################################################################
# Internal: parse region strings
########################################################################

#' Parse a "chr:start-end" region string
#'
#' @keywords internal
#' @noRd
.parse_region_string <- function(region) {
  m <- regmatches(region, regexec("^([^:]+):([0-9]+)-([0-9]+)$", region))[[1]]
  if (length(m) != 4) {
    rlang::abort(sprintf("Invalid region string '%s'. Expected 'chr:start-end'.", region))
  }
  list(chr = m[2], start = as.numeric(m[3]), end = as.numeric(m[4]))
}


########################################################################
# Internal: gene-level gene track
########################################################################

#' Greedy interval packing: assigns each gene body to the lowest y-level
#' on which it does not overlap any previously placed gene.
#' @keywords internal
#' @noRd
.pack_intervals <- function(starts, ends) {
  n <- length(starts)
  if (n == 0) return(integer(0))
  ord <- order(starts)
  level <- integer(n)
  rightmost <- numeric(0)
  for (i in ord) {
    slot <- which(rightmost < starts[i])[1]
    if (is.na(slot)) {
      rightmost <- c(rightmost, ends[i])
      level[i] <- length(rightmost)
    } else {
      rightmost[slot] <- ends[i]
      level[i] <- slot
    }
  }
  level
}

#' Native gene-level gene track
#'
#' @keywords internal
#' @noRd
.trackplot_gene_level <- function(
  genes,
  exons,
  region,
  base_size = 10,
  label_genes = TRUE,
  gene_width = 0.5,
  exon_width = 2.0,
  strand_colors = c("+" = "#D7263D",
                    "-" = "#1B4965")
  ) {
  r <- .parse_region_string(region)
  region_width <- r$end - r$start

  genes_sub <- genes[
    genes$chr == r$chr & genes$end >= r$start & genes$start <= r$end,
    , drop = FALSE
  ]
  exons_sub <- .merged_exons_per_gene(exons[
    exons$chr == r$chr & exons$end >= r$start & exons$start <= r$end,
    , drop = FALSE
  ])

  # Pack overlapping gene bodies onto distinct y-levels.
  slop <- region_width * 0.10
  genes_sub$y <- if (nrow(genes_sub) > 0) {
    .pack_intervals(genes_sub$start - slop, genes_sub$end + slop)
  } else {
    integer(0)
  }
  exons_sub$y <- if (nrow(exons_sub) > 0) {
    genes_sub$y[match(exons_sub$gene_name, genes_sub$gene_name)]
  } else {
    integer(0)
  }

  n_levels <- max(1L, if (nrow(genes_sub) > 0) max(genes_sub$y) else 1L)

  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = genes_sub,
      mapping = ggplot2::aes(x = start, xend = end, y = y, yend = y,
                             color = strand),
      linewidth = gene_width
    ) +
    ggplot2::geom_segment(
      data = exons_sub,
      mapping = ggplot2::aes(x = start, xend = end, y = y, yend = y,
                             color = strand),
      linewidth = exon_width
    ) +
    ggplot2::scale_color_manual(values = strand_colors, drop = FALSE) +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::coord_cartesian(xlim = c(r$start, r$end)) +
    ggplot2::scale_y_continuous(
      breaks = NULL,
      limits = c(0.5, n_levels + 1),
      expand = c(0, 0)
    ) +
    ggplot2::labs(x = NULL, y = "Genes") +
    ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(color = "black", fill = NA),
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      legend.position = "none"
    )

  if (label_genes && nrow(genes_sub) > 0) {
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      p <- p + ggrepel::geom_label_repel(
        data = genes_sub,
        mapping = ggplot2::aes(
          x = (start + end) / 2, y = y,
          label = gene_name, color = strand
        ),
        size = base_size * 0.35,
        label.size = 0.3,
        label.padding = grid::unit(0.12, "lines"),
        label.r = grid::unit(0.1, "lines"),
        fill = "white",
        nudge_y = 0.6,
        direction = "x",
        box.padding = grid::unit(0.3, "lines"),
        point.padding = grid::unit(0.2, "lines"),
        min.segment.length = grid::unit(0.2, "lines"),
        segment.color = "grey60",
        segment.size = 0.3,
        seed = 1L
      )
    } else {
      p <- p + ggplot2::geom_label(
        data = genes_sub,
        mapping = ggplot2::aes(
          x = (start + end) / 2, y = y + 0.6,
          label = gene_name, color = strand
        ),
        size = base_size * 0.35, fill = "white",
        label.padding = grid::unit(0.12, "lines")
      )
    }
  }

  p
}


########################################################################
# Internal: coerce peak input to chr/start/end data.frame
########################################################################

#' Coerce peak input to a chr/start/end data.frame
#' @keywords internal
#' @noRd
.coerce_peak_df <- function(peaks) {
  if (inherits(peaks, "GRanges")) {
    return(data.frame(
      chr   = as.character(GenomicRanges::seqnames(peaks)),
      start = BiocGenerics::start(peaks),
      end   = BiocGenerics::end(peaks),
      stringsAsFactors = FALSE
    ))
  }
  if (is.data.frame(peaks)) {
    needed <- c("chr", "start", "end")
    if (!all(needed %in% colnames(peaks))) {
      rlang::abort(sprintf(
        "peak data.frame must contain columns: %s. Got: %s",
        paste(needed, collapse = ", "),
        paste(colnames(peaks), collapse = ", ")
      ))
    }
    return(peaks[, needed, drop = FALSE])
  }
  rlang::abort("peaks must be a GRanges or a data.frame with chr/start/end.")
}


########################################################################
# Internal: peak-feature track
########################################################################

#' Peak-feature track
#'
#' @keywords internal
#' @noRd
.trackplot_peaks <- function(peaks, region, base_size = 10,
                              fill = "firebrick3") {
  r <- .parse_region_string(region)
  df <- .coerce_peak_df(peaks)
  df_sub <- df[
    df$chr == r$chr & df$end >= r$start & df$start <= r$end,
    , drop = FALSE
  ]

  ggplot2::ggplot() +
    ggplot2::geom_rect(
      data = df_sub,
      mapping = ggplot2::aes(xmin = start, xmax = end, ymin = 0, ymax = 1),
      fill = fill, color = NA
    ) +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::coord_cartesian(xlim = c(r$start, r$end)) +
    ggplot2::scale_y_continuous(
      breaks = NULL,
      limits = c(0, 1),
      expand = ggplot2::expansion(mult = c(0.25, 0.25))
    ) +
    ggplot2::labs(x = NULL, y = "Peaks") +
    ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(color = "black", fill = NA),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      legend.position = "none"
    )
}


########################################################################
# Internal: apply coverage-plot theme overrides
########################################################################

#' Apply coverage-plot theme overrides
#'
#' Moves facet strips to the requested side, restores the default grey fill
#' with a black border (BPCells blanks out the strip background), enlarges
#' axis and strip text, and optionally swaps the Y-axis label.
#'
#' @keywords internal
#' @noRd
.apply_archr_coverage_theme <- function(gg, strip_position, base_size,
                                        ylab_style, norm_method) {
  is_text_layer <- vapply(gg$layers, function(l) {
    inherits(l$geom, "GeomText") || inherits(l$geom, "GeomLabel")
  }, logical(1))
  gg$layers <- gg$layers[!is_text_layer]

  gg <- gg + ggplot2::facet_wrap(
    ~ group, ncol = 1, strip.position = strip_position, scales = "free_y"
  )

  gg <- gg + ggplot2::theme(
    strip.text = ggplot2::element_text(
      size = base_size, color = "black",
      margin = ggplot2::margin(2, 4, 2, 4, "pt")
    ),
    strip.text.y = ggplot2::element_text(angle = 0),
    strip.background = ggplot2::element_rect(fill = "grey85", color = "black"),
    strip.placement = "inside",
    panel.border = ggplot2::element_rect(color = "black", fill = NA),
    axis.text.x = ggplot2::element_text(size = base_size),
    axis.text.y = ggplot2::element_text(size = base_size),
    axis.title = ggplot2::element_text(size = base_size),
    axis.ticks.length = grid::unit(2, "pt")
  )

  if (ylab_style == "archr") {
    # Use ggplot's computed per-panel y-scale max (the value the plot will
    # actually be drawn against), not raw layer data.
    y_max <- tryCatch({
      built <- suppressWarnings(ggplot2::ggplot_build(gg))
      panel_max <- vapply(built$layout$panel_scales_y, function(s) {
        rng <- s$get_limits()
        if (length(rng) >= 2) rng[2] else NA_real_
      }, numeric(1))
      max(panel_max[is.finite(panel_max)], 0, na.rm = TRUE)
    }, error = function(e) NA_real_)

    range_str <- if (is.finite(y_max) && y_max > 0) {
      sprintf("Range (0-%s) by %s", signif(y_max, 3), norm_method)
    } else {
      sprintf("by %s", norm_method)
    }
    gg <- gg + ggplot2::ylab(sprintf("Coverage\n(Norm. ATAC Signal %s)", range_str))
  }

  gg
}
