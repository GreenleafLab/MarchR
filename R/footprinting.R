########################################################################
# TF footprinting on BPCells primitives with Tn5 k-mer bias correction.
########################################################################

.kmers <- function(k) {
  letters_dna <- c("A", "C", "G", "T")
  out <- letters_dna
  if (k == 1L) return(out)
  for (i in seq_len(k - 1L)) {
    out <- as.vector(outer(out, letters_dna, paste0))
  }
  sort(out)
}

.kmer_position_frequency <- function(ranges, bsgenome, flank, k) {
  window <- 2L * flank + 1L
  # Expand by k-1 so that every window position has a full k-mer downstream.
  centers <- GenomicRanges::resize(ranges, width = 1L, fix = "center")
  expanded <- GenomicRanges::resize(centers, width = window + k - 1L, fix = "center")
  expanded <- expanded[BiocGenerics::width(expanded) == window + k - 1L]

  seqs <- .extract_seqs(bsgenome, expanded)

  kmer_strs <- .kmers(k)
  out <- matrix(0, nrow = length(kmer_strs), ncol = window,
                dimnames = list(kmer_strs, NULL))

  # out[, pos] counts ranges whose k-mer STARTS at window position pos
  # (so pos = 1 -> offset -flank, pos = window -> offset +flank).
  for (pos in seq_len(window)) {
    kmer_at_pos <- as.character(Biostrings::subseq(seqs, start = pos, width = k))
    out[, pos] <- tabulate(match(kmer_at_pos, kmer_strs), nbins = length(kmer_strs))
  }
  out
}

# Dispatcher so tests can pass a DNAStringSet in place of a full BSgenome.
.extract_seqs <- function(bsgenome, ranges) {
  if (methods::is(bsgenome, "BSgenome")) {
    return(BSgenome::getSeq(bsgenome, ranges))
  }
  chrs <- as.character(GenomicRanges::seqnames(ranges))
  starts <- BiocGenerics::start(ranges)
  ends <- BiocGenerics::end(ranges)
  Biostrings::DNAStringSet(vapply(seq_along(ranges), function(i) {
    as.character(Biostrings::subseq(bsgenome[[chrs[i]]], start = starts[i], end = ends[i]))
  }, character(1)))
}

# BED round-trip is the only stable public BPCells API for per-insertion records.
# write_insertion_bed emits 0-based half-open (chr, start, end); shift to
# 1-based closed point coordinates for GRanges interop.
.collect_insertions <- function(fragments) {
  bed_path <- tempfile(fileext = ".bed")
  on.exit(unlink(bed_path), add = TRUE)
  write_insertion_bed(fragments, path = bed_path)

  bed <- utils::read.table(
    bed_path, sep = "\t", header = FALSE,
    col.names = c("chr", "start", "end"),
    colClasses = c("character", "integer", "integer")
  )
  GenomicRanges::GRanges(
    seqnames = bed$chr,
    ranges   = IRanges::IRanges(start = bed$start + 1L, end = bed$end)
  )
}

########################################################################
# add_kmer_bias() / get_kmer_bias()
########################################################################

#' Compute Tn5 k-mer bias tables per pseudobulk replicate
#'
#' @param proj (MarchRProject) Project with group_coverages.
#' @param group_by (character) Name keyed under proj$group_coverages.
#'   Default "clusters".
#' @param k (integer) K-mer length. Default 6L.
#' @param n_sample (integer or NULL) Insertions sampled per replicate.
#'   Default 2e6L. NULL uses all insertions.
#' @param bsgenome (BSgenome or DNAStringSet or NULL) Reference genome.
#'   NULL resolves from proj$genome$sequence.
#' @param dataset_name (character or NULL) ATAC dataset. NULL auto-selects.
#' @param threads (integer) Parallelism over replicates. Default 1L.
#' @param seed (integer) Random seed. Default 1L.
#' @param overwrite (logical) Replace existing entry. Default FALSE.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @param ... Unused.
#'
#' @return Modified MarchRProject with `proj$kmer_bias[[group_by]]` populated.
#'
#' @details Caches per-pseudobulk-replicate observed k-mer frequencies under
#'   insertion sites alongside a genome-wide expected k-mer frequency vector.
#'   Required upstream of `get_footprints()` when `norm_method != "none"`.
#'
#' @name add_kmer_bias
NULL

#' @export
#' @noRd
add_kmer_bias <- function(proj, ...) {
  UseMethod("add_kmer_bias")
}

#' @rdname add_kmer_bias
#' @export
add_kmer_bias.MarchRProject <- function(
  proj,
  group_by     = "clusters",
  k            = 6L,
  n_sample     = 2e6L,
  bsgenome     = NULL,
  dataset_name = NULL,
  threads      = 1L,
  seed         = 1L,
  overwrite    = FALSE,
  verbose      = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(proj, "MarchRProject")
  reps <- proj$group_coverages[[group_by]]
  if (is.null(reps) || length(reps) == 0L) {
    rlang::abort(sprintf(
      "No group_coverages for group_by = '%s'. Run add_group_coverages() first.",
      group_by
    ))
  }
  if (!is.null(proj$kmer_bias[[group_by]]) && !overwrite) {
    rlang::warn(sprintf(
      "kmer_bias[['%s']] already exists; set overwrite = TRUE to recompute.", group_by
    ))
    return(proj)
  }

  bsgenome <- .resolve_bsgenome(proj, bsgenome)
  dataset_name <- .select_fragment_dataset(proj, dataset_name)
  fragments <- proj$datasets[[dataset_name]]$fragments[[1]]
  frag_cells <- cellNames(fragments)

  rep_cells <- list()
  for (grp in names(reps)) {
    for (rep_name in names(reps[[grp]])) {
      cells <- intersect(reps[[grp]][[rep_name]], frag_cells)
      rep_cells[[paste0(grp, ".", rep_name)]] <- cells
    }
  }

  if (verbose) {
    run <- .log_start("K-mer bias", sprintf(
      "'%s', %s in %s, k = %d, %s", group_by, .log_plural(length(rep_cells), "replicate"),
      .log_plural(length(reps), "group"), k,
      if (is.null(n_sample)) "all insertions" else
        sprintf("up to %s insertions each", .log_count(n_sample))
    ))
  }

  t0 <- steady_clock_seconds_rcpp()
  chrs <- if (methods::is(bsgenome, "BSgenome")) {
    GenomicRanges::seqnames(bsgenome)
  } else {
    names(bsgenome)
  }
  expected <- Reduce("+", lapply(chrs, function(chr) {
    seq <- if (methods::is(bsgenome, "BSgenome"))
      BSgenome::getSeq(bsgenome, chr) else bsgenome[[chr]]
    Biostrings::oligonucleotideFrequency(seq, width = k)
  }))
  # Lock name order to .kmers(k) so downstream sweep() against observed aligns by index.
  expected <- expected[.kmers(k)]
  if (verbose) {
    .log_step(sprintf(
      "Counted %d-mers over %s", k, .log_plural(length(chrs), "genome sequence")
    ), since = t0)
  }

  set.seed(seed)
  observed <- matrix(
    0, nrow = 4L^k, ncol = length(rep_cells),
    dimnames = list(.kmers(k), names(rep_cells))
  )

  for (rep_name in names(rep_cells)) {
    cells <- rep_cells[[rep_name]]
    if (length(cells) == 0L) {
      if (verbose) .log_step(paste0(rep_name, ": no cells, skipped"))
      next
    }
    t0 <- steady_clock_seconds_rcpp()
    frags_r <- select_cells(fragments, cells)
    insertions <- .collect_insertions(frags_r)
    n_total <- length(insertions)
    if (!is.null(n_sample) && length(insertions) > n_sample) {
      insertions <- insertions[sample(length(insertions), n_sample)]
    }
    windows <- GenomicRanges::resize(insertions, width = k, fix = "center")
    windows <- windows[BiocGenerics::width(windows) == k]
    seqs <- .extract_seqs(bsgenome, windows)
    observed[, rep_name] <- as.integer(
      Biostrings::oligonucleotideFrequency(seqs, width = k, simplify.as = "collapsed")
    )
    if (verbose) {
      .log_step(sprintf(
        "%s: counted %d-mers at %s of %s", rep_name, k, .log_count(length(insertions)),
        .log_plural(n_total, "insertion")
      ), since = t0)
    }
  }

  proj$kmer_bias[[group_by]] <- list(
    observed      = observed,
    expected      = expected,
    k             = as.integer(k),
    n_sample      = if (is.null(n_sample)) NA_integer_ else as.integer(n_sample),
    dataset_name  = dataset_name,
    bsgenome_name = if (methods::is(bsgenome, "BSgenome"))
      BSgenome::organism(bsgenome) else "user-supplied",
    seed          = as.integer(seed),
    date          = Sys.Date()
  )

  if (verbose) {
    .log_finish(run, sprintf(
      "added k-mer bias '%s' (%s x %s)", group_by, .log_plural(nrow(observed), "k-mer"),
      .log_plural(ncol(observed), "replicate")
    ))
  }
  proj
}

#' Retrieve cached k-mer bias tables
#' @param proj (MarchRProject)
#' @param group_by (character) Group key. Auto-selected if single entry.
#' @param ... Unused.
#' @return List with observed, expected, k, ... entries.
#' @name get_kmer_bias
NULL

#' @export
#' @noRd
get_kmer_bias <- function(proj, ...) {
  UseMethod("get_kmer_bias")
}

#' @rdname get_kmer_bias
#' @export
get_kmer_bias.MarchRProject <- function(proj, group_by = character(0), ...) {
  assert_for(proj, "MarchRProject")
  if (length(group_by) == 0L) {
    if (length(proj$kmer_bias) == 1L) return(proj$kmer_bias[[1]])
    if (length(proj$kmer_bias) == 0L) {
      rlang::abort("No k-mer bias stored. Run add_kmer_bias() first.")
    }
    rlang::abort(sprintf(
      "Multiple k-mer biases stored: %s. Specify group_by.",
      paste(names(proj$kmer_bias), collapse = ", ")
    ))
  }
  out <- proj$kmer_bias[[group_by]]
  if (is.null(out)) rlang::abort(sprintf(
    "No k-mer bias for group_by = '%s'. Run add_kmer_bias() first.", group_by
  ))
  out
}

.select_fragment_dataset <- function(proj, dataset_name) {
  has_frags <- vapply(proj$datasets, function(ds) {
    length(ds$fragments) > 0L
  }, logical(1))
  candidates <- names(proj$datasets)[has_frags]
  if (length(candidates) == 0L) {
    rlang::abort("No dataset has fragments. Run add_fragments() first.")
  }
  if (is.null(dataset_name)) {
    if (length(candidates) > 1L) {
      rlang::abort(sprintf(
        "Multiple datasets have fragments: %s. Specify dataset_name.",
        paste(candidates, collapse = ", ")
      ))
    }
    return(candidates[1])
  }
  if (!dataset_name %in% candidates) {
    rlang::abort(sprintf(
      "Dataset '%s' has no fragments. Fragment-bearing datasets: %s",
      dataset_name, paste(candidates, collapse = ", ")
    ))
  }
  dataset_name
}

########################################################################
# get_footprints()
########################################################################

#' Compute TF footprints around motif positions
#'
#' @param proj (MarchRProject)
#' @param peak_annotation (character or NULL) Annotation name; positions
#'   retrieved via get_positions(). Mutually exclusive with `positions`.
#' @param positions (GRangesList or NULL) Explicit motif positions.
#' @param group_by (character) Group_coverages key. Default "clusters".
#' @param use_groups (character or NULL) Subset by group name. Default NULL.
#' @param flank (integer) Flanking bp on each side of motif center. Default 250L.
#' @param min_cells (integer) Min cells per replicate. Default 25L.
#' @param n_top (integer or NULL) Top-N positions by score per motif. Default NULL.
#' @param norm_method (character) "subtract" (default), "divide", or "none".
#' @param dataset_name (character or NULL) ATAC dataset. NULL auto-selects.
#' @param bsgenome (BSgenome or DNAStringSet or NULL) Reference genome for
#'   k-mer position frequency computation. NULL resolves from
#'   proj$genome$sequence. Ignored when norm_method = "none".
#' @param min_chrom_distance (integer) bp from chrom edge required beyond flank.
#'   Default 50L.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @param ... Unused.
#'
#' @return SummarizedExperiment with one assay per motif, two stacked channels
#'   (footprint + bias) in rows, pseudobulk replicates in columns.
#'
#' @details Bias-corrected TF footprint at single-bp resolution. The
#'   `subtract` and `divide` norm methods require `add_kmer_bias()` to have
#'   been run for the same `group_by`.
#'
#' @name get_footprints
NULL

#' @export
#' @noRd
get_footprints <- function(proj, ...) {
  UseMethod("get_footprints")
}

#' @rdname get_footprints
#' @export
get_footprints.MarchRProject <- function(
  proj,
  peak_annotation    = NULL,
  positions          = NULL,
  group_by           = "clusters",
  use_groups         = NULL,
  flank              = 250L,
  min_cells          = 25L,
  n_top              = NULL,
  norm_method        = c("subtract", "divide", "none"),
  dataset_name       = NULL,
  bsgenome           = NULL,
  min_chrom_distance = 50L,
  verbose            = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(proj, "MarchRProject")
  norm_method <- match.arg(norm_method)

  if (is.null(peak_annotation) == is.null(positions)) {
    rlang::abort("Supply exactly one of `peak_annotation` or `positions`.")
  }
  if (!is.null(peak_annotation)) {
    positions <- get_positions(proj, peak_annotation)
  }
  assert_has_package(c("GenomicRanges", "S4Vectors", "SummarizedExperiment"))
  if (!methods::is(positions, "GRangesList")) {
    positions <- as(positions, "GRangesList")
  }

  reps <- proj$group_coverages[[group_by]]
  if (is.null(reps)) {
    rlang::abort(sprintf(
      "No group_coverages for group_by = '%s'. Run add_group_coverages() first.",
      group_by
    ))
  }

  kmer_bias <- proj$kmer_bias[[group_by]]
  if (norm_method != "none" && is.null(kmer_bias)) {
    rlang::abort(sprintf(
      "norm_method = '%s' requires add_kmer_bias(group_by = '%s') to have been run.",
      norm_method, group_by
    ))
  }

  chrom_sizes_tbl <- proj$genome$chromosome_size
  if (is.null(chrom_sizes_tbl)) {
    rlang::abort("proj$genome$chromosome_size not set. Run set_chrom_sizes() first.")
  }
  chrom_lengths <- stats::setNames(
    chrom_sizes_tbl$end - chrom_sizes_tbl$start, chrom_sizes_tbl$chr
  )

  positions <- lapply(positions, function(gr) {
    chrs <- as.character(GenomicRanges::seqnames(gr))
    cl <- chrom_lengths[chrs]
    ok <- BiocGenerics::start(gr) > flank + min_chrom_distance &
          BiocGenerics::end(gr) + flank + min_chrom_distance < cl
    gr[ok & !is.na(ok)]
  })
  dropped <- names(positions)[lengths(positions) == 0L]
  positions <- positions[lengths(positions) > 0L]
  positions <- as(positions, "GRangesList")
  if (length(positions) == 0L) {
    rlang::abort("All motif positions filtered out by chrom-edge check.")
  }

  if (!is.null(n_top)) {
    positions <- as(lapply(positions, function(gr) {
      if (length(gr) <= n_top || is.null(gr$score)) return(gr)
      gr[order(gr$score, decreasing = TRUE)][seq_len(n_top)]
    }), "GRangesList")
  }

  dataset_name <- .select_fragment_dataset(proj, dataset_name)
  fragments <- proj$datasets[[dataset_name]]$fragments[[1]]
  frag_cells <- cellNames(fragments)

  rep_labels <- character()
  cell_groups <- rep(NA_character_, length(frag_cells))
  names(cell_groups) <- frag_cells
  col_meta <- list(Group = character(), Replicate = character(),
                   Name = character(), nCells = integer())
  for (grp in names(reps)) {
    if (!is.null(use_groups) && !grp %in% use_groups) next
    for (rep_name in names(reps[[grp]])) {
      label <- paste0(grp, ".", rep_name)
      cells <- intersect(reps[[grp]][[rep_name]], frag_cells)
      if (length(cells) < min_cells) {
        rlang::abort(sprintf(
          "Replicate '%s' has %d cells (< min_cells = %d).",
          label, length(cells), min_cells
        ))
      }
      cell_groups[cells] <- label
      rep_labels <- c(rep_labels, label)
      col_meta$Group     <- c(col_meta$Group,     grp)
      col_meta$Replicate <- c(col_meta$Replicate, rep_name)
      col_meta$Name      <- c(col_meta$Name,      label)
      col_meta$nCells    <- c(col_meta$nCells,    length(cells))
    }
  }
  cell_groups[is.na(cell_groups)] <- "_drop_"

  window <- 2L * flank + 1L
  bsgenome <- if (norm_method != "none") .resolve_bsgenome(proj, bsgenome) else NULL

  if (verbose) {
    run <- .log_start("Footprints", sprintf(
      "%s, %s ('%s'), flank %s bp, %s", .log_plural(length(positions), "motif"),
      .log_plural(length(rep_labels), "replicate"), group_by, .log_count(flank),
      if (norm_method == "none") "not normalized" else sprintf("bias-normalized (%s)", norm_method)
    ))
    if (length(dropped) > 0) {
      .log_step(sprintf(
        "Dropped %s with no positions more than %s bp from chromosome ends: %s",
        .log_plural(length(dropped), "motif"), .log_count(flank + min_chrom_distance),
        .log_names(dropped)
      ))
    }
  }

  assays <- list()
  for (motif_name in names(positions)) {
    t0 <- steady_clock_seconds_rcpp()
    gr <- positions[[motif_name]]
    # Pass a tibble instead of GRanges so BPCells does not require GenomeInfoDb
    # (BPCells::normalize_ranges calls GenomeInfoDb::seqlevels on a GRanges).
    ranges_df <- tibble::tibble(
      chr    = as.character(GenomicRanges::seqnames(gr)),
      start  = BiocGenerics::start(gr),
      end    = BiocGenerics::end(gr),
      strand = as.character(BiocGenerics::strand(gr))
    )
    fp_tbl <- BPCells::footprint(
      fragments,
      ranges            = ranges_df,
      zero_based_coords = FALSE,
      cell_groups       = cell_groups,
      flank             = flank
    )
    count_mat <- .pivot_footprint(fp_tbl, rep_labels, window, flank)

    if (norm_method != "none") {
      kpf <- .kmer_position_frequency(gr, bsgenome, flank = flank, k = kmer_bias$k)
      oe <- sweep(kmer_bias$observed, 1, kmer_bias$expected, "/")
      bias_mat <- t(kpf) %*% oe[, rep_labels, drop = FALSE]
      bias_mat <- sweep(bias_mat, 2, colSums(bias_mat), "/")
    } else {
      bias_mat <- matrix(
        NA_real_, nrow = window, ncol = length(rep_labels),
        dimnames = list(NULL, rep_labels)
      )
    }

    assays[[motif_name]] <- rbind(count_mat, bias_mat)
    if (verbose) {
      .log_step(sprintf(
        "%s: footprinted %s", motif_name, .log_plural(length(gr), "position")
      ), since = t0)
    }
  }

  se <- SummarizedExperiment::SummarizedExperiment(
    assays = S4Vectors::SimpleList(assays),
    rowData = S4Vectors::DataFrame(
      x    = c(seq(-flank, flank), seq(-flank, flank)),
      type = c(rep("footprint", window), rep("bias", window))
    ),
    colData = S4Vectors::DataFrame(
      Group     = col_meta$Group,
      Replicate = col_meta$Replicate,
      Name      = col_meta$Name,
      nCells    = col_meta$nCells,
      row.names = col_meta$Name
    )
  )

  S4Vectors::metadata(se)$Params <- S4Vectors::SimpleList(
    k             = if (!is.null(kmer_bias)) kmer_bias$k else NA_integer_,
    flank         = as.integer(flank),
    norm_method   = norm_method,
    date          = Sys.Date(),
    group_by      = group_by,
    dataset_name  = dataset_name
  )
  if (verbose) {
    .log_finish(run, sprintf(
      "%s x %s", .log_plural(length(assays), "motif footprint"),
      .log_plural(length(rep_labels), "replicate")
    ))
  }
  se
}

.pivot_footprint <- function(fp_tbl, rep_labels, window, flank) {
  out <- matrix(
    0, nrow = window, ncol = length(rep_labels),
    dimnames = list(NULL, rep_labels)
  )
  fp_tbl <- fp_tbl[fp_tbl$group %in% rep_labels, , drop = FALSE]
  row_idx <- fp_tbl$position + flank + 1L
  col_idx <- match(fp_tbl$group, rep_labels)
  keep <- row_idx >= 1L & row_idx <= window & !is.na(col_idx)
  out[cbind(row_idx[keep], col_idx[keep])] <- fp_tbl$count[keep]
  out
}

########################################################################
# plot_footprints()
########################################################################

#' Plot TF footprints from a get_footprints() SummarizedExperiment
#'
#' @param se_foot (SummarizedExperiment) From get_footprints().
#' @param names (character or NULL) Subset of motifs (assay names). Default all.
#' @param pal (named character or NULL) Color palette for groups.
#' @param flank (integer) Must match get_footprints() flank. Default 250L.
#' @param flank_norm (integer) bp at flank edge for normalization. Default 50L.
#' @param norm_method (character) "subtract" (default), "divide", or "none".
#' @param smooth_window (integer or NULL) Centered rolling-mean window (bp).
#' @param base_size (numeric) ggplot base font size. Default 6.
#' @param ... Unused.
#'
#' @return patchwork composition (single motif) or named list of compositions.
#'
#' @details Multi-panel TF footprint plot. Top panel shows mean +/- SD
#'   ribbons per group from the bias-corrected footprint signal; bottom panel
#'   shows the Tn5 k-mer bias track in the same per-group aggregation.
#'
#' @name plot_footprints
NULL

#' @export
plot_footprints <- function(
  se_foot,
  names         = NULL,
  pal           = NULL,
  flank         = 250L,
  flank_norm    = 50L,
  norm_method   = c("subtract", "divide", "none"),
  smooth_window = NULL,
  base_size     = 6,
  ...
) {
  norm_method <- match.arg(norm_method)
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    rlang::abort("patchwork is required for plot_footprints(). install.packages('patchwork')")
  }
  if (is.null(names)) names <- names(SummarizedExperiment::assays(se_foot))

  out <- lapply(names, function(nm) {
    .gg_footprint_panel(se_foot, nm, pal, flank, flank_norm, norm_method,
                        smooth_window, base_size)
  })
  names(out) <- names
  if (length(out) == 1L) return(out[[1]])
  out
}

.gg_footprint_panel <- function(se, name, pal, flank, flank_norm,
                                norm_method, smooth_window, base_size) {
  row_df <- SummarizedExperiment::rowData(se)
  foot_idx <- row_df$type == "footprint"
  bias_idx <- row_df$type == "bias"
  foot <- SummarizedExperiment::assay(se, name)[foot_idx, , drop = FALSE]
  bias <- SummarizedExperiment::assay(se, name)[bias_idx, , drop = FALSE]
  pos <- row_df$x[foot_idx]

  if (!is.null(smooth_window)) {
    foot <- apply(foot, 2, .centered_roll_mean, smooth_window)
    bias <- apply(bias, 2, .centered_roll_mean, smooth_window)
  }

  flank_rows <- which(abs(pos) >= flank - flank_norm)
  foot <- sweep(foot, 2, colMeans(foot[flank_rows, , drop = FALSE]), "/")
  bias <- sweep(bias, 2, colMeans(bias[flank_rows, , drop = FALSE]), "/")

  foot <- switch(norm_method,
    none     = foot,
    subtract = foot - bias,
    divide   = foot / bias
  )

  groups <- SummarizedExperiment::colData(se)$Group
  foot_mean <- .group_means(foot, groups); foot_sd <- .group_sds(foot, groups)
  bias_mean <- .group_means(bias, groups); bias_sd <- .group_sds(bias, groups)

  plot_foot <- .stack_groups(foot_mean, foot_sd, pos)
  plot_bias <- .stack_groups(bias_mean, bias_sd, pos)

  if (is.null(pal)) {
    pal <- stats::setNames(
      grDevices::hcl.colors(ncol(foot_mean), "Dark 3"),
      colnames(foot_mean)
    )
  }

  gg_foot <- ggplot2::ggplot(plot_foot,
      ggplot2::aes(x = .data$x, y = .data$mean, color = .data$group)) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data$mean - .data$sd, ymax = .data$mean + .data$sd,
                   fill = .data$group),
      alpha = 0.4, linetype = 0
    ) +
    ggplot2::geom_line() +
    ggplot2::scale_color_manual(values = pal) +
    ggplot2::scale_fill_manual(values = pal) +
    ggplot2::labs(x = "Distance to motif center (bp)",
                  y = "Normalized Insertions",
                  title = name) +
    ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(legend.position = "none")

  gg_bias <- ggplot2::ggplot(plot_bias,
      ggplot2::aes(x = .data$x, y = .data$mean, color = .data$group)) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data$mean - .data$sd, ymax = .data$mean + .data$sd,
                   fill = .data$group),
      alpha = 0.4, linetype = 0
    ) +
    ggplot2::geom_line() +
    ggplot2::scale_color_manual(values = pal) +
    ggplot2::scale_fill_manual(values = pal) +
    ggplot2::labs(x = "Distance to motif center (bp)",
                  y = "Tn5-Bias Normalized Insertions") +
    ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(legend.position = "bottom")

  patchwork::wrap_plots(gg_foot, gg_bias, ncol = 1, heights = c(2, 1))
}

.stack_groups <- function(mean_mat, sd_mat, pos) {
  do.call(rbind, lapply(colnames(mean_mat), function(g) {
    data.frame(x = pos, mean = mean_mat[, g], sd = sd_mat[, g], group = g)
  }))
}

.group_means <- function(mat, groups) {
  ug <- unique(groups)
  out <- vapply(ug, function(g) rowMeans(mat[, groups == g, drop = FALSE]),
                numeric(nrow(mat)))
  colnames(out) <- ug
  out
}

.group_sds <- function(mat, groups) {
  ug <- unique(groups)
  out <- vapply(ug, function(g) {
    sub <- mat[, groups == g, drop = FALSE]
    if (ncol(sub) <= 1L) return(rep(0, nrow(sub)))
    apply(sub, 1, stats::sd)
  }, numeric(nrow(mat)))
  colnames(out) <- ug
  out
}

.centered_roll_mean <- function(x, window) {
  if (window <= 1L) return(x)
  half <- window %/% 2L
  out <- x
  for (i in seq_along(x)) {
    lo <- max(1L, i - half)
    hi <- min(length(x), i + half)
    out[i] <- mean(x[lo:hi])
  }
  out
}
