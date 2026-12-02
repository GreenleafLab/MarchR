########################################################################
# Co-accessibility: correlation of peak accessibility
########################################################################

#' Compute peak-peak co-accessibility
#'
#' @param proj (MarchRProject) Project with a PeakMatrix and a dim reduction.
#' @param ... Additional arguments passed to methods.
#' @name add_co_accessibility
NULL

#' @rdname add_co_accessibility
#' @export
add_co_accessibility <- function(proj, ...) {
  UseMethod("add_co_accessibility")
}

#' @rdname add_co_accessibility
#' @param embedding_name (character) Dim reduction assay name; auto-selected if only one exists.
#' @param atac_assay_name (character) Peak matrix assay name. Default "PeakMatrix".
#' @param dataset_names (character) Datasets to include. Default all.
#' @param dims_to_use (integer) Embedding dimensions to use. Default 1:30.
#' @param cells_to_use (character; optional) Cell subset. Default NULL (all cells).
#' @param exclude_chr (character; optional) Chromosomes to skip. Default NULL.
#' @param k (integer) Cells per metacell. Default 100L.
#' @param knn_iteration (integer) Anchor cells sampled. Default 500L.
#' @param overlap_cutoff (numeric) Max fractional overlap between accepted metacells. Default 0.8.
#' @param max_dist (integer) Max peak-summit distance in bp for a candidate pair. Default 100000L.
#' @param scale_to (numeric) Per-metacell depth normalization target. Default 1e4.
#' @param log2_norm (logical) Apply log2(x + 1) after depth normalization. Default TRUE.
#' @param knn_method (function) KNN engine (BPCells partial-application). Default `knn_hnsw()`.
#' @param seed (integer) Random seed for metacell sampling. Default 1L.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @param overwrite (logical) Replace an existing `co_accessibility` result. Default FALSE.
#'
#' @return `proj` with `proj$co_accessibility` populated as a data.frame with columns
#'   `queryHits`, `subjectHits`, `seqnames`, `correlation`, `Variability1`, `Variability2`,
#'   `TStat`, `Pval`, `FDR`, `VarQuantile1`, `VarQuantile2`.
#'
#' @details Reproduces ArchR's `addCoAccessibility()`: peaks are grouped into low-overlap
#'   KNN metacells built from a dim reduction, metacell peak counts are depth-normalized,
#'   and Pearson correlation is computed for every same-chromosome peak pair within
#'   `max_dist` of each other.
#'
#' @export
add_co_accessibility.MarchRProject <- function(
    proj,
    embedding_name = character(0),
    atac_assay_name = "PeakMatrix",
    dataset_names = character(0),
    dims_to_use = 1:30,
    cells_to_use = NULL,
    exclude_chr = NULL,
    k = 100L,
    knn_iteration = 500L,
    overlap_cutoff = 0.8,
    max_dist = 100000L,
    scale_to = 1e4,
    log2_norm = TRUE,
    knn_method = knn_hnsw(),
    seed = 1L,
    verbose = getOption("MarchR.verbose", FALSE),
    overwrite = FALSE,
    ...) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(proj, "MarchRProject")
  if (!is.null(proj$co_accessibility) && !overwrite) {
    rlang::warn("co_accessibility already exists; set overwrite = TRUE to recompute.")
    return(proj)
  }
  if (is.null(proj$peak_set) || nrow(proj$peak_set) == 0) {
    rlang::abort("Project has no peak set. Run add_reproducible_peak_set() first.")
  }
  assert_has_package(c("GenomicRanges", "IRanges", "S4Vectors"))
  embedding_name <- select_embedding_name(proj, embedding_name)
  dataset_names <- select_dataset_names(proj, dataset_names)

  emb <- rlang::with_options(
    as.matrix(t(proj[[embedding_name, dataset_names]])), rlib_message_verbosity = "quiet"
  )
  if (!is.null(cells_to_use)) emb <- emb[cells_to_use, , drop = FALSE]
  dims_to_use <- intersect(dims_to_use, seq_len(ncol(emb)))
  emb <- emb[, dims_to_use, drop = FALSE]

  peak_mat <- proj[[atac_assay_name, dataset_names]]
  if (!is.null(cells_to_use)) peak_mat <- peak_mat[, cells_to_use]

  ord <- match(rownames(peak_mat), .peak_set_keys(proj$peak_set))
  if (anyNA(ord)) {
    rlang::abort(
      "PeakMatrix rownames do not reconcile with proj$peak_set coordinates."
    )
  }
  if (verbose) {
    run <- .log_start("Co-accessibility", sprintf(
      "%s on '%s' (%s), %s, max distance %s bp", .log_plural(nrow(emb), "cell"), embedding_name,
      .log_plural(ncol(emb), "dim"), .log_plural(nrow(peak_mat), "peak"), .log_count(max_dist)
    ))
  }

  groups <- make_knn_pseudobulks(emb, knn_iteration = knn_iteration, k = k,
                                 overlap_cutoff = overlap_cutoff,
                                 knn_method = knn_method, seed = seed, verbose = verbose)

  t0 <- steady_clock_seconds_rcpp()
  peaks <- proj$peak_set[ord, ]
  summit <- as.integer((peaks$start + peaks$end) / 2L)
  peak_gr <- GenomicRanges::GRanges(peaks$chr, IRanges::IRanges(summit, width = 1L))

  windows <- GenomicRanges::resize(peak_gr, width = 2L * max_dist + 1L, fix = "center")
  hits <- GenomicRanges::findOverlaps(windows, peak_gr, ignore.strand = TRUE)
  q <- S4Vectors::queryHits(hits); s <- S4Vectors::subjectHits(hits)
  keep <- q < s
  if (!is.null(exclude_chr)) keep <- keep & !(peaks$chr[q] %in% exclude_chr)
  pairs <- data.frame(a = q[keep], b = s[keep])
  if (verbose) {
    .log_step(sprintf(
      "Found %s within %s bp", .log_plural(nrow(pairs), "peak pair"), .log_count(max_dist)
    ), since = t0)
  }

  t0 <- steady_clock_seconds_rcpp()
  agg_dir <- file.path(proj$dir %||% tempdir(), "coaccessibility_peaks")
  agg <- .aggregate_metacells(peak_mat, groups, scale_to = scale_to,
                              log2_norm = log2_norm, out_dir = agg_dir)
  agg_dense <- rlang::with_options(as.matrix(agg$matrix), rlib_message_verbosity = "quiet")
  if (verbose) {
    .log_step(sprintf(
      "Aggregated %s into %s", .log_plural(nrow(peak_mat), "peak"),
      .log_plural(length(groups), "metacell")
    ), since = t0)
  }

  t0 <- steady_clock_seconds_rcpp()
  res <- .correlate_pairs(agg_dense, agg_dense, pairs, n = length(groups))
  if (verbose) .log_step(sprintf("Correlated %s", .log_plural(nrow(pairs), "peak pair")), since = t0)
  query_hits <- if (nrow(res) > 0) ord[res$a] else integer(0)
  subject_hits <- if (nrow(res) > 0) ord[res$b] else integer(0)
  proj$co_accessibility <- data.frame(
    queryHits = query_hits, subjectHits = subject_hits,
    seqnames = if (nrow(res) > 0) proj$peak_set$chr[query_hits] else character(0),
    correlation = res$correlation,
    Variability1 = res$var_a_raw, Variability2 = res$var_b_raw,
    TStat = res$t_stat, Pval = res$pval, FDR = res$fdr,
    VarQuantile1 = res$var_q_a, VarQuantile2 = res$var_q_b
  )
  attr(proj$co_accessibility, "params") <- list(
    k = k, knn_iteration = knn_iteration, max_dist = max_dist,
    embedding_name = embedding_name
  )
  attr(proj$co_accessibility, "agg_path") <- agg$path
  if (verbose) {
    .log_finish(run, sprintf(
      "added co_accessibility (%s)", .log_plural(nrow(proj$co_accessibility), "peak pair")
    ))
  }
  proj
}

#' Retrieve co-accessibility links
#'
#' @param proj (MarchRProject) Project with `co_accessibility` computed.
#' @param ... Additional arguments passed to methods.
#' @name get_co_accessibility
NULL

#' @rdname get_co_accessibility
#' @export
get_co_accessibility <- function(proj, ...) {
  UseMethod("get_co_accessibility")
}

#' @rdname get_co_accessibility
#' @param cor_cutoff (numeric) Minimum correlation to keep. Default 0.5.
#' @param resolution (integer) Coordinate bin size for loops, bp. Default 1L.
#' @param return_loops (logical) Return a GRanges of arcs instead of a data.frame. Default TRUE.
#'
#' @return If `return_loops` is FALSE, the filtered `co_accessibility` data.frame. Otherwise a
#'   GRanges of arcs spanning each linked peak pair, with `value` holding the correlation and
#'   `FDR` the false discovery rate.
#'
#' @details Reproduces ArchR's `getCoAccessibility()`.
#'
#' @export
get_co_accessibility.MarchRProject <- function(proj, cor_cutoff = 0.5,
                                               resolution = 1L, return_loops = TRUE, ...) {
  assert_for(proj, "MarchRProject")
  if (is.null(proj$co_accessibility)) {
    rlang::abort("No co-accessibility found. Run add_co_accessibility() first.")
  }
  df <- proj$co_accessibility
  df <- df[df$correlation >= cor_cutoff, , drop = FALSE]
  if (!return_loops) return(df)
  assert_has_package(c("GenomicRanges", "IRanges"))

  peaks <- proj$peak_set
  summit <- as.integer((peaks$start + peaks$end) / 2L)
  anchors <- GenomicRanges::GRanges(peaks$chr, IRanges::IRanges(summit, width = 1L))
  links <- data.frame(a = df$queryHits, b = df$subjectHits,
                      correlation = df$correlation, fdr = df$FDR)
  .make_linkage_loops(links, anchors, anchors, resolution = resolution)
}
