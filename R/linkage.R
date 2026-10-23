########################################################################
# Shared low-overlap engine for co-accessibility and peak-to-gene linkage.
########################################################################

#' Build low-overlap KNN metacell groups from an embedding
#'
#' Samples anchor cells, finds each anchor's k nearest neighbors in
#' \code{embedding}, then greedily drops groups that overlap an already
#' accepted group by more than \code{floor(overlap_cutoff * k)} cells.
#'
#' @param embedding (matrix) Cells x dims embedding; rownames are cell names.
#' @param knn_iteration (integer) Anchor cells to sample. Default 500L.
#' @param k (integer) Neighbors per anchor (cells per group). Default 100L.
#' @param overlap_cutoff (numeric) Drop a group sharing more than
#'   \code{floor(overlap_cutoff * k)} cells with any accepted group. Default 0.8.
#' @param knn_method (function) KNN engine (BPCells partial-app). Default \code{knn_hnsw()}.
#' @param seed (integer) Random seed for anchor sampling. Default 1L.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#'
#' @details Mirrors ArchR's random-KNN aggregation (\code{.computeKNN} +
#'   \code{determineOverlapCpp}); uses BPCells \code{knn_hnsw} (approximate NN)
#'   in place of ArchR's exact \code{nabor::knn}.
#'
#' @return A list of character vectors (cell names per accepted group).
#' @export
make_knn_pseudobulks <- function(embedding, knn_iteration = 500L, k = 100L,
                                 overlap_cutoff = 0.8, knn_method = knn_hnsw(),
                                 seed = 1L, verbose = getOption("MarchR.verbose", FALSE)) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(embedding, "matrix")
  if (is.null(rownames(embedding))) {
    rlang::abort("`embedding` must have cell names as rownames.")
  }
  n_cells <- nrow(embedding)
  k <- min(as.integer(k), n_cells)

  set.seed(seed)
  n_anchors <- min(as.integer(knn_iteration), n_cells)
  anchor_idx <- sample(n_cells, n_anchors)
  if (verbose) {
    run <- .log_start("KNN metacells", sprintf(
      "%s, %s, %s x %s", .log_plural(n_cells, "cell"), .log_plural(ncol(embedding), "dim"),
      .log_plural(n_anchors, "anchor"), .log_plural(k, "neighbor")
    ), compact = TRUE)
  }

  t0 <- steady_clock_seconds_rcpp()
  # Override any k/verbose baked into knn_method
  knn_call <- partial_apply(knn_method, k = k, verbose = FALSE,
                            .missing_args_error = FALSE)
  knn <- knn_call(data = embedding, query = embedding[anchor_idx, , drop = FALSE])
  idx <- knn$idx

  keep <- .overlap_dedup(idx, floor(overlap_cutoff * k))
  if (verbose) {
    .log_step(sprintf(
      "Kept %s of %s after overlap pruning", .log_count(length(keep)),
      .log_plural(nrow(idx), "KNN group")
    ), since = t0)
  }
  cell_names <- rownames(embedding)
  groups <- lapply(keep, function(i) cell_names[idx[i, ]])
  if (verbose) .log_finish(run, .log_plural(length(groups), "metacell"))
  groups
}

# Overlap pruning
.overlap_dedup <- function(idx, cutoff) {
  accepted <- integer(0)
  accepted_sets <- list()
  for (i in seq_len(nrow(idx))) {
    vi <- idx[i, ]
    ok <- TRUE
    for (vj in accepted_sets) {
      if (length(intersect(vi, vj)) > cutoff) {
        ok <- FALSE
        break
      }
    }
    if (ok) {
      accepted <- c(accepted, i)
      accepted_sets <- c(accepted_sets, list(vi))
    }
  }
  accepted
}

# Aggregate a feature x cell matrix into feature x metacell sums via a sparse
# cells x groups assignment matrix (cells may belong to multiple groups), then
# depth-normalize each metacell to scale_to and optionally log2(x+1).
.aggregate_metacells <- function(mat, groups, scale_to = 1e4, log2_norm = TRUE,
                                 out_dir = NULL) {
  n_groups <- length(groups)

  agg_lazy <- .aggregate_by_groups(mat, groups, method = "sum")
  colnames(agg_lazy) <- paste0("metacell_", seq_len(n_groups))

  agg <- if (!is.null(out_dir)) {
    rlang::with_options(
      write_matrix_dir(convert_matrix_type(agg_lazy, "float"), out_dir, overwrite = TRUE),
      rlib_message_verbosity = "quiet"
    )
  } else {
    agg_lazy
  }

  col_sums <- Matrix::colSums(agg)
  col_sums[col_sums == 0] <- 1
  agg_norm <- multiply_cols(agg, scale_to / col_sums)
  if (log2_norm) agg_norm <- log1p(agg_norm) / log(2)
  list(matrix = agg_norm, path = out_dir)
}

# Vectorized paired-row Pearson correlation across n metacell columns
.correlate_pairs <- function(mat_a, mat_b, pairs, n, block = 250000L) {
  assert_that(n == ncol(mat_a), n == ncol(mat_b))

  empty_result <- function() {
    data.frame(
      a = integer(0), b = integer(0),
      correlation = numeric(0), t_stat = numeric(0), pval = numeric(0),
      fdr = numeric(0), var_q_a = numeric(0), var_q_b = numeric(0),
      var_a_raw = numeric(0), var_b_raw = numeric(0)
    )
  }
  if (nrow(pairs) == 0L) return(empty_result())

  za <- .zscore_rows(mat_a)
  zb <- .zscore_rows(mat_b)
  corr <- .row_cor_indexed(za, zb, pairs$a, pairs$b, block = block)

  var_a <- .row_vars_dense(mat_a)
  var_b <- .row_vars_dense(mat_b)
  vq_a <- rank(var_a) / length(var_a)
  vq_b <- rank(var_b) / length(var_b)

  t_stat <- corr / sqrt(pmax(1 - corr^2, 1e-17) / (n - 2))
  pval   <- 2 * stats::pt(-abs(t_stat), df = n - 2)
  data.frame(
    a = pairs$a, b = pairs$b,
    correlation = corr, t_stat = t_stat, pval = pval,
    fdr = stats::p.adjust(pval, method = "BH"),
    var_q_a = vq_a[pairs$a], var_q_b = vq_b[pairs$b],
    var_a_raw = var_a[pairs$a], var_b_raw = var_b[pairs$b]
  )
}

.row_vars_dense <- function(m) {
  mu <- rowMeans(m)
  rowSums((m - mu)^2) / (ncol(m) - 1)
}

# Row-standardize a dense feature x metacell matrix (zero mean, unit norm per row)
.zscore_rows <- function(m) {
  mc <- m - rowMeans(m)
  ss <- sqrt(rowSums(mc^2))
  ss[ss == 0] <- 1
  mc / ss
}

# Pearson correlation between arbitrary row-index pairs of two pre-standardized (via .zscore_rows) matrices.
.row_cor_indexed <- function(za, zb, ai, bi, block = 250000L) {
  np <- length(ai)
  corr <- numeric(np)
  for (s in seq(1L, np, by = block)) {
    e <- min(s + block - 1L, np)
    corr[s:e] <- rowSums(za[ai[s:e], , drop = FALSE] * zb[bi[s:e], , drop = FALSE])
  }
  corr
}

# Build a GRanges of arcs connecting two single-base anchor sets for track plotting.
.make_linkage_loops <- function(links, anchors_a, anchors_b, resolution = 1L) {
  aa <- anchors_a[links$a]
  pa <- GenomicRanges::start(aa)
  pb <- GenomicRanges::start(anchors_b[links$b])
  # Snap each anchor to its resolution-bin center; at resolution == 1 this is
  # identity (floor(pos / 1) * 1 + floor(1 / 2) == pos).
  pa <- as.integer(floor(pa / resolution) * resolution + floor(resolution / 2))
  pb <- as.integer(floor(pb / resolution) * resolution + floor(resolution / 2))
  lo <- pmin(pa, pb); hi <- pmax(pa, pb)
  gr <- GenomicRanges::GRanges(
    seqnames = GenomicRanges::seqnames(aa),
    ranges   = IRanges::IRanges(start = lo, end = hi)
  )
  gr$value <- links$correlation
  if (!is.null(links$fdr)) gr$FDR <- links$fdr

  gr <- gr[GenomicRanges::width(gr) > 1]
  gr <- gr[order(-gr$value)]
  gr[!duplicated(gr)]
}
