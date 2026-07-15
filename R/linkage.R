########################################################################
# Shared low-overlap KNN-metacell engine for co-accessibility and
# peak-to-gene linkage.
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
#' @param knn_method (function) KNN engine (BPCells partial-app). Default
#'   \code{knn_hnsw()}.
#' @param seed (integer) Random seed for anchor sampling. Default 1L.
#' @param verbose (logical) Print progress. Default TRUE.
#'
#' @details Mirrors ArchR's random-KNN aggregation (\code{.computeKNN} +
#'   \code{determineOverlapCpp}); uses BPCells \code{knn_hnsw} (approximate NN)
#'   in place of ArchR's exact \code{nabor::knn}.
#'
#' @return A list of character vectors (cell names per accepted group).
#' @export
make_knn_pseudobulks <- function(embedding, knn_iteration = 500L, k = 100L,
                                 overlap_cutoff = 0.8, knn_method = knn_hnsw(),
                                 seed = 1L, verbose = TRUE) {
  assert_for(embedding, "matrix")
  if (is.null(rownames(embedding))) {
    rlang::abort("`embedding` must have cell names as rownames.")
  }
  n_cells <- nrow(embedding)
  k <- min(as.integer(k), n_cells)

  set.seed(seed)
  n_anchors <- min(as.integer(knn_iteration), n_cells)
  anchor_idx <- sample(n_cells, n_anchors)

  # Override any k/verbose baked into knn_method so requested group size holds
  # regardless of the KNN engine's own defaults.
  knn_call <- partial_apply(knn_method, k = k, verbose = verbose,
                            .missing_args_error = FALSE)
  knn <- knn_call(data = embedding, query = embedding[anchor_idx, , drop = FALSE])
  idx <- knn$idx

  keep <- .overlap_dedup(idx, floor(overlap_cutoff * k))
  if (verbose) {
    message(sprintf("Kept %d of %d KNN groups after overlap pruning.",
                    length(keep), nrow(idx)))
  }
  cell_names <- rownames(embedding)
  lapply(keep, function(i) cell_names[idx[i, ]])
}

# Greedy overlap pruning: accept a group only if it shares <= cutoff cells
# with every already-accepted group. The O(knn_iteration^2) pairwise-intersect
# scan is acceptable at the documented default scale (knn_iteration <= 500).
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
# depth-normalize each metacell to scale_to and optionally log2(x+1). When
# out_dir is given the summed matrix is flushed to disk before normalization.
.aggregate_metacells <- function(mat, groups, scale_to = 1e4, log2_norm = TRUE,
                                 out_dir = NULL) {
  cell_names <- colnames(mat)
  n_groups   <- length(groups)
  group_idx  <- rep(seq_len(n_groups), lengths(groups))
  cell_idx   <- match(unlist(groups, use.names = FALSE), cell_names)
  if (anyNA(cell_idx)) {
    rlang::abort("Metacell groups reference cells absent from the matrix.")
  }

  assign_mat <- Matrix::sparseMatrix(
    i = cell_idx, j = group_idx, x = 1,
    dims = c(length(cell_names), n_groups)
  )
  agg_lazy <- mat %*% assign_mat
  colnames(agg_lazy) <- paste0("metacell_", seq_len(n_groups))

  agg <- if (!is.null(out_dir)) {
    write_matrix_dir(convert_matrix_type(agg_lazy, "float"), out_dir, overwrite = TRUE)
  } else {
    agg_lazy
  }

  col_sums <- Matrix::colSums(agg)
  col_sums[col_sums == 0] <- 1
  agg_norm <- multiply_cols(agg, scale_to / col_sums)
  if (log2_norm) agg_norm <- log1p(agg_norm) / log(2)
  list(matrix = agg_norm, path = out_dir)
}

# Vectorized paired-row Pearson correlation across n metacell columns, with
# t-stat, two-sided p-value, BH FDR, and raw/quantile variance per side. mat_a
# and mat_b are dense feature x metacell matrices; pairs has integer columns
# `a` (row of mat_a) and `b` (row of mat_b). Pairs are processed in blocks to
# bound the transient memory of the elementwise row products.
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

# Row-standardize a dense feature x metacell matrix (zero mean, unit norm per
# row) so a dot product between two rows equals their Pearson correlation.
# Zero-variance rows are pinned to a norm of 1, so their standardized row is
# all zero and any correlation involving them evaluates to 0 rather than NaN.
.zscore_rows <- function(m) {
  mc <- m - rowMeans(m)
  ss <- sqrt(rowSums(mc^2))
  ss[ss == 0] <- 1
  mc / ss
}

# Pearson correlation between arbitrary row-index pairs of two pre-standardized
# (via .zscore_rows) matrices. ai/bi are equal-length row-index vectors into
# za/zb respectively. Indices are processed in blocks to bound the transient
# memory of the elementwise row products.
.row_cor_indexed <- function(za, zb, ai, bi, block = 250000L) {
  np <- length(ai)
  corr <- numeric(np)
  for (s in seq(1L, np, by = block)) {
    e <- min(s + block - 1L, np)
    corr[s:e] <- rowSums(za[ai[s:e], , drop = FALSE] * zb[bi[s:e], , drop = FALSE])
  }
  corr
}

# Build a GRanges of arcs connecting two single-base anchor sets for track
# plotting. start/end span the two anchor positions; `value` carries the
# correlation. Coordinates are quantized to `resolution` bins and coincident-
# anchor and duplicate arcs are dropped; results are sorted by descending value.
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
  # A single-base IRanges has width 1, so an arc whose anchors coincide
  # (start == end) is the width-1 case, not width 0.
  gr <- gr[GenomicRanges::width(gr) > 1]
  # Sort by descending correlation before dedup: duplicated() ignores mcols and
  # keeps the first row, so ordering first ensures the strongest arc survives
  # among pairs binned onto shared coordinates.
  gr <- gr[order(-gr$value)]
  gr[!duplicated(gr)]
}
