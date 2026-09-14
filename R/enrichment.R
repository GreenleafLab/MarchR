########################################################################
# Background peaks + peak-annotation enrichment
# Phase 3 of the motif/ChromVAR feature suite.
########################################################################

#' Sample bias-matched background peaks
#'
#' Builds a peak x n_iterations integer matrix where each row contains
#' background peak indices matched to that peak's bias profile
#' (log10(rowSums + 1), gc, length). Required upstream of
#' `peak_annotation_enrichment(background = "background_peaks")` and
#' `add_deviations_matrix()`.
#'
#' @param proj (MarchRProject) Project with peak_set, peak_set$gc, and a
#'   PeakMatrix.
#' @param method (character) `"chromVAR"` (default, ArchR-faithful via
#'   `chromVAR::getBackgroundPeaks`) or `"bpcells"` (dependency-free via
#'   `BPCells::knn_hnsw`).
#' @param n_iterations (integer) Background peaks sampled per peak.
#'   Default 50 (matches ArchR).
#' @param w (numeric) chromVAR `w` parameter. Default 0.1.
#' @param bin_size (integer) chromVAR `bs` parameter. Default 50.
#' @param seed (integer) Random seed. Default 1L. Honored by MarchR;
#'   ArchR hard-codes set.seed(1).
#' @param knn_ef (integer) `ef` parameter for `BPCells::knn_hnsw()` (only
#'   used when `method = "bpcells"`).
#' @param overwrite (logical) Replace existing background_peaks. Default FALSE.
#' @param verbose (logical) Default TRUE.
#' @param dataset_names (character or NULL) Reference datasets whose PeakMatrix
#'   counts are pooled for background matching and deviation expectations.
#'   NULL (default) uses all datasets with a PeakMatrix. An explicit selection
#'   fixes the reference population even when other datasets are added.
#' @param ... Unused.
#'
#' @return Modified MarchRProject with `proj$background_peaks` populated.
#'
#' @details
#' Equivalent to ArchR's `addBgdPeaks()` (MatrixDeviations.R:714).
#' Background consumers validate reference cells, peak keys, GC, and streamed
#' peak totals before reuse. After these inputs change, or for backgrounds saved
#' without reference provenance, rerun with `overwrite = TRUE`.
#'
#' @name add_background_peaks
NULL

#' @export
#' @noRd
add_background_peaks <- function(proj, ...) {
  UseMethod("add_background_peaks")
}

#' @rdname add_background_peaks
#' @export
add_background_peaks.MarchRProject <- function(
  proj,
  method       = c("chromVAR", "bpcells"),
  n_iterations = 50L,
  w            = 0.1,
  bin_size     = 50L,
  seed         = 1L,
  knn_ef       = 200L,
  overwrite    = FALSE,
  verbose      = TRUE,
  dataset_names = NULL,
  ...
) {
  method <- match.arg(method)
  assert_for(proj, "MarchRProject")
  if (is.null(proj$peak_set) || nrow(proj$peak_set) == 0) {
    rlang::abort("Project has no peak set. Run add_reproducible_peak_set() first.")
  }
  if (!"gc" %in% colnames(proj$peak_set) || is.null(proj$peak_set[["gc"]])) {
    rlang::abort("peak_set$gc not set. Run add_peak_gc() first.")
  }
  if (!is.null(proj$background_peaks) && !overwrite) {
    .validate_background_reference(
      proj, proj$background_peaks, .background_reference(proj, dataset_names)
    )
    if (verbose) message("background_peaks already populated. Use overwrite = TRUE to recompute.")
    return(proj)
  }

  reference <- .background_reference(proj, dataset_names)
  peak_keys <- names(reference$row_sums)
  row_sums  <- reference$row_sums
  gc        <- proj$peak_set$gc
  len       <- proj$peak_set$end - proj$peak_set$start

  bgd <- if (method == "chromVAR") {
    .background_peaks_chromvar(row_sums, gc, proj$peak_set,
                                n_iterations, w, bin_size, seed)
  } else {
    .background_peaks_bpcells(row_sums, gc, len, n_iterations, seed, knn_ef)
  }

  attr(bgd, "method")  <- method
  attr(bgd, "seed")    <- seed
  attr(bgd, "n_iter")  <- n_iterations
  attr(bgd, "rowData") <- list(rowSums = row_sums, gc = gc, length = len)
  rownames(bgd) <- peak_keys
  attr(bgd, "reference") <- reference[c("version", "scope", "dataset_names", "signature")]

  proj$background_peaks <- bgd

  if (verbose) {
    message(sprintf("  Stored background_peaks: %d peaks x %d iterations (method = %s)",
                    nrow(bgd), ncol(bgd), method))
  }
  proj
}

# Path A: ArchR-faithful chromVAR wrapper.
.background_peaks_chromvar <- function(row_sums, gc, peak_set, n_iter, w, bs, seed) {
  if (!requireNamespace("chromVAR", quietly = TRUE) ||
      !requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    rlang::abort(
      "chromVAR + SummarizedExperiment required for method = 'chromVAR'. Install: BiocManager::install(c('chromVAR', 'SummarizedExperiment'))"
    )
  }
  # ArchR two-column trick: second col all-1s to bypass chromVAR's
  # nonzero-cells filter (MatrixDeviations.R:880).
  se <- SummarizedExperiment::SummarizedExperiment(
    assays    = S4Vectors::SimpleList(counts = cbind(row_sums, rep(1, length(row_sums)))),
    rowRanges = GenomicRanges::GRanges(
      seqnames = peak_set$chr,
      ranges = IRanges::IRanges(start = peak_set$start, end = peak_set$end)
    )
  )
  SummarizedExperiment::rowData(se)$bias <- gc
  set.seed(seed)
  chromVAR::getBackgroundPeaks(
    object      = se,
    bias        = SummarizedExperiment::rowData(se)$bias,
    niterations = n_iter,
    w           = w,
    bs          = bs
  )
}

# Path B: BPCells knn_hnsw on quantile-normalized (log10(rowSums+1), gc, length).
.background_peaks_bpcells <- function(row_sums, gc, len, n_iter, seed, knn_ef = 200L) {
  bias_mat <- cbind(
    qnorm(rank(log10(row_sums + 1)) / (length(row_sums) + 1)),
    qnorm(rank(gc)                  / (length(gc)       + 1)),
    qnorm(rank(len)                 / (length(len)      + 1))
  )
  set.seed(seed)
  knn <- suppressWarnings(BPCells::knn_hnsw(
    bias_mat, k = n_iter + 1L, ef = knn_ef
  )$idx)
  t(vapply(seq_len(nrow(knn)), function(i) {
    neighbors <- knn[i, ]
    neighbors <- neighbors[neighbors != i]
    if (length(neighbors) > n_iter) neighbors <- head(neighbors, n_iter)
    sample(neighbors)
  }, integer(n_iter)))
}

# Pool by peak identity, never by dataset position. Only O(peaks) statistics
# and compact cell-identity hashes are retained, not matrices or cell vectors.
.background_reference <- function(proj, dataset_names = NULL) {
  available <- names(proj$datasets)[vapply(proj$datasets, function(ds) {
    "PeakMatrix" %in% names(ds$matrices)
  }, logical(1))]
  scope <- if (is.null(dataset_names)) "project" else "explicit"
  if (is.null(dataset_names)) dataset_names <- available
  if (!is.character(dataset_names) || !length(dataset_names) ||
      anyNA(dataset_names) || anyDuplicated(dataset_names) ||
      !all(dataset_names %in% available)) {
    rlang::abort("Reference dataset_names must identify datasets with a PeakMatrix.")
  }
  dataset_names <- sort(dataset_names)
  peak_keys <- .peak_set_keys(proj$peak_set)
  gc <- proj$peak_set$gc
  widths <- proj$peak_set$end - proj$peak_set$start
  if (!length(peak_keys) || length(gc) != length(peak_keys) ||
      anyNA(gc) || any(!is.finite(gc)) || any(gc < 0 | gc > 1)) {
    rlang::abort("Reference peaks require finite gc values between 0 and 1. Run add_peak_gc().")
  }
  row_sums <- stats::setNames(numeric(length(peak_keys)), peak_keys)
  sources <- stats::setNames(vector("list", length(dataset_names)), dataset_names)
  for (ds in dataset_names) {
    mat <- proj$datasets[[ds]]$matrices[["PeakMatrix"]]
    .assert_peak_rows_match(proj$peak_set, mat)
    cells <- colnames(mat)
    if (!ncol(mat) || is.null(cells) || anyNA(cells) ||
        anyDuplicated(cells) || any(!nzchar(cells))) {
      rlang::abort(sprintf("Reference dataset '%s' requires nonempty, unique cell names.", ds))
    }
    # Mean * ncol recovers sums without materializing the assay.
    sums <- BPCells::matrix_stats(mat, row_stats = "mean")$row_stats["mean", ] * ncol(mat)
    sums <- stats::setNames(as.numeric(sums[peak_keys]), peak_keys)
    if (any(!is.finite(sums)) || any(sums < 0)) {
      rlang::abort("Background reference peak totals must be finite and non-negative.")
    }
    row_sums <- row_sums + sums
    sources[[ds]] <- list(cells = rlang::hash(sort(cells)), row_sums = rlang::hash(sums))
  }
  if (sum(row_sums) <= 0) rlang::abort("Background reference has no nonzero peak counts.")
  list(
    version = 1L, scope = scope, dataset_names = dataset_names,
    signature = rlang::hash(list(peaks = peak_keys, gc = gc, widths = widths, sources = sources)),
    row_sums = row_sums
  )
}

.validate_background_reference <- function(proj, bgd, reference = NULL) {
  stale <- function(detail) {
    rlang::abort(paste0("Background peaks are stale or lack reference provenance: ", detail,
                        ". Re-run add_background_peaks(overwrite = TRUE)."))
  }
  stored <- attr(bgd, "reference")
  if (!is.list(stored) || !identical(stored$version, 1L) ||
      (!identical(stored$scope, "project") && !identical(stored$scope, "explicit"))) {
    stale("unknown reference")
  }
  if (is.null(reference)) {
    reference <- tryCatch(
      .background_reference(proj, if (stored$scope == "project") NULL else stored$dataset_names),
      error = function(e) stale(conditionMessage(e))
    )
  }
  fields <- c("version", "scope", "dataset_names", "signature")
  if (!identical(stored[fields], reference[fields])) stale("reference inputs have changed")
  keys <- names(reference$row_sums)
  if (!is.matrix(bgd) || !is.numeric(bgd) || nrow(bgd) != length(keys) ||
      !identical(rownames(bgd), keys) || !ncol(bgd) || anyNA(bgd) ||
      any(!is.finite(bgd)) || any(bgd != floor(bgd) | bgd < 1 | bgd > length(keys))) {
    stale("invalid peak indices or ordering")
  }
  if (!isTRUE(all.equal(attr(bgd, "rowData")$rowSums, reference$row_sums,
                       tolerance = 1e-12))) stale("cached peak totals have changed")
  reference
}

#' Retrieve the stored background peaks matrix
#' @param proj (MarchRProject)
#' @param ... Unused.
#' @return Peak x n_iterations integer matrix, or NULL if not computed.
#' @name get_background_peaks
NULL

#' @export
#' @noRd
get_background_peaks <- function(proj, ...) {
  UseMethod("get_background_peaks")
}

#' @rdname get_background_peaks
#' @export
get_background_peaks.MarchRProject <- function(proj, ...) {
  assert_for(proj, "MarchRProject")
  proj$background_peaks
}

########################################################################
# Hypergeometric enrichment of peak sets against peak annotations
########################################################################

#' Hypergeometric enrichment of marker peaks against a peak annotation
#'
#' For each group in `marker_result`, tests whether foreground peaks
#' (passing `cutoff`) are over-represented in each annotation column of the
#' peak x annotation match matrix.
#'
#' @param proj (MarchRProject)
#' @param marker_result (MarkerResult) Output of `add_marker_features()`.
#' @param peak_annotation (character) Name of the stored annotation.
#' @param matches (Matrix or NULL) Optional pre-supplied match matrix.
#'   Default NULL = retrieve via `get_matches()`.
#' @param cutoff (character) R expression evaluated against the marker tibble
#'   to filter foreground peaks per group. Default
#'   `"p_val_adj <= 0.1 & log2_fc >= 0.5"` (ArchR-equivalent).
#' @param background (character) `"all"` (whole peak set) or
#'   `"background_peaks"` (GC/accessibility-matched peers via
#'   `add_background_peaks()`).
#' @param verbose (logical) Default TRUE.
#' @param ... Unused.
#'
#' @return Long `tibble` with one row per (group x annotation) pair.
#'
#' @details
#' Equivalent to ArchR's `peakAnnoEnrichment()` (AnnotationPeaks.R:1183)
#' with two ArchR bugs fixed silently:
#' - `BackgroundProporition` typo -> `background_freq`
#' - Bonferroni denominator uses `n_motifs` (not ArchR's constant 7).
#'
#' @name peak_annotation_enrichment
NULL

#' @export
#' @noRd
peak_annotation_enrichment <- function(proj, ...) {
  UseMethod("peak_annotation_enrichment")
}

#' @rdname peak_annotation_enrichment
#' @export
peak_annotation_enrichment.MarchRProject <- function(
  proj,
  marker_result,
  peak_annotation,
  matches    = NULL,
  cutoff     = "p_val_adj <= 0.1 & log2_fc >= 0.5",
  background = c("all", "background_peaks"),
  verbose    = TRUE,
  ...
) {
  assert_for(proj, "MarchRProject")
  background <- match.arg(background)

  if (is.null(matches)) {
    matches <- get_matches(proj, peak_annotation)
  }

  peak_keys  <- .peak_set_keys(proj$peak_set)
  results_df <- marker_result$results
  expr       <- rlang::parse_expr(cutoff)

  fg_groups <- split(results_df, results_df$foreground)

  if (verbose) {
    message(sprintf("Running enrichment: %d groups x %d annotations",
                    length(fg_groups), ncol(matches)))
  }

  if (background == "background_peaks") {
    bgd <- get_background_peaks(proj)
    if (is.null(bgd)) {
      rlang::abort("background = 'background_peaks' requires add_background_peaks() to have been run.")
    }
    .validate_background_reference(proj, bgd)
  }

  purrr::map_dfr(fg_groups, function(group_df) {
    pass <- rlang::eval_tidy(expr, data = group_df)
    pass[is.na(pass)] <- FALSE
    fg_idx <- match(group_df$feature[pass], peak_keys)
    fg_idx <- fg_idx[!is.na(fg_idx)]
    if (length(fg_idx) == 0L) return(NULL)

    bg_idx <- if (background == "all") {
      seq_len(nrow(matches))
    } else {
      unique(c(fg_idx, as.vector(bgd[fg_idx, ])))
    }

    .compute_enrichment(matches, fg_idx, bg_idx, group_df$foreground[1])
  })
}

# Hypergeometric per-motif enrichment for one (group, fg_idx, bg_idx) tuple.
.compute_enrichment <- function(matches, fg_idx, bg_idx, group_name) {
  cF <- Matrix::colSums(matches[fg_idx, , drop = FALSE])
  bF <- Matrix::colSums(matches[bg_idx, , drop = FALSE])
  nC <- length(fg_idx)
  nB <- length(bg_idx)

  mlog10p <- -phyper(cF - 1, bF, nB - bF, nC,
                     lower.tail = FALSE, log.p = TRUE) / log(10)
  enrichment <- (cF / nC) / pmax(bF / nB, .Machine$double.eps)

  tibble::tibble(
    group           = group_name,
    annotation      = colnames(matches),
    compare_freq    = as.numeric(cF),
    background_freq = as.numeric(bF),
    n_compare       = nC,
    n_background    = nB,
    enrichment      = enrichment,
    mlog10_p        = mlog10p,
    mlog10_padj     = pmax(mlog10p - log10(ncol(matches)), 0)
  )
}

#' Hypergeometric enrichment of arbitrary foreground GRanges
#'
#' Like `peak_annotation_enrichment()` but takes a single GRanges as the
#' foreground instead of a `MarkerResult` cutoff. Useful when the user has a
#' custom region set (e.g., differentially accessible peaks from an external
#' tool) and wants to know which TF motifs are over-represented.
#'
#' @param proj (MarchRProject)
#' @param ranges (GRanges) Foreground regions.
#' @param peak_annotation (character) Name of the stored annotation.
#' @param background (character) `"all"` or `"background_peaks"`.
#' @param ... Unused.
#'
#' @return Long `tibble` with one row per annotation (single "group").
#'
#' @details
#' Equivalent to ArchR's `customEnrichment()` (AnnotationPeaks.R:1114).
#'
#' @name custom_enrichment
NULL

#' @export
#' @noRd
custom_enrichment <- function(proj, ...) {
  UseMethod("custom_enrichment")
}

#' @rdname custom_enrichment
#' @export
custom_enrichment.MarchRProject <- function(
  proj,
  ranges,
  peak_annotation,
  background = c("all", "background_peaks"),
  ...
) {
  assert_for(proj, "MarchRProject")
  background <- match.arg(background)
  matches <- get_matches(proj, peak_annotation)

  peak_gr <- .peak_set_to_granges(proj$peak_set)
  hits    <- GenomicRanges::findOverlaps(peak_gr, ranges, ignore.strand = TRUE)
  fg_idx  <- unique(S4Vectors::queryHits(hits))
  if (length(fg_idx) == 0L) {
    rlang::abort("No peaks overlap the supplied ranges.")
  }

  bg_idx <- if (background == "all") {
    seq_len(nrow(matches))
  } else {
    bgd <- get_background_peaks(proj)
    if (is.null(bgd)) {
      rlang::abort("background = 'background_peaks' requires add_background_peaks() to have been run.")
    }
    .validate_background_reference(proj, bgd)
    unique(c(fg_idx, as.vector(bgd[fg_idx, ])))
  }

  .compute_enrichment(matches, fg_idx, bg_idx, group_name = "custom")
}
