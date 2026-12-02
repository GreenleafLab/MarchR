########################################################################
# Background peaks + peak-annotation enrichment
# Phase 3 of the motif/ChromVAR feature suite.
########################################################################

#' Compute bias-matched background peaks
#'
#' Matches each peak to background peaks with similar accessibility and GC content;
#'   `"bpcells"` also matches peak length.
#'   `"chromVAR"` and `"bpcells"` store a peak x `n_iterations` integer matrix of sampled background peak indices.
#'   `"betterChromVAR"` stores the bias bins those samples are drawn from, so `add_deviations_matrix()` needs no sampling.
#' Required upstream of `peak_annotation_enrichment(background = "background_peaks")` and `add_deviations_matrix()`.
#'
#' @param proj (MarchRProject) Project with peak_set, peak_set$gc, and a
#'   PeakMatrix.
#' @param method (character)
#'   `"chromVAR"` (default, via `chromVAR::getBackgroundPeaks()`),
#'   `"bpcells"` (dependency-free, via `BPCells::knn_hnsw()`),
#'   `"betterChromVAR"` (dependency-free; deterministic bias bins with closed-form deviations).
#' @param n_iterations (integer) Background peaks sampled per peak. Default 50.
#'   For `"betterChromVAR"`, used only when enrichment draws peaks from the bins.
#' @param w (numeric) Gaussian bias-kernel width in whitened bias units, for
#'   `"chromVAR"` and `"betterChromVAR"`. Default 0.1, suited to
#'   `bin_size = 50`; raise it when `bin_size` is smaller.
#' @param bin_size (integer) Bins per bias dimension for `"chromVAR"` and
#'   `"betterChromVAR"`. Default 50.
#' @param seed (integer) Random seed. Default 1L. For `"betterChromVAR"`, used
#'   only when enrichment draws peaks from the bins.
#' @param knn_ef (integer) `ef` parameter for `BPCells::knn_hnsw()` (only
#'   used when `method = "bpcells"`).
#' @param overwrite (logical) Replace existing background_peaks. Default FALSE
#'   keeps the stored background, warning if it was built with another `method`.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @param dataset_names (character or NULL) Reference datasets whose PeakMatrix
#'   counts are pooled for background matching and deviation expectations.
#'   NULL (default) uses all datasets with a PeakMatrix. An explicit selection
#'   fixes the reference population even when other datasets are added.
#' @param ... Unused.
#'
#' @return Modified MarchRProject with `proj$background_peaks` populated: a
#'   peak x `n_iterations` integer matrix for `"chromVAR"` and `"bpcells"`, or
#'   for `"betterChromVAR"` a `MarchRBinBackground` list with `bs` (grid
#'   dimensions), `peak2bin` (bin of each peak), `bin_density` (peaks per bin),
#'   and `bin_probs` (sparse bin x bin per-peak selection probabilities).
#'
#' @details
#' **ArchR correspondence**: `method = "chromVAR"` corresponds to ArchR's
#' `addBgdPeaks()`, except that `seed` is honored where ArchR hard-codes
#' `set.seed(1)`.
#'
#' **betterChromVAR correspondence**: `method = "betterChromVAR"` stores the bias
#' bins reintegrated from the betterChromVAR package (Wang et al., bioRxiv 2026) instead of
#' sampled peaks; see the preprint for the method. Unlike
#' `betterChromVAR::getBackgroundBins()`, bins are chosen by kernel weight alone,
#' as in `chromVAR::getBackgroundPeaks()` (Schep et al., Nat Methods 2017).
#' Enrichment functions draw `n_iterations` peaks per peak from the bins, as
#' `betterChromVAR::sampleBackgroundPeaks()` does. Building the bins needs
#' memory growing with `bin_size^4`, about 0.25 GB at the default.
#'
#' Background consumers validate reference cells, peak keys, GC, and streamed
#' peak totals before reuse. After these inputs change, or for backgrounds saved
#' without reference provenance, rerun with `overwrite = TRUE`.
#'
#' @references
#' Schep AN, Wu B, Buenrostro JD, Greenleaf WJ (2017). chromVAR: inferring
#' transcription-factor-associated accessibility from single-cell epigenomic
#' data. *Nature Methods* 14(10), 975-978. \doi{10.1038/nmeth.4401}
#'
#' Wang J, Sonder E, Domcke S, Robinson MD, Germain P-L (2026). Addressing
#' technical variations in ATAC-seq data and improving motif accessibility
#' analyses. *bioRxiv*. \doi{10.64898/2026.08.21.746151}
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
  method       = c("chromVAR", "bpcells", "betterChromVAR"),
  n_iterations = 50L,
  w            = 0.1,
  bin_size     = 50L,
  seed         = 1L,
  knn_ef       = 200L,
  overwrite    = FALSE,
  verbose      = getOption("MarchR.verbose", FALSE),
  dataset_names = NULL,
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  method <- match.arg(method)
  assert_for(proj, "MarchRProject")
  if (method == "betterChromVAR" && bin_size^2 > 1e5) {
    rlang::abort(c(
      "`bin_size` is too large for method = \"betterChromVAR\".",
      i = "Use bin_size <= 316. Memory scales with bin_size^4."
    ))
  }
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
    stored_method <- attr(proj$background_peaks, "method") %||% "unknown"
    if (!identical(stored_method, method)) {
      rlang::warn(sprintf(
        paste("Kept the existing background (method '%s'); requested method '%s'",
              "was ignored. Use overwrite = TRUE to switch."),
        stored_method, method
      ))
    } else {
      rlang::warn("Background peaks already exist; set overwrite = TRUE to recompute.")
    }
    return(proj)
  }

  if (verbose) {
    n_ref <- length(dataset_names %||%
      Filter(function(ds) "PeakMatrix" %in% names(ds$matrices), proj$datasets))
    bins <- sprintf("%s x %s bias bins, w = %s", .log_count(bin_size), .log_count(bin_size), w)
    run <- .log_start("Background peaks", sprintf(
      "%s, %s, %s, %s", .log_plural(nrow(proj$peak_set), "peak"), method,
      if (method == "betterChromVAR") bins else .log_plural(n_iterations, "iteration"),
      .log_plural(n_ref, "reference dataset")
    ))
  }

  t0 <- steady_clock_seconds_rcpp()
  reference <- .background_reference(proj, dataset_names)
  if (verbose) {
    n_cells <- sum(purrr::map_dbl(reference$dataset_names, function(ds) {
      ncol(proj$datasets[[ds]]$matrices[["PeakMatrix"]])
    }))
    .log_step(sprintf(
      "Summed peak counts over %s (%s)", .log_plural(length(reference$dataset_names), "dataset"),
      .log_plural(n_cells, "cell")
    ), since = t0)
  }
  peak_keys <- names(reference$row_sums)
  row_sums  <- reference$row_sums
  gc        <- proj$peak_set$gc
  len       <- proj$peak_set$end - proj$peak_set$start

  t0 <- steady_clock_seconds_rcpp()
  bgd <- switch(method,
    chromVAR = .background_peaks_chromvar(row_sums, gc, proj$peak_set,
                                           n_iterations, w, bin_size, seed),
    bpcells  = .background_peaks_bpcells(row_sums, gc, len, n_iterations,
                                          seed, knn_ef),
    betterChromVAR = structure(
      .background_bins(row_sums, gc, bs = c(bin_size, bin_size), w = w),
      class = "MarchRBinBackground"
    )
  )
  if (verbose) {
    .log_step(switch(method,
      chromVAR = sprintf("Sampled %s per peak (%s)", .log_plural(n_iterations, "background peak"), bins),
      bpcells = sprintf("Matched %s per peak by KNN", .log_plural(n_iterations, "background peak")),
      betterChromVAR = sprintf(
        "Built %s (%s occupied)", .log_plural(length(bgd$bin_density), "bias bin"),
        .log_count(sum(bgd$bin_density > 0))
      )
    ), since = t0)
  }

  attr(bgd, "method")  <- method
  attr(bgd, "seed")    <- seed
  attr(bgd, "rowData") <- list(rowSums = row_sums, gc = gc, length = len)
  if (inherits(bgd, "MarchRBinBackground")) {
    attr(bgd, "w") <- w
    attr(bgd, "expand_iter") <- n_iterations
    names(bgd$peak2bin) <- peak_keys
  } else {
    attr(bgd, "n_iter") <- n_iterations
    rownames(bgd) <- peak_keys
  }
  attr(bgd, "reference") <- reference[c("version", "scope", "dataset_names", "signature")]

  proj$background_peaks <- bgd

  if (verbose) {
    .log_finish(run, if (inherits(bgd, "MarchRBinBackground")) {
      sprintf("added background bias bins (%s in %s)", .log_plural(length(bgd$peak2bin), "peak"),
              .log_plural(length(bgd$bin_density), "bin"))
    } else {
      sprintf("added background peaks (%s x %s)", .log_plural(nrow(bgd), "peak"),
              .log_plural(ncol(bgd), "iteration"))
    })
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
    bias_mat, k = n_iter + 1L, ef = knn_ef, verbose = FALSE
  )$idx)
  t(vapply(seq_len(nrow(knn)), function(i) {
    neighbors <- knn[i, ]
    neighbors <- neighbors[neighbors != i]
    if (length(neighbors) > n_iter) neighbors <- head(neighbors, n_iter)
    sample(neighbors)
  }, integer(n_iter)))
}

# Bin (i, j) has index i + (j - 1) * bs[1]. bin_probs[b, j] is the probability of
# one given peak of bin j, so bin_probs %*% bin_density is 1 for each occupied bin.
.background_bins <- function(row_sums, gc, bs = c(50L, 50L), w = 0.1) {
  if (!is.numeric(bs) || length(bs) != 2L || !all(is.finite(bs)) || any(bs < 2L)) {
    rlang::abort("`bin_size` must give at least 2 bins per bias dimension.")
  }
  if (any(bs != round(bs))) {
    rlang::abort("`bin_size` must be a whole number of bins per bias dimension.")
  }
  bs <- as.integer(bs)
  if (!is.numeric(w) || length(w) != 1L || !is.finite(w) || w <= 0) {
    rlang::abort("`w` must be a single positive number.")
  }

  bias     <- cbind(log10(row_sums + 1), gc)
  whitened <- t(forwardsolve(t(chol(stats::cov(bias))), t(bias)))

  mins  <- c(min(whitened[, 1]), min(whitened[, 2]))
  maxs  <- c(max(whitened[, 1]), max(whitened[, 2]))
  spans <- maxs - mins
  if (any(spans <= 0)) {
    rlang::abort("Bias dimensions must vary across peaks to form background bins.")
  }

  grid_idx <- vapply(1:2, function(d) {
    i <- round((whitened[, d] - mins[d]) / spans[d] * (bs[d] - 1L)) + 1L
    pmax(1L, pmin(bs[d], as.integer(i)))
  }, integer(nrow(whitened)))

  peak2bin <- grid_idx[, 1] + (grid_idx[, 2] - 1L) * bs[1]
  density  <- tabulate(peak2bin, nbins = prod(bs))

  centers <- expand.grid(
    seq(mins[1], maxs[1], length.out = bs[1]),
    seq(mins[2], maxs[2], length.out = bs[2])
  )
  kernel <- stats::dnorm(unname(as.matrix(stats::dist(centers))), 0, w)
  # Dividing by density makes bin choice depend on the kernel alone, not on peak count.
  occupied   <- as.numeric(density > 0)
  normalizer <- as.vector(kernel %*% occupied)
  normalizer[normalizer < 1e-9] <- 1
  probs <- kernel / normalizer
  probs <- probs / rep(pmax(density, 1L), each = nrow(probs))
  probs[, density == 0] <- 0
  probs[probs < 1e-6] <- 0
  row_mass <- as.vector(probs %*% density)
  probs <- probs / pmax(row_mass, 1e-12)

  list(
    bs          = bs,
    peak2bin    = as.integer(peak2bin),
    bin_density = density,
    bin_probs   = methods::as(probs, "dgCMatrix")
  )
}

.sample_background_peaks <- function(bins, n_iterations, seed = 1L) {
  peak2bin <- bins$peak2bin
  density  <- bins$bin_density
  n_bins   <- length(density)
  by_bin   <- split(seq_along(peak2bin), peak2bin)

  out <- matrix(0L, nrow = length(peak2bin), ncol = n_iterations)
  set.seed(seed)
  for (key in names(by_bin)) {
    b       <- as.integer(key)
    targets <- by_bin[[key]]
    # Reaching bin j requires picking it and then a peak inside it.
    probs <- as.numeric(bins$bin_probs[b, ]) * density
    if (sum(probs) == 0) probs[b] <- 1

    drawn_bins <- sample.int(n_bins, length(targets) * n_iterations,
                             replace = TRUE, prob = probs)
    draws_per_bin <- tabulate(drawn_bins, nbins = n_bins)
    drawn   <- integer(length(drawn_bins))
    for (j in which(draws_per_bin > 0)) {
      pool <- by_bin[[as.character(j)]]
      drawn[drawn_bins == j] <- pool[sample.int(length(pool), draws_per_bin[j], replace = TRUE)]
    }
    out[targets, ] <- matrix(drawn, ncol = n_iterations)
  }
  out
}

.background_peak_indices <- function(bgd, n_iterations = NULL) {
  if (inherits(bgd, "MarchRBinBackground")) {
    .sample_background_peaks(
      bgd,
      n_iterations %||% attr(bgd, "expand_iter") %||% 50L,
      seed = attr(bgd, "seed") %||% 1L
    )
  } else {
    bgd
  }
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
  if (inherits(bgd, "MarchRBinBackground")) {
    n_bins <- as.integer(prod(bgd$bs))
    if (!is.list(bgd) || length(bgd$peak2bin) != length(keys) ||
        !identical(names(bgd$peak2bin), keys) ||
        !is.integer(bgd$peak2bin) || anyNA(bgd$peak2bin) ||
        any(bgd$peak2bin < 1L | bgd$peak2bin > n_bins) ||
        length(bgd$bin_density) != n_bins ||
        sum(bgd$bin_density) != length(keys) ||
        !identical(dim(bgd$bin_probs), c(n_bins, n_bins))) {
      stale("invalid bias bins or ordering")
    }
  } else if (!is.matrix(bgd) || !is.numeric(bgd) || nrow(bgd) != length(keys) ||
             !identical(rownames(bgd), keys) || !ncol(bgd) || anyNA(bgd) ||
             any(!is.finite(bgd)) ||
             any(bgd != floor(bgd) | bgd < 1 | bgd > length(keys))) {
    stale("invalid peak indices or ordering")
  }
  if (!isTRUE(all.equal(attr(bgd, "rowData")$rowSums, reference$row_sums,
                       tolerance = 1e-12))) stale("cached peak totals have changed")
  reference
}

#' Retrieve the stored background peaks
#' @param proj (MarchRProject)
#' @param ... Unused.
#' @return Peak x n_iterations integer matrix (`"chromVAR"`, `"bpcells"`), a
#'   `MarchRBinBackground` list (`"betterChromVAR"`), or NULL if not computed.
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
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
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
  verbose    = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(proj, "MarchRProject")
  background <- match.arg(background)

  if (is.null(matches)) {
    matches <- get_matches(proj, peak_annotation)
  }

  peak_keys  <- .peak_set_keys(proj$peak_set)
  results_df <- marker_result$results
  expr       <- rlang::parse_expr(cutoff)

  fg_groups <- split(results_df, results_df$foreground)

  if (background == "background_peaks") {
    bgd <- get_background_peaks(proj)
    if (is.null(bgd)) {
      rlang::abort("background = 'background_peaks' requires add_background_peaks() to have been run.")
    }
  }

  if (verbose) {
    label <- if (missing(peak_annotation)) "supplied matches" else sprintf("'%s'", peak_annotation)
    run <- .log_start("Peak annotation enrichment", sprintf(
      "%s (%s), %s, background %s", label, .log_plural(ncol(matches), "annotation"),
      .log_plural(length(fg_groups), "group"),
      if (background == "all") {
        sprintf("all peaks (%s)", .log_count(nrow(matches)))
      } else {
        sprintf("matched peaks (%s)", attr(bgd, "method"))
      }
    ))
  }

  if (background == "background_peaks") {
    t0 <- steady_clock_seconds_rcpp()
    reference <- .validate_background_reference(proj, bgd)
    if (verbose) {
      .log_step(sprintf(
        "Validated background reference (%s)", .log_plural(length(reference$dataset_names), "dataset")
      ), since = t0)
    }
  }

  t0 <- steady_clock_seconds_rcpp()
  if (background == "background_peaks") bgd <- .background_peak_indices(bgd)

  results <- purrr::map(fg_groups, function(group_df) {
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
  out <- dplyr::bind_rows(results)

  if (verbose) {
    empty <- names(results)[purrr::map_lgl(results, is.null)]
    n_tested <- length(results) - length(empty)
    .log_step(paste0(
      "Tested ", .log_plural(n_tested, "group"), " with marker peaks",
      if (length(empty) > 0) sprintf(" (%s had none)", .log_names(empty))
    ), since = t0)
    .log_finish(run, sprintf(
      "%s (%s x %s)", .log_plural(nrow(out), "test"), .log_plural(n_tested, "group"),
      .log_plural(ncol(matches), "annotation")
    ))
  }
  out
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

  assert_has_package(c("GenomicRanges", "IRanges", "S4Vectors"))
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
    bgd <- .background_peak_indices(bgd)
    unique(c(fg_idx, as.vector(bgd[fg_idx, ])))
  }

  .compute_enrichment(matches, fg_idx, bg_idx, group_name = "custom")
}
