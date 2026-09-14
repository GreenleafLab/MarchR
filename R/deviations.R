########################################################################
# ChromVAR-style per-cell motif deviations
# Phase 4 of the motif/ChromVAR feature suite.
#
# Reimplements ArchR's `addDeviationsMatrix()` (MatrixDeviations.R:44) on
# BPCells streaming primitives. Mathematically identical to ArchR's
# version=2 C++ path given the same `bgdPeaks`. Welford online mean/sd
# bounds RAM to two motif x cell accumulators instead of the full ~80 GB
# 3D iteration array.
########################################################################

# Scatter each peak's motif weights onto its selected background peak.
# Background indices may repeat: contributions to the same peak must add.
.permute_matches <- function(M, bgd_col) {
  if (length(bgd_col) != nrow(M) || !is.numeric(bgd_col) ||
      anyNA(bgd_col) || any(!is.finite(bgd_col)) ||
      any(bgd_col != floor(bgd_col) | bgd_col < 1 | bgd_col > nrow(M))) {
    rlang::abort("Background indices must identify one valid peak per match-matrix row.")
  }
  entries <- Matrix::summary(methods::as(M, "dgCMatrix"))
  Matrix::sparseMatrix(
    i = bgd_col[entries$i], j = entries$j, x = entries$x,
    dims = dim(M), dimnames = dimnames(M)
  )
}

#' Compute per-cell ChromVAR-style motif deviations
#'
#' Builds two motif x cell BPCells matrices per dataset: raw deviations
#' (`<matrix_name>Deviations`) and bias-corrected z-scores
#' (`<matrix_name>ZScore`).
#'
#' @param proj (MarchRProject) Project with peak_annotations[[name]],
#'   background_peaks, and a PeakMatrix assay.
#' @param peak_annotation (character) Name of the stored peak annotation.
#' @param matrix_name (character or NULL) Base name for output assays. When
#'   NULL (default), uses `peak_annotation`.
#' @param dataset_names (character) Datasets to compute on. Default: all
#'   datasets that have a PeakMatrix. This selects output datasets, not the
#'   reference population configured by `add_background_peaks()`.
#' @param overwrite (logical) Replace existing matrices. Default FALSE.
#' @param verbose (logical) Default TRUE.
#' @param ... Unused.
#'
#' @return Modified MarchRProject.
#'
#' @details Equivalent to ArchR's `addDeviationsMatrix()`
#'   (MatrixDeviations.R:44). Uses BPCells streaming `%*%` for the
#'   `t(matches) %*% PeakMatrix` multiplication and Welford online mean/sd
#'   for the background iteration loop, bounding RAM to two motif x cell
#'   dense accumulators.
#'   All output datasets use the pooled peak-accessibility expectation from
#'   the stored background reference, with each cell's own total counts.
#'   Backgrounds must have current reference provenance and at least two
#'   iterations. Regenerate legacy or stale backgrounds with
#'   `add_background_peaks(overwrite = TRUE)`.
#'
#' @name add_deviations_matrix
NULL

#' @export
#' @noRd
add_deviations_matrix <- function(proj, ...) {
  UseMethod("add_deviations_matrix")
}

#' @rdname add_deviations_matrix
#' @export
add_deviations_matrix.MarchRProject <- function(
  proj,
  peak_annotation,
  matrix_name   = NULL,
  dataset_names = character(0),
  overwrite     = FALSE,
  verbose       = TRUE,
  ...
) {
  assert_for(proj, "MarchRProject")
  matches <- get_matches(proj, peak_annotation)
  bgd <- get_background_peaks(proj)
  if (is.null(bgd)) {
    rlang::abort("background_peaks not computed. Run add_background_peaks() first.")
  }
  if (!identical(rownames(matches), .peak_set_keys(proj$peak_set))) {
    rlang::abort(c(
      sprintf("Peak annotation '%s' does not match the current peak set.", peak_annotation),
      i = "Re-run add_peak_annotations() or add_motif_annotations() after changing the peak set."
    ))
  }
  reference <- .validate_background_reference(proj, bgd)
  if (ncol(bgd) < 2L) {
    rlang::abort("Deviations require at least two background iterations to estimate variance.")
  }
  if (is.null(matrix_name)) matrix_name <- peak_annotation
  dev_name <- paste0(matrix_name, "Deviations")
  z_name   <- paste0(matrix_name, "ZScore")

  if (length(dataset_names) == 0L) {
    dataset_names <- vapply(names(proj$datasets), function(ds) {
      if ("PeakMatrix" %in% names(proj$datasets[[ds]]$matrices)) ds else NA_character_
    }, character(1))
    dataset_names <- dataset_names[!is.na(dataset_names)]
  }
  if (length(dataset_names) == 0L) {
    rlang::abort("No dataset has a PeakMatrix. Run add_peak_matrix() first.")
  }

  for (ds in dataset_names) {
    if (verbose) message(sprintf("Computing deviations for dataset '%s'...", ds))
    peak_mat <- proj$datasets[[ds]]$matrices[["PeakMatrix"]]

    if ((dev_name %in% names(proj$datasets[[ds]]$matrices) ||
         z_name   %in% names(proj$datasets[[ds]]$matrices)) && !overwrite) {
      rlang::abort(sprintf(
        "Assay '%s' or '%s' already exists on dataset '%s'. Use overwrite = TRUE to replace.",
        dev_name, z_name, ds
      ))
    }

    # PeakMatrix rows are genomically sorted while peak_set (and therefore the
    # match matrix and background indices) are score-sorted, so everything below
    # is gathered onto the matrix row order before any positional arithmetic.
    peak_keys <- .assert_peak_rows_match(proj$peak_set, peak_mat)
    row_map   <- match(rownames(peak_mat), peak_keys)

    # All output datasets use the same explicitly scoped, validated baseline.
    # Cell depth is local, while peak accessibility is pooled over the reference.
    peak_sums <- reference$row_sums[rownames(peak_mat)]
    cell_depth <- BPCells::matrix_stats(peak_mat, col_stats = "mean")$col_stats["mean", ] *
                    nrow(peak_mat)
    expectation <- peak_sums / sum(peak_sums)

    if (verbose) {
      message(sprintf("  Streaming t(M) %%*%% PeakMatrix (%d motifs x %d cells)...",
                       ncol(matches), ncol(peak_mat)))
    }

    # Observed motif x cell counts. The motif x cell result is dense and at
    # tutorial scale (~1k motifs x 100k cells x float64 ~ 800 MB) it fits in RAM.
    matches_aligned    <- matches[row_map, , drop = FALSE]
    observed           <- as.matrix(BPCells::t(matches_aligned) %*% peak_mat)
    motif_exp_per_peak <- as.numeric(BPCells::t(matches_aligned) %*% expectation)
    expected <- outer(motif_exp_per_peak, cell_depth)
    obs_dev  <- (observed - expected) / expected

    if (verbose) {
      message(sprintf("  Welford accumulation over %d background iterations...",
                       ncol(bgd)))
    }
    # Welford online mean/variance over background iterations bounds RAM to
    # two motif x cell accumulators instead of materializing the full 3D
    # iteration array.
    mean_acc <- matrix(0, nrow = ncol(matches), ncol = ncol(peak_mat))
    m2_acc   <- matrix(0, nrow = ncol(matches), ncol = ncol(peak_mat))

    for (k in seq_len(ncol(bgd))) {
      # Permute in peak_set space, where bgd's indices live, then gather onto the
      # matrix row order.
      M_k <- .permute_matches(matches, bgd[, k])[row_map, , drop = FALSE]
      obs_k <- as.matrix(BPCells::t(M_k) %*% peak_mat)
      motif_exp_k <- as.numeric(BPCells::t(M_k) %*% expectation)
      exp_k <- outer(motif_exp_k, cell_depth)
      dev_k <- (obs_k - exp_k) / exp_k

      delta    <- dev_k - mean_acc
      mean_acc <- mean_acc + delta / k
      m2_acc   <- m2_acc   + delta * (dev_k - mean_acc)
    }
    sd_sampled <- sqrt(m2_acc / (ncol(bgd) - 1))

    deviations <- obs_dev - mean_acc
    z          <- deviations / sd_sampled

    dimnames(deviations) <- list(colnames(matches), colnames(peak_mat))
    dimnames(z)          <- dimnames(deviations)

    dev_path <- file.path(proj$dir, "datasets", ds, "matrices", dev_name)
    z_path   <- file.path(proj$dir, "datasets", ds, "matrices", z_name)
    dir.create(dirname(dev_path), recursive = TRUE, showWarnings = FALSE)
    if (overwrite) {
      unlink(dev_path, recursive = TRUE)
      unlink(z_path,   recursive = TRUE)
    }
    dev_iter <- BPCells::write_matrix_dir(
      as(deviations, "IterableMatrix"), dev_path, compress = TRUE
    )
    z_iter <- BPCells::write_matrix_dir(
      as(z, "IterableMatrix"), z_path, compress = TRUE
    )

    proj$datasets[[ds]]$matrices[[dev_name]] <- dev_iter
    proj$datasets[[ds]]$matrices[[z_name]]   <- z_iter

    if (verbose) {
      message(sprintf("  Stored '%s' and '%s' on dataset '%s'",
                       dev_name, z_name, ds))
    }
  }
  proj
}

########################################################################
# get_var_deviations()
########################################################################

#' Rank motifs by cross-cell variance of z-scores
#'
#' @param proj (MarchRProject)
#' @param matrix_name (character) Base name (e.g., `"Motif"` for `MotifZScore`).
#'   Default `"Motif"`.
#' @param dataset_name (character or NULL) Dataset to inspect. Auto-selects
#'   the only dataset with the requested assay; errors on ambiguity.
#' @param n (integer) Top-N rows to return. Default 25 (matches ArchR).
#' @param ... Unused.
#' @return `tibble` with columns `name`, `variance`, `rank`.
#' @details Equivalent to ArchR's `getVarDeviations()`.
#' @name get_var_deviations
NULL

#' @export
#' @noRd
get_var_deviations <- function(proj, ...) {
  UseMethod("get_var_deviations")
}

#' @rdname get_var_deviations
#' @export
get_var_deviations.MarchRProject <- function(
  proj,
  matrix_name  = "Motif",
  dataset_name = NULL,
  n            = 25L,
  ...
) {
  assert_for(proj, "MarchRProject")
  z_name <- paste0(matrix_name, "ZScore")

  candidates <- names(proj$datasets)[
    vapply(proj$datasets, function(ds) z_name %in% names(ds$matrices), logical(1))
  ]
  if (length(candidates) == 0L) {
    rlang::abort(sprintf(
      "No dataset has assay '%s'. Run add_deviations_matrix(matrix_name = '%s') first.",
      z_name, matrix_name
    ))
  }
  if (is.null(dataset_name)) {
    if (length(candidates) > 1L) {
      rlang::abort(sprintf(
        "Multiple datasets have '%s'. Pass dataset_name. Candidates: %s",
        z_name, paste(candidates, collapse = ", ")
      ))
    }
    dataset_name <- candidates[1]
  }

  z_mat <- proj$datasets[[dataset_name]]$matrices[[z_name]]
  row_vars <- BPCells::matrix_stats(z_mat, row_stats = "variance")$row_stats["variance", ]

  out <- tibble::tibble(name = names(row_vars), variance = row_vars)
  out <- out[order(out$variance, decreasing = TRUE), ]
  out$rank <- seq_len(nrow(out))
  out <- out[seq_len(min(n, nrow(out))), ]
  out
}
