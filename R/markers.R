# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

#################
# MarkerResult Class Definition
#################

#' MarkerResult S3 class
#'
#' Lightweight container for marker feature results, following the
#' \code{DimReduction} constructor pattern. Holds statistical results,
#' the matrix used for testing, group assignments, and parameters.
#'
#' @param results (tibble) Statistical results with columns: \code{foreground},
#'   \code{background}, \code{feature}, \code{p_val_raw}, \code{foreground_mean},
#'   \code{background_mean}, \code{p_val_adj}, \code{log2_fc}.
#' @param matrix (IterableMatrix) The (possibly normalized) matrix used for testing.
#' @param groups (named character) Cell-to-group mapping used for testing.
#' @param params (list) Parameters used for the computation: \code{assay_name},
#'   \code{method}, \code{bias}, \code{scale_to}.
#'
#' @return A \code{MarkerResult} object.
#' @export
MarkerResult <- function(results, matrix, groups, params = list()) {
  structure(list(
    results = results,
    matrix  = matrix,
    groups  = groups,
    params  = params
  ), class = "MarkerResult")
}

#' @export
print.MarkerResult <- function(x, ...) {
  n_groups <- length(unique(x$results$foreground))
  n_features <- length(unique(x$results$feature))
  assay <- x$params$assay_name %||% "unknown"
  method <- x$params$method %||% "unknown"
  cat(sprintf(
    "MarkerResult: %d groups, %d features (%s, %s)\n",
    n_groups, n_features, assay, method
  ))
}

#' @export
as.data.frame.MarkerResult <- function(x, ...) {
  as.data.frame(x$results)
}

#################
# add_marker_features() method definition
#################

#' Compute and store marker features
#'
#' Performs differential testing to identify features enriched in each cell
#' group. Supports bias-matched background selection (matching ArchR's
#' \code{getMarkerFeatures()}) and pre-test normalization. Works on any
#' matrix assay (GeneScoreMatrix, TileMatrix, PeakMatrix, RNA, etc.).
#'
#' @param proj (MarchRProject or IterableMatrix) Object containing the matrix
#'   to test. For the default method, pass a matrix directly.
#' @param group_by (character or named vector) How to define cell groups.
#'   Can be a column name in cell metadata or a named character/factor vector.
#'   For the default method, must be a named character vector.
#' @param assay_name (character) Name of the matrix assay to use. Uses smart
#'   selection if not specified. Also used as the storage key in
#'   \code{proj$marker_results}.
#' @param method (character) Statistical test: \code{"wilcoxon"}. Default
#'   \code{"wilcoxon"}.
#' @param p_adjust_method (character) p-value adjustment method passed to
#'   \code{p.adjust()}. Default \code{"BH"}.
#' @param bias (character or NULL) Bias variable expressions evaluated against
#'   cell metadata. Default \code{c("TSSEnrichment", "log10(nFrags)")}. Set to
#'   \code{NULL} for one-vs-all (no bias matching).
#' @param k (integer) KNN neighbors for bias matching. Default 100L.
#' @param max_cells (integer) Max foreground cells per group. Default 500L.
#' @param buffer_ratio (numeric) Min fraction of foreground with matched
#'   backgrounds. Default 0.8.
#' @param norm_by (character or NULL) Per-cell normalization: \code{NULL}
#'   (colSums), a metadata column, or \code{"none"}. Default NULL.
#' @param scale_to (numeric) Column-sum normalization target. Default 1e4.
#' @param knn_method (function) BPCells KNN method. Default \code{knn_hnsw()}.
#' @param seed (integer) Random seed. Default 1L.
#' @param verbose (logical) Print progress. Default TRUE.
#' @param overwrite (logical) If TRUE, overwrite existing marker result for
#'   this assay. Default FALSE. (MarchRProject method only.)
#' @param dataset_names (character) Datasets to include. Default all.
#'   (MarchRProject method only.)
#' @param ... Additional arguments passed to methods.
#'
#' @return For the default method: a \code{\link{MarkerResult}} object.
#'   For MarchRProject: the project with the result stored in
#'   \code{proj$marker_results[[assay_name]]}.
#'
#' @details
#' This function wraps \code{BPCells::marker_features()} and adds bias-matched
#' background selection, normalization, p-value adjustment, and log2 fold change.
#'
#' \strong{ArchR correspondence}: Replaces ArchR's \code{getMarkerFeatures()}.
#'
#' @seealso
#' \code{\link{get_marker_features}} for retrieving stored results
#' \code{\link{plot_marker_heatmap}} for plotting
#' \code{\link{MarkerResult}} for the result class
#'
#' @name add_marker_features
NULL

#' @export
#' @noRd
add_marker_features <- function(
  proj,
  group_by,
  assay_name = character(0),
  method = "wilcoxon",
  p_adjust_method = "BH",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  k = 100L,
  max_cells = 500L,
  buffer_ratio = 0.8,
  norm_by = NULL,
  scale_to = 1e4,
  knn_method = knn_hnsw(),
  seed = 1L,
  verbose = TRUE,
  ...
) {
  UseMethod("add_marker_features")
}

#' @rdname add_marker_features
#' @param cell_metadata (data.frame or NULL) Cell metadata for bias matching.
#'   Required when \code{bias} is not NULL. Rownames must be cell names.
#' @export
add_marker_features.default <- function(
  proj,
  group_by,
  cell_metadata = NULL,
  method = "wilcoxon",
  p_adjust_method = "BH",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  k = 100L,
  max_cells = 500L,
  buffer_ratio = 0.8,
  norm_by = NULL,
  scale_to = 1e4,
  knn_method = knn_hnsw(),
  seed = 1L,
  verbose = TRUE,
  ...
) {
  mat <- proj
  groups <- group_by

  if (is.null(bias)) {
    result <- BPCells::marker_features(mat, groups, method = method)
    result <- .annotate_markers(result, p_adjust_method)
    return(MarkerResult(
      results = result,
      matrix = mat,
      groups = groups,
      params = list(method = method, bias = NULL, scale_to = scale_to)
    ))
  }

  assertthat::assert_that(!is.null(cell_metadata),
    msg = "cell_metadata is required when bias is not NULL.")
  assertthat::assert_that(is.function(knn_method),
    msg = "knn_method must be a function (e.g., knn_hnsw()).")

  if (verbose) message("Matching bias cell groups...")

  cells_with_groups <- intersect(names(groups), rownames(cell_metadata))
  cell_metadata <- cell_metadata[cells_with_groups, , drop = FALSE]
  groups <- groups[cells_with_groups]

  match_obj <- .match_bias_cell_groups(
    cell_metadata = cell_metadata,
    groups = groups,
    bias = bias,
    k = as.integer(k),
    max_cells = as.integer(max_cells),
    buffer_ratio = buffer_ratio,
    knn_method = knn_method,
    seed = as.integer(seed)
  )

  # Compute per-cell normalization factors (lazy via multiply_cols)
  norm_factors <- NULL
  if (is.null(norm_by) || !identical(norm_by, "none")) {
    if (!is.null(norm_by) && norm_by %in% colnames(cell_metadata)) {
      vals <- cell_metadata[[norm_by]]
      names(vals) <- rownames(cell_metadata)
      norm_factors <- stats::median(vals) / vals
    } else {
      norm_factors <- scale_to / BPCells::colSums(mat)
    }
  }

  if (!is.null(norm_factors)) {
    mat <- BPCells::multiply_cols(mat, norm_factors[colnames(mat)])
  }

  use_groups <- names(match_obj)
  if (verbose) message(sprintf("Testing %d groups with bias-matched backgrounds...", length(use_groups)))

  results <- lapply(use_groups, function(grp) {
    fg_cells <- match_obj[[grp]]$fg_cells
    bg_cells <- match_obj[[grp]]$bg_cells

    if (length(fg_cells) == 0 || length(bg_cells) == 0) {
      if (verbose) message(sprintf("  Skipping group '%s': insufficient matched cells", grp))
      return(NULL)
    }

    if (verbose) {
      message(sprintf("  Group '%s': %d fg, %d bg cells", grp, length(fg_cells), length(bg_cells)))
    }

    all_cells <- c(fg_cells, bg_cells)
    sub_groups <- stats::setNames(
      c(rep(grp, length(fg_cells)), rep("background", length(bg_cells))),
      all_cells
    )

    sub_result <- BPCells::marker_features(mat[, all_cells], sub_groups, method = method)
    sub_result[sub_result$foreground == grp, ]
  })

  result <- dplyr::bind_rows(results)
  result <- .annotate_markers(result, p_adjust_method)

  MarkerResult(
    results = result,
    matrix = mat,
    groups = groups,
    params = list(method = method, bias = bias, scale_to = scale_to)
  )
}

#' @rdname add_marker_features
#' @export
add_marker_features.MarchRProject <- function(
  proj,
  group_by,
  assay_name = character(0),
  dataset_names = character(0),
  method = "wilcoxon",
  p_adjust_method = "BH",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  k = 100L,
  max_cells = 500L,
  buffer_ratio = 0.8,
  norm_by = NULL,
  scale_to = 1e4,
  knn_method = knn_hnsw(),
  seed = 1L,
  verbose = TRUE,
  overwrite = FALSE,
  ...
) {
  assay_name <- select_assay_name(proj, assay_name)
  dataset_names <- select_dataset_names(proj, dataset_names = dataset_names)

  # Overwrite guard
  if (!overwrite && assay_name %in% names(proj$marker_results)) {
    rlang::abort(sprintf(
      "Marker result '%s' already exists. Use overwrite = TRUE to replace it.",
      assay_name
    ))
  }

  available_dsets <- purrr::keep(dataset_names, function(ds) {
    assay_name %in% get_assay_names(proj$datasets[[ds]])
  })
  matrices <- purrr::map(available_dsets, function(ds) {
    get_matrix(proj, dataset_name = ds, assay_name = assay_name)
  })
  names(matrices) <- available_dsets
  all_groups <- purrr::map(available_dsets, function(ds) {
    .resolve_groups(proj$datasets[[ds]], group_by)
  }) %>% unlist()

  assertthat::assert_that(
    length(matrices) > 0,
    msg = sprintf("No datasets contain assay '%s'.", assay_name)
  )

  if (length(matrices) == 1) {
    combined_mat <- matrices[[1]]
  } else {
    assertthat::assert_that(
      all(unlist(validate_assay_alignment(proj, assay_name))),
      msg = "Assays must be aligned across datasets. Run align_assays() first."
    )
    combined_mat <- do.call(cbind, matrices)
  }

  combined_metadata <- if (!is.null(bias)) {
    do.call(rbind, purrr::map(available_dsets, function(ds) {
      .collect_bias_metadata_dataset(proj$datasets[[ds]])
    }))
  } else {
    NULL
  }

  marker_result <- add_marker_features.default(
    proj = combined_mat,
    group_by = all_groups,
    cell_metadata = combined_metadata,
    method = method,
    p_adjust_method = p_adjust_method,
    bias = bias,
    k = k,
    max_cells = max_cells,
    buffer_ratio = buffer_ratio,
    norm_by = norm_by,
    scale_to = scale_to,
    knn_method = knn_method,
    seed = seed,
    verbose = verbose
  )

  # Record assay name in params
  marker_result$params$assay_name <- assay_name

  proj$marker_results[[assay_name]] <- marker_result
  return(proj)
}

#################
# Bias metadata helpers
#################

#' Merge QC fragment metrics into cell metadata for bias matching
#'
#' QC metrics (TSSEnrichment, nFrags) live in qc_frags, not cell_metadata.
#' This helper merges them so bias expressions can resolve during
#' .match_bias_cell_groups.
#' @keywords internal
#' @noRd
.collect_bias_metadata_dataset <- function(dataset) {
  md <- get_cell_metadata(dataset)
  cells <- cell_names(dataset)

  for (qc_raw in dataset$qc_frags) {
    qc_df <- as.data.frame(qc_raw)
    if ("cellName" %in% colnames(qc_df)) {
      rownames(qc_df) <- qc_df$cellName
      qc_df$cellName <- NULL
    }
    qc_df <- qc_df[intersect(rownames(qc_df), cells), , drop = FALSE]
    if (nrow(qc_df) == 0) next

    if (is.null(md)) {
      md <- qc_df
    } else {
      new_cols <- setdiff(colnames(qc_df), colnames(md))
      common <- intersect(rownames(md), rownames(qc_df))
      if (length(new_cols) > 0 && length(common) > 0) {
        md[common, new_cols] <- qc_df[common, new_cols, drop = FALSE]
      }
    }
  }
  md
}

#################
# Bias-matched background selection
#################

#' KNN-based bias-matched background selection (ArchR's .matchBiasCellGroups)
#' @keywords internal
#' @noRd
.match_bias_cell_groups <- function(
  cell_metadata,
  groups,
  bias,
  k = 100L,
  max_cells = 500L,
  buffer_ratio = 0.8,
  knn_method = knn_hnsw(),
  seed = 1L
) {
  set.seed(seed)
  cell_metadata <- as.data.frame(cell_metadata)

  bias_values <- lapply(bias, function(expr) {
    eval(parse(text = expr), envir = cell_metadata)
  })
  bias_mat <- do.call(cbind, bias_values)
  rownames(bias_mat) <- rownames(cell_metadata)

  # Quantile-normalize each bias dimension to [0,1] so all contribute equally
  bias_mat_q <- apply(bias_mat, 2, function(v) trunc(rank(v)) / length(v))
  rownames(bias_mat_q) <- rownames(cell_metadata)

  use_groups <- sort(unique(groups))
  all_cell_names <- names(groups)
  group_counts <- table(groups)
  group_probs <- group_counts / sum(group_counts)

  match_list <- lapply(use_groups, function(grp) {
    fg_names <- all_cell_names[groups == grp]
    if (length(fg_names) > max_cells) fg_names <- sample(fg_names, max_cells)

    bg_names_pool <- all_cell_names[groups != grp]

    # Background group proportions (exclude foreground, renormalize)
    bg_probs <- group_probs[setdiff(names(group_probs), grp)]
    bg_probs <- bg_probs / sum(bg_probs)

    min_total <- min(length(fg_names), floor(length(fg_names) * buffer_ratio))
    target_per_group <- floor(min_total * bg_probs)

    k_use <- min(k, length(bg_names_pool))
    if (k_use < 1) return(list(fg_cells = fg_names, bg_cells = character(0)))

    # Strip rownames to avoid BPCells knn bug when data/query differ in size
    bg_bias <- unname(bias_mat_q[bg_names_pool, , drop = FALSE])
    fg_bias <- unname(bias_mat_q[fg_names, , drop = FALSE])
    knn_idx <- knn_method(data = bg_bias, query = fg_bias)$idx

    # Walk foreground cells in random order, picking one bias-matched
    # background cell per foreground cell while maintaining group proportions
    sx <- sample(seq_len(nrow(knn_idx)))
    selected_fg <- character(0)
    selected_bg <- character(0)
    remaining <- target_per_group
    remaining[remaining <= 0] <- Inf

    for (it in sx) {
      if (length(selected_bg) >= min_total || all(is.infinite(remaining))) break

      for (j in seq_len(ncol(knn_idx))) {
        bg_cell <- bg_names_pool[knn_idx[it, j]]
        group_slot <- match(groups[bg_cell], names(remaining))

        if (is.na(group_slot) || is.infinite(remaining[group_slot])) next
        if (bg_cell %in% selected_bg) next

        selected_fg <- c(selected_fg, fg_names[it])
        selected_bg <- c(selected_bg, bg_cell)
        remaining[group_slot] <- remaining[group_slot] - 1
        if (remaining[group_slot] <= 0) remaining[group_slot] <- Inf
        break
      }
    }

    list(fg_cells = selected_fg, bg_cells = selected_bg)
  })
  names(match_list) <- use_groups
  match_list
}


#################
# Group resolution and annotation helpers
#################

#' @keywords internal
#' @noRd
.resolve_groups <- function(proj, group_by) {
  if (length(group_by) == 1 && is.character(group_by) && is.null(names(group_by))) {
    # group_by is a metadata column name
    metadata <- get_cell_metadata(proj)
    assertthat::assert_that(
      !is.null(metadata),
      msg = "Cell metadata is NULL. Add metadata before using column name for group_by."
    )
    assertthat::assert_that(
      group_by %in% colnames(metadata),
      msg = sprintf("Column '%s' not found in cell metadata.", group_by)
    )
    groups <- metadata[[group_by]]
    names(groups) <- rownames(metadata)
  } else {
    # group_by is a vector of group labels
    groups <- group_by
  }

  # Drop cells without group assignments to avoid NA propagation in statistical tests
  groups <- groups[!is.na(groups)]

  assertthat::assert_that(
    length(groups) > 0,
    msg = "group_by must result in at least one cell with a group assignment."
  )

  return(groups)
}

#' Add adjusted p-values and log2 fold change to marker results
#' @keywords internal
#' @noRd
.annotate_markers <- function(result, p_adjust_method = "BH") {
  result %>%
    dplyr::mutate(
      p_val_adj = stats::p.adjust(p_val_raw, method = p_adjust_method),
      log2_fc = log2((foreground_mean + 1e-4) / (background_mean + 1e-4))
    )
}

#################
# get_marker_features() — retrieval
#################

#' Retrieve stored marker feature results
#'
#' @param proj (MarchRProject) Project with stored marker results.
#' @param assay_name (character) Name of the marker result to retrieve.
#'   Uses smart selection when only one result exists.
#'
#' @return A \code{\link{MarkerResult}} object.
#'
#' @seealso \code{\link{add_marker_features}} for computing markers
#' @export
get_marker_features <- function(proj, assay_name = character(0)) {
  assert_that(inherits(proj, "MarchRProject"))

  if (length(proj$marker_results) == 0) {
    rlang::abort("No marker results found. Run add_marker_features() first.")
  }

  if (length(assay_name) == 0) {
    if (length(proj$marker_results) == 1) {
      assay_name <- names(proj$marker_results)[1]
    } else {
      rlang::abort(sprintf(
        "Multiple marker results found: %s. Specify assay_name.",
        paste(names(proj$marker_results), collapse = ", ")
      ))
    }
  }

  assertthat::assert_that(
    assay_name %in% names(proj$marker_results),
    msg = sprintf(
      "Marker result '%s' not found. Available: %s",
      assay_name,
      paste(names(proj$marker_results), collapse = ", ")
    )
  )

  proj$marker_results[[assay_name]]
}


#################
# plot_marker_heatmap() — MarkerResult-based heatmap
#################

#' Plot a heatmap of marker features
#'
#' Creates a heatmap of marker features across cell groups, following the
#' ArchR \code{plotMarkerHeatmap()} pattern. Columns are **per-group means**
#' (not individual cells). Values are column-normalized, log2-transformed,
#' and row z-scored. The matrix and group assignments are read directly from
#' the \code{MarkerResult} returned by \code{add_marker_features()}.
#'
#' @param marker_result (MarkerResult) Output from \code{add_marker_features()}
#'   or \code{get_marker_features()}. Provides the matrix, group assignments,
#'   and statistical results internally.
#' @param features (character; optional) Specific features to plot. If NULL,
#'   uses \code{n_top} features per group filtered by \code{p_val_cutoff} and
#'   \code{log2_fc_cutoff}.
#' @param n_top (integer) Number of top markers per group to include.
#'   Default is 10. Ignored if \code{features} is provided.
#' @param p_val_cutoff (numeric) Maximum adjusted p-value for inclusion.
#'   Default is 0.01.
#' @param log2_fc_cutoff (numeric) Minimum log2FC for inclusion.
#'   Default is 0.5.
#' @param log2_norm (logical) Whether to log2-transform values after
#'   normalizing columns to \code{scale_to}. Default is TRUE.
#' @param scale_to (numeric) Column-sum normalization target before log2.
#'   Default is 10000.
#' @param scale_rows (logical) Whether to z-score rows. Default is TRUE.
#' @param limits (numeric) Color scale limits for z-scored values.
#'   Default is \code{c(-2, 2)}.
#' @param pal (character) Color palette name for the heatmap body.
#'   Default is \code{"solarExtra"}. Passed to \code{palette_continuous()}.
#' @param cluster_cols (logical) Whether to cluster columns.
#'   Default is TRUE.
#' @param label_markers (character; optional) Feature names to label on the
#'   heatmap. If NULL, labels top markers per group.
#' @param return_matrix (logical) If TRUE, returns the processed matrix
#'   instead of plotting. Default is FALSE.
#' @param draw (logical) If TRUE (default), draw the heatmap immediately
#'   (matching ArchR behavior). If FALSE, return the Heatmap object for
#'   manual composition.
#' @param show_dend (logical) Whether to show the row dendrogram (clusters).
#'   Default is TRUE.
#' @param pdf_path (character; optional) If provided, saves the heatmap to
#'   a PDF file at this path instead of plotting to the current device.
#'   Width and height are auto-sized based on the matrix dimensions.
#'
#' @return A \code{ComplexHeatmap::Heatmap} object (invisibly if
#'   \code{draw = TRUE}), or a matrix if \code{return_matrix = TRUE}.
#'
#' @details
#' \strong{ArchR correspondence}: This function corresponds to ArchR's
#' \code{plotMarkerHeatmap()}. Key differences:
#' \itemize{
#'   \item MarchR marker results are tibbles (not SummarizedExperiment)
#'   \item Cutoffs are passed as numeric parameters (not string expressions)
#'   \item MarchR aggregates to group means internally; ArchR stores them
#'     in the SummarizedExperiment
#' }
#'
#' The default palette for GeneScoreMatrix is \code{"blueYellow"}; for other
#' matrices use \code{"solarExtra"}.
#'
#' @seealso
#' \code{\link{add_marker_features}} for computing markers
#' \code{\link{get_marker_features}} for retrieving stored results
#' \code{\link{palette_continuous}} for available palettes
#'
#' @export
plot_marker_heatmap <- function(
  marker_result,
  features = NULL,
  n_top = 10L,
  p_val_cutoff = 0.01,
  log2_fc_cutoff = 0.5,
  log2_norm = TRUE,
  scale_to = 1e4,
  scale_rows = TRUE,
  limits = c(-2, 2),
  pal = "solarExtra",
  cluster_cols = TRUE,
  label_markers = NULL,
  return_matrix = FALSE,
  draw = TRUE,
  show_dend = TRUE,
  pdf_path = NULL
) {
  assert_for(marker_result, "MarkerResult")

  mat <- marker_result$matrix
  groups <- marker_result$groups
  results_tbl <- marker_result$results

  # If no explicit feature list, pick top significant markers per group
  if (is.null(features)) {
    sig <- results_tbl %>%
      dplyr::filter(p_val_adj < p_val_cutoff, log2_fc > log2_fc_cutoff) %>%
      dplyr::group_by(foreground) %>%
      dplyr::arrange(p_val_adj) %>%
      dplyr::slice_head(n = as.integer(n_top)) %>%
      dplyr::ungroup()
    features <- unique(sig$feature)
  }

  assert_that(
    length(features) > 0,
    msg = "No features to plot. Try relaxing p_val_cutoff or log2_fc_cutoff."
  )

  # Restrict to features present in the matrix
  available <- features[features %in% rownames(mat)]
  assert_that(
    length(available) > 0,
    msg = "None of the selected features are found in the matrix rownames."
  )
  features <- available

  # Only use cells that have both a group label and matrix data
  cells_with_groups <- names(groups)
  cells_in_mat <- colnames(mat)
  common_cells <- intersect(cells_with_groups, cells_in_mat)
  assert_that(
    length(common_cells) > 0,
    msg = "No overlap between group-assigned cells and matrix columns."
  )

  # Aggregate to per-group mean matrix (features x groups).
  # ArchR's seMarker stores assays(seMarker)[["Mean"]] which is already
  # group-aggregated. MarchR computes this from the raw cell matrix.
  cell_groups <- groups[common_cells]
  unique_groups <- sort(unique(cell_groups))

  # Compute per-group mean expression for each feature (produces features x groups matrix)
  mean_mat <- purrr::map(unique_groups, function(grp) {
    grp_cells <- common_cells[cell_groups == grp]
    Matrix::rowMeans(mat[features, grp_cells, drop = FALSE])
  }) %>% do.call(cbind, .)
  colnames(mean_mat) <- unique_groups
  rownames(mean_mat) <- features

  # Column-normalize and log2 transform (matches ArchR exactly):
  # log2(t(t(mat)/colSums(mat)) * scaleTo + 1)
  if (log2_norm) {
    col_sums <- colSums(mean_mat)
    col_sums[col_sums == 0] <- 1
    mean_mat <- log2(t(t(mean_mat) / col_sums * scale_to) + 1)
  }

  # Row z-score (matches ArchR: sweep(mat - rowMeans(mat), 1, rowSds(mat), `/`))
  if (scale_rows) {
    row_means <- rowMeans(mean_mat)
    row_sds <- apply(mean_mat, 1, stats::sd)
    row_sds[row_sds == 0] <- 1
    mean_mat <- (mean_mat - row_means) / row_sds
  }

  # Clip to limits (matches ArchR)
  if (!is.null(limits)) {
    mean_mat[mean_mat > max(limits)] <- max(limits)
    mean_mat[mean_mat < min(limits)] <- min(limits)
  }

  # Drop constant features that would produce NaN z-scores
  row_vars <- apply(mean_mat, 1, stats::var)
  keep <- !is.na(row_vars) & row_vars != 0
  mean_mat <- mean_mat[keep, , drop = FALSE]
  features <- features[keep]

  if (nrow(mean_mat) == 0) {
    stop("No features with non-zero variance to plot. ",
         "Try relaxing p_val_cutoff or log2_fc_cutoff.")
  }

  if (return_matrix) {
    return(mean_mat)
  }

  # ComplexHeatmap and circlize are optional deps — give install instructions if missing
  if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) {
    stop("Package 'ComplexHeatmap' is required for marker heatmaps. ",
         "Install with: BiocManager::install('ComplexHeatmap')")
  }
  if (!requireNamespace("circlize", quietly = TRUE)) {
    stop("Package 'circlize' is required for marker heatmaps. ",
         "Install with: install.packages('circlize')")
  }

  # Transpose: ArchR displays groups (clusters) as rows, features as columns.
  # mean_mat is currently features x groups; transpose to groups x features.
  plot_mat <- t(mean_mat)

  # Build color function (matches ArchR: rescale 0-1, map to palette)
  colors <- palette_continuous(pal, n = 100)
  mat_min <- min(plot_mat)
  mat_max <- max(plot_mat)
  if (mat_min == mat_max) {
    mat_max <- mat_min + 1
  }
  # Rescale to 0-1 for color mapping (matches ArchR .ArchRHeatmap)
  scaled_mat <- (plot_mat - mat_min) / (mat_max - mat_min)
  breaks <- seq(0, 1, length.out = length(colors))
  col_fun <- circlize::colorRamp2(breaks, colors)

  # Use cluster-prefixed row names to match ArchR's heatmap labels
  row_labels <- paste0("C", unique_groups)
  rownames(scaled_mat) <- row_labels

  # Column labels: select which feature names to label (ArchR nLabel pattern)
  if (is.null(label_markers)) {
    sig <- results_tbl %>%
      dplyr::filter(p_val_adj < p_val_cutoff, log2_fc > log2_fc_cutoff) %>%
      dplyr::group_by(foreground) %>%
      dplyr::arrange(p_val_adj) %>%
      dplyr::slice_head(n = as.integer(min(n_top, 15L))) %>%
      dplyr::ungroup()
    label_markers <- unique(sig$feature)
  }
  label_markers <- label_markers[label_markers %in% colnames(scaled_mat)]
  label_idx <- which(colnames(scaled_mat) %in% label_markers)

  col_anno <- NULL
  if (length(label_idx) > 0) {
    col_anno <- ComplexHeatmap::HeatmapAnnotation(
      link = ComplexHeatmap::anno_mark(
        at = label_idx,
        labels = colnames(scaled_mat)[label_idx],
        labels_gp = grid::gpar(fontsize = 8),
        side = "top"
      ),
      which = "column"
    )
  }

  # Legend title includes feature count for quick reference
  heatmap_name <- if (scale_rows) {
    sprintf("Column Z-Scores\n%d features", ncol(scaled_mat))
  } else {
    sprintf("Expression\n%d features", ncol(scaled_mat))
  }

  ht <- ComplexHeatmap::Heatmap(
    matrix = as.matrix(scaled_mat),
    name = heatmap_name,
    col = col_fun,
    heatmap_legend_param = list(
      at = c(0, 1),
      labels = c(round(mat_min, 2), round(mat_max, 2)),
      color_bar = "continuous",
      legend_direction = "horizontal",
      legend_width = grid::unit(3, "cm")
    ),
    rect_gp = grid::gpar(col = NA),
    top_annotation = col_anno,
    show_column_names = FALSE,
    cluster_columns = TRUE,
    show_column_dend = FALSE,
    clustering_method_columns = "ward.D2",
    show_row_names = TRUE,
    row_names_side = "right",
    row_names_gp = grid::gpar(fontsize = 10),
    cluster_rows = cluster_cols,
    show_row_dend = show_dend,
    clustering_method_rows = "ward.D2",
    use_raster = FALSE
  )

  .draw_marker_heatmap(ht, draw, pdf_path,
                        n_features = ncol(scaled_mat),
                        n_groups = nrow(scaled_mat))
}


#' Draw or save a marker heatmap
#' @noRd
.draw_marker_heatmap <- function(ht, draw, pdf_path,
                                  n_features, n_groups) {
  do_draw <- function() {
    ComplexHeatmap::draw(
      ht,
      padding = grid::unit(c(15, 15, 15, 15), "mm"),
      heatmap_legend_side = "bot",
      annotation_legend_side = "bot"
    )
  }

  if (!is.null(pdf_path)) {
    pdf_width <- max(8, min(24, 4 + n_features * 0.06))
    pdf_height <- max(6, min(16, 3 + n_groups * 0.5))
    grDevices::pdf(pdf_path, width = pdf_width, height = pdf_height)
    on.exit(grDevices::dev.off(), add = TRUE)
    do_draw()
    return(invisible(ht))
  }

  if (draw) {
    do_draw()
    return(invisible(ht))
  }

  return(ht)
}
