########################################################################
# MarkerResult Class Definition
########################################################################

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

#' @method as.data.frame MarkerResult
#' @export
as.data.frame.MarkerResult <- function(x, ...) {
  as.data.frame(x$results)
}

########################################################################
# add_marker_features() method definition
########################################################################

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
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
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
  verbose = getOption("MarchR.verbose", FALSE),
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
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  mat <- proj
  groups <- group_by

  if (!is.null(bias)) {
    assertthat::assert_that(!is.null(cell_metadata),
      msg = "cell_metadata is required when bias is not NULL.")
    assertthat::assert_that(is.function(knn_method),
      msg = "knn_method must be a function (e.g., knn_hnsw()).")
  }

  if (verbose) {
    run <- .log_start("Marker features", sprintf(
      "%s x %s, %s, %s", .log_plural(nrow(mat), "feature"), .log_plural(ncol(mat), "cell"),
      .log_plural(length(unique(groups)), "group"),
      if (is.null(bias)) "one-vs-all" else paste("bias-matched on", toString(bias))
    ))
  }

  if (is.null(bias)) {
    t0 <- steady_clock_seconds_rcpp()
    result <- rlang::with_options(
      BPCells::marker_features(mat, groups, method = method),
      rlib_message_verbosity = "quiet"
    )
    result <- .annotate_markers(result, p_adjust_method)
    if (verbose) {
      .log_step(sprintf(
        "Tested %s across %s", .log_plural(nrow(mat), "feature"),
        .log_plural(length(unique(groups)), "group")
      ), since = t0)
      .log_finish(run, sprintf(
        "%s x %s marker table", .log_count(nrow(mat)), .log_count(length(unique(result$foreground)))
      ))
    }
    return(MarkerResult(
      results = result,
      matrix = mat,
      groups = groups,
      params = list(method = method, bias = NULL, scale_to = scale_to)
    ))
  }

  cells_with_groups <- intersect(names(groups), rownames(cell_metadata))
  cell_metadata <- cell_metadata[cells_with_groups, , drop = FALSE]
  groups <- groups[cells_with_groups]

  # Compute per-cell normalization factors (lazy via multiply_cols)
  norm_factors <- NULL
  if (is.null(norm_by) || !identical(norm_by, "none")) {
    if (!is.null(norm_by) && norm_by %in% colnames(cell_metadata)) {
      vals <- cell_metadata[[norm_by]]
      names(vals) <- rownames(cell_metadata)
      norm_factors <- stats::median(vals) / vals
    } else {
      if (!is.null(norm_by)) {
        rlang::warn(sprintf(
          "norm_by column '%s' not in cell metadata; normalized by column sums.", norm_by
        ))
      }
      t0 <- steady_clock_seconds_rcpp()
      norm_factors <- scale_to / BPCells::colSums(mat)
      if (verbose) {
        .log_step(sprintf(
          "Normalized %s to %s counts", .log_plural(ncol(mat), "cell"), .log_count(scale_to)
        ), since = t0)
      }
    }
  }

  if (!is.null(norm_factors)) {
    mat <- BPCells::multiply_cols(mat, norm_factors[colnames(mat)])
  }

  t0 <- steady_clock_seconds_rcpp()
  match_obj <- .match_bias_cell_groups(
    cell_metadata = cell_metadata,
    groups = groups,
    bias = bias,
    k = as.integer(k),
    max_cells = as.integer(max_cells),
    buffer_ratio = buffer_ratio,
    knn_method = partial_apply(knn_method, verbose = FALSE, .missing_args_error = FALSE),
    seed = as.integer(seed)
  )
  if (verbose) {
    .log_step(paste("Matched bias backgrounds for", .log_plural(length(match_obj), "group")), since = t0)
  }

  use_groups <- names(match_obj)

  results <- lapply(use_groups, function(grp) {
    fg_cells <- match_obj[[grp]]$fg_cells
    bg_cells <- match_obj[[grp]]$bg_cells

    if (length(fg_cells) == 0 || length(bg_cells) == 0) {
      if (verbose) .log_step(paste0(grp, ": no bias-matched background cells, skipped"))
      return(NULL)
    }

    t0 <- steady_clock_seconds_rcpp()
    all_cells <- c(fg_cells, bg_cells)
    sub_groups <- stats::setNames(
      c(rep(grp, length(fg_cells)), rep("background", length(bg_cells))),
      all_cells
    )

    sub_result <- rlang::with_options(
      BPCells::marker_features(mat[, all_cells], sub_groups, method = method),
      rlib_message_verbosity = "quiet"
    )
    sub_result <- sub_result[sub_result$foreground == grp, ]

    # Foreground and background hold equal cell counts (n) from the paired bias
    # matching, so the ArchR-equivalent fold change uses a 1/n mean-scale offset.
    sub_result$log2_fc <- .archr_log2fc(
      sub_result$foreground_mean, sub_result$background_mean, length(fg_cells)
    )
    if (verbose) {
      .log_step(sprintf(
        "%s: tested %s, %s vs %s cells", grp, .log_plural(nrow(sub_result), "feature"),
        .log_count(length(fg_cells)), .log_count(length(bg_cells))
      ), since = t0)
    }
    sub_result
  })

  result <- dplyr::bind_rows(results)
  result <- .annotate_markers(result, p_adjust_method)

  if (verbose) {
    .log_finish(run, sprintf(
      "%s x %s marker table", .log_count(nrow(mat)), .log_count(length(unique(result$foreground)))
    ))
  }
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
  verbose = getOption("MarchR.verbose", FALSE),
  overwrite = FALSE,
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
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

  if (verbose) {
    run <- .log_start("Marker features", sprintf(
      "'%s' (%s), %s, %s, %s, %s", assay_name, .log_plural(nrow(combined_mat), "feature"),
      .log_plural(length(available_dsets), "dataset"), .log_plural(ncol(combined_mat), "cell"),
      .log_plural(length(unique(all_groups)), "group"),
      if (is.null(bias)) "one-vs-all" else paste("bias-matched on", toString(bias))
    ))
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
  if (verbose) {
    .log_finish(run, sprintf(
      "added marker features '%s' (%s x %s)", assay_name, .log_plural(nrow(combined_mat), "feature"),
      .log_plural(length(unique(marker_result$results$foreground)), "group")
    ))
  }
  return(proj)
}

########################################################################
# Bias metadata helpers
########################################################################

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

########################################################################
# Bias-matched background selection
########################################################################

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
  bias_mat_q <- apply(bias_mat, 2, .get_quantiles)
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

    bg_bias <- bias_mat_q[bg_names_pool, , drop = FALSE]
    fg_bias <- bias_mat_q[fg_names, , drop = FALSE]
    knn_idx <- partial_apply(knn_method, k = k_use, .missing_args_error = FALSE)(
      data = bg_bias, query = fg_bias
    )$idx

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


########################################################################
# Group resolution and annotation helpers
########################################################################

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

#' ArchR-equivalent log2 fold change from per-cell group means
#'
#' ArchR computes log2((rowSums(mat1) + 1) / (rowSums(mat2) + 1)) with the
#' foreground and background holding equal cell counts (n). Summed counts equal
#' the per-cell mean times n, so this reconstructs the same statistic; the
#' effective pseudocount on the mean scale is 1/n.
#' @keywords internal
#' @noRd
.archr_log2fc <- function(foreground_mean, background_mean, n) {
  log2((foreground_mean * n + 1) / (background_mean * n + 1))
}

#' Add adjusted p-values and (when absent) log2 fold change to marker results
#'
#' Leaves an existing \code{log2_fc} column untouched so callers that already
#' computed an ArchR-equivalent fold change are not overwritten. Falls back to a
#' small mean-scale pseudocount only when no fold change is present.
#' @keywords internal
#' @noRd
.annotate_markers <- function(result, p_adjust_method = "BH") {
  result <- dplyr::mutate(
    result, p_val_adj = stats::p.adjust(p_val_raw, method = p_adjust_method)
  )
  if (!"log2_fc" %in% names(result)) {
    result <- dplyr::mutate(
      result, log2_fc = log2((foreground_mean + 1e-4) / (background_mean + 1e-4))
    )
  }
  result
}

########################################################################
# get_marker_features() — retrieval
########################################################################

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


########################################################################
# Marker heatmap data preparation (rendering in plotting.R)
########################################################################

#' Prepare normalized marker matrix for heatmap plotting
#' @noRd
.prepare_marker_matrix <- function(
  proj, assay_name, features, p_val_cutoff, log2_fc_cutoff,
  log2_norm, scale_to, scale_rows, limits
) {
  marker_result <- get_marker_features(proj, assay_name)
  mat <- marker_result$matrix
  groups <- marker_result$groups
  results_tbl <- marker_result$results

  # If no explicit feature list, use all features passing significance cutoffs
  if (is.null(features)) {
    sig <- results_tbl %>%
      dplyr::filter(p_val_adj < p_val_cutoff, log2_fc > log2_fc_cutoff)
    features <- unique(sig$feature)
  }

  assert_that(
    length(features) > 0,
    msg = "No features to plot. Try relaxing p_val_cutoff or log2_fc_cutoff."
  )

  available <- features[features %in% rownames(mat)]
  assert_that(
    length(available) > 0,
    msg = "None of the selected features are found in the matrix rownames."
  )
  features <- available

  cells_with_groups <- names(groups)
  common_cells <- intersect(cells_with_groups, colnames(mat))
  assert_that(
    length(common_cells) > 0,
    msg = "No overlap between group-assigned cells and matrix columns."
  )

  # Aggregate to per-group mean matrix (features x groups)
  cell_groups <- groups[common_cells]
  unique_groups <- sort(unique(cell_groups))

  mean_mat <- purrr::map(unique_groups, function(grp) {
    grp_cells <- common_cells[cell_groups == grp]
    Matrix::rowMeans(mat[features, grp_cells, drop = FALSE])
  }) %>% do.call(cbind, .)
  colnames(mean_mat) <- unique_groups
  rownames(mean_mat) <- features

  # Column-normalize and log2 transform
  if (log2_norm) {
    col_sums <- colSums(mean_mat)
    col_sums[col_sums == 0] <- 1
    mean_mat <- log2(t(t(mean_mat) / col_sums * scale_to) + 1)
  }

  # Row z-score
  if (scale_rows) {
    row_means <- rowMeans(mean_mat)
    row_sds <- apply(mean_mat, 1, stats::sd)
    row_sds[row_sds == 0] <- 1
    mean_mat <- (mean_mat - row_means) / row_sds
  }

  if (!is.null(limits)) {
    mean_mat[mean_mat > max(limits)] <- max(limits)
    mean_mat[mean_mat < min(limits)] <- min(limits)
  }

  # Drop constant features
  row_vars <- apply(mean_mat, 1, stats::var)
  keep <- !is.na(row_vars) & row_vars != 0
  mean_mat <- mean_mat[keep, , drop = FALSE]

  if (nrow(mean_mat) == 0) {
    rlang::abort("No features with non-zero variance. Try relaxing cutoffs.")
  }

  list(
    matrix = mean_mat,
    groups = unique_groups,
    results = results_tbl
  )
}

########################################################################
# Marker MA / Volcano plot data preparation
########################################################################

#' Build MA/Volcano plot data for one foreground group
#'
#' @keywords internal
#' @noRd
.build_marker_plot_data <- function(
  results, group, plot_as = c("volcano", "ma", "volcano_diff"),
  fdr_cutoff = 0.01, log2_fc_cutoff = 0.5
) {
  plot_as <- match.arg(plot_as)

  assertthat::assert_that(
    group %in% results$foreground,
    msg = sprintf("Group '%s' not found in marker results.", group)
  )
  g <- results[results$foreground == group, , drop = FALSE]

  # Significance mask (NA -> not significant), matching ArchR's cutOff semantics
  pass <- g$p_val_adj <= fdr_cutoff & abs(g$log2_fc) >= log2_fc_cutoff
  pass[is.na(pass)] <- FALSE

  # FDR floored away from zero so -log10 is finite
  fdr <- g$p_val_adj
  fdr[is.na(fdr)] <- 1

  # 3-way color: Up / Down among significant, everything else Not-Differential
  color <- ifelse(pass, "Differential", "Not-Differential")
  color[color == "Differential"] <-
    ifelse(g$log2_fc[color == "Differential"] > 0, "Up-Regulated", "Down-Regulated")

  # Symmetric, outlier-robust clip (ArchR: max(quantile(|.|, .999), 4) * 1.05)
  clip <- function(v) max(stats::quantile(abs(v), 0.999, na.rm = TRUE), 4) * 1.05

  mean_diff <- g$foreground_mean - g$background_mean
  n_up <- sum(color == "Up-Regulated")
  n_dn <- sum(color == "Down-Regulated")
  title <- sprintf(
    paste0("Number of features = %s\nNumber Up-Regulated = %s (%s Percent)\n",
           "Number Down-Regulated = %s (%s Percent)"),
    nrow(g), n_up, round(100 * n_up / nrow(g), 2), n_dn, round(100 * n_dn / nrow(g), 2)
  )

  out <- list(color = color, title = title, plot_as = plot_as)

  if (plot_as == "ma") {
    q <- clip(g$log2_fc)
    out$x <- log2((g$foreground_mean + g$background_mean) / 2 + 1)
    out$y <- g$log2_fc
    out$ylim <- c(-q, q)
    out$xlab <- "Log2 Mean"
    out$ylab <- "Log2 Fold Change"
  } else if (plot_as == "volcano") {
    q <- clip(g$log2_fc)
    out$x <- g$log2_fc
    out$y <- -log10(pmax(fdr, .Machine$double.xmin))
    out$xlim <- c(-q, q)
    out$xlab <- "Log2 Fold Change"
    out$ylab <- "-Log10 FDR"
  } else { # volcano_diff
    q <- clip(mean_diff)
    out$x <- mean_diff
    out$y <- -log10(pmax(fdr, .Machine$double.xmin))
    out$xlim <- c(-q, q)
    out$xlab <- "Mean Difference"
    out$ylab <- "-Log10 FDR"
  }
  out
}
