# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

#' Identify marker features across cell groups
#'
#' Performs one-vs-all differential testing to identify features that are
#' enriched in each cell group compared to all other cells. Works on any
#' matrix assay (GeneScoreMatrix, TileMatrix, PeakMatrix, RNA, etc.).
#'
#' @param proj (MarchRProject or MarchRDataset) Object containing the matrix
#'   to test.
#' @param group_by (character or named vector) How to define cell groups.
#'   Can be:
#'   \itemize{
#'     \item A column name in cell metadata to use for grouping
#'     \item A named character/factor vector where names are cell names and
#'       values are group labels
#'   }
#' @param assay_name (character) Name of the matrix assay to use for testing.
#'   Uses smart selection if not specified.
#' @param method (character) Statistical test method. Currently supports
#'   `"wilcoxon"` (Wilcoxon rank-sum / Mann-Whitney U test). Default is
#'   `"wilcoxon"`.
#' @param p_adjust_method (character) Method for p-value adjustment. Passed to
#'   `p.adjust()`. Default is `"BH"` (Benjamini-Hochberg).
#' @param ... Additional arguments passed to methods.
#'
#' @return A tibble with columns:
#'   \itemize{
#'     \item `foreground`: Group ID used as the foreground
#'     \item `background`: Group ID used as background (NA for one-vs-all)
#'     \item `feature`: Feature ID
#'     \item `p_val_raw`: Unadjusted p-value
#'     \item `foreground_mean`: Mean value in the foreground group
#'     \item `background_mean`: Mean value in the background group
#'     \item `p_val_adj`: Adjusted p-value (added by MarchR)
#'     \item `log2_fc`: Log2 fold change (added by MarchR)
#'   }
#'
#' @details
#' This function wraps `BPCells::marker_features()` and adds p-value adjustment
#' and log2 fold change computation. For each group, it tests whether features
#' are differentially accessible/expressed compared to all other cells
#' (one-vs-all testing).
#'
#' The Wilcoxon rank-sum test is a non-parametric test that does not assume
#' normality, making it suitable for sparse single-cell data. This is the
#' same approach used by ArchR's `getMarkerFeatures()` and Seurat's
#' `FindAllMarkers()`.
#'
#' **ArchR correspondence**: This function corresponds to ArchR's
#' `getMarkerFeatures()`. Note that ArchR additionally supports bias-matched
#' background selection via KNN in a multi-dimensional bias space (e.g.,
#' log10(nFrags), TSS enrichment). The current MarchR implementation uses
#' simple one-vs-all comparison.
#'
#' @seealso
#' \code{\link{get_markers}} for extracting significant markers from the result
#' \code{BPCells::marker_features} for the underlying implementation
#'
#' @name get_marker_features
NULL

#' @export
#' @noRd
get_marker_features <- function(
  proj,
  group_by,
  assay_name = character(0),
  method = "wilcoxon",
  p_adjust_method = "BH",
  ...
) {
  UseMethod("get_marker_features")
}

#' @rdname get_marker_features
#' @export
get_marker_features.MarchRDataset <- function(
  proj,
  group_by,
  assay_name = character(0),
  method = "wilcoxon",
  p_adjust_method = "BH",
  ...
) {
  assay_name <- select_assay_name(proj, assay_name)
  mat <- get_matrix(proj, assay_name = assay_name)

  # Resolve group_by to a vector of group labels
  groups <- .resolve_groups(proj, group_by)

  # Delegate to BPCells for the actual statistical test
  result <- BPCells::marker_features(mat, groups, method = method)

  # BPCells returns raw p-values; add multiple testing correction and effect sizes
  result <- .annotate_markers(result, p_adjust_method)

  return(result)
}

#' @rdname get_marker_features
#' @param dataset_names (character) Names of datasets to include. If not
#'   provided, uses all datasets. Matrices across datasets are concatenated
#'   column-wise before testing (requires aligned assays).
#' @export
get_marker_features.MarchRProject <- function(
  proj,
  group_by,
  assay_name = character(0),
  dataset_names = character(0),
  method = "wilcoxon",
  p_adjust_method = "BH",
  ...
) {
  assay_name <- select_assay_name(proj, assay_name)
  dataset_names <- select_dataset_names(proj, dataset_names = dataset_names)

  # Combine per-dataset matrices into a single matrix for joint testing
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

  # Merge into a single column-bound matrix (all datasets must share features)
  if (length(matrices) == 1) {
    combined_mat <- matrices[[1]]
  } else {
    # Ensure assays are aligned before concatenating
    assertthat::assert_that(
      all(unlist(validate_assay_alignment(proj, assay_name))),
      msg = "Assays must be aligned across datasets. Run align_assays() first."
    )
    combined_mat <- do.call(cbind, matrices)
  }

  # Delegate to BPCells for the actual statistical test
  result <- BPCells::marker_features(combined_mat, all_groups, method = method)

  # BPCells returns raw p-values; add multiple testing correction and effect sizes
  result <- .annotate_markers(result, p_adjust_method)

  return(result)
}

#' Resolve group_by to a named vector of group labels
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
  result <- result %>%
    dplyr::mutate(
      p_val_adj = stats::p.adjust(p_val_raw, method = p_adjust_method),
      log2_fc = dplyr::case_when(
        foreground_mean > 0 & background_mean > 0 ~
          log2(foreground_mean / background_mean),
        foreground_mean > 0 & background_mean == 0 ~ Inf,
        foreground_mean == 0 & background_mean > 0 ~ -Inf,
        TRUE ~ 0
      )
    )
  return(result)
}


#' Extract significant markers from marker feature results
#'
#' Filters the output of `get_marker_features()` to retain only statistically
#' significant markers meeting user-specified thresholds.
#'
#' @param marker_result (tibble) Output from `get_marker_features()`.
#' @param p_val_cutoff (numeric) Maximum adjusted p-value threshold. Default is
#'   0.05.
#' @param log2_fc_cutoff (numeric) Minimum absolute log2 fold change threshold.
#'   Default is 0.585 (corresponding to ~1.5-fold change).
#' @param n_top (integer; optional) Maximum number of top markers to return per
#'   group, ranked by adjusted p-value. If `NULL` (default), returns all markers
#'   passing the cutoffs.
#' @param direction (character) Direction of change to filter for:
#'   \itemize{
#'     \item `"up"`: Only markers enriched in the foreground group (log2_fc > 0)
#'     \item `"down"`: Only markers depleted in the foreground group (log2_fc < 0)
#'     \item `"both"` (default): Markers in either direction
#'   }
#'
#' @return A tibble with the same columns as the input, filtered to significant
#'   markers and optionally limited to the top `n_top` per group.
#'
#' @details
#' This function corresponds to ArchR's `getMarkers()` function. It filters
#' the differential testing results to extract biologically meaningful marker
#' features.
#'
#' @seealso
#' \code{\link{get_marker_features}} for running the differential test
#'
#' @export
get_markers <- function(
  marker_result,
  p_val_cutoff = 0.05,
  log2_fc_cutoff = log2(1.5),
  n_top = NULL,
  direction = c("up", "down", "both")
) {
  direction <- match.arg(direction)
  assert_for(marker_result, c("data.frame", "tbl_df"))

  # Keep only statistically significant features
  result <- marker_result %>%
    dplyr::filter(p_val_adj < p_val_cutoff)

  # Apply directional fold change filter to select enriched or depleted markers
  if (direction == "up") {
    result <- result %>%
      dplyr::filter(log2_fc > log2_fc_cutoff)
  } else if (direction == "down") {
    result <- result %>%
      dplyr::filter(log2_fc < -log2_fc_cutoff)
  } else {
    result <- result %>%
      dplyr::filter(abs(log2_fc) > log2_fc_cutoff)
  }

  # Optionally keep only the most significant markers per group
  if (!is.null(n_top)) {
    assertthat::assert_that(
      is.numeric(n_top) && n_top > 0,
      msg = "n_top must be a positive number."
    )
    result <- result %>%
      dplyr::group_by(foreground) %>%
      dplyr::arrange(p_val_adj) %>%
      dplyr::slice_head(n = as.integer(n_top)) %>%
      dplyr::ungroup()
  }

  return(result)
}


#################
# plot_marker_heatmap() method definition
#################

#' Plot a heatmap of marker features
#'
#' Creates a heatmap of marker features across cell groups, following the
#' ArchR \code{plotMarkerHeatmap()} pattern. Columns are **per-group means**
#' (not individual cells). Values are column-normalized, log2-transformed,
#' and row z-scored.
#'
#' @param proj (MarchRProject or MarchRDataset) Object containing the
#'   matrix to plot.
#' @param marker_result (tibble) Output from \code{get_marker_features()}.
#' @param assay_name (character) Name of the matrix assay to pull values from.
#' @param group_by (character or named vector) Group labels. Same semantics
#'   as \code{get_marker_features(group_by = ...)}.
#' @param features (character; optional) Specific features to plot. If NULL,
#'   uses \code{n_top} features per group from \code{marker_result}.
#' @param n_top (integer) Number of top markers per group to include.
#'   Default is 10. Ignored if \code{features} is provided.
#' @param p_val_cutoff (numeric) Maximum adjusted p-value for inclusion.
#'   Default is 0.01.
#' @param log2_fc_cutoff (numeric) Minimum absolute log2FC for inclusion.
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
#' @param dataset_names (character) Names of datasets to include (for
#'   MarchRProject). If not provided, uses all datasets.
#' @param ... Additional arguments.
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
#' \code{\link{get_marker_features}} for identifying markers
#' \code{\link{get_markers}} for filtering markers
#' \code{\link{palette_continuous}} for available palettes
#'
#' @name plot_marker_heatmap
NULL

#' @export
#' @noRd
plot_marker_heatmap <- function(
  proj,
  marker_result,
  assay_name = character(0),
  group_by,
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
  pdf_path = NULL,
  ...
) {
  UseMethod("plot_marker_heatmap")
}

#' @rdname plot_marker_heatmap
#' @export
plot_marker_heatmap.MarchRDataset <- function(
  proj,
  marker_result,
  assay_name = character(0),
  group_by,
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
  pdf_path = NULL,
  ...
) {
  assay_name <- select_assay_name(proj, assay_name)
  mat <- get_matrix(proj, assay_name = assay_name)
  groups <- .resolve_groups(proj, group_by)

  .plot_marker_heatmap_impl(
    mat = mat,
    groups = groups,
    marker_result = marker_result,
    features = features,
    n_top = n_top,
    p_val_cutoff = p_val_cutoff,
    log2_fc_cutoff = log2_fc_cutoff,
    log2_norm = log2_norm,
    scale_to = scale_to,
    scale_rows = scale_rows,
    limits = limits,
    pal = pal,
    cluster_cols = cluster_cols,
    label_markers = label_markers,
    return_matrix = return_matrix,
    draw = draw,
    show_dend = show_dend,
    pdf_path = pdf_path
  )
}

#' @rdname plot_marker_heatmap
#' @export
plot_marker_heatmap.MarchRProject <- function(
  proj,
  marker_result,
  assay_name = character(0),
  group_by,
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
  pdf_path = NULL,
  dataset_names = character(0),
  ...
) {
  assay_name <- select_assay_name(proj, assay_name)
  dataset_names <- select_dataset_names(proj, dataset_names = dataset_names)

  # Combine per-dataset matrices into a single matrix for joint testing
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

  assert_that(
    length(matrices) > 0,
    msg = sprintf("No datasets contain assay '%s'.", assay_name)
  )

  if (length(matrices) == 1) {
    combined_mat <- matrices[[1]]
  } else {
    combined_mat <- do.call(cbind, matrices)
  }

  .plot_marker_heatmap_impl(
    mat = combined_mat,
    groups = all_groups,
    marker_result = marker_result,
    features = features,
    n_top = n_top,
    p_val_cutoff = p_val_cutoff,
    log2_fc_cutoff = log2_fc_cutoff,
    log2_norm = log2_norm,
    scale_to = scale_to,
    scale_rows = scale_rows,
    limits = limits,
    pal = pal,
    cluster_cols = cluster_cols,
    label_markers = label_markers,
    return_matrix = return_matrix,
    draw = draw,
    show_dend = show_dend,
    pdf_path = pdf_path
  )
}


#' Internal implementation for marker heatmap
#'
#' Matches ArchR's \code{plotMarkerHeatmap} behavior: the heatmap columns are
#' **per-group means** (not individual cells). The matrix is first aggregated
#' to group means, then column-normalized, log2-transformed, and row z-scored.
#'
#' @keywords internal
#' @noRd
.plot_marker_heatmap_impl <- function(
  mat,
  groups,
  marker_result,
  features,
  n_top,
  p_val_cutoff,
  log2_fc_cutoff,
  log2_norm,
  scale_to,
  scale_rows,
  limits,
  pal,
  cluster_cols,
  label_markers,
  return_matrix,
  draw,
  show_dend,
  pdf_path
) {
  # If no explicit feature list, pick top significant markers per group
  if (is.null(features)) {
    sig <- get_markers(
      marker_result,
      p_val_cutoff = p_val_cutoff,
      log2_fc_cutoff = log2_fc_cutoff,
      direction = "up",
      n_top = n_top
    )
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
    if (!is.null(marker_result)) {
      sig <- get_markers(
        marker_result,
        p_val_cutoff = p_val_cutoff,
        log2_fc_cutoff = log2_fc_cutoff,
        direction = "up",
        n_top = min(n_top, 15)
      )
      label_markers <- unique(sig$feature)
    } else {
      label_markers <- features
    }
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
