# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

########################################################################
# Continuous color palettes (ArchR-compatible)
########################################################################

#' ArchR-compatible continuous color palettes
#'
#' Returns a vector of colors for continuous data, matching ArchR's
#' `paletteContinuous()` palette definitions. These can be passed to
#' `BPCells::plot_embedding()` via `colors_continuous`, or interpolated
#' for heatmaps via `grDevices::colorRampPalette()`.
#'
#' @param set (character) Palette name. One of: `"blueYellow"` (default for
#'   GeneScoreMatrix), `"solarExtra"` (default for other matrices),
#'   `"horizon"`, `"horizonExtra"`, `"sambaNight"`, `"whitePurple"`,
#'   `"whiteBlue"`, `"greenBlue"`, `"greyMagma"`, `"comet"`, `"fireworks"`,
#'   `"beach"`, `"coolwarm"`, `"purpleOrange"`.
#' @param n (integer) Number of colors to interpolate. Default is 256.
#'
#' @return A character vector of hex color codes of length `n`.
#'
#' @details
#' Palette definitions are taken from ArchR's `ColorPalettes.R`.
#' BPCells provides `discrete_palette()` with the same discrete palettes
#' as ArchR (stallion, calm, kelly, etc.), but has limited continuous
#' palettes. This function fills that gap.
#'
#' **ArchR correspondence**: `paletteContinuous(set = "solarExtra", n = 256)`
#'
#' @seealso
#' \code{discrete_palette} for discrete palettes
#' \code{BPCells::plot_embedding} for using palettes in embedding plots
#'
#' @export
palette_continuous <- function(set = "solarExtra", n = 256L) {
  assert_that(is.character(set), length(set) == 1)
  assert_that(is.numeric(n), n >= 1)

  pal <- .archr_continuous_palettes[[set]]
  if (is.null(pal)) {
    stop(sprintf(
      "Unknown palette '%s'. Available: %s",
      set, paste(names(.archr_continuous_palettes), collapse = ", ")
    ))
  }

  grDevices::colorRampPalette(pal)(as.integer(n))
}


# Internal: ArchR continuous palette definitions
# Hex values from ArchR/R/ColorPalettes.R
.archr_continuous_palettes <- list(
  blueYellow = c(
    "#352A86", "#343DAE", "#0262E0", "#1389D2",
    "#2DB7A3", "#A5BE6A", "#F8BA43", "#F6DA23", "#F8FA0D"
  ),
  solarExtra = c(
    "#3361A5", "#248AF3", "#14B3FF", "#88CEEF",
    "#C1D5DC", "#EAD397", "#FDB31A", "#E42A2A", "#A31D1D"
  ),
  horizon = c(
    "#000075", "#2E00FF", "#9408F7", "#C729D6", "#FA4AB5",
    "#FF6A95", "#FF8B74", "#FFAC53", "#FFCD32", "#FFFF60"
  ),
  horizonExtra = c(
    "#000436", "#021EA9", "#1632FB", "#6E34FC", "#C732D5",
    "#FD619D", "#FF9965", "#FFD32B", "#FFFC5A"
  ),
  sambaNight = c(
    "#1873CC", "#1798E5", "#00BFFF", "#4AC596",
    "#00CC00", "#A2E700", "#FFFF00", "#FFD200", "#FFA500"
  ),
  whitePurple = c(
    "#F7FCFD", "#E0ECF4", "#BFD3E6", "#9EBCDA",
    "#8C96C6", "#8C6BB1", "#88419D", "#810F7C", "#4D004B"
  ),
  whiteBlue = c(
    "#FFF7FB", "#ECE7F2", "#D0D1E6", "#A6BDDB",
    "#74A9CF", "#3690C0", "#0570B0", "#045A8D", "#023858"
  ),
  greenBlue = c(
    "#E0F3DB", "#CCEBC5", "#A8DDB5", "#4EB3D3",
    "#2B8CBE", "#0868AC", "#084081"
  ),
  greyMagma = c(
    "grey", "#FB8861FF", "#B63679FF", "#51127CFF", "#000004FF"
  ),
  comet = c(
    "#E6E7E8", "#3A97FF", "#8816A7", "black"
  ),
  fireworks = c(
    "white", "#2488F0", "#7F3F98", "#E22929", "#FCB31A"
  ),
  beach = c(
    "#87D2DB", "#5BB1CB", "#4F66AF", "#F15F30", "#F7962E", "#FCEE2B"
  ),
  coolwarm = c(
    "#4858A7", "#788FC8", "#D6DAE1", "#F49B7C", "#B51F29"
  ),
  purpleOrange = c(
    "#581845", "#900C3F", "#C70039", "#FF5744", "#FFC30F"
  )
)


########################################################################
# Marker Heatmap
########################################################################

#' Plot a heatmap of marker features
#'
#' Creates a heatmap of marker features across cell groups, following the
#' ArchR `plotMarkerHeatmap()` pattern. Rows are features (genes/peaks),
#' columns are cells grouped by cluster identity. Values are optionally
#' log2-transformed and row-scaled (z-scored).
#'
#' @param proj (MarchRProject or MarchRDataset) Object containing the
#'   matrix to plot.
#' @param marker_result (tibble) Output from `get_marker_features()`.
#' @param assay_name (character) Name of the matrix assay to pull values from.
#' @param group_by (character or named vector) Group labels. Same semantics
#'   as `get_marker_features(group_by = ...)`.
#' @param features (character; optional) Specific features to plot. If NULL,
#'   uses `n_top` features per group from `marker_result`.
#' @param n_top (integer) Number of top markers per group to include.
#'   Default is 10. Ignored if `features` is provided.
#' @param p_val_cutoff (numeric) Maximum adjusted p-value for inclusion.
#'   Default is 0.01.
#' @param log2_fc_cutoff (numeric) Minimum absolute log2FC for inclusion.
#'   Default is 0.5.
#' @param log2_norm (logical) Whether to log2-transform values after
#'   normalizing columns to `scale_to`. Default is TRUE.
#' @param scale_to (numeric) Column-sum normalization target before log2.
#'   Default is 10000.
#' @param scale_rows (logical) Whether to z-score rows. Default is TRUE.
#' @param limits (numeric) Color scale limits for z-scored values.
#'   Default is `c(-2, 2)`.
#' @param pal (character) Color palette name for the heatmap body.
#'   Default is `"solarExtra"`. Passed to `palette_continuous()`.
#' @param cluster_cols (logical) Whether to cluster columns within each
#'   group. Default is TRUE.
#' @param label_markers (character; optional) Feature names to label on the
#'   heatmap. If NULL, labels all features.
#' @param return_matrix (logical) If TRUE, returns the processed matrix
#'   instead of plotting. Default is FALSE.
#' @param dataset_names (character) Names of datasets to include (for
#'   MarchRProject). If not provided, uses all datasets.
#' @param ... Additional arguments.
#'
#' @return A `ComplexHeatmap::Heatmap` object (invisibly), or a matrix if
#'   `return_matrix = TRUE`.
#'
#' @details
#' **ArchR correspondence**: This function corresponds to ArchR's
#' `plotMarkerHeatmap()`. Key differences:
#' \itemize{
#'   \item MarchR marker results are tibbles (not SummarizedExperiment)
#'   \item Cutoffs are passed as numeric parameters (not string expressions)
#' }
#'
#' The default palette for GeneScoreMatrix is `"blueYellow"`; for other
#' matrices use `"solarExtra"`.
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
    return_matrix = return_matrix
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
  dataset_names = character(0),
  ...
) {
  assay_name <- select_assay_name(proj, assay_name)
  dataset_names <- select_dataset_names(proj, dataset_names = dataset_names)

  # Concatenate matrices across datasets
  matrices <- list()
  all_groups <- c()
  for (dset_name in dataset_names) {
    if (!assay_name %in% get_assay_names(proj$datasets[[dset_name]])) next
    mat <- get_matrix(proj, dataset_name = dset_name, assay_name = assay_name)
    matrices[[dset_name]] <- mat
    dset_groups <- .resolve_groups(proj$datasets[[dset_name]], group_by)
    all_groups <- c(all_groups, dset_groups)
  }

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
    return_matrix = return_matrix
  )
}


#' Internal implementation for marker heatmap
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
  return_matrix
) {
  # Select features from marker results if not provided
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

  # Subset matrix to selected features
  available <- features[features %in% rownames(mat)]
  assert_that(
    length(available) > 0,
    msg = "None of the selected features are found in the matrix rownames."
  )
  features <- available

  # Subset to cells with group assignments
  cells_with_groups <- names(groups)
  cells_in_mat <- colnames(mat)
  common_cells <- intersect(cells_with_groups, cells_in_mat)
  assert_that(
    length(common_cells) > 0,
    msg = "No overlap between group-assigned cells and matrix columns."
  )

  # Extract dense submatrix (features x common_cells)
  sub_mat <- as.matrix(mat[features, common_cells, drop = FALSE])
  cell_groups <- groups[common_cells]

  # Column-normalize and log2 transform
  if (log2_norm) {
    col_sums <- colSums(sub_mat)
    col_sums[col_sums == 0] <- 1
    sub_mat <- t(t(sub_mat) / col_sums * scale_to)
    sub_mat <- log2(sub_mat + 1)
  }

  # Row z-score
  if (scale_rows) {
    row_means <- rowMeans(sub_mat)
    row_sds <- apply(sub_mat, 1, stats::sd)
    row_sds[row_sds == 0] <- 1
    sub_mat <- (sub_mat - row_means) / row_sds
    # Clip to limits
    if (!is.null(limits)) {
      sub_mat[sub_mat < limits[1]] <- limits[1]
      sub_mat[sub_mat > limits[2]] <- limits[2]
    }
  }

  # Order columns by group
  col_order <- order(cell_groups)
  sub_mat <- sub_mat[, col_order, drop = FALSE]
  cell_groups <- cell_groups[col_order]

  if (return_matrix) {
    return(sub_mat)
  }

  # Check for optional plotting dependencies
  if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) {
    stop("Package 'ComplexHeatmap' is required for marker heatmaps. ",
         "Install with: BiocManager::install('ComplexHeatmap')")
  }
  if (!requireNamespace("circlize", quietly = TRUE)) {
    stop("Package 'circlize' is required for marker heatmaps. ",
         "Install with: install.packages('circlize')")
  }

  # Build color function
  colors <- palette_continuous(pal, n = 100)
  if (scale_rows && !is.null(limits)) {
    col_fun <- circlize::colorRamp2(
      seq(limits[1], limits[2], length.out = length(colors)),
      colors
    )
  } else {
    col_fun <- circlize::colorRamp2(
      seq(min(sub_mat), max(sub_mat), length.out = length(colors)),
      colors
    )
  }

  # Column annotation (group colors)
  unique_groups <- sort(unique(cell_groups))
  group_colors <- discrete_palette("stallion")[seq_along(unique_groups)]
  names(group_colors) <- unique_groups

  col_anno <- ComplexHeatmap::HeatmapAnnotation(
    Cluster = cell_groups,
    col = list(Cluster = group_colors),
    show_annotation_name = FALSE
  )

  # Row labels
  if (is.null(label_markers)) {
    label_markers <- features
  }
  label_idx <- which(features %in% label_markers)

  row_anno <- NULL
  if (length(label_idx) > 0) {
    row_anno <- ComplexHeatmap::rowAnnotation(
      markers = ComplexHeatmap::anno_mark(
        at = label_idx,
        labels = features[label_idx],
        labels_gp = grid::gpar(fontsize = 8)
      )
    )
  }

  # Build heatmap
  ht <- ComplexHeatmap::Heatmap(
    sub_mat,
    name = "z-score",
    col = col_fun,
    top_annotation = col_anno,
    right_annotation = row_anno,
    cluster_rows = TRUE,
    cluster_columns = cluster_cols,
    clustering_method_rows = "ward.D2",
    show_column_names = FALSE,
    show_row_names = FALSE,
    column_split = cell_groups,
    use_raster = TRUE,
    raster_quality = 5
  )

  return(ht)
}
