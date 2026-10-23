########################################################################
# Internal helpers
########################################################################

# Centered rolling mean with edge padding, length-preserving. Uses a base-R
# cumsum right-aligned mean (no data.table dependency).
# @noRd
.trajectory_roll_mean <- function(v, k) {
  k <- as.integer(k)
  n <- length(v)
  k <- min(k, n)
  if (k <= 1L || n == 0L) return(v)
  cs <- cumsum(c(0, v))
  o1 <- rep(NA_real_, n)
  if (k <= n) o1[k:n] <- (cs[(k + 1):(n + 1)] - cs[1:(n - k + 1)]) / k
  half <- floor(k / 2)
  if (k %% 2 == 0) {
    o2 <- c(rep(o1[k], half - 1), o1[k:n], rep(o1[n], half))
  } else {
    o2 <- c(rep(o1[k], half), o1[k:n], rep(o1[n], half))
  }
  o2
}

# Project cell metadata with rownames restored from cell_names(proj).
# get_cell_metadata() uses dplyr::bind_rows, which drops rownames; the row order
# still matches cell_names(proj) (both iterate datasets in the same order).
# @noRd
.restore_project_cell_metadata <- function(proj) {
  meta <- get_cell_metadata(proj)
  all_cells <- unlist(cell_names(proj), use.names = FALSE)
  if (is.null(meta)) {
    rlang::abort("Project has no cell metadata.")
  }
  if (nrow(meta) != length(all_cells)) {
    rlang::abort("Cell metadata row count does not match project cell count.")
  }
  rownames(meta) <- all_cells
  meta
}

# Return a cells x dims coordinate matrix with rownames = cell names.
# Uses `embedding` (2D metadata columns) when supplied, else the reduced_dims assay.
# @noRd
.fetch_trajectory_coords <- function(proj, cell_meta, reduced_dims, embedding) {
  if (!is.null(embedding)) {
    coords <- .fetch_embedding(cell_meta, embedding)
    rownames(coords) <- rownames(cell_meta)
  } else {
    all_assays <- unique(unlist(get_assay_names(proj)))
    if (!(reduced_dims %in% all_assays)) {
      rlang::abort(sprintf(
        "Reduced-dims assay '%s' not found. Run add_iterative_lsi()/add_pca() or pass `embedding`.",
        reduced_dims
      ))
    }
    coords <- rlang::with_options(as.matrix(t(proj[[reduced_dims]])), rlib_message_verbosity = "quiet")
  }
  storage.mode(coords) <- "double"
  coords
}

# Abort unless every dataset carrying `assay_name` has identical feature names in
# identical order (concatenation across datasets would otherwise mix rows).
# @noRd
.assert_ordered_assay_features <- function(proj, assay_name) {
  per_dataset <- get_assay_names(proj, as_list = TRUE)
  carrying <- names(proj$datasets)[vapply(
    seq_along(proj$datasets),
    function(i) assay_name %in% per_dataset[[i]],
    logical(1)
  )]
  if (length(carrying) <= 1) return(invisible(TRUE))
  ref <- rownames(get_matrix(proj, dataset_name = carrying[1], assay_name = assay_name))
  for (d in carrying[-1]) {
    rn <- rownames(get_matrix(proj, dataset_name = d, assay_name = assay_name))
    if (!identical(ref, rn)) {
      rlang::abort(sprintf(
        "Assay '%s' features are not in identical order across datasets; align features first.",
        assay_name
      ))
    }
  }
  invisible(TRUE)
}

# Feature x bin SUM matrix via a single streaming sparse multiply mat %*% G,
# where G is a cells x bins 0/1 indicator with rows matching colnames(mat).
# @noRd
.get_trajectory_group_matrix <- function(mat, group_list) {
  rlang::with_options(
    as.matrix(.aggregate_by_groups(mat, group_list, method = "sum")),
    rlib_message_verbosity = "quiet"
  )
}

# rowData for a trajectory SE: use proj$feature_metadata[[assay_name]] when its
# rownames cover `feature_names`; otherwise fall back to a name-only data.frame.
# @noRd
.trajectory_row_data <- function(proj, assay_name, feature_names) {
  fm <- proj$feature_metadata[[assay_name]]
  if (!is.null(fm) && all(feature_names %in% rownames(fm))) {
    return(as.data.frame(fm[feature_names, , drop = FALSE]))
  }
  data.frame(name = feature_names, row.names = feature_names, stringsAsFactors = FALSE)
}

########################################################################
# add_trajectory
########################################################################

#' Fit a supervised pseudotime trajectory
#'
#' @param proj (MarchRProject) Project with a reduced-dims assay or 2D embedding.
#' @param trajectory (character) Ordered group labels defining the path.
#' @param name (character) Cell-metadata column to write. Default "trajectory".
#' @param group_by (character) Cell-metadata column of group labels. Default "clusters".
#' @param reduced_dims (character) Reduced-dims assay name. Default "IterativeLSI".
#' @param embedding (character/NULL) 2D embedding name; overrides reduced_dims. Default NULL.
#' @param pre_filter_quantile (numeric) Per-group centroid-distance keep quantile. Default 0.9.
#' @param post_filter_quantile (numeric) Spline-distance keep quantile. Default 0.9.
#' @param use_all (logical) Also align cells outside `trajectory` groups. Default FALSE.
#' @param dof (integer) Degrees of freedom for the per-dimension spline. Default
#'   250; capped at the number of unique trajectory time points.
#' @param spar (numeric) Smoothing parameter for the spline. Default 1.
#' @param knn_method (function) BPCells KNN partial. Default `knn_hnsw(k = 3L)`.
#' @param force (logical) Allow < 3 groups and overwrite existing column. Default FALSE.
#' @param seed (integer) RNG seed. Default 1.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @return The project with a 0-100 pseudotime column (`NA` off-trajectory).
#' @details Ports ArchR's `addTrajectory`. Deviations: uses BPCells KNN instead of
#'   `nabor::knn`; writes a full named vector over all cells so datasets with no
#'   retained trajectory cells receive `NA` rather than erroring on the metadata split.
#' @export
add_trajectory <- function(proj, trajectory, name = "trajectory", group_by = "clusters",
                           reduced_dims = "IterativeLSI", embedding = NULL,
                           pre_filter_quantile = 0.9, post_filter_quantile = 0.9,
                           use_all = FALSE, dof = 250L, spar = 1,
                           knn_method = knn_hnsw(k = 3L), force = FALSE, seed = 1L,
                           verbose = getOption("MarchR.verbose", FALSE)) {
  UseMethod("add_trajectory")
}

#' @export
add_trajectory.MarchRProject <- function(proj, trajectory, name = "trajectory",
                                         group_by = "clusters",
                                         reduced_dims = "IterativeLSI", embedding = NULL,
                                         pre_filter_quantile = 0.9, post_filter_quantile = 0.9,
                                         use_all = FALSE, dof = 250L, spar = 1,
                                         knn_method = knn_hnsw(k = 3L),
                                         force = FALSE, seed = 1L,
                                         verbose = getOption("MarchR.verbose", FALSE)) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(proj, "MarchRProject")
  assert_for(trajectory, "character")
  assert_for(name, "character")
  assert_for(group_by, "character")
  assertthat::assert_that(is.function(knn_method))
  knn_method <- partial_apply(knn_method, verbose = FALSE, .missing_args_error = FALSE)
  assertthat::assert_that(
    is.numeric(pre_filter_quantile), length(pre_filter_quantile) == 1,
    pre_filter_quantile >= 0, pre_filter_quantile <= 1,
    msg = "pre_filter_quantile must be a single number in [0, 1]."
  )
  assertthat::assert_that(
    is.numeric(post_filter_quantile), length(post_filter_quantile) == 1,
    post_filter_quantile >= 0, post_filter_quantile <= 1,
    msg = "post_filter_quantile must be a single number in [0, 1]."
  )
  set.seed(seed)

  meta <- .restore_project_cell_metadata(proj)
  if (!(group_by %in% colnames(meta))) {
    rlang::abort(sprintf("group_by column '%s' not found in cell metadata.", group_by))
  }
  coords <- .fetch_trajectory_coords(proj, meta, reduced_dims, embedding)
  meta <- meta[rownames(coords), , drop = FALSE]

  groups <- meta[[group_by]]
  names(groups) <- rownames(meta)
  present <- intersect(trajectory, unique(groups))
  if (length(present) == 0) {
    rlang::abort("trajectory does not match any groups in group_by.")
  }
  if (length(present) < 3 && !force) {
    rlang::abort("trajectory must span at least 3 groups in group_by (use force = TRUE to override).")
  }

  traj_cells <- names(groups)[groups %in% trajectory]
  traj_coords <- coords[traj_cells, , drop = FALSE]
  traj_groups <- groups[traj_cells]
  if (verbose) {
    shown <- if (length(present) > 4) c(present[1], "...", present[length(present)]) else present
    path <- sprintf("%s (%s)", .log_plural(length(present), "group"), paste(shown, collapse = " -> "))
    run <- .log_start("Trajectory", sprintf(
      "%s, %s on '%s' (%s)", path, .log_plural(length(traj_cells), "cell"),
      if (is.null(embedding)) reduced_dims else embedding, .log_plural(ncol(coords), "dim")
    ))
  }

  # Per-group centroid outlier filter.
  keep <- unlist(lapply(trajectory, function(g) {
    gc <- names(traj_groups)[traj_groups == g]
    if (length(gc) == 0) return(character(0))
    m <- traj_coords[gc, , drop = FALSE]
    center <- colMeans(m)
    d <- sqrt(colSums((t(m) - center)^2))
    gc[d <= stats::quantile(d, pre_filter_quantile)]
  }), use.names = FALSE)
  mat_filter <- traj_coords[keep, , drop = FALSE]
  groups_filter <- traj_groups[keep]
  if (verbose) {
    .log_step(sprintf(
      "Kept %s of %s cells near group centroids", .log_count(length(keep)),
      .log_count(length(traj_cells))
    ))
  }

  # Initial time: distance to the next (or previous, for last) group centroid.
  t0 <- steady_clock_seconds_rcpp()
  initial_time <- unlist(lapply(seq_along(trajectory), function(i) {
    g <- trajectory[i]
    gc <- names(groups_filter)[groups_filter == g]
    if (length(gc) == 0) return(numeric(0))
    m <- mat_filter[gc, , drop = FALSE]
    if (i != length(trajectory)) {
      nxt <- names(groups_filter)[groups_filter == trajectory[i + 1]]
      center <- colMeans(mat_filter[nxt, , drop = FALSE])
      d <- sqrt(colSums((t(m) - center)^2))
      tx <- (1 - .get_quantiles(d)) + i
    } else {
      prv <- names(groups_filter)[groups_filter == trajectory[i - 1]]
      center <- colMeans(mat_filter[prv, , drop = FALSE])
      d <- sqrt(colSums((t(m) - center)^2))
      tx <- .get_quantiles(d) + i
    }
    stats::setNames(tx, gc)
  }))

  # Per-dimension cubic smoothing spline over the initial ordering.
  spline_pts <- do.call(cbind, lapply(seq_len(ncol(mat_filter)), function(j) {
    stats::smooth.spline(
      x = initial_time,
      y = mat_filter[names(initial_time), j],
      df = dof, spar = spar
    )[[2]]
  }))
  if (verbose) .log_step(paste("Fit", .log_plural(ncol(mat_filter), "smoothing spline")), since = t0)

  # KNN of every trajectory cell onto the spline point cloud.
  t0 <- steady_clock_seconds_rcpp()
  knn_res <- knn_method(data = spline_pts, query = coords[traj_cells, , drop = FALSE])
  knn_idx <- knn_res$idx
  knn_dist <- knn_res$dist
  if (ncol(knn_idx) < 3) {
    rlang::abort("knn_method must return at least 3 neighbors (configure with k >= 3).")
  }
  direction <- ifelse(knn_idx[, 2] > knn_idx[, 3], 1, -1)
  dist_q <- .get_quantiles(knn_dist[, 1])
  distance_idx <- knn_idx[, 1] + direction * dist_q
  names(distance_idx) <- traj_cells
  nearest <- knn_dist[, 1]
  names(nearest) <- traj_cells

  keep_post <- traj_cells[nearest <= stats::quantile(nearest, post_filter_quantile)]
  distance_idx <- distance_idx[keep_post]
  if (verbose) {
    .log_step(sprintf(
      "Aligned %s to the spline, kept %s", .log_plural(length(traj_cells), "cell"),
      .log_count(length(keep_post))
    ), since = t0)
  }

  # Optionally align off-trajectory cells to the same spline.
  if (use_all) {
    other_cells <- setdiff(rownames(coords), traj_cells)
    if (length(other_cells) > 0) {
      t0 <- steady_clock_seconds_rcpp()
      knn2 <- knn_method(data = spline_pts, query = coords[other_cells, , drop = FALSE])
      dir2 <- ifelse(knn2$idx[, 2] > knn2$idx[, 3], 1, -1)
      distq2 <- .get_quantiles(knn2$dist[, 1])
      didx2 <- knn2$idx[, 1] + dir2 * distq2
      names(didx2) <- other_cells
      keep2 <- other_cells[knn2$dist[, 1] < max(nearest[keep_post])]
      distance_idx <- c(distance_idx, didx2[keep2])
      if (verbose) {
        .log_step(sprintf(
          "Aligned %s, kept %s", .log_plural(length(other_cells), "off-trajectory cell"),
          .log_count(length(keep2))
        ), since = t0)
      }
    }
  }

  # Quantile-normalize to 0-100 and write a full named vector (NA off-trajectory).
  pseudotime <- 100 * .get_quantiles(distance_idx)
  all_cells <- unlist(cell_names(proj), use.names = FALSE)
  values <- stats::setNames(rep(NA_real_, length(all_cells)), all_cells)
  values[names(pseudotime)] <- pseudotime

  proj <- add_cell_metadata_col(proj, values = values, col_name = name, overwrite = force)
  if (verbose) {
    .log_finish(run, sprintf(
      "added cell metadata column '%s' (%s with pseudotime)", name,
      .log_plural(length(pseudotime), "cell")
    ))
  }
  proj
}

########################################################################
# get_trajectory
########################################################################

#' Summarize feature dynamics along a trajectory
#'
#' @param proj (MarchRProject) Project with a fitted trajectory column.
#' @param name (character) Pseudotime column name. Default "trajectory".
#' @param assay_name (character) Feature matrix assay. Default "GeneScoreMatrix".
#' @param group_every (integer) Percentile bin width; must divide 100. Default 1.
#' @param log2_norm (logical) log2(x + 1) after scaling. Default TRUE.
#' @param scale_to (numeric/NULL) Column-sum target for CPM scaling. Default 10000.
#' @param smooth_window (integer/NULL) Centered smoothing window over bins. Default 11.
#' @param trajectory_label (character/NULL) Metadata column for per-bin majority labels. Default NULL.
#' @param threads (integer/NULL) Reserved for future parallel work. Default NULL.
#' @return A `SummarizedExperiment` with `smoothMat` (if smoothed) and `mat` assays.
#' @details Ports ArchR's `getTrajectory`. The feature x bin sum is one streaming
#'   `mat %*% G` multiply. Feature values are summed per bin, CPM-scaled, log2-transformed,
#'   then centered-smoothed across bins. Deviations: empty pseudotime bins are dropped
#'   before normalization; feature rowData falls back to rownames when the assay lacks metadata.
#' @export
get_trajectory <- function(proj, name = "trajectory", assay_name = "GeneScoreMatrix",
                           group_every = 1L, log2_norm = TRUE, scale_to = 10000,
                           smooth_window = 11L, trajectory_label = NULL, threads = NULL) {
  UseMethod("get_trajectory")
}

#' @export
get_trajectory.MarchRProject <- function(proj, name = "trajectory",
                                         assay_name = "GeneScoreMatrix",
                                         group_every = 1L, log2_norm = TRUE, scale_to = 10000,
                                         smooth_window = 11L, trajectory_label = NULL,
                                         threads = NULL) {
  assert_for(proj, "MarchRProject")
  for (pkg in c("SummarizedExperiment", "S4Vectors")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      rlang::abort(sprintf(
        "Package '%s' is required for get_trajectory(). Install it with BiocManager::install('%s').",
        pkg, pkg
      ))
    }
  }
  assertthat::assert_that(
    is.numeric(group_every), length(group_every) == 1, group_every >= 1,
    100 %% group_every == 0,
    msg = "group_every must be a positive integer that divides 100."
  )
  assay_name <- select_assay_name(proj, assay_name)
  .assert_ordered_assay_features(proj, assay_name)

  meta <- .restore_project_cell_metadata(proj)
  if (!(name %in% colnames(meta))) {
    rlang::abort(sprintf("Trajectory column '%s' not found. Run add_trajectory() first.", name))
  }
  pt <- meta[[name]]
  names(pt) <- rownames(meta)
  if (!is.numeric(pt)) rlang::abort("Trajectory column must be numeric.")
  ok <- !is.na(pt)
  if (any(pt[ok] < 0 | pt[ok] > 100)) {
    rlang::abort("Trajectory values must be between 0 and 100.")
  }

  mat <- proj[[assay_name]]
  common <- intersect(colnames(mat), names(pt)[ok])
  mat <- mat[, common, drop = FALSE]
  pt <- pt[common]

  breaks <- seq(0, 100, by = group_every)
  group_list <- lapply(seq_along(breaks)[-1], function(x) {
    names(pt)[pt > breaks[x - 1] & pt <= breaks[x]]
  })
  names(group_list) <- paste0("T.", breaks[-length(breaks)], "_", breaks[-1])
  empty <- lengths(group_list) == 0
  group_list <- group_list[!empty]

  group_mat <- .get_trajectory_group_matrix(mat, group_list)

  if (!is.null(scale_to)) {
    if (any(group_mat < 0)) {
      rlang::warn("Negative values present; skipping CPM scaling.")
    } else {
      cs <- colSums(group_mat)
      if (any(cs == 0)) rlang::abort("A trajectory bin has zero total signal after filtering.")
      group_mat <- t(t(group_mat) / cs) * scale_to
    }
  }
  if (log2_norm) {
    if (any(group_mat < 0)) {
      rlang::warn("Negative values present; skipping log2 normalization.")
    } else {
      group_mat <- log2(group_mat + 1)
    }
  }

  assays <- list()
  if (!is.null(smooth_window)) {
    smooth_mat <- t(apply(group_mat, 1, .trajectory_roll_mean, k = smooth_window))
    dimnames(smooth_mat) <- dimnames(group_mat)
    assays$smoothMat <- smooth_mat
  }
  assays$mat <- group_mat

  row_data <- .trajectory_row_data(proj, assay_name, rownames(group_mat))
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = S4Vectors::SimpleList(assays),
    rowData = S4Vectors::DataFrame(row_data)
  )
  if (all(c("seqnames", "name") %in% colnames(row_data))) {
    rownames(se) <- paste0(row_data$seqnames, ":", row_data$name)
  } else if (all(c("seqnames", "start", "end") %in% colnames(row_data))) {
    rownames(se) <- paste0(row_data$seqnames, ":", row_data$start, "_", row_data$end)
  } else {
    rownames(se) <- rownames(group_mat)
  }

  S4Vectors::metadata(se)$Params <- list(
    assay_name = assay_name, scale_to = scale_to, log2_norm = log2_norm,
    smooth_window = smooth_window, name = name, dropped_empty_bins = sum(empty)
  )

  if (!is.null(trajectory_label)) {
    if (trajectory_label %in% colnames(meta)) {
      labels <- vapply(group_list, function(cells) {
        vals <- meta[cells, trajectory_label, drop = TRUE]
        names(sort(table(vals), decreasing = TRUE))[1]
      }, character(1))
      SummarizedExperiment::colData(se)$label <- labels
    } else {
      rlang::warn(sprintf(
        "trajectory_label '%s' not found in metadata; skipping labels.", trajectory_label
      ))
    }
  }

  se
}

########################################################################
# plot_trajectory_heatmap
########################################################################

# Dedicated ComplexHeatmap builder: no row/col clustering, no rescaling
# (trajectory rows are pre-ordered by peak position).
# @noRd
.build_trajectory_heatmap <- function(mat, pal, limits, label_idx, column_labels,
                                      column_pal, name, label_rows = FALSE,
                                      legend_direction = "vertical") {
  col_fun <- circlize::colorRamp2(
    seq(min(limits), max(limits), length.out = length(pal)), pal
  )
  right_anno <- NULL
  if (length(label_idx) > 0) {
    right_anno <- ComplexHeatmap::rowAnnotation(
      mark = ComplexHeatmap::anno_mark(
        at = label_idx, labels = rownames(mat)[label_idx], side = "right"
      )
    )
  }
  top_anno <- NULL
  if (!is.null(column_labels)) {
    top_anno <- ComplexHeatmap::HeatmapAnnotation(
      label = column_labels,
      col = list(label = column_pal), show_legend = TRUE,
      annotation_legend_param = list(direction = legend_direction)
    )
  }
  ComplexHeatmap::Heatmap(
    matrix = mat, name = name, col = col_fun,
    cluster_rows = FALSE, cluster_columns = FALSE,
    show_row_names = label_rows, show_column_names = FALSE,
    right_annotation = right_anno, top_annotation = top_anno,
    use_raster = TRUE,
    heatmap_legend_param = list(direction = legend_direction)
  )
}

#' Heatmap of feature dynamics across a trajectory
#'
#' @param se_trajectory (SummarizedExperiment) Output of `get_trajectory()`.
#' @param var_cutoff (numeric/NULL) Variance-quantile cutoff; keeps top-variance rows. Default 0.9.
#' @param max_features (integer/NULL) Cap on retained rows by variance. Default 25000.
#' @param scale_rows (logical) Row z-score then clamp to `limits`. Default TRUE.
#' @param limits (numeric) Length-2 color limits. Default c(-1.5, 1.5).
#' @param grep_exclude (character/NULL) Regex of rownames to drop. Default NULL.
#' @param pal (character/NULL) Continuous palette name; auto by matrix if NULL. Default NULL.
#' @param color_columns (logical) Annotate columns with `colData(se)$label`. Default FALSE.
#' @param column_pal (character/NULL) Discrete palette for column labels. Default NULL.
#' @param label_markers (character/NULL) Rownames to label. Default NULL.
#' @param label_top (integer) Label the top-variance N rows. Default 50.
#' @param label_rows (logical) Show all row names. Default FALSE.
#' @param legend_direction (character) Legend orientation, "vertical" or "horizontal". Default "vertical".
#' @param row_order (vector/NULL) Explicit row order; overrides peak ordering. Default NULL.
#' @param use_seqnames (character/NULL) Subset rows by `rowData$seqnames`. Default NULL.
#' @param return_matrix (logical) Return the ordered plotted matrix, not the heatmap. Default FALSE.
#' @return A `ComplexHeatmap::Heatmap`, or the ordered matrix if `return_matrix = TRUE`.
#' @details Ports ArchR's `plotTrajectoryHeatmap`. Rows are ordered by the position of
#'   their maximum along pseudotime (`which.max`), not by clustering. A horizontal legend
#'   pairs with `ComplexHeatmap::draw(heatmap_legend_side = "bottom")`.
#' @export
plot_trajectory_heatmap <- function(se_trajectory, var_cutoff = 0.9, max_features = 25000L,
                                    scale_rows = TRUE, limits = c(-1.5, 1.5),
                                    grep_exclude = NULL, pal = NULL,
                                    color_columns = FALSE, column_pal = NULL,
                                    label_markers = NULL, label_top = 50L,
                                    label_rows = FALSE, legend_direction = "vertical",
                                    row_order = NULL,
                                    use_seqnames = NULL, return_matrix = FALSE) {
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    rlang::abort("Package 'SummarizedExperiment' is required for plot_trajectory_heatmap().")
  }
  assert_for(se_trajectory, "SummarizedExperiment")
  legend_direction <- match.arg(legend_direction, c("vertical", "horizontal"))

  if (!is.null(use_seqnames)) {
    sn <- as.character(SummarizedExperiment::rowData(se_trajectory)$seqnames)
    se_trajectory <- se_trajectory[sn %in% use_seqnames, ]
  }
  assay_names <- SummarizedExperiment::assayNames(se_trajectory)
  mat <- if ("smoothMat" %in% assay_names) {
    SummarizedExperiment::assay(se_trajectory, "smoothMat")
  } else {
    SummarizedExperiment::assay(se_trajectory, "mat")
  }
  if (!is.null(grep_exclude)) {
    drop <- grep(grep_exclude, rownames(mat))
    if (length(drop) > 0) mat <- mat[-drop, , drop = FALSE]
  }
  mat <- mat[rowSums(is.na(mat)) == 0, , drop = FALSE]
  if (nrow(mat) == 0) rlang::abort("No features remaining in se_trajectory.")

  var_q <- .get_quantiles(apply(mat, 1, stats::var))
  ordered_var <- FALSE
  if (is.null(row_order)) {
    mat <- mat[order(var_q, decreasing = TRUE), , drop = FALSE]
    ordered_var <- TRUE
    n <- if (is.null(var_cutoff) && is.null(max_features)) {
      nrow(mat)
    } else if (is.null(var_cutoff)) {
      max_features
    } else if (is.null(max_features)) {
      (1 - var_cutoff) * nrow(mat)
    } else {
      min((1 - var_cutoff) * nrow(mat), max_features)
    }
    n <- max(1, min(floor(n), nrow(mat)))
    mat <- mat[seq_len(n), , drop = FALSE]
  }

  label_names <- NULL
  if (!is.null(label_top)) {
    top_n <- min(label_top, nrow(mat))
    label_names <- if (ordered_var) {
      rownames(mat)[seq_len(top_n)]
    } else {
      rownames(mat)[order(var_q, decreasing = TRUE)][seq_len(top_n)]
    }
  }
  if (!is.null(label_markers)) {
    hit <- match(tolower(label_markers), tolower(rownames(mat)), nomatch = 0)
    label_names <- c(label_names, rownames(mat)[hit[hit > 0]])
  }

  if (scale_rows) {
    sds <- apply(mat, 1, stats::sd)
    mat <- sweep(mat - rowMeans(mat), 1, sds, "/")
    mat[!is.finite(mat)] <- 0
    mat[mat > max(limits)] <- max(limits)
    mat[mat < min(limits)] <- min(limits)
  }

  idx <- if (!is.null(row_order)) row_order else order(apply(mat, 1, which.max))
  mat <- mat[idx, , drop = FALSE]

  if (return_matrix) return(mat)

  for (pkg in c("ComplexHeatmap", "circlize")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      rlang::abort(sprintf(
        "Package '%s' is required to render the heatmap (use return_matrix = TRUE otherwise).", pkg
      ))
    }
  }

  use_matrix <- S4Vectors::metadata(se_trajectory)$Params$assay_name
  if (is.null(pal)) {
    pal_name <- if (!is.null(use_matrix) && tolower(use_matrix) == "genescorematrix") {
      "blueYellow"
    } else {
      "solarExtra"
    }
  } else {
    pal_name <- pal
  }
  pal_cols <- palette_continuous(set = pal_name, n = 100L)

  label_idx <- if (!is.null(label_names)) match(label_names, rownames(mat)) else integer(0)
  label_idx <- label_idx[!is.na(label_idx)]

  column_labels <- NULL
  column_pal_map <- NULL
  if (color_columns && "label" %in% colnames(SummarizedExperiment::colData(se_trajectory))) {
    column_labels <- SummarizedExperiment::colData(se_trajectory)$label
    lvls <- unique(column_labels)
    column_pal_map <- if (!is.null(column_pal) && all(lvls %in% names(column_pal))) {
      column_pal[lvls]
    } else {
      stats::setNames(palette_discrete("stallion", n = length(lvls)), lvls)
    }
  }

  heatmap_name <- if (is.null(use_matrix)) "Trajectory" else use_matrix
  .build_trajectory_heatmap(
    mat = mat, pal = pal_cols, limits = if (scale_rows) limits else range(mat),
    label_idx = label_idx, column_labels = column_labels,
    column_pal = column_pal_map, name = heatmap_name, label_rows = label_rows,
    legend_direction = legend_direction
  )
}

########################################################################
# plot_trajectory
########################################################################

# Per-cell coloring values for a trajectory plot: a cell_metadata column
# (returned as-is, may be discrete) or an assay feature (numeric, optionally
# imputed and log2-scaled). Returns a vector named by and ordered to `cells`.
# @noRd
.trajectory_feature_values <- function(proj, cell_meta, cells, color_by, col_name,
                                       log2_norm = NULL, impute_weights = NULL) {
  if (identical(color_by, "cell_metadata")) {
    if (!(col_name %in% colnames(cell_meta))) {
      rlang::abort(sprintf("Column '%s' not found in cell metadata.", col_name))
    }
    values <- cell_meta[[col_name]]
    names(values) <- rownames(cell_meta)
    return(values[cells])
  }
  fmat <- proj[[color_by]]
  if (!(col_name %in% rownames(fmat))) {
    rlang::abort(sprintf("Feature '%s' not found in assay '%s'.", col_name, color_by))
  }
  # Impute over the full cell set the weights were built on, then select `cells`;
  # subsetting before imputation would drop cells the weights reference.
  if (!is.null(impute_weights)) {
    dense <- impute_matrix(fmat[col_name, , drop = FALSE], impute_weights, verbose = FALSE)
    vals <- as.numeric(dense[1, cells])
  } else {
    vals <- as.numeric(rlang::with_options(
      as.matrix(fmat[col_name, cells, drop = FALSE]),
      rlib_message_verbosity = "quiet"
    ))
  }
  if (is.null(log2_norm)) log2_norm <- tolower(color_by) == "genescorematrix"
  if (isTRUE(log2_norm)) vals <- log2(vals + 1)
  names(vals) <- cells
  vals
}

#' Plot a trajectory on an embedding
#'
#' @param proj (MarchRProject) Project with a fitted trajectory.
#' @param trajectory (character) Pseudotime column name. Default "trajectory".
#' @param embedding (character) Embedding name. Default "UMAP".
#' @param color_by (character) "cell_metadata" or an assay name. Default "cell_metadata".
#' @param col_name (character) Metadata column or feature name. Default `trajectory`.
#' @param log2_norm (logical/NULL) log2 feature values; auto for GeneScoreMatrix if NULL. Default NULL.
#' @param impute_weights (list/NULL) Impute weights from `get_impute_weights()`. Default NULL.
#' @param continuous_set (character) Continuous palette. Default "horizonExtra".
#' @param discrete_set (character) Discrete palette. Default "stallion".
#' @param size (numeric) Point size. Default 0.2.
#' @param add_arrow (logical) Overlay a smoothed pseudotime arrow. Default TRUE.
#' @param smooth_window (integer) Arrow centroid smoothing window. Default 5.
#' @param quant_cut (numeric/NULL) Quantile clip for feature coloring. Default c(0.01, 0.99).
#' @param plot_as (character/NULL) Passed to `plot_embedding.default`. Default NULL.
#' @param rastr (logical) Rasterize points. Default FALSE.
#' @return A `ggplot`.
#' @details Ports ArchR's `plotTrajectory`. Returns only the embedding panel (ArchR also
#'   returns a pseudotime-vs-value panel). Imputation is opt-in via `impute_weights`.
#' @export
plot_trajectory <- function(proj, trajectory = "trajectory", embedding = "UMAP",
                            color_by = "cell_metadata", col_name = trajectory,
                            log2_norm = NULL, impute_weights = NULL,
                            continuous_set = "horizonExtra", discrete_set = "stallion",
                            size = 0.2, add_arrow = TRUE, smooth_window = 5L,
                            quant_cut = c(0.01, 0.99), plot_as = NULL, rastr = FALSE) {
  UseMethod("plot_trajectory")
}

#' @export
plot_trajectory.MarchRProject <- function(proj, trajectory = "trajectory", embedding = "UMAP",
                                          color_by = "cell_metadata", col_name = trajectory,
                                          log2_norm = NULL, impute_weights = NULL,
                                          continuous_set = "horizonExtra", discrete_set = "stallion",
                                          size = 0.2, add_arrow = TRUE, smooth_window = 5L,
                                          quant_cut = c(0.01, 0.99), plot_as = NULL, rastr = FALSE) {
  assert_for(proj, "MarchRProject")
  meta <- .restore_project_cell_metadata(proj)
  emb <- .fetch_embedding(meta, embedding)
  rownames(emb) <- rownames(meta)

  if (!(trajectory %in% colnames(meta))) {
    rlang::abort(sprintf("Trajectory column '%s' not found. Run add_trajectory() first.", trajectory))
  }
  pt <- meta[[trajectory]]
  names(pt) <- rownames(meta)

  if (identical(color_by, "cell_metadata")) {
    values <- .trajectory_feature_values(proj, meta, rownames(emb), color_by, col_name)
    clip <- !identical(col_name, trajectory)
    p <- plot_embedding.default(
      x = values, embedding = emb,
      colors_continuous = palette_continuous(continuous_set),
      colors_discrete = palette_discrete(discrete_set),
      quant_cut = if (clip) quant_cut else c(0, 1),
      size = size, plot_as = plot_as, rastr = rastr, verbose = FALSE
    )
  } else {
    vals <- .trajectory_feature_values(
      proj, meta, rownames(emb), color_by, col_name, log2_norm, impute_weights
    )
    p <- plot_embedding.default(
      x = vals, embedding = emb,
      colors_continuous = palette_continuous(continuous_set),
      quant_cut = quant_cut, size = size, plot_as = plot_as, rastr = rastr, verbose = FALSE
    )
  }

  if (add_arrow) {
    on <- !is.na(pt[rownames(emb)])
    df <- data.frame(x = emb[on, 1], y = emb[on, 2], t = pt[rownames(emb)][on])
    df <- df[order(df$t), ]
    bin <- floor(df$t / 1.01)
    cx <- tapply(df$x, bin, mean)
    cy <- tapply(df$y, bin, mean)
    arrow_df <- data.frame(
      x = .trajectory_roll_mean(as.numeric(cx), smooth_window),
      y = .trajectory_roll_mean(as.numeric(cy), smooth_window)
    )
    p <- p + ggplot2::geom_path(
      data = arrow_df, ggplot2::aes(x = .data$x, y = .data$y),
      inherit.aes = FALSE, linewidth = 0.6,
      arrow = ggplot2::arrow(type = "closed", length = ggplot2::unit(0.1, "inches"))
    )
  }
  p
}

########################################################################
# plot_trajectory_profile
########################################################################

#' Plot a feature's dynamics across pseudotime
#'
#' @param proj (MarchRProject) Project with a fitted trajectory.
#' @param trajectory (character) Pseudotime column name. Default "trajectory".
#' @param color_by (character) "cell_metadata" or an assay name. Default "cell_metadata".
#' @param col_name (character) Metadata column or feature name for the y axis. Default `trajectory`.
#' @param log2_norm (logical/NULL) log2 feature values; auto for GeneScoreMatrix if NULL. Default NULL.
#' @param impute_weights (list/NULL) Impute weights from `get_impute_weights()`. Default NULL.
#' @param continuous_set (character) Continuous palette for the pseudotime color. Default "horizonExtra".
#' @param quant_cut (numeric/NULL) Quantile clip for the y values. Default c(0.01, 0.99).
#' @param smooth (logical) Overlay a `geom_smooth` trend line. Default TRUE.
#' @param smooth_span (numeric) loess span for the trend line. Default 0.75.
#' @param size (numeric) Point size. Default 0.5.
#' @param rastr (logical) Rasterize points. Default FALSE.
#' @return A `ggplot` of value (y) versus pseudotime (x), colored by pseudotime.
#' @details Ports the pseudotime-vs-value panel of ArchR's `plotTrajectory` (its second
#'   list element). Compose with the embedding panel from `plot_trajectory()` using
#'   `patchwork` (`plot_trajectory(...) + plot_trajectory_profile(...)`).
#' @export
plot_trajectory_profile <- function(proj, trajectory = "trajectory",
                                    color_by = "cell_metadata", col_name = trajectory,
                                    log2_norm = NULL, impute_weights = NULL,
                                    continuous_set = "horizonExtra",
                                    quant_cut = c(0.01, 0.99),
                                    smooth = TRUE, smooth_span = 0.75,
                                    size = 0.5, rastr = FALSE) {
  UseMethod("plot_trajectory_profile")
}

#' @export
plot_trajectory_profile.MarchRProject <- function(proj, trajectory = "trajectory",
                                                  color_by = "cell_metadata",
                                                  col_name = trajectory,
                                                  log2_norm = NULL, impute_weights = NULL,
                                                  continuous_set = "horizonExtra",
                                                  quant_cut = c(0.01, 0.99),
                                                  smooth = TRUE, smooth_span = 0.75,
                                                  size = 0.5, rastr = FALSE) {
  assert_for(proj, "MarchRProject")
  meta <- .restore_project_cell_metadata(proj)
  if (!(trajectory %in% colnames(meta))) {
    rlang::abort(sprintf("Trajectory column '%s' not found. Run add_trajectory() first.", trajectory))
  }
  pt <- meta[[trajectory]]
  names(pt) <- rownames(meta)
  on_cells <- names(pt)[!is.na(pt)]
  if (length(on_cells) == 0) {
    rlang::abort("No cells lie on the trajectory (all pseudotime values are NA).")
  }

  vals <- .trajectory_feature_values(
    proj, meta, on_cells, color_by, col_name, log2_norm, impute_weights
  )
  if (!is.numeric(vals)) {
    rlang::abort("plot_trajectory_profile requires a numeric feature or column for the y axis.")
  }

  df <- data.frame(pseudotime = as.numeric(pt[on_cells]), value = as.numeric(vals),
                   stringsAsFactors = FALSE)
  df <- df[order(df$pseudotime), ]
  if (!is.null(quant_cut)) {
    qs <- stats::quantile(df$value, quant_cut, na.rm = TRUE, names = FALSE)
    df$value[df$value < qs[1]] <- qs[1]
    df$value[df$value > qs[2]] <- qs[2]
  }

  gg <- ggplot2::ggplot(
    df, ggplot2::aes(x = .data$pseudotime, y = .data$value, color = .data$pseudotime)
  ) +
    .point_geom(size = size, rastr = rastr) +
    ggplot2::scale_color_gradientn(
      colors = palette_continuous(continuous_set), name = "PseudoTime"
    ) +
    ggplot2::labs(x = "PseudoTime", y = col_name) +
    theme_archr()

  if (smooth) {
    gg <- gg + ggplot2::geom_smooth(
      method = "loess", span = smooth_span, color = "black",
      formula = y ~ x
    )
  }
  gg
}
