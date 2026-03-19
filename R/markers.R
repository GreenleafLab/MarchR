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

  # Run BPCells marker_features
  result <- BPCells::marker_features(mat, groups, method = method)

  # Add adjusted p-values and log2 fold change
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

  # Concatenate matrices across datasets
  matrices <- list()
  all_groups <- c()
  for (dset_name in dataset_names) {
    if (!assay_name %in% get_assay_names(proj$datasets[[dset_name]])) {
      next
    }
    mat <- get_matrix(proj, dataset_name = dset_name, assay_name = assay_name)
    matrices[[dset_name]] <- mat

    # Resolve groups for this dataset
    dset_groups <- .resolve_groups(proj$datasets[[dset_name]], group_by)
    all_groups <- c(all_groups, dset_groups)
  }

  assertthat::assert_that(
    length(matrices) > 0,
    msg = sprintf("No datasets contain assay '%s'.", assay_name)
  )

  # Combine matrices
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

  # Run BPCells marker_features
  result <- BPCells::marker_features(combined_mat, all_groups, method = method)

  # Add adjusted p-values and log2 fold change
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

  # Remove NAs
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

  # Filter by p-value
  result <- marker_result %>%
    dplyr::filter(p_val_adj < p_val_cutoff)

  # Filter by fold change direction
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

  # Optionally limit to top N per group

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
