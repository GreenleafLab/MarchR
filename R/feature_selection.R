########################################################################
# Feature selection
########################################################################

#' Feature selection functions
#'
#' Apply a feature selection method to a non-normalized `(features x cells)` matrix.  We recommend using counts matrices as input and to
#' apply normalizations prior to feature selection via the normalize argument (if available).
#' Instead of directly subsetting the input matrix,
#' an output dataframe is returned, indicating which features are highly variable, and the scoring of each feature.
#' @rdname feature_selection
#' @param mat (IterableMatrix) Counts matrix with dimensions `(features x cells)`.
#' @param num_feats (numeric) Number of features to mark as highly_variable. Integer values are
#'   used directly as the feature count. Values in `(0, 1)` are interpreted as a fraction of
#'   features (e.g. `0.05` selects the top 5%). Default `25000L` (matches `select_features_top()`
#'   and ArchR's `varFeatures` for iterative-LSI workflows on tile/peak matrices).
#' @param normalize_method (function) Used to normalize the matrix prior to feature selection by calling `normalize_method(mat)` if it is not `NULL`.
#' For example, pass `normalize_log()` or `normalize_tfidf()`.
#' @param threads (integer) Number of threads to use. Also overrides the threads argument in `normalize_method`
#' @returns
#' Return a dataframe with the following columns:
#' - `feature`: Feature name.
#' - `score`: Scoring of the feature, depending on the method used.
#' - `highly_variable`: Logical vector of whether the feature is highly variable.
#'
#' Each different feature selection method will have a different scoring method.
#' Consider a matrix \eqn{X}, where the row index \eqn{i} refers to each feature
#' and the column index \eqn{j} refers to each cell. For each feature \eqn{x_{i} \in X}, we define the following feature-selection scores:
#' - `select_features_variance`: \eqn{\mathrm{Score}(x_i) = \frac{1}{n - 1} \sum_{j=1}^{n} \bigl(x_{ij} - \bar{x}_i\bigr)^2}
#' @examples
#' ## Prep data
#' set.seed(12345)
#' mat <- matrix(rpois(5*8, lambda=1), nrow=5, ncol=8)
#' rownames(mat) <- paste0("gene", seq_len(nrow(mat)))
#' mat
#' mat <- as(mat, "IterableMatrix")
#'
#'
#' #######################################################################
#' ## select_features_variance() examples
#' #######################################################################
#' select_features_variance(
#'     mat,
#'     num_feats=2,
#'     normalize_method=normalize_log
#' )
#'
#' ## Because of how the BPCells `normalize` functions behave when the matrix
#' ## argument is missing, we can also customize the normalization parameters
#' ## using partial arguments:
#' variable_features <- select_features_variance(
#'     mat,
#'     num_feats=2,
#'     normalize_method=normalize_log(scale_factor=20)
#' )
#' ## One can then filter to only variable features using the subset operator:
#' mat[variable_features$feature[variable_features$highly_variable],]
#'
#' @seealso `normalize_tfidf()` `normalize_log()`
#' @name feature_selection
#' @aliases select_features_variance select_features_dispersion select_features_mean select_features_binned_dispersion select_features_top
#' @param feature_means (numeric or NULL) Optional precomputed row means for
#'   `select_features_top()`. Named values are aligned to `rownames(mat)`;
#'   unnamed values must already be in matrix-row order. When `NULL` (default),
#'   the means are computed from `mat`.
NULL

#' @export
#' @noRd
select_features_variance <- function(
  mat,
  num_feats = 25000L,
  normalize_method = NULL,
  threads = get_threads(),
  ...
) {
  if (rlang::is_missing(mat)) {
    return(create_s3_partial())
  }
  UseMethod("select_features_variance")
}
#' @rdname feature_selection
#' @export
select_features_variance.default <- function(
  mat,
  num_feats = 25000L,
  normalize_method = NULL,
  threads = get_threads()
) {
  assert_greater_than_zero(num_feats)
  assert_len(num_feats, 1)
  assert_is_wholenumber(threads)
  if (rlang::is_missing(mat)) {
    return(create_partial())
  }
  assert_is_mat(mat)
  if (num_feats < 1 && num_feats > 0) {
    num_feats <- floor(nrow(mat) * num_feats)
  }
  if (min(max(num_feats, 0), nrow(mat)) != num_feats) {
    rlang::warn(add_timestamp(sprintf(
      "Number of features asked for (%s) is greater than the number of features in the matrix (%s).",
      num_feats,
      nrow(mat)
    )))
  }
  num_feats <- min(max(num_feats, 0), nrow(mat))
  if (!is.null(normalize_method)) {
    mat <- partial_apply(
      normalize_method,
      threads = threads,
      .missing_args_error = FALSE
    )(mat)
  }
  features_df <- tibble::tibble(
    feature = rownames(mat),
    score = matrix_stats(
      mat,
      row_stats = "variance",
      threads = threads,
    )$row_stats["variance", ]
  ) %>%
    dplyr::mutate(
      highly_variable = dplyr::row_number(dplyr::desc(score)) <= num_feats
    )
  return(features_df)
}

#' @rdname feature_selection
#' @returns
#' - `select_features_dispersion`: \eqn{\mathrm{Score}(x_i) = \frac{\frac{1}{n - 1} \sum_{j=1}^{n} \bigl(x_{ij} - \bar{x}_i\bigr)^2}{\bar{x}_i}}
#' @examples
#' #######################################################################
#' ## select_features_dispersion() example
#' #######################################################################
#' select_features_dispersion(
#'   mat,
#'   num_feats = 2,
#'   normalize_method = normalize_log
#' )
#'
#'
#' @export
#' @noRd
select_features_dispersion <- function(
  mat,
  num_feats = 0.05,
  normalize_method = NULL,
  threads = get_threads(),
  ...
) {
  if (rlang::is_missing(mat)) {
    return(create_s3_partial())
  }
  UseMethod("select_features_dispersion")
}
#' @rdname feature_selection
#' @export
select_features_dispersion.default <- function(
  mat,
  num_feats = 0.05,
  normalize_method = NULL,
  threads = get_threads()
) {
  assert_greater_than_zero(num_feats)
  assert_len(num_feats, 1)
  assert_is_wholenumber(threads)
  if (rlang::is_missing(mat)) {
    return(create_partial())
  }
  assert_is_mat(mat)
  if (num_feats < 1 && num_feats > 0) {
    num_feats <- floor(nrow(mat) * num_feats)
  }
  if (min(max(num_feats, 0), nrow(mat)) != num_feats) {
    rlang::warn(add_timestamp(sprintf(
      "Number of features asked for (%s) is greater than the number of features in the matrix (%s).",
      num_feats,
      nrow(mat)
    )))
  }
  num_feats <- min(max(num_feats, 0), nrow(mat))
  if (!is(mat, "IterableMatrix") && canCoerce(mat, "IterableMatrix")) {
    mat <- as(mat, "IterableMatrix")
  }
  assert_for(mat, "IterableMatrix")
  if (!is.null(normalize_method)) {
    mat <- partial_apply(
      normalize_method,
      threads = threads,
      .missing_args_error = FALSE
    )(mat)
  }
  mat_stats <- matrix_stats(mat, row_stats = "variance", threads = threads)
  features_df <- tibble::tibble(
    feature = rownames(mat),
    score = mat_stats$row_stats["variance", ] / mat_stats$row_stats["mean", ]
  ) %>%
    dplyr::mutate(
      highly_variable = dplyr::row_number(dplyr::desc(score)) <= num_feats
    )
  return(features_df)
}

#' @rdname feature_selection
#' @returns
#' - `select_features_mean`: \eqn{\mathrm{Score}(x_i) = \frac{\sum_{j=1}^{n}\bigl(x_{ij}\bigr)}{n}}
#' @examples
#' #######################################################################
#' ## select_features_mean() example
#' #######################################################################
#' select_features_mean(
#'   mat,
#'   num_feats = 1,
#'   normalize_method = normalize_log
#' )
#'
#'
#' @export
#' @noRd
select_features_mean <- function(
  mat,
  num_feats = 0.05,
  normalize_method = NULL,
  threads = get_threads()
) {
  if (rlang::is_missing(mat)) {
    return(create_s3_partial())
  }
  UseMethod("select_features_mean")
}
#' @rdname feature_selection
#' @export
select_features_mean.default <- function(
  mat,
  num_feats = 0.05,
  normalize_method = NULL,
  threads = get_threads()
) {
  assert_greater_than_zero(num_feats)
  assert_is_wholenumber(threads)
  if (rlang::is_missing(mat)) {
    return(create_partial())
  }
  assert_is_mat(mat)
  if (num_feats < 1 && num_feats > 0) {
    num_feats <- floor(nrow(mat) * num_feats)
  }
  if (min(max(num_feats, 0), nrow(mat)) != num_feats) {
    rlang::warn(add_timestamp(sprintf(
      "Number of features asked for (%s) is greater than the number of features in the matrix (%s).",
      num_feats,
      nrow(mat)
    )))
  }
  num_feats <- min(max(num_feats, 0), nrow(mat))
  if (!is.null(normalize_method)) {
    mat <- partial_apply(
      normalize_method,
      threads = threads,
      .missing_args_error = FALSE
    )(mat)
  }
  # get the sum of each feature, binarized
  features_df <- tibble::tibble(
    feature = rownames(mat),
    score = matrix_stats(mat, row_stats = "mean", threads = threads)$row_stats[
      "mean",
    ]
  ) %>%
    dplyr::mutate(
      highly_variable = dplyr::row_number(dplyr::desc(score)) <= num_feats
    )
  return(features_df)
}

#' @rdname feature_selection
#' @param n_bins (integer) Number of bins to split features into in order to control for the relationship between mean expression and dispersion (see details).
#' @returns
#'  - `select_features_binned_dispersion`: Process described in `details`.
#' @details
#' `select_features_binned_dispersion` implements the approach from Satija et al. 2015:
#'  1. Bin features into equal-width bins by `log1p(mean)`
#'  2. Calculate dispersion of each feature as `log(variance / mean)`
#'  3. Z-score normalize dispersion within each bin, and select highest normalized dispersion across all bins
#'
#' If the number of features within a bin is equal to 1, then the mean dispersion for that bin is set to 1.
#'
#' This should be equivalent to `Seurat::FindVariableFeatures()` with `selection.method="mean.var.plot"`
#'  and `scanpy.pp.highly_variable_genes()` with `flavor="seurat"`.
#' @examples
#' #######################################################################
#' ## select_features_binned_dispersion() example
#' #######################################################################
#' select_features_binned_dispersion(
#'   mat,
#'   num_feats = 2,
#'   n_bins = 2
#' )
#'
#'
#' @export
#' @noRd
select_features_binned_dispersion <- function(
  mat,
  num_feats = 0.05,
  n_bins = 20,
  threads = get_threads()
) {
  if (rlang::is_missing(mat)) {
    return(create_s3_partial())
  }
  UseMethod("select_features_binned_dispersion")
}
#' @rdname feature_selection
#' @export
select_features_binned_dispersion.default <- function(
  mat,
  num_feats = 0.05,
  n_bins = 20,
  threads = get_threads()
) {
  assert_greater_than_zero(num_feats)
  assert_len(num_feats, 1)
  assert_is_wholenumber(n_bins)
  assert_len(n_bins, 1)
  assert_greater_than_zero(n_bins)
  assert_is_wholenumber(threads)
  if (rlang::is_missing(mat)) {
    return(create_partial())
  }
  assert_is_mat(mat)
  if (num_feats < 1 && num_feats > 0) {
    num_feats <- floor(nrow(mat) * num_feats)
  }
  if (min(max(num_feats, 0), nrow(mat)) != num_feats) {
    rlang::warn(add_timestamp(sprintf(
      "Number of features asked for (%s) is greater than the number of features in the matrix (%s).",
      num_feats,
      nrow(mat)
    )))
  }
  num_feats <- min(max(num_feats, 0), nrow(mat))
  # Calculate row information for dispersion
  mat_stats <- matrix_stats(mat, row_stats = c("variance"), threads = threads)
  feature_means <- mat_stats$row_stats["mean", ]
  feature_vars <- mat_stats$row_stats["variance", ]
  # Calculate dispersion, and log normalize
  feature_dispersion <- feature_vars / feature_means
  feature_dispersion[feature_dispersion == 0] <- NA
  feature_dispersion <- log(feature_dispersion)
  feature_dispersion[feature_means == 0] <- 0
  feature_means <- log1p(feature_means)
  features_df <- tibble::tibble(
    feature = names(feature_means),
    var = feature_vars,
    mean = feature_means,
    dispersion = feature_dispersion
  )
  # Bin by mean, and normalize dispersion with each bin
  features_df <- features_df %>%
    dplyr::mutate(bin = cut(mean, n_bins, labels = FALSE)) %>%
    dplyr::group_by(bin) %>%
    dplyr::mutate(
      score = (dispersion - mean(dispersion)) / sd(dispersion),
      score = if (dplyr::n() == 1) {
        1
      } else {
        score
      } # Set feats that are in bins with only one feat to have a norm dispersion of 1
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      highly_variable = dplyr::row_number(dplyr::desc(score)) <= num_feats
    ) %>%
    dplyr::select(c(
      "feature",
      "score",
      "highly_variable",
      "dispersion",
      "bin"
    )) %>%
    dplyr::rename("raw_log_dispersion" = "dispersion")
  return(features_df)
}

########################################################################
# Top Accessibility Feature Selection
########################################################################

#' @describeIn feature_selection Select features by total accessibility (rowMeans),
#'   optionally removing the most accessible universal-open outlier features first.
#'   Best for ATAC data (TileMatrix/PeakMatrix) where raw accessibility is a robust
#'   proxy for informativeness. Matches ArchR's \code{firstSelection = "top"}.
#' @param filter_quantile (numeric) Quantile threshold for removing universal-open
#'   outlier features. Features above this quantile by mean accessibility are excluded
#'   before selecting the top \code{num_feats}. Default \code{0.995} removes the top
#'   0.5%%, matching ArchR's \code{filterQuantile}.
#' @param n_total (numeric or NULL) Feature-set size for the removal count. NULL uses
#'   the matrix row count. Default NULL.
#' @param filter_top_features (integer or NULL) Exact number of the most accessible
#'   features to remove before selecting `num_feats`. When non-NULL, this takes
#'   precedence over the `filter_quantile` and `n_total` calculation. Default NULL.
#' @details Top-accessibility filtering is skipped when the number of nonzero
#'   features is at most 2.25 times the requested feature count. Zero-count
#'   features are never selected, and removal cannot exhaust the attainable
#'   requested feature set.
#' @export
select_features_top <- function(
  mat,
  num_feats = 25000,
  filter_quantile = 0.995,
  n_total = NULL,
  filter_top_features = NULL,
  feature_means = NULL,
  threads = get_threads(),
  ...
) {
  if (rlang::is_missing(mat)) {
    return(create_s3_partial())
  }
  UseMethod("select_features_top")
}

#' @export
select_features_top.default <- function(
  mat,
  num_feats = 25000,
  filter_quantile = 0.995,
  n_total = NULL,
  filter_top_features = NULL,
  feature_means = NULL,
  threads = get_threads(),
  ...
) {
  assert_greater_than_zero(num_feats)
  assert_len(num_feats, 1)
  assert_is_wholenumber(threads)
  if (!is.null(filter_top_features)) {
    assert_greater_than_zero(filter_top_features)
    assert_is_wholenumber(filter_top_features)
  }
  if (rlang::is_missing(mat)) {
    return(create_partial())
  }
  assert_is_mat(mat)

  # Support fractional num_feats (e.g. 0.5 = 50% of features)
  if (num_feats < 1 && num_feats > 0) {
    num_feats <- floor(nrow(mat) * num_feats)
  }

  if (length(filter_quantile) != 1L || !is.numeric(filter_quantile) ||
      !is.finite(filter_quantile) || filter_quantile < 0 || filter_quantile > 1) {
    rlang::abort("filter_quantile must be a finite number between 0 and 1.")
  }
  if (!is.null(n_total) && (length(n_total) != 1L || !is.numeric(n_total) ||
      !is.finite(n_total) || n_total < 0)) {
    rlang::abort("n_total must be NULL or a finite non-negative number.")
  }

  if (is.null(feature_means)) {
    feature_means <- matrix_stats(
      mat, row_stats = "mean", threads = threads
    )$row_stats["mean", ]
  } else {
    assert_is_numeric(feature_means)
    assert_len(feature_means, nrow(mat))
    if (!is.null(names(feature_means)) && !is.null(rownames(mat)) &&
          !identical(names(feature_means), rownames(mat))) {
      if (!all(rownames(mat) %in% names(feature_means))) {
        rlang::abort(
          "Named `feature_means` must contain every feature in `rownames(mat)`."
        )
      }
      feature_means <- feature_means[rownames(mat)]
    }
  }
  n_nonzero <- sum(is.finite(feature_means) & feature_means > 0)
  if (n_nonzero == 0L) {
    rlang::abort("No nonzero features available for top-accessibility selection.")
  }
  target <- min(num_feats, n_nonzero)

  # Rank features by mean accessibility (descending)
  rank_desc <- rank(-feature_means, ties.method = "first")

  # Exclude universally open tiles that would dominate TF-IDF normalization.
  # An explicit count takes precedence over the legacy quantile calculation.
  n_remove <- if (n_nonzero <= 2.25 * num_feats) {
    0L
  } else if (!is.null(filter_top_features)) {
    as.integer(filter_top_features)
  } else if (is.null(n_total)) {
    ceiling((1 - filter_quantile) * nrow(mat))
  } else {
    floor((1 - filter_quantile) * n_total)
  }
  n_remove <- min(n_remove, max(0, n_nonzero - target))
  is_outlier <- rank_desc <= n_remove

  # Select the next num_feats features after removing outliers
  adjusted_rank <- rank_desc - n_remove
  is_selected <- !is_outlier & adjusted_rank >= 1 & adjusted_rank <= target

  features_df <- tibble::tibble(
    feature = rownames(mat),
    score = feature_means,
    highly_variable = is_selected
  )
  return(features_df)
}
