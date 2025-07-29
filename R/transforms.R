# Copyright 2025 BPCellsProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

#################
# Normalizations
#################

#' Normalization helper functions
#'
#' Apply standard normalizations to a `(features x cells)` counts matrix.
#'
#' @rdname normalize
#' @param mat (Matrix-like) Counts matrix with dimensions `(features x cells)`. Can be type `IterableMatrix`, `base::matrix`, or `Matrix::dgCMatrix`.
#' @param scale_factor (numeric) Scaling factor to multiply matrix by during normalization (see formulas below).
#' @param threads (integer) Number of threads to use.
#' @returns
#'
#' Normalized matrix with the same dimensions and type as the input matrix `mat`. If the input matrix `mat` is missing, returns
#' a copy of the original function with the other arguments pre-defined (see Details).
#'
#' **Normalization equations**
#'
#' Let \eqn{x_{ij}} be the value of `mat` in row (feature) \eqn{i} and column (cell) \eqn{j}.
#' Then the corresponding normalized value of the output \eqn{\tilde{x}_{ij}} is calculated as:
#'
#'   - `normalize_log`: \eqn{\tilde{x}_{ij} = \log(\frac{x_{ij} \cdot \text{scaleFactor}}{\text{colSum}_j} + 1)}
#' @details
#' **Passing to `normalize_method` parameters with non-default arguments**
#'
#' Other BPCells functions like `select_features_variance()` take a `normalize_method` argument, which can be set to `normalize_log` to
#' perform log-normalization with default arguments prior to feature selection. If non-default arguments are required, it is possible to
#' omit the `mat` argument but set custom parameters as desired. For instance `normalize_log(scale_factor=1e5)` is roughly equivalent to
#' `function(mat) normalize_log(mat, scale_factor=1e5)`. This works because when the `mat` argument is missing, the return value is a
#' copy of the original function with all other arguments pre-defined (an example of partial function application in computer science terms).
#'
#' **Related functions from other packages**
#' - `normalize_log`: Corresponds to `Seurat::NormalizeData()` with its default "LogNormalize" method.
#' @examples
#' set.seed(12345)
#' base_r_mat <- matrix(rpois(4*5, lambda=1), nrow=4, ncol=5)
#' base_r_mat
#'
#' mat <- as(base_r_mat, "IterableMatrix")
#'
#' #######################################################################
#' ## normalize_log() examples
#' #######################################################################
#' normalize_log(mat)
#'
#' ## normalizations work on dgCMatrix and base matrix objects also
#' normalize_log(as(mat, "dgCMatrix"))
#'
#' normalize_log(base_r_mat)
#'
#' ## normalization functions can also be called with partial arguments
#' partial_log <- normalize_log(scale_factor = 1e5)
#' partial_log
#'
#' partial_log(mat)
#'
#' @export
normalize_log <- function(mat, scale_factor = 1e4, threads = 1L) {
  assert_greater_than_zero(scale_factor)
  assert_is_wholenumber(threads)
  if (rlang::is_missing(mat)) {
    return(create_partial())
  }
  assert_is_mat(mat)
  read_depth <- matrix_stats(
    mat,
    col_stats = "mean",
    threads = threads
  )$col_stats["mean", ] *
    nrow(mat)
  mat <- mat %>% multiply_cols(1 / read_depth)
  return(log1p(mat * scale_factor))
}


#' @rdname normalize
#' @param feature_means (numeric, optional) Pre-calculated means of the features to normalize by (`rowMeans(mat)` by default).
#' If `feature_means` has names and `mat` has row names, match values by name.
#' Otherwise, assume `feature_means` has the same length and ordering as the matrix rows.
#' @returns - `normalize_tfidf`: \eqn{\tilde{x}_{ij} = \log(\frac{x_{ij} \cdot \text{scaleFactor}}{\text{rowMean}_i\cdot \text{colSum}_j} + 1)}
#' @details - `normalize_tfidf`: This follows the formula from Stuart, Butler et al. 2019, matching the default behavior of `Signac::RunTFIDF()`. This also matches the normalization used within `ArchR::addIterativeLSI()`, but with `binarize = FALSE`.
#' @examples
#' #######################################################################
#' ## normalize_tfidf() example
#' #######################################################################
#' normalize_tfidf(mat)
#'
#' @export
normalize_tfidf <- function(
  mat,
  feature_means = NULL,
  scale_factor = 1e4,
  threads = 1L
) {
  BPCells:::assert_greater_than_zero(scale_factor)
  assert_is_wholenumber(threads)
  if (rlang::is_missing(mat)) {
    return(create_partial())
  }
  assert_is_mat(mat)
  # If feature means are passed in, only need to calculate term frequency
  if (is.null(feature_means)) {
    mat_stats <- matrix_stats(
      mat,
      row_stats = "mean",
      col_stats = "mean",
      threads = threads
    )
    feature_means <- mat_stats$row_stats["mean", ]
    read_depth <- mat_stats$col_stats["mean", ] * nrow(mat)
  } else {
    assert_is_numeric(feature_means)
    if (!is.null(names(feature_means)) && !is.null(rownames(mat))) {
      # Make sure every name in feature means exists in rownames(mat)
      assert_true(all(rownames(mat) %in% names(feature_means)))
      # subset feature_means to the rownames of mat in the case there is a length mismatch
      # but the feature names all exist in feature_means,
      feature_means <- feature_means[rownames(mat)]
    } else {
      assert_len(feature_means, nrow(mat))
    }
    read_depth <- matrix_stats(
      mat,
      col_stats = "mean",
      threads = threads
    )$col_stats["mean", ] *
      nrow(mat)
  }
  tf <- mat %>% multiply_cols(1 / read_depth)
  idf <- 1 / feature_means
  tf_idf_mat <- tf %>% multiply_rows(idf)
  return(log1p(tf_idf_mat * scale_factor))
}
