# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

#' Apply a function to matrices in an assay
#'
#' Can either return the modified dataset/project with the new assay, or return the resulting matrices.
#' Helps to provide a consistent interface with operations that can be applied across entire assays, such as normalizations.
#' @param x (`MarchR::MarchRDataset`, or `MarchR::MarchRProject`) Input to apply the function to.
#' @param FUN (function) Function to apply to the matrices in the assay.
#' The function should take a matrix as input and return a matrix.
#' @param assay_name (character) Name of the assay to apply the function to. If not provided, defaults to the first assay in the dataset.
#' @param output_assay_name (character) Name of the assay to store the results in.
#' If not provided, overwrites the original assay with the results.
#' @param dataset_names (character) Names of the datasets to apply the function to. If not provided, defaults to all datasets in the project.
#' @param return_matrix (logical) If `TRUE`, returns the resulting matrices instead of modifying the dataset/project
#' @keywords internal
#' @name apply_to_assay
NULL

#' @keywords internal
#' @export
#' @noRd
apply_to_assay <- function(
  x,
  FUN,
  assay_name = character(0),
  output_assay_name = character(0),
  return_matrix = FALSE,
  ...
) {
  UseMethod("apply_to_assay")
}
#' @rdname apply_to_assay
#' @export
#' @keywords internal
apply_to_assay.MarchRDataset <- function(
  x,
  FUN,
  assay_name = character(0),
  output_assay_name = character(0),
  return_matrix = FALSE,
  ...
) {
  assay_name <- select_assay_name(x, assay_name)
  if (length(output_assay_name) == 0) {
    output_assay_name <- assay_name
  }
  mat <- x[[assay_name, ]]
  res_mat <- FUN(mat, ...)
  if (return_matrix) {
    return(res_mat)
  }
  x <- x %>%
    add_matrix(res_mat, mat_name = output_assay_name, overwrite = TRUE)
  return(x)
}
#' @rdname apply_to_assay
#' @param dataset_names (character) Names of the datasets to apply the function to. If not provided, defaults to all datasets in the project.
#' @param apply_as_single_matrix  (logical) If `TRUE`, applies `FUN` on the entire assay as a single matrix, rather than being applied on each matrix
#' separately.  This is useful for functions that require information across multiple matrices in an assay such as `rowMeans` or `rowVars`.
#' Requires all specified datasets for the assay to have the same features (rows).
#' @keywords internal
#' @export
apply_to_assay.MarchRProject <- function(
  x,
  FUN,
  assay_name = character(0),
  dataset_names = character(0),
  output_assay_name = character(0),
  return_matrix = FALSE,
  apply_as_single_matrix = FALSE,
  ...
) {
  assert_is_character(dataset_names)
  dataset_names <- select_dataset_names(x, dataset_names)
  assay_name <- select_assay_name(x, assay_name)
  input_matrices <- x$datasets[names(x$datasets) %in% dataset_names] %>%
    purrr::map(
      # only Grab the assay if it exists in the dataset, otherwise return NULL
      ~ tryCatch(.x[[assay_name, ]], error = function(e) NULL)
    )
  if (length(output_assay_name) == 0) {
    output_assay_name <- assay_name
  }
  if (apply_as_single_matrix) {
    assertthat::assert_that(
      all(unlist(validate_assay_alignment(x, assay_name))),
      msg = paste(
        "All matrices in an assay across specified datasets must be aligned"
      )
    )
    # Get the lengths of input matrices
    input_lengths <- purrr::map_int(input_matrices, ncol)
    ends <- cumsum(input_lengths)
    starts <- c(1, head(ends, -1) + 1)
    # note: I think this only works if we are doing normalizations,
    # or ops that don't change cell dim
    input_mat <- do.call(cbind, input_matrices)
    res_mat <- FUN(input_mat, ...)
    # Split the result back into the list of matrices
    res_matrices <- purrr::map2(
      starts,
      ends,
      ~ res_mat[, .x:.y, drop = FALSE]
    )
    names(res_matrices) <- names(input_matrices)
  } else {
    res_matrices <- list()
    res_matrices <- purrr::map(
      input_matrices,
      function(mat) {
        FUN(mat, ...)
      }
    )
  }
  if (return_matrix) {
    return(res_matrices)
  }
  for (dset_name in names(res_matrices)) {
    x <- add_matrix(
      x,
      res_matrices[[dset_name]],
      mat_name = output_assay_name,
      dataset_name = dset_name,
      overwrite = TRUE
    )
  }
  return(x)
}


#################
# Normalizations
#################

#' Normalization helper functions
#'
#'
#' Apply standard normalizations to a `(features x cells)` counts matrix.
#'
#' @rdname normalize
#' @param x (Matrix-like; `MarchR::MarchRDataset`, or `MarchR::MarchRProject`) Input to normalize.
#'
#' If Matrix-like, Counts matrix with dimensions `(features x cells)`.
#'
#' If `MarchRDataset` or `MarchRProject`, objects with a matrix assay.
#' @param scale_factor (numeric) Scaling factor to multiply matrix by during normalization (see formulas below).
#' @param threads (integer) Number of threads to use.
#' @returns
#'
#' Normalized matrix with the same dimensions and type as the input matrix `x`. If the input matrix `x` is missing, returns
#' a copy of the original function with the other arguments pre-defined (see Details).
#'
#' **Normalization equations**
#'
#' Let \eqn{x_{ij}} be the value of `x` in row (feature) \eqn{i} and column (cell) \eqn{j}.
#' Then the corresponding normalized value of the output \eqn{\tilde{x}_{ij}} is calculated as:
#'
#'   - `normalize_log`: \eqn{\tilde{x}_{ij} = \log(\frac{x_{ij} \cdot \text{scaleFactor}}{\text{colSum}_j} + 1)}
#' @details
#' **Passing to `normalize_method` parameters with non-default arguments**
#'
#' Other BPCells functions like `select_features_variance()` take a `normalize_method` argument, which can be set to `normalize_log` to
#' perform log-normalization with default arguments prior to feature selection. If non-default arguments are required, it is possible to
#' omit the `x` argument but set custom parameters as desired. For instance `normalize_log(scale_factor=1e5)` is roughly equivalent to
#' `function(x) normalize_log(x, scale_factor=1e5)`. This works because when the `x` argument is missing, the return value is a
#' copy of the original function with all other arguments pre-defined (an example of partial function application in computer science terms).
#'
#' **Related functions from other packages**
#' - `normalize_log`: Corresponds to `Seurat::NormalizeData()` with its default "LogNormalize" method.
#' @examples
#' set.seed(12345)
#' base_r_mat <- matrix(rpois(4 * 5, lambda = 1), nrow = 4, ncol = 5)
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
#'
#' ## normalization functions can also be called with partial arguments
#' partial_log <- normalize_log(scale_factor = 1e3)
#' partial_log
#'
#' partial_log(mat)
#'
#' @name normalize
#' @aliases normalize_log normalize_tfidf
NULL

#' @export
#' @noRd
normalize_log <- function(x, scale_factor = 1e4, threads = 1L, ...) {
  if (rlang::is_missing(x)) {
    return(create_s3_partial())
  }
  UseMethod("normalize_log")
}

#' @rdname normalize
#' @export
normalize_log.Matrix <- function(
  x,
  scale_factor = 1e4,
  threads = 1L
) {
  assert_greater_than_zero(scale_factor)
  assert_is_wholenumber(threads)
  assert_is_mat(x)
  read_depth <- matrix_stats(
    x,
    col_stats = "mean",
    threads = threads
  )$col_stats["mean", ] *
    nrow(x)
  mat <- x %>% multiply_cols(1 / read_depth)
  return(log1p(mat * scale_factor))
}
#' @rdname normalize
#' @export
normalize_log.matrix <- normalize_log.Matrix

#' @rdname normalize
#' @export
normalize_log.IterableMatrix <- normalize_log.Matrix


#' @inheritParams apply_to_assay
#' @rdname normalize
#' @export
normalize_log.MarchRDataset <- function(
  x,
  assay_name = character(0),
  output_assay_name = character(0),
  scale_factor = 1e4,
  return_matrix = FALSE,
  threads = 1L
) {
  assert_greater_than_zero(scale_factor)
  assert_is_wholenumber(threads)

  res <- apply_to_assay(
    x,
    FUN = normalize_log,
    assay_name = assay_name,
    output_assay_name = output_assay_name,
    return_matrix = return_matrix,
    scale_factor = scale_factor,
    threads = threads
  )
  return(res)
}
#' @inheritParams apply_to_assay.MarchRProject
#' @return If `return_matrix = TRUE`,  returns a named list of normalized matrices, with names corresponding to the datasets.
#' If `return_matrix = FALSE`, returns the modified `MarchRProject` object with normalized assays.
#' @rdname normalize
#' @export
normalize_log.MarchRProject <- function(
  x,
  assay_name = character(0),
  dataset_names = character(0),
  output_assay_name = character(0),
  scale_factor = 1e4,
  return_matrix = FALSE,
  threads = 1L
) {
  assert_greater_than_zero(scale_factor)
  assert_is_wholenumber(threads)

  x <- apply_to_assay(
    x,
    FUN = normalize_log,
    assay_name = assay_name,
    dataset_names = dataset_names,
    output_assay_name = output_assay_name,
    return_matrix = return_matrix,
    scale_factor = scale_factor,
    threads = threads
  )
  return(x)
}

#' @rdname normalize
#' @param feature_means (numeric, optional) Pre-calculated means of the features to normalize by (`rowMeans(mat)` by default).
#' If `feature_means` has names and `mat` has row names, match values by name.
#' Otherwise, assume `feature_means` has the same length and ordering as the matrix rows.
#' @param lsi_method (integer or character) Method for TF-IDF normalization to match ArchR's LSIMethod parameter:
#'   - `1` or `"tf-logidf"`: Term frequency multiplied by log(inverse document frequency) (Cusanovich et al. 2018)
#'   - `2` or `"log(tf-idf)"`: Log of (term frequency x inverse document frequency) - **ArchR default** (Stuart/Signac)
#'   - `3` or `"logtf-logidf"`: Log(term frequency) multiplied by log(inverse document frequency)
#'   - `4` or `"logtf-idf"`: Log(term frequency) multiplied by inverse document frequency
#' @returns - `normalize_tfidf`: When `lsi_method = 2` (default): \eqn{\tilde{x}_{ij} = \log(\frac{x_{ij} \cdot \text{scaleFactor}}{\text{rowMean}_i\cdot \text{colSum}_j} + 1)}
#' @details - `normalize_tfidf`: This follows the formula from Stuart, Butler et al. 2019, matching the default behavior of `Signac::RunTFIDF()`.
#' This also matches the normalization used within `ArchR::addIterativeLSI()` when `lsi_method = 2` and `binarize = FALSE`.
#' The `lsi_method` parameter allows you to select different TF-IDF variants as documented in ArchR.
#' @examples
#'
#' #######################################################################
#' ## normalize_tfidf() example
#' #######################################################################
#' normalize_tfidf(mat)
#'
#' ## Use different LSI methods matching ArchR
#' normalize_tfidf(mat, lsi_method = 1)  # tf-logidf (Cusanovich et al.)
#' normalize_tfidf(mat, lsi_method = 2)  # log(tf-idf) - default (Stuart/Signac)
#' normalize_tfidf(mat, lsi_method = 3)  # logtf-logidf
#' normalize_tfidf(mat, lsi_method = 4)  # logtf-idf
#'
#' @noRd
normalize_tfidf <- function(
  x,
  feature_means = NULL,
  scale_factor = 1e4,
  lsi_method = 2,
  threads = 1L,
  ...
) {
  if (rlang::is_missing(x)) {
    return(create_s3_partial())
  }
  UseMethod("normalize_tfidf")
}
#' @rdname normalize
#' @export
normalize_tfidf.Matrix <- function(
  x,
  feature_means = NULL,
  scale_factor = 1e4,
  lsi_method = 2,
  threads = 1L
) {
  BPCells:::assert_greater_than_zero(scale_factor)
  assert_is_wholenumber(threads)
  assert_is_mat(x)

  # Validate and normalize lsi_method parameter
  # Convert character method names to numeric codes
  if (is.character(lsi_method)) {
    lsi_method <- switch(lsi_method,
      "tf-logidf" = 1,
      "log(tf-idf)" = 2,
      "logtf-logidf" = 3,
      "logtf-idf" = 4,
      stop("Invalid lsi_method name. Use 'tf-logidf', 'log(tf-idf)', 'logtf-logidf', or 'logtf-idf'")
    )
  }

  # Validate numeric method
  if (!lsi_method %in% c(1, 2, 3, 4)) {
    stop("lsi_method must be 1, 2, 3, or 4 (or corresponding character name)")
  }

  # If feature means are passed in, only need to calculate term frequency
  if (is.null(feature_means)) {
    mat_stats <- matrix_stats(
      x,
      row_stats = "mean",
      col_stats = "mean",
      threads = threads
    )
    feature_means <- mat_stats$row_stats["mean", ]
    read_depth <- mat_stats$col_stats["mean", ] * nrow(x)
  } else {
    assert_is_numeric(feature_means)
    if (!is.null(names(feature_means)) && !is.null(rownames(x))) {
      # Make sure every name in feature means exists in rownames(mat)
      assert_true(all(rownames(x) %in% names(feature_means)))
      # subset feature_means to the rownames of mat in the case there is a length mismatch
      # but the feature names all exist in feature_means,
      feature_means <- feature_means[rownames(x)]
    } else {
      assert_len(feature_means, nrow(x))
    }
    read_depth <- matrix_stats(
      x,
      col_stats = "mean",
      threads = threads
    )$col_stats["mean", ] *
      nrow(x)
  }

  # Calculate term frequency (TF) and inverse document frequency (IDF)
  # TF = counts / column_sum
  tf <- x %>% multiply_cols(1 / read_depth)
  # IDF = 1 / row_mean (equivalent to n_cells / row_sum)
  idf <- 1 / feature_means

  # Apply the selected LSI method
  if (lsi_method == 1) {
    # TF x log(1 + IDF)
    log_idf <- log1p(idf)
    result <- tf %>% multiply_rows(log_idf)

  } else if (lsi_method == 2) {
    # log(TF x IDF x scale_factor + 1)
    tf_idf_mat <- tf %>% multiply_rows(idf)
    result <- log1p(tf_idf_mat * scale_factor)

  } else if (lsi_method == 3) {
    # log(TF + 1) x log(1 + IDF)
    log_tf <- log1p(tf)
    log_idf <- log1p(idf)
    result <- log_tf %>% multiply_rows(log_idf)

  } else if (lsi_method == 4) {
    # log(TF + 1) x IDF
    log_tf <- log1p(tf)
    result <- log_tf %>% multiply_rows(idf)
  }

  return(result)
}
#' @rdname normalize
#' @export
normalize_tfidf.matrix <- normalize_tfidf.Matrix
#' @rdname normalize
#' @export
normalize_tfidf.IterableMatrix <- normalize_tfidf.Matrix

#' @inheritParams normalize_log.MarchRDataset
#' @rdname normalize
#' @export
normalize_tfidf.MarchRDataset <- function(
  x,
  assay_name = character(0),
  output_assay_name = character(0),
  feature_means = NULL,
  scale_factor = 1e4,
  lsi_method = 2,
  return_matrix = FALSE,
  threads = 1L
) {
  assert_greater_than_zero(scale_factor)
  assert_is_wholenumber(threads)

  res <- apply_to_assay(
    x,
    FUN = normalize_tfidf,
    assay_name = assay_name,
    output_assay_name = output_assay_name,
    return_matrix = return_matrix,
    feature_means = feature_means,
    scale_factor = scale_factor,
    lsi_method = lsi_method,
    threads = threads
  )
  return(res)
}
#' @inheritParams normalize_log.MarchRProject
#' @rdname normalize
#' @export
normalize_tfidf.MarchRProject <- function(
  x,
  assay_name = character(0),
  dataset_names = character(0),
  output_assay_name = character(0),
  feature_means = NULL,
  scale_factor = 1e4,
  lsi_method = 2,
  return_matrix = FALSE,
  threads = 1L
) {
  assert_greater_than_zero(scale_factor)
  assert_is_wholenumber(threads)
  x <- apply_to_assay(
    x,
    FUN = normalize_tfidf,
    assay_name = assay_name,
    dataset_names = dataset_names,
    output_assay_name = output_assay_name,
    return_matrix = return_matrix,
    apply_as_single_matrix = TRUE,
    feature_means = feature_means,
    scale_factor = scale_factor,
    lsi_method = lsi_method,
    threads = threads
  )
}
