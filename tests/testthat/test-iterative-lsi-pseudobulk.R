# Copyright 2025 MarchR contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

.streamed_pseudobulk_fixture <- function() {
  counts <- matrix(
    c(
      2, 0, 1, 0, 4, 0,
      0, 3, 0, 1, 0, 2,
      1, 1, 0, 0, 2, 0,
      0, 0, 5, 2, 0, 1,
      3, 0, 0, 1, 1, 0,
      0, 2, 1, 0, 0, 4,
      2, 1, 0, 3, 0, 0,
      0, 0, 2, 0, 3, 1
    ),
    nrow = 6,
    dimnames = list(
      paste0("feature", seq_len(6)),
      paste0("cell", seq_len(8))
    )
  )
  list(
    matrix = methods::as(methods::as(counts, "dgCMatrix"), "IterableMatrix"),
    groups = factor(
      c("B", "A", "B", "A", "B", "A", "B", "A"),
      levels = c("A", "unused", "B")
    )
  )
}

test_that("streamed pseudobulk writes exact uint32 sums", {
  fixture <- .streamed_pseudobulk_fixture()
  temp_parent <- withr::local_tempdir()
  x <- BPCells::binarize(fixture$matrix)

  info <- .write_streamed_pseudobulk(
    x,
    fixture$groups,
    integer_sums = TRUE,
    temp_parent = temp_parent
  )
  withr::defer(unlink(info$path, recursive = TRUE, expand = FALSE))

  reference <- BPCells::pseudobulk_matrix(
    x,
    droplevels(fixture$groups),
    method = "sum",
    threads = 1L
  )
  actual <- suppressWarnings(methods::as(info$matrix, "matrix"))

  expect_s4_class(info$matrix, "IterableMatrix")
  expect_true(all(dir.exists(info$path)))
  expect_length(info$path, nlevels(droplevels(fixture$groups)))
  expect_identical(BPCells::matrix_type(info$matrix), "uint32_t")
  expect_identical(dimnames(actual), dimnames(reference))
  expect_equal(actual, reference, tolerance = 0)

  actual_features <- select_features_variance(
    info$matrix,
    num_feats = 3L,
    normalize_method = normalize_log(scale_factor = 1e4),
    threads = 1L
  )
  reference_features <- select_features_variance(
    methods::as(reference, "IterableMatrix"),
    num_feats = 3L,
    normalize_method = normalize_log(scale_factor = 1e4),
    threads = 1L
  )
  expect_equal(actual_features$score, reference_features$score, tolerance = 1e-12)
  expect_identical(actual_features$highly_variable, reference_features$highly_variable)
})

test_that("streamed pseudobulk preserves double values and feature pools", {
  fixture <- .streamed_pseudobulk_fixture()
  temp_parent <- withr::local_tempdir()
  feature_indices <- c(1L, 3L, 5L)

  info <- .write_streamed_pseudobulk(
    fixture$matrix,
    fixture$groups,
    feature_indices = feature_indices,
    integer_sums = FALSE,
    temp_parent = temp_parent
  )
  withr::defer(unlink(info$path, recursive = TRUE, expand = FALSE))

  reference <- BPCells::pseudobulk_matrix(
    fixture$matrix[feature_indices, ],
    droplevels(fixture$groups),
    method = "sum",
    threads = 1L
  )
  actual <- suppressWarnings(methods::as(info$matrix, "matrix"))

  expect_identical(BPCells::matrix_type(info$matrix), "double")
  expect_identical(rownames(actual), rownames(fixture$matrix)[feature_indices])
  expect_equal(actual, reference, tolerance = 1e-12)
})

test_that("streamed pseudobulk supports row-major input", {
  fixture <- .streamed_pseudobulk_fixture()
  temp_parent <- withr::local_tempdir()
  row_major_path <- file.path(temp_parent, "row-major-input")
  row_major <- BPCells::transpose_storage_order(fixture$matrix, row_major_path)
  feature_indices <- c(1L, 4L, 6L)

  info <- .write_streamed_pseudobulk(
    row_major,
    fixture$groups,
    feature_indices = feature_indices,
    integer_sums = FALSE,
    temp_parent = temp_parent,
    row_block_size = 2L
  )
  withr::defer(unlink(info$path, recursive = TRUE, expand = FALSE))

  reference <- BPCells::pseudobulk_matrix(
    fixture$matrix[feature_indices, ],
    droplevels(fixture$groups),
    method = "sum",
    threads = 1L
  )
  actual <- suppressWarnings(methods::as(info$matrix, "matrix"))

  expect_s4_class(info$matrix, "RowBindMatrices")
  expect_length(info$path, 2L)
  expect_equal(actual, reference, tolerance = 1e-12)
})

test_that("streamed pseudobulk validates inputs without leaving storage", {
  fixture <- .streamed_pseudobulk_fixture()
  temp_parent <- withr::local_tempdir()

  expect_error(
    .write_streamed_pseudobulk(
      fixture$matrix,
      fixture$groups[-1],
      temp_parent = temp_parent
    ),
    "one cluster assignment per column"
  )
  expect_error(
    .write_streamed_pseudobulk(
      fixture$matrix,
      fixture$groups,
      feature_indices = c(1L, 1L),
      temp_parent = temp_parent
    ),
    "unique valid row indices"
  )
  expect_length(list.files(temp_parent), 0L)
})

test_that("IterativeLSI cleans streamed pseudobulk storage", {
  skip_if_not_installed("RcppHNSW")
  set.seed(2026)
  temp_parent <- withr::local_tempdir()
  withr::local_options(list(
    marchr.iterative_lsi_pseudobulk = "streamed",
    marchr.iterative_lsi_tempdir = temp_parent
  ))

  counts <- matrix(
    rbinom(80L * 100L, size = 2L, prob = 0.15),
    nrow = 80L,
    dimnames = list(paste0("feature", seq_len(80)), paste0("cell", seq_len(100)))
  )
  x <- methods::as(methods::as(counts, "dgCMatrix"), "IterableMatrix")
  fixed_clusters <- function(x, ...) {
    factor(rep(c("A", "B"), length.out = nrow(x)))
  }

  set.seed(99)
  streamed <- expect_no_error(IterativeLSI(
    x,
    n_iterations = 2L,
    n_dimensions = 5L,
    first_selection = "top",
    feature_selection_method = select_features_variance(num_feats = 20L),
    cluster_method = fixed_clusters,
    outlier_quantiles = NULL,
    threads = 1L
  ))
  expect_length(list.files(temp_parent), 0L)

  options(marchr.iterative_lsi_pseudobulk = "dense")
  set.seed(99)
  dense <- expect_no_error(IterativeLSI(
    x,
    n_iterations = 2L,
    n_dimensions = 5L,
    first_selection = "top",
    feature_selection_method = select_features_variance(num_feats = 20L),
    cluster_method = fixed_clusters,
    outlier_quantiles = NULL,
    threads = 1L
  ))
  expect_identical(
    streamed$dim_reduction$fitted_params$iter_info$feature_names,
    dense$dim_reduction$fitted_params$iter_info$feature_names
  )
  expect_equal(streamed$cell_embeddings, dense$cell_embeddings, tolerance = 1e-8)

  options(marchr.iterative_lsi_pseudobulk = "streamed")
  selector_dims <- list()
  recording_selector <- function(mat, ...) {
    selector_dims[[length(selector_dims) + 1L]] <<- dim(mat)
    select_features_variance(mat, num_feats = 20L, ...)
  }
  set.seed(99)
  three_iterations <- expect_no_error(IterativeLSI(
    x,
    n_iterations = 3L,
    n_dimensions = 5L,
    first_selection = "top",
    feature_selection_method = recording_selector,
    total_features = 40L,
    cluster_method = fixed_clusters,
    outlier_quantiles = NULL,
    threads = 1L
  ))
  expect_equal(nrow(three_iterations$dim_reduction$fitted_params$iter_info), 3L)
  expect_length(selector_dims, 2L)
  expect_true(all(vapply(selector_dims, function(x) x[1L] == 40L, logical(1))))
  expect_length(list.files(temp_parent), 0L)

  options(marchr.iterative_lsi_pseudobulk = "streamed")
  failing_selector <- function(mat, ...) {
    stop("injected feature-selection failure")
  }
  expect_error(
    IterativeLSI(
      x,
      n_iterations = 2L,
      n_dimensions = 5L,
      first_selection = "top",
      feature_selection_method = failing_selector,
      cluster_method = fixed_clusters,
      outlier_quantiles = NULL,
      threads = 1L
    ),
    "injected feature-selection failure"
  )
  expect_length(list.files(temp_parent), 0L)
})
