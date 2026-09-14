# Copyright 2025 MarchR contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

generate_sparse_matrix <- function(
  nrow,
  ncol,
  fraction_nonzero = 0.5,
  max_val = 10
) {
  m <- matrix(
    rbinom(nrow * ncol, 1, fraction_nonzero) *
      sample.int(max_val, nrow * ncol, replace = TRUE),
    nrow = nrow
  )
  rownames(m) <- paste0("row", seq_len(nrow(m)))
  colnames(m) <- paste0("col", seq_len(ncol(m)))
  as(m, "dgCMatrix")
}
generate_dense_matrix <- function(nrow, ncol) {
  m <- matrix(runif(nrow * ncol), nrow = nrow)
}

test_that("select_features works general case", {
  m1 <- generate_sparse_matrix(100, 50) %>% as("IterableMatrix")
  for (fn in c(
    "select_features_variance",
    "select_features_dispersion",
    "select_features_mean"
  )) {
    res <- do.call(fn, list(m1, num_feats = 5))
    expect_equal(nrow(res), nrow(m1)) # Check that dataframe has correct features we're expecting
    expect_equal(sum(res$highly_variable), 5) # Only 10 features marked as highly variable
    expect_setequal(res$feature, rownames(m1))
    res_more_feats_than_rows <- suppressWarnings(do.call(
      fn,
      list(m1, num_feats = 10000)
    )) # more features than rows
    res_feats_equal_rows <- do.call(fn, list(m1, num_feats = 100))
    res_feats_partial <- get(fn)(num_feats = 100)(m1)
    expect_identical(res_feats_equal_rows, res_feats_partial)
    expect_identical(res_more_feats_than_rows, res_feats_equal_rows)
    if (fn == "select_features_variance") {
      # Check that normalization actually does something
      res_no_norm <- do.call(
        fn,
        list(m1, num_feats = 10, normalize_method = NULL)
      )
      # Check that we can do partial functions on normalization too
      res_norm_partial <- do.call(
        fn,
        list(
          m1,
          num_feats = 10,
          normalize_method = normalize_log(scale = 1e3, threads = 1L)
        )
      )
      res_norm_implicit_partial <- select_features_variance(
        normalize_method = normalize_log(scale_factor = 1e3),
        num_feats = 10
      )(m1)
      expect_identical(res_norm_partial, res_norm_implicit_partial)
      expect_true(
        !all(
          (res_no_norm %>% dplyr::arrange(feature))$score ==
            (res_norm_partial %>% dplyr::arrange(feature))$score
        )
      )
    }
  }
})


test_that("Feature selection by bin variance works", {
  mat <- generate_sparse_matrix(500, 26, fraction_nonzero = 0.1) %>%
    as("IterableMatrix")
  # Test only that outputs are reasonable.  There is a full comparison in `tests/real_data/` that compares implementation to Seurat
  res_table <- select_features_binned_dispersion(
    mat,
    num_feats = 10,
    n_bins = 5,
    threads = 1
  )
  res_table_t <- select_features_binned_dispersion(
    t(mat),
    num_feats = 10,
    n_bins = 5,
    threads = 1
  )
  res_feats <- res_table %>%
    dplyr::filter(highly_variable) %>%
    dplyr::pull(feature)
  res <- mat[res_feats, ]
  res_feats_t <- res_table_t %>%
    dplyr::filter(highly_variable) %>%
    dplyr::pull(feature)
  res_t <- t(mat[, res_feats_t])

  expect_equal(nrow(res), 10)
  expect_equal(ncol(res), 26)
  expect_equal(nrow(res_t), 10)
  expect_equal(ncol(res_t), 500)
})

test_that("select_features_top n_total controls the removal count basis", {
  # 1000 features x 6 cells; row means strictly decreasing so ranking is unambiguous.
  counts <- matrix(rep(seq(1000, 1, by = -1), times = 6), nrow = 1000)
  rownames(counts) <- paste0("f", seq_len(1000))
  colnames(counts) <- paste0("c", seq_len(6))
  mat <- methods::as(methods::as(counts, "dgCMatrix"), "IterableMatrix")

  # n_total = NULL -> ceiling(0.005 * 1000) = 6 removed (floating-point double
  # imprecision in 1 - 0.995 pushes 0.005 * 1000 just above 5)
  res_nrow <- select_features_top(mat, num_feats = 10, filter_quantile = 0.995)
  sel_nrow <- res_nrow$feature[res_nrow$highly_variable]
  expect_equal(sel_nrow, paste0("f", 7:16))

  # n_total = 2000 -> floor(0.005 * 2000) = 10 removed
  res_fixed <- select_features_top(mat, num_feats = 10, filter_quantile = 0.995,
                                   n_total = 2000)
  sel_fixed <- res_fixed$feature[res_fixed$highly_variable]
  expect_equal(sel_fixed, paste0("f", 11:20))
})

test_that("select_features_top accepts an exact removal count", {
  counts <- matrix(rep(seq(1000, 1, by = -1), times = 6), nrow = 1000)
  rownames(counts) <- paste0("f", seq_len(1000))
  colnames(counts) <- paste0("c", seq_len(6))
  mat <- methods::as(methods::as(counts, "dgCMatrix"), "IterableMatrix")

  exact <- select_features_top(
    mat,
    num_feats = 10,
    filter_quantile = 0.5,
    n_total = 1000,
    filter_top_features = 4
  )

  expect_equal(exact$feature[exact$highly_variable], paste0("f", 5:14))
  expect_error(
    select_features_top(mat, filter_top_features = 0),
    "greater than zero"
  )
  expect_error(
    select_features_top(mat, filter_top_features = 1.5),
    "whole number"
  )
})

test_that("select_features_top skips removal when too few features are nonzero", {
  counts <- matrix(rep(seq(40, 1, by = -1), times = 6), nrow = 40)
  rownames(counts) <- paste0("f", seq_len(40))
  colnames(counts) <- paste0("c", seq_len(6))
  mat <- methods::as(methods::as(counts, "dgCMatrix"), "IterableMatrix")

  res <- select_features_top(
    mat,
    num_feats = 20,
    filter_quantile = 0.995,
    n_total = 500000
  )

  expect_equal(res$feature[res$highly_variable], paste0("f", 1:20))
})

test_that("filter reference scales removal before selecting 25000", {
  counts <- matrix(seq(60000, 1, by = -1), ncol = 1)
  rownames(counts) <- paste0("f", seq_len(60000))
  colnames(counts) <- "c1"
  mat <- methods::as(methods::as(counts, "dgCMatrix"), "IterableMatrix")

  res <- select_features_top(mat, n_total = 500000)
  selected <- which(res$highly_variable)

  expect_length(selected, 25000)
  expect_identical(range(selected), c(2501L, 27500L))

  res_larger <- select_features_top(mat, n_total = 1000000)
  selected_larger <- which(res_larger$highly_variable)

  expect_length(selected_larger, 25000)
  expect_identical(range(selected_larger), c(5001L, 30000L))
})

test_that("select_features_top reuses precomputed means", {
  counts <- matrix(
    rep(seq(1000, 1, by = -1), times = 6),
    nrow = 1000,
    dimnames = list(paste0("f", seq_len(1000)), paste0("c", seq_len(6)))
  )
  mat <- methods::as(methods::as(counts, "dgCMatrix"), "IterableMatrix")
  means <- BPCells::matrix_stats(
    mat, row_stats = "mean", threads = 1L
  )$row_stats["mean", ]

  computed <- select_features_top(mat, num_feats = 25L, threads = 1L)
  reused <- select_features_top(
    mat, num_feats = 25L, feature_means = means, threads = 1L
  )
  shuffled <- select_features_top(
    mat,
    num_feats = 25L,
    feature_means = means[rev(seq_along(means))],
    threads = 1L
  )

  expect_identical(reused, computed)
  expect_identical(shuffled, computed)
})

test_that("select_features_top validates precomputed means", {
  mat <- generate_sparse_matrix(20, 10) %>% as("IterableMatrix")

  expect_error(
    select_features_top(mat, feature_means = seq_len(19)),
    "length 20"
  )
  expect_error(
    select_features_top(
      mat,
      feature_means = stats::setNames(seq_len(20), paste0("missing", seq_len(20)))
    ),
    "must contain every feature"
  )
})

test_that("top selection guards small and sparse feature sets", {
  for (n in c(1000L, 2500L)) {
    mat <- as(matrix(rep(seq_len(n), 4), n,
                     dimnames = list(paste0("f", seq_len(n)), paste0("c", 1:4))), "IterableMatrix")
    selected <- select_features_top(mat, n_total = 500000)
    expect_equal(sum(selected$highly_variable), n)
  }
  counts <- matrix(c(rep(0, 90), 1:10), 100, 4,
                   dimnames = list(paste0("f", 1:100), paste0("c", 1:4)))
  mat <- as(counts, "IterableMatrix")
  selected <- select_features_top(mat, n_total = 500000)
  expect_equal(unname(which(selected$highly_variable)), 91:100)
  expect_error(select_features_top(mat * 0), "No nonzero features")
})

test_that("top selection keeps attainable targets at the guard boundary", {
  for (n in c(44L, 45L, 46L)) {
    counts <- matrix(rep(seq(n, 1), 4), n,
                     dimnames = list(paste0("f", seq_len(n)), paste0("c", 1:4)))
    mat <- as(counts, "IterableMatrix")
    result <- select_features_top(mat, num_feats = 20L, filter_quantile = 0.99,
                                  n_total = 1000L)
    expected <- if (n <= 45L) 1:20 else 11:30
    expect_equal(unname(which(result$highly_variable)), expected)
    capped <- select_features_top(mat, num_feats = 20L, n_total = 500000L)
    expect_equal(sum(capped$highly_variable), 20L)
  }
})

test_that("ArchR preset can fit a small feature matrix without overriding its pool", {
  set.seed(12)
  counts <- matrix(rpois(100 * 40, lambda = 0.5), 100,
                   dimnames = list(paste0("f", 1:100), paste0("c", 1:40)))
  result <- IterativeLSI(as(counts, "IterableMatrix"), preset = "archr",
                        n_iterations = 1, n_dimensions = 3L,
                        outlier_quantiles = NULL, corr_cutoff = 1, threads = 1L)
  expect_equal(nrow(result$cell_embeddings), 40L)
  expect_equal(ncol(result$cell_embeddings), 3L)
})
