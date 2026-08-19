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
