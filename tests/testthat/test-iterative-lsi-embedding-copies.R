# Copyright 2025 MarchR contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

# Pins LSI()'s numeric output and cell ordering across the refactor that removes
# the intermediate full-size embedding copies. The golden file was produced by
# the implementation that predates that refactor.

.lsi_tail_fixture <- function() {
  set.seed(4242)
  counts <- matrix(rpois(120 * 300, lambda = 2), nrow = 120)
  rownames(counts) <- paste0("f", seq_len(120))
  colnames(counts) <- paste0("c", seq_len(300))
  methods::as(methods::as(counts, "dgCMatrix"), "IterableMatrix")
}

test_that("LSI holds out and re-projects depth outliers on this fixture", {
  mat <- .lsi_tail_fixture()
  expect_message(
    LSI(mat, n_dimensions = 10, outlier_quantiles = c(0.05, 0.95),
        drop_zero_cells = FALSE, verbose = TRUE),
    "Re-projecting outlier cells"
  )
})

test_that("LSI output is unchanged by the embedding-copy refactor", {
  golden <- readRDS(test_path("fixtures", "lsi-tail-golden.rds"))
  mat <- .lsi_tail_fixture()

  res <- LSI(mat, n_dimensions = 10, outlier_quantiles = c(0.05, 0.95),
             drop_zero_cells = FALSE)

  expect_equal(res$cell_embeddings, golden$cell_embeddings, tolerance = 1e-12)
  expect_identical(rownames(res$cell_embeddings), colnames(mat))
  expect_false(anyNA(res$cell_embeddings))
  expect_equal(res$dim_reduction$fitted_params$feature_loadings,
               golden$feature_loadings, tolerance = 1e-12)
  expect_identical(res$dim_reduction$fitted_params$pcs_to_keep,
                   golden$pcs_to_keep)
  expect_equal(res$dim_reduction$fitted_params$depth_correlations,
               golden$depth_correlations, tolerance = 1e-12)
})
