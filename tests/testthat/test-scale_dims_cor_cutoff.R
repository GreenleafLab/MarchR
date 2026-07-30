# Copyright 2025 MarchR contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

# Helper: create a project with two datasets
create_test_project <- function(nrow = 10, ncol1 = 24, ncol2 = 24, seed = 12345) {
  set.seed(seed)
  proj <- MarchRProject()

  mat1 <- matrix(runif(nrow * ncol1), nrow = nrow) %>%
    as("dgCMatrix") %>%
    as("IterableMatrix")
  rownames(mat1) <- paste0("feat", seq_len(nrow))
  colnames(mat1) <- paste0("cell1_", seq_len(ncol1))
  proj <- add_matrix(proj, mat1, "RNA", "dataset1")

  if (ncol2 > 0) {
    mat2 <- matrix(runif(nrow * ncol2), nrow = nrow) %>%
      as("dgCMatrix") %>%
      as("IterableMatrix")
    rownames(mat2) <- paste0("feat", seq_len(nrow))
    colnames(mat2) <- paste0("cell2_", seq_len(ncol2))
    proj <- add_matrix(proj, mat2, "RNA", "dataset2")
  }

  return(proj)
}

########################################################################
# .scale_dims() tests
########################################################################

test_that(".scale_dims produces row-wise z-scores", {
  set.seed(42)
  mat <- matrix(rnorm(30, mean = 5, sd = 2), nrow = 6, ncol = 5)

  result <- MarchR:::.scale_dims(mat)

  # Each row should have mean ~0 and sd ~1
  row_means <- rowMeans(result)
  row_sds <- apply(result, 1, sd)
  expect_equal(row_means, rep(0, 6), tolerance = 1e-10)
  expect_equal(row_sds, rep(1, 6), tolerance = 1e-10)
})

test_that(".scale_dims handles zero-variance rows", {
  mat <- matrix(c(5, 5, 5, 5, 5, 1, 2, 3, 4, 5), nrow = 2, byrow = TRUE)

  result <- MarchR:::.scale_dims(mat)

  # First row has zero variance — should be all zeros (not NaN)
  expect_equal(result[1, ], rep(0, 5))
  # Second row should be properly z-scored
  expect_equal(mean(result[2, ]), 0, tolerance = 1e-10)
  expect_equal(sd(result[2, ]), 1, tolerance = 1e-10)
})

########################################################################
# scale_dims in IterativeLSI tests
########################################################################

test_that("IterativeLSI with scale_dims = TRUE produces z-scored embeddings", {
  skip_if_not_installed("RcppAnnoy")
  set.seed(42)
  mat <- matrix(data = runif(50000, 0, 1), nrow = 500, ncol = 100) %>%
    as("dgCMatrix") %>%
    as("IterableMatrix")
  rownames(mat) <- paste0("feat", seq_len(nrow(mat)))
  colnames(mat) <- paste0("cell", seq_len(ncol(mat)))

  lsi_scaled <- IterativeLSI(
    mat,
    n_iterations = 2,
    n_dimensions = 10L,
    first_selection = "var",
    feature_selection_method = select_features_variance(num_feats = 250L),
    binarize = FALSE,
    scale_dims = TRUE,
    cluster_method = cluster_cells_graph(knn_method = knn_annoy)
  )

  embeddings <- lsi_scaled$cell_embeddings
  row_means <- rowMeans(embeddings)
  row_sds <- apply(embeddings, 1, sd)

  # Each cell's embedding should be z-scored (mean ~0, sd ~1)
  expect_equal(unname(row_means), rep(0, nrow(embeddings)), tolerance = 1e-10)
  expect_equal(unname(row_sds), rep(1, nrow(embeddings)), tolerance = 1e-10)
  expect_true(lsi_scaled$dim_reduction$fitted_params$scale_dims)
})

test_that("IterativeLSI with scale_dims = FALSE produces unscaled embeddings", {
  skip_if_not_installed("RcppAnnoy")
  set.seed(42)
  mat <- matrix(data = runif(50000, 0, 1), nrow = 500, ncol = 100) %>%
    as("dgCMatrix") %>%
    as("IterableMatrix")
  rownames(mat) <- paste0("feat", seq_len(nrow(mat)))
  colnames(mat) <- paste0("cell", seq_len(ncol(mat)))

  lsi_unscaled <- IterativeLSI(
    mat,
    n_iterations = 2,
    n_dimensions = 10L,
    first_selection = "var",
    feature_selection_method = select_features_variance(num_feats = 250L),
    binarize = FALSE,
    scale_dims = FALSE,
    cluster_method = cluster_cells_graph(knn_method = knn_annoy)
  )

  embeddings <- lsi_unscaled$cell_embeddings
  row_sds <- apply(embeddings, 1, sd)

  # Unscaled embeddings should NOT all have sd = 1
  expect_false(all(abs(row_sds - 1) < 0.01))
  expect_false(lsi_unscaled$dim_reduction$fitted_params$scale_dims)
})
