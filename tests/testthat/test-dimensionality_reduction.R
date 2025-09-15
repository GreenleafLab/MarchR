# Copyright 2025 MarchRProjects contributors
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

test_that("LSI works", {
  set.seed(12345)
  mat <- matrix(runif(240), nrow = 10) %>%
    as("dgCMatrix") %>%
    as("IterableMatrix")
  rownames(mat) <- paste0("feat", seq_len(nrow(mat)))
  colnames(mat) <- paste0("cell", seq_len(ncol(mat)))
  # Test only that outputs are reasonable.  There is a full comparison in `tests/real_data/` that compares implementation to ArchR
  n_dimensions <- 5
  lsi_res_obj <- LSI(mat, n_dimensions = n_dimensions)
  lsi_res_t_obj <- LSI(t(mat), n_dimensions = n_dimensions)
  lsi_res <- lsi_res_obj$cell_embeddings
  lsi_res_t <- lsi_res_t_obj$cell_embeddings
  # Check that projection results in the same output if used on the same input matrix
  lsi_res_proj <- project(lsi_res_obj, mat)
  # Check setting pca correlations to non-1 value
  lsi_res_obj_corr <- LSI(mat, n_dimensions = n_dimensions, corr_cutoff = 0.2)

  expect_equal(ncol(lsi_res), 5)
  expect_equal(nrow(lsi_res), ncol(mat))
  expect_equal(ncol(lsi_res_t), 5)
  expect_equal(nrow(lsi_res_t), nrow(mat))
  expect_equal(nrow(lsi_res_proj), ncol(mat))
  expect_lt(ncol(lsi_res_obj_corr$cell_embeddings), n_dimensions)
  expect_equal(lsi_res, lsi_res_proj, tolerance = 1e-7)
})

test_that("Iterative LSI works", {
  skip_if_not_installed("RcppHNSW")
  mat <- matrix(data = runif(50000, 0, 1), nrow = 500, ncol = 100) %>%
    as("dgCMatrix") %>%
    as("IterableMatrix")
  rownames(mat) <- paste0("feat", seq_len(nrow(mat)))
  colnames(mat) <- paste0("cell", seq_len(ncol(mat)))
  lsi_res_obj <- expect_no_error(IterativeLSI(
    mat,
    n_iterations = 2,
    n_dimensions = 10L,
    cluster_method = cluster_cells_graph(knn_method = knn_annoy)
  ))
  lsi_res_proj <- project(lsi_res_obj, mat)
  lsi_res_proj_iter_1 <- expect_no_error(project(
    lsi_res_obj,
    mat,
    iteration = 1L
  ))
  lsi_res_embedding <- lsi_res_obj$cell_embeddings
  expect_equal(nrow(lsi_res_embedding), ncol(mat))
  expect_equal(ncol(lsi_res_embedding), 10)
  expect_equal(nrow(lsi_res_proj_iter_1), ncol(mat))
  expect_equal(ncol(lsi_res_proj_iter_1), 10)
  expect_equal(lsi_res_embedding, lsi_res_proj, tolerance = 1e-7)
})

test_that("Iterative LSI works with parameterized clustering", {
  skip_if_not_installed("RcppAnnoy")
  mat <- matrix(data = runif(50000, 0, 1), nrow = 500, ncol = 100) %>%
    as("dgCMatrix") %>%
    as("IterableMatrix")
  rownames(mat) <- paste0("feat", seq_len(nrow(mat)))
  colnames(mat) <- paste0("cell", seq_len(ncol(mat)))
  lsi_res_obj <- expect_no_error(
    IterativeLSI(
      mat,
      n_dimensions = 10L,
      cluster_method = cluster_cells_graph(
        knn_method = knn_annoy(k = 12),
        knn_to_graph_method = knn_to_snn_graph(min_val = 0.1)
      )
    )
  )
  lsi_res_proj <- project(lsi_res_obj, mat)
  lsi_res_embedding <- lsi_res_obj$cell_embeddings
  expect_equal(nrow(lsi_res_embedding), ncol(mat))
  expect_equal(ncol(lsi_res_embedding), 10)
  expect_equal(lsi_res_embedding, lsi_res_proj, tolerance = 1e7)
})
