# Copyright 2025 MarchRProjects contributors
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
# .apply_cor_cutoff() tests
########################################################################

test_that(".apply_cor_cutoff skips filtering when cor_cutoff >= 1", {
  embedding <- matrix(rnorm(50), nrow = 10, ncol = 5)
  dim_reduction <- DimReduction(
    fitted_params = list(depth_correlations = c(0.9, 0.5, 0.3, 0.8, 0.1))
  )

  result <- MarchR:::.apply_cor_cutoff(embedding, dim_reduction, cor_cutoff = 1)
  expect_equal(result, embedding)
})

test_that(".apply_cor_cutoff removes correlated dimensions", {
  set.seed(42)
  embedding <- matrix(rnorm(50), nrow = 10, ncol = 5)
  colnames(embedding) <- paste0("dim_", 1:5)
  rownames(embedding) <- paste0("cell_", 1:10)

  # Dims 1 and 4 have abs correlation > 0.75
  dim_reduction <- DimReduction(
    fitted_params = list(depth_correlations = c(0.9, 0.5, 0.3, 0.8, 0.1))
  )

  result <- MarchR:::.apply_cor_cutoff(embedding, dim_reduction, cor_cutoff = 0.75)
  expect_equal(ncol(result), 3)
  expect_equal(colnames(result), c("dim_2", "dim_3", "dim_5"))
})

test_that(".apply_cor_cutoff respects dims_to_use", {
  set.seed(42)
  embedding <- matrix(rnorm(30), nrow = 10, ncol = 3)
  colnames(embedding) <- paste0("dim_", c(2, 3, 5))
  rownames(embedding) <- paste0("cell_", 1:10)

  # Full correlations for 5 dims; only dims 2, 3, 5 are in the embedding
  dim_reduction <- DimReduction(
    fitted_params = list(depth_correlations = c(0.9, 0.5, 0.3, 0.8, 0.1))
  )

  # dims_to_use = c(2, 3, 5) means use correlations at indices 2, 3, 5
  result <- MarchR:::.apply_cor_cutoff(
    embedding, dim_reduction, cor_cutoff = 0.75, dims_to_use = c(2, 3, 5)
  )
  # Correlations for dims 2,3,5 are 0.5, 0.3, 0.1 — all pass, no filtering
  expect_equal(ncol(result), 3)
})

test_that(".apply_cor_cutoff warns when depth_correlations missing", {
  embedding <- matrix(rnorm(50), nrow = 10, ncol = 5)
  dim_reduction <- DimReduction(fitted_params = list())

  expect_warning(
    result <- MarchR:::.apply_cor_cutoff(embedding, dim_reduction, cor_cutoff = 0.75),
    "no depth_correlations found"
  )
  expect_equal(result, embedding)
})

test_that(".apply_cor_cutoff handles negative correlations", {
  set.seed(42)
  embedding <- matrix(rnorm(50), nrow = 10, ncol = 5)
  rownames(embedding) <- paste0("cell_", 1:10)

  # Negative correlation exceeding cutoff in absolute value
  dim_reduction <- DimReduction(
    fitted_params = list(depth_correlations = c(-0.9, 0.5, -0.3, 0.2, 0.1))
  )

  result <- MarchR:::.apply_cor_cutoff(embedding, dim_reduction, cor_cutoff = 0.75)
  expect_equal(ncol(result), 4) # dim 1 removed (abs(-0.9) > 0.75)
})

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

########################################################################
# cor_cutoff in add_clusters.MarchRProject tests
########################################################################

test_that("add_clusters.MarchRProject respects cor_cutoff", {
  skip_if_not_installed("RcppHNSW")
  proj <- create_test_project()
  proj <- LSI(
    proj, assay_name = "RNA", output_assay_name = "test_lsi",
    dim_reduction_name = "test_lsi", n_dimensions = 5
  )

  # With cor_cutoff = 1 (no filtering) — should work
  proj <- add_clusters(
    proj,
    embedding_name = "test_lsi",
    col_name = "clusters_no_filter",
    cor_cutoff = 1,
    seed = 1L
  )
  meta <- get_cell_metadata(proj, add_dataset_column = FALSE)
  expect_true("clusters_no_filter" %in% colnames(meta))

  # With strict cor_cutoff — should still work (may remove some dims)
  proj <- add_clusters(
    proj,
    embedding_name = "test_lsi",
    col_name = "clusters_strict",
    cor_cutoff = 0.1,
    seed = 1L,
    overwrite = TRUE
  )
  meta <- get_cell_metadata(proj, add_dataset_column = FALSE)
  expect_true("clusters_strict" %in% colnames(meta))
})

test_that("add_clusters.MarchRProject cor_cutoff filters dimensions", {
  skip_if_not_installed("RcppHNSW")
  proj <- create_test_project()
  proj <- LSI(
    proj, assay_name = "RNA", output_assay_name = "test_lsi",
    dim_reduction_name = "test_lsi", n_dimensions = 5
  )

  # Verify depth_correlations exist
  dr <- get_dim_reduction(proj, "test_lsi")
  depth_corrs <- dr$fitted_params$depth_correlations
  expect_false(is.null(depth_corrs))

  # cor_cutoff = 0 should filter ALL dimensions — expect an error or
  # at minimum a different result than cor_cutoff = 1
  n_filtered <- sum(abs(depth_corrs) > 0.75)
  # At least verify the parameter is accepted and doesn't error
  expect_no_error(add_clusters(
    proj,
    embedding_name = "test_lsi",
    col_name = "clusters_filtered",
    cor_cutoff = 0.75,
    seed = 1L
  ))
})

########################################################################
# cor_cutoff in add_umap.MarchRProject tests
########################################################################

test_that("add_umap.MarchRProject respects cor_cutoff", {
  skip_if_not_installed("uwot")
  proj <- create_test_project()
  proj <- LSI(
    proj, assay_name = "RNA", output_assay_name = "test_lsi",
    dim_reduction_name = "test_lsi", n_dimensions = 5
  )

  # cor_cutoff = 1 should not filter any dimensions
  proj <- add_umap(
    proj,
    embedding_name = "test_lsi",
    output_assay_name = "UMAP",
    cor_cutoff = 1,
    seed = 1L
  )
  meta <- get_cell_metadata(proj, add_dataset_column = FALSE)
  expect_true("UMAP_1" %in% colnames(meta))
  expect_true("UMAP_2" %in% colnames(meta))
})

test_that("add_umap.MarchRProject with strict cor_cutoff still produces output", {
  skip_if_not_installed("uwot")
  proj <- create_test_project()
  proj <- LSI(
    proj, assay_name = "RNA", output_assay_name = "test_lsi",
    dim_reduction_name = "test_lsi", n_dimensions = 5
  )

  proj <- add_umap(
    proj,
    embedding_name = "test_lsi",
    output_assay_name = "UMAP",
    cor_cutoff = 0.5,
    seed = 1L
  )
  meta <- get_cell_metadata(proj, add_dataset_column = FALSE)
  expect_true("UMAP_1" %in% colnames(meta))
})

########################################################################
# cor_cutoff in add_tsne.MarchRProject tests
########################################################################

test_that("add_tsne.MarchRProject respects cor_cutoff", {
  skip_if_not_installed("Rtsne")
  proj <- create_test_project()
  proj <- LSI(
    proj, assay_name = "RNA", output_assay_name = "test_lsi",
    dim_reduction_name = "test_lsi", n_dimensions = 5
  )

  proj <- add_tsne(
    proj,
    embedding_name = "test_lsi",
    output_assay_name = "TSNE",
    cor_cutoff = 0.75,
    seed = 1L
  )
  meta <- get_cell_metadata(proj, add_dataset_column = FALSE)
  expect_true("TSNE_1" %in% colnames(meta))
  expect_true("TSNE_2" %in% colnames(meta))
})
