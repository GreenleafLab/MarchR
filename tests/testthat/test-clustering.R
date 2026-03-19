# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

# Helper: create a project with a single RNA assay large enough for PCA
# Mirrors the helper in test-dimensionality_reduction.R
create_cluster_test_project <- function(
  nrow = 10,
  ncol1 = 24,
  ncol2 = 24,
  seed = 12345
) {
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
# add_clusters.default tests
########################################################################

test_that("add_clusters.default works on a dense matrix", {
  skip_if_not_installed("RcppHNSW")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))

  clusters <- add_clusters(embedding, seed = 1L)

  expect_type(clusters, "integer")
  expect_equal(length(clusters), 40)
  expect_equal(names(clusters), rownames(embedding))
  expect_true(length(unique(clusters)) >= 1)
})

test_that("add_clusters.default errors without rownames", {
  embedding <- matrix(rnorm(50), nrow = 10, ncol = 5)
  expect_error(add_clusters(embedding), "rownames")
})

test_that("add_clusters.default errors with fewer than 2 cells", {
  embedding <- matrix(rnorm(5), nrow = 1, ncol = 5)
  rownames(embedding) <- "cell_1"
  expect_error(add_clusters(embedding), "at least 2 cells")
})

test_that("add_clusters.default with knn_annoy", {
  skip_if_not_installed("RcppAnnoy")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))

  clusters <- add_clusters(
    embedding,
    knn_method = knn_annoy,
    seed = 1L
  )

  expect_type(clusters, "integer")
  expect_equal(length(clusters), 40)
  expect_equal(names(clusters), rownames(embedding))
})

test_that("add_clusters.default with leiden clustering", {
  skip_if_not_installed("RcppHNSW")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))

  clusters <- add_clusters(
    embedding,
    cluster_graph_method = cluster_graph_leiden(resolution = 0.5),
    seed = 1L
  )

  expect_type(clusters, "integer")
  expect_equal(length(clusters), 40)
})

test_that("add_clusters.default with geodesic graph", {
  skip_if_not_installed("RcppHNSW")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))

  clusters <- add_clusters(
    embedding,
    knn_to_graph_method = knn_to_geodesic_graph,
    seed = 1L
  )

  expect_type(clusters, "integer")
  expect_equal(length(clusters), 40)
})

test_that("add_clusters.default is reproducible with same seed", {
  skip_if_not_installed("RcppAnnoy")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))

  clusters1 <- add_clusters(embedding, knn_method = knn_annoy, seed = 123L)
  clusters2 <- add_clusters(embedding, knn_method = knn_annoy, seed = 123L)
  expect_equal(clusters1, clusters2)
})

test_that("add_clusters.default works with dgCMatrix input", {
  skip_if_not_installed("RcppHNSW")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))
  embedding_sparse <- as(embedding, "dgCMatrix")

  clusters_dense <- add_clusters(embedding, seed = 1L)
  clusters_sparse <- add_clusters(embedding_sparse, seed = 1L)

  expect_equal(clusters_sparse, clusters_dense)
})

test_that("add_clusters.default works with IterableMatrix input", {
  skip_if_not_installed("RcppHNSW")
  set.seed(42)
  # IterableMatrix stores features x cells, so transpose from cells x dims
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))
  colnames(embedding) <- paste0("dim_", seq_len(5))
  embedding_iterable <- t(embedding) %>% as("dgCMatrix") %>% as("IterableMatrix")

  clusters_dense <- add_clusters(embedding, seed = 1L)
  clusters_iterable <- add_clusters(embedding_iterable, seed = 1L)

  expect_equal(clusters_iterable, clusters_dense)
})

########################################################################
# add_clusters.MarchRDataset tests
########################################################################

test_that("add_clusters.MarchRDataset works", {
  skip_if_not_installed("RcppHNSW")
  proj <- create_cluster_test_project()
  proj <- PCA(proj, assay_name = "RNA", output_assay_name = "test_pca", dim_reduction_name = "test_pca", n_dimensions = 5, n_features = 8)

  dataset <- proj$datasets[["dataset1"]]
  dataset <- add_clusters(
    dataset,
    embedding_name = "test_pca",
    col_name = "ds_clusters",
    seed = 1L
  )

  meta <- get_cell_metadata(dataset)
  expect_true("ds_clusters" %in% colnames(meta))
  expect_equal(nrow(meta), 24)
  expect_true(all(!is.na(meta$ds_clusters)))
})

test_that("add_clusters.MarchRDataset errors on unaligned cells", {
  dataset <- MarchRDataset()
  mat1 <- create_small_matrix(nrow = 5, ncol = 10, val_method = "pois")
  mat2 <- create_small_matrix(
    nrow = 5, ncol = 8,
    val_method = "pois",
    col_name_prefix = "other"
  )
  dataset <- add_matrix(dataset, mat1, "RNA")
  dataset <- add_matrix(dataset, mat2, "ATAC")

  expect_error(
    add_clusters(dataset, embedding_name = "RNA", col_name = "clusters"),
    "aligned"
  )
})

test_that("add_clusters.MarchRDataset respects overwrite = FALSE", {
  skip_if_not_installed("RcppHNSW")
  proj <- create_cluster_test_project()
  proj <- PCA(proj, assay_name = "RNA", output_assay_name = "test_pca", dim_reduction_name = "test_pca", n_dimensions = 5, n_features = 8)

  dataset <- proj$datasets[["dataset1"]]
  dataset <- add_clusters(dataset, embedding_name = "test_pca", col_name = "clusters", seed = 1L)

  expect_error(
    add_clusters(dataset, embedding_name = "test_pca", col_name = "clusters"),
    "already exists"
  )
})

########################################################################
# add_clusters.MarchRProject tests
########################################################################

test_that("add_clusters.MarchRProject works with PCA embedding", {
  skip_if_not_installed("RcppHNSW")
  proj <- create_cluster_test_project()
  proj <- PCA(proj, assay_name = "RNA", output_assay_name = "test_pca", dim_reduction_name = "test_pca", n_dimensions = 5, n_features = 8)

  proj <- add_clusters(
    proj,
    embedding_name = "test_pca",
    col_name = "test_clusters",
    seed = 1L
  )

  # Check that cluster column was added to cell metadata
  meta <- get_cell_metadata(proj, add_dataset_column = FALSE)
  expect_true("test_clusters" %in% colnames(meta))
  expect_equal(nrow(meta), 48) # 24 + 24 cells
  expect_true(all(!is.na(meta$test_clusters)))
  expect_true(length(unique(meta$test_clusters)) >= 1)
})

test_that("add_clusters.MarchRProject auto-selects single dim reduction", {
  skip_if_not_installed("RcppHNSW")
  proj <- create_cluster_test_project()
  proj <- PCA(proj, assay_name = "RNA", output_assay_name = "test_pca", dim_reduction_name = "test_pca", n_dimensions = 5, n_features = 8)

  # Should auto-select "test_pca" since it's the only dim reduction
  proj <- add_clusters(
    proj,
    col_name = "auto_clusters",
    seed = 1L
  )

  meta <- get_cell_metadata(proj, add_dataset_column = FALSE)
  expect_true("auto_clusters" %in% colnames(meta))
})

test_that("add_clusters.MarchRProject errors with multiple dim reductions and no embedding_name", {
  skip_if_not_installed("RcppHNSW")
  proj <- create_cluster_test_project()
  proj <- PCA(proj, assay_name = "RNA", output_assay_name = "pca1", dim_reduction_name = "pca1", n_dimensions = 5, n_features = 8)
  proj <- PCA(
    proj,
    assay_name = "RNA",
    output_assay_name = "pca2",
    dim_reduction_name = "pca2",
    n_dimensions = 5,
    n_features = 8
  )

  expect_error(
    add_clusters(proj, col_name = "clusters"),
    "Multiple dimensionality reductions"
  )
})

test_that("add_clusters.MarchRProject errors with no dim reductions and no embedding_name", {
  proj <- create_cluster_test_project()

  expect_error(
    add_clusters(proj, col_name = "clusters"),
    "No embedding_name provided"
  )
})

test_that("add_clusters.MarchRProject respects overwrite = FALSE", {
  skip_if_not_installed("RcppHNSW")
  proj <- create_cluster_test_project()
  proj <- PCA(proj, assay_name = "RNA", output_assay_name = "test_pca", dim_reduction_name = "test_pca", n_dimensions = 5, n_features = 8)

  proj <- add_clusters(
    proj,
    embedding_name = "test_pca",
    col_name = "clusters",
    seed = 1L
  )

  # Second call with same col_name should error
  expect_error(
    add_clusters(proj, embedding_name = "test_pca", col_name = "clusters"),
    "already exists"
  )
})

test_that("add_clusters.MarchRProject respects overwrite = TRUE", {
  skip_if_not_installed("RcppHNSW")
  proj <- create_cluster_test_project()
  proj <- PCA(proj, assay_name = "RNA", output_assay_name = "test_pca", dim_reduction_name = "test_pca", n_dimensions = 5, n_features = 8)

  proj <- add_clusters(
    proj,
    embedding_name = "test_pca",
    col_name = "clusters",
    seed = 1L
  )

  # Second call with overwrite = TRUE should work
  proj <- expect_no_error(add_clusters(
    proj,
    embedding_name = "test_pca",
    col_name = "clusters",
    seed = 1L,
    overwrite = TRUE
  ))

  meta <- get_cell_metadata(proj, add_dataset_column = FALSE)
  expect_true("clusters" %in% colnames(meta))
})

test_that("add_clusters.MarchRProject errors on unaligned cells", {
  proj <- MarchRProject()
  mat1 <- create_small_matrix(nrow = 5, ncol = 10, val_method = "pois")
  mat2 <- create_small_matrix(
    nrow = 5, ncol = 8,
    val_method = "pois",
    col_name_prefix = "other"
  )
  proj <- add_matrix(proj, mat1, "RNA", "ds1")
  proj <- add_matrix(proj, mat2, "ATAC", "ds1")

  expect_error(
    add_clusters(proj, embedding_name = "RNA", col_name = "clusters"),
    "aligned"
  )
})

test_that("add_clusters.MarchRProject errors on nonexistent embedding", {
  proj <- create_cluster_test_project()
  proj <- PCA(proj, assay_name = "RNA", output_assay_name = "test_pca", dim_reduction_name = "test_pca", n_dimensions = 5, n_features = 8)

  expect_error(
    add_clusters(proj, embedding_name = "nonexistent", col_name = "clusters"),
    "not found"
  )
})

test_that("add_clusters.MarchRProject matches manual BPCells clustering", {
  skip_if_not_installed("RcppAnnoy")
  proj <- create_cluster_test_project()
  proj <- PCA(proj, assay_name = "RNA", output_assay_name = "test_pca", dim_reduction_name = "test_pca", n_dimensions = 5, n_features = 8)

  # Manual approach (as in vignette)
  embedding <- as.matrix(t(proj[["test_pca"]]))
  set.seed(1L)
  manual_clusters <- cluster_cells_graph(
    embedding,
    knn_method = knn_annoy,
    knn_to_graph_method = knn_to_snn_graph,
    cluster_graph_method = cluster_graph_louvain
  )
  names(manual_clusters) <- rownames(embedding)

  # Wrapper approach
  proj <- add_clusters(
    proj,
    embedding_name = "test_pca",
    col_name = "wrapper_clusters",
    knn_method = knn_annoy,
    seed = 1L
  )

  meta <- get_cell_metadata(proj, add_dataset_column = FALSE)
  wrapper_clusters <- meta$wrapper_clusters
  names(wrapper_clusters) <- rownames(meta)

  expect_equal(wrapper_clusters, manual_clusters)
})

test_that("add_clusters.MarchRProject works with single dataset", {
  skip_if_not_installed("RcppHNSW")
  proj <- create_cluster_test_project(ncol2 = 0)
  proj <- PCA(proj, assay_name = "RNA", output_assay_name = "test_pca", dim_reduction_name = "test_pca", n_dimensions = 5, n_features = 8)

  proj <- add_clusters(
    proj,
    embedding_name = "test_pca",
    col_name = "clusters",
    seed = 1L
  )

  meta <- get_cell_metadata(proj, dataset_names = "dataset1", add_dataset_column = FALSE)
  expect_true("clusters" %in% colnames(meta))
  expect_equal(nrow(meta), 24)
})

test_that("add_clusters.MarchRProject with parameterized BPCells functions", {
  skip_if_not_installed("RcppAnnoy")
  proj <- create_cluster_test_project()
  proj <- PCA(proj, assay_name = "RNA", output_assay_name = "test_pca", dim_reduction_name = "test_pca", n_dimensions = 5, n_features = 8)

  proj <- expect_no_error(add_clusters(
    proj,
    embedding_name = "test_pca",
    col_name = "clusters_custom",
    knn_method = knn_annoy(k = 5),
    knn_to_graph_method = knn_to_snn_graph,
    cluster_graph_method = cluster_graph_leiden(resolution = 0.8),
    seed = 1L
  ))

  meta <- get_cell_metadata(proj, add_dataset_column = FALSE)
  expect_true("clusters_custom" %in% colnames(meta))
})

test_that("add_clusters.default with Seurat clustering", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("RcppHNSW")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))

  clusters <- add_clusters(
    embedding,
    cluster_graph_method = cluster_graph_seurat(resolution = 0.8),
    seed = 1L
  )

  expect_type(clusters, "integer")
  expect_equal(length(clusters), 40)
  expect_equal(names(clusters), rownames(embedding))
})

test_that("add_clusters.MarchRProject with Seurat clustering", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("RcppHNSW")
  proj <- create_cluster_test_project()
  proj <- PCA(proj, assay_name = "RNA", output_assay_name = "test_pca", dim_reduction_name = "test_pca", n_dimensions = 5, n_features = 8)

  proj <- expect_no_error(add_clusters(
    proj,
    embedding_name = "test_pca",
    col_name = "seurat_clusters",
    cluster_graph_method = cluster_graph_seurat(resolution = 0.8),
    seed = 1L
  ))

  meta <- get_cell_metadata(proj, add_dataset_column = FALSE)
  expect_true("seurat_clusters" %in% colnames(meta))
  expect_true(all(!is.na(meta$seurat_clusters)))
})
