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

# Helper function to create a test MarchRProject with matrices
create_test_project <- function(nrow = 10, ncol1 = 24, ncol2 = 24, seed = 12345) {
  set.seed(seed)
  
  # Create project
  proj <- MarchRProject()
  
  # Create first matrix
  mat1 <- matrix(runif(nrow * ncol1), nrow = nrow) %>%
    as("dgCMatrix") %>%
    as("IterableMatrix")
  rownames(mat1) <- paste0("feat", seq_len(nrow))
  colnames(mat1) <- paste0("cell1_", seq_len(ncol1))
  proj <- add_matrix(proj, mat1, "RNA", "dataset1")
  
  # Create second matrix only if ncol2 > 0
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

test_that("LSI S3 generic works with MarchRProject", {
  # Create test project
  proj <- create_test_project()

  # Test LSI on project
  proj <- LSI(proj, dim_reduction_name = "test_lsi", n_dimensions = 5)

  # Check that DimReduction was stored
  expect_true("test_lsi" %in% dim_reduction_names(proj))

  # Get the LSI result
  lsi_result <- get_dim_reduction(proj, "test_lsi")
  expect_s3_class(lsi_result, "LSI")
  expect_s3_class(lsi_result, "DimReduction")
  expect_equal(ncol(lsi_result$cell_embeddings), 5)
  expect_equal(nrow(lsi_result$cell_embeddings), 48) # 24 + 24 cells
})

test_that("project_dim_reduction works with basic usage", {
  # Create test project
  proj <- create_test_project()

  # Create LSI
  proj <- LSI(proj, dim_reduction_name = "test_lsi", n_dimensions = 5)

  # Project using the stored DimReduction
  proj <- project_dim_reduction(
    proj,
    assay_name = "RNA",
    dim_reduction_name = "test_lsi",
    output_assay_name = "lsi_projection"
  )

  # Check that projected assays were created
  expect_true("lsi_projection" %in% get_assay_names(proj))

  # Check dimensions of projected data
  proj_mat1 <- proj[["lsi_projection", "dataset1"]]
  proj_mat2 <- proj[["lsi_projection", "dataset2"]]

  expect_equal(nrow(proj_mat1), 5)
  expect_equal(ncol(proj_mat1), 24)
  expect_equal(nrow(proj_mat2), 5)
  expect_equal(ncol(proj_mat2), 24)

  # Check row names are dimension names
  expect_equal(rownames(proj_mat1), paste0("dim_", 1:5))
  expect_equal(rownames(proj_mat2), paste0("dim_", 1:5))
})

test_that("project_dim_reduction works with specific datasets", {
  # Create test project with three datasets
  proj <- create_test_project()
  
  # Add a third dataset
  mat3 <- matrix(runif(240), nrow = 10) %>%
    as("dgCMatrix") %>%
    as("IterableMatrix")
  rownames(mat3) <- paste0("feat", seq_len(10))
  colnames(mat3) <- paste0("cell3_", seq_len(24))
  proj <- add_matrix(proj, mat3, "RNA", "dataset3")

  # Create LSI
  proj <- LSI(proj, dim_reduction_name = "test_lsi", n_dimensions = 3)

  # Project only specific datasets
  proj <- project_dim_reduction(
    proj,
    assay_name = "RNA",
    dim_reduction_name = "test_lsi",
    dataset_names = c("dataset1", "dataset3"),
    output_assay_name = "lsi_projection"
  )

  # Check that only specified datasets have the projected assay
  assay_names <- get_assay_names(proj, as_list = TRUE)
  expect_true("lsi_projection" %in% assay_names[[1]])
  expect_false("lsi_projection" %in% assay_names[[2]])
  expect_true("lsi_projection" %in% assay_names[[3]])
})

test_that("project_dim_reduction handles overwrite parameter", {
  # Create test project with single dataset
  proj <- create_test_project(ncol2 = 0)  # Only create first dataset

  # Create LSI
  proj <- LSI(proj, dim_reduction_name = "test_lsi", n_dimensions = 3)

  # Project first time
  proj <- project_dim_reduction(
    proj,
    assay_name = "RNA",
    dim_reduction_name = "test_lsi",
    output_assay_name = "projection"
  )

  # Try to project again without overwrite - should fail
  expect_error(
    project_dim_reduction(
      proj,
      assay_name = "RNA",
      dim_reduction_name = "test_lsi",
      output_assay_name = "projection",
      overwrite = FALSE
    ),
    "already exists"
  )

  # Project again with overwrite - should succeed
  expect_no_error(
    project_dim_reduction(
      proj,
      assay_name = "RNA",
      dim_reduction_name = "test_lsi",
      output_assay_name = "projection",
      overwrite = TRUE
    )
  )
})

test_that("project_dim_reduction handles missing DimReduction", {
  # Create test project
  proj <- create_test_project(ncol2 = 0)  # Only create first dataset

  # Try to project with non-existent DimReduction
  expect_error(
    project_dim_reduction(
      proj,
      dim_reduction_name = "nonexistent",
      output_assay_name = "projection"
    ),
    "not found"
  )
})

test_that("project_dim_reduction passes through additional arguments", {
  skip_if_not_installed("RcppHNSW")
  # Create larger test project for IterativeLSI
  proj <- create_test_project(nrow = 50, ncol1 = 100, ncol2 = 0)  # Only create first dataset

  # Create IterativeLSI with multiple iterations
  proj <- IterativeLSI(
    proj,
    dim_reduction_name = "iter_lsi",
    n_dimensions = 5,
    n_iterations = 2,
    feature_selection_method = select_features_variance(num_feats = 0.5),
    cluster_method = cluster_cells_graph(knn_method = knn_annoy)
  )

  # Project using specific iteration parameter

  expect_no_error(
    proj <- project_dim_reduction(
      proj,
      assay_name = "RNA",
      dim_reduction_name = "iter_lsi",
      output_assay_name = "iter_projection",
      iteration = 1L
    )
  )

  # Check that projected assay was created
  expect_true(
    "iter_projection" %in% names(proj$datasets[['dataset1']]$matrices)
  )
})

test_that("run_harmony on DimReduction works with explicit groups", {
  skip_if_not_installed("harmony")
  set.seed(123)
  embeddings <- matrix(rnorm(60), nrow = 20, ncol = 3)
  rownames(embeddings) <- paste0("cell", seq_len(nrow(embeddings)))
  dim_red <- DimReduction(
    cell_embeddings = embeddings,
    feature_names = paste0("feat", seq_len(ncol(embeddings)))
  )

  group_assignments <- rep(letters[1:2], each = 10)
  names(group_assignments) <- rownames(embeddings)

  harmonized <- suppressWarnings(run_harmony(
    dim_red,
    group_values = group_assignments,
    nclust = 2,
    .options = harmony::harmony_options(block.size = 0.2)
  ))

  expect_s3_class(harmonized, "HarmonyDimReduction")
  expect_equal(dim(harmonized$cell_embeddings), dim(embeddings))
  expect_equal(rownames(harmonized$cell_embeddings), rownames(embeddings))
})

test_that("run_harmony works with metadata column for MarchRDataset", {
  skip_if_not_installed("harmony")
  proj <- create_test_project(ncol1 = 30, ncol2 = 0)
  dataset <- proj$datasets[["dataset1"]]

  batch_values <- rep(c("batch1", "batch2"), length.out = length(cell_names(dataset)))
  names(batch_values) <- cell_names(dataset)
  dataset <- add_cell_metadata_col(dataset, batch_values, "batch")

  embeddings <- matrix(rnorm(length(batch_values) * 4), nrow = length(batch_values))
  rownames(embeddings) <- cell_names(dataset)
  dim_red <- DimReduction(
    cell_embeddings = embeddings,
    feature_names = paste0("feat", seq_len(ncol(embeddings)))
  )

  harmonized <- suppressWarnings(run_harmony(
    dataset,
    dim_reduction = dim_red,
    group_by = "batch",
    nclust = 2,
    .options = harmony::harmony_options(block.size = 0.2)
  ))

  expect_s3_class(harmonized, "HarmonyDimReduction")
  expect_equal(rownames(harmonized$cell_embeddings), cell_names(dataset))
})

test_that("run_harmony stores harmonized reductions in MarchRProject", {
  skip_if_not_installed("harmony")
  proj <- create_test_project(ncol1 = 30, ncol2 = 30)

  dataset1_cells <- cell_names(proj$datasets[["dataset1"]])
  dataset2_cells <- cell_names(proj$datasets[["dataset2"]])

  proj <- add_cell_metadata_col(
    proj,
    setNames(rep("batch1", length(dataset1_cells)), dataset1_cells),
    "batch",
    dataset_name = "dataset1"
  )
  proj <- add_cell_metadata_col(
    proj,
    setNames(rep("batch2", length(dataset2_cells)), dataset2_cells),
    "batch",
    dataset_name = "dataset2"
  )

  all_cells <- c(dataset1_cells, dataset2_cells)
  embeddings <- matrix(rnorm(length(all_cells) * 5), nrow = length(all_cells))
  rownames(embeddings) <- all_cells
  dim_red <- DimReduction(
    cell_embeddings = embeddings,
    feature_names = paste0("feat", seq_len(ncol(embeddings)))
  )

  proj <- add_dim_reduction(proj, dim_red, "lsi_initial", overwrite = TRUE)

  proj <- suppressWarnings(run_harmony(
    proj,
    dim_reduction = "lsi_initial",
    group_by = "batch",
    output_dim_reduction_name = "lsi_harmony",
    nclust = 2,
    .options = harmony::harmony_options(block.size = 0.2)
  ))

  expect_true("lsi_harmony" %in% dim_reduction_names(proj))
  harmonized <- get_dim_reduction(proj, "lsi_harmony")
  expect_s3_class(harmonized, "HarmonyDimReduction")
  expect_equal(rownames(harmonized$cell_embeddings), all_cells)
})
