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
  lsi_dimred <- lsi_res_obj$dim_reduction
  # Check that projection results in the same output if used on the same input matrix
  lsi_res_proj <- project(lsi_dimred, mat)
  # Check setting pca correlations to non-1 value
  lsi_res_obj_corr <- LSI(mat, n_dimensions = n_dimensions, corr_cutoff = 0.2)

  expect_equal(ncol(lsi_res), 5)
  expect_equal(nrow(lsi_res), ncol(mat))
  expect_equal(ncol(lsi_res_t), 5)
  expect_equal(nrow(lsi_res_t), nrow(mat))
  expect_equal(nrow(lsi_res_proj), ncol(mat))
  expect_lt(ncol(lsi_res_obj_corr$cell_embeddings), n_dimensions)
  expect_s3_class(lsi_dimred, c("LSI", "DimReduction"))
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
    first_selection = "var",
    feature_selection_method = select_features_variance(num_feats = 250L),
    binarize = FALSE,
    outlier_quantiles = NULL,
    cluster_method = cluster_cells_graph(knn_method = knn_annoy)
  ))
  lsi_dimred <- lsi_res_obj$dim_reduction
  lsi_res_proj <- project(lsi_dimred, mat)
  lsi_res_proj_iter_1 <- expect_no_error(project(
    lsi_dimred,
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
      first_selection = "var",
      feature_selection_method = select_features_variance(num_feats = 250L),
      binarize = FALSE,
      cluster_method = cluster_cells_graph(
        knn_method = knn_annoy(k = 12),
        knn_to_graph_method = knn_to_snn_graph(min_val = 0.1)
      )
    )
  )
  lsi_dimred <- lsi_res_obj$dim_reduction
  lsi_res_proj <- project(lsi_dimred, mat)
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
  expect_equal(lsi_result$fitted_params$n_dimensions, 5)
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
    first_selection = "var",
    binarize = FALSE,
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

test_that("run_harmony on matrix works with explicit groups", {
  skip_if_not_installed("harmony")
  set.seed(123)
  embeddings <- matrix(rnorm(60), nrow = 3, ncol = 20)
  rownames(embeddings) <- paste0("dim", seq_len(nrow(embeddings)))
  colnames(embeddings) <- paste0("cell", seq_len(ncol(embeddings)))

  group_assignments <- rep(letters[1:2], each = 10)
  names(group_assignments) <- colnames(embeddings)

  harmonized <- suppressWarnings(run_harmony(
    embeddings,
    group_values = group_assignments,
    nclust = 2,
    .options = harmony::harmony_options(block.size = 0.2)
  ))

  expect_true(is.matrix(harmonized))
  expect_equal(dim(harmonized), dim(embeddings))
  expect_equal(rownames(harmonized), rownames(embeddings))
})

test_that("run_harmony works with metadata column for MarchRDataset", {
  skip_if_not_installed("harmony")
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_test_project(ncol1 = 30, ncol2 = 0)
  dataset <- proj$datasets[["dataset1"]]

  batch_values <- rep(c("batch1", "batch2"), length.out = length(cell_names(dataset)))
  names(batch_values) <- cell_names(dataset)
  dataset <- add_cell_metadata_col(dataset, batch_values, "batch")

  embeddings <- matrix(
    rnorm(3 * length(cell_names(dataset))),
    nrow = 3,
    dimnames = list(
      paste0("dim", seq_len(3)),
      cell_names(dataset)
    )
  )
  dataset <- add_matrix(
    dataset,
    as(embeddings, "IterableMatrix"),
    "embeddings"
  )

  expect_no_message(dataset <- suppressWarnings(run_harmony(
    dataset,
    group_by = "batch",
    assay_name = "embeddings",
    output_assay_name = "embeddings_harmony",
    nclust = 2,
    .options = harmony::harmony_options(block.size = 0.2)
  )))

  expect_true("embeddings_harmony" %in% get_assay_names(dataset))
  harmonized_assay <- dataset[["embeddings_harmony", ]]
  expect_equal(dim(harmonized_assay), dim(embeddings))
})

test_that("run_harmony stores harmonized reductions in MarchRProject", {
  skip_if_not_installed("harmony")
  withr::local_options(rlib_message_verbosity = "verbose")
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
    fitted_params = list(),
    feature_names = paste0("feat", seq_len(ncol(embeddings)))
  )

  proj <- add_dim_reduction(proj, dim_red, "lsi_initial", overwrite = TRUE)
  proj <- add_dimred_embeddings_as_assays(
    proj,
    embeddings,
    dataset_names = c("dataset1", "dataset2"),
    assay_name = "RNA",
    output_assay_name = "lsi_initial",
    overwrite = TRUE
  )

  expect_no_message(proj <- suppressWarnings(run_harmony(
    proj,
    group_by = "batch",
    dataset_names = c("dataset1", "dataset2"),
    assay_name = "lsi_initial",
    output_assay_name = "lsi_harmony",
    nclust = 2,
    .options = harmony::harmony_options(block.size = 0.2)
  )))

  expect_true("lsi_harmony" %in% get_assay_names(proj$datasets[["dataset1"]]))
  expect_true("lsi_harmony" %in% get_assay_names(proj$datasets[["dataset2"]]))
})

test_that("PCA works", {
  set.seed(12345)
  mat <- matrix(runif(240), nrow = 10) %>%
    as("dgCMatrix") %>%
    as("IterableMatrix")
  rownames(mat) <- paste0("feat", seq_len(nrow(mat)))
  colnames(mat) <- paste0("cell", seq_len(ncol(mat)))
  
  n_dimensions <- 5
  pca_res_obj <- PCA(mat, n_dimensions = n_dimensions, n_features = 8)
  pca_res <- pca_res_obj$cell_embeddings
  pca_dimred <- pca_res_obj$dim_reduction
  
  # Check that projection results in the same output if used on the same input matrix
  pca_res_proj <- project(pca_dimred, mat)

  expect_equal(ncol(pca_res), 5)
  expect_equal(nrow(pca_res), ncol(mat))
  expect_equal(nrow(pca_res_proj), ncol(mat))
  expect_s3_class(pca_dimred, c("PCA", "DimReduction"))
  # The fit runs its SVD on a float cache while project() computes in double
  expect_equal(pca_res, pca_res_proj, tolerance = 1e-6)
})

test_that("PCA training normalization divides by standard deviation", {
  set.seed(12345)
  mat <- matrix(runif(240), nrow = 10) %>%
    as("dgCMatrix") %>%
    as("IterableMatrix")
  rownames(mat) <- paste0("feat", seq_len(nrow(mat)))
  colnames(mat) <- paste0("cell", seq_len(ncol(mat)))

  n_dimensions <- 5
  # Select all features so the normalized matrix PCA operates on can be
  # reproduced exactly and the comparison does not depend on selection.
  pca_res <- PCA(
    mat,
    n_dimensions = n_dimensions,
    n_features = nrow(mat),
    threads = 2L
  )$cell_embeddings

  # Reference pipeline using an explicit z-score (divide by SD, not variance).
  x_norm <- normalize_log(mat, scale_factor = 1e4)
  stats <- BPCells::matrix_stats(x_norm, row_stats = "variance")
  means <- stats$row_stats["mean", ]
  sds <- sqrt(stats$row_stats["variance", ])
  sds[sds == 0] <- 1
  z <- (x_norm - means) / sds
  svd_ref <- BPCells::svds(z, k = n_dimensions)
  ref_embeddings <- multiply_cols(svd_ref$v, svd_ref$d)

  # SVD column signs are arbitrary; the Gram matrix is sign-flip invariant.
  expect_equal(
    unname(pca_res %*% t(pca_res)),
    unname(ref_embeddings %*% t(ref_embeddings)),
    tolerance = 1e-6
  )
})

test_that("PCA parameter limiting works", {
  set.seed(12345)
  # Create small matrix to test parameter limiting
  mat <- matrix(runif(60), nrow = 5) %>%
    as("dgCMatrix") %>%
    as("IterableMatrix")
  rownames(mat) <- paste0("feat", seq_len(nrow(mat)))
  colnames(mat) <- paste0("cell", seq_len(ncol(mat)))
  
  # Request multiple threads to exercise the small-matrix statistics workaround.
  pca_res_obj <- PCA(mat, n_features = 2000, n_dimensions = 3, threads = 2L)
  expect_equal(length(pca_res_obj$dim_reduction$fitted_params$variable_feature_names), 5)
  expect_true(all(is.finite(pca_res_obj$cell_embeddings)))
  
  # Test n_dimensions limiting  
  expect_equal(ncol(pca_res_obj$cell_embeddings), 3)

  # In row-major storage, BPCells splits the five features instead of the cells.
  row_major <- t(as(t(as(mat, "dgCMatrix")), "IterableMatrix"))
  pca_row <- PCA(row_major, n_features = 5L, n_dimensions = 3L, threads = 2L)
  expect_equal(dim(pca_row$cell_embeddings), c(12L, 3L))
  expect_true(all(is.finite(pca_row$cell_embeddings)))
  
  # Test with very small matrix
  small_mat <- matrix(runif(12), nrow = 3) %>%
    as("dgCMatrix") %>%
    as("IterableMatrix")
  rownames(small_mat) <- paste0("feat", seq_len(nrow(small_mat)))
  colnames(small_mat) <- paste0("cell", seq_len(ncol(small_mat)))
  
  pca_small <- PCA(small_mat, n_dimensions = 10, threads = 2L)
  expect_equal(dim(pca_small$cell_embeddings), c(4L, 2L))
})

test_that("PCA S3 generic works with MarchRProject", {
  # Create test project
  proj <- create_test_project()

  # Test PCA on project
  proj <- PCA(proj, dim_reduction_name = "test_pca", n_dimensions = 5, n_features = 8)

  # Check that DimReduction was stored
  expect_true("test_pca" %in% dim_reduction_names(proj))

  # Get the PCA result
  pca_result <- get_dim_reduction(proj, "test_pca")
  expect_s3_class(pca_result, "PCA")
  expect_s3_class(pca_result, "DimReduction")
  expect_equal(pca_result$fitted_params$n_dimensions, 5)
})

test_that("project_dim_reduction works with PCA", {
  # Create test project
  proj <- create_test_project()

  # Create PCA
  proj <- PCA(proj, dim_reduction_name = "test_pca", n_dimensions = 5, n_features = 8)

  # Project using the stored DimReduction
  proj <- project_dim_reduction(
    proj,
    assay_name = "RNA",
    dim_reduction_name = "test_pca",
    output_assay_name = "pca_projection"
  )

  # Check that projected assays were created
  expect_true("pca_projection" %in% get_assay_names(proj))

  # Check dimensions of projected data
  proj_mat1 <- proj[["pca_projection", "dataset1"]]
  proj_mat2 <- proj[["pca_projection", "dataset2"]]

  expect_equal(nrow(proj_mat1), 5)
  expect_equal(ncol(proj_mat1), 24)
  expect_equal(nrow(proj_mat2), 5)
  expect_equal(ncol(proj_mat2), 24)

  # Check row names are dimension names
  expect_equal(rownames(proj_mat1), paste0("dim_", 1:5))
  expect_equal(rownames(proj_mat2), paste0("dim_", 1:5))
})

test_that("PCA handles overwrite parameter", {
  # Create test project with single dataset
  proj <- create_test_project(ncol2 = 0)  # Only create first dataset

  # Create PCA first time
  proj <- PCA(proj, assay_name = "RNA", dim_reduction_name = "test_pca", n_dimensions = 3, output_assay_name = "pca_out")

  # Try to create again without overwrite - should fail
  expect_error(
    PCA(proj, assay_name = "RNA", dim_reduction_name = "test_pca", n_dimensions = 3, output_assay_name = "pca_out", overwrite = FALSE),
    "already exists"
  )

  # Create again with overwrite - should succeed
  expect_no_error(
    proj <- PCA(proj, assay_name = "RNA", dim_reduction_name = "test_pca", n_dimensions = 3, output_assay_name = "pca_out", overwrite = TRUE)
  )
})

test_that(".resolve_lsi_preset returns marchr and archr bundles", {
  expect_equal(
    MarchR:::.resolve_lsi_preset("marchr"),
    list(total_features = Inf, sample_cells_pre = Inf)
  )
  expect_equal(
    MarchR:::.resolve_lsi_preset("archr"),
    list(total_features = 500000, sample_cells_pre = 10000)
  )
})

.lsi_zero_fixture <- function() {
  set.seed(7)
  counts <- matrix(rpois(40 * 60, lambda = 2), nrow = 40)
  counts[5, ] <- 0            # a zero-sum feature (row)
  counts[, 3] <- 0            # a zero-sum cell (col)
  rownames(counts) <- paste0("f", seq_len(40))
  colnames(counts) <- paste0("c", seq_len(60))
  methods::as(methods::as(counts, "dgCMatrix"), "IterableMatrix")
}

test_that("LSI drops zero-count cells by default with a warning", {
  mat <- .lsi_zero_fixture()
  expect_warning(
    res <- LSI(mat, n_dimensions = 10, outlier_quantiles = NULL),
    "0 counts"
  )
  expect_false("c3" %in% rownames(res$cell_embeddings))
  expect_equal(nrow(res$cell_embeddings), 59)
})

test_that("LSI drop_zero_cells = FALSE retains all cells without NaN", {
  mat <- .lsi_zero_fixture()
  res <- LSI(mat, n_dimensions = 10, outlier_quantiles = NULL,
             drop_zero_cells = FALSE)
  expect_equal(nrow(res$cell_embeddings), 60)
  expect_false(anyNA(res$cell_embeddings))
})

test_that("LSI drops zero-sum features even when outlier_quantiles is NULL", {
  mat <- .lsi_zero_fixture()
  res <- LSI(mat, n_dimensions = 10, outlier_quantiles = NULL,
             drop_zero_cells = FALSE)
  # f5 (zero row) must be absent from the fitted feature names.
  expect_false("f5" %in% res$dim_reduction$feature_names)
})

test_that("LSI drop_zero_cells = FALSE retains all cells with default outlier_quantiles", {
  mat <- .lsi_zero_fixture()
  res <- LSI(mat, n_dimensions = 10, drop_zero_cells = FALSE)   # default outlier_quantiles
  expect_equal(nrow(res$cell_embeddings), 60)
  expect_false(anyNA(res$cell_embeddings))
  expect_true("c3" %in% rownames(res$cell_embeddings))   # the zero cell is retained
})

test_that("IterativeLSI clusters with cluster_graph_seurat (ArchR's Louvain)", {
  skip_if_not_installed("Seurat")
  set.seed(1)
  mat <- matrix(rpois(40000, 0.3), nrow = 400, ncol = 100) %>% as("dgCMatrix") %>% as("IterableMatrix")
  rownames(mat) <- paste0("feat", seq_len(nrow(mat)))
  colnames(mat) <- paste0("cell", seq_len(ncol(mat)))
  res <- expect_no_error(IterativeLSI(
    mat, n_iterations = 2, n_dimensions = 5L, first_selection = "var",
    feature_selection_method = select_features_variance(num_feats = 200L), outlier_quantiles = NULL,
    cluster_method = cluster_cells_graph(knn_method = knn_annoy, cluster_graph_method = cluster_graph_seurat(resolution = 0.8))
  ))
  expect_equal(nrow(res$cell_embeddings), ncol(mat))
})

test_that("IterativeLSI preset resolves total_features; explicit arg wins", {
  mat <- .lsi_zero_fixture()

  # The default preset is "archr", which caps the pseudobulk pool.
  res_d <- IterativeLSI(mat, n_iterations = 2, n_dimensions = 5,
                        outlier_quantiles = NULL, drop_zero_cells = FALSE)
  expect_equal(res_d$dim_reduction$fitted_params$total_features, 5e5)

  res_m <- IterativeLSI(mat, preset = "marchr", n_iterations = 2, n_dimensions = 5,
                        outlier_quantiles = NULL, drop_zero_cells = FALSE)
  expect_s3_class(res_m$dim_reduction, "IterativeLSI")
  expect_equal(res_m$dim_reduction$fitted_params$total_features, Inf)
  expect_identical(
    res_m$dim_reduction$fitted_params$filter_top_features,
    2500L
  )
  expect_identical(res_m$dim_reduction$fitted_params$pseudobulk_format, "iterable")

  res_a <- IterativeLSI(mat, preset = "archr", total_features = 30,
                        pseudobulk_format = "iterable",
                        n_iterations = 2, n_dimensions = 5,
                        outlier_quantiles = NULL, drop_zero_cells = FALSE)
  expect_s3_class(res_a$dim_reduction, "IterativeLSI")
  expect_equal(res_a$dim_reduction$fitted_params$total_features, 30)
  expect_identical(
    res_a$dim_reduction$fitted_params$filter_top_features,
    2500L
  )
  expect_identical(res_a$dim_reduction$fitted_params$pseudobulk_format, "iterable")
})

test_that("IterativeLSI validates pseudobulk_format", {
  expect_error(
    IterativeLSI(.lsi_zero_fixture(), pseudobulk_format = "sparse"),
    "should be one of"
  )
})

test_that("dense and iterable pseudobulk materializations are identical", {
  counts <- matrix(
    c(1, 0, 2, 0, 3, 1, 0, 4, 0, 2, 1, 0),
    nrow = 3L,
    dimnames = list(paste0("f", 1:3), paste0("c", 1:4))
  )
  x <- methods::as(methods::as(counts, "dgCMatrix"), "IterableMatrix")
  groups <- factor(c("A", "A", "B", "B"))

  dense <- MarchR:::.materialize_lsi_pseudobulk(x, groups, "dense", 1L)
  iterable <- MarchR:::.materialize_lsi_pseudobulk(x, groups, "iterable", 1L)

  expect_true(is.matrix(dense))
  expect_s4_class(iterable, "IterableMatrix")
  expect_identical(dense, suppressWarnings(as.matrix(iterable)))
})

.binom_lsi_mat <- function() {
  set.seed(2026)
  counts <- matrix(
    rbinom(80L * 100L, size = 2L, prob = 0.15),
    nrow = 80L,
    dimnames = list(paste0("feature", seq_len(80)), paste0("cell", seq_len(100)))
  )
  methods::as(methods::as(counts, "dgCMatrix"), "IterableMatrix")
}

test_that("dense and iterable IterativeLSI pseudobulk paths agree", {
  skip_if_not_installed("RcppHNSW")
  x <- .binom_lsi_mat()
  fixed_clusters <- function(x, ...) {
    factor(rep(c("A", "B"), length.out = nrow(x)))
  }
  run_format <- function(format) {
    set.seed(99)
    IterativeLSI(
      x,
      n_iterations = 2L,
      n_dimensions = 5L,
      feature_selection_method = select_features_variance(num_feats = 20L),
      total_features = 40L,
      pseudobulk_format = format,
      cluster_method = fixed_clusters,
      outlier_quantiles = NULL,
      threads = 1L
    )
  }

  dense <- run_format("dense")
  iterable <- run_format("iterable")

  expect_identical(
    dense$dim_reduction$fitted_params$iter_info$feature_names,
    iterable$dim_reduction$fitted_params$iter_info$feature_names
  )
  expect_equal(dense$cell_embeddings, iterable$cell_embeddings, tolerance = 1e-8)
})

test_that("IterativeLSI pseudobulk feature selection is unaffected by thread count", {
  skip_if_not_installed("RcppHNSW")
  x <- .binom_lsi_mat()
  # Two clusters give a 2-column pseudobulk, far narrower than the threads * 4 chunks
  # BPCells' multithreaded matrix_stats() splits a matrix into
  fixed_clusters <- function(x, ...) {
    factor(rep(c("A", "B"), length.out = nrow(x)))
  }
  # No total_features cap: tied means at the pool cutoff can resolve differently when
  # multithreaded matrix_stats() merges chunk means in a different floating-point order
  run_threads <- function(threads) {
    set.seed(99)
    IterativeLSI(
      x,
      n_iterations = 2L,
      n_dimensions = 5L,
      feature_selection_method = select_features_variance(num_feats = 20L),
      cluster_method = fixed_clusters,
      outlier_quantiles = NULL,
      threads = threads
    )
  }

  single <- run_threads(1L)
  multi <- run_threads(4L)

  expect_identical(
    multi$dim_reduction$fitted_params$iter_info$feature_names,
    single$dim_reduction$fitted_params$iter_info$feature_names
  )
})

test_that("IterativeLSI clusters single-threaded unless threads is set explicitly", {
  withr::local_options(MarchR.threads = 4L)
  x <- .binom_lsi_mat()
  seen <- integer(0)
  spy_clusters <- function(x, threads = 0L, ...) {
    seen <<- c(seen, as.integer(threads))
    factor(rep(c("A", "B"), length.out = nrow(x)))
  }
  run <- function(...) {
    IterativeLSI(
      x,
      n_iterations = 2L,
      n_dimensions = 5L,
      feature_selection_method = select_features_variance(num_feats = 20L),
      cluster_method = spy_clusters,
      outlier_quantiles = NULL,
      ...
    )
  }

  run()
  expect_identical(seen, 1L)
  seen <- integer(0)
  run(threads = 2L)
  expect_identical(seen, 2L)
})

test_that("project() on an LSI is single-threaded by default and warns on explicit threads", {
  withr::local_options(MarchR.threads = 4L)
  x <- .binom_lsi_mat()
  fit <- LSI(x, n_dimensions = 5L, outlier_quantiles = NULL, threads = 1L)

  expect_no_warning(project(fit$dim_reduction, x))
  expect_warning(project(fit$dim_reduction, x, threads = 2L), "does not benefit")
})

test_that("IterativeLSI marchr default records one iteration for n_iterations=1", {
  mat <- .lsi_zero_fixture()
  res <- IterativeLSI(mat, n_iterations = 1, n_dimensions = 5,
                      first_selection = "top", outlier_quantiles = NULL,
                      drop_zero_cells = FALSE)
  expect_equal(nrow(res$dim_reduction$fitted_params$iter_info), 1L)
})

test_that("IterativeLSI reuses global means and directly controls top removal", {
  mat <- .lsi_zero_fixture()
  observed_means <- NULL
  observed_n_total <- NULL
  observed_filter_top_features <- NULL
  original_select_features_top <- select_features_top
  testthat::local_mocked_bindings(
    select_features_top = function(
      mat,
      ...,
      feature_means = NULL,
      n_total = NULL,
      filter_top_features = NULL
    ) {
      observed_means <<- feature_means
      observed_n_total <<- n_total
      observed_filter_top_features <<- filter_top_features
      original_select_features_top(
        mat,
        ...,
        feature_means = feature_means,
        n_total = n_total,
        filter_top_features = filter_top_features
      )
    },
    .package = "MarchR"
  )

  marchr_res <- IterativeLSI(
    mat,
    n_iterations = 1L,
    n_dimensions = 5L,
    first_selection = "top",
    outlier_quantiles = NULL,
    drop_zero_cells = FALSE,
    threads = 1L
  )

  expect_identical(
    unname(observed_means),
    marchr_res$dim_reduction$fitted_params$feature_means
  )
  expect_null(observed_n_total)
  expect_identical(observed_filter_top_features, 2500L)

  observed_means <- NULL
  observed_n_total <- NULL
  observed_filter_top_features <- NULL
  archr_res <- IterativeLSI(
    mat,
    preset = "archr",
    total_features = 30L,
    filter_top_features = 7L,
    n_iterations = 1L,
    n_dimensions = 5L,
    first_selection = "top",
    outlier_quantiles = NULL,
    drop_zero_cells = FALSE,
    threads = 1L
  )

  expect_identical(
    unname(observed_means),
    archr_res$dim_reduction$fitted_params$feature_means
  )
  expect_null(observed_n_total)
  expect_identical(observed_filter_top_features, 7L)
  expect_identical(
    archr_res$dim_reduction$fitted_params$filter_top_features,
    7L
  )
})

test_that("IterativeLSI(preset='marchr') matches the un-preset default path", {
  mat <- .lsi_zero_fixture()
  a <- IterativeLSI(mat, n_iterations = 2, n_dimensions = 5,
                    outlier_quantiles = NULL, drop_zero_cells = FALSE)
  b <- IterativeLSI(mat, preset = "marchr", n_iterations = 2, n_dimensions = 5,
                    outlier_quantiles = NULL, drop_zero_cells = FALSE)
  expect_equal(a$cell_embeddings, b$cell_embeddings)
})

test_that(".draw_lsi_subsample is deterministic and respects size", {
  cells <- paste0("c", seq_len(100))
  s1 <- MarchR:::.draw_lsi_subsample(cells, n = 20, sample_group = NULL, seed = 1)
  s2 <- MarchR:::.draw_lsi_subsample(cells, n = 20, sample_group = NULL, seed = 1)
  expect_identical(s1, s2)
  expect_length(s1, 20)
  expect_true(all(s1 %in% cells))
})

test_that(".draw_lsi_subsample returns all cells when n disables sampling", {
  cells <- paste0("c", seq_len(50))
  expect_identical(
    MarchR:::.draw_lsi_subsample(cells, n = Inf, sample_group = NULL, seed = 1),
    cells
  )
  expect_identical(
    MarchR:::.draw_lsi_subsample(cells, n = 200, sample_group = NULL, seed = 1),
    cells
  )
})

test_that(".draw_lsi_subsample stratifies proportionally by group", {
  cells <- paste0("c", seq_len(100))
  grp <- rep(c("A", "B"), times = c(80, 20))   # 80/20 split
  s <- MarchR:::.draw_lsi_subsample(cells, n = 50, sample_group = grp, seed = 1)
  tab <- table(grp[match(s, cells)])
  expect_true(tab[["A"]] >= 39 && tab[["A"]] <= 41)
  expect_true(tab[["B"]] >= 9 && tab[["B"]] <= 11)
})

test_that(".draw_lsi_subsample does not mutate the caller's RNG state", {
  cells <- paste0("c", seq_len(100))
  set.seed(123); before <- .Random.seed
  invisible(MarchR:::.draw_lsi_subsample(cells, n = 10, sample_group = NULL, seed = 5))
  expect_identical(.Random.seed, before)
})

test_that("IterativeLSI subsampling embeds all cells and disables cleanly", {
  set.seed(11)
  counts <- matrix(rpois(60 * 400, lambda = 2), nrow = 60)
  rownames(counts) <- paste0("f", seq_len(60))
  colnames(counts) <- paste0("c", seq_len(400))
  mat <- methods::as(methods::as(counts, "dgCMatrix"), "IterableMatrix")

  res <- IterativeLSI(mat, n_iterations = 2, n_dimensions = 10,
                      sample_cells_pre = 100, outlier_quantiles = NULL,
                      drop_zero_cells = FALSE)
  expect_equal(nrow(res$cell_embeddings), 400)

  set.seed(1); a <- IterativeLSI(mat, n_iterations = 2, n_dimensions = 10,
                                 sample_cells_pre = 10000, outlier_quantiles = NULL,
                                 drop_zero_cells = FALSE)
  set.seed(1); b <- IterativeLSI(mat, n_iterations = 2, n_dimensions = 10,
                                 sample_cells_pre = Inf, outlier_quantiles = NULL,
                                 drop_zero_cells = FALSE)
  expect_equal(a$cell_embeddings, b$cell_embeddings)
})

test_that("IterativeLSI subsampling is reproducible for a fixed seed", {
  set.seed(11)
  counts <- matrix(rpois(60 * 400, lambda = 2), nrow = 60)
  rownames(counts) <- paste0("f", seq_len(60))
  colnames(counts) <- paste0("c", seq_len(400))
  mat <- methods::as(methods::as(counts, "dgCMatrix"), "IterableMatrix")
  r1 <- IterativeLSI(mat, n_iterations = 2, n_dimensions = 10,
                     sample_cells_pre = 100, seed = 42, outlier_quantiles = NULL,
                     drop_zero_cells = FALSE)
  r2 <- IterativeLSI(mat, n_iterations = 2, n_dimensions = 10,
                     sample_cells_pre = 100, seed = 42, outlier_quantiles = NULL,
                     drop_zero_cells = FALSE)
  expect_equal(
    r1$dim_reduction$fitted_params$iter_info$feature_names,
    r2$dim_reduction$fitted_params$iter_info$feature_names
  )
})

test_that("IterativeLSI subsampling works across three iterations", {
  set.seed(11)
  counts <- matrix(rpois(60 * 400, lambda = 2), nrow = 60)
  rownames(counts) <- paste0("f", seq_len(60))
  colnames(counts) <- paste0("c", seq_len(400))
  mat <- methods::as(methods::as(counts, "dgCMatrix"), "IterableMatrix")
  res <- IterativeLSI(mat, n_iterations = 3, n_dimensions = 10,
                      sample_cells_pre = 100, outlier_quantiles = NULL,
                      drop_zero_cells = FALSE)
  expect_equal(nrow(res$cell_embeddings), 400)
})

test_that("IterativeLSI validates top removal, sample_cells_pre, and seed", {
  counts <- matrix(rpois(20 * 30, lambda = 2), nrow = 20)
  rownames(counts) <- paste0("f", seq_len(20))
  colnames(counts) <- paste0("c", seq_len(30))
  mat <- methods::as(methods::as(counts, "dgCMatrix"), "IterableMatrix")
  expect_error(
    IterativeLSI(mat, n_iterations = 2, n_dimensions = 5,
                 filter_top_features = -1),
    "greater than zero"
  )
  expect_error(
    IterativeLSI(mat, n_iterations = 2, n_dimensions = 5,
                 filter_top_features = 1.5),
    "whole number"
  )
  expect_error(
    IterativeLSI(mat, n_iterations = 2, n_dimensions = 5, sample_cells_pre = 0),
    "positive"
  )
  expect_error(
    IterativeLSI(mat, n_iterations = 2, n_dimensions = 5, sample_cells_pre = -5),
    "positive"
  )
  expect_error(
    IterativeLSI(mat, n_iterations = 2, n_dimensions = 5, sample_cells_pre = NA_real_),
    "positive"
  )
  expect_error(
    IterativeLSI(mat, n_iterations = 2, n_dimensions = 5, seed = NA_real_),
    "`seed`"
  )
  expect_error(
    IterativeLSI(mat, n_iterations = 2, n_dimensions = 5,
                sample_group = rep("A", ncol(mat) - 1)),
    "sample_group"
  )
})

test_that("IterativeLSI.MarchRProject threads subsampling and covers all cells", {
  skip_if_not_installed("RcppHNSW")
  # Two datasets so sample_group is auto-populated from per-cell dataset membership
  proj <- create_test_project(nrow = 50, ncol1 = 80, ncol2 = 60)

  res <- IterativeLSI(
    proj,
    n_dimensions = 5,
    n_iterations = 2,
    first_selection = "var",
    binarize = FALSE,
    feature_selection_method = select_features_variance(num_feats = 0.5),
    cluster_method = cluster_cells_graph(knn_method = knn_annoy),
    sample_cells_pre = 50,
    seed = 1
  )

  dr <- get_dim_reduction(res, "IterativeLSI")
  expect_true(nrow(dr$fitted_params$iter_info) >= 1L)

  mat1 <- res[["IterativeLSI", "dataset1"]]
  mat2 <- res[["IterativeLSI", "dataset2"]]
  expect_equal(ncol(mat1), 80)
  expect_equal(ncol(mat2), 60)
})

test_that("IterativeLSI caps the pseudobulk feature pool at total_features", {
  skip_if_not_installed("RcppHNSW")
  x <- .binom_lsi_mat()
  fixed_clusters <- function(x, ...) {
    factor(rep(c("A", "B"), length.out = nrow(x)))
  }

  selector_dims <- list()
  recording_selector <- function(mat, ...) {
    selector_dims[[length(selector_dims) + 1L]] <<- dim(mat)
    select_features_variance(mat, num_feats = 20L, ...)
  }

  set.seed(99)
  res <- IterativeLSI(
    x,
    n_iterations = 3L,
    n_dimensions = 5L,
    first_selection = "top",
    feature_selection_method = recording_selector,
    total_features = 40L,
    cluster_method = fixed_clusters,
    outlier_quantiles = NULL,
    threads = 1L
  )

  expect_equal(nrow(res$dim_reduction$fitted_params$iter_info), 3L)
  # Iterations 2 and 3 select from the pseudobulk; iteration 1 uses `first_selection`.
  expect_length(selector_dims, 2L)
  expect_true(all(vapply(selector_dims, function(d) d[[1L]] == 40L, logical(1))))
})


test_that("PCA removes its on-disk normalization cache", {
  set.seed(12345)
  mat <- matrix(runif(240), nrow = 10) %>%
    as("dgCMatrix") %>%
    as("IterableMatrix")
  rownames(mat) <- paste0("feat", seq_len(nrow(mat)))
  colnames(mat) <- paste0("cell", seq_len(ncol(mat)))

  before <- list.files(tempdir(), pattern = "^marchr_pca_")
  pca_res <- PCA(mat, n_dimensions = 5, n_features = 8)
  after <- list.files(tempdir(), pattern = "^marchr_pca_")

  expect_identical(after, before)
  expect_equal(ncol(pca_res$cell_embeddings), 5)
})

test_that("LSI reports its fit and dropped components, then its result", {
  withr::local_options(rlib_message_verbosity = "verbose")
  set.seed(1)
  scale <- seq(0.2, 3, length.out = 200)
  counts <- matrix(rpois(100 * 200, lambda = rep(2 * scale, each = 100)), nrow = 100,
                   dimnames = list(paste0("f", 1:100), paste0("c", 1:200)))
  mat <- methods::as(methods::as(counts, "dgCMatrix"), "IterableMatrix")

  msgs <- capture_messages(LSI(mat, n_dimensions = 5, corr_cutoff = 0.5, threads = 1L, verbose = TRUE))
  expect_match(msgs[c(1, length(msgs))], "^[0-9]{4}-[0-9]{2}-[0-9]{2} [0-9:]{8} ", perl = TRUE)
  lines <- .strip_log(msgs)
  expect_length(lines, 4)
  expect_identical(lines[1], "LSI: 200 cells, 100 features, 5 dims, 1 thread")
  expect_identical(lines[2], "Fit LSI on 191 cells, projected 9 depth outliers [Xs]")
  expect_match(lines[3], "^Dropped LSI component 1 \\(r = [0-9.]+ with total counts\\)$", perl = TRUE)
  expect_identical(lines[4], "LSI finished [Xs]: 200 x 4 embedding")
  expect_null(.log_clock$start)

  depth <- structure(stats::setNames(colSums(counts), colnames(counts)), label = "nFrags")
  lines <- .strip_log(capture_messages(
    LSI(mat, n_dimensions = 5, corr_cutoff = 0.5, depth = depth, threads = 1L, verbose = TRUE)
  ))
  expect_match(lines[3], " with log10\\(nFrags\\)\\)$", perl = TRUE)
  expect_no_message(LSI(mat, n_dimensions = 5, corr_cutoff = 0.5, threads = 1L, verbose = FALSE))

  lines <- .strip_log(capture_messages(
    LSI(mat, n_dimensions = 5, corr_cutoff = 0.05, threads = 1L, verbose = TRUE)
  ))
  expect_match(
    lines[3], "^Dropped LSI components [0-9, ]+ \\(r = [0-9., ]+ with total counts\\)$", perl = TRUE
  )
})

test_that("LSI on a project prints one setup and one finished line naming the dim reduction", {
  proj <- create_test_project()
  lines <- .strip_log(capture_messages(
    proj <- LSI(proj, dim_reduction_name = "test_lsi", n_dimensions = 5, threads = 1L, verbose = TRUE)
  ))
  expect_match(lines[1], "^LSI: [0-9,]+ cells, [0-9,]+ features, 5 dims, 1 thread$", perl = TRUE)
  expect_match(
    lines[length(lines)],
    "^LSI finished \\[Xs\\]: added dim reduction 'test_lsi' \\([0-9,]+ x [0-9]+\\)$",
    perl = TRUE
  )
  expect_equal(sum(grepl("^LSI: ", lines)), 1L)
  expect_equal(sum(grepl("^LSI finished", lines)), 1L)
  expect_false(any(grepl("Finished \\[", lines)))
})

test_that("IterativeLSI reports each iteration's steps and silences the KNN search", {
  skip_if_not_installed("RcppHNSW")
  withr::local_options(rlib_message_verbosity = "verbose")
  set.seed(1)
  mat <- matrix(runif(50000), nrow = 500, ncol = 100) %>%
    as("dgCMatrix") %>%
    as("IterableMatrix")
  rownames(mat) <- paste0("feat", seq_len(500))
  colnames(mat) <- paste0("cell", seq_len(100))

  msgs <- capture_messages(IterativeLSI(
    mat, n_iterations = 2, n_dimensions = 10L, first_selection = "var",
    feature_selection_method = select_features_variance(num_feats = 250L),
    binarize = FALSE, outlier_quantiles = NULL, threads = 1L, verbose = TRUE
  ))
  expect_false(any(grepl("HNSW", msgs)))
  lines <- .strip_log(msgs)
  dropped <- grepl("Dropped LSI component", lines)
  expect_true(all(grepl("^  Dropped LSI components? [0-9, ]+ \\(r = [0-9., ]+ with total counts\\)$",
                        lines[dropped])))
  patterns <- c(
    "^Iterative LSI: 100 cells, 2 iterations, 10 dims, 1 thread$",
    "^\\[Iteration 1/2\\]$",
    "^  Selected 250 variable features \\[Xs\\]$",
    "^  Fit LSI on 100 cells \\[Xs\\]$",
    "^  Found [0-9]+ clusters?(, merged to [0-9]+)? \\[Xs\\]$",
    "^  Pseudobulked [0-9]+ clusters? \\[Xs\\]$",
    "^  Iteration finished \\[Xs\\]$",
    "^\\[Iteration 2/2\\]$",
    "^  Selected 250 variable features \\[Xs\\]$",
    "^  Fit LSI on 100 cells \\[Xs\\]$",
    "^  Iteration finished \\[Xs\\]$",
    "^Iterative LSI finished \\[Xs\\]: 100 x 10 embedding$"
  )
  core <- lines[!dropped]
  expect_length(core, length(patterns))
  for (k in seq_along(patterns)) expect_match(core[k], patterns[k], perl = TRUE)
  expect_no_message(IterativeLSI(
    mat, n_iterations = 2, n_dimensions = 10L, first_selection = "var",
    feature_selection_method = select_features_variance(num_feats = 250L),
    binarize = FALSE, outlier_quantiles = NULL, threads = 1L, verbose = FALSE
  ))
})

test_that("IterativeLSI on a project prints one setup and one finished line", {
  proj <- create_test_project(nrow = 50, ncol1 = 100, ncol2 = 0)
  lines <- .strip_log(capture_messages(proj <- IterativeLSI(
    proj, n_iterations = 1, n_dimensions = 5L, binarize = FALSE, threads = 1L, verbose = TRUE
  )))
  expect_match(lines[1], "^Iterative LSI: [0-9,]+ cells, 1 iteration, 5 dims, 1 thread$", perl = TRUE)
  expect_match(lines[3], "^  Selected [0-9,]+ features \\(top accessible\\) \\[Xs\\]$", perl = TRUE)
  expect_match(lines[length(lines)],
    "^Iterative LSI finished \\[Xs\\]: added dim reduction 'IterativeLSI' \\([0-9,]+ x [0-9]+\\)$",
    perl = TRUE)
  expect_equal(sum(grepl("^Iterative LSI", lines)), 2L)
  expect_false(any(grepl("Finished \\[", lines)))
})

test_that("PCA reports its variable features and fit, then its result", {
  withr::local_options(rlib_message_verbosity = "verbose")
  set.seed(12345)
  mat <- matrix(runif(240), nrow = 10) %>%
    as("dgCMatrix") %>%
    as("IterableMatrix")
  rownames(mat) <- paste0("feat", seq_len(nrow(mat)))
  colnames(mat) <- paste0("cell", seq_len(ncol(mat)))

  msgs <- capture_messages(PCA(mat, n_dimensions = 5, n_features = 8, threads = 1L, verbose = TRUE))
  expect_match(msgs[c(1, length(msgs))], "^[0-9]{4}-[0-9]{2}-[0-9]{2} [0-9:]{8} ", perl = TRUE)
  lines <- .strip_log(msgs)
  expect_length(lines, 4)
  expect_identical(lines, c(
    "PCA: 24 cells, 10 features, 5 dims, 1 thread",
    "Selected 8 variable features [Xs]",
    "Fit PCA on 24 cells [Xs]",
    "PCA finished [Xs]: 24 x 5 embedding"
  ))
  expect_null(.log_clock$start)
  expect_no_message(PCA(mat, n_dimensions = 5, n_features = 8, threads = 1L, verbose = FALSE))
})

test_that("PCA reports n_features and dims only when they are capped", {
  withr::local_options(rlib_message_verbosity = "verbose")
  set.seed(12345)
  mat <- matrix(runif(60), nrow = 5) %>%
    as("dgCMatrix") %>%
    as("IterableMatrix")
  rownames(mat) <- paste0("feat", seq_len(nrow(mat)))
  colnames(mat) <- paste0("cell", seq_len(ncol(mat)))

  lines <- .strip_log(capture_messages(
    PCA(mat, n_features = 2000, n_dimensions = 10, threads = 1L, verbose = TRUE)
  ))
  expect_length(lines, 6)
  expect_identical(lines, c(
    "PCA: 12 cells, 5 features, 10 dims, 1 thread",
    "Reduced n_features from 2,000 to 5 (5 features)",
    "Selected 5 variable features [Xs]",
    "Reduced dims from 10 to 4 (5 features)",
    "Fit PCA on 12 cells [Xs]",
    "PCA finished [Xs]: 12 x 4 embedding"
  ))

  wide <- matrix(runif(60), nrow = 10) %>%
    as("dgCMatrix") %>%
    as("IterableMatrix")
  rownames(wide) <- paste0("feat", seq_len(nrow(wide)))
  colnames(wide) <- paste0("cell", seq_len(ncol(wide)))
  lines <- .strip_log(capture_messages(
    PCA(wide, n_features = 8, n_dimensions = 50, threads = 1L, verbose = TRUE)
  ))
  expect_length(lines, 5)
  expect_identical(lines[3], "Reduced dims from 50 to 5 (6 cells)")
})

test_that("PCA on a project prints one setup and one finished line naming the dim reduction", {
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_test_project()
  lines <- .strip_log(capture_messages(proj <- PCA(
    proj, dim_reduction_name = "test_pca", n_dimensions = 5, n_features = 8, threads = 1L, verbose = TRUE
  )))
  expect_length(lines, 4)
  expect_identical(lines, c(
    "PCA: 48 cells, 10 features, 5 dims, 1 thread",
    "Selected 8 variable features [Xs]",
    "Fit PCA on 48 cells [Xs]",
    "PCA finished [Xs]: added dim reduction 'test_pca' (48 x 5)"
  ))
  expect_no_message(PCA(
    proj, assay_name = "RNA", dim_reduction_name = "test_pca", n_dimensions = 5, n_features = 8,
    overwrite = TRUE, threads = 1L, verbose = FALSE
  ))
})

test_that("Project dim reductions validate dims and threads before their setup line", {
  proj <- create_test_project()
  expect_error(LSI(proj, n_dimensions = NA, verbose = TRUE), "\"n_dimensions\" must be numeric")
  expect_error(PCA(proj, threads = NA, verbose = TRUE), "\"threads\" must be numeric")
})

test_that("run_harmony prints nothing unless verbose is passed through to harmony", {
  skip_if_not_installed("harmony")
  withr::local_options(rlib_message_verbosity = "verbose")
  set.seed(123)
  embeddings <- matrix(rnorm(60), nrow = 3, ncol = 20,
                       dimnames = list(paste0("dim", 1:3), paste0("cell", 1:20)))
  groups <- stats::setNames(rep(letters[1:2], each = 10), colnames(embeddings))
  opts <- harmony::harmony_options(block.size = 0.2)

  expect_no_message(suppressWarnings(run_harmony(
    as(embeddings, "IterableMatrix"), group_values = groups, nclust = 2, .options = opts
  )))
  expect_message(suppressWarnings(run_harmony(
    embeddings, group_values = groups, nclust = 2, .options = opts, verbose = TRUE
  )))
})

test_that("IterativeLSI gives the same result for row- and column-major input", {
  col_mat <- .lsi_zero_fixture()
  row_mat <- transpose_storage_order(col_mat)
  expect_equal(storage_order(row_mat), "row")

  run <- function(mat) {
    IterativeLSI(
      mat, n_iterations = 2, n_dimensions = 5, first_selection = "var",
      feature_selection_method = select_features_variance(num_feats = 20L),
      outlier_quantiles = NULL, drop_zero_cells = FALSE,
      cluster_method = function(x, ...) factor(rep(c("A", "B"), length.out = nrow(x)))
    )$cell_embeddings
  }
  expect_equal(run(row_mat), run(col_mat), tolerance = 1e-6)
})

test_that("LSI feature means after dropping zero-count and outlier cells match a re-read", {
  counts <- .lsi_zero_fixture()
  for (binary in c(TRUE, FALSE)) {
    mat <- if (binary) binarize(counts) else counts
    depth <- matrix_stats(mat, col_stats = "mean")$col_stats["mean", ] * nrow(mat)
    cells <- which(depth > 0)
    q <- quantile(depth[cells], c(0.1, 0.9))
    cells <- cells[depth[cells] > q[1] & depth[cells] < q[2]]
    expected <- matrix_stats(mat[, cells], row_stats = "mean")$row_stats["mean", ]
    expected <- expected[expected > 0]

    res <- suppressWarnings(LSI(mat, n_dimensions = 5, outlier_quantiles = c(0.1, 0.9)))
    means <- res$dim_reduction$fitted_params$feature_means
    if (binary) expect_identical(means, expected) else expect_equal(means, expected)
  }
})
