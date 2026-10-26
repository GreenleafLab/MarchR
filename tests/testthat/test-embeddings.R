# Helper: create a project with PCA already computed
# Reuses the same pattern as test-clustering.R
create_embedding_test_project <- function(
  nrow = 10,
  ncol1 = 24,
  ncol2 = 24,
  seed = 12345
) {
  set.seed(seed)
  project_dir <- tempfile("marchr-embedding-project-")
  dir.create(project_dir)
  proj <- MarchRProject(dir = project_dir)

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

  # Add PCA embedding
  proj <- PCA(
    proj,
    assay_name = "RNA",
    output_assay_name = "test_pca",
    dim_reduction_name = "test_pca",
    n_dimensions = 5,
    n_features = 8
  )

  return(proj)
}

test_that(".umap2_defaults pins the HNSW build to one thread", {
  d <- .umap2_defaults(seed = 7L, batch = TRUE, threads = 4L)
  expect_identical(d$n_threads, 4L)
  expect_identical(d$n_build_threads, 1L)
  expect_true(d$batch)
  expect_identical(d$seed, 7L)
})

test_that(".umap_sgd_threads threads only batch models", {
  expect_identical(.umap_sgd_threads(list(batch = TRUE)), "auto")
  expect_identical(.umap_sgd_threads(list(batch = FALSE)), 0L)
  expect_identical(.umap_sgd_threads(list()), 0L)
})

########################################################################
# add_umap.default tests
########################################################################

test_that("add_umap.default works on a dense matrix", {
  skip_if_not_installed("uwot")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))

  umap_coords <- add_umap(embedding, seed = 1L)

  expect_true(is.matrix(umap_coords))
  expect_equal(nrow(umap_coords), 40)
  expect_equal(ncol(umap_coords), 2)
  expect_equal(rownames(umap_coords), rownames(embedding))
  expect_equal(colnames(umap_coords), c("UMAP_1", "UMAP_2"))
})

test_that("add_umap.default errors without rownames", {
  skip_if_not_installed("uwot")
  embedding <- matrix(rnorm(50), nrow = 10, ncol = 5)
  expect_error(add_umap(embedding), "rownames")
})

test_that("add_umap.default errors with fewer than 2 cells", {
  skip_if_not_installed("uwot")
  embedding <- matrix(rnorm(5), nrow = 1, ncol = 5)
  rownames(embedding) <- "cell_1"
  expect_error(add_umap(embedding), "at least 2 cells")
})

test_that("add_umap.default works with dgCMatrix input", {
  skip_if_not_installed("uwot")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))
  embedding_sparse <- as(embedding, "dgCMatrix")

  umap_coords <- add_umap(embedding_sparse, seed = 1L)

  expect_true(is.matrix(umap_coords))
  expect_equal(nrow(umap_coords), 40)
  expect_equal(ncol(umap_coords), 2)
})

test_that("add_umap.default works with IterableMatrix input", {
  skip_if_not_installed("uwot")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))
  colnames(embedding) <- paste0("dim_", seq_len(5))
  embedding_iterable <- t(embedding) %>% as("dgCMatrix") %>% as("IterableMatrix")

  umap_coords <- add_umap(embedding_iterable, seed = 1L)

  expect_true(is.matrix(umap_coords))
  expect_equal(nrow(umap_coords), 40)
  expect_equal(ncol(umap_coords), 2)
})

test_that("add_umap.default respects n_components", {
  skip_if_not_installed("uwot")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))

  umap_coords <- add_umap(embedding, n_components = 3L, seed = 1L)

  expect_equal(ncol(umap_coords), 3)
  expect_equal(colnames(umap_coords), c("UMAP_1", "UMAP_2", "UMAP_3"))
})

test_that("add_umap.default is reproducible with same seed", {
  skip_if_not_installed("uwot")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))

  umap1 <- add_umap(embedding, seed = 123L)
  umap2 <- add_umap(embedding, seed = 123L)
  expect_equal(umap1, umap2)
})

test_that("add_umap.default fits with umap2 and records reproducible thread settings", {
  skip_if_not_installed("uwot")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))

  res <- add_umap(embedding, n_neighbors = 10L, threads = 2L, return_model = TRUE)
  expect_true(res$params$batch)
  expect_identical(res$params$n_build_threads, 1L)
  expect_identical(res$params$seed, 1L)
  expect_identical(res$model$seed, 1L)
  expect_identical(res$model$nn_method, "hnsw")
  uwot::unload_uwot(res$model)
})

test_that("add_umap.default batch = TRUE matches across thread counts", {
  skip_if_not_installed("uwot")
  set.seed(42)
  embedding <- matrix(rnorm(300 * 10), nrow = 300, ncol = 10)
  rownames(embedding) <- paste0("cell_", seq_len(300))

  one <- add_umap(embedding, n_neighbors = 15L, batch = TRUE, threads = 1L)
  two <- add_umap(embedding, n_neighbors = 15L, batch = TRUE, threads = 2L)
  expect_identical(two, one)
})

test_that("add_umap.default batch = FALSE is seeded and differs from batch = TRUE", {
  skip_if_not_installed("uwot")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))

  non_batch <- add_umap(embedding, n_neighbors = 10L, batch = FALSE)
  expect_identical(add_umap(embedding, n_neighbors = 10L, batch = FALSE), non_batch)
  expect_false(identical(add_umap(embedding, n_neighbors = 10L, batch = TRUE), non_batch))
})

test_that("add_umap.MarchRProject passes batch through to the stored model record", {
  skip_if_not_installed("uwot")
  proj <- create_embedding_test_project()
  proj <- add_umap(proj, embedding_name = "test_pca", n_neighbors = 10L, batch = FALSE)
  expect_false(proj$embeddings$UMAP$params$batch)
})

test_that("add_umap.default accepts umap_params overrides", {
  skip_if_not_installed("uwot")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))

  umap_coords <- add_umap(
    embedding,
    seed = 1L,
    umap_params = list(n_neighbors = 15, min_dist = 0.1)
  )

  expect_true(is.matrix(umap_coords))
  expect_equal(nrow(umap_coords), 40)
})

test_that("add_umap.default returns a transform model when requested", {
  skip_if_not_installed("uwot")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))

  result <- add_umap(
    embedding,
    n_neighbors = 10L,
    seed = 1L,
    return_model = TRUE
  )

  expect_named(result, c("coordinates", "model", "params"))
  expect_equal(dim(result$coordinates), c(40L, 2L))
  expect_true(is.list(result$model))
  expect_false(is.null(result$model$nn_index))
  uwot::unload_uwot(result$model)
})

########################################################################
# add_umap.MarchRDataset tests
########################################################################

test_that("add_umap.MarchRDataset stores in cell_metadata by default", {
  skip_if_not_installed("uwot")
  proj <- create_embedding_test_project()

  dataset <- proj$datasets[["dataset1"]]
  dataset <- add_umap(
    dataset,
    embedding_name = "test_pca",
    output_assay_name = "UMAP",
    seed = 1L
  )

  # Should be in cell_metadata, not in matrices
  expect_true("UMAP_1" %in% colnames(dataset$cell_metadata))
  expect_true("UMAP_2" %in% colnames(dataset$cell_metadata))
  expect_false("UMAP" %in% names(dataset$matrices))
  expect_equal(nrow(dataset$cell_metadata), 24)
})

test_that("add_umap.MarchRDataset stores as matrix when store_as_matrix = TRUE", {
  skip_if_not_installed("uwot")
  proj <- create_embedding_test_project()

  dataset <- proj$datasets[["dataset1"]]
  dataset <- add_umap(
    dataset,
    embedding_name = "test_pca",
    output_assay_name = "UMAP",
    store_as_matrix = TRUE,
    seed = 1L
  )

  # Should be in both cell_metadata and matrices
  expect_true("UMAP_1" %in% colnames(dataset$cell_metadata))
  expect_true("UMAP_2" %in% colnames(dataset$cell_metadata))
  expect_true("UMAP" %in% names(dataset$matrices))
  umap_mat <- dataset$matrices[["UMAP"]]
  expect_equal(nrow(umap_mat), 2)
  expect_equal(ncol(umap_mat), 24)
})

test_that("add_umap.MarchRDataset respects overwrite = FALSE for metadata", {
  skip_if_not_installed("uwot")
  proj <- create_embedding_test_project()

  dataset <- proj$datasets[["dataset1"]]
  dataset <- add_umap(
    dataset,
    embedding_name = "test_pca",
    output_assay_name = "UMAP",
    seed = 1L
  )

  expect_error(
    add_umap(dataset, embedding_name = "test_pca", output_assay_name = "UMAP"),
    "already exists"
  )
})

test_that("add_umap.MarchRDataset respects overwrite = FALSE for matrix", {
  skip_if_not_installed("uwot")
  proj <- create_embedding_test_project()

  dataset <- proj$datasets[["dataset1"]]
  dataset <- add_umap(
    dataset,
    embedding_name = "test_pca",
    output_assay_name = "UMAP",
    store_as_matrix = TRUE,
    seed = 1L
  )

  expect_error(
    add_umap(
      dataset,
      embedding_name = "test_pca",
      output_assay_name = "UMAP",
      store_as_matrix = TRUE
    ),
    "already exists"
  )
})

########################################################################
# add_umap.MarchRProject tests
########################################################################

test_that("add_umap.MarchRProject stores in cell_metadata by default", {
  skip_if_not_installed("uwot")
  proj <- create_embedding_test_project()

  proj <- add_umap(
    proj,
    embedding_name = "test_pca",
    output_assay_name = "UMAP",
    seed = 1L
  )

  # Check both datasets got UMAP in cell_metadata
  meta1 <- proj$datasets[["dataset1"]]$cell_metadata
  meta2 <- proj$datasets[["dataset2"]]$cell_metadata
  expect_true("UMAP_1" %in% colnames(meta1))
  expect_true("UMAP_2" %in% colnames(meta1))
  expect_true("UMAP_1" %in% colnames(meta2))
  expect_true("UMAP_2" %in% colnames(meta2))

  # Should NOT be in matrices by default
  expect_false("UMAP" %in% names(proj$datasets[["dataset1"]]$matrices))
  expect_false("UMAP" %in% names(proj$datasets[["dataset2"]]$matrices))

  # Coordinates are cell-aligned metadata; the joint transform belongs to the
  # project-level registry and records its exact cell-feature alignment.
  expect_s3_class(proj$embeddings$UMAP, "MarchREmbedding")
  expect_true(file.exists(proj$embeddings$UMAP$model_path))
  expect_equal(proj$embeddings$UMAP$dataset_names, c("dataset1", "dataset2"))
  expect_equal(proj$embeddings$UMAP$feature_names, paste0("dim_", 1:5))
  expect_equal(length(proj$embeddings$UMAP$cell_names), 48L)
})

test_that("add_umap.MarchRProject can skip transform-model persistence", {
  skip_if_not_installed("uwot")
  proj <- create_embedding_test_project()

  proj <- add_umap(
    proj,
    embedding_name = "test_pca",
    output_assay_name = "UMAP_no_model",
    return_model = FALSE,
    seed = 1L
  )

  expect_true(
    "UMAP_no_model_1" %in%
      colnames(proj$datasets[["dataset1"]]$cell_metadata)
  )
  expect_false("UMAP_no_model" %in% names(proj$embeddings))
})

test_that("project UMAP model survives save, relocation, and load", {
  skip_if_not_installed("uwot")
  proj <- create_embedding_test_project()
  proj <- add_umap(
    proj, embedding_name = "test_pca", output_assay_name = "UMAP",
    n_neighbors = 10L, seed = 1L
  )

  save_dir <- tempfile("marchr-saved-embedding-")
  save_project(proj, path = save_dir)
  shell <- readRDS(file.path(save_dir, "project.rds"))
  expect_equal(
    shell$embeddings$UMAP$model_path,
    file.path("embeddings", "UMAP", "uwot-model.tar")
  )

  moved_dir <- paste0(save_dir, "-moved")
  expect_true(file.rename(save_dir, moved_dir))
  loaded <- load_project(moved_dir)
  expect_true(file.exists(loaded$embeddings$UMAP$model_path))

  model <- uwot::load_uwot(loaded$embeddings$UMAP$model_path)
  on.exit(uwot::unload_uwot(model), add = TRUE)
  input <- .project_embedding_matrix(
    loaded, "test_pca", loaded$embeddings$UMAP$dataset_names,
    loaded$embeddings$UMAP$feature_names
  )
  transformed <- uwot::umap_transform(
    input[1:3, , drop = FALSE], model, n_threads = 1L, verbose = FALSE
  )
  expect_equal(dim(transformed), c(3L, 2L))
})

test_that("add_umap.MarchRProject names metadata columns by output_assay_name", {
  skip_if_not_installed("uwot")
  proj <- create_embedding_test_project()

  proj <- add_umap(proj, embedding_name = "test_pca",
                   output_assay_name = "UMAP_ATAC", seed = 1L)
  meta1 <- proj$datasets[["dataset1"]]$cell_metadata
  expect_true(all(c("UMAP_ATAC_1", "UMAP_ATAC_2") %in% colnames(meta1)))
  expect_false(any(c("UMAP_1", "UMAP_2") %in% colnames(meta1)))

  # A second embedding under a different name coexists without collision
  proj <- add_umap(proj, embedding_name = "test_pca",
                   output_assay_name = "UMAP_RNA", seed = 1L)
  meta1 <- proj$datasets[["dataset1"]]$cell_metadata
  expect_true(all(c("UMAP_ATAC_1", "UMAP_ATAC_2",
                    "UMAP_RNA_1", "UMAP_RNA_2") %in% colnames(meta1)))
})

test_that("add_umap.MarchRProject stores as matrix when store_as_matrix = TRUE", {
  skip_if_not_installed("uwot")
  proj <- create_embedding_test_project()

  proj <- add_umap(
    proj,
    embedding_name = "test_pca",
    output_assay_name = "UMAP",
    store_as_matrix = TRUE,
    seed = 1L
  )

  # Check both datasets got UMAP in cell_metadata AND matrices
  expect_true("UMAP_1" %in% colnames(proj$datasets[["dataset1"]]$cell_metadata))
  expect_true("UMAP" %in% names(proj$datasets[["dataset1"]]$matrices))
  expect_true("UMAP" %in% names(proj$datasets[["dataset2"]]$matrices))

  umap1 <- proj$datasets[["dataset1"]]$matrices[["UMAP"]]
  umap2 <- proj$datasets[["dataset2"]]$matrices[["UMAP"]]
  expect_equal(nrow(umap1), 2)
  expect_equal(nrow(umap2), 2)
  expect_equal(ncol(umap1), 24)
  expect_equal(ncol(umap2), 24)
})

test_that("add_umap.MarchRProject auto-selects single dim reduction", {
  skip_if_not_installed("uwot")
  proj <- create_embedding_test_project()

  proj <- add_umap(proj, output_assay_name = "UMAP", seed = 1L)

  expect_true("UMAP_1" %in% colnames(proj$datasets[["dataset1"]]$cell_metadata))
})

test_that("add_umap.MarchRProject respects overwrite", {
  skip_if_not_installed("uwot")
  proj <- create_embedding_test_project()

  proj <- add_umap(proj, embedding_name = "test_pca", output_assay_name = "UMAP", seed = 1L)

  expect_error(
    add_umap(proj, embedding_name = "test_pca", output_assay_name = "UMAP"),
    "already exists"
  )

  proj <- expect_no_error(add_umap(
    proj,
    embedding_name = "test_pca",
    output_assay_name = "UMAP",
    seed = 1L,
    overwrite = TRUE
  ))
})

test_that("add_umap.MarchRProject works with single dataset", {
  skip_if_not_installed("uwot")
  proj <- create_embedding_test_project(ncol2 = 0)

  proj <- add_umap(
    proj,
    embedding_name = "test_pca",
    output_assay_name = "UMAP",
    seed = 1L
  )

  expect_true("UMAP_1" %in% colnames(proj$datasets[["dataset1"]]$cell_metadata))
})

test_that("add_umap.MarchRProject errors on nonexistent embedding", {
  skip_if_not_installed("uwot")
  proj <- create_embedding_test_project()

  expect_error(
    add_umap(proj, embedding_name = "nonexistent"),
    "not found"
  )
})

########################################################################
# add_tsne.default tests
########################################################################

test_that("add_tsne.default works on a dense matrix", {
  skip_if_not_installed("Rtsne")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))

  tsne_coords <- add_tsne(embedding, seed = 1L)

  expect_true(is.matrix(tsne_coords))
  expect_equal(nrow(tsne_coords), 40)
  expect_equal(ncol(tsne_coords), 2)
  expect_equal(rownames(tsne_coords), rownames(embedding))
  expect_equal(colnames(tsne_coords), c("TSNE_1", "TSNE_2"))
})

test_that("add_tsne.default errors without rownames", {
  skip_if_not_installed("Rtsne")
  embedding <- matrix(rnorm(50), nrow = 10, ncol = 5)
  expect_error(add_tsne(embedding), "rownames")
})

test_that("add_tsne.default errors with fewer than 2 cells", {
  skip_if_not_installed("Rtsne")
  embedding <- matrix(rnorm(5), nrow = 1, ncol = 5)
  rownames(embedding) <- "cell_1"
  expect_error(add_tsne(embedding), "at least 2 cells")
})

test_that("add_tsne.default auto-adjusts perplexity", {
  skip_if_not_installed("Rtsne")
  set.seed(42)
  # 10 cells, perplexity must be < 10/3 ~ 3
  embedding <- matrix(rnorm(50), nrow = 10, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(10))

  # Default perplexity=50 should be auto-reduced
  tsne_coords <- add_tsne(embedding, seed = 1L)

  expect_true(is.matrix(tsne_coords))
  expect_equal(nrow(tsne_coords), 10)
})

test_that("add_tsne.default works with dgCMatrix input", {
  skip_if_not_installed("Rtsne")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))
  embedding_sparse <- as(embedding, "dgCMatrix")

  tsne_coords <- add_tsne(embedding_sparse, seed = 1L)

  expect_true(is.matrix(tsne_coords))
  expect_equal(nrow(tsne_coords), 40)
})

test_that("add_tsne.default works with IterableMatrix input", {
  skip_if_not_installed("Rtsne")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))
  colnames(embedding) <- paste0("dim_", seq_len(5))
  embedding_iterable <- t(embedding) %>% as("dgCMatrix") %>% as("IterableMatrix")

  tsne_coords <- add_tsne(embedding_iterable, seed = 1L)

  expect_true(is.matrix(tsne_coords))
  expect_equal(nrow(tsne_coords), 40)
})

test_that("add_tsne.default is reproducible with same seed", {
  skip_if_not_installed("Rtsne")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))

  tsne1 <- add_tsne(embedding, seed = 123L)
  tsne2 <- add_tsne(embedding, seed = 123L)
  expect_equal(tsne1, tsne2)
})

test_that("add_tsne.default accepts tsne_params overrides", {
  skip_if_not_installed("Rtsne")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))

  tsne_coords <- add_tsne(
    embedding,
    seed = 1L,
    tsne_params = list(perplexity = 10, max_iter = 500)
  )

  expect_true(is.matrix(tsne_coords))
  expect_equal(nrow(tsne_coords), 40)
})

########################################################################
# add_tsne.MarchRDataset tests
########################################################################

test_that("add_tsne.MarchRDataset stores in cell_metadata by default", {
  skip_if_not_installed("Rtsne")
  proj <- create_embedding_test_project()

  dataset <- proj$datasets[["dataset1"]]
  dataset <- add_tsne(
    dataset,
    embedding_name = "test_pca",
    output_assay_name = "TSNE",
    seed = 1L
  )

  # Should be in cell_metadata, not in matrices
  expect_true("TSNE_1" %in% colnames(dataset$cell_metadata))
  expect_true("TSNE_2" %in% colnames(dataset$cell_metadata))
  expect_false("TSNE" %in% names(dataset$matrices))
  expect_equal(nrow(dataset$cell_metadata), 24)
})

test_that("add_tsne.MarchRDataset stores as matrix when store_as_matrix = TRUE", {
  skip_if_not_installed("Rtsne")
  proj <- create_embedding_test_project()

  dataset <- proj$datasets[["dataset1"]]
  dataset <- add_tsne(
    dataset,
    embedding_name = "test_pca",
    output_assay_name = "TSNE",
    store_as_matrix = TRUE,
    seed = 1L
  )

  # Should be in both cell_metadata and matrices
  expect_true("TSNE_1" %in% colnames(dataset$cell_metadata))
  expect_true("TSNE_2" %in% colnames(dataset$cell_metadata))
  expect_true("TSNE" %in% names(dataset$matrices))
  tsne_mat <- dataset$matrices[["TSNE"]]
  expect_equal(nrow(tsne_mat), 2)
  expect_equal(ncol(tsne_mat), 24)
})

test_that("add_tsne.MarchRDataset respects overwrite = FALSE for metadata", {
  skip_if_not_installed("Rtsne")
  proj <- create_embedding_test_project()

  dataset <- proj$datasets[["dataset1"]]
  dataset <- add_tsne(
    dataset,
    embedding_name = "test_pca",
    output_assay_name = "TSNE",
    seed = 1L
  )

  expect_error(
    add_tsne(dataset, embedding_name = "test_pca", output_assay_name = "TSNE"),
    "already exists"
  )
})

test_that("add_tsne.MarchRDataset respects overwrite = FALSE for matrix", {
  skip_if_not_installed("Rtsne")
  proj <- create_embedding_test_project()

  dataset <- proj$datasets[["dataset1"]]
  dataset <- add_tsne(
    dataset,
    embedding_name = "test_pca",
    output_assay_name = "TSNE",
    store_as_matrix = TRUE,
    seed = 1L
  )

  expect_error(
    add_tsne(
      dataset,
      embedding_name = "test_pca",
      output_assay_name = "TSNE",
      store_as_matrix = TRUE
    ),
    "already exists"
  )
})

########################################################################
# add_tsne.MarchRProject tests
########################################################################

test_that("add_tsne.MarchRProject stores in cell_metadata by default", {
  skip_if_not_installed("Rtsne")
  proj <- create_embedding_test_project()

  proj <- add_tsne(
    proj,
    embedding_name = "test_pca",
    output_assay_name = "TSNE",
    seed = 1L
  )

  # Check both datasets got t-SNE in cell_metadata
  meta1 <- proj$datasets[["dataset1"]]$cell_metadata
  meta2 <- proj$datasets[["dataset2"]]$cell_metadata
  expect_true("TSNE_1" %in% colnames(meta1))
  expect_true("TSNE_2" %in% colnames(meta1))
  expect_true("TSNE_1" %in% colnames(meta2))
  expect_true("TSNE_2" %in% colnames(meta2))

  # Should NOT be in matrices by default
  expect_false("TSNE" %in% names(proj$datasets[["dataset1"]]$matrices))
  expect_false("TSNE" %in% names(proj$datasets[["dataset2"]]$matrices))
})

test_that("add_tsne.MarchRProject names metadata columns by output_assay_name", {
  skip_if_not_installed("Rtsne")
  proj <- create_embedding_test_project()

  proj <- add_tsne(proj, embedding_name = "test_pca",
                   output_assay_name = "TSNE_ATAC", seed = 1L)
  meta1 <- proj$datasets[["dataset1"]]$cell_metadata
  expect_true(all(c("TSNE_ATAC_1", "TSNE_ATAC_2") %in% colnames(meta1)))
  expect_false(any(c("TSNE_1", "TSNE_2") %in% colnames(meta1)))

  # A second embedding under a different name coexists without collision
  proj <- add_tsne(proj, embedding_name = "test_pca",
                   output_assay_name = "TSNE_RNA", seed = 1L)
  meta1 <- proj$datasets[["dataset1"]]$cell_metadata
  expect_true(all(c("TSNE_ATAC_1", "TSNE_ATAC_2",
                    "TSNE_RNA_1", "TSNE_RNA_2") %in% colnames(meta1)))
})

test_that("add_tsne.MarchRProject stores as matrix when store_as_matrix = TRUE", {
  skip_if_not_installed("Rtsne")
  proj <- create_embedding_test_project()

  proj <- add_tsne(
    proj,
    embedding_name = "test_pca",
    output_assay_name = "TSNE",
    store_as_matrix = TRUE,
    seed = 1L
  )

  # Check both datasets got t-SNE in cell_metadata AND matrices
  expect_true("TSNE_1" %in% colnames(proj$datasets[["dataset1"]]$cell_metadata))
  expect_true("TSNE" %in% names(proj$datasets[["dataset1"]]$matrices))
  expect_true("TSNE" %in% names(proj$datasets[["dataset2"]]$matrices))

  tsne1 <- proj$datasets[["dataset1"]]$matrices[["TSNE"]]
  tsne2 <- proj$datasets[["dataset2"]]$matrices[["TSNE"]]
  expect_equal(nrow(tsne1), 2)
  expect_equal(nrow(tsne2), 2)
  expect_equal(ncol(tsne1), 24)
  expect_equal(ncol(tsne2), 24)
})

test_that("add_tsne.MarchRProject auto-selects single dim reduction", {
  skip_if_not_installed("Rtsne")
  proj <- create_embedding_test_project()

  proj <- add_tsne(proj, output_assay_name = "TSNE", seed = 1L)

  expect_true("TSNE_1" %in% colnames(proj$datasets[["dataset1"]]$cell_metadata))
})

test_that("add_tsne.MarchRProject respects overwrite", {
  skip_if_not_installed("Rtsne")
  proj <- create_embedding_test_project()

  proj <- add_tsne(proj, embedding_name = "test_pca", output_assay_name = "TSNE", seed = 1L)

  expect_error(
    add_tsne(proj, embedding_name = "test_pca", output_assay_name = "TSNE"),
    "already exists"
  )

  proj <- expect_no_error(add_tsne(
    proj,
    embedding_name = "test_pca",
    output_assay_name = "TSNE",
    seed = 1L,
    overwrite = TRUE
  ))
})

test_that("add_tsne.MarchRProject works with single dataset", {
  skip_if_not_installed("Rtsne")
  proj <- create_embedding_test_project(ncol2 = 0)

  proj <- add_tsne(
    proj,
    embedding_name = "test_pca",
    output_assay_name = "TSNE",
    seed = 1L
  )

  expect_true("TSNE_1" %in% colnames(proj$datasets[["dataset1"]]$cell_metadata))
})

test_that("add_tsne.MarchRProject errors on nonexistent embedding", {
  skip_if_not_installed("Rtsne")
  proj <- create_embedding_test_project()

  expect_error(
    add_tsne(proj, embedding_name = "nonexistent"),
    "not found"
  )
})

########################################################################
# Verbose logging tests
########################################################################

test_that("add_umap.default reports its fit and result", {
  skip_if_not_installed("uwot")
  withr::local_options(rlib_message_verbosity = "verbose")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))

  lines <- .strip_log(capture_messages(
    add_umap(embedding, n_neighbors = 15L, threads = 1L, verbose = TRUE)
  ))
  expect_identical(lines, c(
    "UMAP: 40 cells, 5 dims, 1 thread",
    "Fit 2D UMAP (15 neighbors, min_dist 0.4, cosine) [Xs]",
    "UMAP finished [Xs]: 40 x 2 embedding"
  ))
  expect_no_message(add_umap(embedding, n_neighbors = 15L, threads = 1L, verbose = FALSE))

  res <- NULL
  lines <- .strip_log(capture_messages(res <- add_umap(
    embedding, n_neighbors = 10L, metric = list(euclidean = 1:2, cosine = 3:5), threads = 1L,
    return_model = TRUE, verbose = TRUE
  )))
  uwot::unload_uwot(res$model)
  expect_length(lines, 3)
  expect_identical(lines[2], "Fit 2D UMAP (10 neighbors, min_dist 0.4, euclidean+cosine) [Xs]")
  expect_identical(lines[3], "UMAP finished [Xs]: 40 x 2 embedding")

  small <- embedding[1:10, ]
  lines <- .strip_log(capture_messages(
    add_umap(small, n_neighbors = 30L, threads = 1L, verbose = TRUE)
  ))
  expect_identical(lines, c(
    "UMAP: 10 cells, 5 dims, 1 thread",
    "Reduced n_neighbors from 30 to 9 (10 cells)",
    "Fit 2D UMAP (9 neighbors, min_dist 0.4, cosine) [Xs]",
    "UMAP finished [Xs]: 10 x 2 embedding"
  ))
})

test_that("add_umap.MarchRDataset reports one block with what it added", {
  skip_if_not_installed("uwot")
  withr::local_options(rlib_message_verbosity = "verbose")
  dataset <- create_embedding_test_project()$datasets[["dataset1"]]

  lines <- .strip_log(capture_messages(add_umap(
    dataset, embedding_name = "test_pca", n_neighbors = 10L, n_components = 1L, store_as_matrix = TRUE,
    threads = 1L, verbose = TRUE
  )))
  expect_identical(lines, c(
    "UMAP: 24 cells on 'test_pca' (5 dims), 1 thread",
    "Fit 1D UMAP (10 neighbors, min_dist 0.4, cosine) [Xs]",
    "UMAP finished [Xs]: added cell metadata column 'UMAP_1', assay 'UMAP'"
  ))
  expect_no_message(add_umap(
    dataset, embedding_name = "test_pca", n_neighbors = 10L, n_components = 1L, store_as_matrix = TRUE,
    threads = 1L, verbose = FALSE
  ))
})

test_that("add_umap.MarchRProject reports one block with what it added", {
  skip_if_not_installed("uwot")
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_embedding_test_project()

  lines <- .strip_log(capture_messages(
    add_umap(proj, embedding_name = "test_pca", return_model = FALSE, verbose = TRUE)
  ))
  expect_length(lines, 3)
  expect_match(lines[1], "^UMAP: [0-9,]+ cells on 'test_pca' \\([0-9]+ dims?\\), [0-9]+ threads?$")
  expect_identical(lines[2], "Fit 2D UMAP (40 neighbors, min_dist 0.4, cosine) [Xs]")
  expect_match(lines[3], "^UMAP finished \\[Xs\\]: added cell metadata columns 'UMAP_1', 'UMAP_2'$")

  lines <- .strip_log(capture_messages(add_umap(proj, embedding_name = "test_pca", verbose = TRUE)))
  expect_length(lines, 4)
  expect_identical(lines[2:3], c(
    "Fit 2D UMAP (40 neighbors, min_dist 0.4, cosine) [Xs]",
    "Saved UMAP model [Xs]"
  ))
  expect_identical(
    lines[4],
    "UMAP finished [Xs]: added cell metadata columns 'UMAP_1', 'UMAP_2', embedding model 'UMAP'"
  )
  expect_no_message(add_umap(proj, embedding_name = "test_pca", verbose = FALSE))
})

test_that("add_tsne.default reports its fit and result", {
  skip_if_not_installed("Rtsne")
  withr::local_options(rlib_message_verbosity = "verbose")
  set.seed(42)
  embedding <- matrix(rnorm(200), nrow = 40, ncol = 5)
  rownames(embedding) <- paste0("cell_", seq_len(40))

  expect_output(lines <- .strip_log(capture_messages(
    add_tsne(embedding, perplexity = 10, threads = 1L, verbose = TRUE)
  )), NA)
  expect_identical(lines, c(
    "t-SNE: 40 cells, 5 dims, 1 thread",
    "Fit 2D t-SNE (perplexity 10) [Xs]",
    "t-SNE finished [Xs]: 40 x 2 embedding"
  ))
  expect_no_message(add_tsne(embedding, perplexity = 10, threads = 1L, verbose = FALSE))

  small <- embedding[1:10, ]
  expect_output(lines <- .strip_log(capture_messages(
    add_tsne(small, perplexity = 30, threads = 1L, verbose = TRUE)
  )), NA)
  expect_identical(lines, c(
    "t-SNE: 10 cells, 5 dims, 1 thread",
    "Reduced perplexity from 30 to 3 (10 cells)",
    "Fit 2D t-SNE (perplexity 3) [Xs]",
    "t-SNE finished [Xs]: 10 x 2 embedding"
  ))
  expect_no_message(add_tsne(small, perplexity = 30, threads = 1L, verbose = FALSE))
})

test_that("add_tsne.MarchRDataset reports one block with what it added", {
  skip_if_not_installed("Rtsne")
  withr::local_options(rlib_message_verbosity = "verbose")
  dataset <- create_embedding_test_project()$datasets[["dataset1"]]

  expect_output(lines <- .strip_log(capture_messages(add_tsne(
    dataset, embedding_name = "test_pca", perplexity = 5, threads = 1L, verbose = TRUE
  ))), NA)
  expect_identical(lines, c(
    "t-SNE: 24 cells on 'test_pca' (5 dims), 1 thread",
    "Fit 2D t-SNE (perplexity 5) [Xs]",
    "t-SNE finished [Xs]: added cell metadata columns 'TSNE_1', 'TSNE_2'"
  ))
  expect_no_message(add_tsne(
    dataset, embedding_name = "test_pca", perplexity = 5, threads = 1L, verbose = FALSE
  ))
})

test_that("add_tsne.MarchRProject reports one block with what it added", {
  skip_if_not_installed("Rtsne")
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_embedding_test_project()

  expect_output(lines <- .strip_log(capture_messages(
    add_tsne(proj, embedding_name = "test_pca", perplexity = 10, verbose = TRUE)
  )), NA)
  expect_length(lines, 3)
  expect_match(lines[1], "^t-SNE: [0-9,]+ cells on 'test_pca' \\([0-9]+ dims?\\), [0-9]+ threads?$")
  expect_identical(lines[2], "Fit 2D t-SNE (perplexity 10) [Xs]")
  expect_match(lines[3], "^t-SNE finished \\[Xs\\]: added cell metadata columns 'TSNE_1', 'TSNE_2'$")
  expect_no_message(add_tsne(proj, embedding_name = "test_pca", perplexity = 10, verbose = FALSE))
})
