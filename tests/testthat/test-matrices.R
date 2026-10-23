test_that("Adding matrices to a project works", {
  mat_1 <- create_small_matrix(5, 5, 'range', 'rna')
  mat_2 <- create_small_matrix(6, 5, 'range', 'peak')
  proj <- demo_project
  expect_true(length(proj$datasets) == 0)
  # Check if we can add without a dataset, causing a new dataset to be created
  proj <- add_matrix(
    proj,
    mat_1,
    mat_name = "RNA",
    prefix_cells = FALSE
  )
  expect_true(length(proj$datasets) == 1)
  # Check if the matrix is inside dataset
  dset_auto_named <- proj$datasets[[names(proj$datasets)[[1]]]]
  expect_equal(dset_auto_named$matrices[['RNA']], mat_1)
  # Check whether we can auto add a second matrix without naming a dataset
  proj <- add_matrix(
    proj,
    mat_2,
    mat_name = "PEAKS",
    prefix_cells = FALSE
  )
  dset_auto_named <- proj$datasets[[names(proj$datasets)[[1]]]]
  expect_equal(dset_auto_named$matrices[['PEAKS']], mat_2)
})


test_that("get_matrix works with MarchRDataset", {
  # Create test dataset with single matrix
  dataset <- create_test_dataset(
    rna_features = 10,
    atac_features = 12,
    cells = 8,
    cell_prefix = "cell",
    rna_val_method = "pois",
    atac_val_method = "pois"
  )

  # Test explicit assay name
  rna_matrix <- get_matrix(dataset, assay_name = "RNA")
  expect_s4_class(rna_matrix, "IterableMatrix")
  expect_equal(nrow(rna_matrix), 10)
  expect_equal(ncol(rna_matrix), 8)
  expect_identical(rna_matrix, dataset[["RNA", ]])

  # Test ATAC matrix
  atac_matrix <- get_matrix(dataset, assay_name = "ATAC")
  expect_s4_class(atac_matrix, "IterableMatrix")
  expect_equal(nrow(atac_matrix), 12)
  expect_equal(ncol(atac_matrix), 8)
  expect_identical(atac_matrix, dataset[["ATAC", ]])
})

test_that("get_matrix smart selection works with MarchRDataset", {
  # Create dataset with single matrix
  dataset <- MarchRDataset()
  demo_mat <- BPCells::get_demo_mat()
  dataset <- add_matrix(dataset, demo_mat, mat_name = "RNA")

  # Smart selection should work when only one matrix
  smart_matrix <- get_matrix(dataset)
  explicit_matrix <- get_matrix(dataset, assay_name = "RNA")

  expect_identical(smart_matrix, explicit_matrix)
  expect_identical(smart_matrix, demo_mat)
})

test_that("get_matrix fails with multiple matrices and no assay_name", {
  # Create dataset with multiple matrices
  dataset <- create_test_dataset(
    rna_features = 5,
    atac_features = 6,
    cells = 5
  )

  # Should fail when multiple matrices exist and no assay_name specified
  expect_error(
    get_matrix(dataset),
    "Multiple assays found.*Please specify.*assay_name"
  )
})

test_that("get_matrix works with MarchRProject", {
  # Create test project with single dataset
  proj <- MarchRProject()
  demo_mat <- BPCells::get_demo_mat()
  proj <- add_matrix(
    proj,
    demo_mat,
    dataset_name = "test_dataset",
    mat_name = "RNA",
    prefix_cells = FALSE
  )

  # Test explicit parameters
  matrix <- get_matrix(proj, dataset_name = "test_dataset", assay_name = "RNA")
  expect_s4_class(matrix, "IterableMatrix")
  expect_identical(matrix, demo_mat)
  expect_identical(matrix, proj[["RNA", "test_dataset"]])
})


test_that("get_matrix fails with multiple datasets and no dataset_name", {
  # Create project with multiple datasets
  proj <- MarchRProject()
  demo_mat <- BPCells::get_demo_mat()
  proj <- add_matrix(
    proj,
    demo_mat,
    dataset_name = "dataset1",
    mat_name = "RNA"
  )
  proj <- add_matrix(
    proj,
    demo_mat,
    dataset_name = "dataset2",
    mat_name = "RNA"
  )

  # Should fail when multiple datasets exist and no dataset_name specified
  expect_error(
    get_matrix(proj, assay_name = "RNA"),
    "Multiple datasets found.*Please specify.*dataset_name"
  )

  # Should also fail with no parameters at all
  expect_error(
    get_matrix(proj),
    "Multiple datasets found.*Please specify.*dataset_name"
  )
})

test_that("get_matrix fails with multiple assays and no assay_name", {
  # Create project with single dataset but multiple matrices
  proj <- MarchRProject()
  demo_mat <- BPCells::get_demo_mat()
  proj <- add_matrix(
    proj,
    demo_mat,
    dataset_name = "test_dataset",
    mat_name = "RNA"
  )
  proj <- add_matrix(
    proj,
    demo_mat,
    dataset_name = "test_dataset",
    mat_name = "ATAC"
  )

  # Should fail when multiple assays exist and no assay_name specified
  expect_error(
    get_matrix(proj, dataset_name = "test_dataset"),
    "Multiple assays found.*Please specify.*assay_name"
  )
})

test_that("get_matrix works with multiple datasets when dataset_name specified", {
  # Create project with multiple datasets
  proj <- MarchRProject()
  demo_mat1 <- BPCells::get_demo_mat()
  demo_mat2 <- create_small_matrix(nrow = 100, ncol = 50, val_method = "pois")

  proj <- add_matrix(
    proj,
    demo_mat1,
    dataset_name = "dataset1",
    mat_name = "RNA",
    prefix_cells = FALSE
  )
  proj <- add_matrix(
    proj,
    demo_mat2,
    dataset_name = "dataset2",
    mat_name = "RNA",
    prefix_cells = FALSE
  )

  # Should get correct matrix for each dataset
  matrix1 <- get_matrix(proj, dataset_name = "dataset1", assay_name = "RNA")
  matrix2 <- get_matrix(proj, dataset_name = "dataset2", assay_name = "RNA")

  expect_identical(matrix1, demo_mat1)
  expect_identical(matrix2, demo_mat2)
  expect_false(identical(matrix1, matrix2))
})

test_that("get_matrix works with multiple assays when assay_name specified", {
  # Create dataset with multiple matrices
  dataset <- create_test_dataset(
    rna_features = 15,
    atac_features = 20,
    cells = 10
  )

  # Should get correct matrix for each assay
  rna_matrix <- get_matrix(dataset, assay_name = "RNA")
  atac_matrix <- get_matrix(dataset, assay_name = "ATAC")

  expect_equal(nrow(rna_matrix), 15)
  expect_equal(nrow(atac_matrix), 20)
  expect_equal(ncol(rna_matrix), 10)
  expect_equal(ncol(atac_matrix), 10)
  expect_false(identical(rna_matrix, atac_matrix))
})

test_that("get_matrix handles non-existent assay names", {
  # Create simple dataset
  dataset <- create_test_dataset(cells = 5)

  # Should fail with non-existent assay name
  expect_error(
    get_matrix(dataset, assay_name = "nonexistent"),
    "Assay nonexistent not found"
  )
})


test_that("get_matrix preserves matrix properties", {
  # Create test matrix with specific properties
  test_mat <- create_small_matrix(
    nrow = 20,
    ncol = 15,
    val_method = "norm",
    row_name_prefix = "gene",
    col_name_prefix = "cell"
  )

  # Add to dataset
  dataset <- MarchRDataset()
  dataset <- add_matrix(dataset, test_mat, mat_name = "test_matrix")

  # Retrieve and check properties are preserved
  retrieved_mat <- get_matrix(dataset, assay_name = "test_matrix")

  expect_identical(retrieved_mat, test_mat)
  expect_equal(rownames(retrieved_mat), rownames(test_mat))
  expect_equal(colnames(retrieved_mat), colnames(test_mat))
  expect_equal(dim(retrieved_mat), dim(test_mat))
})


test_that("get_matrix parameter validation", {
  # Create test dataset
  dataset <- create_test_dataset(cells = 5)

  # Test invalid parameter types
  expect_error(
    get_matrix(dataset, assay_name = 123),
    "values must be one of: character"
  )

  expect_error(
    get_matrix(dataset, assay_name = c("RNA", "ATAC")),
    "Can only select one assay at a time"
  )
})


test_that("zero_fill_matrix preserves the input matrix type", {
  mat <- convert_matrix_type(create_small_matrix(4, 3, 'range'), "uint32_t")

  filled_cols <- expect_no_warning(
    zero_fill_matrix(mat, all_cells = c(colnames(mat), "cell_4"))
  )
  expect_identical(matrix_type(filled_cols), "uint32_t")
  expect_true(all(as(filled_cols[, "cell_4", drop = FALSE], "dgCMatrix") == 0))
  expect_identical(rownames(filled_cols), rownames(mat))

  filled_rows <- expect_no_warning(
    zero_fill_matrix(mat, all_feats = c(rownames(mat), "feat_5"))
  )
  expect_identical(matrix_type(filled_rows), "uint32_t")
  expect_true(all(as(filled_rows["feat_5", , drop = FALSE], "dgCMatrix") == 0))
  expect_identical(colnames(filled_rows), colnames(mat))
})

test_that("add_matrix keeps one storage order per assay across datasets", {
  proj <- MarchRProject()
  proj <- add_matrix(proj, create_small_matrix(nrow = 4, ncol = 3), mat_name = "A", dataset_name = "d1")
  row_mat <- transpose_storage_order(create_small_matrix(nrow = 4, ncol = 3))

  expect_error(add_matrix(proj, row_mat, mat_name = "A", dataset_name = "d2"), "storage order")
  expect_no_error(add_matrix(proj, row_mat, mat_name = "B", dataset_name = "d2"))
})
