test_that("Adding matrices to a project works", {
  mat_1 <- create_small_matrix(5, 5, 'range', 'rna')
  mat_2 <- create_small_matrix(6, 5, 'range', 'peak')
  proj <- test_project_with_genome
  expect_true(length(proj$datasets) == 0)
  # Check if we can add without a dataset, causing a new dataset to be created
  proj <- add_matrix(
    proj,
    mat_1,
    mat_name = "RNA",
    matrix_qc = NULL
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
    matrix_qc = NULL
  )
  dset_auto_named <- proj$datasets[[names(proj$datasets)[[1]]]]
  expect_equal(dset_auto_named$matrices[['PEAKS']], mat_2)
})
