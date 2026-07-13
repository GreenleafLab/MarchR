# Copyright 2025 MarchR contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

test_that("Cell metadata can be added and retrieved", {
  proj <- create_test_project(cells = c(5, 11))
  # Add cell metadata
  cell_metadata_1 <- data.frame(
    condition = rep(c("control", "treatment"), length.out = 5),
    val = 1:5,
    stringsAsFactors = FALSE
  )
  rownames(cell_metadata_1) <- c(paste0("cell_1_", 1:5))
  # For second metadata.  Also leave out some cell names
  cell_metadata_2 <- data.frame(
    condition = rep(c("control", "treatment"), length.out = 10),
    val = 1:10,
    stringsAsFactors = FALSE
  )
  rownames(cell_metadata_2) <- paste0("cell_2_", 1:10)

  proj <- add_cell_metadata(proj, cell_metadata_1, dataset_name = 'dataset_1')

  # Check if the cell metadata is correctly added
  expect_true("cell_metadata" %in% names(select_dataset(proj, "dataset_1")))
  returned_metadata <- get_cell_metadata(
    proj,
    dataset_names = "dataset_1",
    add_dataset_column = FALSE
  )
  expect_equal(
    nrow(returned_metadata),
    5
  )
  expect_equal(
    colnames(cell_metadata_1),
    colnames(returned_metadata)
  )

  # For second cell metadata, check case of having two seperate metadata + having metadata that doesn't have all rows
  proj <- add_cell_metadata(proj, cell_metadata_2, dataset_name = "dataset_2")
  returned_metadata_2 <- get_cell_metadata(
    proj,
    dataset_names = "dataset_2",
    add_dataset_column = FALSE
  )
  expect_equal(
    nrow(returned_metadata_2),
    11
  )
  # Make sure we can do reordering operations without it breaking
  proj_reordered <- proj[c("ATAC", "RNA"), c("dataset_2", "dataset_1")]
  returned_metadata_swapped <- get_cell_metadata(
    proj,
    dataset_names = "dataset_2",
    add_dataset_column = FALSE
  )
  expect_equal(returned_metadata_swapped, returned_metadata_2)
})


test_that("Adding cell metadata to dataset works from ground up", {
  # Empty project
  proj <- MarchRProject()
  # Project with one matrix
  test_mat <- create_small_matrix()
  mat_cell_names <- colnames(test_mat)
  proj_with_matrix <- proj %>%
    add_matrix(test_mat, "test_matrix")

  # Create cell metadata
  cell_metadata <- data.frame(
    condition = sample(c("A", "B"), length(mat_cell_names), replace = TRUE),
    batch = sample(1:3, length(mat_cell_names), replace = TRUE)
  )
  rownames(cell_metadata) <- unlist(cell_names(proj_with_matrix), use.names = FALSE)
  # Try adding cell metadata to the empty project, expecting an error
  expect_error(
    proj %>% add_cell_metadata(cell_metadata)
  )
  # Try adding cell metadata to the project with one matrix
  res_proj_with_matrix <- proj_with_matrix %>% add_cell_metadata(cell_metadata)
  # Check that the cell metadata was added correctly
  res_cell_metadata <- get_cell_metadata(
    res_proj_with_matrix,
    add_dataset_column = FALSE
  )
  expect_equal(cell_metadata, res_cell_metadata)

  # Also check that we can't overwrite with overwrite flag off
  expect_error(
    res_proj_with_matrix %>% add_cell_metadata(cell_metadata, overwrite = FALSE)
  )
  # But it is possible with overwrite flag on
  expect_no_error(
    res_proj_with_matrix %>%
      add_cell_metadata(cell_metadata, overwrite = TRUE)
  )
})

test_that("add_cell_metadata_col works for MarchRDataset", {
  # Create test project with one dataset
  proj <- create_test_project(cells = c(5))
  dataset <- proj$datasets[["dataset_1"]]

  # Test adding a column with named values
  cell_ids <- cell_names(dataset)
  values_named <- c(1, 2, 3, 4, 5)
  names(values_named) <- cell_ids

  result_dataset <- add_cell_metadata_col(
    dataset,
    values_named,
    "test_col1"
  )

  # Check that metadata was added correctly
  expect_true(!is.null(result_dataset$cell_metadata))
  expect_true("test_col1" %in% colnames(result_dataset$cell_metadata))
  expect_equal(result_dataset$cell_metadata$test_col1, values_named)

  # Test adding a column with unnamed values (should match by order)
  values_unnamed <- c("A", "B", "C", "D", "E")
  result_dataset2 <- add_cell_metadata_col(
    result_dataset,
    values_unnamed,
    "test_col2"
  )

  expect_true("test_col2" %in% colnames(result_dataset2$cell_metadata))
  expect_equal(result_dataset2$cell_metadata$test_col2, values_unnamed)

  # Test error when column already exists and overwrite = FALSE
  expect_error(
    add_cell_metadata_col(result_dataset, values_named, "test_col1", overwrite = FALSE),
    "Metadata column already exists"
  )

  # Test overwriting existing column
  new_values <- c(10, 20, 30, 40, 50)
  names(new_values) <- cell_ids
  result_dataset3 <- add_cell_metadata_col(
    result_dataset,
    new_values,
    "test_col1",
    overwrite = TRUE
  )

  expect_equal(result_dataset3$cell_metadata$test_col1, new_values)

  # Test error when unnamed values length doesn't match cells
  expect_error(
    add_cell_metadata_col(dataset, c(1, 2, 3), "bad_col"),
    "Length of values must match number of cells"
  )

  # Test partial named values (should fill missing with NA)
  partial_values <- c(100, 200)
  names(partial_values) <- cell_ids[1:2]
  result_dataset4 <- add_cell_metadata_col(
    dataset,
    partial_values,
    "partial_col"
  )

  expected_values <- rep(NA, length(cell_ids))
  expected_values[1:2] <- c(100, 200)
  names(expected_values) <- cell_ids
  expect_equal(result_dataset4$cell_metadata$partial_col, expected_values)
})

test_that("add_cell_metadata_col works for MarchRProject with single dataset", {
  # Create test project
  proj <- create_test_project(cells = c(5, 7))

  # Get cell names for dataset_1
  cell_ids_1 <- cell_names(proj$datasets[["dataset_1"]])
  values_1 <- c(1, 2, 3, 4, 5)
  names(values_1) <- cell_ids_1

  # Test adding to specific dataset
  result_proj <- add_cell_metadata_col(
    proj,
    values_1,
    "test_col",
    dataset_name = "dataset_1"
  )

  # Check that metadata was added to correct dataset
  expect_true("test_col" %in% colnames(result_proj$datasets[["dataset_1"]]$cell_metadata))
  expect_equal(result_proj$datasets[["dataset_1"]]$cell_metadata$test_col, values_1)

  # Check that other dataset is unaffected
  expect_true(is.null(result_proj$datasets[["dataset_2"]]$cell_metadata))
})

test_that("add_cell_metadata_col works for MarchRProject with multiple datasets", {
  # Create test project
  proj <- create_test_project(cells = c(3, 4))

  # Get all cell names across datasets
  all_cells_1 <- cell_names(proj$datasets[["dataset_1"]])
  all_cells_2 <- cell_names(proj$datasets[["dataset_2"]])
  all_cells <- c(all_cells_1, all_cells_2)

  # Create named values for all cells
  values_all <- seq_along(all_cells) * 10
  names(values_all) <- all_cells

  # Test adding to all datasets
  result_proj <- add_cell_metadata_col(
    proj,
    values_all,
    "multi_col"
  )

  # Check that metadata was added to both datasets correctly
  expect_true("multi_col" %in% colnames(result_proj$datasets[["dataset_1"]]$cell_metadata))
  expect_true("multi_col" %in% colnames(result_proj$datasets[["dataset_2"]]$cell_metadata))

  # Check values are correct for each dataset
  expect_equal(
    result_proj$datasets[["dataset_1"]]$cell_metadata$multi_col,
    values_all[all_cells_1]
  )
  expect_equal(
    result_proj$datasets[["dataset_2"]]$cell_metadata$multi_col,
    values_all[all_cells_2]
  )

  # Test error when trying to add unnamed values to multiple datasets
  expect_error(
    add_cell_metadata_col(proj, c(1, 2, 3), "bad_col"),
    "values must be named with cell names"
  )
})

test_that("add_cell_metadata_col handles edge cases", {
  # Create test project
  proj <- create_test_project(cells = c(2))
  dataset <- proj$datasets[["dataset_1"]]

  # Test with different data types
  logical_vals <- c(TRUE, FALSE)
  names(logical_vals) <- cell_names(dataset)
  result1 <- add_cell_metadata_col(dataset, logical_vals, "logical_col")
  expect_equal(result1$cell_metadata$logical_col, logical_vals)

  factor_vals <- factor(c("A", "B"))
  names(factor_vals) <- cell_names(dataset)
  result2 <- add_cell_metadata_col(dataset, factor_vals, "factor_col")
  expect_equal(result2$cell_metadata$factor_col, factor_vals)

  # Test error with invalid col_name
  expect_error(
    add_cell_metadata_col(dataset, logical_vals, c("col1", "col2")),
    "col_name must be a single character string"
  )

  # Test with no matching cells in named values
  bad_values <- c(1, 2)
  names(bad_values) <- c("nonexistent1", "nonexistent2")
  expect_error(
    add_cell_metadata_col(dataset, bad_values, "bad_col"),
    "Values must contain at least one cell that exists"
  )
})
