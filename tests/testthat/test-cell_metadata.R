# Copyright 2025 MarchRProjects contributors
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
  rownames(cell_metadata) <- mat_cell_names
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
