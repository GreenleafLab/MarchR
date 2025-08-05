# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

test_that("Adding cell metadata works", {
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
  ) %>%
    t() %>%
    as.data.frame()
  colnames(cell_metadata) <- mat_cell_names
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
