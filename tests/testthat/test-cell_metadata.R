# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

test_that("Cell metadata can be added and retrieved", {
  proj <- create_test_project(cells = c(5, 11))
  browser()

  # Add cell metadata
  cell_metadata_1 <- data.frame(
    cell_id = c(paste0("cell", 1:5)),
    condition = rep(c("control", "treatment"), length.out = 5),
    stringsAsFactors = FALSE
  )

  proj <- add_cell_metadata(proj, cell_metadata_1, dataset_name = 'dataset_1')

  # Check if the cell metadata is correctly added
  expect_true("cell_metadata" %in% names(proj))
  expect_equal(nrow(proj$cell_metadata), 3)
  expect_equal(
    proj$cell_metadata$condition[proj$cell_metadata$cell_id == "cell1"],
    "control"
  )
})
