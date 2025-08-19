# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

test_that("Adding feature metadata to project works", {
  # Empty project
  proj <- create_test_project(cells = c(5, 11))
  # Project with one matrix
  # Create cell metadata
  feature_metadata <- data.frame(
    gene_type = sample(
      c("protein_coding", "lncRNA"),
      size = 5,
      replace = TRUE
    ),
    chromosome = sample(
      c('chr1', 'chr2', 'chrX'),
      size = 5,
      replace = TRUE
    )
  )

  feat_names <- get_feature_names(proj)$RNA
  rownames(feature_metadata) <- feat_names
  # Try adding cell metadata to the project with one matrix
  res_proj_with_matrix <- proj %>%
    add_feature_metadata(feature_metadata, assay_name = "RNA")
  # Check that the cell metadata was added correctly

  res_feature_metadata <- get_feature_metadata(
    res_proj_with_matrix,
    assay_name = "RNA",
    add_assay_column = FALSE
  )
  expect_equal(feature_metadata, res_feature_metadata)

  # Also check that we can't overwrite with overwrite flag off
  expect_error(
    res_proj_with_matrix %>%
      add_feature_metadata(
        feature_metadata,
        assay_name = "RNA",
        overwrite = FALSE
      )
  )
  # But it is possible with overwrite flag on
  expect_no_error(
    res_proj_with_matrix %>%
      add_feature_metadata(
        feature_metadata,
        assay_name = "RNA",
        overwrite = TRUE
      )
  )
})
