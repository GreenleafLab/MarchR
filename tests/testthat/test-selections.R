# Copyright 2025 BPCellsProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

test_that("Basic cell subsetting works", {
  dataset <- test_dataset

  # Subset by cells
  cell_subset <- c("cell_1", "cell_3", "cell_5")

  result <- subset_project(
    dataset,
    cell_subset = cell_subset,
    feature_subset = NULL
  )

  # Check dimensions
  expect_equal(ncol(result$matrices[["RNA"]]), 3)
  expect_equal(ncol(result$matrices[["ATAC"]]), 3)

  # Check column names
  expect_equal(colnames(result$matrices[["RNA"]]), cell_subset)
  expect_equal(colnames(result$matrices[["ATAC"]]), cell_subset)
})

test_that("Subsetting by assay name works", {
  dataset <- test_dataset

  # Subset by assay name

  result <- subset_project(dataset, feature_subset = "RNA", by_assay = TRUE)

  # Check matrices
  expect_equal(length(result$matrices), 1)
  expect_true("RNA" %in% names(result$matrices))
  expect_false("ATAC" %in% names(result$matrices))
  expect_equal(result$matrices[["RNA"]], dataset$matrices[["RNA"]])
})

test_that("Subsetting by feature names works", {
  dataset <- test_dataset

  # Subset by feature names
  feature_subset <- c("gene_1", "gene_3")
  result <- subset_project(
    dataset,
    feature_subset = feature_subset,
    by_assay = FALSE
  )

  # Check matrices
  expect_equal(nrow(result$matrices[["RNA"]]), 2)
  expect_equal(rownames(result$matrices[["RNA"]]), feature_subset)
  expect_equal(nrow(result$matrices[["ATAC"]]), 0) # No matching features
})

test_that("Subsetting with feature list works", {
  dataset <- test_dataset

  # Create feature list
  feature_list <- list(
    RNA = c("gene_1", "gene_3"),
    ATAC = c("peak_2", "peak_4", "peak_6")
  )

  # Subset by feature list
  result <- subset_project(
    dataset,
    feature_subset = feature_list,
    by_assay = FALSE
  )

  # Check matrices
  expect_equal(nrow(result$matrices[["RNA"]]), 2)
  expect_equal(rownames(result$matrices[["RNA"]]), c("gene_1", "gene_3"))
  expect_equal(nrow(result$matrices[["ATAC"]]), 3)
  expect_equal(
    rownames(result$matrices[["ATAC"]]),
    c("peak_2", "peak_4", "peak_6")
  )
})

test_that("Single bracket operator works", {
  dataset <- test_dataset

  # Use bracket operator for cell subsetting
  cell_subset <- c("cell_1", "cell_3")
  result <- dataset[cell_subset, ]

  # Check type and dimensions
  expect_s3_class(result, "BPCellsDataset")
  expect_equal(ncol(result$matrices[["RNA"]]), 2)
  expect_equal(colnames(result$matrices[["RNA"]]), cell_subset)

  # Use bracket operator for assay subsetting
  result <- dataset[, "RNA", by_assay = TRUE]
  expect_s3_class(result, "BPCellsDataset")
  expect_equal(length(result$matrices), 1)
  expect_true("RNA" %in% names(result$matrices))
})

test_that("Double bracket operator works", {
  dataset <- test_dataset

  # Use double bracket operator
  result <- dataset[[, c("RNA", "ATAC")]]

  # Check result is concatenated matrices
  expect_true(is.matrix(result) || inherits(result, "IterableMatrix"))
  expect_equal(
    nrow(result),
    nrow(dataset$matrices[["RNA"]]) + nrow(dataset$matrices[["ATAC"]])
  )
  expect_equal(ncol(result), ncol(dataset$matrices[["RNA"]]))

  # Test with cell subsetting
  result <- dataset[[c("cell_1", "cell_2"), c("RNA")]]
  expect_equal(ncol(result), 2)
  expect_equal(nrow(result), nrow(dataset$matrices[["RNA"]]))
})
