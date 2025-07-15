# Copyright 2025 BPCellsProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

# test_that("subset_cells for BPCellsDataset works", {
#  dataset <- test_dataset_with_frags
#  res_all_cells <- paste0("cell_", 1:5)
#  res_all_cells_reversed <- paste0("cell_", 5:1)
#  res_cell_subset <- c("cell_1", "cell_3")
#  res <- list(
#    res_all_cells,
#    res_all_cells_reversed,
#    res_cell_subset
#  )
#  selections_all_cells <- list(1:5, paste0("cell_", 1:5), rep(TRUE, 5))
#  selections_all_cells_reversed <- list(
#    5:1,
#    paste0("cell_", 5:1),
#    c(TRUE, TRUE, TRUE, TRUE, TRUE)
#  )
#  selections_cell_subset <- list(
#    c(1, 3),
#    c("cell_1", "cell_3"),
#    c(TRUE, FALSE, TRUE, FALSE, FALSE)
#  )
#  selections <- list(
#    selections_all_cells,
#    selections_all_cells_reversed,
#    selections_cell_subset
#  )
#  for (pair_idx in 1:length(selections)) {
#    expected <- res[[pair_idx]]
#    # holds every single supported data type for selection that correspond to a result
#    selections_for_one_result <- selections[[pair_idx]]
#    for (selection in selections_for_one_result) {
#      result <- subset_cells(dataset, cell_subset = selection)
#      # Check frags has cells
#      frag_names <- cellNames(result$fragments[[1]])
#      if (is(selection, "logical")) {
#        expected <- sort(expected)
#      }
#      expect_identical(
#        expected,
#        frag_names
#      )
#      all_cell_names <- purrr::map(result$matrices, colnames)
#      # Check each matrix has the same cells
#      expect_true(all(sapply(all_cell_names, setequal, all_cell_names[[1]])))
#      # Check equality of matrix cells to expected
#      expect_identical(
#        expected,
#        all_cell_names[[1]]
#      )
#    }
#  }
# })
#
test_that("subset_cells for BPCellsProject works", {
  proj <- test_project
  res_all_cells <- c(
    paste0("cell_1_", 1:5),
    paste0("cell_2_", 1:5),
    paste0("cell_3_", 1:5)
  )
  res_all_cells_reversed <- c(
    paste0("cell_3_", 5:1),
    paste0("cell_2_", 5:1),
    paste0("cell_1_", 5:1)
  )
  # res_cell_subset <- c("cell_1", "cell_3")
  res <- list(
    res_all_cells,
    res_all_cells_reversed
    # res_cell_subset
  )
  selections_all_cells <- list(1:15, res_all_cells, rep(TRUE, 15))
  selections_all_cells_reversed <- list(
    15:1,
    res_all_cells_reversed,
    rep(TRUE, 15)
  )
  # selections_cell_subset <- list(
  #   c(1, 3),
  #   c("cell_1", "cell_3"),
  #   c(TRUE, FALSE, TRUE, FALSE, FALSE)
  # )
  selections <- list(
    selections_all_cells,
    selections_all_cells_reversed
    # selections_cell_subset
  )
  for (pair_idx in 1:length(selections)) {
    expected <- res[[pair_idx]]
    # holds every single supported data type for selection that correspond to a result
    selections_for_one_result <- selections[[pair_idx]]
    for (selection in selections_for_one_result) {
      # if (pair_idx == 2) {
      #   browser()
      # }
      result <- subset_cells(proj, cell_subset = selection, by_dataset = FALSE)
      if (is(selection, "logical")) {
        expected <- sort(expected)
      }

      # Check frags has cells
      if (length(result$datasets[[1]]$fragments) != 0) {
        frag_names <- cellNames(result$datasets[[1]]$fragments[[1]])
        expect_identical(
          frag_names,
          expected
        )
      }

      all_cell_names <- purrr::map(
        result$datasets,
        ~ {
          purrr::map(.$matrices, colnames)
        }
      )
      # Check each matrix within a dataset has the same cells
      expect_true(
        all(sapply(all_cell_names[[1]], setequal, all_cell_names[[1]][[1]]))
      )
      # Check equality of matrix cells to expected
      cells_per_dataset <- purrr::map(
        all_cell_names,
        ~ .x[[1]] # get the first matrix's cells
      ) %>%
        unlist(use.names = FALSE)
      expect_identical(
        cells_per_dataset,
        expected
      )
    }
  }
})

test_that("subset_assays for BPCellsDataset works", {
  dataset <- test_dataset
  # only first matrix all features
  res_first_mat_all_feat <- rownames(dataset$matrices[[1]])
  # only first matrix reversed order
  res_first_mat_all_feat_reversed <- rev(res_first_mat_all_feat)
  # only first matrix subset of features
  res_first_mat_subset <- res_first_mat_all_feat[c(3, 1)]
  # two matrices jumbled order
  res_two_matrix_jumbled <- c(
    res_first_mat_all_feat[c(3, 1)],
    rownames(dataset$matrices[["ATAC"]])[c(4, 2)]
  )
  res <- list(
    res_first_mat_all_feat,
    res_first_mat_all_feat_reversed,
    res_first_mat_subset,
    res_two_matrix_jumbled
  )
  selections_first_mat_all_feat <- list(
    c(1, 2, 3, 4, 5),
    paste0("gene_", 1:5),
    c(rep(TRUE, 5), rep(FALSE, 6)),
    list(RNA = 1:5)
  )
  selections_first_mat_all_feat_reversed <- list(
    c(5, 4, 3, 2, 1),
    paste0("gene_", 5:1),
    c(rep(TRUE, 5), rep(FALSE, 6)),
    list(RNA = 5:1)
  )
  selections_first_mat_subset <- list(
    c(3, 1),
    c("gene_3", "gene_1"),
    c(c(TRUE, FALSE, TRUE, FALSE, FALSE), rep(FALSE, 6)),
    list(RNA = c(3, 1))
  )
  selections_two_matrix_jumbled <- list(
    c(3, 1, 9, 7),
    c("gene_3", "gene_1", "peak_4", "peak_2"),
    c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, TRUE, FALSE, FALSE),
    list(RNA = c(3, 1), ATAC = c(4, 2))
  )
  selections <- list(
    selections_first_mat_all_feat,
    selections_first_mat_all_feat_reversed,
    selections_first_mat_subset,
    selections_two_matrix_jumbled
  )
  # iterate through each test case given by result
  for (pair_idx in 1:length(selections)) {
    expected <- res[[pair_idx]]
    # holds every single supported data type for selection that correspond to a result
    selections_for_one_result <- selections[[pair_idx]]
    for (selection in selections_for_one_result) {
      result <- subset_assays(dataset, selection, by_assay = FALSE)
      # check for existence for every element asked for
      expect_equal(
        sort(expected),
        sort(unlist(purrr::map(result$matrices, rownames), use.names = FALSE))
      )
      # check for ordering
      if (!is(selection, "logical")) {
        expect_equal(
          expected,
          unlist(purrr::map(result$matrices, rownames), use.names = FALSE)
        )
      }
    }
  }

  # check with by_assay
  expect_equal(
    "RNA",
    names(subset_assays(dataset, "RNA")$matrices)
  )
})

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
  expect_equal(nrow(result$matrices[["ATAC"]]), NULL) # No matching features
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
