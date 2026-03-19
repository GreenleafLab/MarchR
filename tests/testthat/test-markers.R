# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

# Helper: create a project with a matrix and cluster labels for marker testing
# Uses BPCells demo data (chr4, chr11, 2600 cells)
create_marker_test_project <- function() {
  frags <- BPCells::get_demo_frags()

  proj <- MarchRProject()
  proj <- insert_dataset(proj, dataset_name = "demo")
  proj <- add_fragments(proj, frags, frags_name = "ATAC", dataset_name = "demo")

  # Create a tile matrix as the assay to test markers on
  genes <- tibble::tibble(
    chr = c("chr4", "chr4", "chr11", "chr11", "chr11"),
    start = c(1000000L, 5000000L, 2000000L, 60000000L, 100000000L),
    end = c(1010000L, 5050000L, 2020000L, 60040000L, 100020000L),
    strand = c("+", "-", "+", "+", "-"),
    gene_name = c("GENE_A", "GENE_B", "GENE_C", "GENE_D", "GENE_E")
  )
  chrom_sizes <- tibble::tibble(
    chr = c("chr4", "chr11"),
    start = c(0L, 0L),
    end = c(190214555L, 135086622L)
  )

  # Add gene score matrix to use for marker testing
  proj <- add_gene_score_matrix(
    proj,
    genes = genes,
    chromosome_sizes = chrom_sizes,
    blacklist = FALSE,
    output_assay_name = "GeneScoreMatrix"
  )

  # Assign fake clusters for testing (3 groups)
  cells <- cell_names(proj$datasets[["demo"]])
  n <- length(cells)
  set.seed(42)
  cluster_labels <- sample(c("A", "B", "C"), n, replace = TRUE)
  names(cluster_labels) <- cells

  proj <- add_cell_metadata_col(
    proj,
    values = cluster_labels,
    col_name = "cluster",
    dataset_name = "demo"
  )

  list(proj = proj, cluster_labels = cluster_labels)
}


########################################################################
# .resolve_groups tests
########################################################################

test_that(".resolve_groups resolves metadata column name", {
  test_data <- create_marker_test_project()
  dataset <- test_data$proj$datasets[["demo"]]

  groups <- MarchR:::.resolve_groups(dataset, "cluster")
  expect_type(groups, "character")
  expect_true(all(groups %in% c("A", "B", "C")))
  expect_equal(length(groups), length(cell_names(dataset)))
})

test_that(".resolve_groups accepts named vector directly", {
  test_data <- create_marker_test_project()
  dataset <- test_data$proj$datasets[["demo"]]

  groups <- MarchR:::.resolve_groups(dataset, test_data$cluster_labels)
  expect_type(groups, "character")
  expect_equal(length(groups), length(test_data$cluster_labels))
})

test_that(".resolve_groups removes NAs", {
  test_data <- create_marker_test_project()
  dataset <- test_data$proj$datasets[["demo"]]

  # Create labels with some NAs
  labels <- test_data$cluster_labels
  labels[1:10] <- NA
  groups <- MarchR:::.resolve_groups(dataset, labels)
  expect_equal(length(groups), length(labels) - 10)
})

test_that(".resolve_groups errors on missing column", {
  test_data <- create_marker_test_project()
  dataset <- test_data$proj$datasets[["demo"]]

  expect_error(
    MarchR:::.resolve_groups(dataset, "nonexistent_column"),
    "not found"
  )
})

test_that(".resolve_groups errors on empty result", {
  test_data <- create_marker_test_project()
  dataset <- test_data$proj$datasets[["demo"]]

  all_na <- rep(NA_character_, length(test_data$cluster_labels))
  names(all_na) <- names(test_data$cluster_labels)
  expect_error(
    MarchR:::.resolve_groups(dataset, all_na),
    "at least one cell"
  )
})


########################################################################
# get_marker_features.MarchRDataset tests
########################################################################

test_that("get_marker_features.MarchRDataset returns tibble with expected columns", {
  test_data <- create_marker_test_project()
  dataset <- test_data$proj$datasets[["demo"]]

  result <- get_marker_features(
    dataset,
    group_by = "cluster",
    assay_name = "GeneScoreMatrix"
  )

  expect_s3_class(result, "tbl_df")
  expect_true(all(c(
    "foreground", "background", "feature",
    "p_val_raw", "foreground_mean", "background_mean",
    "p_val_adj", "log2_fc"
  ) %in% colnames(result)))
})

test_that("get_marker_features.MarchRDataset tests all groups", {
  test_data <- create_marker_test_project()
  dataset <- test_data$proj$datasets[["demo"]]

  result <- get_marker_features(
    dataset,
    group_by = "cluster",
    assay_name = "GeneScoreMatrix"
  )

  expect_true(all(c("A", "B", "C") %in% result$foreground))
})

test_that("get_marker_features.MarchRDataset works with named vector", {
  test_data <- create_marker_test_project()
  dataset <- test_data$proj$datasets[["demo"]]

  result <- get_marker_features(
    dataset,
    group_by = test_data$cluster_labels,
    assay_name = "GeneScoreMatrix"
  )

  expect_s3_class(result, "tbl_df")
  expect_true(nrow(result) > 0)
})


########################################################################
# get_marker_features.MarchRProject tests
########################################################################

test_that("get_marker_features.MarchRProject returns expected results", {
  test_data <- create_marker_test_project()

  result <- get_marker_features(
    test_data$proj,
    group_by = "cluster",
    assay_name = "GeneScoreMatrix"
  )

  expect_s3_class(result, "tbl_df")
  expect_true(all(c("A", "B", "C") %in% result$foreground))
  expect_true("p_val_adj" %in% colnames(result))
  expect_true("log2_fc" %in% colnames(result))
})

test_that("get_marker_features.MarchRProject errors without assay", {
  frags <- BPCells::get_demo_frags()
  proj <- MarchRProject()
  proj <- insert_dataset(proj, dataset_name = "demo")
  proj <- add_fragments(proj, frags, frags_name = "ATAC", dataset_name = "demo")

  expect_error(
    get_marker_features(proj, group_by = "cluster"),
    regex = "."
  )
})


########################################################################
# .annotate_markers tests
########################################################################

test_that(".annotate_markers adds p_val_adj and log2_fc", {
  mock_result <- tibble::tibble(
    foreground = c("A", "A", "B", "B"),
    background = rep(NA_character_, 4),
    feature = c("G1", "G2", "G1", "G2"),
    p_val_raw = c(0.01, 0.5, 0.001, 0.8),
    foreground_mean = c(2.0, 0.5, 0.0, 1.0),
    background_mean = c(1.0, 1.0, 1.0, 0.0)
  )

  result <- MarchR:::.annotate_markers(mock_result, "BH")

  expect_true("p_val_adj" %in% colnames(result))
  expect_true("log2_fc" %in% colnames(result))
  # log2(2/1) = 1
  expect_equal(result$log2_fc[1], 1.0)
  # log2(0.5/1) = -1
  expect_equal(result$log2_fc[2], -1.0)
  # 0 vs positive = -Inf
  expect_equal(result$log2_fc[3], -Inf)
  # positive vs 0 = Inf
  expect_equal(result$log2_fc[4], Inf)
})


########################################################################
# get_markers tests
########################################################################

test_that("get_markers filters by p_val_cutoff", {
  mock_result <- tibble::tibble(
    foreground = rep("A", 4),
    background = rep(NA_character_, 4),
    feature = paste0("G", 1:4),
    p_val_raw = c(0.001, 0.01, 0.1, 0.5),
    foreground_mean = c(3, 2, 1.5, 1),
    background_mean = c(1, 1, 1, 1),
    p_val_adj = c(0.004, 0.02, 0.2, 0.5),
    log2_fc = log2(c(3, 2, 1.5, 1))
  )

  result <- get_markers(mock_result, p_val_cutoff = 0.05)
  expect_true(all(result$p_val_adj < 0.05))
})

test_that("get_markers filters by log2_fc_cutoff", {
  mock_result <- tibble::tibble(
    foreground = rep("A", 4),
    background = rep(NA_character_, 4),
    feature = paste0("G", 1:4),
    p_val_raw = rep(0.001, 4),
    foreground_mean = c(3, 2, 1.2, 0.5),
    background_mean = rep(1, 4),
    p_val_adj = rep(0.001, 4),
    log2_fc = log2(c(3, 2, 1.2, 0.5))
  )

  result <- get_markers(mock_result, log2_fc_cutoff = log2(1.5), direction = "both")
  expect_true(all(abs(result$log2_fc) > log2(1.5)))
})

test_that("get_markers respects direction='up'", {
  mock_result <- tibble::tibble(
    foreground = rep("A", 3),
    background = rep(NA_character_, 3),
    feature = paste0("G", 1:3),
    p_val_raw = rep(0.001, 3),
    foreground_mean = c(3, 0.5, 2),
    background_mean = rep(1, 3),
    p_val_adj = rep(0.001, 3),
    log2_fc = log2(c(3, 0.5, 2))
  )

  result <- get_markers(mock_result, direction = "up", log2_fc_cutoff = 0)
  expect_true(all(result$log2_fc > 0))
})

test_that("get_markers respects direction='down'", {
  mock_result <- tibble::tibble(
    foreground = rep("A", 3),
    background = rep(NA_character_, 3),
    feature = paste0("G", 1:3),
    p_val_raw = rep(0.001, 3),
    foreground_mean = c(3, 0.3, 2),
    background_mean = rep(1, 3),
    p_val_adj = rep(0.001, 3),
    log2_fc = log2(c(3, 0.3, 2))
  )

  result <- get_markers(mock_result, direction = "down", log2_fc_cutoff = 0)
  expect_true(all(result$log2_fc < 0))
})

test_that("get_markers respects n_top", {
  mock_result <- tibble::tibble(
    foreground = c(rep("A", 5), rep("B", 5)),
    background = rep(NA_character_, 10),
    feature = paste0("G", 1:10),
    p_val_raw = rep(0.001, 10),
    foreground_mean = rep(3, 10),
    background_mean = rep(1, 10),
    p_val_adj = rep(0.001, 10),
    log2_fc = rep(log2(3), 10)
  )

  result <- get_markers(mock_result, n_top = 2, log2_fc_cutoff = 0)
  # At most 2 per group
  counts <- table(result$foreground)
  expect_true(all(counts <= 2))
})

test_that("get_markers errors on invalid input", {
  expect_error(
    get_markers("not_a_dataframe"),
    regex = "."
  )
})


########################################################################
# Integration: end-to-end marker workflow
########################################################################

test_that("end-to-end marker workflow: gene scores -> markers -> get_markers", {
  test_data <- create_marker_test_project()

  # Run marker features on gene score matrix
  markers <- get_marker_features(
    test_data$proj,
    group_by = "cluster",
    assay_name = "GeneScoreMatrix"
  )

  expect_s3_class(markers, "tbl_df")
  expect_true(nrow(markers) > 0)

  # Extract significant markers (relaxed cutoffs for synthetic data)
  sig_markers <- get_markers(
    markers,
    p_val_cutoff = 1.0,
    log2_fc_cutoff = 0,
    direction = "up"
  )

  expect_s3_class(sig_markers, "tbl_df")
  # With relaxed cutoffs, should have at least some results
  expect_true(nrow(sig_markers) > 0)
  expect_true(all(sig_markers$log2_fc > 0))
})


########################################################################
# Multi-dataset marker tests
########################################################################

test_that("get_marker_features works with multi-dataset project", {
  frags <- BPCells::get_demo_frags()
  proj <- MarchRProject()

  all_cells <- BPCells::cellNames(frags)
  half <- length(all_cells) %/% 2
  cells_1 <- all_cells[1:half]
  cells_2 <- all_cells[(half + 1):length(all_cells)]

  frags_1 <- frags %>% BPCells::select_cells(cells_1)
  frags_2 <- frags %>% BPCells::select_cells(cells_2)

  proj <- insert_dataset(proj, dataset_name = "ds1")
  proj <- insert_dataset(proj, dataset_name = "ds2")
  proj <- add_fragments(proj, frags_1, frags_name = "ATAC", dataset_name = "ds1")
  proj <- add_fragments(proj, frags_2, frags_name = "ATAC", dataset_name = "ds2")

  genes <- tibble::tibble(
    chr = c("chr4", "chr11"),
    start = c(1000000L, 2000000L),
    end = c(1010000L, 2020000L),
    strand = c("+", "+"),
    gene_name = c("GENE_A", "GENE_C")
  )
  chrom_sizes <- tibble::tibble(
    chr = c("chr4", "chr11"),
    start = c(0L, 0L),
    end = c(190214555L, 135086622L)
  )

  proj <- add_gene_score_matrix(
    proj,
    genes = genes,
    chromosome_sizes = chrom_sizes,
    blacklist = FALSE
  )

  # Add clusters to each dataset
  set.seed(42)
  for (dset in c("ds1", "ds2")) {
    cells <- cell_names(proj$datasets[[dset]])
    labels <- sample(c("X", "Y"), length(cells), replace = TRUE)
    names(labels) <- cells
    proj <- add_cell_metadata_col(
      proj,
      values = labels,
      col_name = "cluster",
      dataset_name = dset
    )
  }

  result <- get_marker_features(
    proj,
    group_by = "cluster",
    assay_name = "GeneScoreMatrix"
  )

  expect_s3_class(result, "tbl_df")
  expect_true(all(c("X", "Y") %in% result$foreground))
})
