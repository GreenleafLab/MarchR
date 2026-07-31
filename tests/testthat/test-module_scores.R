# Copyright 2025 MarchR contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

# Helper: create a project with a gene score matrix for module score testing
create_module_score_test_project <- function() {
  frags <- BPCells::get_demo_frags()

  proj <- MarchRProject()
  proj <- insert_dataset(proj, dataset_name = "demo")
  proj <- add_fragments(proj, frags, frags_name = "ATAC", dataset_name = "demo")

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

  proj <- add_gene_score_matrix(
    proj,
    genes = genes,
    chrom_sizes = chrom_sizes,
    blacklist = FALSE,
    output_assay_name = "GeneScoreMatrix"
  )

  proj
}


########################################################################
# .assign_feature_bins tests
########################################################################

test_that(".assign_feature_bins assigns correct number of bins", {
  means <- setNames(1:100, paste0("feat_", 1:100))
  bins <- MarchR:::.assign_feature_bins(means, n_bins = 10)

  expect_length(bins, 100)
  expect_equal(length(unique(bins)), 10)
  # Each bin should have 10 features
  expect_true(all(table(bins) == 10))
})

test_that(".assign_feature_bins handles uneven division", {
  means <- setNames(1:13, paste0("feat_", 1:13))
  bins <- MarchR:::.assign_feature_bins(means, n_bins = 5)

  expect_length(bins, 13)
  expect_equal(length(unique(bins)), 5)
})

test_that(".assign_feature_bins preserves ordering by mean", {
  means <- c(100, 1, 50, 10, 80)
  bins <- MarchR:::.assign_feature_bins(means, n_bins = 5)

  # Lowest mean (index 2, value 1) should be in bin 1
  expect_equal(bins[2], 1L)
  # Highest mean (index 1, value 100) should be in bin 5
  expect_equal(bins[1], 5L)
})


########################################################################
# .sample_background_genes tests
########################################################################

test_that(".sample_background_genes returns unique indices", {
  set.seed(42)
  bins <- rep(1:5, each = 20)
  bin_to_features <- split(seq_along(bins), bins)
  fg_idx <- c(1L, 21L, 41L)  # One from bins 1, 2, 3

  bg <- MarchR:::.sample_background_genes(fg_idx, bins, bin_to_features, n_background = 5)

  expect_true(length(bg) == length(unique(bg)))
  # Background should not include foreground indices
  expect_true(!any(bg %in% fg_idx))
})

test_that(".sample_background_genes samples from correct bins", {
  set.seed(42)
  bins <- rep(1:3, each = 10)
  bin_to_features <- split(seq_along(bins), bins)
  fg_idx <- c(1L)  # Bin 1 only

  bg <- MarchR:::.sample_background_genes(fg_idx, bins, bin_to_features, n_background = 5)

  # All background should come from bin 1 (indices 1-10), excluding fg
  expect_true(all(bg %in% 2:10))
})


########################################################################
# add_module_score.MarchRDataset tests
########################################################################

test_that("add_module_score.MarchRDataset adds metadata columns", {
  proj <- create_module_score_test_project()
  dataset <- proj$datasets[["demo"]]

  features <- list(
    ModA = c("GENE_A", "GENE_B"),
    ModB = c("GENE_C", "GENE_D")
  )

  result <- add_module_score(
    dataset,
    features = features,
    assay_name = "GeneScoreMatrix",
    name = "Module",
    n_bins = 1L,
    n_background = 1L
  )

  meta <- get_cell_metadata(result)
  expect_true("Module.ModA" %in% colnames(meta))
  expect_true("Module.ModB" %in% colnames(meta))
  expect_true(is.numeric(meta$Module.ModA))
  expect_true(is.numeric(meta$Module.ModB))
})

test_that("add_module_score.MarchRDataset scores have expected properties", {
  proj <- create_module_score_test_project()
  dataset <- proj$datasets[["demo"]]

  features <- list(All = c("GENE_A", "GENE_B", "GENE_C", "GENE_D", "GENE_E"))

  result <- add_module_score(
    dataset,
    features = features,
    assay_name = "GeneScoreMatrix",
    name = "Test",
    n_bins = 1L,
    n_background = 1L
  )

  meta <- get_cell_metadata(result)
  scores <- meta$Test.All

  # Scores should be numeric with no NAs
  expect_true(is.numeric(scores))
  expect_true(!any(is.na(scores)))
  # Score count should match cell count
  expect_equal(length(scores), length(cell_names(dataset)))
})

test_that("add_module_score.MarchRDataset numbers unnamed modules", {
  proj <- create_module_score_test_project()
  dataset <- proj$datasets[["demo"]]

  features <- list(c("GENE_A"), c("GENE_B"))

  result <- add_module_score(
    dataset,
    features = features,
    assay_name = "GeneScoreMatrix",
    name = "Module",
    n_bins = 1L,
    n_background = 1L
  )

  meta <- get_cell_metadata(result)
  expect_true("Module.1" %in% colnames(meta))
  expect_true("Module.2" %in% colnames(meta))
})

test_that("add_module_score.MarchRDataset errors on missing features", {
  proj <- create_module_score_test_project()
  dataset <- proj$datasets[["demo"]]

  features <- list(Bad = c("NONEXISTENT_1", "NONEXISTENT_2"))

  expect_error(
    add_module_score(dataset, features = features, assay_name = "GeneScoreMatrix"),
    "No features"
  )
})

test_that("add_module_score.MarchRDataset warns and skips missing features", {
  proj <- create_module_score_test_project()
  dataset <- proj$datasets[["demo"]]

  features <- list(Partial = c("GENE_A", "NONEXISTENT"))

  # Should succeed with verbose logging about missing feature
  result <- add_module_score(
    dataset,
    features = features,
    assay_name = "GeneScoreMatrix",
    n_bins = 1L,
    n_background = 1L,
    verbose = TRUE
  )

  meta <- get_cell_metadata(result)
  expect_true("Module.Partial" %in% colnames(meta))
})

test_that("add_module_score.MarchRDataset errors on invalid features input", {
  proj <- create_module_score_test_project()
  dataset <- proj$datasets[["demo"]]

  expect_error(
    add_module_score(dataset, features = "not_a_list"),
    "list"
  )

  expect_error(
    add_module_score(dataset, features = list()),
    "non-empty"
  )

  expect_error(
    add_module_score(dataset, features = list(1:5)),
    "character"
  )
})

test_that("add_module_score.MarchRDataset validates background bin size", {
  proj <- create_module_score_test_project()
  dataset <- proj$datasets[["demo"]]

  expect_error(
    add_module_score(
      dataset,
      features = list(ModA = "GENE_A"),
      assay_name = "GeneScoreMatrix"
    ),
    "n_background.*exceeds"
  )
})

test_that("add_module_score.MarchRDataset respects overwrite", {
  proj <- create_module_score_test_project()
  dataset <- proj$datasets[["demo"]]

  features <- list(ModA = c("GENE_A"))

  result <- add_module_score(
    dataset,
    features = features,
    assay_name = "GeneScoreMatrix",
    n_bins = 1L,
    n_background = 1L
  )

  # Should error without overwrite
  expect_error(
    add_module_score(
      result,
      features = features,
      assay_name = "GeneScoreMatrix",
      n_bins = 1L,
      n_background = 1L
    ),
    regex = "."
  )

  # Should succeed with overwrite
  result2 <- add_module_score(
    result,
    features = features,
    assay_name = "GeneScoreMatrix",
    n_bins = 1L,
    n_background = 1L,
    overwrite = TRUE
  )
  expect_true("Module.ModA" %in% colnames(get_cell_metadata(result2)))
})

test_that("add_module_score.MarchRDataset is reproducible with seed", {
  proj <- create_module_score_test_project()
  dataset <- proj$datasets[["demo"]]

  features <- list(ModA = c("GENE_A", "GENE_B"))

  result1 <- add_module_score(
    dataset,
    features = features,
    assay_name = "GeneScoreMatrix",
    n_bins = 1L,
    n_background = 1L,
    seed = 42
  )
  result2 <- add_module_score(
    dataset,
    features = features,
    assay_name = "GeneScoreMatrix",
    n_bins = 1L,
    n_background = 1L,
    seed = 42
  )

  meta1 <- get_cell_metadata(result1)
  meta2 <- get_cell_metadata(result2)
  expect_equal(meta1$Module.ModA, meta2$Module.ModA)
})


########################################################################
# add_module_score.MarchRProject tests
########################################################################

test_that("add_module_score.MarchRProject adds metadata to all datasets", {
  proj <- create_module_score_test_project()

  features <- list(ModA = c("GENE_A", "GENE_B"))

  result <- add_module_score(
    proj,
    features = features,
    assay_name = "GeneScoreMatrix",
    n_bins = 1L,
    n_background = 1L
  )

  meta <- get_cell_metadata(result, dataset_name = "demo", add_dataset_column = FALSE)
  expect_true("Module.ModA" %in% colnames(meta))
})

test_that("add_module_score.MarchRProject works with multi-dataset project", {
  frags <- BPCells::get_demo_frags()
  proj <- MarchRProject()

  all_cells <- BPCells::cellNames(frags)
  half <- length(all_cells) %/% 2
  frags_1 <- frags %>% BPCells::select_cells(all_cells[1:half])
  frags_2 <- frags %>% BPCells::select_cells(all_cells[(half + 1):length(all_cells)])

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
    chrom_sizes = chrom_sizes,
    blacklist = FALSE
  )

  features <- list(Score = c("GENE_A", "GENE_C"))

  result <- add_module_score(
    proj,
    features = features,
    assay_name = "GeneScoreMatrix",
    n_bins = 1L,
    n_background = 1L
  )

  meta_ds1 <- get_cell_metadata(result, dataset_name = "ds1", add_dataset_column = FALSE)
  meta_ds2 <- get_cell_metadata(result, dataset_name = "ds2", add_dataset_column = FALSE)
  expect_true("Module.Score" %in% colnames(meta_ds1))
  expect_true("Module.Score" %in% colnames(meta_ds2))
})


########################################################################
# Integration: end-to-end module score workflow
########################################################################

test_that("end-to-end: gene scores -> module scores -> cell metadata", {
  proj <- create_module_score_test_project()

  features <- list(
    GroupAB = c("GENE_A", "GENE_B"),
    GroupDE = c("GENE_D", "GENE_E")
  )

  proj <- add_module_score(
    proj,
    features = features,
    assay_name = "GeneScoreMatrix",
    name = "Score",
    n_bins = 1L,
    n_background = 1L,
    verbose = TRUE
  )

  meta <- get_cell_metadata(proj, "demo", add_dataset_column = FALSE)

  # Both module columns present
  expect_true("Score.GroupAB" %in% colnames(meta))
  expect_true("Score.GroupDE" %in% colnames(meta))

  # Scores are numeric, no NAs, one per cell
  expect_true(is.numeric(meta$Score.GroupAB))
  expect_true(!any(is.na(meta$Score.GroupAB)))
  expect_equal(nrow(meta), length(cell_names(proj$datasets[["demo"]])))

  # Different modules should produce different scores
  expect_false(all(meta$Score.GroupAB == meta$Score.GroupDE))
})
