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

  expect_warning(
    result <- add_module_score(
      dataset,
      features = features,
      assay_name = "GeneScoreMatrix",
      name = "Test",
      n_bins = 1L,
      n_background = 1L
    ),
    "Module 'All': no expression-matched background features",
    fixed = TRUE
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

  # Should succeed with a warning about the missing feature
  expect_warning(
    result <- add_module_score(
      dataset,
      features = features,
      assay_name = "GeneScoreMatrix",
      n_bins = 1L,
      n_background = 1L
    ),
    "Module 'Partial': 1 of 2 features not in 'GeneScoreMatrix' (NONEXISTENT); scored the rest.",
    fixed = TRUE
  )

  meta <- get_cell_metadata(result)
  expect_true("Module.Partial" %in% colnames(meta))
})

test_that("add_module_score.MarchRDataset names at most 5 missing features", {
  features <- list(A = c("gene_1", paste0("MISSING_", 1:7)))
  expect_warning(
    add_module_score(test_dataset, features, assay_name = "RNA", n_bins = 1L, n_background = 1L),
    paste0(
      "Module 'A': 7 of 8 features not in 'RNA' (MISSING_1, MISSING_2, MISSING_3, MISSING_4, ",
      "MISSING_5, and 2 more); scored the rest."
    ),
    fixed = TRUE
  )
})

test_that("add_module_score.MarchRDataset reports its setup, steps and columns", {
  withr::local_options(rlib_message_verbosity = "verbose")
  features <- list(A = "gene_1", B = c("gene_4", "gene_5"))
  run <- function(...) {
    add_module_score(test_dataset, features, assay_name = "RNA", n_bins = 1L, n_background = 2L, ...)
  }

  lines <- .strip_log(capture_messages(run(verbose = TRUE)))
  expect_identical(lines, c(
    "Module scores: 2 modules on 'RNA' (5 features x 5 cells), 1 bin, 2 background features each",
    "Computed means for 5 features [Xs]",
    "A: scored 1 feature against 2 background features [Xs]",
    "B: scored 2 features against 3 background features [Xs]",
    "Module scores finished [Xs]: added cell metadata columns 'Module.A', 'Module.B'"
  ))
  expect_length(lines, 5L)
  expect_no_message(run(verbose = FALSE))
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

test_that("add_module_score.MarchRDataset warns when a module falls back to all background features", {
  rna <- as(test_dataset$matrices$RNA, "dgCMatrix")
  rna["gene_5", ] <- 0
  dataset <- test_dataset
  dataset$matrices$RNA <- as(rna, "IterableMatrix")

  expect_warning(
    result <- add_module_score(
      dataset, features = list(Z = "gene_5"), assay_name = "RNA", n_bins = 1L, n_background = 1L
    ),
    "Module 'Z': no expression-matched background features; scored against all other features.",
    fixed = TRUE
  )
  expect_true(all(is.finite(get_cell_metadata(result)$Module.Z)))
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

  warns <- capture_warnings(result <- add_module_score(
    proj,
    features = features,
    assay_name = "GeneScoreMatrix",
    n_bins = 1L,
    n_background = 1L
  ))
  expect_identical(warns, rep(paste(
    "Module 'Score': no expression-matched background features;", "scored against all other features."
  ), 2L))

  meta_ds1 <- get_cell_metadata(result, dataset_name = "ds1", add_dataset_column = FALSE)
  meta_ds2 <- get_cell_metadata(result, dataset_name = "ds2", add_dataset_column = FALSE)
  expect_true("Module.Score" %in% colnames(meta_ds1))
  expect_true("Module.Score" %in% colnames(meta_ds2))
})

test_that("add_module_score.MarchRProject reports each dataset as a pass", {
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- test_project
  rna <- as(proj$datasets$dataset_1$matrices$RNA, "dgCMatrix")
  rna["gene_5", ] <- 0
  proj$datasets$dataset_1$matrices$RNA <- as(rna, "IterableMatrix")
  features <- list(A = "gene_1", B = c("gene_2", "gene_3"))
  run <- function(...) {
    add_module_score(proj, features, assay_name = "RNA", n_bins = 1L, n_background = 1L, ...)
  }
  pass <- function(ds, means, b_background) {
    c(
      sprintf("[%s]", ds), paste0("  ", means),
      "  A: scored 1 feature against 1 background feature [Xs]",
      sprintf("  B: scored 2 features against %s [Xs]", b_background), "  Dataset finished [Xs]"
    )
  }

  lines <- .strip_log(capture_messages(run(verbose = TRUE)))
  expect_identical(lines, c(
    "Module scores: 2 modules on 'RNA', 3 datasets, 16 cells",
    pass("dataset_1", "Computed means for 5 features, excluded 1 zero-signal feature [Xs]",
         "2 background features"),
    pass("dataset_2", "Computed means for 5 features [Xs]", "2 background features"),
    pass("dataset_3", "Computed means for 5 features [Xs]", "2 background features"),
    paste0(
      "Module scores finished [Xs]: added cell metadata columns 'Module.A', 'Module.B' ",
      "to 3 datasets (16 cells)"
    )
  ))
  expect_length(lines, 17L)
  expect_no_message(run(verbose = FALSE))
})

test_that("add_module_score.MarchRProject names a single column in the singular", {
  withr::local_options(rlib_message_verbosity = "verbose")
  lines <- .strip_log(capture_messages(add_module_score(
    test_project, list(A = "gene_1"), assay_name = "RNA", n_bins = 1L, n_background = 1L,
    verbose = TRUE
  )))
  expect_identical(
    lines[length(lines)],
    "Module scores finished [Xs]: added cell metadata column 'Module.A' to 3 datasets (16 cells)"
  )
})

test_that("add_module_score.MarchRProject warns once per module for missing features", {
  features <- list(A = c("gene_1", "GENE_X", "GENE_Y"), B = "gene_2")
  run <- function() {
    add_module_score(test_project, features, assay_name = "RNA", n_bins = 1L, n_background = 1L)
  }
  expected <- "Module 'A': 2 of 3 features not in 'RNA' (GENE_X, GENE_Y); scored the rest."

  expect_warning(result <- run(), expected, fixed = TRUE)
  expect_identical(capture_warnings(run()), expected)
  meta <- get_cell_metadata(result, dataset_name = "dataset_3", add_dataset_column = FALSE)
  expect_true(all(c("Module.A", "Module.B") %in% colnames(meta)))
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
