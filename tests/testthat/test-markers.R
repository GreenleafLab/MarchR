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
    chrom_sizes = chrom_sizes,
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
# add_marker_features.default tests
########################################################################

test_that("add_marker_features.default returns MarkerResult with expected columns", {
  test_data <- create_marker_test_project()
  dataset <- test_data$proj$datasets[["demo"]]
  mat <- get_matrix(dataset, assay_name = "GeneScoreMatrix")
  groups <- MarchR:::.resolve_groups(dataset, "cluster")

  result <- add_marker_features(
    mat,
    group_by = groups,
    bias = NULL
  )

  expect_s3_class(result, "MarkerResult")
  expect_true(all(c(
    "foreground", "background", "feature",
    "p_val_raw", "foreground_mean", "background_mean",
    "p_val_adj", "log2_fc"
  ) %in% colnames(result$results)))
})

test_that("add_marker_features.default tests all groups", {
  test_data <- create_marker_test_project()
  dataset <- test_data$proj$datasets[["demo"]]
  mat <- get_matrix(dataset, assay_name = "GeneScoreMatrix")
  groups <- MarchR:::.resolve_groups(dataset, "cluster")

  result <- add_marker_features(
    mat,
    group_by = groups,
    bias = NULL
  )

  expect_true(all(c("A", "B", "C") %in% result$results$foreground))
})

test_that("add_marker_features.default works with named vector", {
  test_data <- create_marker_test_project()
  dataset <- test_data$proj$datasets[["demo"]]
  mat <- get_matrix(dataset, assay_name = "GeneScoreMatrix")

  result <- add_marker_features(
    mat,
    group_by = test_data$cluster_labels,
    bias = NULL
  )

  expect_s3_class(result, "MarkerResult")
  expect_true(nrow(result$results) > 0)
})


########################################################################
# add_marker_features.MarchRProject tests
########################################################################

test_that("add_marker_features.MarchRProject stores MarkerResult in project", {
  test_data <- create_marker_test_project()

  proj <- add_marker_features(
    test_data$proj,
    group_by = "cluster",
    assay_name = "GeneScoreMatrix",
    bias = NULL
  )

  expect_true("GeneScoreMatrix" %in% names(proj$marker_results))
  mr <- proj$marker_results[["GeneScoreMatrix"]]
  expect_s3_class(mr, "MarkerResult")
  expect_true(all(c("A", "B", "C") %in% mr$results$foreground))
  expect_true("p_val_adj" %in% colnames(mr$results))
  expect_true("log2_fc" %in% colnames(mr$results))
})

test_that("add_marker_features.MarchRProject errors without assay", {
  frags <- BPCells::get_demo_frags()
  proj <- MarchRProject()
  proj <- insert_dataset(proj, dataset_name = "demo")
  proj <- add_fragments(proj, frags, frags_name = "ATAC", dataset_name = "demo")

  expect_error(
    add_marker_features(proj, group_by = "cluster", bias = NULL),
    regex = "."
  )
})

test_that("add_marker_features.MarchRProject overwrite guard works", {
  test_data <- create_marker_test_project()

  proj <- add_marker_features(
    test_data$proj,
    group_by = "cluster",
    assay_name = "GeneScoreMatrix",
    bias = NULL
  )

  # Should error without overwrite = TRUE
  expect_error(
    add_marker_features(proj, group_by = "cluster",
      assay_name = "GeneScoreMatrix", bias = NULL),
    "already exists"
  )

  # Should succeed with overwrite = TRUE
  proj2 <- add_marker_features(proj, group_by = "cluster",
    assay_name = "GeneScoreMatrix", bias = NULL, overwrite = TRUE)
  expect_s3_class(proj2$marker_results[["GeneScoreMatrix"]], "MarkerResult")
})


########################################################################
# .annotate_markers tests
########################################################################

test_that(".annotate_markers adds p_val_adj and log2_fc with pseudocount", {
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
  # With pseudocount 1e-4, log2((2+1e-4)/(1+1e-4)) ≈ 1.0
  expect_equal(result$log2_fc[1], log2(2.0001 / 1.0001), tolerance = 1e-6)
  # log2((0.5+1e-4)/(1+1e-4)) ≈ -1.0
  expect_equal(result$log2_fc[2], log2(0.5001 / 1.0001), tolerance = 1e-6)
  # 0 vs positive: log2(1e-4 / 1.0001) ≈ -13.3 (no longer -Inf)
  expect_true(is.finite(result$log2_fc[3]))
  expect_true(result$log2_fc[3] < -10)
  # positive vs 0: log2(1.0001 / 1e-4) ≈ 13.3 (no longer Inf)
  expect_true(is.finite(result$log2_fc[4]))
  expect_true(result$log2_fc[4] > 10)
})

test_that(".archr_log2fc matches ArchR sum-based fold change with offset 1", {
  fg <- c(1.0, 0.001, 0.5)
  bg <- c(0.001, 1.0, 0.5)
  n <- 100L
  # ArchR: log2((rowSums(mat1) + 1)/(rowSums(mat2) + 1)) with n1 == n2 == n,
  # and rowSums = per-cell mean * n
  expect_equal(
    MarchR:::.archr_log2fc(fg, bg, n),
    log2((fg * n + 1) / (bg * n + 1))
  )
})

test_that(".archr_log2fc dampens near-zero-background peaks relative to a tiny offset", {
  # A peak present in foreground, absent in background. The 1/n effective
  # offset (n = 394) must be far less extreme than a 1e-4 mean offset.
  fg <- 1.0
  bg <- 0.0
  n <- 394L
  archr <- MarchR:::.archr_log2fc(fg, bg, n)
  naive <- log2((fg + 1e-4) / (bg + 1e-4))
  expect_lt(archr, naive)
  expect_lt(archr, 10)   # ArchR-scale, not the runaway +13 of the 1e-4 offset
})

test_that(".build_marker_plot_data title matches ArchR's exact wording", {
  res <- tibble::tibble(
    foreground = "A", background = NA_character_, feature = paste0("p", 1:4),
    p_val_raw = c(1e-30, 1e-3, 0.5, 0.9),
    foreground_mean = c(10, 0.001, 1, 5), background_mean = c(0.001, 10, 1, 0.2),
    p_val_adj = c(1e-28, 5e-3, 0.6, 1e-6), log2_fc = c(4, -4, 0, 3)
  )
  # Up = p1, p4 (2 = 50%); Down = p2 (1 = 25%); p3 fails cutoffs
  d <- MarchR:::.build_marker_plot_data(
    res, group = "A", plot_as = "volcano", fdr_cutoff = 0.1, log2_fc_cutoff = 1
  )
  expect_equal(
    d$title,
    paste0(
      "Number of features = 4\n",
      "Number Up-Regulated = 2 (50 Percent)\n",
      "Number Down-Regulated = 1 (25 Percent)"
    )
  )
})

test_that(".annotate_markers does not overwrite an existing log2_fc column", {
  res <- tibble::tibble(
    foreground = "A", background = NA_character_, feature = c("G1", "G2"),
    p_val_raw = c(0.01, 0.2), foreground_mean = c(2, 0.5),
    background_mean = c(1, 1), log2_fc = c(42, -42)
  )
  out <- MarchR:::.annotate_markers(res, "BH")
  expect_equal(out$log2_fc, c(42, -42))
  expect_true("p_val_adj" %in% colnames(out))
})


########################################################################
# MarkerResult class tests
########################################################################

test_that("MarkerResult constructor creates valid object", {
  mock_results <- tibble::tibble(
    foreground = c("A", "B"),
    background = rep(NA_character_, 2),
    feature = c("G1", "G2"),
    p_val_raw = c(0.01, 0.05),
    foreground_mean = c(2.0, 1.5),
    background_mean = c(1.0, 1.0),
    p_val_adj = c(0.02, 0.1),
    log2_fc = c(1.0, 0.58)
  )

  mr <- MarkerResult(
    results = mock_results,
    matrix = NULL,
    groups = c(cell1 = "A", cell2 = "B"),
    params = list(method = "wilcoxon", bias = NULL)
  )

  expect_s3_class(mr, "MarkerResult")
  expect_equal(nrow(mr$results), 2)
  expect_equal(mr$params$method, "wilcoxon")
})

test_that("print.MarkerResult produces expected output", {
  mock_results <- tibble::tibble(
    foreground = c("A", "A", "B"),
    background = rep(NA_character_, 3),
    feature = c("G1", "G2", "G1"),
    p_val_raw = rep(0.01, 3),
    foreground_mean = rep(2.0, 3),
    background_mean = rep(1.0, 3),
    p_val_adj = rep(0.02, 3),
    log2_fc = rep(1.0, 3)
  )

  mr <- MarkerResult(
    results = mock_results,
    matrix = NULL,
    groups = c(cell1 = "A", cell2 = "B"),
    params = list(assay_name = "GeneScoreMatrix", method = "wilcoxon")
  )

  output <- capture.output(print(mr))
  expect_true(grepl("MarkerResult", output[1]))
  expect_true(grepl("2 groups", output[1]))
  expect_true(grepl("2 features", output[1]))
  expect_true(grepl("GeneScoreMatrix", output[1]))
})

test_that("as.data.frame.MarkerResult converts results to data.frame", {
  mock_results <- tibble::tibble(
    foreground = "A",
    background = NA_character_,
    feature = "G1",
    p_val_raw = 0.01,
    foreground_mean = 2.0,
    background_mean = 1.0,
    p_val_adj = 0.02,
    log2_fc = 1.0
  )

  mr <- MarkerResult(results = mock_results, matrix = NULL,
    groups = c(cell1 = "A"), params = list())

  df <- as.data.frame(mr)
  expect_s3_class(df, "data.frame")
  expect_equal(nrow(df), 1)
  expect_true("foreground" %in% colnames(df))
})


########################################################################
# get_marker_features() retrieval tests
########################################################################

test_that("get_marker_features retrieves stored MarkerResult", {
  test_data <- create_marker_test_project()

  proj <- add_marker_features(
    test_data$proj,
    group_by = "cluster",
    assay_name = "GeneScoreMatrix",
    bias = NULL
  )

  mr <- get_marker_features(proj, assay_name = "GeneScoreMatrix")
  expect_s3_class(mr, "MarkerResult")
  expect_true(nrow(mr$results) > 0)
})

test_that("get_marker_features auto-selects when only one result exists", {
  test_data <- create_marker_test_project()

  proj <- add_marker_features(
    test_data$proj,
    group_by = "cluster",
    assay_name = "GeneScoreMatrix",
    bias = NULL
  )

  mr <- get_marker_features(proj)
  expect_s3_class(mr, "MarkerResult")
})

test_that("get_marker_features errors when no results exist", {
  test_data <- create_marker_test_project()

  expect_error(
    get_marker_features(test_data$proj),
    "No marker results found"
  )
})

test_that("get_marker_features errors on missing assay_name", {
  test_data <- create_marker_test_project()

  proj <- add_marker_features(
    test_data$proj,
    group_by = "cluster",
    assay_name = "GeneScoreMatrix",
    bias = NULL
  )

  expect_error(
    get_marker_features(proj, assay_name = "NonExistent"),
    "not found"
  )
})


########################################################################
# Integration: end-to-end marker workflow
########################################################################

test_that("end-to-end marker workflow: add_marker_features -> get_marker_features", {
  test_data <- create_marker_test_project()

  proj <- add_marker_features(
    test_data$proj,
    group_by = "cluster",
    assay_name = "GeneScoreMatrix",
    bias = NULL
  )

  mr <- get_marker_features(proj)
  expect_s3_class(mr, "MarkerResult")
  expect_true(nrow(mr$results) > 0)
  expect_true(all(c("A", "B", "C") %in% mr$results$foreground))

  # as.data.frame round-trip works
  df <- as.data.frame(mr)
  expect_s3_class(df, "data.frame")
  expect_true(all(c("p_val_adj", "log2_fc") %in% colnames(df)))
})


########################################################################
# Multi-dataset marker tests
########################################################################

test_that("add_marker_features works with multi-dataset project", {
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
    chrom_sizes = chrom_sizes,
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

  proj <- add_marker_features(
    proj,
    group_by = "cluster",
    assay_name = "GeneScoreMatrix",
    bias = NULL
  )

  mr <- get_marker_features(proj, assay_name = "GeneScoreMatrix")
  expect_s3_class(mr, "MarkerResult")
  expect_true(all(c("X", "Y") %in% mr$results$foreground))
})


########################################################################
# .match_bias_cell_groups tests
########################################################################

test_that(".match_bias_cell_groups returns matched cells from correct groups", {
  set.seed(42)
  n <- 300
  cell_metadata <- data.frame(
    nFrags = runif(n, 1000, 50000),
    TSSEnrichment = runif(n, 2, 20),
    row.names = paste0("cell_", seq_len(n))
  )
  groups <- sample(c("A", "B", "C"), n, replace = TRUE)
  names(groups) <- rownames(cell_metadata)

  result <- MarchR:::.match_bias_cell_groups(
    cell_metadata = cell_metadata,
    groups = groups,
    bias = c("TSSEnrichment", "log10(nFrags)"),
    k = 50L,
    max_cells = 100L,
    buffer_ratio = 0.8,
    knn_method = BPCells::knn_hnsw(k = 50L, verbose = FALSE),
    seed = 1L
  )

  expect_type(result, "list")
  expect_equal(sort(names(result)), c("A", "B", "C"))

  for (grp in names(result)) {
    fg <- result[[grp]]$fg_cells
    bg <- result[[grp]]$bg_cells

    # Foreground cells must belong to the group
    expect_true(all(groups[fg] == grp))
    # Background cells must NOT belong to the foreground group
    expect_true(all(groups[bg] != grp))
    # No duplicate background cells
    expect_equal(length(bg), length(unique(bg)))
  }
})

test_that(".match_bias_cell_groups respects max_cells", {
  set.seed(42)
  n <- 500
  cell_metadata <- data.frame(
    nFrags = runif(n, 1000, 50000),
    TSSEnrichment = runif(n, 2, 20),
    row.names = paste0("cell_", seq_len(n))
  )
  # Make group A very large
  groups <- c(rep("A", 400), rep("B", 100))
  names(groups) <- rownames(cell_metadata)

  result <- MarchR:::.match_bias_cell_groups(
    cell_metadata = cell_metadata,
    groups = groups,
    bias = c("TSSEnrichment", "log10(nFrags)"),
    k = 50L,
    max_cells = 50L,
    buffer_ratio = 0.8,
    knn_method = BPCells::knn_hnsw(k = 50L, verbose = FALSE),
    seed = 1L
  )

  # Group A has 400 cells but max_cells = 50
  expect_true(length(result[["A"]]$fg_cells) <= 50)
})


########################################################################
# Bias-matched add_marker_features tests
########################################################################

# Helper: create a project with bias metadata columns for testing
create_bias_marker_test_project <- function() {
  test_data <- create_marker_test_project()
  proj <- test_data$proj

  cells <- cell_names(proj$datasets[["demo"]])
  n <- length(cells)
  set.seed(123)

  # Add fake bias variables to cell metadata
  nfrags <- runif(n, 5000, 50000)
  names(nfrags) <- cells
  proj <- add_cell_metadata_col(proj, values = nfrags,
    col_name = "nFrags", dataset_name = "demo")

  tss <- runif(n, 3, 25)
  names(tss) <- cells
  proj <- add_cell_metadata_col(proj, values = tss,
    col_name = "TSSEnrichment", dataset_name = "demo")

  list(proj = proj, cluster_labels = test_data$cluster_labels)
}

test_that("add_marker_features with bias matching returns valid MarkerResult", {
  test_data <- create_bias_marker_test_project()

  proj <- add_marker_features(
    test_data$proj,
    group_by = "cluster",
    assay_name = "GeneScoreMatrix",
    bias = c("TSSEnrichment", "log10(nFrags)"),
    k = 50L,
    knn_method = BPCells::knn_hnsw(k = 50L),
    verbose = FALSE
  )

  mr <- get_marker_features(proj)
  expect_s3_class(mr, "MarkerResult")
  expect_true(nrow(mr$results) > 0)
  expect_true(all(c("A", "B", "C") %in% mr$results$foreground))
  expect_true(all(c("p_val_adj", "log2_fc") %in% colnames(mr$results)))
  # All log2_fc should be finite (pseudocount prevents Inf)
  expect_true(all(is.finite(mr$results$log2_fc)))
})

test_that("add_marker_features warns when norm_by names a missing metadata column", {
  skip_if_not_installed("RcppHNSW")
  test_data <- create_bias_marker_test_project()
  dataset <- test_data$proj$datasets[["demo"]]
  mat <- get_matrix(dataset, assay_name = "GeneScoreMatrix")
  groups <- MarchR:::.resolve_groups(dataset, "cluster")
  cell_metadata <- MarchR:::.collect_bias_metadata_dataset(dataset)
  run <- function(norm_by) {
    add_marker_features(
      mat, group_by = groups, cell_metadata = cell_metadata, norm_by = norm_by,
      knn_method = BPCells::knn_hnsw(k = 50L), verbose = FALSE
    )
  }

  expect_warning(run("not_a_column"), "norm_by column 'not_a_column' not in cell metadata")
  expect_no_warning(run(NULL))
  expect_no_warning(run("none"))
})

test_that("add_marker_features with bias=NULL gives one-vs-all behavior", {
  test_data <- create_bias_marker_test_project()

  proj <- add_marker_features(
    test_data$proj,
    group_by = "cluster",
    assay_name = "GeneScoreMatrix",
    bias = NULL,
    verbose = FALSE
  )

  mr <- get_marker_features(proj)
  expect_true(all(c("A", "B", "C") %in% mr$results$foreground))
  # background column should be NA for one-vs-all
  expect_true(all(is.na(mr$results$background)))
})

test_that("add_marker_features.MarchRProject reports its setup, per-group tests and result", {
  skip_if_not_installed("RcppHNSW")
  withr::local_options(rlib_message_verbosity = "verbose")
  test_data <- create_bias_marker_test_project()
  run <- function(verbose, bias = c("TSSEnrichment", "log10(nFrags)")) {
    add_marker_features(
      test_data$proj, group_by = "cluster", assay_name = "GeneScoreMatrix", bias = bias,
      knn_method = BPCells::knn_hnsw(k = 50L), verbose = verbose
    )
  }
  n_cells <- formatC(length(test_data$cluster_labels), format = "d", big.mark = ",")

  lines <- .strip_log(capture_messages(run(TRUE)))
  expect_length(lines, 7L)
  expect_identical(lines[c(1:3, 7)], c(
    paste0(
      "Marker features: 'GeneScoreMatrix' (5 features), 1 dataset, ", n_cells, " cells, 3 groups, ",
      "bias-matched on TSSEnrichment, log10(nFrags)"
    ),
    paste0("Normalized ", n_cells, " cells to 10,000 counts [Xs]"),
    "Matched bias backgrounds for 3 groups [Xs]",
    "Marker features finished [Xs]: added marker features 'GeneScoreMatrix' (5 features x 3 groups)"
  ))
  for (i in 1:3) {
    expect_match(lines[3 + i], sprintf("^%s: tested 5 features, [0-9]+ vs [0-9]+ cells \\[Xs\\]$",
                                       LETTERS[i]), perl = TRUE)
  }
  expect_false(any(grepl("HNSW", lines)))

  expect_identical(.strip_log(capture_messages(run(TRUE, bias = NULL))), c(
    paste0(
      "Marker features: 'GeneScoreMatrix' (5 features), 1 dataset, ", n_cells, " cells, 3 groups, ",
      "one-vs-all"
    ),
    "Tested 5 features across 3 groups [Xs]",
    "Marker features finished [Xs]: added marker features 'GeneScoreMatrix' (5 features x 3 groups)"
  ))

  expect_no_message(run(FALSE))
  expect_no_message(run(FALSE, bias = NULL))
})

test_that("add_marker_features.default reports per-group tests and skips unmatched groups", {
  skip_if_not_installed("RcppHNSW")
  withr::local_options(rlib_message_verbosity = "verbose")
  test_data <- create_bias_marker_test_project()
  dataset <- test_data$proj$datasets[["demo"]]
  # Column-major input makes BPCells::marker_features emit its transpose notices
  mat <- BPCells::transpose_storage_order(
    get_matrix(dataset, assay_name = "GeneScoreMatrix"), outdir = withr::local_tempfile()
  )
  groups <- MarchR:::.resolve_groups(dataset, "cluster")
  groups[1] <- "D"
  cell_metadata <- MarchR:::.collect_bias_metadata_dataset(dataset)
  run <- function(verbose, bias = c("TSSEnrichment", "log10(nFrags)")) {
    add_marker_features(
      mat, group_by = groups, cell_metadata = cell_metadata, bias = bias,
      knn_method = BPCells::knn_hnsw(k = 50L), verbose = verbose
    )
  }
  n_cells <- formatC(ncol(mat), format = "d", big.mark = ",")

  lines <- .strip_log(capture_messages(run(TRUE)))
  expect_length(lines, 8L)
  expect_identical(lines[c(1:3, 7:8)], c(
    paste0(
      "Marker features: 5 features x ", n_cells, " cells, 4 groups, ",
      "bias-matched on TSSEnrichment, log10(nFrags)"
    ),
    paste0("Normalized ", n_cells, " cells to 10,000 counts [Xs]"),
    "Matched bias backgrounds for 4 groups [Xs]",
    "D: no bias-matched background cells, skipped",
    "Marker features finished [Xs]: 5 x 3 marker table"
  ))
  for (i in 1:3) {
    expect_match(lines[3 + i], sprintf("^%s: tested 5 features, [0-9]+ vs [0-9]+ cells \\[Xs\\]$",
                                       LETTERS[i]), perl = TRUE)
  }
  expect_false(any(grepl("HNSW", lines)))

  expect_identical(.strip_log(capture_messages(run(TRUE, bias = NULL))), c(
    paste0("Marker features: 5 features x ", n_cells, " cells, 4 groups, one-vs-all"),
    "Tested 5 features across 4 groups [Xs]",
    "Marker features finished [Xs]: 5 x 4 marker table"
  ))

  expect_no_message(run(FALSE))
  expect_no_message(run(FALSE, bias = NULL))
})

test_that("add_marker_features.default with bias matching works directly", {
  test_data <- create_bias_marker_test_project()
  dataset <- test_data$proj$datasets[["demo"]]
  mat <- get_matrix(dataset, assay_name = "GeneScoreMatrix")
  groups <- MarchR:::.resolve_groups(dataset, "cluster")
  cell_metadata <- MarchR:::.collect_bias_metadata_dataset(dataset)

  result <- add_marker_features(
    mat,
    group_by = groups,
    cell_metadata = cell_metadata,
    bias = c("TSSEnrichment", "log10(nFrags)"),
    k = 50L,
    knn_method = BPCells::knn_hnsw(k = 50L),
    verbose = FALSE
  )

  expect_s3_class(result, "MarkerResult")
  expect_true(nrow(result$results) > 0)
  expect_true(all(c("A", "B", "C") %in% result$results$foreground))
})

test_that(".match_bias_cell_groups searches k background neighbors, capped at the pool size", {
  skip_if_not_installed("RcppHNSW")
  set.seed(1)
  cells <- paste0("c", 1:60)
  cell_metadata <- data.frame(depth = runif(60), tss = runif(60), row.names = cells)
  groups <- stats::setNames(rep(c("A", "B", "C"), each = 20), cells)
  seen_k <- integer(0)
  spy_knn <- function(data, query, k = 10L) {
    seen_k <<- c(seen_k, as.integer(k))
    knn_hnsw(data, query, k = k, verbose = FALSE)
  }

  MarchR:::.match_bias_cell_groups(cell_metadata, groups, bias = c("depth", "tss"),
                                   k = 25L, knn_method = spy_knn)
  expect_identical(seen_k, rep(25L, 3))

  seen_k <- integer(0)
  MarchR:::.match_bias_cell_groups(cell_metadata, groups, bias = c("depth", "tss"),
                                   k = 100L, knn_method = spy_knn)
  expect_identical(seen_k, rep(40L, 3))

  seen_k <- integer(0)
  wrapped <- partial_apply(spy_knn, verbose = TRUE, .missing_args_error = FALSE)
  MarchR:::.match_bias_cell_groups(cell_metadata, groups, bias = c("depth", "tss"),
                                   k = 25L, knn_method = wrapped)
  expect_identical(seen_k, rep(25L, 3))
})
