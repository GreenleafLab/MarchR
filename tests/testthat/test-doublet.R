########################################################################
# Tests for simulate_doublets() - the streaming BPCells rewrite.
########################################################################

# Larger-than-default fixture so downsampling has something to act on.
# 60 features x 40 cells, Poisson counts, seeded for determinism across
# runs of this test file.
.doublet_test_mat <- local({
  set.seed(42)
  create_small_matrix(nrow = 60, ncol = 40, val_method = "pois")
})


test_that("project_doublets clusters its IterativeLSI single-threaded unless threads is set", {
  withr::local_options(MarchR.threads = 4L)
  sim <- simulate_doublets(
    .doublet_test_mat, n_doublets = 20L, n_trials = 1L, sample_ratio = 0.5, seed = 1L
  )
  seen <- integer(0)
  spy_clusters <- function(x, threads = 0L, ...) {
    seen <<- c(seen, as.integer(threads))
    factor(rep(c("A", "B"), length.out = nrow(x)))
  }
  run <- function(...) {
    suppressWarnings(project_doublets(
      .doublet_test_mat, sim,
      n_dimensions = 5L,
      lsi_params = list(
        cluster_method = spy_clusters,
        feature_selection_method = select_features_variance(num_feats = 20L)
      ),
      force = TRUE,
      ...
    ))
  }

  run()
  expect_identical(seen, 1L)
  seen <- integer(0)
  run(threads = 2L)
  expect_identical(seen, 2L)
})

test_that("project_doublets uses its seed for the UMAP", {
  sim <- simulate_doublets(
    .doublet_test_mat, n_doublets = 20L, n_trials = 1L, sample_ratio = 0.5, seed = 1L
  )
  run <- function(seed) {
    suppressWarnings(project_doublets(
      .doublet_test_mat, sim,
      n_dimensions = 5L,
      lsi_params = list(
        cluster_method = function(x, ...) factor(rep(c("A", "B"), length.out = nrow(x))),
        feature_selection_method = select_features_variance(num_feats = 20L)
      ),
      umap_params = list(n_neighbors = 10),
      force = TRUE,
      seed = seed
    ))
  }

  a <- run(1)
  expect_false(is.null(a$umap_cells))
  expect_identical(run(1)$umap_cells, a$umap_cells)
  expect_false(identical(run(2)$umap_cells, a$umap_cells))
})

test_that(".run_umap_projections batch UMAP matches across thread counts", {
  withr::local_seed(1)
  lsi <- matrix(rnorm(300 * 5), nrow = 300, ncol = 5)
  fit <- function(threads) {
    suppressWarnings(.run_umap_projections(
      lsi, umap_params = list(n_neighbors = 10), force = TRUE,
      batch = TRUE, threads = threads
    ))
  }
  one <- fit(1L)
  two <- fit(2L)
  expect_true(one$batch)
  expect_identical(two$embedding, one$embedding)
  project <- function(threads) {
    uwot::umap_transform(lsi[1:50, ], one, n_threads = threads,
                         n_sgd_threads = .umap_sgd_threads(one))
  }
  expect_identical(project(2L), project(1L))
})

test_that("add_doublet_scores passes batch through to the doublet UMAP", {
  ds <- add_matrix(MarchRDataset(), .doublet_test_mat, mat_name = "TileMatrix")
  run <- function(batch) {
    suppressWarnings(add_doublet_scores(
      ds, assay_name = "TileMatrix", n_doublets = 20L, n_trials = 1L, n_dimensions = 5L,
      lsi_params = list(
        cluster_method = function(x, ...) factor(rep(c("A", "B"), length.out = nrow(x))),
        feature_selection_method = select_features_variance(num_feats = 20L)
      ),
      umap_params = list(n_neighbors = 10), force = TRUE, batch = batch
    ))$doublet_data$cell_umap
  }
  batched <- run(TRUE)
  expect_identical(run(TRUE), batched)
  expect_false(identical(run(FALSE), batched))
})

test_that("simulate_doublets returns IterableMatrix with expected shape", {
  n_doublets <- 20L
  n_trials   <- 3L

  res <- simulate_doublets(
    .doublet_test_mat,
    n_doublets   = n_doublets,
    n_trials     = n_trials,
    sample_ratio = 0.5,
    seed         = 1L
  )

  expect_s4_class(res, "IterableMatrix")
  expect_equal(nrow(res), nrow(.doublet_test_mat))
  expect_equal(ncol(res), n_doublets * n_trials)
  expect_equal(matrix_type(res), "uint32_t")
})

test_that("simulate_doublets default n_trials matches ArchR nTrials = 5", {
  # 40 cells: floor(40 / 10) = 4 -> 5 * 4 trials; floor(40 / 100) = 0 -> clamped to 5 trials
  expect_equal(ncol(simulate_doublets(.doublet_test_mat, n_doublets = 10L)), 10L * 5L * 4L)
  expect_equal(ncol(simulate_doublets(.doublet_test_mat, n_doublets = 100L)), 100L * 5L)
})


test_that("simulate_doublets accepts seed and is reproducible", {
  # Two runs with the same seed must produce bit-identical output
  # matrices. This test codifies the new seed-parameter contract.
  args <- list(
    .doublet_test_mat,
    n_doublets   = 15L,
    n_trials     = 2L,
    sample_ratio = 0.5,
    seed         = 7L
  )

  a <- do.call(simulate_doublets, args)
  b <- do.call(simulate_doublets, args)

  expect_equal(
    as(a, "dgCMatrix"),
    as(b, "dgCMatrix")
  )
})


test_that("simulate_doublets produces different output for different seeds", {
  a <- simulate_doublets(
    .doublet_test_mat,
    n_doublets = 15L, n_trials = 2L,
    sample_ratio = 0.5, seed = 1L
  )
  b <- simulate_doublets(
    .doublet_test_mat,
    n_doublets = 15L, n_trials = 2L,
    sample_ratio = 0.5, seed = 2L
  )

  expect_false(isTRUE(all.equal(
    as(a, "dgCMatrix"),
    as(b, "dgCMatrix")
  )))
})


test_that("simulate_doublets output is downsampled vs. summed-pair expectation", {
  # With sample_ratio < 1, each column's column-sum should be strictly less
  # (on average) than the sum of the two source cells' column-sums. This
  # catches the case where downsampling is silently skipped.
  n_doublets <- 200L
  n_trials   <- 1L

  full_col_sums <- colSums(.doublet_test_mat)
  set.seed(1)
  idx1 <- sample.int(ncol(.doublet_test_mat), n_doublets, replace = TRUE)
  set.seed(2)
  idx2 <- sample.int(ncol(.doublet_test_mat), n_doublets, replace = TRUE)
  # Expected sum if no downsampling applied (just sum pairs)
  expected_full_total <- sum(full_col_sums) * (2 * n_doublets / ncol(.doublet_test_mat))

  res <- simulate_doublets(
    .doublet_test_mat,
    n_doublets = n_doublets, n_trials = n_trials,
    sample_ratio = 0.5, seed = 1L
  )
  observed_total <- sum(colSums(res))

  # Observed total should be near 0.5 * expected_full_total (within 15% band);
  # and strictly less than expected_full_total.
  expect_lt(observed_total, expected_full_total)
  expect_gt(observed_total, 0.35 * expected_full_total)
  expect_lt(observed_total, 0.65 * expected_full_total)
})


test_that("simulate_doublets sample_ratio = 1 produces no downsampling", {
  # With sample_ratio = 1, every non-zero entry is kept, so each output
  # column equals exactly the sum of its two source columns.
  n_doublets <- 10L
  n_trials   <- 1L

  res <- simulate_doublets(
    .doublet_test_mat,
    n_doublets = n_doublets, n_trials = n_trials,
    sample_ratio = 1, seed = 11L
  )

  # Reconstruct the expected idx1/idx2 draws from the same seed sequence
  # the implementation uses. This is a deliberate coupling between the
  # test and the draw order. If the draw order changes, this test must
  # be updated in the same PR.
  set.seed(11L)
  idx1 <- sample.int(ncol(.doublet_test_mat), n_doublets * n_trials,
                     replace = TRUE)
  idx2 <- sample.int(ncol(.doublet_test_mat), n_doublets * n_trials,
                     replace = TRUE)
  src <- as(.doublet_test_mat, "dgCMatrix")
  expected <- src[, idx1] + src[, idx2]

  expect_equal(as(res, "dgCMatrix"), expected)
})


test_that("simulate_doublets validates sample_ratio bounds", {
  expect_error(simulate_doublets(
    .doublet_test_mat, n_doublets = 10L, n_trials = 1L,
    sample_ratio = 0, seed = 1L
  ))
  expect_error(simulate_doublets(
    .doublet_test_mat, n_doublets = 10L, n_trials = 1L,
    sample_ratio = 1.5, seed = 1L
  ))
  expect_error(simulate_doublets(
    .doublet_test_mat, n_doublets = 10L, n_trials = 1L,
    sample_ratio = -0.1, seed = 1L
  ))
})

.doublet_test_lsi_params <- list(
  cluster_method = function(x, ...) factor(rep(c("A", "B"), length.out = nrow(x))),
  feature_selection_method = select_features_variance(num_feats = 20L)
)

.score_test_doublets <- function(x, ...) {
  suppressWarnings(add_doublet_scores(
    x, assay_name = "TileMatrix", n_doublets = 20L, n_trials = 1L, n_dimensions = 5L,
    lsi_params = .doublet_test_lsi_params, umap_params = list(n_neighbors = 10), ...
  ))
}

test_that("add_doublet_scores reports each dataset's steps", {
  withr::local_options(rlib_message_verbosity = "verbose")
  transposed <- transpose_storage_order(.doublet_test_mat, withr::local_tempfile())
  one <- add_matrix(MarchRProject(), transposed, dataset_name = "A", mat_name = "TileMatrix")
  proj <- add_matrix(one, transposed, dataset_name = "B", mat_name = "TileMatrix")

  lines <- .strip_log(capture_messages(.score_test_doublets(proj, verbose = TRUE)))
  expect_match(lines[1], "^Doublet scoring: 2 datasets, 80 cells, [0-9]+ threads?$")
  steps <- c(
    "^  Simulated 20 doublets \\(20 x 1 trial\\)$",
    "^  Iterative LSI: ",
    "^    \\[Iteration 1/2\\]$",
    "^      Iteration finished \\[Xs\\]$",
    "^  Iterative LSI finished ",
    "^  Projected [0-9,]+ doublets into LSI \\[Xs\\]$",
    "^  Fit UMAP, re-projection R\\^2 = [0-9.]+",
    "^  Scored 40 cells by doublet neighbors in (UMAP|LSI) \\[Xs\\]$",
    "^  Dataset finished \\[Xs\\]$"
  )
  for (ds in c("A", "B")) {
    start <- match(paste0("[", ds, "]"), lines)
    end <- start + match("  Dataset finished [Xs]", lines[-seq_len(start)])
    block <- lines[start:end]
    hits <- purrr::map_int(steps, function(pattern) grep(pattern, block)[1])
    expect_false(anyNA(hits), info = ds)
    expect_false(is.unsorted(hits, strictly = TRUE), info = ds)
    expect_true(any(block == "  Transposed TileMatrix storage order [Xs]"), info = ds)
  }
  expect_match(
    lines[length(lines)],
    "^Doublet scoring finished \\[Xs\\]: added doublet scores to 2 datasets \\(80 cells\\)$"
  )
  expect_false(any(grepl(
    "HNSW|UMAP embedding parameters|Commencing|Optimization|Running Iterative LSI|Using method", lines
  )))
  expect_no_message(.score_test_doublets(one, verbose = FALSE))
})

test_that("add_doublet_scores reports combined replicates as one pass", {
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- add_matrix(MarchRProject(), .doublet_test_mat, dataset_name = "A", mat_name = "TileMatrix")
  proj <- add_matrix(proj, .doublet_test_mat, dataset_name = "B", mat_name = "TileMatrix")

  lines <- .strip_log(capture_messages(
    .score_test_doublets(proj, combine = TRUE, force = TRUE, verbose = TRUE)
  ))
  expect_match(
    lines[1], "^Doublet scoring: 2 datasets combined as replicates, 80 cells, [0-9]+ threads?$"
  )
  expect_identical(grep("^\\[", lines, value = TRUE), "[A_B]")
  expect_true("  Scored 80 cells by doublet neighbors in UMAP [Xs]" %in% lines)
  expect_identical(
    lines[length(lines)],
    "Doublet scoring finished [Xs]: added doublet scores to dataset 'A_B' (80 cells)"
  )
  expect_no_message(.score_test_doublets(proj, combine = TRUE, force = TRUE, verbose = FALSE))
})

test_that("add_doublet_scores on a dataset reports its own run", {
  withr::local_options(rlib_message_verbosity = "verbose")
  ds <- add_matrix(MarchRDataset(), .doublet_test_mat, mat_name = "TileMatrix")

  lines <- .strip_log(capture_messages(.score_test_doublets(ds, verbose = TRUE)))
  expect_match(lines[1], "^Doublet scoring: 40 cells, [0-9]+ threads?$")
  expect_identical(lines[2], "Simulated 20 doublets (20 x 1 trial)")
  expect_true("Iterative LSI finished [Xs]: 40 x 5 embedding" %in% lines)
  expect_identical(
    lines[length(lines)], "Doublet scoring finished [Xs]: added doublet scores (40 cells)"
  )
  expect_no_message(.score_test_doublets(ds, verbose = FALSE))
})

test_that("project_doublets reports its LSI and UMAP projections", {
  withr::local_options(rlib_message_verbosity = "verbose")
  sim <- simulate_doublets(.doublet_test_mat, n_doublets = 20L, n_trials = 1L, seed = 1L)
  run <- function(...) {
    project_doublets(
      .doublet_test_mat, sim, n_dimensions = 5L, lsi_params = .doublet_test_lsi_params,
      umap_params = list(n_neighbors = 10), ...
    )
  }

  lines <- .strip_log(capture_messages(suppressWarnings(run(force = TRUE, verbose = TRUE))))
  expect_identical(lines[1], "Doublet projection: 40 cells, 20 doublets")
  expect_true("Projected 20 doublets into LSI [Xs]" %in% lines)
  expect_true("Projected 20 doublets into UMAP [Xs]" %in% lines)
  expect_identical(
    lines[length(lines)],
    "Doublet projection finished [Xs]: LSI and UMAP embeddings for 40 cells and 20 doublets"
  )
  expect_no_message(suppressWarnings(run(force = TRUE, verbose = FALSE)))

  # R^2 on this tiny fixture sits near 0.9 and varies by platform; force the NULL-model branch.
  run_umap <- .run_umap_projections
  local_mocked_bindings(.run_umap_projections = function(..., min_corr_threshold) {
    run_umap(..., min_corr_threshold = 1.01)
  })
  expect_warning(msgs <- capture_messages(run(verbose = TRUE)), "Returning NULL UMAP model")
  lines <- .strip_log(msgs)
  expect_false("Projected 20 doublets into UMAP [Xs]" %in% lines)
  expect_identical(
    lines[length(lines)], "Doublet projection finished [Xs]: LSI embeddings for 40 cells and 20 doublets"
  )
})

test_that("score_doublets reports the scoring space", {
  withr::local_options(rlib_message_verbosity = "verbose")
  withr::local_seed(1)
  cells <- matrix(rnorm(40 * 5), nrow = 40, dimnames = list(paste0("cell_", 1:40), NULL))
  doublets <- matrix(rnorm(20 * 5), nrow = 20)
  project_res <- list(
    lsi_cells = cells, lsi_doublets = doublets,
    umap_cells = cells[, 1:2], umap_doublets = doublets[, 1:2]
  )

  expect_identical(.strip_log(capture_messages(score_doublets(project_res, verbose = TRUE))), c(
    "Doublet neighbor scoring: 40 cells in UMAP",
    "Scored 40 cells by doublet neighbors in UMAP [Xs]",
    "Doublet neighbor scoring finished [Xs]: scores for 40 cells"
  ))
  lines <- .strip_log(capture_messages(
    score_doublets(project_res, scoring_method = "LSI", verbose = TRUE)
  ))
  expect_identical(lines[1:2], c(
    "Doublet neighbor scoring: 40 cells in LSI", "Scored 40 cells by doublet neighbors in LSI [Xs]"
  ))
  expect_no_message(score_doublets(project_res, verbose = FALSE))
})

test_that("simulate_doublets reports the simulated doublets", {
  withr::local_options(rlib_message_verbosity = "verbose")
  n_cells <- ncol(.doublet_test_mat)
  n_trials <- 5L * floor(n_cells / 10L)
  lines <- .strip_log(capture_messages(
    simulate_doublets(.doublet_test_mat, n_doublets = 10L, verbose = TRUE)
  ))
  expect_identical(lines, c(
    paste("Doublet simulation:", .log_count(n_cells), "cells"),
    sprintf("Simulated %s doublets (10 x %s trials)", .log_count(10L * n_trials), .log_count(n_trials)),
    sprintf("Doublet simulation finished [Xs]: %s simulated doublets", .log_count(10L * n_trials))
  ))
  expect_no_message(simulate_doublets(.doublet_test_mat, n_doublets = 10L, verbose = FALSE))
})

test_that("filter_doublets reports removed cells per dataset", {
  withr::local_options(rlib_message_verbosity = "verbose")
  # 1,000 cells cap removal at 1,000^2 / 1e5 = 10 cells per dataset
  scored_dataset <- function(prefix) {
    mat <- create_small_matrix(nrow = 5, ncol = 1000, col_name_prefix = prefix)
    ds <- add_matrix(MarchRDataset(), mat, mat_name = "TileMatrix")
    ds$doublet_data <- list(scores = data.frame(
      doublet_score = 1, doublet_enrichment = seq(20, 0, length.out = 1000),
      row.names = colnames(mat)
    ))
    ds
  }
  proj <- insert_dataset(MarchRProject(), scored_dataset("a"), dataset_name = "A")
  proj <- insert_dataset(proj, scored_dataset("b"), dataset_name = "B")

  msgs <- capture_messages(filtered <- filter_doublets(proj, verbose = TRUE))
  expect_identical(.strip_log(msgs), c(
    "Doublet filtering: 2 datasets, 2,000 cells (enrichment >= 1, filter ratio 1)",
    "A: removed 10 of 1,000 cells (1.0%) [Xs]",
    "B: removed 10 of 1,000 cells (1.0%) [Xs]",
    "Doublet filtering finished [Xs]: removed 20 of 2,000 cells (1.0%), cleared doublet data"
  ))
  expect_no_message(filter_doublets(proj, verbose = FALSE))

  lines <- .strip_log(capture_messages(filter_doublets(
    proj$datasets$A, score_cutoff = 0.5, clear_doublet_data = FALSE, verbose = TRUE
  )))
  expect_identical(lines, c(
    "Doublet filtering: 1,000 cells (enrichment >= 1, score >= 0.5, filter ratio 1)",
    "Doublet filtering finished [Xs]: removed 10 of 1,000 cells (1.0%)"
  ))

  lines <- .strip_log(capture_messages(suppressWarnings(filter_doublets(filtered, verbose = TRUE))))
  expect_identical(lines[2:3], c("A: already filtered, skipped", "B: already filtered, skipped"))
  expect_match(lines[4], "^Doublet filtering finished \\[Xs\\]: removed 0 of 1,980 cells \\(0.0%\\)$")
  expect_warning(filter_doublets(filtered, dataset_names = "A"), "already been run")

  kept <- filter_doublets(proj, clear_doublet_data = FALSE)
  lines <- .strip_log(capture_messages(suppressWarnings(filter_doublets(kept, verbose = TRUE))))
  expect_identical(lines[4], "Doublet filtering finished [Xs]: removed 0 of 1,980 cells (0.0%)")
})

test_that(".run_umap_projections explains a failed re-projection check", {
  withr::local_options(rlib_message_verbosity = "verbose")
  withr::local_seed(1)
  lsi <- matrix(rnorm(100 * 5), nrow = 100, dimnames = list(paste0("cell_", 1:100), NULL))
  fit <- function(...) {
    .run_umap_projections(lsi, umap_params = list(n_neighbors = 10), min_corr_threshold = 1.01, ...)
  }

  msgs <- capture_messages(
    expect_warning(res <- fit(verbose = TRUE), "Projection R\\^2 = [0-9.]+ is below 1.01")
  )
  expect_null(res)
  expect_match(
    .strip_log(msgs),
    "^Fit UMAP, re-projection R\\^2 = [0-9.]+ \\(below 1.01\\), scoring in LSI instead \\[Xs\\]$"
  )
  expect_no_message(
    expect_warning(res <- fit(verbose = FALSE), "below 1.01; .*use force = TRUE to override")
  )
  expect_null(res)
  msgs <- capture_messages(
    expect_warning(res <- fit(force = TRUE, verbose = TRUE), "Proceeding anyway \\(force = TRUE\\)")
  )
  expect_false(is.null(res))
  expect_match(.strip_log(msgs), "\\(below 1.01\\), proceeding \\(force = TRUE\\) \\[Xs\\]$")
})

test_that("add_doublet_scores gives the same scores for row- and column-major input", {
  run <- function(mat) {
    ds <- add_matrix(MarchRDataset(), mat, mat_name = "TileMatrix")
    suppressWarnings(add_doublet_scores(
      ds, assay_name = "TileMatrix", n_doublets = 20L, n_trials = 1L, n_dimensions = 5L,
      lsi_params = list(
        cluster_method = function(x, ...) factor(rep(c("A", "B"), length.out = nrow(x))),
        feature_selection_method = select_features_variance(num_feats = 20L)
      ),
      umap_params = list(n_neighbors = 10), force = TRUE
    ))$doublet_data$scores
  }
  expect_equal(run(transpose_storage_order(.doublet_test_mat)), run(.doublet_test_mat))
})
