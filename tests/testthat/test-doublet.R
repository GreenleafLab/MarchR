########################################################################
# Tests for simulate_doublets() — the streaming BPCells rewrite.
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
  # test and the draw order — if the draw order changes, this test must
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
