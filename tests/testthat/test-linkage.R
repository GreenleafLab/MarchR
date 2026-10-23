test_that("make_knn_pseudobulks returns reproducible non-overlapping groups", {
  set.seed(1)
  emb <- matrix(rnorm(200 * 5), nrow = 200, ncol = 5)
  rownames(emb) <- paste0("cell_", seq_len(200))

  g1 <- make_knn_pseudobulks(emb, knn_iteration = 50L, k = 20L,
                             overlap_cutoff = 0.8, seed = 1L, verbose = FALSE)
  g2 <- make_knn_pseudobulks(emb, knn_iteration = 50L, k = 20L,
                             overlap_cutoff = 0.8, seed = 1L, verbose = FALSE)

  expect_type(g1, "list")
  expect_identical(g1, g2)                       # seed reproducibility
  expect_true(all(lengths(g1) == 20L))           # each group has k cells
  expect_true(length(g1) <= 50L)                 # at most knn_iteration groups
  expect_true(all(unlist(g1) %in% rownames(emb)))

  # overlap property: no accepted pair shares > floor(0.8*20)=16 cells
  cutoff <- floor(0.8 * 20)
  for (i in seq_along(g1)) for (j in seq_len(i - 1L)) {
    expect_lte(length(intersect(g1[[i]], g1[[j]])), cutoff)
  }
})

test_that(".overlap_dedup drops groups over cutoff and keeps ties at the boundary", {
  # Row 1 anchors the accepted set; row 2 overlaps it by 3 (> cutoff, drop),
  # row 3 overlaps it by exactly 2 (== cutoff, keep).
  idx <- rbind(
    c(1, 2, 3, 4),
    c(1, 2, 3, 5),
    c(1, 2, 6, 7)
  )
  expect_identical(MarchR:::.overlap_dedup(idx, cutoff = 2), c(1L, 3L))

  # Lowering the cutoff below the boundary overlap drops row 3 as well.
  expect_identical(MarchR:::.overlap_dedup(idx, cutoff = 1), 1L)
})

test_that("make_knn_pseudobulks prunes overlapping groups end-to-end", {
  # Few cells relative to k forces neighbor sets to overlap heavily, so the
  # dedup must reject most anchors and yield far fewer than knn_iteration groups.
  set.seed(1)
  emb <- matrix(rnorm(60 * 3), nrow = 60, ncol = 3)
  rownames(emb) <- paste0("cell_", seq_len(60))

  g <- make_knn_pseudobulks(emb, knn_iteration = 60L, k = 40L,
                            overlap_cutoff = 0.8, seed = 1L, verbose = FALSE)

  expect_true(length(g) < 60L)                    # pruning actually happened
  expect_true(all(lengths(g) == 40L))

  cutoff <- floor(0.8 * 40)
  for (i in seq_along(g)) for (j in seq_len(i - 1L)) {
    expect_lte(length(intersect(g[[i]], g[[j]])), cutoff)
  }
})

test_that(".aggregate_metacells sums cells per group and normalizes", {
  m <- matrix(c(1,2,3,4, 5,6,7,8, 9,10,11,12), nrow = 3, byrow = TRUE)
  rownames(m) <- paste0("feat_", 1:3); colnames(m) <- paste0("cell_", 1:4)
  mat <- m %>% as("dgCMatrix") %>% as("IterableMatrix")
  groups <- list(c("cell_1", "cell_2"), c("cell_3", "cell_4"))

  dir <- withr::local_tempdir()
  res <- MarchR:::.aggregate_metacells(mat, groups, scale_to = 1e4,
                                       log2_norm = FALSE, out_dir = dir)
  agg <- as.matrix(res$matrix)

  expect_equal(dim(agg), c(3L, 2L))               # features x groups
  expect_equal(unname(colSums(agg)), c(1e4, 1e4)) # column-normalized to scale_to
  raw1 <- c(3, 11, 19)                            # cell_1 + cell_2 per feature row
  expect_equal(unname(agg[, 1]), raw1 / sum(raw1) * 1e4, tolerance = 1e-6)
})

test_that(".correlate_pairs matches base cor and produces valid stats", {
  set.seed(2)
  n <- 30L
  A <- matrix(rnorm(4 * n), nrow = 4); rownames(A) <- paste0("a", 1:4)
  B <- matrix(rnorm(3 * n), nrow = 3); rownames(B) <- paste0("b", 1:3)
  B[2, ] <- A[3, ] + rnorm(n, 0, 0.01)          # a3 ~ b2 by construction

  pairs <- data.frame(a = c(1L, 3L, 4L), b = c(1L, 2L, 3L))
  res <- MarchR:::.correlate_pairs(A, B, pairs, n = n)

  expect_equal(res$correlation[2], cor(A[3, ], B[2, ]), tolerance = 1e-6)
  expect_gt(res$correlation[2], 0.99)
  expect_true(all(res$fdr >= 0 & res$fdr <= 1))
  expect_true(all(res$var_q_a >= 0 & res$var_q_a <= 1))
})

test_that(".correlate_pairs returns a typed 0-row frame for empty pairs", {
  set.seed(4)
  n <- 12L
  A <- matrix(rnorm(3 * n), nrow = 3); rownames(A) <- paste0("a", 1:3)
  B <- matrix(rnorm(3 * n), nrow = 3); rownames(B) <- paste0("b", 1:3)
  pairs <- data.frame(a = integer(0), b = integer(0))

  res <- MarchR:::.correlate_pairs(A, B, pairs, n = n)
  expect_equal(nrow(res), 0L)
  expect_identical(
    names(res),
    c("a", "b", "correlation", "t_stat", "pval", "fdr", "var_q_a", "var_q_b",
      "var_a_raw", "var_b_raw")
  )
})

test_that(".correlate_pairs handles a zero-variance row without NaN", {
  set.seed(5)
  n <- 15L
  A <- matrix(rnorm(3 * n), nrow = 3); rownames(A) <- paste0("a", 1:3)
  A[1, ] <- 7                                    # constant row -> zero variance
  B <- matrix(rnorm(2 * n), nrow = 2); rownames(B) <- paste0("b", 1:2)
  pairs <- data.frame(a = c(1L, 2L), b = c(1L, 2L))

  res <- MarchR:::.correlate_pairs(A, B, pairs, n = n)
  expect_equal(res$correlation[1], 0)
  expect_false(is.nan(res$pval[1]))
  expect_equal(res$var_q_a[1], min(res$var_q_a))  # constant row has lowest variance
})

test_that(".correlate_pairs t-stat and p-value match cor.test", {
  set.seed(6)
  n <- 40L
  A <- matrix(rnorm(2 * n), nrow = 2); rownames(A) <- paste0("a", 1:2)
  B <- matrix(rnorm(2 * n), nrow = 2); rownames(B) <- paste0("b", 1:2)
  B[1, ] <- 0.6 * A[1, ] + rnorm(n)              # partial correlation, not degenerate
  pairs <- data.frame(a = 1L, b = 1L)

  res <- MarchR:::.correlate_pairs(A, B, pairs, n = n)
  ref <- cor.test(A[1, ], B[1, ])
  expect_equal(res$t_stat[1], unname(ref$statistic), tolerance = 1e-6)
  expect_equal(res$pval[1], ref$p.value, tolerance = 1e-6)
})

test_that(".correlate_pairs block boundary produces identical results", {
  set.seed(3)
  n <- 20L
  A <- matrix(rnorm(10 * n), nrow = 10); rownames(A) <- paste0("a", 1:10)
  B <- matrix(rnorm(10 * n), nrow = 10); rownames(B) <- paste0("b", 1:10)
  pairs <- data.frame(a = rep(1:10, each = 10), b = rep(1:10, times = 10))

  full  <- MarchR:::.correlate_pairs(A, B, pairs, n = n)
  small <- MarchR:::.correlate_pairs(A, B, pairs, n = n, block = 7L)
  expect_equal(full$correlation, small$correlation, tolerance = 1e-10)
})

test_that(".aggregate_metacells counts a shared cell in multiple groups", {
  m <- matrix(c(1,2,3, 4,5,6), nrow = 2, byrow = TRUE)
  rownames(m) <- c("f1", "f2"); colnames(m) <- c("c1", "c2", "c3")
  mat <- m %>% as("dgCMatrix") %>% as("IterableMatrix")
  # c2 is shared by both groups; groups overlap.
  groups <- list(c("c1", "c2"), c("c2", "c3"))

  res <- MarchR:::.aggregate_metacells(mat, groups, scale_to = 1e4,
                                       log2_norm = FALSE, out_dir = NULL)
  agg <- as.matrix(res$matrix)
  # group1 raw = c1+c2 = f1:(1+2)=3, f2:(4+5)=9 ; group2 raw = c2+c3 = f1:(2+3)=5, f2:(5+6)=11
  expect_equal(unname(agg[, 1]), c(3, 9) / 12 * 1e4, tolerance = 1e-6)
  expect_equal(unname(agg[, 2]), c(5, 11) / 16 * 1e4, tolerance = 1e-6)
})

test_that(".make_linkage_loops builds arcs between anchor midpoints", {
  skip_if_not_installed("GenomicRanges")
  a <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(100, 200), width = 1))
  b <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(500, 900), width = 1))
  links <- data.frame(a = 1:2, b = 1:2, correlation = c(0.9, 0.7), fdr = c(1e-5, 1e-3))

  gr <- MarchR:::.make_linkage_loops(links, a, b, resolution = 1L)
  expect_s4_class(gr, "GRanges")
  expect_equal(length(gr), 2L)
  expect_equal(GenomicRanges::start(gr)[1], 100)
  expect_equal(GenomicRanges::end(gr)[1], 500)
  expect_equal(gr$value, c(0.9, 0.7))
})

test_that(".make_linkage_loops snaps coordinates to resolution-bin centers", {
  skip_if_not_installed("GenomicRanges")
  a <- GenomicRanges::GRanges("chr1", IRanges::IRanges(140, width = 1))
  b <- GenomicRanges::GRanges("chr1", IRanges::IRanges(960, width = 1))
  links <- data.frame(a = 1L, b = 1L, correlation = 0.5)

  # floor(pos / 100) * 100 + floor(100 / 2): 140 -> 150, 960 -> 950.
  gr <- MarchR:::.make_linkage_loops(links, a, b, resolution = 100L)
  expect_equal(GenomicRanges::start(gr), 150)
  expect_equal(GenomicRanges::end(gr), 950)
})

test_that(".make_linkage_loops drops zero-width and duplicate arcs", {
  skip_if_not_installed("GenomicRanges")
  a <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(100, 300), width = 1))
  b <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(100, 500), width = 1))
  # row 1: same anchor -> zero-width; rows 2 and 3 are the same arc twice.
  links <- data.frame(a = c(1L, 1L, 1L), b = c(1L, 2L, 2L),
                      correlation = c(0.3, 0.6, 0.6))

  gr <- MarchR:::.make_linkage_loops(links, a, b, resolution = 1L)
  expect_equal(length(gr), 1L)
  expect_equal(GenomicRanges::start(gr), 100)
  expect_equal(GenomicRanges::end(gr), 500)
})

test_that(".make_linkage_loops keeps the strongest arc among binned duplicates", {
  skip_if_not_installed("GenomicRanges")
  a <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(100, 100), width = 1))
  b <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(500, 500), width = 1))
  # Both links collapse to the same arc; the stronger correlation must survive.
  links <- data.frame(a = c(1L, 2L), b = c(1L, 2L), correlation = c(0.2, 0.9))

  gr <- MarchR:::.make_linkage_loops(links, a, b, resolution = 1L)
  expect_equal(length(gr), 1L)
  expect_equal(gr$value, 0.9)
})

test_that(".make_linkage_loops returns an empty GRanges for zero-row links", {
  skip_if_not_installed("GenomicRanges")
  a <- GenomicRanges::GRanges("chr1", IRanges::IRanges(100, width = 1))
  b <- GenomicRanges::GRanges("chr1", IRanges::IRanges(500, width = 1))
  links <- data.frame(a = integer(0), b = integer(0), correlation = numeric(0))

  gr <- MarchR:::.make_linkage_loops(links, a, b, resolution = 1L)
  expect_s4_class(gr, "GRanges")
  expect_equal(length(gr), 0L)
})

test_that("make_knn_pseudobulks reports its setup, pruning step and metacells", {
  withr::local_options(rlib_message_verbosity = "verbose")
  set.seed(1)
  emb <- matrix(rnorm(200 * 5), nrow = 200, ncol = 5)
  rownames(emb) <- paste0("cell_", seq_len(200))
  run <- function(verbose) {
    make_knn_pseudobulks(emb, knn_iteration = 50L, k = 20L, seed = 1L, verbose = verbose)
  }

  lines <- .strip_log(capture_messages(groups <- run(TRUE)))
  expect_length(lines, 3)
  expect_identical(lines, c(
    "KNN metacells: 200 cells, 5 dims, 50 anchors x 20 neighbors",
    sprintf("Kept %d of 50 KNN groups after overlap pruning [Xs]", length(groups)),
    sprintf("KNN metacells finished [Xs]: %d metacells", length(groups))
  ))
  expect_false(any(grepl("HNSW", lines)))
  expect_no_message(run(FALSE))
})
