test_that("background references pool all selected datasets by peak identity", {
  proj <- background_reference_fixture()
  ref <- MarchR:::.background_reference(proj)
  expected <- Reduce("+", lapply(proj$datasets, function(ds) {
    rowSums(as.matrix(ds$matrices$PeakMatrix))
  }))
  expect_equal(ref$row_sums, expected)
  reversed <- proj
  reversed$datasets <- rev(proj$datasets)
  reversed$datasets[[1]]$matrices$PeakMatrix <-
    reversed$datasets[[1]]$matrices$PeakMatrix[10:1, 6:1]
  expect_identical(MarchR:::.background_reference(reversed), ref)
  selected <- MarchR:::.background_reference(proj, "dataset_2")
  expect_equal(selected$row_sums, rowSums(as.matrix(proj$datasets[[2]]$matrices$PeakMatrix)))
  expect_error(MarchR:::.background_reference(proj, "missing"), "Reference dataset_names")

  # Partitioning the same cells into different datasets must not change totals.
  merged <- proj
  merged$datasets[[1]]$matrices$PeakMatrix <- do.call(cbind, lapply(proj$datasets, function(ds) {
    ds$matrices$PeakMatrix
  }))
  merged$datasets <- merged$datasets[1]
  expect_equal(MarchR:::.background_reference(merged)$row_sums, ref$row_sums)
})

test_that("background consumers reject legacy and changed references", {
  proj <- background_reference_fixture()
  proj <- add_background_peaks(proj, method = "bpcells", n_iterations = 3L, verbose = FALSE)
  bgd <- get_background_peaks(proj)
  expect_silent(MarchR:::.validate_background_reference(proj, bgd))
  expect_warning(add_background_peaks(proj, method = "bpcells", verbose = FALSE),
                 "Background peaks already exist")
  legacy <- bgd
  attr(legacy, "reference") <- NULL
  expect_error(MarchR:::.validate_background_reference(proj, legacy), "Re-run add_background_peaks")

  for (change in c("cells", "counts", "gc", "peaks", "dataset")) {
    changed <- proj
    if (change == "cells") changed$datasets[[2]]$matrices$PeakMatrix <-
      changed$datasets[[2]]$matrices$PeakMatrix[, -1, drop = FALSE]
    if (change == "counts") changed$datasets[[2]]$matrices$PeakMatrix <-
      changed$datasets[[2]]$matrices$PeakMatrix * 2
    if (change == "gc") changed$peak_set$gc[1] <- 0.9
    if (change == "peaks") changed$peak_set <- changed$peak_set[10:1, ]
    if (change == "dataset") changed$datasets$new <- changed$datasets[[1]]
    expect_error(MarchR:::.validate_background_reference(changed, bgd),
                 "Re-run add_background_peaks", info = change)
  }
})

test_that("explicit references remain fixed when output datasets change", {
  proj <- background_reference_fixture()
  proj <- add_background_peaks(proj, method = "bpcells", n_iterations = 3L,
                               dataset_names = "dataset_1", verbose = FALSE)
  bgd <- get_background_peaks(proj)
  proj$datasets[[2]]$matrices$PeakMatrix <- proj$datasets[[2]]$matrices$PeakMatrix * 2
  expect_silent(MarchR:::.validate_background_reference(proj, bgd))
  expect_equal(attr(bgd, "reference")$dataset_names, "dataset_1")
  expect_error(add_background_peaks(proj, verbose = FALSE), "stale")
})

test_that("background provenance survives project save/load", {
  proj <- background_reference_fixture()
  proj <- add_background_peaks(proj, method = "bpcells", n_iterations = 3L, verbose = FALSE)
  path <- withr::local_tempdir()
  save_project(proj, path)
  restored <- load_project(path)
  expect_silent(MarchR:::.validate_background_reference(restored, get_background_peaks(restored)))
})

test_that("deviations use pooled expectations and the forward background mapping", {
  skip_if_not_installed("GenomicRanges")
  proj <- background_reference_fixture()
  gr <- GenomicRanges::GRangesList(
    A = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1002500)),
    B = GenomicRanges::GRanges("chr2", IRanges::IRanges(2000000, 2002500))
  )
  proj <- add_peak_annotations(proj, gr, name = "Test", verbose = FALSE)
  proj <- add_background_peaks(proj, method = "bpcells", n_iterations = 3L, verbose = FALSE)
  # Repeated indices and a non-involutive permutation exercise both hazards.
  bgd <- get_background_peaks(proj)
  bgd[,] <- cbind(c(2:10, 1L), c(3:10, 1:2), rep(c(2L, 8L), 5))
  proj$background_peaks <- bgd
  proj$datasets[[2]]$matrices$PeakMatrix <- proj$datasets[[2]]$matrices$PeakMatrix[10:1, ]
  withr::defer(unlink(proj$dir, recursive = TRUE))
  out <- add_deviations_matrix(proj, peak_annotation = "Test", verbose = FALSE)
  matches <- as.matrix(get_matches(proj, "Test"))
  sums <- attr(bgd, "rowData")$rowSums
  for (ds in names(proj$datasets)) {
    expected <- reference_deviations(as.matrix(proj$datasets[[ds]]$matrices$PeakMatrix),
                                     matches, bgd, sums)
    expect_equal(as.matrix(out$datasets[[ds]]$matrices$TestDeviations),
                 expected$deviations, tolerance = 1e-6)
    expect_equal(as.matrix(out$datasets[[ds]]$matrices$TestZScore), expected$z, tolerance = 1e-6)
  }
  changed <- proj
  changed$datasets[[1]]$matrices$PeakMatrix <- changed$datasets[[1]]$matrices$PeakMatrix[, -1]
  expect_error(add_deviations_matrix(changed, peak_annotation = "Test", verbose = FALSE), "stale")
  expect_error(custom_enrichment(changed, gr[[1]], peak_annotation = "Test",
                                 background = "background_peaks"), "stale")
})

test_that("background remapping preserves weights, including repeated indices", {
  M <- Matrix::sparseMatrix(i = 1L, j = 1L, x = 1, dims = c(3L, 1L),
                            dimnames = list(c("P1", "P2", "P3"), "motif"))
  mapped <- MarchR:::.permute_matches(M, c(2L, 3L, 1L))
  expect_equal(as.numeric(t(mapped) %*% matrix(c(10, 20, 30), 3)), 20)
  M[2, 1] <- 2
  mapped <- MarchR:::.permute_matches(M, c(3L, 3L, 1L))
  expect_equal(as.numeric(mapped), c(0, 0, 3))
  expect_equal(dimnames(mapped), dimnames(M))
  expect_error(MarchR:::.permute_matches(M, c(0L, 2L, 3L)), "valid peak")
})

test_that(".background_bins produces a normalized bin-to-bin probability matrix", {
  set.seed(1)
  n_peaks  <- 500L
  row_sums <- rpois(n_peaks, lambda = 40) + 1
  gc       <- runif(n_peaks, 0.3, 0.7)

  bins <- MarchR:::.background_bins(row_sums, gc, bs = c(10L, 10L), w = 0.1)

  expect_length(bins$peak2bin, n_peaks)
  expect_true(all(bins$peak2bin >= 1L & bins$peak2bin <= 100L))
  expect_length(bins$bin_density, 100L)
  expect_identical(sum(bins$bin_density), n_peaks)
  expect_s4_class(bins$bin_probs, "dgCMatrix")
  expect_identical(dim(bins$bin_probs), c(100L, 100L))
  expect_identical(dimnames(bins$bin_probs), list(NULL, NULL))

  occupied <- which(bins$bin_density > 0)
  reachable <- as.vector(bins$bin_probs %*% bins$bin_density)
  expect_equal(reachable[occupied], rep(1, length(occupied)), tolerance = 1e-10)

  expect_error(MarchR:::.background_bins(row_sums, gc, bs = c(1L, 10L)),
               "at least 2 bins")
  expect_error(MarchR:::.background_bins(row_sums, gc, bs = c("6", "6")),
               "at least 2 bins")
  expect_error(MarchR:::.background_bins(row_sums, gc, bs = c(Inf, 10)),
               "at least 2 bins")
  expect_error(MarchR:::.background_bins(row_sums, gc, bs = c(6.9, 6.9)),
               "whole number")
  expect_error(MarchR:::.background_bins(row_sums, gc, w = -1),
               "positive number")
})

test_that(".background_bins draws bins by kernel distance alone and normalizes rows exactly", {
  set.seed(4)
  n_peaks  <- 5000L
  row_sums <- rpois(n_peaks, lambda = 40) + 1
  gc       <- pmin(pmax(rnorm(n_peaks, 0.5, 0.08), 0.05), 0.95)
  bs       <- c(30L, 30L)
  bins     <- MarchR:::.background_bins(row_sums, gc, bs = bs, w = 0.1)
  occupied <- which(bins$bin_density > 0)

  # Equidistant bins must be drawn equally often whatever their peak count.
  grid   <- expand.grid(seq_len(bs[1]), seq_len(bs[2]))
  drawn  <- as.matrix(bins$bin_probs %*% Matrix::Diagonal(x = bins$bin_density))
  probes <- order(bins$bin_density, decreasing = TRUE)[1:10]
  spreads <- do.call(rbind, lapply(probes, function(b) {
    kept   <- drawn[b, ] > 0
    offset <- paste(abs(grid[[1]] - grid[[1]][b]), abs(grid[[2]] - grid[[2]][b]))[kept]
    spread <- function(x) ave(x, offset, FUN = function(v) diff(range(v)))
    cbind(drawn = spread(drawn[b, kept]), density = spread(bins$bin_density[kept]))
  }))
  expect_lt(max(spreads[, "drawn"]), 1e-6)
  # Some equidistant bins must differ in peak count, or the check above is vacuous.
  expect_gt(max(spreads[, "density"]), 0)

  # Truncation must not break the row totals.
  expect_equal(as.vector(bins$bin_probs %*% bins$bin_density)[occupied],
               rep(1, length(occupied)), tolerance = 1e-10)
})

test_that(".background_bins decorrelates the bias axes and honors the kernel width", {
  set.seed(3)
  n_peaks  <- 3000L
  z        <- rnorm(n_peaks)
  row_sums <- round(exp(4 + 0.5 * z))
  gc       <- 0.5 + 0.05 * (z + 0.3 * rnorm(n_peaks))

  # Correlated accessibility and GC must land on uncorrelated grid axes.
  bins  <- MarchR:::.background_bins(row_sums, gc, bs = c(12L, 12L), w = 0.1)
  cells <- arrayInd(bins$peak2bin, c(12L, 12L))
  expect_lt(abs(stats::cor(cells[, 1], cells[, 2])), 0.1)

  narrow <- MarchR:::.background_bins(row_sums, gc, bs = c(12L, 12L), w = 0.05)
  wide   <- MarchR:::.background_bins(row_sums, gc, bs = c(12L, 12L), w = 0.2)
  expect_gt(Matrix::nnzero(wide$bin_probs), Matrix::nnzero(narrow$bin_probs))

  expect_lt(Matrix::nnzero(bins$bin_probs), 0.05 * prod(dim(bins$bin_probs)))
  expect_equal(Matrix::nnzero(bins$bin_probs[, bins$bin_density == 0]), 0L)
})

test_that(".sample_background_peaks draws valid, reproducible peak indices", {
  set.seed(1)
  n_peaks  <- 400L
  row_sums <- rpois(n_peaks, lambda = 30) + 1
  gc       <- runif(n_peaks, 0.3, 0.7)
  bins     <- MarchR:::.background_bins(row_sums, gc, bs = c(8L, 8L), w = 0.1)

  idx <- MarchR:::.sample_background_peaks(bins, n_iterations = 6L, seed = 1L)

  expect_identical(dim(idx), c(n_peaks, 6L))
  expect_true(is.integer(idx))
  expect_true(all(idx >= 1L & idx <= n_peaks))

  again <- MarchR:::.sample_background_peaks(bins, n_iterations = 6L, seed = 1L)
  expect_identical(idx, again)
  differs <- MarchR:::.sample_background_peaks(bins, n_iterations = 6L, seed = 2L)
  expect_false(identical(idx, differs))
})

test_that(".sample_background_peaks follows the bin law and is uniform within bins", {
  set.seed(1)
  n_peaks  <- 400L
  row_sums <- rpois(n_peaks, lambda = 30) + 1
  gc       <- runif(n_peaks, 0.3, 0.7)
  # w = 1 spans about one bin, so draws reach sparse bins too.
  bins <- MarchR:::.background_bins(row_sums, gc, bs = c(8L, 8L), w = 1)
  idx  <- MarchR:::.sample_background_peaks(bins, n_iterations = 2000L, seed = 1L)

  for (b in order(bins$bin_density, decreasing = TRUE)[1:3]) {
    draws    <- idx[bins$peak2bin == b, ]
    n        <- length(draws)
    expected <- as.numeric(bins$bin_probs[b, ]) * bins$bin_density
    observed <- tabulate(bins$peak2bin[draws], nbins = length(expected)) / n

    # Twice the expected total variation of an exact sampler.
    noise <- 0.5 * sqrt(2 / (pi * n)) * sum(sqrt(expected * (1 - expected)))
    expect_lt(0.5 * sum(abs(observed - expected)), 2 * noise,
              label = sprintf("total variation distance, bin %d", b))

    # Catches sparse-bin defects that total variation averages away: exact sampling
    # stays below 6, wrong single-peak draws exceed 11. Bins expecting < 5 draws are skipped.
    common <- n * expected >= 5
    z <- (observed - expected)[common] / sqrt(expected[common] * (1 - expected[common]) / n)
    expect_lt(max(abs(z)), 8, label = sprintf("largest per-bin z-score, bin %d", b))

    # Peaks within a bin must be drawn uniformly; biased draws score p < 1e-100.
    pool   <- which(bins$peak2bin == which.max(expected))
    counts <- tabulate(draws, nbins = n_peaks)[pool]
    expect_gt(stats::chisq.test(counts)$p.value, 1e-4,
              label = sprintf("uniformity p-value, bin %d", b))
  }
})

test_that("add_background_peaks(method = 'betterChromVAR') stores a validating bin background", {
  proj <- background_reference_fixture()
  set.seed(1)
  proj$peak_set$gc  <- runif(nrow(proj$peak_set), 0.3, 0.7)
  proj$peak_set$idx <- seq_len(nrow(proj$peak_set))

  proj <- add_background_peaks(proj, method = "betterChromVAR", bin_size = 6L,
                                w = 0.75, verbose = FALSE)
  bgd <- get_background_peaks(proj)

  expect_s3_class(bgd, "MarchRBinBackground")
  expect_identical(attr(bgd, "method"), "betterChromVAR")
  expect_identical(names(bgd$peak2bin), MarchR:::.peak_set_keys(proj$peak_set))
  expect_silent(MarchR:::.validate_background_reference(proj, bgd))
  expect_error(
    add_background_peaks(proj, method = "betterChromVAR", bin_size = 500L, verbose = FALSE),
    "too large"
  )
})

test_that("bin background validation rejects a changed peak set", {
  proj <- background_reference_fixture()
  set.seed(1)
  proj$peak_set$gc  <- runif(nrow(proj$peak_set), 0.3, 0.7)
  proj$peak_set$idx <- seq_len(nrow(proj$peak_set))
  proj <- add_background_peaks(proj, method = "betterChromVAR", bin_size = 6L,
                                w = 0.75, verbose = FALSE)

  proj$peak_set <- proj$peak_set[-1, ]
  expect_error(
    MarchR:::.validate_background_reference(proj, get_background_peaks(proj)),
    "stale"
  )
})

test_that("MarchRProject accepts and round-trips an analytic bin background", {
  proj <- background_reference_fixture()
  proj$peak_set$idx <- seq_len(nrow(proj$peak_set))
  proj <- add_background_peaks(proj, method = "betterChromVAR", bin_size = 6L,
                                w = 0.75, verbose = FALSE)

  expect_silent(MarchR:::validate_MarchRProject(proj))

  root <- withr::local_tempdir()
  save_project(proj, path = root, overwrite = TRUE)
  loaded <- load_project(root)

  bgd <- get_background_peaks(loaded)
  expect_s3_class(bgd, "MarchRBinBackground")
  expect_identical(attr(bgd, "method"), "betterChromVAR")
  expect_identical(bgd$peak2bin, get_background_peaks(proj)$peak2bin)
  expect_silent(MarchR:::.validate_background_reference(loaded, bgd))
})

test_that("print() reports both background representations", {
  proj <- background_reference_fixture()
  proj$peak_set$idx <- seq_len(nrow(proj$peak_set))

  bins <- add_background_peaks(proj, method = "betterChromVAR", bin_size = 6L,
                                w = 0.75, verbose = FALSE)
  out <- capture.output(print(bins))
  expect_true(any(grepl("Background Peaks", out)))
  expect_match(
    paste(out, collapse = "\n"),
    "Background Peaks: 10 peaks in 36 bias bins \\(method = betterChromVAR\\)"
  )

  mat <- suppressMessages(
    add_background_peaks(proj, method = "bpcells", n_iterations = 5L, verbose = FALSE)
  )
  out2 <- capture.output(print(mat))
  expect_true(any(grepl("Background Peaks", out2)))
  expect_match(
    paste(out2, collapse = "\n"),
    "Background Peaks: 10 peaks x 5 iter \\(method = bpcells\\)"
  )
})

test_that("add_background_peaks warns when a method switch is ignored", {
  proj <- background_reference_fixture()
  proj$peak_set$idx <- seq_len(nrow(proj$peak_set))
  proj <- suppressMessages(
    add_background_peaks(proj, method = "bpcells", n_iterations = 5L, verbose = FALSE)
  )

  expect_warning(
    kept <- add_background_peaks(proj, method = "betterChromVAR", bin_size = 6L,
                                  w = 0.75, verbose = FALSE),
    "existing background \\(method 'bpcells'\\)"
  )
  expect_identical(attr(get_background_peaks(kept), "method"), "bpcells")

  expect_warning(
    add_background_peaks(proj, method = "bpcells", n_iterations = 5L, verbose = FALSE),
    "Background peaks already exist; set overwrite = TRUE to recompute.",
    fixed = TRUE
  )

  switched <- add_background_peaks(proj, method = "betterChromVAR", bin_size = 6L,
                                    w = 0.75, overwrite = TRUE, verbose = FALSE)
  expect_s3_class(get_background_peaks(switched), "MarchRBinBackground")
})
