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
  expect_silent(add_background_peaks(proj, method = "bpcells", verbose = FALSE))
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
