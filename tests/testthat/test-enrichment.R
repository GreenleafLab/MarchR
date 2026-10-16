test_that("add_background_peaks errors when peak_set has no gc column", {
  proj <- create_test_project_with_peaks()   # no gc populated
  expect_error(
    add_background_peaks(proj, method = "bpcells", verbose = FALSE),
    "gc"
  )
})

test_that("add_background_peaks bpcells path produces peak x n_iter integer matrix", {
  proj <- create_test_project_with_peaks()
  set.seed(1)
  proj$peak_set$gc  <- runif(nrow(proj$peak_set), 0.3, 0.7)
  proj$peak_set$idx <- seq_len(nrow(proj$peak_set))

  fake_counts <- matrix(rpois(nrow(proj$peak_set) * 5, lambda = 3),
                        nrow = nrow(proj$peak_set))
  rownames(fake_counts) <- MarchR:::.peak_set_keys(proj$peak_set)
  colnames(fake_counts) <- paste0("cell", seq_len(5))
  proj$datasets[[1]]$matrices[["PeakMatrix"]] <-
    BPCells::write_matrix_memory(as(fake_counts, "IterableMatrix"))

  proj <- add_background_peaks(proj, method = "bpcells",
                                n_iterations = 5L, seed = 1L, verbose = FALSE)

  bgd <- get_background_peaks(proj)
  expect_true(is.matrix(bgd))
  expect_equal(dim(bgd), c(nrow(proj$peak_set), 5L))
  expect_true(is.integer(bgd))
  for (i in seq_len(nrow(bgd))) {
    expect_false(i %in% bgd[i, ])
  }
})

test_that("add_background_peaks rejects unknown method", {
  proj <- create_test_project_with_peaks()
  proj$peak_set$gc <- runif(nrow(proj$peak_set))
  expect_error(
    add_background_peaks(proj, method = "bogus", verbose = FALSE)
  )
})

test_that("add_background_peaks respects seed for bpcells path", {
  proj <- create_test_project_with_peaks()
  set.seed(7)
  proj$peak_set$gc  <- runif(nrow(proj$peak_set))
  proj$peak_set$idx <- seq_len(nrow(proj$peak_set))

  fake_counts <- matrix(rpois(nrow(proj$peak_set) * 5, lambda = 3),
                        nrow = nrow(proj$peak_set))
  rownames(fake_counts) <- MarchR:::.peak_set_keys(proj$peak_set)
  colnames(fake_counts) <- paste0("cell", seq_len(5))
  proj$datasets[[1]]$matrices[["PeakMatrix"]] <-
    BPCells::write_matrix_memory(as(fake_counts, "IterableMatrix"))

  proj_a <- add_background_peaks(proj, method = "bpcells", n_iterations = 5L,
                                  seed = 42L, verbose = FALSE)
  proj_b <- add_background_peaks(proj, method = "bpcells", n_iterations = 5L,
                                  seed = 42L, verbose = FALSE)
  expect_identical(get_background_peaks(proj_a),
                   get_background_peaks(proj_b))
})

test_that("add_background_peaks pairs each peak's depth with its own gc", {
  proj <- create_test_project_shuffled_peaks()
  proj$peak_set$gc <- round(seq(0.30, 0.75, length.out = nrow(proj$peak_set)), 3)

  proj <- add_background_peaks(proj, method = "bpcells", n_iterations = 3L,
                                seed = 1L, verbose = FALSE)

  pm       <- proj$datasets[["dataset_1"]]$matrices[["PeakMatrix"]]
  depth    <- Matrix::rowSums(as.matrix(pm))
  expected <- depth[MarchR:::.peak_set_keys(proj$peak_set)]

  expect_equal(attr(get_background_peaks(proj), "rowData")$rowSums,
               expected, ignore_attr = TRUE)
})

test_that("get_background_peaks returns NULL for unset slot", {
  proj <- create_test_project_with_peaks()
  expect_null(get_background_peaks(proj))
})

test_that("peak_annotation_enrichment returns long tibble with correct columns", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  gr <- GenomicRanges::GRanges(
    "chr1", IRanges::IRanges(start = c(1001000L, 1003000L), end = c(1002000L, 1004000L))
  )
  proj <- add_peak_annotations(proj, gr, name = "TestRegion", verbose = FALSE)

  peak_keys <- MarchR:::.peak_set_keys(proj$peak_set)
  marker_result <- structure(
    list(results = tibble::tibble(
      foreground = "C1",
      feature    = peak_keys[c(2, 4)],
      p_val_adj  = c(0.01, 0.02),
      log2_fc    = c(1.5, 2.0)
    )),
    class = c("MarkerResult", "list")
  )

  result <- peak_annotation_enrichment(
    proj,
    marker_result   = marker_result,
    peak_annotation = "TestRegion",
    cutoff          = "p_val_adj <= 0.1 & log2_fc >= 0.5",
    background      = "all",
    verbose         = FALSE
  )

  expect_s3_class(result, "tbl_df")
  expected_cols <- c("group", "annotation", "compare_freq", "background_freq",
                     "n_compare", "n_background", "enrichment", "mlog10_p", "mlog10_padj")
  expect_true(all(expected_cols %in% colnames(result)))
  expect_equal(nrow(result), 1)
  expect_equal(result$group[1], "C1")
})

test_that("peak_annotation_enrichment errors on missing annotation", {
  proj <- create_test_project_with_peaks()
  fake_marker <- structure(list(results = tibble::tibble()),
                           class = c("MarkerResult", "list"))
  expect_error(
    peak_annotation_enrichment(proj, fake_marker, "Nonexistent", verbose = FALSE),
    "not found"
  )
})

test_that("custom_enrichment runs against arbitrary foreground GRanges", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  gr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1001000L, 1002500L))
  proj <- add_peak_annotations(proj, gr, name = "T", verbose = FALSE)

  fg_ranges <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1001500L, 1002000L))
  out <- custom_enrichment(proj, ranges = fg_ranges, peak_annotation = "T",
                            background = "all")
  expect_s3_class(out, "tbl_df")
  expect_true("mlog10_p" %in% colnames(out))
})

test_that("plot_enrichment_heatmap returns ComplexHeatmap when populated", {
  skip_if_not_installed("ComplexHeatmap")
  enrichment <- tibble::tibble(
    group       = rep(c("C1", "C2", "C3"), each = 4),
    annotation  = rep(c("TFA", "TFB", "TFC", "TFD"), 3),
    enrichment  = runif(12, 0.5, 5),
    mlog10_p    = runif(12, 0, 20),
    mlog10_padj = runif(12, 0, 15)
  )
  hm <- plot_enrichment_heatmap(enrichment, n = 4)
  expect_true(inherits(hm, "Heatmap") || inherits(hm, "HeatmapList") ||
              inherits(hm, "ggplot"))
})

analytic_enrichment_fixture <- function(method = "betterChromVAR", ...) {
  proj <- background_reference_fixture()
  proj$peak_set$idx <- seq_len(nrow(proj$peak_set))
  gr <- GenomicRanges::GRangesList(
    M1 = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000)),
    M2 = GenomicRanges::GRanges("chr2", IRanges::IRanges(2000000, 2003000))
  )
  proj <- add_peak_annotations(proj, gr, name = "TestMotif", verbose = FALSE)
  if (method == "betterChromVAR") {
    add_background_peaks(proj, method = "betterChromVAR", bin_size = 6L, w = 0.75, verbose = FALSE, ...)
  } else {
    add_background_peaks(proj, method = method, verbose = FALSE, ...)
  }
}

test_that("custom_enrichment accepts an analytic bin background", {
  skip_if_not_installed("GenomicRanges")
  proj <- analytic_enrichment_fixture()

  ranges <- GenomicRanges::GRanges(
    proj$peak_set$chr[1:5],
    IRanges::IRanges(proj$peak_set$start[1:5], proj$peak_set$end[1:5])
  )
  res <- custom_enrichment(
    proj, ranges, peak_annotation = "TestMotif",
    background = "background_peaks", verbose = FALSE
  )
  expect_gt(nrow(res), 0)
  expect_true("mlog10_p" %in% colnames(res))
  expect_gt(length(res$mlog10_p), 0)
  expect_true(all(is.finite(res$mlog10_p)))
})

test_that("peak_annotation_enrichment accepts an analytic bin background", {
  skip_if_not_installed("GenomicRanges")
  proj <- analytic_enrichment_fixture()

  peak_keys <- MarchR:::.peak_set_keys(proj$peak_set)
  marker_result <- structure(
    list(results = tibble::tibble(
      foreground = "C1",
      feature    = peak_keys[c(2, 4)],
      p_val_adj  = c(0.01, 0.02),
      log2_fc    = c(1.5, 2.0)
    )),
    class = c("MarkerResult", "list")
  )

  res <- peak_annotation_enrichment(
    proj, marker_result = marker_result, peak_annotation = "TestMotif",
    cutoff = "p_val_adj <= 0.1 & log2_fc >= 0.5",
    background = "background_peaks", verbose = FALSE
  )
  expect_gt(nrow(res), 0)
  expect_true("mlog10_p" %in% colnames(res))
  expect_gt(length(res$mlog10_p), 0)
  expect_true(all(is.finite(res$mlog10_p)))
})

test_that("enrichment accepts a sampled matrix background unchanged", {
  skip_if_not_installed("GenomicRanges")
  proj <- analytic_enrichment_fixture("bpcells", n_iterations = 5L)
  expect_true(is.matrix(get_background_peaks(proj)))

  ranges <- GenomicRanges::GRanges(
    proj$peak_set$chr[1:5],
    IRanges::IRanges(proj$peak_set$start[1:5], proj$peak_set$end[1:5])
  )
  res <- custom_enrichment(
    proj, ranges, peak_annotation = "TestMotif",
    background = "background_peaks"
  )
  expect_gt(nrow(res), 0)
  expect_true("mlog10_p" %in% colnames(res))
  expect_gt(length(res$mlog10_p), 0)
  expect_true(all(is.finite(res$mlog10_p)))
})

test_that("analytic background expands to the requested n_iterations", {
  skip_if_not_installed("GenomicRanges")
  proj <- analytic_enrichment_fixture(n_iterations = 11L)
  expect_equal(ncol(MarchR:::.background_peak_indices(get_background_peaks(proj))), 11L)
  expect_equal(ncol(MarchR:::.background_peak_indices(get_background_peaks(proj), 3L)), 3L)
})
