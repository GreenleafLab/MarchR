test_that("add_deviations_matrix errors when peak_annotation missing", {
  proj <- create_test_project_with_peaks()
  expect_error(
    add_deviations_matrix(proj, peak_annotation = "Nonexistent", verbose = FALSE),
    "not found"
  )
})

test_that("add_deviations_matrix errors when background_peaks not computed", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  gr <- GenomicRanges::GRanges(
    "chr1", IRanges::IRanges(start = c(1001000L), end = c(1002000L))
  )
  proj <- add_peak_annotations(proj, gr, name = "T", verbose = FALSE)
  expect_error(
    add_deviations_matrix(proj, peak_annotation = "T", verbose = FALSE),
    "background_peaks|add_background_peaks"
  )
})

test_that("add_deviations_matrix produces motif x cell BPCells matrices", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  set.seed(1)
  n_peaks <- nrow(proj$peak_set)
  proj$peak_set$gc  <- runif(n_peaks, 0.3, 0.7)
  proj$peak_set$idx <- seq_len(n_peaks)

  n_cells <- 8L
  fake_counts <- matrix(rpois(n_peaks * n_cells, lambda = 5),
                        nrow = n_peaks, ncol = n_cells)
  rownames(fake_counts) <- MarchR:::.peak_set_keys(proj$peak_set)
  colnames(fake_counts) <- paste0("cell", seq_len(n_cells))
  proj$datasets[[1]]$matrices[["PeakMatrix"]] <-
    BPCells::write_matrix_memory(as(fake_counts, "IterableMatrix"))

  gr <- GenomicRanges::GRangesList(
    M1 = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000)),
    M2 = GenomicRanges::GRanges("chr2", IRanges::IRanges(2000000, 2003000)),
    M3 = GenomicRanges::GRanges("chr1", IRanges::IRanges(1001000, 1004000))
  )
  proj <- add_peak_annotations(proj, gr, name = "TestMotif", verbose = FALSE)
  proj <- add_background_peaks(proj, method = "bpcells",
                                n_iterations = 5L, seed = 1L, verbose = FALSE)

  proj <- add_deviations_matrix(
    proj, peak_annotation = "TestMotif",
    matrix_name = "TestMotif", verbose = FALSE
  )

  ds <- proj$datasets[[1]]
  expect_true("TestMotifDeviations" %in% names(ds$matrices))
  expect_true("TestMotifZScore" %in% names(ds$matrices))

  dev_mat <- ds$matrices[["TestMotifDeviations"]]
  z_mat   <- ds$matrices[["TestMotifZScore"]]
  expect_equal(nrow(dev_mat), 3L)
  expect_equal(ncol(dev_mat), n_cells)
  expect_equal(dim(z_mat), dim(dev_mat))
})

test_that("add_deviations_matrix matches reference computation on tiny case", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  n_peaks <- nrow(proj$peak_set)

  set.seed(42)
  proj$peak_set$gc  <- runif(n_peaks, 0.3, 0.7)
  proj$peak_set$idx <- seq_len(n_peaks)

  n_cells <- 5L
  fake_counts <- matrix(rpois(n_peaks * n_cells, lambda = 5),
                        nrow = n_peaks, ncol = n_cells)
  rownames(fake_counts) <- MarchR:::.peak_set_keys(proj$peak_set)
  colnames(fake_counts) <- paste0("cell", seq_len(n_cells))
  proj$datasets[[1]]$matrices[["PeakMatrix"]] <-
    BPCells::write_matrix_memory(as(fake_counts, "IterableMatrix"))

  gr <- GenomicRanges::GRangesList(
    A = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000)),
    B = GenomicRanges::GRanges("chr2", IRanges::IRanges(2000000, 2003000))
  )
  proj <- add_peak_annotations(proj, gr, name = "Ref", verbose = FALSE)
  proj <- add_background_peaks(proj, method = "bpcells",
                                n_iterations = 3L, seed = 1L, verbose = FALSE)
  proj <- add_deviations_matrix(proj, peak_annotation = "Ref",
                                 matrix_name = "Ref", verbose = FALSE)

  # Hand-roll reference computation in dense form
  M <- as.matrix(get_matches(proj, "Ref"))
  C <- as.matrix(proj$datasets[[1]]$matrices[["PeakMatrix"]])
  B <- get_background_peaks(proj)

  peak_sums   <- rowSums(C)
  cell_depth  <- colSums(C)
  expectation <- peak_sums / sum(peak_sums)

  observed <- t(M) %*% C
  motif_exp_per_peak <- as.numeric(t(M) %*% expectation)
  expected <- outer(motif_exp_per_peak, cell_depth)
  obs_dev  <- (observed - expected) / expected

  mean_acc <- matrix(0, nrow = ncol(M), ncol = ncol(C))
  m2_acc   <- matrix(0, nrow = ncol(M), ncol = ncol(C))
  for (k in seq_len(ncol(B))) {
    M_k <- matrix(0, nrow(M), ncol(M))
    for (p in seq_len(nrow(M))) M_k[B[p, k], ] <- M_k[B[p, k], ] + M[p, ]
    obs_k <- t(M_k) %*% C
    motif_exp_k <- as.numeric(t(M_k) %*% expectation)
    exp_k <- outer(motif_exp_k, cell_depth)
    dev_k <- (obs_k - exp_k) / exp_k

    delta    <- dev_k - mean_acc
    mean_acc <- mean_acc + delta / k
    m2_acc   <- m2_acc   + delta * (dev_k - mean_acc)
  }
  sd_sampled <- sqrt(m2_acc / (ncol(B) - 1))
  ref_dev <- obs_dev - mean_acc
  ref_z   <- ref_dev / sd_sampled

  marchr_dev <- as.matrix(proj$datasets[[1]]$matrices[["RefDeviations"]])
  marchr_z   <- as.matrix(proj$datasets[[1]]$matrices[["RefZScore"]])

  expect_equal(marchr_dev, unname(as.matrix(ref_dev)), tolerance = 1e-6, ignore_attr = TRUE)
  expect_equal(marchr_z,   unname(as.matrix(ref_z)),   tolerance = 1e-6, ignore_attr = TRUE)
})

test_that("add_deviations_matrix aligns match rows with PeakMatrix rows", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_shuffled_peaks()
  proj$peak_set$gc <- round(seq(0.30, 0.75, length.out = nrow(proj$peak_set)), 3)

  gr <- GenomicRanges::GRangesList(
    A = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1002500)),
    B = GenomicRanges::GRanges("chr2", IRanges::IRanges(2000000, 2002500))
  )
  proj <- add_peak_annotations(proj, gr, name = "OrderRef", verbose = FALSE)
  proj <- add_background_peaks(proj, method = "bpcells", n_iterations = 3L,
                                seed = 1L, verbose = FALSE)
  proj <- add_deviations_matrix(proj, peak_annotation = "OrderRef",
                                 matrix_name = "OrderRef", verbose = FALSE)

  # Reference computation with matches re-indexed onto the matrix row order.
  C <- as.matrix(proj$datasets[["dataset_1"]]$matrices[["PeakMatrix"]])
  B <- get_background_peaks(proj)
  M_peakset <- as.matrix(get_matches(proj, "OrderRef"))
  row_map   <- match(rownames(C), rownames(M_peakset))
  M         <- M_peakset[row_map, , drop = FALSE]

  peak_sums   <- rowSums(C)
  cell_depth  <- colSums(C)
  expectation <- peak_sums / sum(peak_sums)

  dev_of <- function(mat) {
    obs <- t(mat) %*% C
    exp <- outer(as.numeric(t(mat) %*% expectation), cell_depth)
    (obs - exp) / exp
  }
  obs_dev <- dev_of(M)

  mean_acc <- matrix(0, nrow = ncol(M), ncol = ncol(C))
  m2_acc   <- matrix(0, nrow = ncol(M), ncol = ncol(C))
  for (k in seq_len(ncol(B))) {
    M_k <- matrix(0, nrow(M_peakset), ncol(M_peakset))
    for (p in seq_len(nrow(M_peakset))) {
      M_k[B[p, k], ] <- M_k[B[p, k], ] + M_peakset[p, ]
    }
    dev_k    <- dev_of(M_k[row_map, , drop = FALSE])
    delta    <- dev_k - mean_acc
    mean_acc <- mean_acc + delta / k
    m2_acc   <- m2_acc + delta * (dev_k - mean_acc)
  }
  ref_dev <- obs_dev - mean_acc
  ref_z   <- ref_dev / sqrt(m2_acc / (ncol(B) - 1))

  expect_equal(as.matrix(proj$datasets[["dataset_1"]]$matrices[["OrderRefDeviations"]]),
               unname(as.matrix(ref_dev)), tolerance = 1e-6, ignore_attr = TRUE)
  expect_equal(as.matrix(proj$datasets[["dataset_1"]]$matrices[["OrderRefZScore"]]),
               unname(as.matrix(ref_z)), tolerance = 1e-6, ignore_attr = TRUE)
})

test_that("get_var_deviations returns ranked tibble", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  set.seed(1)
  n_peaks <- nrow(proj$peak_set)
  proj$peak_set$gc  <- runif(n_peaks, 0.3, 0.7)
  proj$peak_set$idx <- seq_len(n_peaks)

  n_cells <- 10L
  fake_counts <- matrix(rpois(n_peaks * n_cells, lambda = 5),
                        nrow = n_peaks, ncol = n_cells)
  rownames(fake_counts) <- MarchR:::.peak_set_keys(proj$peak_set)
  colnames(fake_counts) <- paste0("cell", seq_len(n_cells))
  proj$datasets[[1]]$matrices[["PeakMatrix"]] <-
    BPCells::write_matrix_memory(as(fake_counts, "IterableMatrix"))

  gr <- GenomicRanges::GRangesList(
    A = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000)),
    B = GenomicRanges::GRanges("chr2", IRanges::IRanges(2000000, 2003000)),
    C = GenomicRanges::GRanges("chr1", IRanges::IRanges(1001000, 1004000))
  )
  proj <- add_peak_annotations(proj, gr, name = "M", verbose = FALSE)
  proj <- add_background_peaks(proj, method = "bpcells",
                                n_iterations = 3L, seed = 1L, verbose = FALSE)
  proj <- add_deviations_matrix(proj, peak_annotation = "M",
                                 matrix_name = "M", verbose = FALSE)

  var_tbl <- get_var_deviations(proj, matrix_name = "M")
  expect_s3_class(var_tbl, "tbl_df")
  expect_true(all(c("name", "variance", "rank") %in% colnames(var_tbl)))
  expect_equal(nrow(var_tbl), 3L)
  expect_equal(var_tbl$rank, 1:3)
  expect_true(all(diff(var_tbl$variance) <= 0))
})

test_that("get_var_deviations errors when no ZScore assay exists", {
  proj <- create_test_project_with_peaks()
  expect_error(
    get_var_deviations(proj, matrix_name = "Nonexistent"),
    "No dataset has assay"
  )
})

test_that("plot_var_deviations returns a ggplot", {
  var_tbl <- tibble::tibble(
    name     = paste0("TF", 1:30),
    variance = sort(runif(30), decreasing = TRUE),
    rank     = 1:30
  )
  p <- plot_var_deviations(var_tbl, n = 10L)
  expect_s3_class(p, "ggplot")
})
