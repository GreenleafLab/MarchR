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

test_that(".bin_background_moments matches brute-force sampling from the same bins", {
  set.seed(1)
  n_peaks <- 600L
  counts  <- matrix(rpois(n_peaks * 2L, lambda = 6), nrow = n_peaks)
  rownames(counts) <- paste0("p", seq_len(n_peaks))
  colnames(counts) <- c("cellA", "cellB")

  row_sums <- rowSums(counts)
  gc       <- runif(n_peaks, 0.3, 0.7)
  bins     <- MarchR:::.background_bins(row_sums, gc, bs = c(8L, 8L), w = 0.5)

  peak_mat <- BPCells::write_matrix_memory(as(counts, "IterableMatrix"))
  moments  <- MarchR:::.bin_background_moments(bins, peak_mat, seq_len(n_peaks))

  expect_identical(dim(moments$e), c(64L, 2L))
  expect_identical(dim(moments$v), c(64L, 2L))
  expect_true(all(moments$v >= 0))

  idx <- MarchR:::.sample_background_peaks(bins, n_iterations = 3000L, seed = 7L)
  occupied <- which(bins$bin_density > 0)
  probe <- occupied[which.max(bins$bin_density[occupied])]
  rows  <- which(bins$peak2bin == probe)
  drawn <- as.vector(idx[rows, ])
  sampled <- counts[drawn, "cellA"]

  expect_equal(unname(moments$e[probe, "cellA"]), mean(sampled), tolerance = 0.05)
  expect_equal(unname(moments$v[probe, "cellA"]), stats::var(sampled), tolerance = 0.10)
})

test_that(".bin_background_moments reproduces the exact sampling-distribution moments", {
  set.seed(2)
  n_peaks <- 800L
  counts  <- matrix(rpois(n_peaks * 2L, lambda = 5) + 1L, nrow = n_peaks)
  rownames(counts) <- paste0("p", seq_len(n_peaks))
  colnames(counts) <- c("cellA", "cellB")

  gc   <- runif(n_peaks, 0.3, 0.7)
  bins <- MarchR:::.background_bins(rowSums(counts), gc, bs = c(6L, 6L), w = 0.75)

  peak_mat <- BPCells::write_matrix_memory(as(counts, "IterableMatrix"))
  moments  <- MarchR:::.bin_background_moments(bins, peak_mat, seq_len(n_peaks))

  # Exact enumeration over Pr(peak p | bin b) = bin_probs[b, bin(p)]; must match to 1e-8.
  occ <- which(bins$bin_density > 0)
  ref <- vapply(occ, function(b) {
    p  <- as.numeric(bins$bin_probs[b, bins$peak2bin])
    p  <- p / sum(p)
    mu <- sum(p * counts[, "cellA"])
    c(mu = mu, vr = sum(p * (counts[, "cellA"] - mu)^2))
  }, numeric(2))

  expect_equal(unname(moments$e[occ, "cellA"]), ref["mu", ], tolerance = 1e-8)
  expect_equal(unname(moments$v[occ, "cellA"]), ref["vr", ], tolerance = 1e-8)
})

test_that(".bin_background_moments gathers bins through row_map, not by position", {
  set.seed(3)
  n_peaks <- 400L
  counts  <- matrix(rpois(n_peaks * 2L, lambda = 6), nrow = n_peaks)
  rownames(counts) <- paste0("p", seq_len(n_peaks))
  colnames(counts) <- c("cellA", "cellB")

  gc   <- runif(n_peaks, 0.3, 0.7)
  bins <- MarchR:::.background_bins(rowSums(counts), gc, bs = c(8L, 8L), w = 0.5)

  ident <- MarchR:::.bin_background_moments(
    bins,
    BPCells::write_matrix_memory(as(counts, "IterableMatrix")),
    seq_len(n_peaks)
  )

  # row_map = perm must recover the same bins, so the moments are unchanged.
  perm <- sample(n_peaks)
  permuted <- MarchR:::.bin_background_moments(
    bins,
    BPCells::write_matrix_memory(as(counts[perm, ], "IterableMatrix")),
    perm
  )

  expect_equal(unname(permuted$e), unname(ident$e))
  expect_equal(unname(permuted$v), unname(ident$v))
})

test_that(".deviations_analytic returns finite motif x cell deviations and z", {
  set.seed(3)
  n_peaks <- 400L
  n_cells <- 5L
  counts  <- matrix(rpois(n_peaks * n_cells, lambda = 6), nrow = n_peaks)
  rownames(counts) <- paste0("p", seq_len(n_peaks))
  colnames(counts) <- paste0("cell", seq_len(n_cells))

  row_sums <- rowSums(counts)
  gc       <- runif(n_peaks, 0.3, 0.7)
  bins     <- MarchR:::.background_bins(row_sums, gc, bs = c(8L, 8L), w = 0.5)
  peak_mat <- BPCells::write_matrix_memory(as(counts, "IterableMatrix"))

  matches <- Matrix::sparseMatrix(
    i = c(1:80, 150:200), j = c(rep(1L, 80), rep(2L, 51)), x = 1,
    dims = c(n_peaks, 2L),
    dimnames = list(rownames(counts), c("M1", "M2"))
  )

  expectation <- row_sums / sum(row_sums)
  cell_depth  <- colSums(counts)
  out <- MarchR:::.deviations_analytic(
    bins, matches, peak_mat, seq_len(n_peaks), expectation, cell_depth
  )

  expect_identical(dim(out$deviations), c(2L, n_cells))
  expect_identical(dim(out$z), c(2L, n_cells))
  expect_true(all(is.finite(out$deviations)))
  expect_true(all(is.finite(out$z)))
  expect_identical(rownames(out$z), c("M1", "M2"))
  expect_identical(colnames(out$z), colnames(counts))

  moments    <- MarchR:::.bin_background_moments(bins, peak_mat, seq_len(n_peaks))
  bm         <- Matrix::sparseMatrix(
    i = bins$peak2bin, j = seq_len(n_peaks), x = rep(1, n_peaks),
    dims = c(length(bins$bin_density), n_peaks)
  )
  motif_bins <- Matrix::t(bm %*% methods::as(matches, "dgCMatrix"))
  observed   <- as.matrix(Matrix::t(matches) %*% counts)
  bg_exp     <- as.matrix(motif_bins %*% moments$e)
  global_exp <- as.numeric(Matrix::t(matches) %*% expectation)

  expect_equal(
    unname(out$deviations),
    unname((observed - bg_exp) / outer(global_exp, cell_depth))
  )

  perm <- sample(n_peaks)
  permuted <- MarchR:::.deviations_analytic(
    bins,
    matches[perm, , drop = FALSE],
    BPCells::write_matrix_memory(as(counts[perm, ], "IterableMatrix")),
    perm,
    expectation[perm],
    cell_depth
  )
  expect_equal(unname(permuted$z), unname(out$z))
  expect_equal(unname(permuted$deviations), unname(out$deviations))
})

test_that("analytic z tracks the sampled z on the same bins", {
  set.seed(4)
  n_peaks <- 500L
  n_cells <- 12L
  counts  <- matrix(rpois(n_peaks * n_cells, lambda = 8), nrow = n_peaks)
  rownames(counts) <- paste0("p", seq_len(n_peaks))
  colnames(counts) <- paste0("cell", seq_len(n_cells))

  row_sums <- rowSums(counts)
  gc       <- runif(n_peaks, 0.3, 0.7)
  bins     <- MarchR:::.background_bins(row_sums, gc, bs = c(8L, 8L), w = 0.5)
  peak_mat <- BPCells::write_matrix_memory(as(counts, "IterableMatrix"))

  motif_peaks <- lapply(1:4, function(k) sample(n_peaks, 60))
  matches <- Matrix::sparseMatrix(
    i = unlist(motif_peaks),
    j = rep(1:4, each = 60), x = 1,
    dims = c(n_peaks, 4L),
    dimnames = list(rownames(counts), paste0("M", 1:4))
  )

  expectation <- row_sums / sum(row_sums)
  cell_depth  <- colSums(counts)
  analytic <- MarchR:::.deviations_analytic(
    bins, matches, peak_mat, seq_len(n_peaks), expectation, cell_depth
  )

  # Monte Carlo estimate of the same count-residual z.
  idx <- MarchR:::.sample_background_peaks(bins, n_iterations = 400L, seed = 11L)
  observed <- as.matrix(Matrix::t(matches) %*% counts)
  sampled_z <- matrix(0, nrow = 4L, ncol = n_cells)
  for (m in 1:4) {
    rows <- motif_peaks[[m]]
    sums <- vapply(seq_len(ncol(idx)), function(k) {
      colSums(counts[idx[rows, k], , drop = FALSE])
    }, numeric(n_cells))
    sampled_z[m, ] <- (observed[m, ] - rowMeans(sums)) /
                        apply(sums, 1, stats::sd)
  }

  # Signal-free motifs attenuate the OLS slope, hence the wide band.
  expect_gt(stats::cor(as.vector(analytic$z), as.vector(sampled_z)), 0.9)
  slope <- stats::coef(
    stats::lm(as.vector(sampled_z) ~ 0 + as.vector(analytic$z))
  )[[1]]
  expect_gt(slope, 0.8)
  expect_lt(slope, 1.25)
})

test_that("analytic z preserves the get_var_deviations motif ranking", {
  # A per-motif scale offset would reorder the variance ranking despite high correlation.
  set.seed(5)
  n_peaks <- 1200L
  n_cells <- 24L
  n_motif <- 12L
  lambda  <- rlnorm(n_peaks, 0.3, 1.0)
  depth   <- runif(n_cells, 0.6, 1.8)

  sizes       <- rep(c(40L, 120L, 300L), length.out = n_motif)
  motif_peaks <- lapply(sizes, function(s) sample(n_peaks, s))
  matches <- Matrix::sparseMatrix(
    i = unlist(motif_peaks), j = rep(seq_len(n_motif), sizes), x = 1,
    dims = c(n_peaks, n_motif),
    dimnames = list(paste0("p", seq_len(n_peaks)), paste0("M", seq_len(n_motif)))
  )

  # Motifs 1-4 carry real group-specific signal; the rest are null.
  grp  <- rep(1:2, each = n_cells / 2)
  mult <- matrix(1, n_peaks, n_cells)
  for (m in 1:2) mult[motif_peaks[[m]], grp == 1] <- 2.0
  for (m in 3:4) mult[motif_peaks[[m]], grp == 2] <- 2.0
  counts <- matrix(
    rpois(n_peaks * n_cells, outer(lambda, depth) * mult),
    nrow = n_peaks, ncol = n_cells,
    dimnames = list(rownames(matches), paste0("c", seq_len(n_cells)))
  )

  row_sums    <- rowSums(counts) + 1
  gc          <- pmin(pmax(rnorm(n_peaks, 0.5, 0.08), 0.05), 0.95)
  bins        <- MarchR:::.background_bins(row_sums, gc, bs = c(12L, 12L), w = 0.4)
  peak_mat    <- BPCells::write_matrix_memory(as(counts, "IterableMatrix"))
  expectation <- row_sums / sum(row_sums)
  cell_depth  <- colSums(counts)

  analytic <- MarchR:::.deviations_analytic(
    bins, matches, peak_mat, seq_len(n_peaks), expectation, cell_depth
  )

  # Sampled ratio z.
  idx <- MarchR:::.sample_background_peaks(bins, n_iterations = 200L, seed = 9L)
  obs_0    <- as.matrix(Matrix::t(matches) %*% counts)
  exp_0    <- outer(as.numeric(Matrix::t(matches) %*% expectation), cell_depth)
  dev_0    <- (obs_0 - exp_0) / exp_0
  mean_acc <- matrix(0, n_motif, n_cells)
  m2_acc   <- mean_acc
  for (k in seq_len(ncol(idx))) {
    M_k <- Matrix::sparseMatrix(
      i = idx[unlist(motif_peaks), k], j = rep(seq_len(n_motif), sizes), x = 1,
      dims = c(n_peaks, n_motif)
    )
    exp_k   <- outer(as.numeric(Matrix::t(M_k) %*% expectation), cell_depth)
    dev_k   <- (as.matrix(Matrix::t(M_k) %*% counts) - exp_k) / exp_k
    delta    <- dev_k - mean_acc
    mean_acc <- mean_acc + delta / k
    m2_acc   <- m2_acc + delta * (dev_k - mean_acc)
  }
  sampled_z <- (dev_0 - mean_acc) / sqrt(m2_acc / (ncol(idx) - 1))

  v_anal <- apply(analytic$z, 1, stats::var)
  v_samp <- apply(sampled_z,  1, stats::var)

  expect_gt(stats::cor(rank(-v_anal), rank(-v_samp), method = "spearman"), 0.9)
  expect_setequal(head(order(-v_anal), 4L), 1:4)
  expect_setequal(head(order(-v_samp), 4L), 1:4)
})

test_that("analytic z uses the background variance, not its mean", {
  set.seed(6)
  n_peaks <- 500L
  n_cells <- 12L
  # Overdispersed (var 72, mean 8): a z built from the mean would be about 3x off.
  counts <- matrix(rnbinom(n_peaks * n_cells, mu = 8, size = 1), nrow = n_peaks)
  rownames(counts) <- paste0("p", seq_len(n_peaks))
  colnames(counts) <- paste0("cell", seq_len(n_cells))

  row_sums <- rowSums(counts) + 1
  gc       <- runif(n_peaks, 0.3, 0.7)
  bins     <- MarchR:::.background_bins(row_sums, gc, bs = c(8L, 8L), w = 0.5)
  peak_mat <- BPCells::write_matrix_memory(as(counts, "IterableMatrix"))

  motif_peaks <- lapply(1:4, function(k) sample(n_peaks, 60))
  matches <- Matrix::sparseMatrix(
    i = unlist(motif_peaks), j = rep(1:4, each = 60), x = 1,
    dims = c(n_peaks, 4L),
    dimnames = list(rownames(counts), paste0("M", 1:4))
  )

  expectation <- row_sums / sum(row_sums)
  cell_depth  <- colSums(counts)
  analytic <- MarchR:::.deviations_analytic(
    bins, matches, peak_mat, seq_len(n_peaks), expectation, cell_depth
  )

  idx <- MarchR:::.sample_background_peaks(bins, n_iterations = 400L, seed = 13L)
  observed <- as.matrix(Matrix::t(matches) %*% counts)
  sampled_z <- matrix(0, nrow = 4L, ncol = n_cells)
  for (m in 1:4) {
    rows <- motif_peaks[[m]]
    sums <- vapply(seq_len(ncol(idx)), function(k) {
      colSums(counts[idx[rows, k], , drop = FALSE])
    }, numeric(n_cells))
    sampled_z[m, ] <- (observed[m, ] - rowMeans(sums)) / apply(sums, 1, stats::sd)
  }

  slope <- stats::coef(
    stats::lm(as.vector(sampled_z) ~ 0 + as.vector(analytic$z))
  )[[1]]
  expect_gt(slope, 0.8)
  expect_lt(slope, 1.25)
})

test_that("add_deviations_matrix runs end to end on an analytic background", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  proj$dir <- withr::local_tempdir()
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
  proj <- add_background_peaks(proj, method = "betterChromVAR", bin_size = 6L,
                                w = 0.75, verbose = FALSE)
  proj <- add_deviations_matrix(proj, peak_annotation = "TestMotif",
                                 matrix_name = "AnalyticMotif", verbose = FALSE)

  ds <- proj$datasets[[1]]
  expect_true("AnalyticMotifDeviations" %in% names(ds$matrices))
  expect_true("AnalyticMotifZScore" %in% names(ds$matrices))
  expect_equal(dim(ds$matrices[["AnalyticMotifZScore"]]), c(3L, n_cells))
  expect_true(all(is.finite(as.matrix(ds$matrices[["AnalyticMotifZScore"]]))))
})

test_that("analytic backgrounds bypass the two-iteration requirement", {
  skip_if_not_installed("GenomicRanges")
  proj <- background_reference_fixture()
  proj$dir <- withr::local_tempdir()
  proj$peak_set$idx <- seq_len(nrow(proj$peak_set))

  gr <- GenomicRanges::GRangesList(
    M1 = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000)),
    M2 = GenomicRanges::GRanges("chr2", IRanges::IRanges(2000000, 2003000))
  )
  proj <- add_peak_annotations(proj, gr, name = "BypassMotif", verbose = FALSE)
  proj <- add_background_peaks(proj, method = "betterChromVAR", bin_size = 6L,
                                w = 0.75, verbose = FALSE)

  # Bin backgrounds have no iteration axis, so the two-iteration check must not apply.
  expect_no_error(
    proj <- add_deviations_matrix(proj, peak_annotation = "BypassMotif",
                                   matrix_name = "BypassMotif", verbose = FALSE)
  )
  expect_true("BypassMotifZScore" %in% names(proj$datasets[[1]]$matrices))
})

test_that("add_deviations_matrix rejects cells with zero peak counts", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  proj$dir <- withr::local_tempdir()
  set.seed(1)
  n_peaks <- nrow(proj$peak_set)
  proj$peak_set$gc  <- runif(n_peaks, 0.3, 0.7)
  proj$peak_set$idx <- seq_len(n_peaks)

  fake_counts <- matrix(rpois(n_peaks * 8L, lambda = 5), nrow = n_peaks, ncol = 8L)
  fake_counts[, 3] <- 0
  rownames(fake_counts) <- MarchR:::.peak_set_keys(proj$peak_set)
  colnames(fake_counts) <- paste0("cell", seq_len(8L))
  proj$datasets[[1]]$matrices[["PeakMatrix"]] <-
    BPCells::write_matrix_memory(as(fake_counts, "IterableMatrix"))

  gr <- GenomicRanges::GRangesList(
    M1 = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000)),
    M2 = GenomicRanges::GRanges("chr2", IRanges::IRanges(2000000, 2003000))
  )
  proj <- add_peak_annotations(proj, gr, name = "TestMotif", verbose = FALSE)
  proj <- add_background_peaks(proj, method = "bpcells", n_iterations = 3L,
                                seed = 1L, verbose = FALSE)
  expect_error(
    add_deviations_matrix(proj, peak_annotation = "TestMotif", verbose = FALSE),
    "has 1 cell with zero peak counts"
  )

  # Both paths divide by cell depth, so the guard must sit before the branch.
  pa <- add_background_peaks(proj, method = "betterChromVAR", bin_size = 6L,
                              w = 0.75, overwrite = TRUE, verbose = FALSE)
  expect_s3_class(get_background_peaks(pa), "MarchRBinBackground")
  expect_error(
    add_deviations_matrix(pa, peak_annotation = "TestMotif", matrix_name = "ZdAn",
                          verbose = FALSE),
    "has 1 cell with zero peak counts"
  )
})

test_that("add_deviations_matrix gives the same result from a row-major PeakMatrix", {
  skip_if_not_installed("GenomicRanges")
  make_proj <- function(row_major) {
    proj <- create_test_project_with_peaks()
    proj$dir <- withr::local_tempdir(.local_envir = parent.frame())
    set.seed(1)
    n_peaks <- nrow(proj$peak_set)
    proj$peak_set$gc  <- runif(n_peaks, 0.3, 0.7)
    proj$peak_set$idx <- seq_len(n_peaks)
    fake_counts <- matrix(rpois(n_peaks * 8L, lambda = 5) + 1L, nrow = n_peaks, ncol = 8L)
    rownames(fake_counts) <- MarchR:::.peak_set_keys(proj$peak_set)
    colnames(fake_counts) <- paste0("cell", seq_len(8L))
    mat <- if (row_major) {
      t(BPCells::write_matrix_memory(as(t(fake_counts), "IterableMatrix")))
    } else {
      BPCells::write_matrix_memory(as(fake_counts, "IterableMatrix"))
    }
    expect_identical(BPCells::storage_order(mat), if (row_major) "row" else "col")
    proj$datasets[[1]]$matrices[["PeakMatrix"]] <- mat
    gr <- GenomicRanges::GRangesList(
      M1 = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000)),
      M2 = GenomicRanges::GRanges("chr2", IRanges::IRanges(2000000, 2003000))
    )
    add_peak_annotations(proj, gr, name = "TestMotif", verbose = FALSE)
  }
  run <- function(proj, ...) {
    proj <- add_background_peaks(proj, ..., verbose = FALSE)
    add_deviations_matrix(proj, peak_annotation = "TestMotif", verbose = FALSE)
  }
  settings <- list(
    list(method = "betterChromVAR", bin_size = 6L, w = 0.75),
    list(method = "bpcells", n_iterations = 3L, seed = 1L)
  )
  for (args in settings) {
    col <- do.call(run, c(list(make_proj(FALSE)), args))
    row_proj <- make_proj(TRUE)
    row <- do.call(run, c(list(row_proj), args))
    for (nm in c("TestMotifDeviations", "TestMotifZScore")) {
      expect_identical(
        as.matrix(row$datasets[[1]]$matrices[[nm]]),
        as.matrix(col$datasets[[1]]$matrices[[nm]])
      )
    }
    expect_identical(
      BPCells::storage_order(row$datasets[[1]]$matrices[["PeakMatrix"]]), "row"
    )
    expect_length(list.files(row$dir, pattern = "^deviations_"), 0L)
  }
})

test_that("add_deviations_matrix gives the same result in chunks of cells", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  proj$dir <- withr::local_tempdir()
  set.seed(1)
  n_peaks <- nrow(proj$peak_set)
  proj$peak_set$gc  <- runif(n_peaks, 0.3, 0.7)
  proj$peak_set$idx <- seq_len(n_peaks)
  fake_counts <- matrix(rpois(n_peaks * 8L, lambda = 5) + 1L, nrow = n_peaks, ncol = 8L)
  rownames(fake_counts) <- MarchR:::.peak_set_keys(proj$peak_set)
  colnames(fake_counts) <- paste0("cell", seq_len(8L))
  proj$datasets[[1]]$matrices[["PeakMatrix"]] <-
    BPCells::write_matrix_memory(as(fake_counts, "IterableMatrix"))
  gr <- GenomicRanges::GRangesList(
    M1 = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000)),
    M2 = GenomicRanges::GRanges("chr2", IRanges::IRanges(2000000, 2003000))
  )
  proj <- add_peak_annotations(proj, gr, name = "TestMotif", verbose = FALSE)

  settings <- list(
    list(method = "betterChromVAR", bin_size = 6L, w = 0.75),
    list(method = "bpcells", n_iterations = 3L, seed = 1L)
  )
  for (args in settings) {
    p <- do.call(add_background_peaks,
                 c(list(proj), args, list(overwrite = TRUE, verbose = FALSE)))
    whole <- add_deviations_matrix(p, "TestMotif", matrix_name = "Whole",
                                   overwrite = TRUE, verbose = FALSE)
    msgs <- .strip_log(capture_messages(
      add_deviations_matrix(p, "TestMotif", matrix_name = "Progress", chunk_size = 3L,
                            overwrite = TRUE, verbose = TRUE)
    ))
    expect_match(msgs, "Cells 1-3 of 8", all = FALSE)
    for (size in c(3L, 7L)) {
      chunked <- add_deviations_matrix(p, "TestMotif", matrix_name = "Chunked",
                                       chunk_size = size, overwrite = TRUE, verbose = FALSE)
      for (out in c("Deviations", "ZScore")) {
        expect_identical(
          as.matrix(chunked$datasets[[1]]$matrices[[paste0("Chunked", out)]]),
          as.matrix(whole$datasets[[1]]$matrices[[paste0("Whole", out)]])
        )
      }
    }
    expect_length(list.files(p$dir, pattern = "^deviations_"), 0L)
  }
})

deviations_fixture <- function(env = parent.frame()) {
  proj <- background_reference_fixture()
  withr::defer(unlink(proj$dir, recursive = TRUE), envir = env)
  gr <- GenomicRanges::GRangesList(
    A = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1002500)),
    B = GenomicRanges::GRanges("chr2", IRanges::IRanges(2000000, 2002500))
  )
  add_peak_annotations(proj, gr, name = "Test", verbose = FALSE)
}

test_that("add_deviations_matrix checks every dataset for outputs before writing any", {
  skip_if_not_installed("GenomicRanges")
  proj <- deviations_fixture()
  proj <- add_background_peaks(proj, method = "bpcells", n_iterations = 3L, verbose = FALSE)

  second <- add_deviations_matrix(proj, "Test", dataset_names = "dataset_2", verbose = FALSE)
  expect_error(
    add_deviations_matrix(second, "Test", verbose = FALSE),
    "already exists on dataset 'dataset_2'"
  )
  expect_false(dir.exists(file.path(proj$dir, "datasets", "dataset_1")))

  both <- add_deviations_matrix(second, "Test", dataset_names = "dataset_1", verbose = FALSE)
  expect_true(all(c("TestDeviations", "TestZScore") %in% names(both$datasets$dataset_1$matrices)))
})

test_that("add_deviations_matrix rejects unknown or repeated datasets before writing any", {
  skip_if_not_installed("GenomicRanges")
  proj <- deviations_fixture()
  proj <- add_background_peaks(proj, method = "bpcells", n_iterations = 3L, verbose = FALSE)

  expect_error(
    add_deviations_matrix(proj, "Test", dataset_names = c("dataset_1", "nope"), verbose = FALSE),
    "Dataset(s) 'nope' not found or without a PeakMatrix.", fixed = TRUE
  )
  expect_error(
    add_deviations_matrix(proj, "Test", dataset_names = c("dataset_1", "dataset_1"), verbose = FALSE),
    "must not contain duplicates"
  )
  expect_false(dir.exists(file.path(proj$dir, "datasets")))
})

test_that("add_deviations_matrix checks every dataset's rows and depths before writing any", {
  skip_if_not_installed("GenomicRanges")
  proj <- deviations_fixture()
  zeroed <- proj
  zeroed$datasets[[2]]$matrices$PeakMatrix <- BPCells::multiply_cols(
    proj$datasets[[2]]$matrices$PeakMatrix, c(0, rep(1, 5))
  )
  zeroed <- add_background_peaks(zeroed, method = "bpcells", n_iterations = 3L, verbose = FALSE)
  expect_error(
    add_deviations_matrix(zeroed, "Test", verbose = FALSE),
    "Dataset 'dataset_2' has 1 cell with zero peak counts."
  )
  expect_false(dir.exists(file.path(proj$dir, "datasets", "dataset_1")))

  # A dataset outside the background reference is only checked by the deviations pass.
  trimmed <- deviations_fixture()
  trimmed <- add_background_peaks(trimmed, method = "bpcells", n_iterations = 3L,
                                  dataset_names = "dataset_1", verbose = FALSE)
  trimmed$datasets[[2]]$matrices$PeakMatrix <- trimmed$datasets[[2]]$matrices$PeakMatrix[-1, ]
  expect_error(
    add_deviations_matrix(trimmed, "Test", verbose = FALSE),
    "PeakMatrix rows do not describe the same peaks as the project peak set."
  )
  expect_false(dir.exists(file.path(trimmed$dir, "datasets", "dataset_1")))
})

deviations_log_pass <- function(ds, ...) {
  c(sprintf("[%s]", ds), paste0("  ", c(...)), "  Dataset finished [Xs]")
}

test_that("add_deviations_matrix reports each dataset and chunk on a sampled background", {
  skip_if_not_installed("GenomicRanges")
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- deviations_fixture()
  proj <- add_background_peaks(proj, method = "bpcells", n_iterations = 3L, verbose = FALSE)
  run <- function(p, ...) add_deviations_matrix(p, "Test", overwrite = TRUE, ...)
  setup <- "Deviations: 'Test' (2 motifs), 2 datasets, 10 cells, sampled background (3 iterations)"
  checks <- c("Validated background reference (2 datasets) [Xs]", "Measured depth of 10 cells [Xs]")
  wrote <- "Wrote 'TestDeviations' and 'TestZScore' [Xs]"
  finished <- paste0(
    "Deviations finished [Xs]: added assays 'TestDeviations', 'TestZScore' ",
    "to 2 datasets (10 cells)"
  )

  lines <- .strip_log(capture_messages(run(proj, verbose = TRUE)))
  expect_identical(lines, c(
    setup, checks,
    deviations_log_pass("dataset_1", "Computed deviations for 2 motifs x 4 cells [Xs]", wrote),
    deviations_log_pass("dataset_2", "Computed deviations for 2 motifs x 6 cells [Xs]", wrote),
    finished
  ))
  expect_length(lines, 12L)

  lines <- .strip_log(capture_messages(run(proj, chunk_size = 3L, verbose = TRUE)))
  expect_identical(lines, c(
    setup, checks,
    deviations_log_pass(
      "dataset_1", "Cells 1-3 of 4: computed deviations [Xs]",
      "Cells 4-4 of 4: computed deviations [Xs]", wrote
    ),
    deviations_log_pass(
      "dataset_2", "Cells 1-3 of 6: computed deviations [Xs]",
      "Cells 4-6 of 6: computed deviations [Xs]", wrote
    ),
    finished
  ))
  expect_no_message(run(proj, chunk_size = 3L, verbose = FALSE))

  row_major <- proj
  for (ds in names(row_major$datasets)) {
    row_major$datasets[[ds]]$matrices$PeakMatrix <- BPCells::transpose_storage_order(
      row_major$datasets[[ds]]$matrices$PeakMatrix, outdir = file.path(withr::local_tempdir(), ds)
    )
  }
  expect_identical(BPCells::storage_order(row_major$datasets[[1]]$matrices$PeakMatrix), "row")
  lines <- .strip_log(capture_messages(run(row_major, verbose = TRUE)))
  expect_identical(lines, c(
    setup, checks,
    deviations_log_pass(
      "dataset_1", "Transposed PeakMatrix storage order [Xs]",
      "Computed deviations for 2 motifs x 4 cells [Xs]", wrote
    ),
    deviations_log_pass(
      "dataset_2", "Transposed PeakMatrix storage order [Xs]",
      "Computed deviations for 2 motifs x 6 cells [Xs]", wrote
    ),
    finished
  ))
  expect_no_message(run(row_major, verbose = FALSE))
})

test_that("add_deviations_matrix reports an analytic background", {
  skip_if_not_installed("GenomicRanges")
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- deviations_fixture()
  proj <- add_background_peaks(proj, method = "betterChromVAR", bin_size = 6L, w = 0.75,
                               verbose = FALSE)

  lines <- .strip_log(capture_messages(add_deviations_matrix(proj, "Test", verbose = TRUE)))
  wrote <- "Wrote 'TestDeviations' and 'TestZScore' [Xs]"
  expect_identical(lines, c(
    "Deviations: 'Test' (2 motifs), 2 datasets, 10 cells, analytic background (36 bias bins)",
    "Validated background reference (2 datasets) [Xs]",
    "Measured depth of 10 cells [Xs]",
    deviations_log_pass("dataset_1", "Computed deviations for 2 motifs x 4 cells [Xs]", wrote),
    deviations_log_pass("dataset_2", "Computed deviations for 2 motifs x 6 cells [Xs]", wrote),
    paste0(
      "Deviations finished [Xs]: added assays 'TestDeviations', 'TestZScore' ",
      "to 2 datasets (10 cells)"
    )
  ))
  expect_length(lines, 12L)
  expect_no_message(
    add_deviations_matrix(proj, "Test", chunk_size = 3L, overwrite = TRUE, verbose = FALSE)
  )
})

test_that("add_deviations_matrix aborts on existing outputs before logging", {
  skip_if_not_installed("GenomicRanges")
  proj <- deviations_fixture()
  proj <- add_background_peaks(proj, method = "bpcells", n_iterations = 3L, verbose = FALSE)
  done <- add_deviations_matrix(proj, "Test", verbose = FALSE)

  msgs <- character()
  expect_error(
    withCallingHandlers(
      add_deviations_matrix(done, "Test", verbose = TRUE),
      message = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    ),
    "already exists on dataset 'dataset_1'"
  )
  expect_identical(msgs, character(0))
})

test_that("add_deviations_matrix rejects an invalid chunk_size", {
  proj <- create_test_project_with_peaks()
  for (bad in list(0L, -5L, 2.5, "10", c(10L, 20L), NA_integer_, Inf, TRUE)) {
    expect_error(add_deviations_matrix(proj, "TestMotif", chunk_size = bad), "chunk_size")
  }
})
