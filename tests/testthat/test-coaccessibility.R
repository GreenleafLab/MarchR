test_that("new project has NULL co_accessibility and peak2gene_links slots", {
  proj <- MarchRProject()
  expect_null(proj$co_accessibility)
  expect_null(proj$peak2gene_links)
})

test_that("validate_MarchRProject rejects non-data-frame linkage slots", {
  proj <- MarchRProject()
  proj$co_accessibility <- "not a data frame"
  expect_error(validate_MarchRProject(proj), "co_accessibility")

  proj2 <- MarchRProject()
  proj2$peak2gene_links <- 42
  expect_error(validate_MarchRProject(proj2), "peak2gene_links")
})

test_that("validate_MarchRProject accepts data.frame linkage slots", {
  proj <- MarchRProject()
  proj$co_accessibility <- data.frame(queryHits = 1L, subjectHits = 2L, correlation = 0.5)
  proj$peak2gene_links  <- data.frame(idxATAC = 1L, idxRNA = 1L, Correlation = 0.5)
  expect_silent(validate_MarchRProject(proj))
})

test_that("add_co_accessibility finds the injected correlated peak pair", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_linkage_project()
  proj <- add_co_accessibility(proj, embedding_name = "IterativeLSI",
                               k = 20L, knn_iteration = 40L, max_dist = 100000L,
                               seed = 1L, verbose = FALSE)
  ca <- proj$co_accessibility
  expect_s3_class(ca, "data.frame")
  expect_true(all(c("queryHits", "subjectHits", "correlation", "FDR") %in% names(ca)))
  hit <- ca[(ca$queryHits == 1 & ca$subjectHits == 2) |
            (ca$queryHits == 2 & ca$subjectHits == 1), ]
  expect_gt(max(hit$correlation), 0.8)
})

test_that("add_co_accessibility reports each step and its result", {
  skip_if_not_installed("GenomicRanges")
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_test_linkage_project()
  run <- function(verbose) {
    add_co_accessibility(proj, embedding_name = "IterativeLSI", k = 20L, knn_iteration = 40L,
                         seed = 1L, verbose = verbose)
  }

  lines <- .strip_log(capture_messages(res <- run(TRUE)))
  expect_length(lines, 6)
  m <- sub("^Kept ([0-9]+) of 40 KNN groups after overlap pruning \\[Xs\\]$", "\\1", lines[2])
  expect_match(m, "^[0-9]+$")
  expect_identical(lines, c(
    "Co-accessibility: 120 cells on 'IterativeLSI' (5 dims), 10 peaks, max distance 100,000 bp",
    sprintf("Kept %s of 40 KNN groups after overlap pruning [Xs]", m),
    "Found 29 peak pairs within 100,000 bp [Xs]",
    sprintf("Aggregated 10 peaks into %s metacells [Xs]", m),
    "Correlated 29 peak pairs [Xs]",
    "Co-accessibility finished [Xs]: added co_accessibility (29 peak pairs)"
  ))
  expect_identical(nrow(res$co_accessibility), 29L)
  expect_false(any(grepl("HNSW", lines)))
  expect_no_message(run(FALSE))
})

test_that("add_co_accessibility warns and keeps an existing result without logging", {
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_test_linkage_project()
  proj$co_accessibility <- data.frame(queryHits = 1L, subjectHits = 2L, correlation = 0.5)

  expect_no_message(expect_warning(
    res <- add_co_accessibility(proj, embedding_name = "IterativeLSI", verbose = TRUE),
    "co_accessibility already exists; set overwrite = TRUE to recompute.",
    fixed = TRUE
  ))
  expect_identical(res$co_accessibility, proj$co_accessibility)
  expect_warning(add_co_accessibility(proj, verbose = FALSE), "already exists")
})

test_that("add_co_accessibility aligns indices when peak_set order differs from PeakMatrix", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_linkage_project()
  # The two correlated peaks are built as latent*20 at the first two summits;
  # capture their coordinates so we can recover them by identity, not position.
  correlated_starts <- proj$peak_set$start[1:2]

  # Permute peak_set row order without touching the PeakMatrix. On a real
  # project these two orders already differ (PeakMatrix is genomically sorted,
  # peak_set keeps peak-calling order); permuting reproduces that divergence.
  set.seed(99L)
  perm <- sample(nrow(proj$peak_set))
  proj$peak_set <- proj$peak_set[perm, ]
  proj$peak_set$idx <- seq_len(nrow(proj$peak_set))

  proj <- add_co_accessibility(proj, embedding_name = "IterativeLSI",
                               k = 20L, knn_iteration = 40L, max_dist = 100000L,
                               seed = 1L, verbose = FALSE)
  ca <- proj$co_accessibility

  # queryHits/subjectHits index proj$peak_set rows; recover coordinates and
  # assert the strongest link connects the two summit-latent peaks.
  top <- ca[which.max(ca$correlation), ]
  expect_gt(top$correlation, 0.8)
  link_starts <- sort(c(proj$peak_set$start[top$queryHits],
                        proj$peak_set$start[top$subjectHits]))
  expect_equal(link_starts, sort(correlated_starts))
})

test_that("get_co_accessibility filters and returns loops", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_linkage_project()
  proj <- add_co_accessibility(proj, embedding_name = "IterativeLSI",
                               k = 20L, knn_iteration = 40L, seed = 1L, verbose = FALSE)

  df <- get_co_accessibility(proj, cor_cutoff = 0.5, return_loops = FALSE)
  expect_s3_class(df, "data.frame")
  expect_true(all(df$correlation >= 0.5))

  gr <- get_co_accessibility(proj, cor_cutoff = 0.5, return_loops = TRUE)
  expect_s4_class(gr, "GRanges")
  expect_true("value" %in% names(GenomicRanges::mcols(gr)))
})

test_that("get_co_accessibility loops land on correct summits under permutation", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_linkage_project()
  # The two correlated peaks are latent*20 at the first two summits; capture
  # their summit coordinates so we can recover them by identity, not position.
  summits <- as.integer((proj$peak_set$start[1:2] + proj$peak_set$end[1:2]) / 2L)

  # Permute peak_set row order without touching the PeakMatrix, reproducing the
  # divergence between genomically-sorted PeakMatrix and peak-calling order.
  set.seed(99L)
  perm <- sample(nrow(proj$peak_set))
  proj$peak_set <- proj$peak_set[perm, ]
  proj$peak_set$idx <- seq_len(nrow(proj$peak_set))

  proj <- add_co_accessibility(proj, embedding_name = "IterativeLSI",
                               k = 20L, knn_iteration = 40L, max_dist = 100000L,
                               seed = 1L, verbose = FALSE)

  gr <- get_co_accessibility(proj, cor_cutoff = 0.5, resolution = 1L, return_loops = TRUE)
  top <- gr[which.max(gr$value)]
  loop_coords <- sort(c(GenomicRanges::start(top), GenomicRanges::end(top)))
  expect_equal(loop_coords, sort(summits))
})

test_that("get_co_accessibility errors when not computed", {
  proj <- create_test_linkage_project()
  expect_error(get_co_accessibility(proj), "add_co_accessibility")
})

test_that("plot_browser_track renders a co-accessibility loop track", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_linkage_project()
  proj <- add_co_accessibility(proj, embedding_name = "IterativeLSI",
                               k = 20L, knn_iteration = 40L, seed = 1L, verbose = FALSE)
  loops_gr <- get_co_accessibility(proj, cor_cutoff = 0.5, return_loops = TRUE)
  # Coerce to a plain data.frame (chr/start/end avoid GRanges::seqlevels(), which
  # pulls in the optional GenomeInfoDb dependency) while keeping the "value"
  # correlation column trackplot_loop() colors arcs by.
  loops <- data.frame(
    chr   = as.character(GenomicRanges::seqnames(loops_gr)),
    start = GenomicRanges::start(loops_gr),
    end   = GenomicRanges::end(loops_gr),
    value = GenomicRanges::mcols(loops_gr)$value
  )

  # plot_browser_track unconditionally fetches fragments and a group_by column
  # to build per-group tracks, even when tracks = "loop" is the only track
  # requested, so the fixture needs both added before the loop-only smoke test.
  ds_name <- names(proj$datasets)[[1]]
  cell_ids <- cell_names(proj)[[ds_name]]
  frags <- tibble::tibble(
    chr = "chr1",
    start = 1000000L,
    end = 1000002L,
    cell_id = cell_ids
  ) %>% as("IterableFragments")
  proj <- add_fragments(proj, frags, "fragments", dataset_name = ds_name,
                        prefix_cells = FALSE)
  proj <- align_cells(proj)
  proj <- add_cell_metadata_col(
    proj, setNames(rep(c("C1", "C2"), length.out = length(cell_ids)), cell_ids),
    "clusters"
  )

  p <- plot_browser_track(proj, region = "chr1:900000-1200000",
                          tracks = "loop", loops = loops, norm_method = "nCells",
                          loop_color_by = "value", loop_track_label = "Co-Accessibility")
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})
