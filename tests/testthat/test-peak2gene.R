test_that("add_peak2gene_links links gene_1 to its correlated peaks", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_linkage_project()
  proj <- add_peak2gene_links(proj, embedding_name = "IterativeLSI",
                              use_matrix = "GeneIntegrationMatrix",
                              k = 20L, knn_iteration = 40L, max_dist = 250000L,
                              prediction_cutoff = 0.4, seed = 1L, verbose = FALSE)
  p2g <- proj$peak2gene_links
  expect_s3_class(p2g, "data.frame")
  expect_true(all(c("idxATAC", "idxRNA", "Correlation", "FDR",
                    "VarQATAC", "VarQRNA", "distance") %in% names(p2g)))
  gs <- attr(p2g, "geneSet")
  gene1_rows <- which(gs$gene_name == "gene_1")
  hit <- p2g[p2g$idxRNA %in% gene1_rows & p2g$idxATAC %in% c(1, 2), ]
  expect_gt(max(hit$Correlation), 0.8)
})

test_that("add_peak2gene_links aligns idxATAC when peak_set order differs from PeakMatrix", {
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

  proj <- add_peak2gene_links(proj, embedding_name = "IterativeLSI",
                              use_matrix = "GeneIntegrationMatrix",
                              k = 20L, knn_iteration = 40L, max_dist = 250000L,
                              prediction_cutoff = 0.4, seed = 1L, verbose = FALSE)
  p2g <- proj$peak2gene_links
  gs <- attr(p2g, "geneSet")
  gene1_rows <- which(gs$gene_name == "gene_1")

  # idxATAC indexes proj$peak_set rows; recover the strongest gene_1 link's peak
  # by coordinate and assert it is one of the two summit-latent peaks.
  gene1_links <- p2g[p2g$idxRNA %in% gene1_rows, ]
  top <- gene1_links[which.max(gene1_links$Correlation), ]
  expect_gt(top$Correlation, 0.8)
  expect_true(proj$peak_set$start[top$idxATAC] %in% correlated_starts)
})

test_that("add_peak2gene_links returns 0-row result with attrs when no pairs", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_linkage_project()
  proj <- add_peak2gene_links(proj, embedding_name = "IterativeLSI",
                              use_matrix = "GeneIntegrationMatrix",
                              k = 20L, knn_iteration = 40L, max_dist = 1L,
                              prediction_cutoff = 0.4, seed = 1L, verbose = FALSE)
  p2g <- proj$peak2gene_links
  expect_s3_class(p2g, "data.frame")
  expect_equal(nrow(p2g), 0L)
  expect_true(all(c("idxATAC", "idxRNA", "Correlation", "TStat", "Pval", "FDR",
                    "VarQATAC", "VarQRNA", "distance") %in% names(p2g)))
  expect_false(is.null(attr(p2g, "geneSet")))
  expect_false(is.null(attr(p2g, "atac_path")))
  expect_false(is.null(attr(p2g, "rna_path")))
})

test_that("add_peak2gene_links errors without a peak set", {
  proj <- create_test_linkage_project()
  proj$peak_set <- NULL
  expect_error(add_peak2gene_links(proj, embedding_name = "IterativeLSI"),
               "peak set")
})

test_that("empirical and permuted p-values are added and in [0,1]", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_linkage_project()
  proj <- add_peak2gene_links(proj, embedding_name = "IterativeLSI",
                              k = 20L, knn_iteration = 40L,
                              add_empirical_pval = TRUE, add_permuted_pval = TRUE,
                              n_perm = 20L, seed = 1L, verbose = FALSE)
  p2g <- proj$peak2gene_links
  expect_true(all(c("EmpPval", "EmpFDR", "PermPval", "PermFDR") %in% names(p2g)))
  expect_true(all(p2g$EmpPval >= 0 & p2g$EmpPval <= 1))
  expect_true(all(p2g$PermPval >= 0 & p2g$PermPval <= 1))
  expect_true(all(p2g$EmpFDR >= 0 & p2g$EmpFDR <= 1))
  expect_true(all(p2g$PermFDR >= 0 & p2g$PermFDR <= 1))
})

test_that("p-value columns are absent when flags are FALSE", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_linkage_project()
  proj <- add_peak2gene_links(proj, embedding_name = "IterativeLSI",
                              k = 20L, knn_iteration = 40L, seed = 1L, verbose = FALSE)
  expect_false(any(c("EmpPval", "PermPval") %in% names(proj$peak2gene_links)))
})

test_that("get_peak2gene_links filters and returns loops", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_linkage_project()
  proj <- add_peak2gene_links(proj, embedding_name = "IterativeLSI",
                              k = 20L, knn_iteration = 40L, seed = 1L, verbose = FALSE)

  df <- get_peak2gene_links(proj, cor_cutoff = 0.45, fdr_cutoff = 1,
                            var_cutoff_atac = 0, var_cutoff_rna = 0, return_loops = FALSE)
  expect_s3_class(df, "data.frame")
  expect_true(all(df$Correlation >= 0.45))

  gr <- get_peak2gene_links(proj, cor_cutoff = 0.45, fdr_cutoff = 1,
                            var_cutoff_atac = 0, var_cutoff_rna = 0, return_loops = TRUE)
  expect_s4_class(gr, "GRanges")
  expect_true(all(c("value", "FDR") %in% names(GenomicRanges::mcols(gr))))
})

test_that("get_peak2gene_links errors when not computed", {
  proj <- create_test_linkage_project()
  expect_error(get_peak2gene_links(proj), "add_peak2gene_links")
})

test_that("peak2gene links and co-accessibility round-trip through save/load", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_linkage_project()
  proj <- add_co_accessibility(proj, embedding_name = "IterativeLSI",
                               k = 20L, knn_iteration = 40L, seed = 1L, verbose = FALSE)
  proj <- add_peak2gene_links(proj, embedding_name = "IterativeLSI",
                              k = 20L, knn_iteration = 40L, seed = 1L, verbose = FALSE)
  out <- withr::local_tempdir()
  save_project(proj, path = out, overwrite = TRUE)
  loaded <- load_project(out)

  expect_equal(nrow(loaded$peak2gene_links), nrow(proj$peak2gene_links))
  expect_equal(loaded$peak2gene_links$Correlation, proj$peak2gene_links$Correlation,
               tolerance = 1e-6)
  expect_equal(nrow(loaded$co_accessibility), nrow(proj$co_accessibility))
  # geneSet attr survives
  expect_equal(attr(loaded$peak2gene_links, "geneSet")$gene_name,
               attr(proj$peak2gene_links, "geneSet")$gene_name)
  # getters work on the loaded project
  expect_s4_class(get_co_accessibility(loaded, cor_cutoff = 0.5, return_loops = TRUE), "GRanges")

  # Aggregate metacell matrices are copied into the saved project (not left
  # dangling into the original proj$dir) and reopen correctly.
  agg_path <- attr(loaded$co_accessibility, "agg_path")
  atac_path <- attr(loaded$peak2gene_links, "atac_path")
  rna_path <- attr(loaded$peak2gene_links, "rna_path")
  expect_true(dir.exists(agg_path))
  expect_true(dir.exists(atac_path))
  expect_true(dir.exists(rna_path))
  expect_true(startsWith(agg_path, normalizePath(out, mustWork = FALSE)))
  expect_true(startsWith(atac_path, normalizePath(out, mustWork = FALSE)))
  expect_s4_class(open_matrix_dir(agg_path), "MatrixDir")
  expect_s4_class(open_matrix_dir(atac_path), "MatrixDir")
  expect_s4_class(open_matrix_dir(rna_path), "MatrixDir")
})

test_that("linkage aggregates survive a copy = TRUE directory rename", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_linkage_project()
  proj <- add_co_accessibility(proj, embedding_name = "IterativeLSI",
                               k = 20L, knn_iteration = 40L, seed = 1L, verbose = FALSE)
  proj <- add_peak2gene_links(proj, embedding_name = "IterativeLSI",
                              k = 20L, knn_iteration = 40L, seed = 1L, verbose = FALSE)
  path <- tempfile("saveproj")
  save_project(proj, path = path)

  # Serialized shell must hold paths relative to root, or a rename dangles them.
  shell <- readRDS(file.path(path, "project.rds"))
  expect_false(startsWith(attr(shell$co_accessibility, "agg_path"), "/"))
  expect_false(startsWith(attr(shell$peak2gene_links, "atac_path"), "/"))

  moved <- paste0(path, "-moved")
  file.rename(path, moved)
  loaded <- load_project(moved)

  agg_path <- attr(loaded$co_accessibility, "agg_path")
  atac_path <- attr(loaded$peak2gene_links, "atac_path")
  rna_path <- attr(loaded$peak2gene_links, "rna_path")
  expect_true(startsWith(agg_path, normalizePath(moved, mustWork = FALSE)))
  expect_true(dir.exists(agg_path))
  expect_true(dir.exists(atac_path))
  expect_s4_class(open_matrix_dir(agg_path), "MatrixDir")
  expect_s4_class(open_matrix_dir(atac_path), "MatrixDir")
  expect_s4_class(open_matrix_dir(rna_path), "MatrixDir")
})

test_that("dropping a linkage result prunes its aggregate dir on resave", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_linkage_project()
  proj <- add_co_accessibility(proj, embedding_name = "IterativeLSI",
                               k = 20L, knn_iteration = 40L, seed = 1L, verbose = FALSE)
  proj <- add_peak2gene_links(proj, embedding_name = "IterativeLSI",
                              k = 20L, knn_iteration = 40L, seed = 1L, verbose = FALSE)
  path <- tempfile("saveproj")
  save_project(proj, path = path)
  expect_true(dir.exists(file.path(path, "extra", "linkage-peak2gene-atac")))
  expect_true(dir.exists(file.path(path, "extra", "linkage-peak2gene-rna")))
  expect_true(dir.exists(file.path(path, "extra", "linkage-coaccessibility")))

  proj$peak2gene_links <- NULL
  save_project(proj, path = path, overwrite = TRUE)

  expect_false(dir.exists(file.path(path, "extra", "linkage-peak2gene-atac")))
  expect_false(dir.exists(file.path(path, "extra", "linkage-peak2gene-rna")))
  expect_true(dir.exists(file.path(path, "extra", "linkage-coaccessibility")))
})

test_that("get_peak2gene_links loops connect peak summit to gene TSS", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_linkage_project()
  proj <- add_peak2gene_links(proj, embedding_name = "IterativeLSI",
                              k = 20L, knn_iteration = 40L, seed = 1L, verbose = FALSE)
  gr <- get_peak2gene_links(proj, cor_cutoff = 0.45, fdr_cutoff = 1,
                            var_cutoff_atac = 0, var_cutoff_rna = 0,
                            resolution = 1L, return_loops = TRUE)
  # strongest link is gene_1 (TSS 1005000) to a peak summit ~1000250 or ~1010250
  top <- gr[order(-gr$value)][1]
  expect_true(GenomicRanges::start(top) %in% c(1000250L, 1005000L) |
              GenomicRanges::end(top) %in% c(1005000L, 1010250L))
})

test_that("add_peak2gene_links skips prediction filtering when predictedScore is absent", {
  skip_if_not_installed("GenomicRanges")
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_test_linkage_project()
  proj <- remove_cell_metadata(proj, "predictedScore")
  expect_false("predictedScore" %in% colnames(get_cell_metadata(proj)))

  run <- function(verbose) {
    add_peak2gene_links(proj, embedding_name = "IterativeLSI", use_matrix = "GeneIntegrationMatrix",
                        k = 20L, knn_iteration = 40L, seed = 1L, verbose = verbose)
  }

  expect_warning(
    lines <- .strip_log(capture_messages(res <- run(TRUE))),
    "No 'predictedScore' column; prediction_cutoff not applied.",
    fixed = TRUE
  )
  expect_length(lines, 7)
  expect_false(any(grepl("predictedScore", lines)))
  expect_match(lines[2], "^Kept [0-9]+ of 40 KNN groups after overlap pruning \\[Xs\\]$")
  expect_s3_class(res$peak2gene_links, "data.frame")
  expect_gt(nrow(res$peak2gene_links), 0L)
  expect_warning(expect_no_message(run(FALSE)), "predictedScore")
})

test_that("add_peak2gene_links logs the missing predictedScore for a non-integration matrix", {
  skip_if_not_installed("GenomicRanges")
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_test_linkage_project()
  proj <- remove_cell_metadata(proj, "predictedScore")
  proj <- add_matrix(proj, proj[["GeneIntegrationMatrix", "dataset_1"]], "GeneExpressionMatrix",
                     dataset_name = "dataset_1", prefix_cells = FALSE)
  run <- function(verbose) {
    add_peak2gene_links(proj, embedding_name = "IterativeLSI", use_matrix = "GeneExpressionMatrix",
                        k = 20L, knn_iteration = 40L, seed = 1L, verbose = verbose)
  }

  expect_no_warning(lines <- .strip_log(capture_messages(res <- run(TRUE))))
  expect_length(lines, 8)
  expect_match(lines[1], "'PeakMatrix' x 'GeneExpressionMatrix'", fixed = TRUE)
  expect_identical(lines[2], "No 'predictedScore' column; prediction_cutoff not applied")
  expect_match(lines[3], "^Kept [0-9]+ of 40 KNN groups after overlap pruning \\[Xs\\]$")
  expect_gt(nrow(res$peak2gene_links), 0L)
  expect_no_warning(expect_no_message(run(FALSE)))
})

test_that("add_peak2gene_links reports each step and its result", {
  skip_if_not_installed("GenomicRanges")
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_test_linkage_project()
  n_scored <- sum(get_cell_metadata(proj)$predictedScore >= 0.75)
  run <- function(verbose, ...) {
    add_peak2gene_links(proj, embedding_name = "IterativeLSI", k = 20L, knn_iteration = 40L,
                        prediction_cutoff = 0.75, seed = 1L, verbose = verbose, ...)
  }

  lines <- .strip_log(capture_messages(res <- run(TRUE)))
  expect_length(lines, 8)
  m <- sub("^Kept ([0-9]+) of 40 KNN groups after overlap pruning \\[Xs\\]$", "\\1", lines[3])
  expect_match(m, "^[0-9]+$")
  expect_identical(lines, c(
    paste0(
      "Peak-to-gene links: 120 cells on 'IterativeLSI' (5 dims), ",
      "'PeakMatrix' x 'GeneIntegrationMatrix', max distance 250,000 bp"
    ),
    sprintf("Kept %d of 120 cells with predictedScore >= 0.75", n_scored),
    sprintf("Kept %s of 40 KNN groups after overlap pruning [Xs]", m),
    "Found 24 peak-gene pairs within 250,000 bp of a TSS (3 genes) [Xs]",
    sprintf("Aggregated 10 peaks into %s metacells [Xs]", m),
    sprintf("Aggregated 3 genes into %s metacells [Xs]", m),
    "Correlated 24 peak-gene pairs [Xs]",
    "Peak-to-gene links finished [Xs]: added peak2gene_links (24 pairs)"
  ))
  expect_identical(nrow(res$peak2gene_links), 24L)
  expect_false(any(grepl("HNSW", lines)))
  expect_no_message(run(FALSE))

  lines <- .strip_log(capture_messages(
    run(TRUE, add_empirical_pval = TRUE, add_permuted_pval = TRUE, n_perm = 5L)
  ))
  expect_length(lines, 10)
  expect_identical(lines[8:10], c(
    "Computed empirical p-values from a trans-chromosome null [Xs]",
    "Computed permuted p-values from 5 permutations [Xs]",
    "Peak-to-gene links finished [Xs]: added peak2gene_links (24 pairs)"
  ))
  expect_false(any(grepl("HNSW", lines)))
  expect_no_message(run(FALSE, add_empirical_pval = TRUE, add_permuted_pval = TRUE, n_perm = 5L))

  meta <- get_cell_metadata(proj)
  subset_cells <- rownames(meta)[1:70]
  n_subset_scored <- sum(meta[subset_cells, "predictedScore"] >= 0.75)
  lines <- .strip_log(capture_messages(run(TRUE, cells_to_use = c(subset_cells, "not_a_cell"))))
  expect_match(lines[1], "^Peak-to-gene links: 70 cells on 'IterativeLSI' \\(5 dims\\), ")
  expect_identical(
    lines[2], sprintf("Kept %d of 70 cells with predictedScore >= 0.75", n_subset_scored)
  )
})

test_that("add_peak2gene_links warns and keeps an existing result without logging", {
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_test_linkage_project()
  proj$peak2gene_links <- data.frame(idxATAC = 1L, idxRNA = 1L, Correlation = 0.5)

  expect_no_message(expect_warning(
    res <- add_peak2gene_links(proj, embedding_name = "IterativeLSI", verbose = TRUE),
    "peak2gene_links already exists; set overwrite = TRUE to recompute.",
    fixed = TRUE
  ))
  expect_identical(res$peak2gene_links, proj$peak2gene_links)
  expect_warning(add_peak2gene_links(proj, verbose = FALSE), "already exists")
})
