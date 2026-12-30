########################################################################
# Test helpers
########################################################################

#' Return the first available MACS executable name, or skip the test.
#' Preference order matches BPCells: macs3 before macs2.
resolve_macs_or_skip <- function() {
  check <- function(bin) tryCatch(
    system2(bin, "--version", stdout = FALSE, stderr = FALSE) == 0,
    error = function(e) FALSE, warning = function(w) FALSE
  )
  if (check("macs3")) return("macs3")
  if (check("macs2")) return("macs2")
  testthat::skip("MACS2/3 not installed")
}

#' Build a MarchRProject with fragments, cluster metadata, and group coverages
#' for peak calling tests.
create_peaks_test_project <- function(
  n_cells_per_dataset = 80,
  n_datasets = 2,
  n_clusters = 3
) {
  proj <- MarchRProject()

  all_cells <- character(0)

  for (i in seq_len(n_datasets)) {
    prefix <- paste0("cell_", i)
    n_cells <- n_cells_per_dataset

    # Build fragments spanning multiple chromosomes
    frag_list <- list()
    for (cell_idx in seq_len(n_cells)) {
      cell_name <- paste0(prefix, "_", cell_idx)
      # Place fragments on chr1 and chr2
      frags <- tibble::tibble(
        chr = rep(c("chr1", "chr2"), each = 10),
        start = as.integer(c(seq(100, 1000, length.out = 10),
                              seq(200, 2000, length.out = 10))),
        end = start + sample(100:300, 20, replace = TRUE),
        cell_id = cell_name
      )
      frag_list <- c(frag_list, list(frags))
    }
    frags_df <- do.call(rbind, frag_list)
    frags <- frags_df %>% as("IterableFragments")

    # Build dataset with RNA matrix and fragments
    mat <- create_small_matrix(
      nrow = 5, ncol = n_cells,
      val_method = "pois",
      row_name_prefix = "gene",
      col_name_prefix = prefix
    )
    dataset <- MarchRDataset()
    dataset <- add_matrix(dataset, mat, mat_name = "RNA")
    dataset <- add_fragments(dataset, frags, "fragments")
    dataset <- align_cells(dataset)

    # Add cluster metadata
    cell_names <- paste0(prefix, "_", seq_len(n_cells))
    cluster_labels <- paste0("C", rep(seq_len(n_clusters),
                                       length.out = n_cells))
    sample_labels <- paste0("S", rep(seq_len(2), length.out = n_cells))
    metadata <- data.frame(
      clusters = cluster_labels,
      Sample = sample_labels,
      row.names = cell_names,
      stringsAsFactors = FALSE
    )
    dataset$cell_metadata <- metadata
    all_cells <- c(all_cells, cell_names)

    proj <- insert_dataset(proj, dataset,
                           dataset_name = paste0("dataset_", i))
  }

  # Add chromosome sizes to genome
  proj$genome$chromosome_size <- tibble::tibble(
    chr = c("chr1", "chr2"),
    start = c(0L, 0L),
    end = c(10000L, 20000L)
  )

  # Add gene annotations for peak annotation tests
  proj$genome$annotations[["genes"]] <- tibble::tibble(
    chr = c("chr1", "chr1", "chr2"),
    start = c(100L, 5000L, 500L),
    end = c(2000L, 7000L, 3000L),
    strand = c("+", "-", "+"),
    gene_name = c("GENE1", "GENE2", "GENE3")
  )

  # Add group coverages (pre-computed so peak tests don't depend on
  # add_group_coverages internals)
  all_cell_names <- unlist(
    lapply(names(proj$datasets), function(ds) {
      cell_names(proj$datasets[[ds]])
    }),
    use.names = FALSE
  )
  cluster_vec <- unlist(
    lapply(names(proj$datasets), function(ds) {
      meta <- proj$datasets[[ds]]$cell_metadata
      setNames(meta$clusters, rownames(meta))
    }),
    use.names = FALSE
  )
  names(cluster_vec) <- all_cell_names

  # Build group coverages manually: 2 replicates per cluster
  group_cov <- list()
  for (cl in unique(cluster_vec)) {
    cl_cells <- names(cluster_vec[cluster_vec == cl])
    half <- ceiling(length(cl_cells) / 2)
    group_cov[[cl]] <- list(
      Rep1 = cl_cells[seq_len(half)],
      Rep2 = cl_cells[(half + 1):length(cl_cells)]
    )
  }
  proj$group_coverages[["clusters"]] <- group_cov

  proj
}


########################################################################
# Internal: .overlaps_any()
########################################################################

test_that(".overlaps_any detects overlapping intervals", {
  # Query: [100, 300), Subject: [200, 400) -> overlaps
  result <- MarchR:::.overlaps_any(
    q_chr = "chr1", q_start = 100L, q_end = 300L,
    s_chr = "chr1", s_start = 200L, s_end = 400L
  )
  expect_true(result)
})

test_that(".overlaps_any returns FALSE for non-overlapping intervals", {
  # Query: [100, 200), Subject: [300, 400) -> no overlap
  result <- MarchR:::.overlaps_any(
    q_chr = "chr1", q_start = 100L, q_end = 200L,
    s_chr = "chr1", s_start = 300L, s_end = 400L
  )
  expect_false(result)
})

test_that(".overlaps_any returns FALSE for adjacent intervals", {
  # [100, 200) and [200, 300) are adjacent, not overlapping (end-exclusive)
  result <- MarchR:::.overlaps_any(
    q_chr = "chr1", q_start = 100L, q_end = 200L,
    s_chr = "chr1", s_start = 200L, s_end = 300L
  )
  expect_false(result)
})

test_that(".overlaps_any handles different chromosomes", {
  result <- MarchR:::.overlaps_any(
    q_chr = "chr1", q_start = 100L, q_end = 300L,
    s_chr = "chr2", s_start = 100L, s_end = 300L
  )
  expect_false(result)
})

test_that(".overlaps_any handles multiple queries and subjects", {
  result <- MarchR:::.overlaps_any(
    q_chr = c("chr1", "chr1", "chr2"),
    q_start = c(100L, 500L, 100L),
    q_end = c(200L, 600L, 200L),
    s_chr = c("chr1", "chr2"),
    s_start = c(150L, 150L),
    s_end = c(250L, 250L)
  )
  # chr1:[100,200) overlaps chr1:[150,250) -> TRUE
  # chr1:[500,600) does NOT overlap chr1:[150,250) -> FALSE
  # chr2:[100,200) overlaps chr2:[150,250) -> TRUE
  expect_equal(result, c(TRUE, FALSE, TRUE))
})

test_that(".overlaps_any handles empty query", {
  result <- MarchR:::.overlaps_any(
    q_chr = character(0), q_start = integer(0), q_end = integer(0),
    s_chr = "chr1", s_start = 100L, s_end = 200L
  )
  expect_length(result, 0)
  expect_type(result, "logical")
})

test_that(".overlaps_any handles empty subject", {
  result <- MarchR:::.overlaps_any(
    q_chr = c("chr1", "chr1"), q_start = c(100L, 300L), q_end = c(200L, 400L),
    s_chr = character(0), s_start = integer(0), s_end = integer(0)
  )
  expect_equal(result, c(FALSE, FALSE))
})


########################################################################
# Internal: .count_replicate_overlaps()
########################################################################

test_that(".count_replicate_overlaps counts correctly", {
  candidates <- tibble::tibble(
    chr = c("chr1", "chr1", "chr2"),
    start = c(100L, 500L, 100L),
    end = c(200L, 600L, 200L)
  )

  # Rep1 has peaks overlapping candidates 1 and 3
  # Rep2 has peaks overlapping candidate 1 only
  all_peaks <- tibble::tibble(
    chr = c("chr1", "chr2", "chr1"),
    start = c(150L, 120L, 150L),
    end = c(250L, 220L, 250L),
    replicate = c("Rep1", "Rep1", "Rep2")
  )

  counts <- MarchR:::.count_replicate_overlaps(candidates, all_peaks, "replicate")
  # Candidate 1 (chr1:100-200): overlaps Rep1 and Rep2 -> 2
  # Candidate 2 (chr1:500-600): overlaps none -> 0
  # Candidate 3 (chr2:100-200): overlaps Rep1 -> 1
  expect_equal(counts, c(2L, 0L, 1L))
})

test_that(".count_replicate_overlaps handles single replicate", {
  candidates <- tibble::tibble(
    chr = "chr1", start = 100L, end = 200L
  )
  all_peaks <- tibble::tibble(
    chr = "chr1", start = 150L, end = 250L,
    replicate = "Rep1"
  )
  counts <- MarchR:::.count_replicate_overlaps(candidates, all_peaks, "replicate")
  expect_equal(counts, 1L)
})

test_that(".count_replicate_overlaps returns zeros when no overlaps", {
  candidates <- tibble::tibble(
    chr = "chr1", start = 100L, end = 200L
  )
  all_peaks <- tibble::tibble(
    chr = "chr1", start = 500L, end = 600L,
    replicate = "Rep1"
  )
  counts <- MarchR:::.count_replicate_overlaps(candidates, all_peaks, "replicate")
  expect_equal(counts, 0L)
})


########################################################################
# Internal: .annotate_peaks()
########################################################################

test_that(".annotate_peaks labels promoter peaks correctly", {
  proj <- MarchRProject()
  # Gene on chr1:100-2000, strand +, so TSS = 100
  # Promoter region default: 2000 upstream, 100 downstream -> [0, 200)
  proj$genome$annotations[["genes"]] <- tibble::tibble(
    chr = "chr1",
    start = 100L,
    end = 2000L,
    strand = "+",
    gene_name = "GENE1"
  )

  peak_set <- tibble::tibble(
    chr = "chr1",
    start = 50L,   # midpoint = 75, within [0, 200) promoter
    end = 100L
  )

  result <- MarchR:::.annotate_peaks(proj, peak_set, promoter_region = c(2000L, 100L))
  expect_equal(result$peakType, "Promoter")
})

test_that(".annotate_peaks labels intronic peaks correctly", {
  proj <- MarchRProject()
  proj$genome$annotations[["genes"]] <- tibble::tibble(
    chr = "chr1",
    start = 1000L,
    end = 5000L,
    strand = "+",
    gene_name = "GENE1"
  )

  # Peak midpoint at 3000, inside gene body [1000, 5000) but far from TSS=1000
  # Promoter is [0, 1100) with default (2000, 100)
  # midpoint 3000 is NOT in promoter, but IS in gene body -> Intronic
  peak_set <- tibble::tibble(
    chr = "chr1",
    start = 2900L,
    end = 3100L
  )

  result <- MarchR:::.annotate_peaks(proj, peak_set, promoter_region = c(2000L, 100L))
  expect_equal(result$peakType, "Intronic")
})

test_that(".annotate_peaks labels distal peaks correctly", {
  proj <- MarchRProject()
  proj$genome$annotations[["genes"]] <- tibble::tibble(
    chr = "chr1",
    start = 1000L,
    end = 2000L,
    strand = "+",
    gene_name = "GENE1"
  )

  # Peak midpoint at 50000, far from any gene
  peak_set <- tibble::tibble(
    chr = "chr1",
    start = 49900L,
    end = 50100L
  )

  result <- MarchR:::.annotate_peaks(proj, peak_set, promoter_region = c(2000L, 100L))
  expect_equal(result$peakType, "Distal")
})

test_that(".annotate_peaks labels exonic peaks when exon annotations exist", {
  proj <- MarchRProject()
  proj$genome$annotations[["genes"]] <- tibble::tibble(
    chr = "chr1", start = 1000L, end = 5000L, strand = "+", gene_name = "GENE1"
  )
  proj$genome$annotations[["exons"]] <- tibble::tibble(
    chr = "chr1", start = 2000L, end = 2500L, strand = "+", gene_name = "GENE1"
  )
  # Midpoints in the exon and in the gene body
  peak_set <- tibble::tibble(chr = "chr1", start = c(2200L, 3450L), end = c(2300L, 3550L))

  result <- MarchR:::.annotate_peaks(proj, peak_set, promoter_region = c(2000L, 100L))
  expect_equal(result$peakType, c("Exonic", "Intronic"))
})

test_that(".annotate_peaks orients promoters by strand", {
  proj <- MarchRProject()
  # Minus strand: TSS 4999, upstream is higher
  proj$genome$annotations[["genes"]] <- tibble::tibble(
    chr = "chr1", start = 1000L, end = 5000L, strand = "-", gene_name = "GENE1"
  )
  # Midpoints 1 kb upstream and 1.5 kb into the gene
  peak_set <- tibble::tibble(chr = "chr1", start = c(5950L, 3450L), end = c(6050L, 3550L))

  result <- MarchR:::.annotate_peaks(proj, peak_set, promoter_region = c(2000L, 100L))
  expect_equal(result$peakType, c("Promoter", "Intronic"))
})

test_that(".annotate_peaks returns unchanged peak_set when no annotations", {
  proj <- MarchRProject()
  peak_set <- tibble::tibble(
    chr = "chr1", start = 100L, end = 200L
  )

  result <- MarchR:::.annotate_peaks(proj, peak_set)
  expect_false("peakType" %in% names(result))
  expect_equal(nrow(result), 1)
})

test_that(".annotate_peaks ignores transcript-only annotations", {
  proj <- MarchRProject()
  proj$genome$annotations[["transcripts"]] <- tibble::tibble(
    chr = "chr1",
    start = 100L,
    end = 2000L,
    strand = "+",
    gene_name = "GENE1"
  )
  peak_set <- tibble::tibble(
    chr = "chr1", start = 100L, end = 200L
  )

  result <- MarchR:::.annotate_peaks(proj, peak_set)
  expect_false("peakType" %in% names(result))
  expect_equal(result, peak_set)
})

test_that(".annotate_peaks promoter overrides intronic", {
  proj <- MarchRProject()
  # Gene on chr1:0-10000, strand +, TSS=0
  # Promoter: [0, 100) with promoter_region = c(2000, 100)
  # Actually promoter is [max(0 - 2000, 0), 0 + 100) = [0, 100)
  proj$genome$annotations[["genes"]] <- tibble::tibble(
    chr = "chr1",
    start = 0L,
    end = 10000L,
    strand = "+",
    gene_name = "GENE1"
  )

  # Peak midpoint at 50, inside both gene body AND promoter
  peak_set <- tibble::tibble(
    chr = "chr1",
    start = 0L,
    end = 100L
  )

  result <- MarchR:::.annotate_peaks(proj, peak_set, promoter_region = c(2000L, 100L))
  # Promoter should override Intronic

  expect_equal(result$peakType, "Promoter")
})


########################################################################
# Internal: .build_reproducible_peak_set()
########################################################################

test_that(".build_reproducible_peak_set filters by reproducibility", {
  # Simulate peaks from 2 replicates for one group
  # Peak at chr1:100-600 appears in both replicates
  # Peak at chr1:5000-5500 appears in only Rep1
  all_peaks <- tibble::tibble(
    chr = c("chr1", "chr1", "chr1"),
    start = c(100L, 5000L, 100L),
    end = c(600L, 5500L, 600L),
    log10_pvalue = c(10, 5, 8),
    group_name = "C1",
    replicate = c("C1_Rep1", "C1_Rep1", "C1_Rep2")
  )

  group_cov <- list(
    C1 = list(
      Rep1 = paste0("cell_", 1:50),
      Rep2 = paste0("cell_", 51:100)
    )
  )

  result <- MarchR:::.build_reproducible_peak_set(
    all_peaks = all_peaks,
    group_coverages = group_cov,
    reproducibility = 2L,
    max_peaks = 150000L,
    peaks_per_cell = 500L,
    min_cells = 1L,
    verbose = FALSE
  )

  # Only the reproducible peak (chr1:100-600) should survive
  expect_true(nrow(result$union) >= 1)
  # The non-reproducible peak should be filtered out
  expect_false(any(result$start == 5000L))
})

test_that(".build_reproducible_peak_set respects max_peaks", {
  # Create many peaks
  n_peaks <- 100
  all_peaks <- tibble::tibble(
    chr = "chr1",
    start = as.integer(seq(0, by = 1000, length.out = n_peaks)),
    end = start + 500L,
    log10_pvalue = runif(n_peaks, 1, 20),
    group_name = "C1",
    replicate = rep(c("C1_Rep1", "C1_Rep2"), length.out = n_peaks)
  )

  group_cov <- list(
    C1 = list(
      Rep1 = paste0("cell_", 1:50),
      Rep2 = paste0("cell_", 51:100)
    )
  )

  result <- MarchR:::.build_reproducible_peak_set(
    all_peaks = all_peaks,
    group_coverages = group_cov,
    reproducibility = 1L,
    max_peaks = 10L,
    peaks_per_cell = 500L,
    min_cells = 1L,
    verbose = FALSE
  )

  expect_true(nrow(result$union) <= 10)
})

test_that(".build_reproducible_peak_set skips groups below min_cells", {
  all_peaks <- tibble::tibble(
    chr = "chr1",
    start = 100L,
    end = 600L,
    log10_pvalue = 10,
    group_name = "C1",
    replicate = "C1_Rep1"
  )

  # Only 5 cells in the group
  group_cov <- list(
    C1 = list(Rep1 = paste0("cell_", 1:5))
  )

  result <- MarchR:::.build_reproducible_peak_set(
    all_peaks = all_peaks,
    group_coverages = group_cov,
    reproducibility = 1L,
    max_peaks = 150000L,
    peaks_per_cell = 500L,
    min_cells = 25L,
    verbose = FALSE
  )

  expect_equal(nrow(result$union), 0)
})

test_that(".build_reproducible_peak_set returns expected columns", {
  all_peaks <- tibble::tibble(
    chr = "chr1",
    start = c(100L, 100L),
    end = c(600L, 600L),
    log10_pvalue = c(10, 8),
    group_name = "C1",
    replicate = c("C1_Rep1", "C1_Rep2")
  )

  group_cov <- list(
    C1 = list(
      Rep1 = paste0("cell_", 1:50),
      Rep2 = paste0("cell_", 51:100)
    )
  )

  result <- MarchR:::.build_reproducible_peak_set(
    all_peaks = all_peaks,
    group_coverages = group_cov,
    reproducibility = 1L,
    max_peaks = 150000L,
    peaks_per_cell = 500L,
    min_cells = 1L,
    verbose = FALSE
  )

  expect_true(all(c("chr", "start", "end") %in% names(result$union)))
  expect_true("group_name" %in% names(result$union))
  expect_true("reproducibility" %in% names(result$union))
  expect_true("groupScoreQuantile" %in% names(result$union))
})

test_that(".build_reproducible_peak_set returns per-group sets beside the union", {
  all_peaks <- tibble::tibble(
    chr = "chr1",
    start = c(100L, 100L, 2000L, 2000L),
    end = c(600L, 600L, 2500L, 2500L),
    log10_pvalue = c(10, 8, 9, 7),
    summit_pos = c(350L, 350L, 2250L, 2250L),
    group_name = c("C1", "C1", "C2", "C2"),
    replicate = c("C1_Rep1", "C1_Rep2", "C2_Rep1", "C2_Rep2")
  )

  group_cov <- list(
    C1 = list(Rep1 = paste0("cell_", 1:50), Rep2 = paste0("cell_", 51:100)),
    C2 = list(Rep1 = paste0("cell_", 101:150), Rep2 = paste0("cell_", 151:200))
  )

  result <- MarchR:::.build_reproducible_peak_set(
    all_peaks = all_peaks,
    group_coverages = group_cov,
    reproducibility = 1L,
    max_peaks = 150000L,
    peaks_per_cell = 500L,
    min_cells = 1L,
    verbose = FALSE
  )

  expect_setequal(names(result$by_group), c("C1", "C2"))
  expect_true(all(result$by_group$C1$group_name == "C1"))
  expect_true(all(result$by_group$C2$group_name == "C2"))
})

test_that(".build_reproducible_peak_set retains summit_pos for narrowPeak export", {
  all_peaks <- tibble::tibble(
    chr = "chr1",
    start = c(100L, 100L),
    end = c(600L, 600L),
    log10_pvalue = c(10, 8),
    summit_pos = c(350L, 350L),
    group_name = "C1",
    replicate = c("C1_Rep1", "C1_Rep2")
  )

  group_cov <- list(
    C1 = list(Rep1 = paste0("cell_", 1:50), Rep2 = paste0("cell_", 51:100))
  )

  result <- MarchR:::.build_reproducible_peak_set(
    all_peaks = all_peaks,
    group_coverages = group_cov,
    reproducibility = 1L,
    max_peaks = 150000L,
    peaks_per_cell = 500L,
    min_cells = 1L,
    verbose = FALSE
  )

  expect_true("summit_pos" %in% names(result$union))
  expect_equal(result$union$summit_pos, 350L)
})

test_that(".build_reproducible_peak_set reports one line per group", {
  all_peaks <- tibble::tibble(
    chr = "chr1",
    start = c(100L, 100L, 3000L),
    end = c(600L, 600L, 3500L),
    log10_pvalue = c(10, 8, 9),
    group_name = c("C1", "C1", "C2"),
    replicate = c("C1_Rep1", "C1_Rep2", "C2_Rep1")
  )
  two_reps <- function(offset) {
    list(Rep1 = paste0("cell_", offset + 1:50), Rep2 = paste0("cell_", offset + 51:100))
  }
  small <- lapply(4:8, function(i) list(Rep1 = paste0("small_", i, "_", 1:5)))
  group_cov <- c(
    list(C1 = two_reps(0), C2 = two_reps(100), C3 = two_reps(200)),
    purrr::set_names(small, paste0("C", 4:8))
  )

  lines <- .strip_log(capture_messages(MarchR:::.build_reproducible_peak_set(
    all_peaks = all_peaks,
    group_coverages = group_cov,
    reproducibility = "2",
    max_peaks = 150000L,
    peaks_per_cell = 500L,
    min_cells = 10L,
    verbose = TRUE
  )))
  expect_length(lines, 9)
  expect_identical(lines, c(
    "C1: kept 1 reproducible peak (2 replicates) [Xs]",
    "C2: no reproducible peaks [Xs]",
    "C3: no reproducible peaks [Xs]",
    sprintf("C%d: skipped (5 cells < min_cells 10)", 4:8),
    "Merged 1 group peak into 1 peak [Xs]"
  ))

  lines <- .strip_log(capture_messages(MarchR:::.build_reproducible_peak_set(
    all_peaks = all_peaks,
    group_coverages = group_cov["C4"],
    reproducibility = "2",
    max_peaks = 150000L,
    peaks_per_cell = 500L,
    min_cells = 10L,
    verbose = TRUE
  )))
  expect_identical(lines, "C4: skipped (5 cells < min_cells 10)")
})


########################################################################
# get_peak_set()
########################################################################

test_that("get_peak_set returns stored peak set", {
  proj <- MarchRProject()
  proj$peak_set <- tibble::tibble(
    chr = "chr1", start = 100L, end = 600L,
    group_name = "C1", groupScoreQuantile = 1.0,
    reproducibility = 2L
  )

  result <- get_peak_set(proj)
  expect_s3_class(result, "tbl_df")
  expect_equal(nrow(result), 1)
})

test_that("get_peak_set errors when no peak set", {
  proj <- MarchRProject()
  expect_error(get_peak_set(proj), "No peak set found")
})

test_that("get_peak_set errors on empty peak set", {
  proj <- MarchRProject()
  proj$peak_set <- tibble::tibble(
    chr = character(0), start = integer(0), end = integer(0)
  )
  expect_error(get_peak_set(proj), "No peak set found")
})


########################################################################
# add_reproducible_peak_set() - integration tests (require MACS)
########################################################################

test_that("add_reproducible_peak_set respects exclude_chr", {
  macs_method <- resolve_macs_or_skip()
  proj <- create_peaks_test_project()

  result <- add_reproducible_peak_set(
    proj,
    group_by = "clusters",
    peak_method = macs_method,
    reproducibility = 1L,
    min_cells = 1L,
    exclude_chr = "chr2",
    blacklist = FALSE,
    verbose = FALSE
  )

  peak_set <- result$peak_set
  expect_false("chr2" %in% peak_set$chr)
})

test_that("add_reproducible_peak_set caps via max_peaks", {
  macs_method <- resolve_macs_or_skip()
  proj <- create_peaks_test_project()

  result <- add_reproducible_peak_set(
    proj,
    group_by = "clusters",
    peak_method = macs_method,
    reproducibility = 1L,
    max_peaks = 5L,
    min_cells = 1L,
    exclude_chr = character(0),
    blacklist = FALSE,
    verbose = FALSE
  )

  # max_peaks limits per-group peaks; final count depends on merging
  # but should be reasonably small
  expect_true(nrow(result$peak_set) <= 5 * 3 + 5) # rough bound
})

test_that("add_reproducible_peak_set reports replicates, groups, merge and annotation", {
  macs_method <- resolve_macs_or_skip()
  withr::local_options(rlib_message_verbosity = "verbose")
  withr::local_seed(1L)
  proj <- create_peaks_test_project()
  call_peaks <- function(verbose) {
    add_reproducible_peak_set(
      proj,
      group_by = "clusters",
      peak_method = macs_method,
      reproducibility = 1L,
      min_cells = 53L,
      exclude_chr = character(0),
      verbose = verbose
    )
  }

  lines <- .strip_log(capture_messages(result <- call_peaks(TRUE)))
  n_peaks <- nrow(result$peak_set)
  n_kept <- vapply(result$group_peak_sets, nrow, integer(1))
  types <- table(result$peak_set$peakType)
  expect_identical(names(n_kept), c("C1", "C2"))
  expect_length(lines, 14)
  expect_identical(lines[1:2], c(
    sprintf("Peak calling: 6 replicates in 3 groups (160 cells), %s, reproducibility 1", macs_method),
    "Skipped blacklist filtering (no blacklist in project genome)"
  ))
  expect_match(
    lines[3:8], "^C[1-3]_Rep[12]: called [0-9,]+ summits? from 2[67] cells \\[Xs\\]$", perl = TRUE
  )
  expect_identical(
    sub(" called [0-9,]+ summits? from", "", lines[3:8]),
    paste0(c("C1_Rep1", "C1_Rep2", "C2_Rep1", "C2_Rep2", "C3_Rep1", "C3_Rep2"), ": ",
           c(27, 27, 27, 27, 26, 26), " cells [Xs]")
  )
  expect_identical(lines[9:14], c(
    sprintf("%s: kept %d reproducible peaks (2 replicates) [Xs]", names(n_kept), n_kept),
    "C3: skipped (52 cells < min_cells 53)",
    sprintf("Merged %d group peaks into %d peaks [Xs]", sum(n_kept), n_peaks),
    sprintf("Annotated %d peaks: %s [Xs]", n_peaks, paste(types, names(types), collapse = ", ")),
    sprintf("Peak calling finished [Xs]: added peak set (%d peaks) and 2 group peak sets", n_peaks)
  ))
  expect_no_message(call_peaks(FALSE))
})

test_that("add_reproducible_peak_set logs a failed replicate and keeps the others", {
  macs_method <- resolve_macs_or_skip()
  skip_on_os("windows")
  withr::local_options(rlib_message_verbosity = "verbose")
  withr::local_seed(1L)
  proj <- create_peaks_test_project()
  macs_wrapper <- withr::local_tempfile(fileext = ".sh")
  writeLines(c(
    "#!/bin/sh",
    'case "$*" in *C2_Rep1*) exit 1 ;; esac',
    sprintf('exec "%s" "$@"', Sys.which(macs_method))
  ), macs_wrapper)
  Sys.chmod(macs_wrapper, "0755")
  call_peaks <- function(verbose) {
    add_reproducible_peak_set(
      proj,
      group_by = "clusters",
      macs_executable = macs_wrapper,
      reproducibility = 1L,
      min_cells = 1L,
      exclude_chr = character(0),
      blacklist = FALSE,
      verbose = verbose
    )
  }

  expect_warning(
    lines <- .strip_log(capture_messages(result <- call_peaks(TRUE))),
    "^Peak calling failed for C2_Rep1: MACS calls encountered 1 failures"
  )
  expect_length(lines, 13)
  expect_identical(lines[4], "C2_Rep1: peak calling failed, skipped [Xs]")
  expect_match(lines[c(2:3, 5:7)], "^C[1-3]_Rep[12]: called [0-9,]+ summits? from 2[67] cells \\[Xs\\]$")
  expect_true(nrow(result$peak_set) > 0)
  expect_no_message(expect_warning(call_peaks(FALSE), "Peak calling failed for C2_Rep1"))
})

test_that("add_reproducible_peak_set warns for every failed MACS replicate", {
  skip_on_os("windows")
  proj <- create_peaks_test_project()
  failing_macs <- withr::local_tempfile(fileext = ".sh")
  writeLines(c(
    "#!/bin/sh",
    'if [ "$1" = "--version" ]; then echo "macs3 3.0.0"; exit 0; fi',
    "exit 1"
  ), failing_macs)
  Sys.chmod(failing_macs, "0755")

  expect_no_message(warns <- capture_warnings(expect_error(
    add_reproducible_peak_set(
      proj,
      group_by = "clusters",
      macs_executable = failing_macs,
      reproducibility = 1L,
      min_cells = 1L,
      exclude_chr = character(0),
      blacklist = FALSE,
      verbose = FALSE
    ),
    "No peaks called"
  )))
  labels <- c("C1_Rep1", "C1_Rep2", "C2_Rep1", "C2_Rep2", "C3_Rep1", "C3_Rep2")
  expect_length(warns, 6)
  expect_identical(
    warns, paste0("Peak calling failed for ", labels, ": MACS calls encountered 1 failures")
  )
})

test_that("add_reproducible_peak_set annotates peaks when genes available", {
  macs_method <- resolve_macs_or_skip()
  proj <- create_peaks_test_project()

  result <- add_reproducible_peak_set(
    proj,
    group_by = "clusters",
    peak_method = macs_method,
    reproducibility = 1L,
    min_cells = 1L,
    exclude_chr = character(0),
    blacklist = FALSE,
    verbose = FALSE
  )

  expect_true("peakType" %in% names(result$peak_set))
  expect_true(all(result$peak_set$peakType %in% c("Promoter", "Intronic", "Distal")))
})


########################################################################
# add_reproducible_peak_set() - parameter validation
########################################################################

test_that("add_reproducible_peak_set errors without group coverages", {
  proj <- MarchRProject()
  # No group coverages, but we need fragments to get past initial checks.
  # peak_method arg doesn't matter here -- error fires before peak calling.
  expect_error(
    add_reproducible_peak_set(proj, verbose = FALSE),
    "group coverage|No group coverage|No datasets"
  )
})

test_that("add_reproducible_peak_set auto-selects single group coverage", {
  macs_method <- resolve_macs_or_skip()
  proj <- create_peaks_test_project()

  # Should auto-select "clusters" since it's the only grouping
  result <- add_reproducible_peak_set(
    proj,
    peak_method = macs_method,
    reproducibility = 1L,
    min_cells = 1L,
    exclude_chr = character(0),
    blacklist = FALSE,
    verbose = FALSE
  )

  expect_true(nrow(result$peak_set) > 0)
})


########################################################################
# add_reproducible_peak_set() - MACS method (skip if unavailable)
########################################################################

test_that("add_reproducible_peak_set works with MACS method", {
  macs_method <- NA_character_
  if (tryCatch({
    system2("macs3", "--version", stdout = TRUE, stderr = TRUE); TRUE
  }, error = function(e) FALSE, warning = function(w) FALSE)) {
    macs_method <- "macs3"
  } else if (tryCatch({
    system2("macs2", "--version", stdout = TRUE, stderr = TRUE); TRUE
  }, error = function(e) FALSE, warning = function(w) FALSE)) {
    macs_method <- "macs2"
  }

  skip_if(is.na(macs_method), "MACS2/3 not installed")

  proj <- create_peaks_test_project()

  result <- add_reproducible_peak_set(
    proj,
    group_by = "clusters",
    peak_method = macs_method,
    reproducibility = 1L,
    min_cells = 1L,
    exclude_chr = character(0),
    blacklist = FALSE,
    verbose = FALSE
  )

  expect_s3_class(result, "MarchRProject")
  expect_true(nrow(result$peak_set) > 0)
})


########################################################################
# add_peak_matrix()
########################################################################

test_that("add_peak_matrix creates matrix from stored peak set", {
  macs_method <- resolve_macs_or_skip()
  proj <- create_peaks_test_project()

  proj <- add_reproducible_peak_set(
    proj,
    group_by = "clusters",
    peak_method = macs_method,
    reproducibility = 1L,
    min_cells = 1L,
    exclude_chr = character(0),
    blacklist = FALSE,
    verbose = FALSE
  )

  result <- add_peak_matrix(
    proj,
    ceiling = 4L,
    exclude_chr = character(0),
    blacklist = FALSE,
    verbose = FALSE
  )

  expect_s3_class(result, "MarchRProject")

  # Check PeakMatrix exists in each dataset
  for (ds in names(result$datasets)) {
    expect_true("PeakMatrix" %in% names(result$datasets[[ds]]$matrices))
    mat <- result$datasets[[ds]]$matrices[["PeakMatrix"]]
    expect_equal(nrow(mat), nrow(result$peak_set))
  }
})

test_that("add_peak_matrix stores feature_metadata", {
  macs_method <- resolve_macs_or_skip()
  proj <- create_peaks_test_project()

  proj <- add_reproducible_peak_set(
    proj,
    group_by = "clusters",
    peak_method = macs_method,
    reproducibility = 1L,
    min_cells = 1L,
    exclude_chr = character(0),
    blacklist = FALSE,
    verbose = FALSE
  )

  result <- add_peak_matrix(
    proj,
    exclude_chr = character(0),
    blacklist = FALSE,
    verbose = FALSE
  )

  expect_true("PeakMatrix" %in% names(result$feature_metadata))
  feat_meta <- result$feature_metadata[["PeakMatrix"]]
  expect_equal(nrow(feat_meta), nrow(result$peak_set))
  expect_true(all(c("chr", "start", "end") %in% names(feat_meta)))
})

test_that("add_peak_matrix respects custom output_assay_name", {
  macs_method <- resolve_macs_or_skip()
  proj <- create_peaks_test_project()

  proj <- add_reproducible_peak_set(
    proj,
    group_by = "clusters",
    peak_method = macs_method,
    reproducibility = 1L,
    min_cells = 1L,
    exclude_chr = character(0),
    blacklist = FALSE,
    verbose = FALSE
  )

  result <- add_peak_matrix(
    proj,
    output_assay_name = "MyPeaks",
    exclude_chr = character(0),
    blacklist = FALSE,
    verbose = FALSE
  )

  for (ds in names(result$datasets)) {
    expect_true("MyPeaks" %in% names(result$datasets[[ds]]$matrices))
  }
  expect_true("MyPeaks" %in% names(result$feature_metadata))
})

test_that("add_peak_matrix accepts custom peak_set", {
  proj <- create_peaks_test_project()

  custom_peaks <- tibble::tibble(
    chr = c("chr1", "chr1"),
    start = c(0L, 500L),
    end = c(200L, 700L)
  )

  result <- add_peak_matrix(
    proj,
    peak_set = custom_peaks,
    exclude_chr = character(0),
    blacklist = FALSE,
    verbose = FALSE
  )

  for (ds in names(result$datasets)) {
    mat <- result$datasets[[ds]]$matrices[["PeakMatrix"]]
    expect_equal(nrow(mat), 2)
  }
})

test_that("add_peak_matrix rows are a permutation of peak_set rows, not a copy", {
  proj <- create_peaks_test_project()

  # Score order, as add_reproducible_peak_set() returns it.
  scored_peaks <- tibble::tibble(
    chr   = c("chr2", "chr1", "chr2", "chr1"),
    start = c(400L, 600L, 200L, 100L),
    end   = c(600L, 800L, 400L, 300L)
  )

  result <- add_peak_matrix(
    proj,
    peak_set = scored_peaks,
    exclude_chr = character(0),
    blacklist = FALSE,
    verbose = FALSE
  )
  mat <- result$datasets[[1]]$matrices[["PeakMatrix"]]
  keys <- MarchR:::.peak_set_keys(scored_peaks)

  expect_setequal(rownames(mat), keys)
  expect_false(identical(rownames(mat), keys))
})

test_that("add_peak_matrix errors without peak set", {
  proj <- create_peaks_test_project()

  expect_error(
    add_peak_matrix(proj, verbose = FALSE),
    "No peak set found"
  )
})

test_that("add_peak_matrix validates peak_set columns", {
  proj <- create_peaks_test_project()

  bad_peaks <- tibble::tibble(x = 1, y = 2, z = 3)
  expect_error(
    add_peak_matrix(proj, peak_set = bad_peaks, verbose = FALSE),
    "chr, start, end"
  )
})

test_that("add_peak_matrix reports each dataset", {
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_peaks_test_project()
  proj$peak_set <- tibble::tibble(chr = c("chr1", "chr2"), start = c(0L, 200L), end = c(200L, 400L))

  lines <- .strip_log(capture_messages(
    add_peak_matrix(proj, exclude_chr = character(0), verbose = TRUE)
  ))
  expect_length(lines, 4)
  expect_identical(lines, c(
    "Peak matrix: 2 peaks, 2 datasets",
    "dataset_1: built 2 x 80 matrix",
    "dataset_2: built 2 x 80 matrix",
    "Peak matrix finished [Xs]: added assay 'PeakMatrix' to 2 datasets (160 cells)"
  ))
  expect_no_message(add_peak_matrix(proj, exclude_chr = character(0), verbose = FALSE))
})

test_that("add_peak_matrix warns for a requested dataset without the fragments", {
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_peaks_test_project()
  proj$peak_set <- tibble::tibble(chr = "chr1", start = 0L, end = 200L)
  proj$datasets$dataset_2$fragments <- list()
  build <- function(verbose, ...) {
    add_peak_matrix(proj, exclude_chr = character(0), verbose = verbose, ...)
  }
  expected <- c(
    "Peak matrix: 1 peak, 2 datasets",
    "dataset_1: built 1 x 80 matrix",
    "dataset_2: no 'fragments' fragments, skipped",
    "Peak matrix finished [Xs]: added assay 'PeakMatrix' to 1 dataset (80 cells)"
  )

  expect_warning(
    lines <- .strip_log(capture_messages(
      result <- build(TRUE, dataset_names = c("dataset_1", "dataset_2"))
    )),
    "Dataset 'dataset_2' has no 'fragments' fragments; skipped.",
    fixed = TRUE
  )
  expect_identical(lines, expected)
  expect_false("PeakMatrix" %in% names(result$datasets$dataset_2$matrices))
  expect_no_message(expect_warning(
    build(FALSE, dataset_names = c("dataset_1", "dataset_2")),
    "Dataset 'dataset_2' has no 'fragments' fragments; skipped.",
    fixed = TRUE
  ))

  expect_no_warning(lines <- .strip_log(capture_messages(build(TRUE))))
  expect_identical(lines, expected)
  expect_no_warning(expect_no_message(build(FALSE)))
})


test_that(".peak_set_keys formats round coordinates without scientific notation", {
  # Coordinates are stored as doubles; round values like 1e6 must render as
  # "1000000" so they reconcile with PeakMatrix rownames.
  ps <- data.frame(
    chr = c("chr17", "chr1"),
    start = c(999499, 100000),
    end = c(1000000, 200000)
  )
  keys <- MarchR:::.peak_set_keys(ps)
  expect_equal(keys, c("chr17:999499-1000000", "chr1:100000-200000"))
  expect_false(any(grepl("e\\+", keys)))
})
