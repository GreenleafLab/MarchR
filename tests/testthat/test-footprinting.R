test_that(".kmers returns lex-ordered k-mer strings of length 4^k", {
  ks <- MarchR:::.kmers(1L)
  expect_equal(ks, c("A", "C", "G", "T"))

  ks <- MarchR:::.kmers(2L)
  expect_length(ks, 16)
  expect_equal(ks[1], "AA")
  expect_equal(ks[16], "TT")

  ks <- MarchR:::.kmers(6L)
  expect_length(ks, 4096)
})

test_that(".kmer_position_frequency returns 4^k x (2*flank+1) matrix with summed counts", {
  skip_if_not_installed("Biostrings")
  skip_if_not_installed("GenomicRanges")
  ranges <- GenomicRanges::GRanges(
    seqnames = "chr1",
    ranges   = IRanges::IRanges(start = c(100, 200), end = c(110, 210)),
    strand   = c("+", "+")
  )
  bsg <- Biostrings::DNAStringSet(c(chr1 = paste(rep("ACGT", 100), collapse = "")))
  kpf <- MarchR:::.kmer_position_frequency(ranges, bsg, flank = 5L, k = 2L)
  expect_equal(dim(kpf), c(16, 11))
  expect_true(all(colSums(kpf) > 0))
  expect_equal(rownames(kpf), MarchR:::.kmers(2L))
  # The "ACGT"-repeating fixture has a deterministic dinucleotide at every
  # position; pin the alignment so future refactors can't silently shift.
  # GenomicRanges resize(width=12, fix="center") on center 105 yields
  # start = 99; both ranges (spacing 100 = mod 4 period) thus sample
  # positions 99-100 at window pos = 1, which spell "GT".
  expect_equal(unname(kpf["GT", 1]), 2)
})

test_that(".collect_insertions returns GRanges with two insertions per fragment", {
  skip_if_not_installed("GenomicRanges")
  ds <- create_test_dataset(include_fragments = TRUE, cells = 3L)
  frags <- ds$fragments[["fragments"]]
  ins <- MarchR:::.collect_insertions(frags)
  expect_s4_class(ins, "GRanges")
  # Test fixture has 13 fragments per cell x 3 cells = 39 fragments,
  # each fragment contributes 2 insertion points (start, end-1).
  expect_equal(length(ins), 39L * 2L)
  expect_true(all(BiocGenerics::width(ins) == 1L))
  expect_setequal(unique(BiocGenerics::start(ins)),
                  c(seq(2L, 50L, 4L), seq(3L, 51L, 4L)))
})

test_that("add_kmer_bias errors when group_coverages missing", {
  proj <- create_test_project(include_fragments = TRUE)
  expect_error(
    add_kmer_bias(proj, group_by = "clusters"),
    "group_coverages"
  )
})

test_that("add_kmer_bias populates observed and expected with correct shapes", {
  skip_if_not_installed("Biostrings")
  proj <- create_test_project(include_fragments = TRUE)
  cell_names_all <- unlist(cell_names(proj), use.names = FALSE)
  cell_names_ds1 <- cell_names(proj)[["dataset_1"]]
  # Label all project cells (required by add_group_coverages) but assign
  # NA outside dataset_1 so every A/B replicate has fragments in dataset_1;
  # otherwise replicates drawn from other datasets produce silent all-zero
  # columns.
  groups <- setNames(rep(NA_character_, length(cell_names_all)), cell_names_all)
  groups[cell_names_ds1] <- rep(c("A", "B"), length.out = length(cell_names_ds1))
  proj <- add_group_coverages(
    proj, group_by = groups, min_cells = 2L, min_replicates = 2L,
    max_replicates = 2L, sample_ratio = 1, verbose = FALSE
  )

  bsg <- Biostrings::DNAStringSet(c(chr1 = paste(rep("ACGT", 50), collapse = "")))
  proj <- add_kmer_bias(
    proj, group_by = "custom_groups", k = 2L, n_sample = NULL,
    bsgenome = bsg, dataset_name = "dataset_1", verbose = FALSE
  )

  kb <- proj$kmer_bias[["custom_groups"]]
  expect_equal(nrow(kb$observed), 16L)
  expect_equal(length(kb$expected), 16L)
  expect_equal(kb$k, 2L)
  expect_true(all(kb$observed >= 0))
  # Each replicate must have non-zero total observed k-mers; an all-zero
  # column would cause downstream divide-by-zero in get_footprints().
  expect_true(all(colSums(kb$observed) > 0))
})

test_that("get_kmer_bias auto-selects single entry, errors on ambiguity", {
  proj <- MarchRProject(dir = tempdir())
  proj$kmer_bias[["clusters"]] <- list(observed = NULL, expected = NULL, k = 6L)
  expect_equal(get_kmer_bias(proj)$k, 6L)

  proj$kmer_bias[["cell_types"]] <- list(observed = NULL, expected = NULL, k = 6L)
  expect_error(get_kmer_bias(proj), "Multiple")
  expect_equal(get_kmer_bias(proj, group_by = "clusters")$k, 6L)
})

test_that("get_footprints with norm_method='none' returns ArchR-shaped SE without bias", {
  skip_if_not_installed("SummarizedExperiment")
  skip_if_not_installed("GenomicRanges")

  proj <- create_test_project(include_fragments = TRUE)
  # Restrict groups to dataset_1 cells; other cells get NA so add_group_coverages drops them.
  ds1_cells <- cell_names(proj)[["dataset_1"]]
  all_cells <- unlist(cell_names(proj), use.names = FALSE)
  groups <- setNames(rep(NA_character_, length(all_cells)), all_cells)
  groups[ds1_cells] <- rep(c("A", "B"), length.out = length(ds1_cells))
  proj <- add_group_coverages(
    proj, group_by = groups, min_cells = 2L, min_replicates = 2L,
    max_replicates = 2L, sample_ratio = 1, verbose = FALSE
  )
  proj$genome$chromosome_size <- tibble::tibble(chr = "chr1", start = 0, end = 1000L)

  positions <- GenomicRanges::GRangesList(
    motif1 = GenomicRanges::GRanges(
      seqnames = "chr1",
      ranges = IRanges::IRanges(start = c(100L, 200L), end = c(110L, 210L)),
      strand = c("+", "+")
    )
  )

  se <- get_footprints(
    proj, positions = positions, group_by = "custom_groups",
    flank = 50L, norm_method = "none", min_cells = 1L,
    min_chrom_distance = 10L, dataset_name = "dataset_1", verbose = FALSE
  )

  expect_s4_class(se, "SummarizedExperiment")
  expect_equal(nrow(se), (2 * 50L + 1L) * 2L)
  expect_setequal(SummarizedExperiment::rowData(se)$type, c("footprint", "bias"))
  expect_true("Group" %in% colnames(SummarizedExperiment::colData(se)))
  expect_true("Replicate" %in% colnames(SummarizedExperiment::colData(se)))
  bias_rows <- SummarizedExperiment::rowData(se)$type == "bias"
  expect_true(all(is.na(SummarizedExperiment::assay(se, "motif1")[bias_rows, ])))

  # Pin footprint counts: fixture insertions at positions 50, 51 land in
  # motif1's window [50, 160] around center 105 (offsets -50, -49).
  foot_rows <- SummarizedExperiment::rowData(se)$type == "footprint"
  foot_mat <- SummarizedExperiment::assay(se, "motif1")[foot_rows, ]
  expect_equal(sum(foot_mat), 10)
  expect_equal(which(rowSums(foot_mat) > 0), c(1L, 2L))
})

test_that("get_footprints with norm_method='subtract' populates bias rows", {
  skip_if_not_installed("SummarizedExperiment")
  skip_if_not_installed("Biostrings")

  proj <- create_test_project(include_fragments = TRUE)
  ds1_cells <- cell_names(proj)[["dataset_1"]]
  all_cells <- unlist(cell_names(proj), use.names = FALSE)
  groups <- setNames(rep(NA_character_, length(all_cells)), all_cells)
  groups[ds1_cells] <- rep(c("A", "B"), length.out = length(ds1_cells))
  proj <- add_group_coverages(
    proj, group_by = groups, min_cells = 2L, min_replicates = 2L,
    max_replicates = 2L, sample_ratio = 1, verbose = FALSE
  )
  proj$genome$chromosome_size <- tibble::tibble(chr = "chr1", start = 0, end = 1000L)

  set.seed(42)
  bsg <- Biostrings::DNAStringSet(
    c(chr1 = paste(sample(c("A", "C", "G", "T"), 1000L, replace = TRUE),
                   collapse = ""))
  )
  proj <- add_kmer_bias(
    proj, group_by = "custom_groups", k = 2L, n_sample = NULL,
    bsgenome = bsg, dataset_name = "dataset_1", verbose = FALSE
  )

  positions <- GenomicRanges::GRangesList(
    motif1 = GenomicRanges::GRanges(
      seqnames = "chr1",
      ranges = IRanges::IRanges(start = c(100L, 200L), end = c(110L, 210L)),
      strand = c("+", "+")
    )
  )

  se <- get_footprints(
    proj, positions = positions, group_by = "custom_groups",
    flank = 50L, norm_method = "subtract", min_cells = 1L,
    min_chrom_distance = 10L, dataset_name = "dataset_1",
    bsgenome = bsg, verbose = FALSE
  )

  bias_rows <- SummarizedExperiment::rowData(se)$type == "bias"
  bias_assay <- SummarizedExperiment::assay(se, "motif1")[bias_rows, ]
  expect_false(any(is.na(bias_assay)))
  expect_true(all(abs(colSums(bias_assay) - 1) < 1e-9))
})

test_that("get_footprints errors when norm_method != 'none' and kmer_bias missing", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project(include_fragments = TRUE)
  ds1_cells <- cell_names(proj)[["dataset_1"]]
  all_cells <- unlist(cell_names(proj), use.names = FALSE)
  groups <- setNames(rep(NA_character_, length(all_cells)), all_cells)
  groups[ds1_cells] <- rep(c("A", "B"), length.out = length(ds1_cells))
  proj <- add_group_coverages(
    proj, group_by = groups, min_cells = 2L, min_replicates = 2L,
    max_replicates = 2L, sample_ratio = 1, verbose = FALSE
  )
  proj$genome$chromosome_size <- tibble::tibble(chr = "chr1", start = 0, end = 1000L)

  positions <- GenomicRanges::GRangesList(
    motif1 = GenomicRanges::GRanges(
      seqnames = "chr1",
      ranges = IRanges::IRanges(start = c(100L, 200L), end = c(110L, 210L)),
      strand = c("+", "+")
    )
  )

  expect_error(
    get_footprints(proj, positions = positions, group_by = "custom_groups",
                   flank = 50L, norm_method = "subtract", min_cells = 1L,
                   min_chrom_distance = 10L, dataset_name = "dataset_1",
                   verbose = FALSE),
    "add_kmer_bias"
  )
})

test_that("plot_footprints returns a patchwork composition per motif", {
  skip_if_not_installed("patchwork")
  skip_if_not_installed("SummarizedExperiment")
  skip_if_not_installed("Biostrings")

  proj <- create_test_project(include_fragments = TRUE)
  ds1_cells <- cell_names(proj)[["dataset_1"]]
  all_cells <- unlist(cell_names(proj), use.names = FALSE)
  groups <- setNames(rep(NA_character_, length(all_cells)), all_cells)
  groups[ds1_cells] <- rep(c("A", "B"), length.out = length(ds1_cells))
  proj <- add_group_coverages(
    proj, group_by = groups, min_cells = 2L, min_replicates = 2L,
    max_replicates = 2L, sample_ratio = 1, verbose = FALSE
  )
  proj$genome$chromosome_size <- tibble::tibble(chr = "chr1", start = 0, end = 1000L)

  set.seed(42)
  bsg <- Biostrings::DNAStringSet(
    c(chr1 = paste(sample(c("A", "C", "G", "T"), 1000L, replace = TRUE),
                   collapse = ""))
  )
  proj <- add_kmer_bias(
    proj, group_by = "custom_groups", k = 2L, n_sample = NULL,
    bsgenome = bsg, dataset_name = "dataset_1", verbose = FALSE
  )

  positions <- GenomicRanges::GRangesList(
    motif1 = GenomicRanges::GRanges(
      seqnames = "chr1",
      ranges = IRanges::IRanges(start = c(100L, 200L), end = c(110L, 210L)),
      strand = c("+", "+")
    )
  )
  se <- get_footprints(
    proj, positions = positions, group_by = "custom_groups",
    flank = 50L, norm_method = "subtract", min_cells = 1L,
    min_chrom_distance = 10L, dataset_name = "dataset_1",
    bsgenome = bsg, verbose = FALSE
  )

  p <- plot_footprints(se, flank = 50L, flank_norm = 10L)
  expect_s3_class(p, c("patchwork", "ggplot", "gg"), exact = FALSE)
})
