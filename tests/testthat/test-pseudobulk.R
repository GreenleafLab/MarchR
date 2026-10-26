########################################################################
# .aggregate_by_groups()
########################################################################

test_that(".aggregate_by_groups on a full partition matches the BPCells kernel", {
  proj <- create_test_project()
  mat <- proj[["ATAC", by_dataset = FALSE]]
  groups <- stats::setNames(
    rep(c("A", "B"), length.out = ncol(mat)),
    colnames(mat)
  )

  expected <- BPCells::pseudobulk_matrix(mat, groups[colnames(mat)], method = "sum")
  actual <- MarchR:::.aggregate_by_groups(mat, groups)

  expect_equal(actual, expected)
})

test_that(".aggregate_by_groups drops cells with no group assignment", {
  proj <- create_test_project()
  mat <- proj[["ATAC", by_dataset = FALSE]]
  groups <- stats::setNames(
    rep(c("A", "B"), length.out = ncol(mat)),
    colnames(mat)
  )
  groups[c(1L, 2L)] <- NA

  assigned <- names(groups)[!is.na(groups)]
  expected <- BPCells::pseudobulk_matrix(
    mat[, assigned], groups[assigned], method = "sum"
  )
  actual <- MarchR:::.aggregate_by_groups(mat, groups)

  expect_equal(actual, expected)
})

test_that(".aggregate_by_groups sums overlapping groups given as a list", {
  proj <- create_test_project()
  mat <- proj[["ATAC", by_dataset = FALSE]]
  cells <- colnames(mat)
  groups <- list(G1 = cells[1:6], G2 = cells[4:10])

  dense <- as.matrix(as(mat, "dgCMatrix"))
  expected <- cbind(
    G1 = rowSums(dense[, groups$G1, drop = FALSE]),
    G2 = rowSums(dense[, groups$G2, drop = FALSE])
  )

  actual <- MarchR:::.aggregate_by_groups(mat, groups)

  expect_equal(as.matrix(as(actual, "dgCMatrix")), expected)
})

test_that(".aggregate_by_groups rejects non-sum methods for overlapping groups", {
  proj <- create_test_project()
  mat <- proj[["ATAC", by_dataset = FALSE]]
  cells <- colnames(mat)
  groups <- list(G1 = cells[1:6], G2 = cells[4:10])

  expect_error(
    MarchR:::.aggregate_by_groups(mat, groups, method = "mean"),
    "sum"
  )
})


########################################################################
# pseudobulk_fragments()
########################################################################

# Named cell -> group vector splitting the fixture's 16 cells into two groups.
pseudobulk_test_groups <- function(proj) {
  cells <- unlist(cell_names(proj), use.names = FALSE)
  stats::setNames(rep(c("A", "B"), length.out = length(cells)), cells)
}

test_that("pseudobulk_fragments returns one lazy fragment object per group", {
  proj <- create_test_project(include_fragments = TRUE)
  groups <- pseudobulk_test_groups(proj)

  pb <- pseudobulk_fragments(proj, group_by = groups, verbose = FALSE)

  expect_s3_class(pb, "MarchRPseudobulk")
  expect_setequal(names(pb$fragments), c("A", "B"))
  expect_true(all(vapply(
    pb$fragments, function(f) methods::is(f, "IterableFragments"), logical(1)
  )))
  expect_setequal(
    cellNames(pb$fragments$A),
    names(groups)[groups == "A"]
  )
})

test_that("pseudobulk_fragments collapses to a single bulk when group_by is NULL", {
  proj <- create_test_project(include_fragments = TRUE)
  all_cells <- unlist(cell_names(proj), use.names = FALSE)

  pb <- pseudobulk_fragments(proj, group_by = NULL, verbose = FALSE)

  expect_equal(names(pb$fragments), "all")
  expect_equal(nrow(pb$manifest), 1L)
  expect_equal(pb$manifest$n_cells, length(all_cells))
  expect_setequal(cellNames(pb$fragments$all), all_cells)
})

test_that("pseudobulk_fragments partitions fragments without loss or overlap", {
  proj <- create_test_project(include_fragments = TRUE)
  groups <- pseudobulk_test_groups(proj)

  pb <- pseudobulk_fragments(proj, group_by = groups, verbose = FALSE)

  total <- sum(vapply(pb$fragments, function(f) nrow(as.data.frame(f)), integer(1)))
  all_frags <- .resolve_project_fragments(
    proj, names(proj$datasets), "fragments",
    blacklist = FALSE, exclude_chr = "chrM", verbose = FALSE
  )
  expect_equal(total, nrow(as.data.frame(all_frags)))
  expect_length(intersect(cellNames(pb$fragments$A), cellNames(pb$fragments$B)), 0L)
})

test_that("pseudobulk_fragments logs NA labels, blacklist, depth, and dropped groups", {
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_test_project(include_fragments = TRUE)
  cells <- unlist(cell_names(proj), use.names = FALSE)
  groups <- stats::setNames(rep(c("A", "B", "C"), c(8, 6, 2)), cells)
  groups[1:2] <- NA
  run <- function(verbose) {
    pseudobulk_fragments(
      proj, group_by = groups, min_fragments = 50, on_low_depth = "drop", verbose = verbose
    )
  }

  lines <- .strip_log(capture_messages(pb <- run(TRUE)))
  expect_length(lines, 6)
  expect_identical(lines, c(
    "Pseudobulk: 14 cells in 3 groups by 'custom_groups', 3 datasets",
    "Dropped 2 cells with NA group labels",
    "Skipped blacklist filtering (no blacklist in project genome)",
    "Measured depth of 14 cells [Xs]",
    "Dropped 1 group below 50 fragments: C",
    "Pseudobulk finished [Xs]: 2 fragment sets (156 fragments)"
  ))
  expect_named(pb$fragments, c("A", "B"))
  expect_no_message(run(FALSE))

  many <- stats::setNames(paste0("G", rep(1:8, each = 2)), cells)
  lines <- .strip_log(capture_messages(pseudobulk_fragments(
    proj, group_by = many, min_fragments = 1e9, on_low_depth = "drop", verbose = TRUE
  )))
  expect_identical(
    lines[4], "Dropped 8 groups below 1,000,000,000 fragments: G1, G2, G3, G4, G5, and 3 more"
  )
})

test_that("pseudobulk_fragments omits the group_by clause for a single bulk", {
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_test_project(include_fragments = TRUE)

  lines <- .strip_log(capture_messages(pseudobulk_fragments(proj, group_by = NULL, verbose = TRUE)))
  expect_identical(lines, c(
    "Pseudobulk: 16 cells in 1 group, 3 datasets",
    "Skipped blacklist filtering (no blacklist in project genome)",
    "Measured depth of 16 cells [Xs]",
    "Pseudobulk finished [Xs]: 1 fragment set (208 fragments)"
  ))
})

test_that("pseudobulk_fragments reads depth from stored fragment QC without a depth pass", {
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_test_project(include_fragments = TRUE)
  for (ds in names(proj$datasets)) {
    proj$datasets[[ds]]$qc_frags$fragments <- data.frame(
      cellName = cell_names(proj$datasets[[ds]]), nFrags = 10, TSSEnrichment = 5
    )
  }

  lines <- .strip_log(capture_messages(
    pb <- pseudobulk_fragments(proj, group_by = NULL, verbose = TRUE)
  ))
  expect_identical(lines, c(
    "Pseudobulk: 16 cells in 1 group, 3 datasets",
    "Skipped blacklist filtering (no blacklist in project genome)",
    "Pseudobulk finished [Xs]: 1 fragment set (160 fragments)"
  ))
  expect_equal(pb$manifest$median_tss_enrichment, 5)
})


########################################################################
# write_pseudobulk_fragments()
########################################################################

test_that("write_pseudobulk_fragments round-trips each group's fragments", {
  proj <- create_test_project(include_fragments = TRUE)
  groups <- pseudobulk_test_groups(proj)
  pb <- pseudobulk_fragments(proj, group_by = groups, verbose = FALSE)
  out <- withr::local_tempdir()

  pb <- write_pseudobulk_fragments(pb, out, verbose = FALSE)

  path <- pb$manifest$fragments_path[pb$manifest$group == "A"]
  expect_true(file.exists(path))

  sorted_key <- function(d) sort(paste(d$chr, d$start, d$end, d$cell_id))
  written <- as.data.frame(open_fragments_10x(path, comment = ""))
  expect_equal(sorted_key(written), sorted_key(as.data.frame(pb$fragments$A)))
})

test_that("write_pseudobulk_fragments logs one line per group", {
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_test_project(include_fragments = TRUE)
  pb <- pseudobulk_fragments(proj, group_by = pseudobulk_test_groups(proj), verbose = FALSE)
  out <- withr::local_tempdir()

  lines <- .strip_log(capture_messages(write_pseudobulk_fragments(pb, out, verbose = TRUE)))
  expect_length(lines, 4)
  expect_identical(lines, c(
    sprintf("Fragment export: 2 groups to '%s'", out),
    "A: wrote fragments for 8 cells [Xs]",
    "B: wrote fragments for 8 cells [Xs]",
    "Fragment export finished [Xs]: added manifest column 'fragments_path' (2 files)"
  ))
  expect_no_message(write_pseudobulk_fragments(pb, out, verbose = FALSE))
})


########################################################################
# write_pseudobulk_coverage()
########################################################################

test_that("write_pseudobulk_coverage writes per-group base-resolution insertions", {
  proj <- create_test_project(include_fragments = TRUE)
  groups <- pseudobulk_test_groups(proj)
  pb <- pseudobulk_fragments(proj, group_by = groups, verbose = FALSE)
  out <- withr::local_tempdir()

  pb <- write_pseudobulk_coverage(pb, out, verbose = FALSE)

  expect_setequal(basename(pb$manifest$coverage_path), c("A.bedGraph", "B.bedGraph"))

  path <- pb$manifest$coverage_path[pb$manifest$group == "A"]
  bg <- utils::read.table(path, col.names = c("chr", "start", "end", "score"))

  # insertion_mode = "both" records one insertion at each fragment end
  expect_equal(sum(bg$score), 2 * nrow(as.data.frame(pb$fragments$A)))
})

test_that("write_pseudobulk_coverage keeps groups separate", {
  proj <- create_test_project(include_fragments = TRUE)
  groups <- pseudobulk_test_groups(proj)
  pb <- pseudobulk_fragments(proj, group_by = groups, verbose = FALSE)
  out <- withr::local_tempdir()

  pb <- write_pseudobulk_coverage(pb, out, verbose = FALSE)

  total <- sum(vapply(pb$manifest$coverage_path, function(p) {
    sum(utils::read.table(p, col.names = c("chr", "start", "end", "score"))$score)
  }, numeric(1)))

  all_frags <- sum(vapply(pb$fragments, function(f) nrow(as.data.frame(f)), integer(1)))
  expect_equal(total, 2 * all_frags)
})

test_that("write_pseudobulk_coverage logs its single pass", {
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_test_project(include_fragments = TRUE)
  pb <- pseudobulk_fragments(proj, group_by = pseudobulk_test_groups(proj), verbose = FALSE)
  out <- withr::local_tempdir()

  lines <- .strip_log(capture_messages(write_pseudobulk_coverage(pb, out, verbose = TRUE)))
  expect_length(lines, 3)
  expect_identical(lines, c(
    "Coverage export: 2 groups (both ends, no normalization, 1 bp tiles)",
    "Wrote 2 bedGraphs in one pass [Xs]",
    "Coverage export finished [Xs]: added manifest column 'coverage_path' (2 bedGraphs)"
  ))
  expect_no_message(write_pseudobulk_coverage(pb, out, verbose = FALSE))
})


########################################################################
# write_pseudobulk_bigwig()
########################################################################

pseudobulk_test_chrom_sizes <- function() {
  tibble::tibble(chr = "chr1", start = 0L, end = 1000L)
}

test_that("write_pseudobulk_chrom_sizes writes a 2-column headerless file", {
  proj <- create_test_project(include_fragments = TRUE)
  pb <- pseudobulk_fragments(proj, group_by = NULL, verbose = FALSE)
  out <- withr::local_tempdir()

  pb <- write_pseudobulk_chrom_sizes(pb, out, pseudobulk_test_chrom_sizes())

  path <- file.path(out, "chrom.sizes")
  expect_true(file.exists(path))

  sizes <- utils::read.table(path, sep = "\t")
  expect_equal(ncol(sizes), 2L)
  expect_equal(sizes$V1, "chr1")
  expect_equal(sizes$V2, 1000L)
  expect_equal(pb$params$chrom_sizes_path, path)
})

test_that("write_pseudobulk_chrom_sizes warns when a fragment chromosome is missing", {
  proj <- create_test_project(include_fragments = TRUE)
  pb <- pseudobulk_fragments(proj, group_by = NULL, verbose = FALSE)
  out <- withr::local_tempdir()

  expect_warning(
    write_pseudobulk_chrom_sizes(
      pb, out, tibble::tibble(chr = "chr9", start = 0L, end = 1000L)
    ),
    "chr1"
  )
})

test_that("write_pseudobulk_fragments omits the 10x count column by default", {
  proj <- create_test_project(include_fragments = TRUE)
  pb <- pseudobulk_fragments(proj, group_by = NULL, verbose = FALSE)
  out <- withr::local_tempdir()

  pb <- write_pseudobulk_fragments(pb, out, verbose = FALSE)
  line <- readLines(gzfile(pb$manifest$fragments_path[[1]]), n = 1L)

  expect_length(strsplit(line, "\t")[[1]], 4L)
})

test_that("write_pseudobulk_bigwig degrades gracefully without the converter", {
  proj <- create_test_project(include_fragments = TRUE)
  pb <- pseudobulk_fragments(
    proj, group_by = pseudobulk_test_groups(proj), verbose = FALSE
  )
  out <- withr::local_tempdir()
  pb <- write_pseudobulk_coverage(pb, out, verbose = FALSE)

  expect_warning(
    pb <- write_pseudobulk_bigwig(
      pb, out,
      chrom_sizes = pseudobulk_test_chrom_sizes(),
      executable = "definitely-not-a-real-binary",
      verbose = FALSE
    ),
    "not found on PATH"
  )

  # bedGraphs must survive so the export as a whole is still usable
  expect_true(all(file.exists(pb$manifest$coverage_path)))
  expect_true(all(is.na(pb$manifest$bigwig_path)))
})

test_that("write_pseudobulk_bigwig requires coverage to have been written", {
  proj <- create_test_project(include_fragments = TRUE)
  pb <- pseudobulk_fragments(
    proj, group_by = pseudobulk_test_groups(proj), verbose = FALSE
  )
  out <- withr::local_tempdir()

  expect_error(
    write_pseudobulk_bigwig(
      pb, out, chrom_sizes = pseudobulk_test_chrom_sizes(), verbose = FALSE
    ),
    "write_pseudobulk_coverage"
  )
})

test_that("write_pseudobulk_bigwig converts bedGraphs when the converter exists", {
  skip_if_not(nzchar(Sys.which("bedGraphToBigWig")), "bedGraphToBigWig not installed")

  proj <- create_test_project(include_fragments = TRUE)
  pb <- pseudobulk_fragments(
    proj, group_by = pseudobulk_test_groups(proj), verbose = FALSE
  )
  out <- withr::local_tempdir()
  pb <- write_pseudobulk_coverage(pb, out, verbose = FALSE)
  pb <- write_pseudobulk_bigwig(
    pb, out, chrom_sizes = pseudobulk_test_chrom_sizes(), verbose = FALSE
  )

  expect_true(all(file.exists(pb$manifest$bigwig_path)))
})

test_that("write_pseudobulk_bigwig quotes paths with spaces for the converter", {
  skip_on_os("windows")
  proj <- create_test_project(include_fragments = TRUE)
  pb <- pseudobulk_fragments(
    proj, group_by = pseudobulk_test_groups(proj), verbose = FALSE
  )
  out <- file.path(withr::local_tempdir(), "out dir")
  pb <- write_pseudobulk_coverage(pb, out, verbose = FALSE)
  converter <- withr::local_tempfile(fileext = ".sh")
  writeLines(c("#!/bin/sh", '[ "$#" -eq 3 ] || exit 2', 'touch "$3"'), converter)
  Sys.chmod(converter, "0755")

  pb <- write_pseudobulk_bigwig(
    pb, out, chrom_sizes = pseudobulk_test_chrom_sizes(), executable = converter, verbose = FALSE
  )

  expect_true(all(file.exists(pb$manifest$bigwig_path)))
})

# Fake converter that prints to stdout and stderr, succeeds only when both are discarded, and exits 3
# for `fail_group`.
fake_bigwig_converter <- function(fail_group = "none", env = parent.frame()) {
  path <- withr::local_tempfile(fileext = ".sh", .local_envir = env)
  writeLines(c(
    "#!/bin/sh",
    "echo converter stdout",
    "echo converter stderr >&2",
    sprintf('case "$1" in */%s.bedGraph) exit 3 ;; esac', fail_group),
    "[ /dev/stdout -ef /dev/null ] && [ /dev/stderr -ef /dev/null ] || exit 9",
    'touch "$3"'
  ), path)
  Sys.chmod(path, "0755")
  path
}

test_that("write_pseudobulk_bigwig logs each conversion and silences the converter", {
  skip_on_os("windows")
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_test_project(include_fragments = TRUE)
  pb <- pseudobulk_fragments(proj, group_by = pseudobulk_test_groups(proj), verbose = FALSE)
  out <- withr::local_tempdir()
  pb <- write_pseudobulk_coverage(pb, out, verbose = FALSE)
  converter <- fake_bigwig_converter()
  convert <- function(verbose) {
    write_pseudobulk_bigwig(
      pb, out, chrom_sizes = pseudobulk_test_chrom_sizes(), executable = converter, verbose = verbose
    )
  }

  expect_output(lines <- .strip_log(capture_messages(res <- convert(TRUE))), NA)
  expect_length(lines, 4)
  expect_identical(lines, c(
    sprintf("bigWig export: 2 bedGraphs with '%s'", converter),
    "A: converted to bigWig [Xs]",
    "B: converted to bigWig [Xs]",
    "bigWig export finished [Xs]: added manifest column 'bigwig_path' (2 bigWigs)"
  ))
  expect_true(all(file.exists(res$manifest$bigwig_path)))
  expect_no_message(expect_output(convert(FALSE), NA))
})

test_that("write_pseudobulk_bigwig warns and logs a failed conversion", {
  skip_on_os("windows")
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_test_project(include_fragments = TRUE)
  pb <- pseudobulk_fragments(proj, group_by = pseudobulk_test_groups(proj), verbose = FALSE)
  out <- withr::local_tempdir()
  pb <- write_pseudobulk_coverage(pb, out, verbose = FALSE)
  converter <- fake_bigwig_converter(fail_group = "B")
  convert <- function(verbose) {
    write_pseudobulk_bigwig(
      pb, out, chrom_sizes = pseudobulk_test_chrom_sizes(), executable = converter, verbose = verbose
    )
  }

  expect_warning(
    lines <- .strip_log(capture_messages(res <- convert(TRUE))),
    "bedGraphToBigWig failed for group 'B' (exit 3).", fixed = TRUE
  )
  expect_length(lines, 4)
  expect_identical(lines, c(
    sprintf("bigWig export: 2 bedGraphs with '%s'", converter),
    "A: converted to bigWig [Xs]",
    "B: conversion failed (exit 3) [Xs]",
    "bigWig export finished [Xs]: added manifest column 'bigwig_path' (1 of 2 bigWigs)"
  ))
  expect_identical(is.na(res$manifest$bigwig_path), c(FALSE, TRUE))
  expect_no_message(expect_warning(convert(FALSE), "group 'B'"))
})


########################################################################
# write_pseudobulk_peaks()
########################################################################

# Peak set including a summit clamped at a chromosome start, where the summit
# offset is NOT extend_summits.
pseudobulk_test_peaks <- function(group_name, summits = c(1000L, 100L)) {
  tibble::tibble(
    chr = "chr1",
    start = pmax(summits - 250L, 0L),
    end = summits + 251L,
    summit_pos = summits,
    peak_score = c(12.5, 8.25),
    group_name = group_name,
    reproducibility = 2L
  )
}

pseudobulk_with_peaks <- function() {
  proj <- create_test_project(include_fragments = TRUE)
  proj$peak_set <- pseudobulk_test_peaks("A")
  proj$group_peak_sets <- list(
    A = pseudobulk_test_peaks("A"),
    B = pseudobulk_test_peaks("B")
  )
  pseudobulk_fragments(
    proj, group_by = pseudobulk_test_groups(proj), verbose = FALSE
  )
}

test_that("write_pseudobulk_peaks writes 10-column narrowPeak per group", {
  pb <- pseudobulk_with_peaks()
  out <- withr::local_tempdir()

  pb <- write_pseudobulk_peaks(pb, out, scope = "group", verbose = FALSE)

  path <- pb$manifest$peaks_path[pb$manifest$group == "A"]
  expect_true(file.exists(path))

  bed <- utils::read.table(path, sep = "\t")
  expect_equal(ncol(bed), 10L)
  expect_equal(nrow(bed), 2L)
})

test_that("write_pseudobulk_peaks records an exact summit offset for clamped peaks", {
  pb <- pseudobulk_with_peaks()
  out <- withr::local_tempdir()

  pb <- write_pseudobulk_peaks(pb, out, scope = "group", verbose = FALSE)
  bed <- utils::read.table(
    pb$manifest$peaks_path[pb$manifest$group == "A"], sep = "\t"
  )

  # summit 1000 -> start 750 -> offset 250; summit 100 -> clamped start 0 -> offset 100
  expect_equal(bed$V10, c(250L, 100L))
  expect_equal(bed$V2 + bed$V10, c(1000L, 100L))
})

test_that("write_pseudobulk_peaks writes the union set when scope is union", {
  pb <- pseudobulk_with_peaks()
  out <- withr::local_tempdir()

  pb <- write_pseudobulk_peaks(pb, out, scope = "union", verbose = FALSE)

  expect_true(file.exists(file.path(out, "peaks", "union.narrowPeak")))
})

test_that("write_pseudobulk_peaks logs one collapsed write step", {
  withr::local_options(rlib_message_verbosity = "verbose")
  pb <- pseudobulk_with_peaks()
  out <- withr::local_tempdir()
  export <- function(pb, scope) {
    .strip_log(capture_messages(write_pseudobulk_peaks(pb, out, scope = scope, verbose = TRUE)))
  }

  expect_identical(export(pb, "group"), c(
    sprintf("Peak export: 2 groups to '%s'", out),
    "Wrote 2 group peak files (2 peaks) [Xs]",
    "Peak export finished [Xs]: added manifest column 'peaks_path' (2 files)"
  ))
  expect_identical(export(pb, "union"), c(
    sprintf("Peak export: union to '%s'", out),
    "Wrote union (2 peaks) [Xs]",
    "Peak export finished [Xs]: wrote union peak file"
  ))

  pb$group_peak_sets$B <- pb$group_peak_sets$B[1, ]
  lines <- export(pb, "both")
  expect_length(lines, 3)
  expect_identical(lines, c(
    sprintf("Peak export: union and 2 groups to '%s'", out),
    "Wrote union (2 peaks) and 2 group peak files (1-2 peaks) [Xs]",
    "Peak export finished [Xs]: added manifest column 'peaks_path' (2 files)"
  ))
  expect_no_message(write_pseudobulk_peaks(pb, out, verbose = FALSE))

  pb$group_peak_sets$A <- pb$group_peak_sets$A[1, ]
  expect_identical(export(pb, "group")[2], "Wrote 2 group peak files (1 peak) [Xs]")
})

test_that("write_pseudobulk_peaks errors for group scope without per-group sets", {
  proj <- create_test_project(include_fragments = TRUE)
  pb <- pseudobulk_fragments(
    proj, group_by = pseudobulk_test_groups(proj), verbose = FALSE
  )
  out <- withr::local_tempdir()

  expect_error(
    write_pseudobulk_peaks(pb, out, scope = "group", verbose = FALSE),
    "add_reproducible_peak_set"
  )
})

test_that("write_pseudobulk_peaks checks peak sets before writing any peak file", {
  pb <- pseudobulk_with_peaks()
  pb$group_peak_sets <- NULL
  out <- withr::local_tempdir()

  expect_error(write_pseudobulk_peaks(pb, out, verbose = FALSE), "per-group peak sets")
  expect_false(file.exists(file.path(out, "peaks", "union.narrowPeak")))
  expect_false(dir.exists(file.path(out, "peaks")))
})


########################################################################
# Depth gate
########################################################################

test_that("pseudobulk_fragments reports depths without gating by default", {
  proj <- create_test_project(include_fragments = TRUE)
  pb <- pseudobulk_fragments(
    proj, group_by = pseudobulk_test_groups(proj), verbose = FALSE
  )

  expect_true("n_fragments" %in% names(pb$manifest))
  expect_true(all(is.na(pb$manifest$passed_depth_gate)))
})

test_that("pseudobulk_fragments aborts below min_fragments when asked", {
  proj <- create_test_project(include_fragments = TRUE)

  expect_error(
    pseudobulk_fragments(
      proj,
      group_by = pseudobulk_test_groups(proj),
      min_fragments = 1e9,
      on_low_depth = "abort",
      verbose = FALSE
    ),
    "depth"
  )
})

test_that("pseudobulk_fragments drops shallow groups when on_low_depth is drop", {
  proj <- create_test_project(include_fragments = TRUE)

  pb <- pseudobulk_fragments(
    proj,
    group_by = pseudobulk_test_groups(proj),
    min_fragments = 1e9,
    on_low_depth = "drop",
    verbose = FALSE
  )

  expect_length(pb$fragments, 0L)
  expect_equal(nrow(pb$manifest), 2L)
  expect_true(all(!pb$manifest$passed_depth_gate))
})

test_that("pseudobulk_fragments warns below min_fragments by default", {
  proj <- create_test_project(include_fragments = TRUE)

  expect_warning(
    pb <- pseudobulk_fragments(
      proj, group_by = pseudobulk_test_groups(proj), min_fragments = 1e9, verbose = FALSE
    ),
    "below the min_fragments depth floor"
  )
  expect_length(pb$fragments, 2L)
})


########################################################################
# write_pseudobulk_manifest()
########################################################################

test_that("write_pseudobulk_manifest round-trips through TSV and JSON", {
  skip_if_not_installed("jsonlite")
  pb <- pseudobulk_with_peaks()
  out <- withr::local_tempdir()

  pb <- write_pseudobulk_fragments(pb, out, verbose = FALSE)
  pb <- write_pseudobulk_manifest(pb, out)

  tsv <- file.path(out, "manifest.tsv")
  json <- file.path(out, "manifest.json")
  expect_true(file.exists(tsv))
  expect_true(file.exists(json))

  back <- utils::read.delim(tsv, stringsAsFactors = FALSE)
  expect_setequal(back$group, pb$manifest$group)
  expect_true("fragments_path" %in% names(back))

  parsed <- jsonlite::fromJSON(json)
  expect_setequal(parsed$manifest$group, pb$manifest$group)
  expect_equal(parsed$params$exclude_chr, "chrM")
})


########################################################################
# print.MarchRPseudobulk()
########################################################################

test_that("print.MarchRPseudobulk summarizes groups and depths", {
  proj <- create_test_project(include_fragments = TRUE)
  pb <- pseudobulk_fragments(
    proj, group_by = pseudobulk_test_groups(proj), verbose = FALSE
  )

  expect_output(print(pb), "MarchRPseudobulk")
  expect_output(print(pb), "2 groups")
})


########################################################################
# write_sce2g_inputs()
########################################################################

sce2g_test_pb <- function(proj) {
  pseudobulk_fragments(
    proj, group_by = pseudobulk_test_groups(proj), blacklist = FALSE, verbose = FALSE
  )
}

test_that("write_sce2g_inputs writes indexed 5-column fragments, h5ad RNA, and the cluster table", {
  skip_if_not_installed("Rsamtools")
  proj <- create_test_project(include_fragments = TRUE)
  pb <- sce2g_test_pb(proj)
  rna <- proj[["RNA", by_dataset = FALSE]]
  out <- withr::local_tempdir()

  pb <- write_sce2g_inputs(pb, out, rna = rna, verbose = FALSE)

  frag <- pb$manifest$fragments_path[pb$manifest$group == "A"]
  expect_true("chr1" %in% Rsamtools::headerTabix(frag)$seqnames)
  expect_length(strsplit(readLines(gzfile(frag), n = 1L), "\t")[[1]], 5L)
  sorted_key <- function(d) sort(paste(d$chr, d$start, d$end, d$cell_id))
  written <- as.data.frame(open_fragments_10x(frag, comment = ""))
  expect_equal(sorted_key(written), sorted_key(as.data.frame(pb$fragments$A)))

  h5ad <- open_matrix_anndata_hdf5(pb$manifest$rna_path[pb$manifest$group == "A"])
  expect_setequal(colnames(h5ad), cellNames(pb$fragments$A))
  expect_equal(
    as.matrix(as(h5ad, "dgCMatrix")),
    as.matrix(as(rna[, colnames(h5ad)], "dgCMatrix"))
  )

  config <- utils::read.delim(pb$params$sce2g_config_path, colClasses = "character")
  expect_named(config, c(
    "cluster", "rna_matrix_file", "atac_frag_file", "HiC_file", "HiC_type",
    "HiC_resolution", "alt_TSS", "alt_genes", "model_dir"
  ))
  expect_setequal(config$cluster, c("A", "B"))
  expect_equal(config$model_dir, rep("models/multiome_powerlaw_v3", 2))
  expect_equal(config$atac_frag_file[config$cluster == "A"], normalizePath(frag))
})

test_that("write_sce2g_inputs logs nested fragment lines and collapsed steps", {
  skip_if_not_installed("Rsamtools")
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_test_project(include_fragments = TRUE)
  pb <- sce2g_test_pb(proj)
  rna <- proj[["RNA", by_dataset = FALSE]]
  out <- withr::local_tempdir()
  finished <- "scE2G inputs finished [Xs]: run scE2G with --config cell_clusters="

  lines <- .strip_log(capture_messages(res <- write_sce2g_inputs(pb, out, rna = rna, verbose = TRUE)))
  expect_length(lines, 6)
  expect_identical(lines, c(
    "scE2G inputs: 2 clusters, model multiome_powerlaw_v3",
    "A: wrote fragments for 8 cells [Xs]",
    "B: wrote fragments for 8 cells [Xs]",
    "Compressed and indexed 2 fragment files [Xs]",
    "Wrote RNA counts for 2 clusters [Xs]",
    paste0(finished, res$params$sce2g_config_path)
  ))
  expect_no_message(write_sce2g_inputs(pb, out, rna = rna, verbose = FALSE))

  lines <- .strip_log(capture_messages(res <- write_sce2g_inputs(pb, out, verbose = TRUE)))
  expect_identical(lines, c(
    "scE2G inputs: 2 clusters, model scATAC_powerlaw_v3",
    "A: wrote fragments for 8 cells [Xs]",
    "B: wrote fragments for 8 cells [Xs]",
    "Compressed and indexed 2 fragment files [Xs]",
    paste0(finished, res$params$sce2g_config_path)
  ))
})

test_that("write_sce2g_inputs defaults to the ATAC-only model without RNA", {
  skip_if_not_installed("Rsamtools")
  proj <- create_test_project(include_fragments = TRUE)
  out <- withr::local_tempdir()

  pb <- write_sce2g_inputs(sce2g_test_pb(proj), out, verbose = FALSE)

  config <- utils::read.delim(pb$params$sce2g_config_path, colClasses = "character")
  expect_equal(config$model_dir, rep("models/scATAC_powerlaw_v3", 2))
  expect_equal(config$rna_matrix_file, rep("", 2))
  expect_false("rna_path" %in% names(pb$manifest))
})

test_that("write_sce2g_inputs rejects inputs scE2G cannot use", {
  skip_if_not_installed("Rsamtools")
  proj <- create_test_project(include_fragments = TRUE)
  pb <- sce2g_test_pb(proj)
  rna <- proj[["RNA", by_dataset = FALSE]]
  out <- withr::local_tempdir()

  expect_error(
    write_sce2g_inputs(pb, out, model = "multiome_powerlaw_v3", verbose = FALSE),
    "need an RNA matrix"
  )
  expect_error(
    write_sce2g_inputs(pb, out, rna = rna[, colnames(rna)[-1]], verbose = FALSE),
    "missing from the columns of `rna`"
  )
  dup <- rna
  rownames(dup) <- rep(rownames(rna)[1], nrow(rna))
  expect_error(write_sce2g_inputs(pb, out, rna = dup, verbose = FALSE), "unique gene names")

  ensembl_style <- pb
  chrNames(ensembl_style$fragments_all) <- sub("^chr", "", chrNames(pb$fragments_all))
  expect_error(write_sce2g_inputs(ensembl_style, out, verbose = FALSE), "UCSC chromosome names")
})

test_that("write_sce2g_inputs warns only for multiome clusters scE2G will subsample", {
  skip_if_not_installed("Rsamtools")
  proj <- create_test_project(include_fragments = TRUE)
  pb <- sce2g_test_pb(proj)
  pb$manifest$n_cells[pb$manifest$group == "A"] <- 20001
  rna <- proj[["RNA", by_dataset = FALSE]]
  out <- withr::local_tempdir()

  expect_warning(write_sce2g_inputs(pb, out, rna = rna, verbose = FALSE), "20,000-cell")
  expect_no_warning(write_sce2g_inputs(pb, out, verbose = FALSE))
})

test_that("write_sce2g_inputs warns when fragments were blacklist-filtered", {
  skip_if_not_installed("Rsamtools")
  proj <- create_test_project(include_fragments = TRUE)
  bl <- data.frame(chr = "chr1", start = 0L, end = 10L)
  pb <- pseudobulk_fragments(
    proj, group_by = pseudobulk_test_groups(proj), blacklist = bl, verbose = FALSE
  )
  out <- withr::local_tempdir()

  expect_warning(write_sce2g_inputs(pb, out, verbose = FALSE), "blacklist = FALSE")
})
