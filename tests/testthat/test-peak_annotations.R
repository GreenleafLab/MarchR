test_that(".peak_set_to_granges builds a GRanges from peak_set tibble", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  gr <- MarchR:::.peak_set_to_granges(proj$peak_set)
  expect_s4_class(gr, "GRanges")
  expect_equal(length(gr), nrow(proj$peak_set))
  expect_equal(as.character(GenomicRanges::seqnames(gr)), proj$peak_set$chr)
  expect_equal(GenomicRanges::start(gr), proj$peak_set$start + 1)
  expect_equal(GenomicRanges::end(gr), proj$peak_set$end)
  expect_equal(GenomicRanges::width(gr), proj$peak_set$end - proj$peak_set$start)
})

test_that(".coerce_to_grangeslist accepts a single GRanges", {
  skip_if_not_installed("GenomicRanges")
  gr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1000, 2000))
  grl <- MarchR:::.coerce_to_grangeslist(gr)
  expect_s4_class(grl, "CompressedGRangesList")
  expect_equal(length(grl), 1)
  expect_equal(names(grl), "Region_1")
})

test_that(".coerce_to_grangeslist passes through GRangesList", {
  skip_if_not_installed("GenomicRanges")
  grl_in <- GenomicRanges::GRangesList(
    A = GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 100)),
    B = GenomicRanges::GRanges("chr2", IRanges::IRanges(1, 100))
  )
  grl_out <- MarchR:::.coerce_to_grangeslist(grl_in)
  expect_equal(names(grl_out), c("A", "B"))
})

test_that(".coerce_to_grangeslist accepts a list of GRanges", {
  skip_if_not_installed("GenomicRanges")
  lst <- list(
    A = GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 100)),
    B = GenomicRanges::GRanges("chr2", IRanges::IRanges(1, 100))
  )
  grl <- MarchR:::.coerce_to_grangeslist(lst)
  expect_s4_class(grl, "CompressedGRangesList")
  expect_equal(names(grl), c("A", "B"))
})

test_that(".coerce_to_grangeslist rejects unsupported input", {
  expect_error(MarchR:::.coerce_to_grangeslist(42), "GRanges")
})

test_that(".coerce_to_grangeslist rejects partially-named character paths", {
  paths <- c(A = "a.bed", "b.bed", C = "c.bed")
  expect_error(MarchR:::.coerce_to_grangeslist(paths), "non-empty")
})

test_that(".coerce_to_grangeslist rejects NA-named GRangesList", {
  skip_if_not_installed("GenomicRanges")
  grl_in <- GenomicRanges::GRangesList(
    A = GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 100)),
    GenomicRanges::GRanges("chr2", IRanges::IRanges(1, 100))
  )
  names(grl_in)[2] <- NA_character_
  expect_error(MarchR:::.coerce_to_grangeslist(grl_in), "non-empty")
})

test_that("add_peak_annotations rejects multi-element name", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  gr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000))
  expect_error(
    add_peak_annotations(proj, gr, name = c("A", "B"), verbose = FALSE),
    "single character"
  )
})

test_that("add_peak_gc errors when project has no peak set", {
  proj <- create_test_project()           # no peak_set
  expect_error(
    add_peak_gc(proj, bsgenome = NULL, verbose = FALSE),
    "no peak set"
  )
})

test_that("add_peak_gc populates idx and gc on peak_set", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  bsg <- BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38

  proj <- create_test_project_with_peaks()
  proj <- add_peak_gc(proj, bsg, verbose = FALSE)

  expect_true("gc"  %in% colnames(proj$peak_set))
  expect_true("idx" %in% colnames(proj$peak_set))
  expect_equal(proj$peak_set$idx, seq_len(nrow(proj$peak_set)))
  expect_true(all(proj$peak_set$gc >= 0 & proj$peak_set$gc <= 1))
  expect_equal(length(proj$peak_set$gc), nrow(proj$peak_set))
})

test_that("add_peak_gc respects overwrite = FALSE", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  bsg <- BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38

  proj <- create_test_project_with_peaks()
  proj <- add_peak_gc(proj, bsg, verbose = FALSE)
  proj$peak_set$gc[1] <- 0.999  # corrupt sentinel
  expect_warning(
    proj <- add_peak_gc(proj, bsg, overwrite = FALSE, verbose = FALSE),
    "already exists"
  )
  expect_equal(proj$peak_set$gc[1], 0.999)
})

test_that("add_peak_gc respects overwrite = TRUE", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  bsg <- BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38

  proj <- create_test_project_with_peaks()
  proj <- add_peak_gc(proj, bsg, verbose = FALSE)
  proj$peak_set$gc[1] <- 0.999
  proj <- add_peak_gc(proj, bsg, overwrite = TRUE, verbose = FALSE)
  expect_lt(proj$peak_set$gc[1], 0.999)
})

test_that("add_peak_gc matches direct Biostrings computation", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  bsg <- BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38
  proj <- create_test_project_with_peaks()
  proj <- add_peak_gc(proj, bsg, verbose = FALSE)
  gr <- MarchR:::.peak_set_to_granges(proj$peak_set)
  expected <- as.numeric(Biostrings::letterFrequency(
    BSgenome::getSeq(bsg, gr), "GC", as.prob = TRUE
  ))
  expect_equal(proj$peak_set$gc, expected)
})

test_that("add_peak_gc reads exactly each peak's bases", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg19")
  bsg <- BSgenome.Hsapiens.UCSC.hg19::BSgenome.Hsapiens.UCSC.hg19
  proj <- add_peak_gc(create_test_project_with_peaks(), bsg, verbose = FALSE)
  ps <- proj$peak_set
  seqs <- BSgenome::getSeq(bsg, GenomicRanges::GRanges(ps$chr, IRanges::IRanges(ps$start + 1, ps$end)))
  expect_equal(ps$gc, as.numeric(Biostrings::letterFrequency(seqs, "GC", as.prob = TRUE)))
})

test_that("add_peak_gc reports GC content", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg19")
  withr::local_options(rlib_message_verbosity = "verbose")
  bsg <- BSgenome.Hsapiens.UCSC.hg19::BSgenome.Hsapiens.UCSC.hg19
  proj <- create_test_project_with_peaks()

  lines <- .strip_log(capture_messages(result <- add_peak_gc(proj, bsg, verbose = TRUE)))
  gc <- result$peak_set$gc
  expect_length(lines, 3)
  expect_identical(lines, c(
    "Peak GC: 10 peaks on 2 chromosomes",
    sprintf("Computed GC content (mean %.3f, range %.3f-%.3f) [Xs]", mean(gc), min(gc), max(gc)),
    "Peak GC finished [Xs]: added peak_set columns 'gc', 'idx'"
  ))
  expect_no_message(add_peak_gc(proj, bsg, verbose = FALSE))
})

test_that("add_peak_gc warns and keeps an existing gc column without logging", {
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_test_project_with_peaks()
  proj$peak_set$gc <- 0.5

  expect_no_message(expect_warning(
    result <- add_peak_gc(proj, verbose = TRUE),
    "peak_set$gc already exists; set overwrite = TRUE to recompute.",
    fixed = TRUE
  ))
  expect_equal(result$peak_set$gc, rep(0.5, 10))
  expect_equal(result$peak_set$idx, 1:10)
  expect_warning(add_peak_gc(proj, verbose = FALSE), "already exists")
})

test_that("add_peak_annotations errors when project has no peak set", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project()
  gr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 1000))
  expect_error(
    add_peak_annotations(proj, gr, verbose = FALSE),
    "no peak set"
  )
})

test_that("add_peak_annotations stores GRanges as single-element annotation", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  gr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(start = 1000000, end = 1004500))
  proj <- add_peak_annotations(proj, gr, name = "TestRegion", verbose = FALSE)

  expect_true("TestRegion" %in% names(proj$peak_annotations))
  anno <- proj$peak_annotations[["TestRegion"]]
  expect_equal(anno$type, "regions")
  expect_s4_class(anno$matches, "dgCMatrix")
  expect_s4_class(anno$positions, "CompressedGRangesList")
  expect_equal(ncol(anno$matches), 1)
  expect_equal(nrow(anno$matches), nrow(proj$peak_set))
})

test_that("add_peak_annotations stores GRangesList input with named columns", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  grl <- GenomicRanges::GRangesList(
    A = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000)),
    B = GenomicRanges::GRanges("chr2", IRanges::IRanges(2000000, 2003000))
  )
  proj <- add_peak_annotations(proj, grl, name = "Multi", verbose = FALSE)
  m <- proj$peak_annotations[["Multi"]]$matches
  expect_equal(colnames(m), c("A", "B"))
  expect_true(Matrix::nnzero(m) > 0)
})

test_that("add_peak_annotations drops zero-overlap annotations", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  grl <- GenomicRanges::GRangesList(
    Hit  = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000)),
    Miss = GenomicRanges::GRanges("chrUn_xxx", IRanges::IRanges(1, 100))
  )
  # The unmatched fixture deliberately uses a sequence level absent from peaks.
  proj <- suppressWarnings(
    add_peak_annotations(proj, grl, name = "Filt", verbose = FALSE)
  )
  m <- proj$peak_annotations[["Filt"]]$matches
  expect_equal(colnames(m), "Hit")
  expect_equal(ncol(m), 1)
})

test_that("add_peak_annotations errors on duplicate name without force", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  gr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000))
  proj <- add_peak_annotations(proj, gr, name = "Dup", verbose = FALSE)
  expect_error(
    add_peak_annotations(proj, gr, name = "Dup", verbose = FALSE),
    "already exists"
  )
})

test_that("add_peak_annotations accepts overwrite = TRUE for replacement", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  gr1 <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000))
  gr2 <- GenomicRanges::GRanges("chr2", IRanges::IRanges(2000000, 2003000))
  proj <- add_peak_annotations(proj, gr1, name = "Same", verbose = FALSE)
  expect_silent(
    proj <- add_peak_annotations(proj, gr2, name = "Same",
                                 overwrite = TRUE, verbose = FALSE)
  )
  m <- proj$peak_annotations[["Same"]]$matches
  hit_rows <- which(Matrix::rowSums(m) > 0)
  expect_true(all(proj$peak_set$chr[hit_rows] == "chr2"))
})

test_that("add_peak_annotations match matrix matches manual findOverlaps", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  gr <- GenomicRanges::GRanges(
    "chr1",
    IRanges::IRanges(start = c(1001500, 1003500), end = c(1002000, 1004000))
  )
  proj <- add_peak_annotations(proj, gr, name = "Manual", verbose = FALSE)

  peak_gr <- MarchR:::.peak_set_to_granges(proj$peak_set)
  expected_rows <- sort(unique(S4Vectors::queryHits(
    GenomicRanges::findOverlaps(peak_gr, gr, ignore.strand = TRUE)
  )))
  m <- proj$peak_annotations[["Manual"]]$matches
  observed_rows <- unname(sort(which(Matrix::rowSums(m) > 0)))
  expect_equal(observed_rows, expected_rows)
})

test_that("add_peak_annotations reports matched pairs and dropped region sets", {
  skip_if_not_installed("GenomicRanges")
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_test_project_with_peaks()
  grl <- GenomicRanges::GRangesList(
    A    = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000)),
    B    = GenomicRanges::GRanges("chr2", IRanges::IRanges(2000000, 2003000)),
    Miss = GenomicRanges::GRanges("chr1", IRanges::IRanges(5000000, 5001000))
  )

  lines <- .strip_log(capture_messages(add_peak_annotations(proj, grl, verbose = TRUE)))
  expect_length(lines, 3)
  expect_identical(lines, c(
    "Peak annotation: 'Region', 10 peaks x 3 region sets",
    # the peak at 0-based 1003000 only abuts region A
    "Matched 6 peak-region pairs, dropped 1 region set with no overlaps [Xs]",
    "Peak annotation finished [Xs]: added peak annotation 'Region' (2 region sets)"
  ))

  lines <- .strip_log(capture_messages(add_peak_annotations(proj, grl["A"], verbose = TRUE)))
  expect_identical(lines, c(
    "Peak annotation: 'Region', 10 peaks x 1 region set",
    "Matched 3 peak-region pairs [Xs]",
    "Peak annotation finished [Xs]: added peak annotation 'Region' (1 region set)"
  ))
  expect_no_message(add_peak_annotations(proj, grl, verbose = FALSE))
})

test_that("names(proj$peak_annotations) returns the names of stored annotations", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  expect_null(names(proj$peak_annotations))

  gr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000))
  proj <- add_peak_annotations(proj, gr, name = "A", verbose = FALSE)
  expect_equal(names(proj$peak_annotations), "A")
})

test_that("get_peak_annotation returns the full annotation list", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  gr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000))
  proj <- add_peak_annotations(proj, gr, name = "A", verbose = FALSE)

  anno <- get_peak_annotation(proj, "A")
  expect_equal(anno$name, "A")
  expect_equal(anno$type, "regions")
  expect_s4_class(anno$matches, "dgCMatrix")
})

test_that("get_peak_annotation errors on missing name", {
  proj <- create_test_project_with_peaks()
  expect_error(
    get_peak_annotation(proj, "nonexistent"),
    "not found"
  )
})

test_that("get_matches returns the dgCMatrix", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  gr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000))
  proj <- add_peak_annotations(proj, gr, name = "A", verbose = FALSE)

  m <- get_matches(proj, "A")
  expect_s4_class(m, "dgCMatrix")
  expect_equal(nrow(m), nrow(proj$peak_set))
})

test_that("get_positions with anno = NULL returns whole GRangesList", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  grl <- GenomicRanges::GRangesList(
    A = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000)),
    B = GenomicRanges::GRanges("chr2", IRanges::IRanges(2000000, 2003000))
  )
  proj <- add_peak_annotations(proj, grl, name = "Multi", verbose = FALSE)

  pos <- get_positions(proj, "Multi")
  expect_s4_class(pos, "CompressedGRangesList")
  expect_equal(length(pos), 2)
})

test_that("get_positions with anno = name returns subset GRangesList (ArchR grep semantics)", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  grl <- GenomicRanges::GRangesList(
    A = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000)),
    B = GenomicRanges::GRanges("chr2", IRanges::IRanges(2000000, 2003000))
  )
  proj <- add_peak_annotations(proj, grl, name = "Multi", verbose = FALSE)

  pos_a <- get_positions(proj, "Multi", anno = "A")
  expect_s4_class(pos_a, "CompressedGRangesList")
  expect_equal(length(pos_a), 1)
  expect_equal(names(pos_a), "A")
})

test_that("get_positions anno is case-insensitive partial match (ArchR grep semantics)", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  grl <- GenomicRanges::GRangesList(
    CEBPA_1 = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000)),
    CEBPB_2 = GenomicRanges::GRanges("chr2", IRanges::IRanges(2000000, 2003000)),
    GATA1_3 = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000))
  )
  proj <- add_peak_annotations(proj, grl, name = "Motif", verbose = FALSE)

  pos_cebp <- get_positions(proj, "Motif", anno = "CEBP")
  expect_equal(length(pos_cebp), 2)
  expect_true(all(c("CEBPA_1", "CEBPB_2") %in% names(pos_cebp)))

  pos_gata <- get_positions(proj, "Motif", anno = "gata")
  expect_equal(length(pos_gata), 1)
  expect_equal(names(pos_gata), "GATA1_3")
})

test_that("get_positions errors on unknown anno entry", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  gr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000))
  proj <- add_peak_annotations(proj, gr, name = "Solo", verbose = FALSE)
  expect_error(
    get_positions(proj, "Solo", anno = "ghost"),
    "not found"
  )
})

test_that("get_matches errors on empty project with (none) hint", {
  proj <- create_test_project_with_peaks()
  expect_error(get_matches(proj, "anything"), "Available: \\(none\\)")
})

test_that("get_peak_annotation rejects multi-element name", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  gr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000))
  proj <- add_peak_annotations(proj, gr, name = "A", verbose = FALSE)
  expect_error(
    get_peak_annotation(proj, c("A", "B")),
    "single character"
  )
})

test_that("print.MarchRProject truncates long peak_annotations lists", {
  skip_if_not_installed("GenomicRanges")
  proj <- create_test_project_with_peaks()
  for (i in 1:8) {
    proj <- add_peak_annotations(
      proj,
      GenomicRanges::GRanges("chr1", IRanges::IRanges(1000000, 1003000)),
      name = sprintf("Anno%02d", i),
      verbose = FALSE
    )
  }
  out <- capture.output(print(proj))
  anno_line <- out[grepl("Anno0[0-9]", out)]
  expect_true(any(grepl("\\.\\.\\.", anno_line)),
              info = "Long annotation list should be truncated with ellipsis")
})


test_that(".summarize_chromvar_motifs extracts TF name from chromVARmotifs LINE pattern", {
  skip_if_not_installed("TFBSTools")
  m1 <- TFBSTools::PWMatrix(
    ID   = "ENSG00000245848_LINE568_CEBPA_D_N4",
    name = "CEBPA",
    profileMatrix = matrix(0.25, 4, 6, dimnames = list(c("A","C","G","T"), NULL))
  )
  m2 <- TFBSTools::PWMatrix(
    ID   = "ENSG00000172216_LINE569_CEBPB_D_N5",
    name = "CEBPB",
    profileMatrix = matrix(0.25, 4, 6, dimnames = list(c("A","C","G","T"), NULL))
  )
  pwms <- TFBSTools::PWMatrixList(m1, m2)
  out <- MarchR:::.summarize_chromvar_motifs(pwms)
  expect_equal(names(out), c("CEBPA_1", "CEBPB_2"))
})

test_that(".summarize_chromvar_motifs falls back to make.names for non-LINE names", {
  skip_if_not_installed("TFBSTools")
  m1 <- TFBSTools::PWMatrix(
    ID = "id_A", name = "TF.A",
    profileMatrix = matrix(0.25, 4, 6, dimnames = list(c("A","C","G","T"), NULL))
  )
  m2 <- TFBSTools::PWMatrix(
    ID = "id_B", name = "TF B",
    profileMatrix = matrix(0.25, 4, 6, dimnames = list(c("A","C","G","T"), NULL))
  )
  pwms <- TFBSTools::PWMatrixList(m1, m2)
  out <- MarchR:::.summarize_chromvar_motifs(pwms)
  # make.names("TF.A") -> "TF.A"; make.names("TF B") -> "TF.B"
  expect_equal(names(out), c("TF.A_1", "TF.B_2"))
})

test_that(".summarize_chromvar_motifs makes names unique with index suffix", {
  skip_if_not_installed("TFBSTools")
  m1 <- TFBSTools::PWMatrix(
    ID = "id_X", name = "DUP",
    profileMatrix = matrix(0.25, 4, 6, dimnames = list(c("A","C","G","T"), NULL))
  )
  m2 <- TFBSTools::PWMatrix(
    ID = "id_Y", name = "DUP",
    profileMatrix = matrix(0.25, 4, 6, dimnames = list(c("A","C","G","T"), NULL))
  )
  pwms <- TFBSTools::PWMatrixList(m1, m2)
  out <- MarchR:::.summarize_chromvar_motifs(pwms)
  expect_equal(length(unique(names(out))), 2)
  expect_match(names(out), "_[12]$")
})

test_that("add_motif_annotations errors on unknown motif_set", {
  proj <- create_test_project_with_peaks()
  expect_error(
    add_motif_annotations(
      proj, motif_pwms = NULL, motif_set = "bogus",
      species = "Homo sapiens", anno_name = "M", verbose = FALSE
    )
  )
})

test_that("add_motif_annotations errors when project has no peak set", {
  proj <- create_test_project()
  expect_error(
    add_motif_annotations(proj, motif_pwms = NULL, anno_name = "M",
                          species = "Homo sapiens", verbose = FALSE),
    "no peak set"
  )
})

test_that("add_motif_annotations errors without bsgenome and without species", {
  skip_if_not_installed("motifmatchr")
  proj <- create_test_project_with_peaks()
  expect_error(
    add_motif_annotations(proj, motif_pwms = NULL, motif_set = "cisbp",
                          species = NULL, bsgenome = NULL,
                          anno_name = "M", verbose = FALSE),
    "BSgenome|bsgenome"
  )
})

test_that("add_motif_annotations stores motif annotation with correct shape", {
  skip_if_not_installed("motifmatchr")
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  skip_if_not_installed("TFBSTools")
  bsg <- BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38

  m1 <- TFBSTools::PWMatrix(
    ID   = "test_LINE1_TFA_D_N1", name = "TFA",
    profileMatrix = matrix(c(0.7, 0.1, 0.1, 0.1), 4, 6,
                           dimnames = list(c("A","C","G","T"), NULL))
  )
  pwms <- TFBSTools::PWMatrixList(m1)

  proj <- create_test_project_with_peaks()
  proj <- add_motif_annotations(
    proj, motif_pwms = pwms, anno_name = "TestMotif",
    bsgenome = bsg, verbose = FALSE
  )

  expect_true("TestMotif" %in% names(proj$peak_annotations))
  anno <- proj$peak_annotations[["TestMotif"]]
  expect_equal(anno$type, "motif")
  expect_s4_class(anno$matches, "dgCMatrix")
  expect_s4_class(anno$positions, "CompressedGRangesList")
  expect_true(is.data.frame(anno$motif_summary))
  expect_true(all(c("name", "source_id", "length") %in% colnames(anno$motif_summary)))
  expect_equal(anno$pwm_source, "user")
})

test_that("add_motif_annotations infers species from bsgenome", {
  skip_if_not_installed("motifmatchr")
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  skip_if_not_installed("TFBSTools")
  bsg <- BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38

  m1 <- TFBSTools::PWMatrix(
    ID   = "id_x", name = "TFX",
    profileMatrix = matrix(0.25, 4, 6, dimnames = list(c("A","C","G","T"), NULL))
  )
  pwms <- TFBSTools::PWMatrixList(m1)

  proj <- create_test_project_with_peaks()
  expect_silent(
    proj <- add_motif_annotations(
      proj, motif_pwms = pwms, anno_name = "Auto",
      bsgenome = bsg, verbose = FALSE
    )
  )
})

test_that("add_motif_annotations errors on duplicate name without force", {
  skip_if_not_installed("motifmatchr")
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  skip_if_not_installed("TFBSTools")
  bsg <- BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38

  m1 <- TFBSTools::PWMatrix(
    ID = "id_d", name = "TFD",
    profileMatrix = matrix(0.25, 4, 6, dimnames = list(c("A","C","G","T"), NULL))
  )
  pwms <- TFBSTools::PWMatrixList(m1)

  proj <- create_test_project_with_peaks()
  proj <- add_motif_annotations(
    proj, motif_pwms = pwms, anno_name = "Dup",
    bsgenome = bsg, verbose = FALSE
  )
  expect_error(
    add_motif_annotations(
      proj, motif_pwms = pwms, anno_name = "Dup",
      bsgenome = bsg, verbose = FALSE
    ),
    "already exists"
  )
})

########################################################################
# Motif profile retention
########################################################################

test_that("add_motif_annotations retains motif profiles aligned with positions", {
  skip_if_not_installed("motifmatchr")
  skip_if_not_installed("TFBSTools")
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg19")

  proj <- create_test_project_with_peaks()
  bsg <- BSgenome.Hsapiens.UCSC.hg19::BSgenome.Hsapiens.UCSC.hg19
  pwms <- TFBSTools::PFMatrixList(
    MOTIF_A = TFBSTools::PFMatrix(
      ID = "MA9001", name = "MOTIF_A",
      profileMatrix = matrix(
        c(40, 10, 10, 10,
          10, 40, 10, 10,
          10, 10, 40, 10,
          10, 10, 10, 40),
        nrow = 4L, byrow = TRUE,
        dimnames = list(c("A", "C", "G", "T"), NULL)
      )
    )
  )

  proj <- add_motif_annotations(
    proj, motif_pwms = pwms, anno_name = "Motif",
    bsgenome = bsg, verbose = FALSE
  )

  anno <- get_peak_annotation(proj, "Motif")
  expect_false(is.null(anno$pwms))
  expect_equal(names(anno$pwms), names(anno$positions))
  expect_equal(names(anno$pwms), colnames(anno$matches))
})

test_that("add_motif_annotations reports loaded, scanned and dropped motifs", {
  skip_if_not_installed("motifmatchr")
  skip_if_not_installed("TFBSTools")
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg19")
  withr::local_options(rlib_message_verbosity = "verbose")

  proj <- create_test_project_with_peaks()
  bsg <- BSgenome.Hsapiens.UCSC.hg19::BSgenome.Hsapiens.UCSC.hg19
  bases <- c("A", "C", "G", "T")
  no_hit <- matrix(1, 4, 8, dimnames = list(bases, NULL))
  no_hit[cbind(match(strsplit("ACGTTGCA", "")[[1]], bases), 1:8)] <- 97
  pwms <- TFBSTools::PFMatrixList(
    MOTIF_A = TFBSTools::PFMatrix(
      ID = "MA9001", name = "MOTIF_A",
      profileMatrix = matrix(
        c(40, 10, 10, 10,
          10, 40, 10, 10,
          10, 10, 40, 10,
          10, 10, 10, 40),
        nrow = 4L, byrow = TRUE,
        dimnames = list(bases, NULL)
      )
    ),
    NO_HIT = TFBSTools::PFMatrix(ID = "MA9002", name = "NO_HIT", profileMatrix = no_hit)
  )
  add_motifs <- function(verbose) {
    add_motif_annotations(proj, motif_pwms = pwms, bsgenome = bsg, verbose = verbose)
  }

  lines <- .strip_log(capture_messages(result <- add_motifs(TRUE)))
  anno <- get_peak_annotation(result, "Motif")
  expect_identical(colnames(anno$matches), "MOTIF_A_1")
  expect_length(lines, 5)
  expect_identical(lines, c(
    "Motif annotation: 'Motif', 10 peaks, user (p.cutoff 5e-05, w 7)",
    "Loaded 2 motifs [Xs]",
    sprintf("Scanned 2 motifs, found %d motif sites [Xs]", length(anno$positions[[1]])),
    "Dropped 1 motif with no peak hits",
    sprintf(
      "Motif annotation finished [Xs]: added peak annotation 'Motif' (1 motif, %d matches)",
      Matrix::nnzero(anno$matches)
    )
  ))
  expect_no_message(add_motifs(FALSE))
})

test_that("get_motifs returns the stored profiles", {
  proj <- create_test_project_with_peaks()
  proj$peak_annotations$Motif <- list(
    name = "Motif", type = "motif",
    pwms = list(GATA1_1 = matrix(0), TAL1_2 = matrix(0))
  )
  expect_equal(names(get_motifs(proj, "Motif")), c("GATA1_1", "TAL1_2"))
})

test_that("get_motifs anno is case-insensitive partial match", {
  proj <- create_test_project_with_peaks()
  proj$peak_annotations$Motif <- list(
    name = "Motif", type = "motif",
    pwms = list(CEBPA_1 = matrix(0), CEBPB_2 = matrix(0), GATA1_3 = matrix(0))
  )
  expect_equal(length(get_motifs(proj, "Motif", anno = "CEBP")), 2)
  expect_equal(names(get_motifs(proj, "Motif", anno = "gata")), "GATA1_3")
})

test_that("get_motifs errors on unknown anno entry", {
  proj <- create_test_project_with_peaks()
  proj$peak_annotations$Motif <- list(
    name = "Motif", type = "motif", pwms = list(GATA1_1 = matrix(0))
  )
  expect_error(get_motifs(proj, "Motif", anno = "ghost"), "not found")
})

test_that("get_motifs errors when the annotation carries no profiles", {
  proj <- create_test_project_with_peaks()
  proj$peak_annotations$Old <- list(name = "Old", type = "motif", pwms = NULL)
  expect_error(get_motifs(proj, "Old"), "add_motif_annotations")
})

test_that("select_motif_annotation_name auto-selects, disambiguates, and errors", {
  proj <- create_test_project_with_peaks()
  proj$peak_annotations$NoPwms  <- list(name = "NoPwms", type = "regions")
  proj$peak_annotations$HasPwms <- list(
    name = "HasPwms", type = "motif", pwms = list(A = matrix(0))
  )
  expect_equal(select_motif_annotation_name(proj, character(0)), "HasPwms")

  proj$peak_annotations$Second <- list(
    name = "Second", type = "motif", pwms = list(A = matrix(0))
  )
  expect_error(select_motif_annotation_name(proj, character(0)), "HasPwms, Second")
  expect_equal(select_motif_annotation_name(proj, "Second"), "Second")
  expect_error(select_motif_annotation_name(proj, "Ghost"), "Ghost")
})

test_that("select_motif_annotation_name errors when none carry profiles", {
  proj <- create_test_project_with_peaks()
  expect_error(
    select_motif_annotation_name(proj, character(0)),
    "add_motif_annotations"
  )
})

test_that("save_project round trip preserves motif profiles", {
  skip_if_not_installed("TFBSTools")
  proj <- create_test_project_with_peaks()
  pwm <- TFBSTools::toPWM(TFBSTools::PFMatrix(
    ID = "MA9002", name = "ROUNDTRIP",
    profileMatrix = matrix(
      c(40, 10, 10, 10,
        10, 40, 10, 10,
        10, 10, 40, 10,
        10, 10, 10, 40),
      nrow = 4L, byrow = TRUE,
      dimnames = list(c("A", "C", "G", "T"), NULL)
    )
  ))
  proj$peak_annotations$Motif <- list(
    name = "Motif", type = "motif",
    pwms = TFBSTools::PWMatrixList(ROUNDTRIP = pwm)
  )

  dir <- file.path(tempdir(), "motif_pwm_roundtrip")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  save_project(proj, dir, copy = TRUE)
  reloaded <- load_project(dir)

  got <- get_motifs(reloaded, "Motif")
  expect_equal(names(got), "ROUNDTRIP")
  expect_equal(got[["ROUNDTRIP"]]@profileMatrix, pwm@profileMatrix)
})
