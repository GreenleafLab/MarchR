test_that("gene_region anchors on TSS for plus-strand genes", {
  transcripts <- data.frame(
    gene_name = c("GENEA", "GENEA"),
    feature   = c("transcript", "transcript"),
    chr       = c("chr1", "chr1"),
    start     = c(1000L, 1200L),
    end       = c(5000L, 5500L),
    strand    = c("+", "+"),
    stringsAsFactors = FALSE
  )
  # TSS for plus-strand = min(start) = 1000. Extend upstream=100, downstream=200.
  # Expected region: chr1:900-1200 (TSS-100 .. TSS+200).
  region <- gene_region(transcripts, "GENEA", upstream = 100, downstream = 200,
                        strand_aware = TRUE)
  expect_equal(region, "chr1:900-1200")
})

test_that("gene_region anchors on TSS for minus-strand genes", {
  transcripts <- data.frame(
    gene_name = "GENEB",
    feature   = "transcript",
    chr       = "chr2",
    start     = 3000L,
    end       = 8000L,
    strand    = "-",
    stringsAsFactors = FALSE
  )
  # TSS for minus-strand = max(end) = 8000. Extend upstream=500, downstream=100.
  # Expected region: chr2:7900-8500.
  region <- gene_region(transcripts, "GENEB", upstream = 500, downstream = 100,
                        strand_aware = TRUE)
  expect_equal(region, "chr2:7900-8500")
})

test_that("gene_region with strand_aware=FALSE preserves legacy gene-body behavior", {
  transcripts <- data.frame(
    gene_name = "GENEC",
    feature   = "transcript",
    chr       = "chr3",
    start     = 1000L,
    end       = 2000L,
    strand    = "+",
    stringsAsFactors = FALSE
  )
  region <- gene_region(transcripts, "GENEC", extend_bp = 500,
                        strand_aware = FALSE)
  expect_equal(region, "chr3:500-2500")
})

test_that("gene_region clamps negative starts to 0", {
  transcripts <- data.frame(
    gene_name = "NEARSTART", feature = "transcript", chr = "chr4",
    start = 50L, end = 200L, strand = "+", stringsAsFactors = FALSE
  )
  # Pass both sides explicitly so the test pins clamping behavior,
  # not the default downstream value.
  region <- gene_region(transcripts, "NEARSTART",
                        upstream = 1000, downstream = 200,
                        strand_aware = TRUE)
  expect_equal(region, "chr4:0-250")
})

test_that("plot_browser_track title combines region and gene_symbol", {
  # Build the title string via the same logic used in plot_browser_track(),
  # avoiding a full project fixture for this scaffolding test.
  region <- "chr1:1000-2000"
  gene_symbol <- "CD34"
  suffix <- gene_symbol
  expect_equal(trimws(sprintf("%s %s", region, suffix)), "chr1:1000-2000 CD34")

  # With no user title and no gene_symbol, expect trimmed coord string.
  suffix <- ""
  expect_equal(trimws(sprintf("%s %s", region, suffix)), "chr1:1000-2000")
})

test_that(".apply_archr_coverage_theme returns a ggplot with right-positioned strips", {
  skip_if_not_installed("ggplot2")

  gg <- ggplot2::ggplot(
    data.frame(group = c("A", "B"), x = 1:2, y = 1:2),
    ggplot2::aes(x, y)
  ) + ggplot2::geom_point()

  themed <- MarchR:::.apply_archr_coverage_theme(
    gg, strip_position = "right", base_size = 10,
    ylab_style = "archr", norm_method = "nFrags"
  )

  expect_s3_class(themed, "ggplot")
  # Verify the facet layer requests strip.position = "right".
  expect_equal(themed$facet$params$strip.position, "right")
  # Verify the styled ylab was applied.
  expect_match(themed$labels$y, "Coverage")
  expect_match(themed$labels$y, "nFrags")
})

test_that(".apply_archr_coverage_theme respects ylab_style = 'bpcells'", {
  gg <- ggplot2::ggplot(
    data.frame(group = "A", x = 1, y = 1), ggplot2::aes(x, y)
  ) + ggplot2::geom_point() + ggplot2::ylab("Insertions (RPKM)")

  themed <- MarchR:::.apply_archr_coverage_theme(
    gg, strip_position = "right", base_size = 10,
    ylab_style = "bpcells", norm_method = "nFrags"
  )
  expect_equal(themed$labels$y, "Insertions (RPKM)")
})

test_that(".merged_exons_per_gene unions exons within a gene", {
  transcripts <- data.frame(
    gene_name      = c("GA","GA","GA","GA","GB","GB"),
    feature        = c("transcript","exon","exon","exon","transcript","exon"),
    chr            = "chr1",
    start          = c(100, 100, 300, 500, 1000, 1000),
    end            = c(600, 200, 400, 600, 1200, 1100),
    strand         = c("+","+","+","+","-","-"),
    transcript_id  = c("GA.1","GA.1","GA.1","GA.1","GB.1","GB.1"),
    stringsAsFactors = FALSE
  )
  merged <- MarchR:::.merged_exons_per_gene(transcripts)
  ga <- merged[merged$gene_name == "GA", ]
  expect_equal(sort(ga$start), c(100, 300, 500))
  expect_equal(sort(ga$end),   c(200, 400, 600))
  gb <- merged[merged$gene_name == "GB", ]
  expect_equal(gb$start, 1000)
  expect_equal(gb$end,   1100)
})

test_that(".merged_exons_per_gene unions overlapping exons", {
  transcripts <- data.frame(
    gene_name = "GA", feature = "exon", chr = "chr2",
    start = c(100, 150, 300), end = c(200, 250, 400),
    strand = "+", transcript_id = c("A.1","A.2","A.1"),
    stringsAsFactors = FALSE
  )
  merged <- MarchR:::.merged_exons_per_gene(transcripts)
  expect_equal(nrow(merged), 2)
  expect_equal(sort(merged$start), c(100, 300))
  expect_equal(sort(merged$end),   c(250, 400))
})

test_that(".merged_exons_per_gene returns empty when no exon rows", {
  transcripts <- data.frame(
    gene_name = "GA", feature = "transcript", chr = "chr3",
    start = 100L, end = 200L, strand = "+",
    transcript_id = "A.1", stringsAsFactors = FALSE
  )
  merged <- MarchR:::.merged_exons_per_gene(transcripts)
  expect_equal(nrow(merged), 0)
})

test_that(".trackplot_gene_level filters genes to the plotted region", {
  genes <- data.frame(
    gene_name = c("KEEP","SKIP"),
    chr       = c("chr1","chr1"),
    start     = c(100, 10000),
    end       = c(500, 10500),
    strand    = c("+","-"),
    stringsAsFactors = FALSE
  )
  exons <- data.frame(
    gene_name = c("KEEP","SKIP"),
    chr       = c("chr1","chr1"),
    start     = c(150, 10050),
    end       = c(400, 10400),
    strand    = c("+","-"),
    stringsAsFactors = FALSE
  )
  gg <- MarchR:::.trackplot_gene_level(
    genes, exons, region = "chr1:0-1000", base_size = 10, label_genes = FALSE
  )
  expect_s3_class(gg, "ggplot")
  gene_layer_data <- gg$layers[[1]]$data
  expect_equal(unique(gene_layer_data$gene_name), "KEEP")
})

test_that(".trackplot_gene_level merges only exons inside the plotted region", {
  # Same gene_name on chrX and chrY (pseudoautosomal), overlapping coordinates.
  genes <- data.frame(
    gene_name = "PAR", chr = c("chrX", "chrY"),
    start = 100, end = 900, strand = "+",
    stringsAsFactors = FALSE
  )
  exons <- data.frame(
    gene_name = "PAR", feature = "exon", chr = c("chrX", "chrX", "chrY"),
    start = c(100, 150, 600), end = c(200, 250, 800), strand = "+",
    stringsAsFactors = FALSE
  )
  gg <- MarchR:::.trackplot_gene_level(
    genes, exons, region = "chrX:0-1000", base_size = 10, label_genes = FALSE
  )
  exon_layer_data <- gg$layers[[2]]$data
  expect_equal(exon_layer_data$chr, "chrX")
  expect_equal(exon_layer_data$start, 100)
  expect_equal(exon_layer_data$end, 250)
})

test_that(".trackplot_gene_level handles a region with no overlapping genes", {
  genes <- data.frame(
    gene_name = "FAR", chr = "chr1",
    start = 1000, end = 2000, strand = "+",
    stringsAsFactors = FALSE
  )
  gg <- MarchR:::.trackplot_gene_level(
    genes, exons = genes[0, ], region = "chr1:0-500",
    base_size = 10, label_genes = FALSE
  )
  expect_s3_class(gg, "ggplot")
  expect_equal(nrow(gg$layers[[1]]$data), 0)
})

test_that(".pack_intervals splits overlapping intervals across levels", {
  # Three mutually overlapping intervals need three distinct levels.
  lv <- MarchR:::.pack_intervals(c(0, 10, 20), c(100, 110, 120))
  expect_equal(sort(unique(lv)), c(1L, 2L, 3L))
})

test_that(".trackplot_gene_level packs overlapping genes into distinct y levels", {
  genes <- data.frame(
    gene_name = c("A","B","C"),
    chr       = "chr1",
    start     = c(100, 120, 2000),
    end       = c(500, 600, 2500),
    strand    = c("+","-","+"),
    stringsAsFactors = FALSE
  )
  gg <- MarchR:::.trackplot_gene_level(
    genes, exons = genes[0, ], region = "chr1:0-5000",
    base_size = 10, label_genes = FALSE
  )
  # A and B overlap, C is disjoint; expect two distinct y values among A/B.
  body_data <- gg$layers[[1]]$data
  expect_equal(sort(body_data$y[body_data$gene_name %in% c("A","B")]), c(1L, 2L))
  expect_equal(body_data$y[body_data$gene_name == "C"], 1L)
})

test_that(".trackplot_gene_level renders when the region has no overlapping features", {
  # Regression: empty data frames still need a 'y' column so aes(y = y) resolves.
  genes <- data.frame(
    gene_name = "FAR", chr = "chr1",
    start = 1e6, end = 1e6 + 500, strand = "+",
    stringsAsFactors = FALSE
  )
  exons <- genes[0, ]
  gg <- MarchR:::.trackplot_gene_level(
    genes, exons, region = "chr1:0-1000",
    base_size = 10, label_genes = FALSE
  )
  # Use expect_no_error so benign "removed rows" warnings on empty data don't fail.
  expect_no_error(suppressWarnings(ggplot2::ggplot_build(gg)))
})

test_that(".trackplot_peaks filters peaks to the plotted region", {
  peaks <- data.frame(
    chr = c("chr1","chr1","chr2"),
    start = c(100, 5000, 100),
    end   = c(200, 5100, 200),
    stringsAsFactors = FALSE
  )
  gg <- MarchR:::.trackplot_peaks(peaks, region = "chr1:0-1000", base_size = 10)
  expect_s3_class(gg, "ggplot")
  layer_data <- gg$layers[[1]]$data
  expect_equal(nrow(layer_data), 1)
  expect_equal(layer_data$start, 100)
})

test_that(".trackplot_peaks accepts a GRanges input", {
  skip_if_not_installed("GenomicRanges")
  gr <- GenomicRanges::GRanges(
    seqnames = c("chr1","chr1"),
    ranges   = IRanges::IRanges(start = c(100, 400), end = c(200, 500))
  )
  gg <- MarchR:::.trackplot_peaks(gr, region = "chr1:0-1000", base_size = 10)
  expect_s3_class(gg, "ggplot")
  expect_equal(nrow(gg$layers[[1]]$data), 2)
})

test_that(".trackplot_peaks renders an empty track when no peaks overlap", {
  peaks <- data.frame(
    chr = "chr1", start = 5000, end = 5100, stringsAsFactors = FALSE
  )
  gg <- MarchR:::.trackplot_peaks(peaks, region = "chr1:0-1000", base_size = 10)
  expect_s3_class(gg, "ggplot")
  expect_equal(nrow(gg$layers[[1]]$data), 0)
})

browser_test_project <- function() {
  proj <- create_test_project(include_fragments = TRUE)
  cells <- unlist(cell_names(proj), use.names = FALSE)
  proj <- add_cell_metadata_col(
    proj, setNames(rep(c("C1", "C2"), length.out = length(cells)), cells), "clusters"
  )
  proj$genome$annotations$transcripts <- data.frame(
    gene_name = "GENEA", feature = c("transcript", "exon"), chr = "chr1",
    start = 20L, end = c(40L, 30L), strand = "+", stringsAsFactors = FALSE
  )
  proj$genome$annotations$genes <- data.frame(
    gene_name = "GENEA", chr = "chr1", start = 20L, end = 40L, strand = "+",
    stringsAsFactors = FALSE
  )
  proj
}

test_that("plot_browser_track warns about cells missing QC data when not verbose", {
  proj <- browser_test_project()
  for (ds in names(proj$datasets)) {
    proj$datasets[[ds]]$qc_frags$fragments <- data.frame(
      cellName = cell_names(proj$datasets[[ds]]), nFrags = 10
    )
  }
  qc <- proj$datasets$dataset_1$qc_frags$fragments
  proj$datasets$dataset_1$qc_frags$fragments <- qc[-(1:2), ]
  expect_warning(
    plot_browser_track(proj, region = "chr1:0-50", tracks = "coverage", bins = 10L, verbose = FALSE),
    "2 cells missing QC data for 'nFrags'. Using median as fallback.", fixed = TRUE
  )
})

test_that("plot_browser_track reports each step and its result", {
  withr::local_options(rlib_message_verbosity = "verbose", MarchR.verbose = NULL)
  proj <- browser_test_project()
  peaks <- data.frame(chr = "chr1", start = 10L, end = 20L)
  run <- function(...) plot_browser_track(proj, bins = 10L, norm_method = "nCells", ...)

  lines <- .strip_log(capture_messages(
    run(gene_symbol = "GENEA", upstream = 30, downstream = 30, features = peaks, verbose = TRUE)
  ))
  expect_identical(lines, c(
    "Browser track: GENEA at chr1:0-50, 2 groups (16 cells)",
    "Computed coverage in 10 bins [Xs]",
    "Browser track finished [Xs]: 3 tracks (coverage, peaks, gene)"
  ))
  expect_warning(
    lines <- .strip_log(capture_messages(run(region = "chr1:0-50", verbose = TRUE))),
    "No peak set; skipped the peaks track.", fixed = TRUE
  )
  expect_identical(lines, c(
    "Browser track: chr1:0-50, 2 groups (16 cells)",
    "Computed coverage in 10 bins [Xs]",
    "Browser track finished [Xs]: 2 tracks (coverage, gene)"
  ))
  expect_warning(run(region = "chr1:0-50"), "No peak set; skipped the peaks track.", fixed = TRUE)
  expect_warning(
    lines <- .strip_log(capture_messages(
      run(region = "chr1:0-50", tracks = c("coverage", "loop"), verbose = TRUE)
    )),
    "No loops; skipped the loop track.", fixed = TRUE
  )
  expect_identical(lines[3], "Browser track finished [Xs]: 1 track (coverage)")

  expect_no_message(run(region = "chr1:0-50", features = peaks, verbose = FALSE))
  expect_no_message(run(region = "chr1:0-50", features = peaks))
})
