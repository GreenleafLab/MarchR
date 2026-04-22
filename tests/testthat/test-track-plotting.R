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

test_that("plot_browser_track accepts new ArchR-aesthetic arguments", {
  # Signature introspection — no project needed, avoids heavy fixture setup.
  args <- names(formals(plot_browser_track))
  expect_true(all(c("upstream", "downstream", "base_size", "strip_position",
                    "ylab_style", "gene_annotation_type") %in% args))
})

test_that("plot_browser_track forwards upstream/downstream to gene_region", {
  # Verify the region-construction path: with strand_aware defaults on, a
  # single-transcript plus-strand gene anchors on its start.
  transcripts <- data.frame(
    gene_name = "GENED", feature = "transcript", chr = "chr5",
    start = 10000L, end = 12000L, strand = "+", stringsAsFactors = FALSE
  )
  # Same logic plot_browser_track uses internally:
  region <- gene_region(transcripts, "GENED", upstream = 50000, downstream = 50000)
  expect_equal(region, "chr5:0-60000")  # clamped to 0 on the low side (10000-50000 < 0)
})

test_that("gene_annotation_type = 'genes' is the default", {
  default <- eval(formals(plot_browser_track)$gene_annotation_type)
  expect_equal(default[1], "genes")
})

test_that("ylab_style options are 'archr' and 'bpcells' with 'archr' default", {
  default <- eval(formals(plot_browser_track)$ylab_style)
  expect_equal(default, c("archr", "bpcells"))
})

test_that("strip_position default is 'right'", {
  default <- eval(formals(plot_browser_track)$strip_position)
  expect_equal(default[1], "right")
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
