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
