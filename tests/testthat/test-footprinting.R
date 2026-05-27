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
