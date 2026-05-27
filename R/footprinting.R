########################################################################
# TF footprinting on BPCells primitives with Tn5 k-mer bias correction.
########################################################################

.kmers <- function(k) {
  letters_dna <- c("A", "C", "G", "T")
  out <- letters_dna
  if (k == 1L) return(out)
  for (i in seq_len(k - 1L)) {
    out <- as.vector(outer(out, letters_dna, paste0))
  }
  sort(out)
}

.kmer_position_frequency <- function(ranges, bsgenome, flank, k) {
  window <- 2L * flank + 1L
  # Expand by k-1 so that every window position has a full k-mer downstream.
  centers <- GenomicRanges::resize(ranges, width = 1L, fix = "center")
  expanded <- GenomicRanges::resize(centers, width = window + k - 1L, fix = "center")
  expanded <- expanded[BiocGenerics::width(expanded) == window + k - 1L]

  seqs <- .extract_seqs(bsgenome, expanded)

  kmer_strs <- .kmers(k)
  out <- matrix(0, nrow = length(kmer_strs), ncol = window,
                dimnames = list(kmer_strs, NULL))

  # out[, pos] counts ranges whose k-mer STARTS at window position pos
  # (so pos = 1 -> offset -flank, pos = window -> offset +flank).
  for (pos in seq_len(window)) {
    kmer_at_pos <- as.character(Biostrings::subseq(seqs, start = pos, width = k))
    out[, pos] <- tabulate(match(kmer_at_pos, kmer_strs), nbins = length(kmer_strs))
  }
  out
}

# Dispatcher so tests can pass a DNAStringSet in place of a full BSgenome.
.extract_seqs <- function(bsgenome, ranges) {
  if (methods::is(bsgenome, "BSgenome")) {
    return(BSgenome::getSeq(bsgenome, ranges))
  }
  chrs <- as.character(GenomicRanges::seqnames(ranges))
  starts <- BiocGenerics::start(ranges)
  ends <- BiocGenerics::end(ranges)
  Biostrings::DNAStringSet(vapply(seq_along(ranges), function(i) {
    as.character(Biostrings::subseq(bsgenome[[chrs[i]]], start = starts[i], end = ends[i]))
  }, character(1)))
}

# BED round-trip is the only stable public BPCells API for per-insertion records.
# write_insertion_bed emits 0-based half-open (chr, start, end); shift to
# 1-based closed point coordinates for GRanges interop.
.collect_insertions <- function(fragments) {
  bed_path <- tempfile(fileext = ".bed")
  on.exit(unlink(bed_path), add = TRUE)
  write_insertion_bed(fragments, path = bed_path)

  bed <- utils::read.table(
    bed_path, sep = "\t", header = FALSE,
    col.names = c("chr", "start", "end"),
    colClasses = c("character", "integer", "integer")
  )
  GenomicRanges::GRanges(
    seqnames = bed$chr,
    ranges   = IRanges::IRanges(start = bed$start + 1L, end = bed$end)
  )
}
