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

########################################################################
# add_kmer_bias() / get_kmer_bias()
########################################################################

#' Compute Tn5 k-mer bias tables per pseudobulk replicate
#'
#' @param proj (MarchRProject) Project with group_coverages.
#' @param group_by (character) Name keyed under proj$group_coverages.
#'   Default "clusters".
#' @param k (integer) K-mer length. Default 6L.
#' @param n_sample (integer or NULL) Insertions sampled per replicate.
#'   Default 2e6L. NULL uses all insertions.
#' @param bsgenome (BSgenome or DNAStringSet or NULL) Reference genome.
#'   NULL resolves from proj$genome$sequence.
#' @param dataset_name (character or NULL) ATAC dataset. NULL auto-selects.
#' @param threads (integer) Parallelism over replicates. Default 1L.
#' @param seed (integer) Random seed. Default 1L.
#' @param force (logical) Overwrite existing entry. Default FALSE.
#' @param verbose (logical) Default TRUE.
#' @param ... Unused.
#'
#' @return Modified MarchRProject with `proj$kmer_bias[[group_by]]` populated.
#'
#' @details Caches per-pseudobulk-replicate observed k-mer frequencies under
#'   insertion sites alongside a genome-wide expected k-mer frequency vector.
#'   Required upstream of `get_footprints()` when `norm_method != "none"`.
#'
#' @name add_kmer_bias
NULL

#' @export
#' @noRd
add_kmer_bias <- function(proj, ...) {
  UseMethod("add_kmer_bias")
}

#' @rdname add_kmer_bias
#' @export
add_kmer_bias.MarchRProject <- function(
  proj,
  group_by     = "clusters",
  k            = 6L,
  n_sample     = 2e6L,
  bsgenome     = NULL,
  dataset_name = NULL,
  threads      = 1L,
  seed         = 1L,
  force        = FALSE,
  verbose      = TRUE,
  ...
) {
  assert_for(proj, "MarchRProject")
  reps <- proj$group_coverages[[group_by]]
  if (is.null(reps) || length(reps) == 0L) {
    rlang::abort(sprintf(
      "No group_coverages for group_by = '%s'. Run add_group_coverages() first.",
      group_by
    ))
  }
  if (!is.null(proj$kmer_bias[[group_by]]) && !force) {
    if (verbose) message(sprintf(
      "kmer_bias[['%s']] already populated. Use force = TRUE to recompute.", group_by
    ))
    return(proj)
  }

  bsgenome <- .resolve_bsgenome(proj, bsgenome)
  dataset_name <- .select_fragment_dataset(proj, dataset_name)
  fragments <- proj$datasets[[dataset_name]]$fragments[[1]]
  frag_cells <- cellNames(fragments)

  rep_cells <- list()
  for (grp in names(reps)) {
    for (rep_name in names(reps[[grp]])) {
      cells <- intersect(reps[[grp]][[rep_name]], frag_cells)
      rep_cells[[paste0(grp, ".", rep_name)]] <- cells
    }
  }

  if (verbose) message("Computing expected k-mer frequencies (genome-wide)...")
  chrs <- if (methods::is(bsgenome, "BSgenome")) {
    GenomicRanges::seqnames(bsgenome)
  } else {
    names(bsgenome)
  }
  expected <- Reduce("+", lapply(chrs, function(chr) {
    seq <- if (methods::is(bsgenome, "BSgenome"))
      BSgenome::getSeq(bsgenome, chr) else bsgenome[[chr]]
    Biostrings::oligonucleotideFrequency(seq, width = k)
  }))
  # Lock name order to .kmers(k) so downstream sweep() against observed aligns by index.
  expected <- expected[.kmers(k)]

  if (verbose) message(sprintf(
    "Computing observed k-mers for %d replicates...", length(rep_cells)
  ))
  set.seed(seed)
  observed <- matrix(
    0, nrow = 4L^k, ncol = length(rep_cells),
    dimnames = list(.kmers(k), names(rep_cells))
  )

  for (rep_name in names(rep_cells)) {
    cells <- rep_cells[[rep_name]]
    if (length(cells) == 0L) next
    frags_r <- select_cells(fragments, cells)
    insertions <- .collect_insertions(frags_r)
    if (!is.null(n_sample) && length(insertions) > n_sample) {
      insertions <- insertions[sample(length(insertions), n_sample)]
    }
    windows <- GenomicRanges::resize(insertions, width = k, fix = "center")
    windows <- windows[BiocGenerics::width(windows) == k]
    seqs <- .extract_seqs(bsgenome, windows)
    observed[, rep_name] <- as.integer(
      Biostrings::oligonucleotideFrequency(seqs, width = k, simplify.as = "collapsed")
    )
  }

  proj$kmer_bias[[group_by]] <- list(
    observed      = observed,
    expected      = expected,
    k             = as.integer(k),
    n_sample      = if (is.null(n_sample)) NA_integer_ else as.integer(n_sample),
    dataset_name  = dataset_name,
    bsgenome_name = if (methods::is(bsgenome, "BSgenome"))
      BSgenome::organism(bsgenome) else "user-supplied",
    seed          = as.integer(seed),
    date          = Sys.Date()
  )

  if (verbose) message(sprintf(
    "Stored kmer_bias[['%s']]: %d k-mers x %d replicates",
    group_by, nrow(observed), ncol(observed)
  ))
  proj
}

#' Retrieve cached k-mer bias tables
#' @param proj (MarchRProject)
#' @param group_by (character) Group key. Auto-selected if single entry.
#' @param ... Unused.
#' @return List with observed, expected, k, ... entries.
#' @name get_kmer_bias
NULL

#' @export
#' @noRd
get_kmer_bias <- function(proj, ...) {
  UseMethod("get_kmer_bias")
}

#' @rdname get_kmer_bias
#' @export
get_kmer_bias.MarchRProject <- function(proj, group_by = character(0), ...) {
  assert_for(proj, "MarchRProject")
  if (length(group_by) == 0L) {
    if (length(proj$kmer_bias) == 1L) return(proj$kmer_bias[[1]])
    if (length(proj$kmer_bias) == 0L) {
      rlang::abort("No k-mer bias stored. Run add_kmer_bias() first.")
    }
    rlang::abort(sprintf(
      "Multiple k-mer biases stored: %s. Specify group_by.",
      paste(names(proj$kmer_bias), collapse = ", ")
    ))
  }
  out <- proj$kmer_bias[[group_by]]
  if (is.null(out)) rlang::abort(sprintf(
    "No k-mer bias for group_by = '%s'. Run add_kmer_bias() first.", group_by
  ))
  out
}

.select_fragment_dataset <- function(proj, dataset_name) {
  has_frags <- vapply(proj$datasets, function(ds) {
    length(ds$fragments) > 0L
  }, logical(1))
  candidates <- names(proj$datasets)[has_frags]
  if (length(candidates) == 0L) {
    rlang::abort("No dataset has fragments. Run add_fragments() first.")
  }
  if (is.null(dataset_name)) {
    if (length(candidates) > 1L) {
      rlang::abort(sprintf(
        "Multiple datasets have fragments: %s. Specify dataset_name.",
        paste(candidates, collapse = ", ")
      ))
    }
    return(candidates[1])
  }
  if (!dataset_name %in% candidates) {
    rlang::abort(sprintf(
      "Dataset '%s' has no fragments. Fragment-bearing datasets: %s",
      dataset_name, paste(candidates, collapse = ", ")
    ))
  }
  dataset_name
}
