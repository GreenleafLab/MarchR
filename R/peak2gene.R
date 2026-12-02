########################################################################
# Peak-to-gene linkage: correlation of peak accessibility with gene
# expression/integration scores
########################################################################

#' Compute peak-to-gene links
#'
#' @param proj (MarchRProject) Project with a PeakMatrix, a gene expression matrix, and a
#'   dim reduction.
#' @param ... Additional arguments passed to methods.
#' @name add_peak2gene_links
NULL

#' @rdname add_peak2gene_links
#' @export
add_peak2gene_links <- function(proj, ...) {
  UseMethod("add_peak2gene_links")
}

# Background (null) correlation distribution for a set of observed peak-gene pairs
.p2g_null_correlations <- function(atac_dense, rna_dense, pairs, peak_chr, n = 1000L) {
  if (nrow(pairs) == 0L) return(numeric(0))
  peak_seq <- peak_chr[pairs$a]
  chrs <- unique(peak_seq)
  za <- .zscore_rows(atac_dense)
  zb <- .zscore_rows(rna_dense)
  null_cor <- lapply(chrs, function(chri) {
    trans_idx <- which(peak_chr != chri)
    if (length(trans_idx) == 0L) return(numeric(0))
    trans_sample <- if (length(trans_idx) > n) sample(trans_idx, n) else trans_idx
    gene_idx <- unique(pairs$b[peak_seq == chri])
    grid <- expand.grid(a = trans_sample, b = gene_idx)
    .row_cor_indexed(za, zb, grid$a, grid$b)
  })
  unlist(null_cor, use.names = FALSE)
}

# Empirical p-values
.p2g_empirical_pval <- function(correlation, atac_dense, rna_dense, pairs, peak_chr,
                                n = 1000L) {
  if (length(correlation) == 0L) return(list(pval = numeric(0), fdr = numeric(0)))
  null_cor <- .p2g_null_correlations(atac_dense, rna_dense, pairs, peak_chr, n = n)
  if (length(null_cor) < 2L) {
    rlang::warn(paste(
      "Trans-chromosome null distribution has fewer than 2 correlations;",
      "EmpPval/EmpFDR set to NA."
    ))
    return(list(pval = rep(NA_real_, length(correlation)), fdr = rep(NA_real_, length(correlation))))
  }
  pval <- 2 * stats::pnorm(-abs((correlation - mean(null_cor)) / stats::sd(null_cor)))
  list(pval = pval, fdr = stats::p.adjust(pval, method = "fdr"))
}

# Permuted p-values
.p2g_permuted_pval <- function(atac_dense, rna_dense, pairs, n, n_perm = 100L) {
  if (nrow(pairs) == 0L) return(numeric(0))
  n_cells <- ncol(atac_dense)
  pval_sum <- numeric(nrow(pairs))
  for (i in seq_len(n_perm)) {
    idx <- sample(n_cells)
    perm_res <- .correlate_pairs(atac_dense[, idx, drop = FALSE], rna_dense, pairs, n = n)
    pval_sum <- pval_sum + perm_res$pval
  }
  pval_sum / n_perm
}

# Permuted FDR: rank each observed p-value against the empirical CDF of the
# averaged permutation p-values and of the observed p-values themselves.
.p2g_permuted_fdr <- function(perm_pval, pval) {
  if (length(pval) == 0L) return(numeric(0))
  pmin(stats::ecdf(perm_pval)(pval) / stats::ecdf(pval)(pval), 1)
}

#' @rdname add_peak2gene_links
#' @param embedding_name (character) Dim reduction assay name; auto-selected if only one exists.
#' @param atac_assay_name (character) Peak matrix assay name. Default "PeakMatrix".
#' @param use_matrix (character) Gene expression/integration assay name. Default "GeneIntegrationMatrix".
#' @param dataset_names (character) Datasets to include. Default all.
#' @param dims_to_use (integer) Embedding dimensions to use. Default 1:30.
#' @param cells_to_use (character; optional) Cell subset. Default NULL (all cells).
#' @param exclude_chr (character; optional) Chromosomes to skip. Default NULL.
#' @param k (integer) Cells per metacell. Default 100L.
#' @param knn_iteration (integer) Anchor cells sampled. Default 500L.
#' @param overlap_cutoff (numeric) Max fractional overlap between accepted metacells. Default 0.8.
#' @param max_dist (integer) Max peak-to-TSS distance in bp for a candidate pair. Default 250000L.
#' @param scale_to (numeric) Per-metacell depth normalization target. Default 1e4.
#' @param log2_norm (logical) Apply log2(x + 1) after depth normalization. Default TRUE.
#' @param prediction_cutoff (numeric) Minimum `predictedScore` cell-metadata value to keep a cell. Default 0.4.
#' @param add_empirical_pval (logical) Add EmpPval/EmpFDR from a trans-chromosome null correlation background. Default FALSE.
#' @param add_permuted_pval (logical) Add PermPval/PermFDR from column-shuffled correlation permutations. Default FALSE.
#' @param n_perm (integer) Permutations for `add_permuted_pval`. Default 100L.
#' @param knn_method (function) KNN engine (BPCells partial-application). Default `knn_hnsw()`.
#' @param seed (integer) Random seed for metacell sampling and p-value resampling. Default 1L.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @param overwrite (logical) Replace an existing `peak2gene_links` result. Default FALSE.
#'
#' @return `proj` with `proj$peak2gene_links` populated as a data.frame with columns
#'   `idxATAC` (row index into `proj$peak_set`), `idxRNA` (row index into
#'   `attr(proj$peak2gene_links, "geneSet")`), `Correlation`, `TStat`, `Pval`, `FDR`,
#'   `VarQATAC`, `VarQRNA`, `distance`, and, when requested, `EmpPval`/`EmpFDR` and/or
#'   `PermPval`/`PermFDR`.
#'
#' @details Reproduces ArchR's `addPeak2GeneLinks()`: cells are grouped into low-overlap KNN
#'   metacells built from a dim reduction, peak and gene matrices are aggregated over the same
#'   metacells and depth-normalized, and Pearson correlation is computed for every peak-gene
#'   pair whose peak summit falls within `max_dist` of the gene's TSS.
#'
#'   `add_empirical_pval` reproduces ArchR's `.getNullCorrelations()`: for each chromosome
#'   represented among the candidate peaks, up to 1000 peaks on a different chromosome are
#'   sampled and correlated against every gene paired with a peak on that chromosome; the
#'   pooled null correlations give a mean/sd used to convert each observed correlation to a
#'   two-sided normal p-value (`EmpPval`), BH-adjusted into `EmpFDR`.
#'
#'   `add_permuted_pval` reproduces ArchR's Regner et al. 2021-style permutation p-value:
#'   `n_perm` column permutations of the aggregated ATAC metacell matrix are each correlated
#'   against the unpermuted RNA matrix for every observed pair, and the resulting p-values are
#'   averaged into `PermPval`. `PermFDR` compares the empirical CDF of `PermPval` and of the
#'   observed `Pval`, each evaluated at `Pval`, matching ArchR's
#'   `pmin(ecdf(PermPval)(Pval) / ecdf(Pval)(Pval), 1)`.
#'
#'   Two deviations from ArchR: (a) the permuted t-statistic is
#'   computed through the shared correlation helper, which floors the denominator at
#'   `pmax(1 - r^2, 1e-17)`; ArchR omits this floor in its permutation branch, so results
#'   differ only at `|r| == 1`, unreachable with real depth-normalized data. (b) Zero-variance
#'   features contribute a correlation of 0 to the null pool, whereas ArchR drops their `NaN`
#'   correlations via `na.omit`; this matters only when many features have literally zero
#'   variance across metacells.
#'
#' @export
add_peak2gene_links.MarchRProject <- function(
    proj,
    embedding_name = character(0),
    atac_assay_name = "PeakMatrix",
    use_matrix = "GeneIntegrationMatrix",
    dataset_names = character(0),
    dims_to_use = 1:30,
    cells_to_use = NULL,
    exclude_chr = NULL,
    k = 100L,
    knn_iteration = 500L,
    overlap_cutoff = 0.8,
    max_dist = 250000L,
    scale_to = 1e4,
    log2_norm = TRUE,
    prediction_cutoff = 0.4,
    add_empirical_pval = FALSE,
    add_permuted_pval = FALSE,
    n_perm = 100L,
    knn_method = knn_hnsw(),
    seed = 1L,
    verbose = getOption("MarchR.verbose", FALSE),
    overwrite = FALSE,
    ...) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(proj, "MarchRProject")
  if (!is.null(proj$peak2gene_links) && !overwrite) {
    rlang::warn("peak2gene_links already exists; set overwrite = TRUE to recompute.")
    return(proj)
  }
  if (is.null(proj$peak_set) || nrow(proj$peak_set) == 0) {
    rlang::abort("Project has no peak set. Run add_reproducible_peak_set() first.")
  }
  genes <- tryCatch(get_gene_annotations(proj, name = "genes"), error = function(e) NULL)
  if (is.null(genes) || nrow(genes) == 0) {
    rlang::abort("Project has no gene annotations. Run set_gene_annotations() first.")
  }
  assert_has_package(c("GenomicRanges", "IRanges", "S4Vectors"))

  embedding_name <- select_embedding_name(proj, embedding_name)
  dataset_names <- select_dataset_names(proj, dataset_names)

  for (dset in dataset_names) {
    assays <- get_assay_names(proj$datasets[[dset]])
    if (!use_matrix %in% assays) {
      rlang::abort(sprintf(
        "Assay '%s' not found in dataset '%s'. Available assays: %s",
        use_matrix, dset, paste(assays, collapse = ", ")
      ))
    }
    if (!atac_assay_name %in% assays) {
      rlang::abort(sprintf(
        "Assay '%s' not found in dataset '%s'. Available assays: %s",
        atac_assay_name, dset, paste(assays, collapse = ", ")
      ))
    }
  }

  emb_full <- rlang::with_options(
    as.matrix(t(proj[[embedding_name, dataset_names]])), rlib_message_verbosity = "quiet"
  )
  peak_mat_full <- proj[[atac_assay_name, dataset_names]]
  gene_mat_full <- proj[[use_matrix, dataset_names]]

  # PeakMatrix rows are genomically sorted
  ord <- match(rownames(peak_mat_full), .peak_set_keys(proj$peak_set))
  if (anyNA(ord)) {
    rlang::abort("PeakMatrix rownames do not reconcile with proj$peak_set coordinates.")
  }

  metadata <- get_cell_metadata(proj, dataset_names)
  cells <- Reduce(intersect, list(rownames(emb_full), colnames(peak_mat_full),
                                  colnames(gene_mat_full)))
  if (!is.null(cells_to_use)) cells <- intersect(cells, cells_to_use)
  dims_to_use <- intersect(dims_to_use, seq_len(ncol(emb_full)))
  if (verbose) {
    run <- .log_start("Peak-to-gene links", sprintf(
      "%s on '%s' (%s), '%s' x '%s', max distance %s bp", .log_plural(length(cells), "cell"),
      embedding_name, .log_plural(length(dims_to_use), "dim"), atac_assay_name, use_matrix,
      .log_count(max_dist)
    ))
  }

  keep_cells <- cells
  if ("predictedScore" %in% colnames(metadata)) {
    score_cells <- rownames(metadata)[
      !is.na(metadata$predictedScore) & metadata$predictedScore >= prediction_cutoff
    ]
    keep_cells <- intersect(cells, score_cells)
    if (verbose) {
      .log_step(sprintf(
        "Kept %s of %s with predictedScore >= %s", .log_count(length(keep_cells)),
        .log_plural(length(cells), "cell"), format(prediction_cutoff)
      ))
    }
  } else if (identical(use_matrix, "GeneIntegrationMatrix")) {
    rlang::warn("No 'predictedScore' column; prediction_cutoff not applied.")
  } else if (verbose) {
    .log_step("No 'predictedScore' column; prediction_cutoff not applied")
  }
  if (length(keep_cells) == 0) {
    rlang::abort("No cells remain after prediction_cutoff filtering and cell selection.")
  }

  emb <- emb_full[keep_cells, , drop = FALSE]
  emb <- emb[, dims_to_use, drop = FALSE]

  peak_mat <- peak_mat_full[, keep_cells]
  gene_mat <- gene_mat_full[, keep_cells]

  groups <- make_knn_pseudobulks(emb, knn_iteration = knn_iteration, k = k,
                                 overlap_cutoff = overlap_cutoff,
                                 knn_method = knn_method, seed = seed, verbose = verbose)

  t0 <- steady_clock_seconds_rcpp()
  peaks <- proj$peak_set[ord, ]
  summit <- as.integer((peaks$start + peaks$end) / 2L)
  peak_gr <- GenomicRanges::GRanges(peaks$chr, IRanges::IRanges(summit, width = 1L))

  gi <- match(rownames(gene_mat), genes$gene_name)
  ok <- !is.na(gi)
  gene_mat <- gene_mat[which(ok), ]
  geneset <- genes[gi[ok], ]
  tss <- ifelse(geneset$strand == "+", geneset$start, geneset$end)
  gene_gr <- GenomicRanges::GRanges(geneset$chr, IRanges::IRanges(tss, width = 1L))

  windows <- GenomicRanges::resize(gene_gr, width = 2L * max_dist + 1L, fix = "center")
  hits <- GenomicRanges::findOverlaps(windows, peak_gr, ignore.strand = TRUE)
  qh <- S4Vectors::queryHits(hits); sh <- S4Vectors::subjectHits(hits)
  keep <- rep(TRUE, length(qh))
  if (!is.null(exclude_chr)) keep <- keep & !(peaks$chr[sh] %in% exclude_chr)
  pairs <- data.frame(
    a = sh[keep], b = qh[keep],
    distance = abs(GenomicRanges::start(gene_gr)[qh[keep]] - summit[sh[keep]])
  )
  if (verbose) {
    .log_step(sprintf(
      "Found %s within %s bp of a TSS (%s)", .log_plural(nrow(pairs), "peak-gene pair"),
      .log_count(max_dist), .log_plural(nrow(geneset), "gene")
    ), since = t0)
  }

  atac_dir <- file.path(proj$dir %||% tempdir(), "peak2gene", "atac")
  rna_dir  <- file.path(proj$dir %||% tempdir(), "peak2gene", "rna")
  t0 <- steady_clock_seconds_rcpp()
  agg_atac <- .aggregate_metacells(peak_mat, groups, scale_to = scale_to,
                                   log2_norm = log2_norm, out_dir = atac_dir)
  agg_atac_dense <- rlang::with_options(as.matrix(agg_atac$matrix), rlib_message_verbosity = "quiet")
  if (verbose) {
    .log_step(sprintf(
      "Aggregated %s into %s", .log_plural(nrow(peak_mat), "peak"),
      .log_plural(length(groups), "metacell")
    ), since = t0)
  }
  t0 <- steady_clock_seconds_rcpp()
  agg_rna  <- .aggregate_metacells(gene_mat, groups, scale_to = scale_to,
                                   log2_norm = log2_norm, out_dir = rna_dir)
  agg_rna_dense  <- rlang::with_options(as.matrix(agg_rna$matrix), rlib_message_verbosity = "quiet")
  if (verbose) {
    .log_step(sprintf(
      "Aggregated %s into %s", .log_plural(nrow(gene_mat), "gene"),
      .log_plural(length(groups), "metacell")
    ), since = t0)
  }

  t0 <- steady_clock_seconds_rcpp()
  res <- .correlate_pairs(agg_atac_dense, agg_rna_dense, pairs[, c("a", "b")],
                          n = length(groups))
  if (verbose) {
    .log_step(sprintf("Correlated %s", .log_plural(nrow(pairs), "peak-gene pair")), since = t0)
  }

  p2g <- data.frame(
    idxATAC = if (nrow(res) > 0) ord[res$a] else integer(0),
    idxRNA = res$b,
    Correlation = res$correlation, TStat = res$t_stat, Pval = res$pval,
    FDR = res$fdr, VarQATAC = res$var_q_a, VarQRNA = res$var_q_b,
    distance = pairs$distance
  )

  if (add_empirical_pval) {
    t0 <- steady_clock_seconds_rcpp()
    set.seed(seed)
    emp <- .p2g_empirical_pval(res$correlation, agg_atac_dense, agg_rna_dense,
                               pairs[, c("a", "b")], peaks$chr, n = 1000L)
    p2g$EmpPval <- emp$pval
    p2g$EmpFDR <- emp$fdr
    if (verbose) .log_step("Computed empirical p-values from a trans-chromosome null", since = t0)
  }
  if (add_permuted_pval) {
    t0 <- steady_clock_seconds_rcpp()
    set.seed(seed)
    perm_pval <- .p2g_permuted_pval(agg_atac_dense, agg_rna_dense, pairs[, c("a", "b")],
                                    n = length(groups), n_perm = n_perm)
    p2g$PermPval <- perm_pval
    p2g$PermFDR <- .p2g_permuted_fdr(perm_pval, p2g$Pval)
    if (verbose) {
      .log_step(sprintf(
        "Computed permuted p-values from %s", .log_plural(n_perm, "permutation")
      ), since = t0)
    }
  }

  attr(p2g, "params") <- list(
    k = k, knn_iteration = knn_iteration, max_dist = max_dist,
    embedding_name = embedding_name, prediction_cutoff = prediction_cutoff,
    scale_to = scale_to, log2_norm = log2_norm,
    add_empirical_pval = add_empirical_pval, add_permuted_pval = add_permuted_pval,
    n_perm = n_perm
  )
  attr(p2g, "atac_path") <- agg_atac$path
  attr(p2g, "rna_path") <- agg_rna$path
  attr(p2g, "geneSet") <- geneset
  proj$peak2gene_links <- p2g
  if (verbose) .log_finish(run, sprintf("added peak2gene_links (%s)", .log_plural(nrow(p2g), "pair")))
  proj
}

#' Retrieve peak-to-gene links
#'
#' @param proj (MarchRProject) Project with `peak2gene_links` computed.
#' @param ... Additional arguments passed to methods.
#' @name get_peak2gene_links
NULL

#' @rdname get_peak2gene_links
#' @export
get_peak2gene_links <- function(proj, ...) {
  UseMethod("get_peak2gene_links")
}

#' @rdname get_peak2gene_links
#' @param cor_cutoff (numeric) Minimum correlation to keep; sign-aware (negative values keep
#'   correlations <= cor_cutoff instead). Default 0.45.
#' @param fdr_cutoff (numeric) Maximum FDR to keep. Default 1e-4.
#' @param var_cutoff_atac (numeric) Minimum ATAC variance quantile (strict >). Default 0.25.
#' @param var_cutoff_rna (numeric) Minimum RNA variance quantile (strict >). Default 0.25.
#' @param resolution (integer) Coordinate bin size for loops, bp. Default 1L.
#' @param return_loops (logical) Return a GRanges of arcs instead of a data.frame. Default TRUE.
#'
#' @return If `return_loops` is FALSE, the filtered `peak2gene_links` data.frame. Otherwise a
#'   GRanges of arcs spanning each linked peak summit and gene TSS, with `value` holding the
#'   correlation and `FDR` the false discovery rate.
#'
#' @details Reproduces ArchR's `getPeak2GeneLinks()`.
#'
#' @export
get_peak2gene_links.MarchRProject <- function(proj, cor_cutoff = 0.45, fdr_cutoff = 1e-4,
                                              var_cutoff_atac = 0.25, var_cutoff_rna = 0.25,
                                              resolution = 1L, return_loops = TRUE, ...) {
  assert_for(proj, "MarchRProject")
  if (is.null(proj$peak2gene_links)) {
    rlang::abort("No peak-to-gene links found. Run add_peak2gene_links() first.")
  }
  df <- proj$peak2gene_links
  keep <- if (cor_cutoff >= 0) df$Correlation >= cor_cutoff else df$Correlation <= cor_cutoff
  keep <- keep & df$FDR <= fdr_cutoff & df$VarQATAC > var_cutoff_atac & df$VarQRNA > var_cutoff_rna
  df <- df[keep, , drop = FALSE]
  if (!return_loops) return(df)
  assert_has_package(c("GenomicRanges", "IRanges"))

  peaks <- proj$peak_set
  summit <- as.integer((peaks$start + peaks$end) / 2L)
  peak_anchor <- GenomicRanges::GRanges(peaks$chr, IRanges::IRanges(summit, width = 1L))
  geneset <- attr(proj$peak2gene_links, "geneSet")
  tss <- ifelse(geneset$strand == "+", geneset$start, geneset$end)
  gene_anchor <- GenomicRanges::GRanges(geneset$chr, IRanges::IRanges(as.integer(tss), width = 1L))

  links <- data.frame(a = df$idxATAC, b = df$idxRNA,
                      correlation = df$Correlation, fdr = df$FDR)
  .make_linkage_loops(links, peak_anchor, gene_anchor, resolution = resolution)
}
