########################################################################
# add_reproducible_peak_set()
########################################################################

#' Call peaks and build a reproducible peak set
#'
#' Calls peaks per pseudobulk replicate (from \code{add_group_coverages}),
#' filters for peaks reproduced across replicates within each group, then
#' merges across groups into a single non-overlapping peak set.
#'
#' @param proj (MarchRProject) Project with group coverages already computed.
#' @param group_by (character) Name of the grouping used in
#'   \code{add_group_coverages()}. Auto-selected if only one exists.
#' @param peak_method (character) Peak calling method. One of \code{"macs3"}
#'   (default), \code{"macs2"}, or \code{"tiles"}. The MACS methods call
#'   \code{BPCells::call_peaks_macs()} with the corresponding executable name;
#'   \code{"tiles"} uses a fast Poisson tile-based caller via
#'   \code{BPCells::call_peaks_tile()} and requires no external dependency.
#' @param reproducibility (character or numeric) Minimum number of
#'   pseudobulk replicates in which a peak must appear. Evaluated per group
#'   as an R expression via \code{eval(parse(text = reproducibility))} in an
#'   environment where \code{n} is bound to the number of replicates in that
#'   group, so \code{"(n+1)/2"} requires a majority and \code{"2"} requires
#'   at least two. Numeric values are coerced to character. Default is
#'   \code{"2"} (matching ArchR).
#' @param peaks_per_cell (integer) Maximum peaks per group is capped at
#'   \code{min(max_peaks, n_cells * peaks_per_cell)}. Default is 500.
#' @param max_peaks (integer) Hard cap on peaks per group. Default is 150000.
#' @param extend_summits (integer) For MACS method: extend each 1bp summit to
#'   a fixed-width peak of \code{2 * extend_summits + 1} bp. Default is 250
#'   (producing 501bp peaks, matching ArchR).
#' @param effective_genome_size (numeric) Effective genome size for MACS. If
#'   \code{NULL}, computed as sum of chromosome sizes from the project genome.
#' @param additional_params (character) Additional MACS command-line flags.
#'   Default matches ArchR: \code{"--call-summits --keep-dup all --shift -75
#'   --extsize 150 --nomodel --nolambda"}.
#' @param peak_width (integer) For tiles method: tile width in bp. Default 200.
#' @param peak_tiling (integer) For tiles method: number of overlapping tilings.
#'   Default 3.
#' @param fdr_cutoff (numeric) For tiles method: FDR threshold. Default 0.01.
#' @param exclude_chr (character) Chromosomes to exclude. Default
#'   \code{c("chrM", "chrY")}.
#' @param blacklist (logical or data.frame) If \code{TRUE}, uses project
#'   blacklist. If a data.frame with chr/start/end, uses those regions. If
#'   \code{FALSE}, no blacklist filtering.
#' @param min_cells (integer) Groups with fewer unique cells are skipped.
#'   Default 25 (matching ArchR).
#' @param promoter_region (numeric) Two-element vector: upstream and downstream
#'   distances from TSS to define promoter regions for peak annotation.
#'   Default \code{c(2000, 100)} (matching ArchR).
#' @param frags_name (character) Fragment name to use. Auto-selected if only
#'   one exists.
#' @param dataset_names (character) Datasets to include. Default all.
#' @param macs_executable (character) Path or command name for the MACS
#'   executable. If \code{NULL} (default), resolves from \code{peak_method}:
#'   \code{"macs3"} -> \code{"macs3"}, \code{"macs2"} -> \code{"macs2"}. When
#'   MACS is installed under a non-standard name or path (e.g., a conda env
#'   or Python venv), pass the full path explicitly:
#'   \code{macs_executable = "/path/to/bin/macs3"}.
#' @param threads (integer) Threads for parallel MACS execution. Default 1.
#' @param verbose (logical) Print progress. Default \code{TRUE}.
#' @param ... Additional arguments.
#'
#' @return The modified MarchRProject with the peak set stored in
#'   \code{proj$peak_set} as a tibble with columns: \code{chr}, \code{start},
#'   \code{end}, \code{group_name}, \code{groupScoreQuantile},
#'   \code{replicateScoreQuantile}, \code{reproducibility}, and optionally
#'   \code{peakType}.
#'
#' @details
#' **Algorithm** (matching ArchR's \code{addReproduciblePeakSet()}):
#'
#' \enumerate{
#'   \item Retrieve pseudobulk replicate assignments from
#'     \code{add_group_coverages()}.
#'   \item For each replicate, subset fragments and call peaks using
#'     \code{BPCells::call_peaks_macs()} or \code{BPCells::call_peaks_tile()}.
#'   \item For MACS: extend 1bp summits to fixed-width peaks (501bp default).
#'   \item Per group: resolve intra-replicate overlaps via
#'     \code{BPCells::merge_peaks_iterative()} (highest score wins), compute
#'     replicate score quantiles, then merge across replicates.
#'   \item Filter peaks found in fewer than \code{reproducibility} replicates.
#'   \item Cap per-group peaks at \code{min(max_peaks, n_cells * peaks_per_cell)}.
#'   \item Merge all group peaks into a union set via
#'     \code{BPCells::merge_peaks_iterative()} (highest \code{groupScoreQuantile}
#'     wins).
#'   \item Annotate peaks as Promoter/Intronic/Distal using gene annotations
#'     (if available in the project genome).
#' }
#'
#' **Differences from ArchR:**
#' \itemize{
#'   \item Uses \code{BPCells::call_peaks_macs()} instead of manual BED writing
#'     and shell invocation. BPCells handles compressed BED I/O and threading.
#'   \item No intermediate HDF5 coverage files. Fragments stream directly to
#'     MACS input.
#'   \item No k-mer bias computation (orthogonal to peak calling; needed only
#'     for footprinting).
#'   \item MACS3 auto-detected before MACS2 (BPCells default), since MACS2 is
#'     no longer maintained.
#'   \item Peak annotation uses Promoter/Intronic/Distal (no Exonic category
#'     unless transcript annotations with exon boundaries are available).
#' }
#'
#' @seealso
#' \code{\link{add_group_coverages}} for creating pseudobulk replicates
#' \code{\link{get_peak_set}} for retrieving the stored peak set
#' \code{\link{add_peak_matrix}} for creating the peaks x cells count matrix
#'
#' @name add_reproducible_peak_set
NULL

#' @export
#' @noRd
add_reproducible_peak_set <- function(proj, ...) {
  UseMethod("add_reproducible_peak_set")
}

#' @describeIn add_reproducible_peak_set Build a reproducible peak set for a
#'   MarchRProject.
#' @export
add_reproducible_peak_set.MarchRProject <- function(
  proj,
  group_by = character(0),
  peak_method = c("macs3", "macs2", "tiles"),
  reproducibility = "2",
  peaks_per_cell = 500L,
  max_peaks = 150000L,
  extend_summits = 250L,
  effective_genome_size = NULL,
  additional_params = "--call-summits --keep-dup all --shift -75 --extsize 150 --nomodel --nolambda",
  peak_width = 200L,
  peak_tiling = 3L,
  fdr_cutoff = 0.01,
  exclude_chr = c("chrM", "chrY"),
  blacklist = TRUE,
  min_cells = 25L,
  promoter_region = c(2000L, 100L),
  frags_name = character(0),
  dataset_names = character(0),
  macs_executable = NULL,
  threads = 1L,
  verbose = TRUE,
  ...
) {
  peak_method <- match.arg(peak_method)
  assert_for(proj, "MarchRProject")
  dataset_names <- select_dataset_names(proj, dataset_names)

  # Normalize reproducibility to a character expression so ArchR syntax like
  # "(n+1)/2" works identically. Numeric inputs are coerced to "2" etc.
  reproducibility <- as.character(reproducibility)
  # Validate early: parse must succeed; evaluation with n = 2 should return a
  # finite numeric. Per-group evaluation happens later with the actual n.
  .validate_reproducibility(reproducibility)

  # Resolve MACS executable default from peak_method when user didn't override
  is_macs <- peak_method %in% c("macs3", "macs2")
  if (is_macs && is.null(macs_executable)) {
    macs_executable <- peak_method
  }

  # Retrieve group coverages
  group_cov <- get_group_coverages(proj, group_by)
  if (is.null(group_cov)) {
    rlang::abort("No group coverages found. Run add_group_coverages() first.")
  }

  # Resolve fragment name
  if (length(frags_name) == 0) {
    frags_name <- select_fragment_name(proj, frags_name = frags_name)
  }

  # Merge fragments across datasets (lazy)
  all_frags <- lapply(dataset_names, function(ds) {
    if (frags_name %in% get_fragment_names(proj, ds)) {
      get_fragments(proj, dataset_name = ds, frags_name)
    }
  })
  all_frags <- Filter(Negate(is.null), all_frags)
  if (length(all_frags) == 0) {
    rlang::abort("No fragments found in any dataset.")
  }
  merged_frags <- if (length(all_frags) == 1) {
    all_frags[[1]]
  } else {
    do.call(c, all_frags)
  }

  # Apply blacklist filtering
  bl <- resolve_blacklist(proj, blacklist)
  if (!is.null(bl)) {
    merged_frags <- select_regions(merged_frags, bl, invert_selection = TRUE)
  } else if (isTRUE(blacklist) && verbose) {
    message("No blacklist found in project genome. Skipping blacklist filtering.")
  }

  # Exclude chromosomes
  if (length(exclude_chr) > 0) {
    keep_chr <- setdiff(chrNames(merged_frags), exclude_chr)
    merged_frags <- select_chromosomes(merged_frags, keep_chr)
  }

  # Resolve effective genome size for MACS
  if (is.null(effective_genome_size) && is_macs) {
    chrom_sizes <- get_chrom_sizes(proj)
    effective_genome_size <- sum(chrom_sizes)
  }

  # Chromosome sizes tibble for tiles method
  chrom_sizes_df <- NULL
  if (peak_method == "tiles") {
    chrom_sizes <- get_chrom_sizes(proj)
    chrom_sizes_df <- tibble::tibble(
      chr = names(chrom_sizes),
      start = 0L,
      end = as.integer(chrom_sizes)
    )
    if (length(exclude_chr) > 0) {
      chrom_sizes_df <- chrom_sizes_df[!chrom_sizes_df$chr %in% exclude_chr, ]
    }
  }

  # Temporary directory for peak calling output
  peak_dir <- file.path(proj$dir, "peak_calling")
  dir.create(peak_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(peak_dir, recursive = TRUE), add = TRUE)

  # Call peaks per replicate
  if (verbose) message("Calling peaks per replicate...")

  all_peaks <- .call_peaks_per_replicate(
    merged_frags = merged_frags,
    group_coverages = group_cov,
    peak_method = peak_method,
    peak_dir = peak_dir,
    effective_genome_size = effective_genome_size,
    additional_params = additional_params,
    macs_executable = macs_executable,
    chrom_sizes_df = chrom_sizes_df,
    peak_width = peak_width,
    peak_tiling = peak_tiling,
    fdr_cutoff = fdr_cutoff,
    threads = threads,
    verbose = verbose
  )

  if (nrow(all_peaks) == 0) {
    rlang::abort(
      "No peaks called. Check that MACS is installed and fragments are non-empty."
    )
  }

  # For MACS: extend summits to fixed-width peaks
  if (is_macs) {
    all_peaks$summit_pos <- all_peaks$start + all_peaks$summit_offset
    all_peaks$start <- pmax(all_peaks$summit_pos - extend_summits, 0L)
    all_peaks$end <- all_peaks$summit_pos + extend_summits + 1L
  }

  # Build reproducible peak set
  if (verbose) message("Filtering for reproducible peaks...")

  peak_set <- .build_reproducible_peak_set(
    all_peaks = all_peaks,
    group_coverages = group_cov,
    reproducibility = reproducibility,
    max_peaks = max_peaks,
    peaks_per_cell = peaks_per_cell,
    min_cells = min_cells,
    peak_method = peak_method,
    verbose = verbose
  )

  if (nrow(peak_set) == 0) {
    rlang::abort(
      "No reproducible peaks found. Try lowering the reproducibility threshold."
    )
  }

  # Annotate peaks with peakType if gene annotations are available
  peak_set <- .annotate_peaks(proj, peak_set, promoter_region)

  if (verbose) {
    message(sprintf("Final peak set: %d peaks", nrow(peak_set)))
    if ("peakType" %in% names(peak_set)) {
      type_counts <- table(peak_set$peakType)
      for (tp in names(type_counts)) {
        message(sprintf("  %s: %d", tp, type_counts[[tp]]))
      }
    }
  }

  proj$peak_set <- peak_set
  return(proj)
}


########################################################################
# get_peak_set()
########################################################################

#' Retrieve the stored peak set
#'
#' @param proj (MarchRProject) Project with a stored peak set from
#'   \code{add_reproducible_peak_set()}.
#'
#' @return A tibble with columns \code{chr}, \code{start}, \code{end} (0-based,
#'   end-exclusive) and peak metadata.
#'
#' @export
get_peak_set <- function(proj) {
  assert_for(proj, "MarchRProject")
  if (is.null(proj$peak_set) || nrow(proj$peak_set) == 0) {
    rlang::abort(
      "No peak set found. Run add_reproducible_peak_set() first."
    )
  }
  proj$peak_set
}


########################################################################
# add_peak_matrix()
########################################################################

#' Create a peaks x cells insertion count matrix
#'
#' Uses the stored peak set (or user-supplied ranges) and fragment data to
#' create a lazy \code{IterableMatrix} counting Tn5 insertions per peak per
#' cell.
#'
#' @param proj (MarchRProject) Project with fragments and a peak set.
#' @param peak_set (data.frame; optional) Peak ranges with \code{chr},
#'   \code{start}, \code{end} columns. If \code{NULL}, uses the stored peak
#'   set from \code{add_reproducible_peak_set()}.
#' @param ceiling (integer) Maximum count per cell per peak. Values above this
#'   are capped. Default is 4 (matching ArchR). Set to \code{NULL} to disable.
#' @param binarize (logical) If \code{TRUE}, convert counts to 0/1 after
#'   applying ceiling. Default \code{FALSE}.
#' @param mode (character) How to count overlaps: \code{"insertions"} counts
#'   each fragment end separately (0, 1, or 2 per fragment; matching ArchR),
#'   \code{"fragments"} counts at most 1 per fragment. Default
#'   \code{"insertions"}.
#' @param output_assay_name (character) Name of the assay to store. Default
#'   \code{"PeakMatrix"}.
#' @param frags_name (character) Fragment name. Auto-selected if only one.
#' @param dataset_names (character) Datasets to include. Default all.
#' @param blacklist (logical or data.frame) Blacklist filtering for fragments.
#' @param exclude_chr (character) Chromosomes to exclude from fragments.
#' @param overwrite (logical) Overwrite existing assay. Default \code{FALSE}.
#' @param verbose (logical) Print progress. Default \code{TRUE}.
#' @param ... Additional arguments.
#'
#' @return The modified MarchRProject with a \code{PeakMatrix} assay added to
#'   each dataset and peak annotations stored in
#'   \code{proj$feature_metadata[["PeakMatrix"]]}.
#'
#' @details
#' The peak matrix counts Tn5 insertions (both fragment ends) overlapping each
#' peak, matching ArchR's \code{addPeakMatrix()} behavior. The matrix is
#' created lazily via \code{BPCells::peak_matrix()} and remains disk-backed.
#'
#' With the default \code{ceiling = 4}, any cell-peak count above 4 is capped
#' to prevent outlier cells from dominating downstream analyses. This matches
#' ArchR's default.
#'
#' @seealso
#' \code{\link{add_reproducible_peak_set}} for creating the peak set
#' \code{\link{get_peak_set}} for retrieving the peak set
#'
#' @name add_peak_matrix
NULL

#' @export
#' @noRd
add_peak_matrix <- function(proj, ...) {
  UseMethod("add_peak_matrix")
}

#' @describeIn add_peak_matrix Create peak matrix for a MarchRProject.
#' @export
add_peak_matrix.MarchRProject <- function(
  proj,
  peak_set = NULL,
  ceiling = 4L,
  binarize = FALSE,
  mode = c("insertions", "fragments"),
  output_assay_name = "PeakMatrix",
  frags_name = character(0),
  dataset_names = character(0),
  blacklist = TRUE,
  exclude_chr = c("chrM", "chrY"),
  overwrite = FALSE,
  verbose = TRUE,
  ...
) {
  mode <- match.arg(mode)
  assert_for(proj, "MarchRProject")
  dataset_names <- select_dataset_names(proj, dataset_names)

  # Get peak set
  if (is.null(peak_set)) {
    peak_set <- get_peak_set(proj)
  }
  assert_for(peak_set, "data.frame")
  assertthat::assert_that(
    all(c("chr", "start", "end") %in% names(peak_set)),
    msg = "peak_set must have columns: chr, start, end"
  )

  # Resolve fragment name
  if (length(frags_name) == 0) {
    frags_name <- select_fragment_name(proj, frags_name = frags_name)
  }

  # Prepare ranges, sorted by chr then start for BPCells peak_matrix
  ranges <- peak_set[, c("chr", "start", "end"), drop = FALSE]
  ranges <- ranges[order(ranges$chr, ranges$start), ]

  # Resolve blacklist once
  bl <- resolve_blacklist(proj, blacklist)

  if (verbose) message("Creating peak matrix...")

  for (dataset_name in dataset_names) {
    if (!frags_name %in% get_fragment_names(proj, dataset_name)) next

    frags <- get_fragments(proj, dataset_name = dataset_name, frags_name)

    # Apply blacklist
    if (!is.null(bl)) {
      frags <- select_regions(frags, bl, invert_selection = TRUE)
    }

    # Exclude chromosomes
    if (length(exclude_chr) > 0) {
      keep_chr <- setdiff(chrNames(frags), exclude_chr)
      frags <- select_chromosomes(frags, keep_chr)
    }

    # Create peak matrix (lazy)
    mat <- peak_matrix(
      frags,
      ranges = ranges,
      mode = mode,
      explicit_peak_names = TRUE
    )

    # Apply ceiling (lazy streaming operation)
    if (!is.null(ceiling)) {
      mat <- min_scalar(mat, ceiling)
    }

    # Apply binarize (lazy streaming operation)
    if (binarize) {
      mat <- binarize(mat)
    }

    if (verbose) {
      message(sprintf(
        "  %s: %d peaks x %d cells",
        dataset_name, nrow(mat), ncol(mat)
      ))
    }

    proj <- add_matrix(
      proj,
      mat,
      mat_name = output_assay_name,
      dataset_name = dataset_name,
      overwrite = overwrite
    )
  }

  # Store peak annotations as feature_metadata
  peak_names <- paste0(ranges$chr, ":", ranges$start, "-", ranges$end)
  peak_metadata <- as.data.frame(peak_set)
  rownames(peak_metadata) <- peak_names
  proj$feature_metadata[[output_assay_name]] <- peak_metadata

  if (verbose) message("Done.")
  return(proj)
}


########################################################################
# Internal: call peaks per replicate
########################################################################

#' Call peaks for each pseudobulk replicate
#'
#' @keywords internal
#' @noRd
.call_peaks_per_replicate <- function(
  merged_frags,
  group_coverages,
  peak_method,
  peak_dir,
  effective_genome_size,
  additional_params,
  macs_executable,
  chrom_sizes_df,
  peak_width,
  peak_tiling,
  fdr_cutoff,
  threads,
  verbose
) {
  all_peaks <- list()

  for (group_name in names(group_coverages)) {
    reps <- group_coverages[[group_name]]

    for (rep_name in names(reps)) {
      cells <- reps[[rep_name]]
      rep_label <- paste0(group_name, "_", rep_name)

      if (verbose) {
        message(sprintf("  %s: %d cells", rep_label, length(cells)))
      }

      # Subset fragments to this replicate's cells (lazy)
      rep_frags <- select_cells(merged_frags, cells)

      peaks <- tryCatch({
        if (peak_method %in% c("macs3", "macs2")) {
          rep_path <- file.path(peak_dir, rep_label)
          call_peaks_macs(
            rep_frags,
            path = rep_path,
            effective_genome_size = effective_genome_size,
            additional_params = additional_params,
            macs_executable = macs_executable,
            threads = 1L,
            verbose = FALSE
          )
        } else {
          call_peaks_tile(
            rep_frags,
            chromosome_sizes = chrom_sizes_df,
            peak_width = peak_width,
            peak_tiling = peak_tiling,
            fdr_cutoff = fdr_cutoff,
            merge_peaks = "none"
          )
        }
      }, error = function(e) {
        if (verbose) {
          message(sprintf("    Warning: peak calling failed for %s: %s",
                          rep_label, conditionMessage(e)))
        }
        tibble::tibble()
      })

      if (nrow(peaks) > 0) {
        peaks$group_name <- group_name
        peaks$replicate <- rep_label
        all_peaks <- c(all_peaks, list(peaks))
      }
    }
  }

  if (length(all_peaks) == 0) {
    return(tibble::tibble())
  }
  do.call(rbind, all_peaks)
}


########################################################################
# Internal: build reproducible peak set
########################################################################

#' Filter peaks for reproducibility and merge across groups
#'
#' Implements ArchR's reproducibility algorithm:
#' 1. Per replicate: resolve overlaps (highest score wins)
#' 2. Compute replicateScoreQuantile per replicate
#' 3. Merge across replicates by replicateScoreQuantile
#' 4. Count how many replicates overlap each candidate
#' 5. Filter by reproducibility threshold
#' 6. Compute groupScoreQuantile, cap per-group peaks
#' 7. Merge across groups by groupScoreQuantile
#'
#' @keywords internal
#' @noRd
.build_reproducible_peak_set <- function(
  all_peaks,
  group_coverages,
  reproducibility,
  max_peaks,
  peaks_per_cell,
  min_cells,
  peak_method,
  verbose
) {
  # Normalize score column across methods
  score_col <- if (peak_method %in% c("macs3", "macs2")) "log10_pvalue" else "enrichment"
  all_peaks$peak_score <- all_peaks[[score_col]]

  group_peaks_list <- list()

  for (group_name in names(group_coverages)) {
    reps <- group_coverages[[group_name]]
    n_replicates <- length(reps)
    n_cells <- length(unique(unlist(reps, use.names = FALSE)))

    if (n_cells < min_cells) {
      if (verbose) {
        message(sprintf(
          "  Skipping group '%s': %d cells < min_cells (%d)",
          group_name, n_cells, min_cells
        ))
      }
      next
    }

    group_peaks <- all_peaks[all_peaks$group_name == group_name, ]
    if (nrow(group_peaks) == 0) next

    # Step 1-2: Per-replicate overlap resolution + quantile scoring
    rep_names <- unique(group_peaks$replicate)
    rep_peaks_list <- list()

    for (rep_name in rep_names) {
      rep_peaks <- group_peaks[group_peaks$replicate == rep_name, ]
      if (nrow(rep_peaks) == 0) next

      # Sort by score descending (merge_peaks_iterative uses row order as priority)
      rep_peaks <- rep_peaks[order(rep_peaks$peak_score, decreasing = TRUE), ]
      rep_peaks <- .safe_merge_peaks(rep_peaks)

      # Compute replicate score quantile
      rep_peaks$replicateScoreQuantile <- rank(rep_peaks$peak_score) /
        nrow(rep_peaks)
      rep_peaks$replicate <- rep_name
      rep_peaks_list <- c(rep_peaks_list, list(rep_peaks))
    }

    all_rep_peaks <- do.call(rbind, rep_peaks_list)
    if (is.null(all_rep_peaks) || nrow(all_rep_peaks) == 0) next

    # Step 3: Merge across replicates by replicateScoreQuantile
    all_rep_peaks <- all_rep_peaks[
      order(all_rep_peaks$replicateScoreQuantile, decreasing = TRUE),
    ]
    candidates <- .safe_merge_peaks(all_rep_peaks)

    # Step 4: Count reproducibility (how many replicates overlap each candidate)
    candidates$reproducibility <- .count_replicate_overlaps(
      candidates, all_rep_peaks, "replicate"
    )

    # Step 5: Filter by reproducibility threshold. Matches ArchR: the
    # reproducibility string is parsed per-group with n = number of
    # replicates, so expressions like "(n+1)/2" adapt to each group.
    if (n_replicates > 1) {
      min_rep <- eval(parse(text = reproducibility), envir = list(n = n_replicates))
      candidates <- candidates[candidates$reproducibility >= min_rep, ]
    }
    if (nrow(candidates) == 0) next

    # Step 6: Compute groupScoreQuantile and cap
    candidates$groupScoreQuantile <- rank(
      candidates$replicateScoreQuantile
    ) / nrow(candidates)

    group_max <- min(max_peaks, n_cells * peaks_per_cell)
    if (nrow(candidates) > group_max) {
      candidates <- candidates[
        order(candidates$groupScoreQuantile, decreasing = TRUE),
      ]
      candidates <- candidates[seq_len(group_max), ]
    }

    candidates$group_name <- group_name
    group_peaks_list <- c(group_peaks_list, list(candidates))

    if (verbose) {
      message(sprintf(
        "  Group '%s': %d reproducible peaks (from %d replicates)",
        group_name, nrow(candidates), n_replicates
      ))
    }
  }

  if (length(group_peaks_list) == 0) {
    return(tibble::tibble())
  }

  # Step 7: Merge across all groups by groupScoreQuantile
  union_peaks <- do.call(rbind, group_peaks_list)
  union_peaks <- union_peaks[
    order(union_peaks$groupScoreQuantile, decreasing = TRUE),
  ]
  union_peaks <- .safe_merge_peaks(union_peaks)

  # Return clean columns
  keep_cols <- intersect(
    c("chr", "start", "end", "peak_score", "group_name",
      "groupScoreQuantile", "replicateScoreQuantile", "reproducibility"),
    names(union_peaks)
  )
  union_peaks[, keep_cols, drop = FALSE]
}


########################################################################
# Internal: safe merge_peaks_iterative wrapper
########################################################################

#' Resolve overlapping peaks, keeping all non-overlapping peaks
#'
#' BPCells' merge_peaks_iterative drops non-overlapping peaks due to
#' self-overlap handling. This wrapper preserves them.
#'
#' @param peaks (data.frame) Peaks with chr, start, end, ordered by priority.
#' @return data.frame with overlaps resolved (subset of input).
#' @keywords internal
#' @noRd
.safe_merge_peaks <- function(peaks) {
  if (nrow(peaks) == 0) return(peaks)

  # Deduplicate identical ranges first
  peaks <- dplyr::distinct(peaks, chr, start, end, .keep_all = TRUE)
  if (nrow(peaks) <= 1) return(peaks)

  merged <- merge_peaks_iterative(peaks)

  # merge_peaks_iterative may drop non-overlapping peaks due to
  # self-overlap in range_overlaps(); fall back to input if empty

  if (nrow(merged) == 0) {
    return(peaks)
  }
  merged
}


########################################################################
# Internal: count replicate overlaps
########################################################################

#' Count how many replicates have a peak overlapping each candidate
#'
#' @param candidates (data.frame) Non-overlapping candidate peaks with
#'   chr, start, end.
#' @param all_peaks (data.frame) All replicate peaks with chr, start, end
#'   and a replicate column.
#' @param replicate_col (character) Column name identifying replicates.
#' @return Integer vector of overlap counts, one per candidate.
#' @keywords internal
#' @noRd
.count_replicate_overlaps <- function(candidates, all_peaks, replicate_col) {
  replicates <- unique(all_peaks[[replicate_col]])
  counts <- integer(nrow(candidates))

  for (rep_name in replicates) {
    rep_peaks <- all_peaks[all_peaks[[replicate_col]] == rep_name, ]
    has_overlap <- .overlaps_any(
      candidates$chr, candidates$start, candidates$end,
      rep_peaks$chr, rep_peaks$start, rep_peaks$end
    )
    counts <- counts + as.integer(has_overlap)
  }
  counts
}


########################################################################
# Internal: overlap detection
########################################################################

#' Check if each query range overlaps any subject range
#'
#' For each query range, returns TRUE if any subject range on the same
#' chromosome overlaps it. Uses 0-based, end-exclusive coordinates.
#'
#' @param q_chr,q_start,q_end Query ranges (vectors).
#' @param s_chr,s_start,s_end Subject ranges (vectors).
#' @return Logical vector, one per query.
#' @keywords internal
#' @noRd
.overlaps_any <- function(q_chr, q_start, q_end, s_chr, s_start, s_end) {
  result <- logical(length(q_chr))

  for (chr in unique(q_chr)) {
    qi <- which(q_chr == chr)
    si <- which(s_chr == chr)
    if (length(si) == 0) next

    ss <- s_start[si]
    se <- s_end[si]

    # Sort subjects by start for more efficient comparison
    ord <- order(ss)
    ss <- ss[ord]
    se <- se[ord]

    for (j in qi) {
      # Two 0-based end-exclusive ranges overlap iff start1 < end2 AND start2 < end1
      if (any(ss < q_end[j] & q_start[j] < se)) {
        result[j] <- TRUE
      }
    }
  }
  result
}


########################################################################
# Internal: peak annotation
########################################################################

#' Annotate peaks with peakType (Promoter/Intronic/Distal)
#'
#' Matches ArchR's peak annotation logic. Promoter is highest priority.
#' Requires gene annotations in the project genome.
#'
#' @param proj (MarchRProject) Project with genome annotations.
#' @param peak_set (data.frame) Peaks with chr, start, end.
#' @param promoter_region (numeric) c(upstream, downstream) from TSS.
#' @return peak_set with peakType column added (or unchanged if no annotations).
#' @keywords internal
#' @noRd
.annotate_peaks <- function(proj, peak_set, promoter_region = c(2000L, 100L)) {
  genes <- tryCatch(
    get_gene_annotations(proj, name = "genes"),
    error = function(e) NULL
  )
  if (is.null(genes) || nrow(genes) == 0) {
    return(peak_set)
  }

  # Peak midpoints for annotation (0-based)
  peak_mids <- as.integer((peak_set$start + peak_set$end) %/% 2L)

  # Compute TSS positions (0-based)
  if ("strand" %in% names(genes)) {
    tss <- ifelse(genes$strand == "+", genes$start, genes$end)
  } else {
    tss <- genes$start
  }

  # Build promoter regions (0-based, end-exclusive)
  promoters <- tibble::tibble(
    chr = genes$chr,
    start = pmax(tss - promoter_region[1], 0L),
    end = tss + promoter_region[2]
  )

  # Default: Distal
  peak_type <- rep("Distal", nrow(peak_set))

  # Gene body overlap → Intronic
  gene_overlap <- .overlaps_any(
    peak_set$chr, peak_mids, peak_mids + 1L,
    genes$chr, genes$start, genes$end
  )
  peak_type[gene_overlap] <- "Intronic"

  # Promoter overlap → Promoter (highest priority, overrides Intronic)
  promoter_overlap <- .overlaps_any(
    peak_set$chr, peak_mids, peak_mids + 1L,
    promoters$chr, promoters$start, promoters$end
  )
  peak_type[promoter_overlap] <- "Promoter"

  peak_set$peakType <- peak_type
  peak_set
}


########################################################################
# Internal: reproducibility expression validation
########################################################################

#' Validate the reproducibility expression at function entry
#'
#' Ensures \code{reproducibility} parses and returns a finite numeric when
#' evaluated with \code{n = 2} (a generic replicate count). This catches
#' typos early before peak calling starts.
#'
#' @param reproducibility (character) The user-supplied expression.
#' @keywords internal
#' @noRd
.validate_reproducibility <- function(reproducibility) {
  expr <- tryCatch(parse(text = reproducibility), error = function(e) {
    rlang::abort(sprintf(
      "reproducibility = '%s' is not a valid R expression: %s",
      reproducibility, conditionMessage(e)
    ))
  })
  val <- tryCatch(eval(expr, envir = list(n = 2L)), error = function(e) {
    rlang::abort(sprintf(
      "reproducibility = '%s' failed to evaluate: %s",
      reproducibility, conditionMessage(e)
    ))
  })
  if (!is.numeric(val) || length(val) != 1L || !is.finite(val)) {
    rlang::abort(sprintf(
      "reproducibility = '%s' must evaluate to a single finite number (got: %s)",
      reproducibility, paste(val, collapse = ", ")
    ))
  }
  invisible(TRUE)
}
