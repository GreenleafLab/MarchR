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
#'   (default) or \code{"macs2"}. Both call \code{BPCells::call_peaks_macs()}
#'   with the corresponding executable name; see \code{macs_executable} for
#'   custom install paths.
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
#'   Default \code{"--call-summits --keep-dup all --shift -75 --extsize 150
#'   --nomodel --nolambda"} (ArchR's flags minus \code{-q 0.1}). For ArchR's
#'   peaks, add \code{"-q 0.1"} and set \code{effective_genome_size = 2.7e9}.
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
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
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
#'     \code{BPCells::call_peaks_macs()}.
#'   \item Extend 1bp summits to fixed-width peaks (501bp default).
#'   \item Per group: resolve intra-replicate overlaps via
#'     \code{BPCells::merge_peaks_iterative()} (highest score wins), compute
#'     replicate score quantiles, then merge across replicates.
#'   \item Filter peaks found in fewer than \code{reproducibility} replicates.
#'   \item Cap per-group peaks at \code{min(max_peaks, n_cells * peaks_per_cell)}.
#'   \item Merge all group peaks into a union set via
#'     \code{BPCells::merge_peaks_iterative()} (highest \code{groupScoreQuantile}
#'     wins).
#'   \item Annotate peaks as Promoter/Exonic/Intronic/Distal using gene
#'     annotations (if available in the project genome).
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
#'   \item Exonic needs an \code{"exons"} gene annotation; otherwise Intronic.
#'   \item No MACS \code{-q} (ArchR: 0.1); genome size is the summed
#'     chromosome sizes (ArchR: 2.7e9).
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
  peak_method = c("macs3", "macs2"),
  reproducibility = "2",
  peaks_per_cell = 500L,
  max_peaks = 150000L,
  extend_summits = 250L,
  effective_genome_size = NULL,
  additional_params = "--call-summits --keep-dup all --shift -75 --extsize 150 --nomodel --nolambda",
  exclude_chr = c("chrM", "chrY"),
  blacklist = TRUE,
  min_cells = 25L,
  promoter_region = c(2000L, 100L),
  frags_name = character(0),
  dataset_names = character(0),
  macs_executable = NULL,
  threads = get_threads(),
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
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
  if (is.null(macs_executable)) {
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

  if (verbose) {
    n_cells <- length(unique(unlist(group_cov, use.names = FALSE)))
    run <- .log_start("Peak calling", sprintf(
      "%s in %s (%s), %s, reproducibility %s", .log_plural(sum(lengths(group_cov)), "replicate"),
      .log_plural(length(group_cov), "group"), .log_plural(n_cells, "cell"), peak_method, reproducibility
    ))
  }

  # Merge fragments across datasets, drop blacklist regions and excluded
  # chromosomes (all lazy)
  merged_frags <- .resolve_project_fragments(
    proj = proj,
    dataset_names = dataset_names,
    frags_name = frags_name,
    blacklist = blacklist,
    exclude_chr = exclude_chr,
    verbose = verbose
  )

  # Resolve effective genome size for MACS
  if (is.null(effective_genome_size)) {
    chrom_sizes <- get_chrom_sizes(proj)
    if (length(exclude_chr) > 0) {
      chrom_sizes <- chrom_sizes[!chrom_sizes$chr %in% exclude_chr, ]
    }
    effective_genome_size <- sum(chrom_sizes$end - chrom_sizes$start)
  }

  # Temporary directory for peak calling output
  peak_dir <- file.path(proj$dir, "peak_calling")
  dir.create(peak_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(peak_dir, recursive = TRUE), add = TRUE)

  # Call peaks per replicate
  all_peaks <- .call_peaks_per_replicate(
    merged_frags = merged_frags,
    group_coverages = group_cov,
    peak_dir = peak_dir,
    effective_genome_size = effective_genome_size,
    additional_params = additional_params,
    macs_executable = macs_executable,
    threads = threads,
    verbose = verbose
  )

  if (nrow(all_peaks) == 0) {
    rlang::abort(
      "No peaks called. Check that MACS is installed and fragments are non-empty."
    )
  }

  # Extend 1bp MACS summits to fixed-width peaks
  all_peaks$summit_pos <- all_peaks$start + all_peaks$summit_offset
  all_peaks$start <- pmax(all_peaks$summit_pos - extend_summits, 0L)
  all_peaks$end <- all_peaks$summit_pos + extend_summits + 1L

  # Build reproducible peak set
  reproducible <- .build_reproducible_peak_set(
    all_peaks = all_peaks,
    group_coverages = group_cov,
    reproducibility = reproducibility,
    max_peaks = max_peaks,
    peaks_per_cell = peaks_per_cell,
    min_cells = min_cells,
    verbose = verbose
  )
  peak_set <- reproducible$union

  if (nrow(peak_set) == 0) {
    rlang::abort(
      "No reproducible peaks found. Try lowering the reproducibility threshold."
    )
  }

  # Annotate peaks with peakType if gene annotations are available
  t0 <- steady_clock_seconds_rcpp()
  peak_set <- .annotate_peaks(proj, peak_set, promoter_region)

  if (verbose && "peakType" %in% names(peak_set)) {
    type_counts <- table(peak_set$peakType)
    .log_step(sprintf(
      "Annotated %s: %s", .log_plural(nrow(peak_set), "peak"),
      paste(.log_count(as.integer(type_counts)), names(type_counts), collapse = ", ")
    ), since = t0)
  }

  proj$peak_set <- peak_set
  # Per-group sets are kept alongside the union so downstream consumers that need
  # one peak set per cell type do not have to re-call peaks.
  proj$group_peak_sets <- reproducible$by_group
  if (verbose) {
    .log_finish(run, sprintf(
      "added peak set (%s) and %s", .log_plural(nrow(peak_set), "peak"),
      .log_plural(length(reproducible$by_group), "group peak set")
    ))
  }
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
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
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
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  mode <- match.arg(mode)
  assert_for(proj, "MarchRProject")
  requested <- length(dataset_names) > 0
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

  # Sort happens per-dataset below: chrNames(frags) can change after the
  # exclude_chr step, so a single outside-the-loop sort would be wrong.
  ranges <- peak_set[, c("chr", "start", "end"), drop = FALSE]

  # Resolve blacklist once
  bl <- resolve_blacklist(proj, blacklist)

  if (verbose) {
    run <- .log_start("Peak matrix", sprintf(
      "%s, %s", .log_plural(nrow(ranges), "peak"), .log_plural(length(dataset_names), "dataset")
    ))
  }

  n_added <- 0L
  n_cells <- 0L
  for (dataset_name in dataset_names) {
    if (!frags_name %in% get_fragment_names(proj, dataset_name)) {
      if (requested) {
        rlang::warn(sprintf("Dataset '%s' has no '%s' fragments; skipped.", dataset_name, frags_name))
      }
      if (verbose) .log_step(sprintf("%s: no '%s' fragments, skipped", dataset_name, frags_name))
      next
    }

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

    # Match BPCells's expected order: position-in-chrNames(frags), then end,
    # then start. Pre-sorting here avoids the in-peak_matrix() warning + resort.
    ranges_sorted <- ranges[order_ranges(ranges, chrNames(frags)), , drop = FALSE]

    # Create peak matrix (lazy)
    mat <- peak_matrix(
      frags,
      ranges = ranges_sorted,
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
      .log_step(sprintf(
        "%s: built %s x %s matrix", dataset_name, .log_count(nrow(mat)), .log_count(ncol(mat))
      ))
    }

    proj <- add_matrix(
      proj,
      mat,
      mat_name = output_assay_name,
      dataset_name = dataset_name,
      overwrite = overwrite
    )
    n_added <- n_added + 1L
    n_cells <- n_cells + ncol(mat)
  }

  # Store peak annotations as feature_metadata
  peak_names <- paste0(ranges$chr, ":", ranges$start, "-", ranges$end)
  peak_metadata <- as.data.frame(peak_set)
  rownames(peak_metadata) <- peak_names
  proj$feature_metadata[[output_assay_name]] <- peak_metadata

  if (verbose) {
    .log_finish(run, sprintf(
      "added assay '%s' to %s (%s)", output_assay_name, .log_plural(n_added, "dataset"),
      .log_plural(n_cells, "cell")
    ))
  }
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
  peak_dir,
  effective_genome_size,
  additional_params,
  macs_executable,
  threads,
  verbose
) {
  all_peaks <- list()

  for (group_name in names(group_coverages)) {
    reps <- group_coverages[[group_name]]

    for (rep_name in names(reps)) {
      cells <- reps[[rep_name]]
      rep_label <- paste0(group_name, "_", rep_name)
      t0 <- steady_clock_seconds_rcpp()

      # Subset fragments to this replicate's cells (lazy)
      rep_frags <- select_cells(merged_frags, cells)

      peaks <- tryCatch({
        rep_path <- file.path(peak_dir, rep_label)
        suppressMessages(call_peaks_macs(
          rep_frags,
          path = rep_path,
          effective_genome_size = effective_genome_size,
          additional_params = additional_params,
          macs_executable = macs_executable,
          threads = 1L,
          verbose = FALSE
        ))
      }, error = function(e) {
        rlang::warn(sprintf(
          "Peak calling failed for %s: %s", rep_label, sub("\n.*", "", conditionMessage(e))
        ))
        NULL
      })

      if (is.null(peaks)) {
        if (verbose) .log_step(paste0(rep_label, ": peak calling failed, skipped"), since = t0)
        next
      }
      if (verbose) {
        .log_step(sprintf(
          "%s: called %s from %s", rep_label, .log_plural(nrow(peaks), "summit"),
          .log_plural(length(cells), "cell")
        ), since = t0)
      }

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
  verbose
) {
  all_peaks$peak_score <- all_peaks$log10_pvalue

  group_peaks_list <- list()
  log_no_peaks <- function(group_name, since) {
    if (verbose) .log_step(paste0(group_name, ": no reproducible peaks"), since = since)
  }

  for (group_name in names(group_coverages)) {
    t0 <- steady_clock_seconds_rcpp()
    reps <- group_coverages[[group_name]]
    n_replicates <- length(reps)
    n_cells <- length(unique(unlist(reps, use.names = FALSE)))

    if (n_cells < min_cells) {
      if (verbose) {
        .log_step(sprintf(
          "%s: skipped (%s < min_cells %s)", group_name, .log_plural(n_cells, "cell"),
          .log_count(min_cells)
        ))
      }
      next
    }

    group_peaks <- all_peaks[all_peaks$group_name == group_name, ]
    if (nrow(group_peaks) == 0) {
      log_no_peaks(group_name, t0)
      next
    }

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
    if (is.null(all_rep_peaks) || nrow(all_rep_peaks) == 0) {
      log_no_peaks(group_name, t0)
      next
    }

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
    if (nrow(candidates) == 0) {
      log_no_peaks(group_name, t0)
      next
    }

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
      .log_step(sprintf(
        "%s: kept %s (%s)", group_name, .log_plural(nrow(candidates), "reproducible peak"),
        .log_plural(n_replicates, "replicate")
      ), since = t0)
    }
  }

  kept_groups <- vapply(group_peaks_list, function(p) as.character(p$group_name[[1]]), character(1))
  n_group_peaks <- sum(vapply(group_peaks_list, nrow, integer(1)))

  if (length(group_peaks_list) == 0) {
    return(list(union = tibble::tibble(), by_group = list()))
  }

  # Step 7: Merge across all groups by groupScoreQuantile
  t0 <- steady_clock_seconds_rcpp()
  union_peaks <- do.call(rbind, group_peaks_list)
  union_peaks <- union_peaks[
    order(union_peaks$groupScoreQuantile, decreasing = TRUE),
  ]
  union_peaks <- .safe_merge_peaks(union_peaks)
  if (verbose) {
    .log_step(sprintf(
      "Merged %s into %s", .log_plural(n_group_peaks, "group peak"),
      .log_plural(nrow(union_peaks), "peak")
    ), since = t0)
  }

  # summit_pos is retained so narrowPeak export can write an exact summit offset.
  # It is not simply extend_summits for peaks clamped at a chromosome start.
  keep_cols <- function(peaks) {
    intersect(
      c("chr", "start", "end", "summit_pos", "peak_score", "group_name",
        "groupScoreQuantile", "replicateScoreQuantile", "reproducibility"),
      names(peaks)
    )
  }

  list(
    union = union_peaks[, keep_cols(union_peaks), drop = FALSE],
    by_group = lapply(
      purrr::set_names(group_peaks_list, kept_groups),
      function(p) p[, keep_cols(p), drop = FALSE]
    )
  )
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

#' Annotate peaks with peakType (Promoter/Exonic/Intronic/Distal)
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

  # TSS (0-based): first base on +, last base on -
  minus <- if ("strand" %in% names(genes)) genes$strand == "-" else rep(FALSE, nrow(genes))
  tss <- ifelse(minus, genes$end - 1L, genes$start)

  # Promoters oriented by strand, like ArchR's extendGR()
  promoters <- tibble::tibble(
    chr = genes$chr,
    start = pmax(tss - ifelse(minus, promoter_region[2], promoter_region[1]), 0L),
    end = tss + ifelse(minus, promoter_region[1], promoter_region[2]) + 1L
  )

  # Default: Distal
  peak_type <- rep("Distal", nrow(peak_set))

  # Gene body overlap → Intronic
  gene_overlap <- .overlaps_any(
    peak_set$chr, peak_mids, peak_mids + 1L,
    genes$chr, genes$start, genes$end
  )
  peak_type[gene_overlap] <- "Intronic"

  # Gene and exon overlap → Exonic
  exons <- tryCatch(get_gene_annotations(proj, name = "exons"), error = function(e) NULL)
  if (NROW(exons) > 0) {
    peak_type[gene_overlap & .overlaps_any(peak_set$chr, peak_mids, peak_mids + 1L,
                                           exons$chr, exons$start, exons$end)] <- "Exonic"
  }

  # Promoter overlap → Promoter (highest priority)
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

########################################################################
# Peak annotation helpers
########################################################################

# Build a GRanges (1-based) from the peak_set tibble (0-based).
.peak_set_to_granges <- function(peak_set) {
  GenomicRanges::GRanges(
    seqnames = peak_set$chr,
    ranges = IRanges::IRanges(start = peak_set$start + 1, end = peak_set$end)
  )
}

# Per-peak coordinate keys for matrix rownames. Coordinates are stored as
# doubles, so format them without scientific notation to keep round values
# (e.g. 1000000, not 1e+06) consistent with PeakMatrix rownames.
.peak_set_keys <- function(peak_set) {
  fmt <- function(x) format(x, scientific = FALSE, trim = TRUE)
  paste0(peak_set$chr, ":", fmt(peak_set$start), "-", fmt(peak_set$end))
}

# A PeakMatrix's rows are sorted into the fragment file's chromosome order, so
# they are a permutation of peak_set's rows rather than a copy. Callers pairing
# the two must align on peak keys; returns those keys in peak_set row order.
.assert_peak_rows_match <- function(peak_set, peak_mat, what = "PeakMatrix") {
  keys <- .peak_set_keys(peak_set)
  rn   <- rownames(peak_mat)
  if (is.null(rn) || length(rn) != length(keys) || !setequal(rn, keys)) {
    rlang::abort(c(
      sprintf("%s rows do not describe the same peaks as the project peak set.", what),
      i = sprintf("%d peaks in peak_set, %d rows in %s.",
                  length(keys), length(rn), what),
      i = sprintf("Rebuild %s after changing the peak set.", what)
    ))
  }
  invisible(keys)
}

# Coerce GRanges / GRangesList / list / named BED-path vector to a named GRangesList.
.coerce_to_grangeslist <- function(regions) {
  if (inherits(regions, "GRangesList")) {
    if (is.null(names(regions))) {
      names(regions) <- sprintf("Region_%d", seq_along(regions))
    } else if (anyNA(names(regions)) || any(!nzchar(names(regions)))) {
      rlang::abort("All annotation entries must have non-empty, non-NA names.")
    }
    return(regions)
  }
  if (inherits(regions, "GRanges")) {
    grl <- GenomicRanges::GRangesList(regions)
    names(grl) <- "Region_1"
    return(grl)
  }
  if (is.list(regions) && all(vapply(regions, inherits, logical(1), "GRanges"))) {
    grl <- GenomicRanges::GRangesList(regions)
    if (is.null(names(grl))) {
      names(grl) <- sprintf("Region_%d", seq_along(grl))
    } else if (anyNA(names(grl)) || any(!nzchar(names(grl)))) {
      rlang::abort("All annotation entries must have non-empty, non-NA names.")
    }
    return(grl)
  }
  if (is.character(regions) && !is.null(names(regions))) {
    if (anyNA(names(regions)) || any(!nzchar(names(regions)))) {
      rlang::abort("All annotation entries must have non-empty, non-NA names.")
    }
    grl_list <- lapply(regions, function(path) {
      df <- utils::read.table(path, header = FALSE, sep = "\t",
                              stringsAsFactors = FALSE)
      GenomicRanges::GRanges(
        seqnames = df[[1]],
        ranges   = IRanges::IRanges(start = df[[2]] + 1L, end = df[[3]])
      )
    })
    return(GenomicRanges::GRangesList(grl_list))
  }
  rlang::abort(
    "regions must be a GRanges, GRangesList, list of GRanges, or named character vector of BED file paths."
  )
}

# Resolve BSgenome from arg or from proj$genome$sequence.
.resolve_bsgenome <- function(proj, bsgenome) {
  if (!is.null(bsgenome)) {
    return(bsgenome)
  }
  pkg <- proj$genome$sequence
  if (length(pkg) == 0 || !nzchar(pkg)) {
    rlang::abort(c(
      "No BSgenome configured.",
      i = "Set one with `set_genome_sequence(proj, genome = 'hg38')` or pass `bsgenome = ...` to this call."
    ))
  }
  if (!requireNamespace(pkg, quietly = TRUE)) {
    rlang::abort(sprintf(
      "BSgenome package '%s' is not installed. Install: BiocManager::install('%s')",
      pkg, pkg
    ))
  }
  get(pkg, envir = asNamespace(pkg))
}

# Port of ArchR's .summarizeChromVARMotifs. De-duplicates PWMatrixList names by
# extracting the post-LINE token from chromVARmotifs IDs when present and appending
# a 1-based index suffix to guarantee uniqueness.
.summarize_chromvar_motifs <- function(pwms) {
  if (length(pwms) == 0) return(pwms)
  ids <- vapply(pwms, function(p) p@ID, character(1))
  raw_names <- vapply(pwms, function(p) p@name, character(1))
  new_names <- vapply(seq_along(pwms), function(x) {
    namex <- make.names(raw_names[[x]])
    if (grepl("LINE", namex)) {
      parts <- strsplit(ids[[x]], "_", fixed = TRUE)[[1]]
      line_idx <- grep("LINE", parts)
      if (length(line_idx) > 0 && line_idx[1] + 1 <= length(parts)) {
        namex <- parts[[line_idx[1] + 1]]
      }
    }
    namex <- sub("\\.$", "", namex)
    paste0(namex, "_", x)
  }, character(1))
  names(pwms) <- new_names
  pwms
}


########################################################################
# add_peak_gc() method definition
########################################################################

#' Add GC content to the peak set
#'
#' Computes per-peak GC fraction using a BSgenome reference and stores it as
#' a `gc` column on `proj$peak_set`. Also populates `proj$peak_set$idx` as a
#' 1-based row identity column.
#'
#' @param proj (MarchRProject) Project with a populated peak set.
#' @param bsgenome (BSgenome or NULL) Reference genome from which to extract
#'   sequences. When `NULL` (default), resolved from `proj$genome$sequence`
#'   (set via `set_genome_sequence()`).
#' @param overwrite (logical) Whether to recompute when `gc` already exists.
#'   Default `FALSE`.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @param ... Currently unused.
#'
#' @return The modified MarchRProject with `peak_set$gc` and `peak_set$idx`
#'   populated.
#'
#' @details
#' Uses `BSgenome::getSeq()` to retrieve sequences for each peak, then
#' `Biostrings::letterFrequency(_, "GC", as.prob = TRUE)` to compute GC
#' fraction. Required by `add_motif_annotations()` and
#' `add_background_peaks()` downstream.
#'
#' Equivalent to the inline GC computation inside ArchR's
#' `addReproduciblePeakSet()`.
#'
#' @name add_peak_gc
NULL

#' @export
#' @noRd
add_peak_gc <- function(proj, ...) {
  UseMethod("add_peak_gc")
}

#' @rdname add_peak_gc
#' @export
add_peak_gc.MarchRProject <- function(
  proj,
  bsgenome = NULL,
  overwrite = FALSE,
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(proj, "MarchRProject")
  if (is.null(proj$peak_set) || nrow(proj$peak_set) == 0) {
    rlang::abort("Project has no peak set. Run add_reproducible_peak_set() first.")
  }

  if ("gc" %in% names(proj$peak_set) && !overwrite) {
    rlang::warn("peak_set$gc already exists; set overwrite = TRUE to recompute.")
    if (!"idx" %in% names(proj$peak_set)) {
      proj$peak_set$idx <- seq_len(nrow(proj$peak_set))
    }
    return(proj)
  }

  needed <- c("BSgenome", "Biostrings")
  missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    rlang::abort(sprintf(
      "Package(s) required for add_peak_gc(): %s. Install: BiocManager::install(c(%s))",
      paste(missing, collapse = ", "),
      paste(sprintf('"%s"', missing), collapse = ", ")
    ))
  }
  bsgenome <- .resolve_bsgenome(proj, bsgenome)
  if (!methods::is(bsgenome, "BSgenome")) {
    rlang::abort("`bsgenome` must be a BSgenome object (e.g. BSgenome.Hsapiens.UCSC.hg38).")
  }

  peak_chrs    <- unique(proj$peak_set$chr)
  genome_seqs  <- as.character(BSgenome::seqnames(bsgenome))
  missing_seqs <- setdiff(peak_chrs, genome_seqs)
  if (length(missing_seqs) > 0) {
    rlang::abort(sprintf(
      "Peak chromosomes not found in BSgenome: %s",
      paste(head(missing_seqs, 5), collapse = ", ")
    ))
  }

  if (verbose) {
    run <- .log_start("Peak GC", sprintf(
      "%s on %s", .log_plural(nrow(proj$peak_set), "peak"), .log_plural(length(peak_chrs), "chromosome")
    ))
  }
  t0 <- steady_clock_seconds_rcpp()
  chr_groups <- split(seq_len(nrow(proj$peak_set)), proj$peak_set$chr)
  gc <- numeric(nrow(proj$peak_set))
  for (chr in names(chr_groups)) {
    chr_idx  <- chr_groups[[chr]]
    chr_seq  <- bsgenome[[chr]]
    views    <- Biostrings::Views( # 1-based
      chr_seq,
      start = proj$peak_set$start[chr_idx] + 1,
      end   = proj$peak_set$end[chr_idx]
    )
    af <- Biostrings::alphabetFrequency(views, as.prob = TRUE, baseOnly = TRUE)
    gc[chr_idx] <- af[, "G"] + af[, "C"]
    # Explicit cache eviction to prevent accumulation
    if (methods::.hasSlot(bsgenome, ".seqs_cache") &&
        exists(chr, envir = bsgenome@.seqs_cache, inherits = FALSE)) {
      rm(list = chr, envir = bsgenome@.seqs_cache)
    }
  }

  proj$peak_set$gc  <- gc
  proj$peak_set$idx <- seq_len(nrow(proj$peak_set))
  if (verbose) {
    .log_step(sprintf(
      "Computed GC content (mean %.3f, range %.3f-%.3f)", mean(gc), min(gc), max(gc)
    ), since = t0)
    .log_finish(run, "added peak_set columns 'gc', 'idx'")
  }
  proj
}

########################################################################
# add_peak_annotations() method definition
########################################################################

#' Add a generic peak annotation to a MarchRProject
#'
#' Builds a peak x annotation binary match matrix from input genomic regions
#' (GRanges, GRangesList, list of GRanges, or named character vector of BED
#' file paths) and stores it on the project alongside per-annotation
#' positions.
#'
#' @param proj (MarchRProject) Project with a populated peak set.
#' @param regions (GRanges, GRangesList, list, or named character vector)
#'   Input regions. See details for accepted forms.
#' @param name (character) Name of the annotation. Default `"Region"`.
#' @param overwrite (logical) Overwrite existing annotation with the same
#'   name. Default `FALSE`.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @param ... Currently unused.
#'
#' @return The modified MarchRProject with the annotation stored at
#'   `proj$peak_annotations[[name]]`. Match matrix rows carry coordinate-key
#'   rownames (`<chr>_<start>_<end>`).
#'
#' @details
#' Computes peak overlaps via `GenomicRanges::findOverlaps()` and constructs
#' a sparse `Matrix::dgCMatrix` of size (n_peaks x n_annotations) with 1
#' indicating peak overlap. Annotations with zero overlaps are dropped from
#' the result.
#'
#' Equivalent to ArchR's `addPeakAnnotations()` (AnnotationPeaks.R:157).
#'
#' @seealso `add_motif_annotations()` for PWM-based motif annotations.
#'
#' @name add_peak_annotations
NULL

#' @export
#' @noRd
add_peak_annotations <- function(proj, regions, ...) {
  UseMethod("add_peak_annotations")
}

#' @rdname add_peak_annotations
#' @export
add_peak_annotations.MarchRProject <- function(
  proj,
  regions,
  name = "Region",
  overwrite = FALSE,
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(proj, "MarchRProject")
  assert_for(name, "character")
  assertthat::assert_that(length(name) == 1, msg = "`name` must be a single character string.")
  if (is.null(proj$peak_set) || nrow(proj$peak_set) == 0) {
    rlang::abort("Project has no peak set. Run add_reproducible_peak_set() first.")
  }
  if (name %in% names(proj$peak_annotations) && !overwrite) {
    rlang::abort(sprintf(
      "Annotation '%s' already exists. Use overwrite = TRUE to replace.",
      name
    ))
  }

  assert_has_package(c("GenomicRanges", "IRanges", "S4Vectors"))
  region_grl <- .coerce_to_grangeslist(regions)
  peak_gr    <- .peak_set_to_granges(proj$peak_set)

  if (verbose) {
    run <- .log_start("Peak annotation", sprintf(
      "'%s', %s x %s", name, .log_plural(length(peak_gr), "peak"),
      .log_plural(length(region_grl), "region set")
    ))
  }
  t0 <- steady_clock_seconds_rcpp()

  unlisted   <- unlist(region_grl)
  hits       <- GenomicRanges::findOverlaps(peak_gr, unlisted, ignore.strand = TRUE)
  parent_idx <- rep(seq_along(region_grl), lengths(region_grl))

  m <- Matrix::sparseMatrix(
    i = S4Vectors::queryHits(hits),
    j = parent_idx[S4Vectors::subjectHits(hits)],
    x = 1.0,
    dims = c(length(peak_gr), length(region_grl))
  )

  m@x <- rep.int(1, length(m@x))
  rownames(m) <- .peak_set_keys(proj$peak_set)
  colnames(m) <- names(region_grl)

  keep <- Matrix::colSums(m) > 0
  if (verbose) {
    n_dropped <- sum(!keep)
    .log_step(paste0(
      sprintf("Matched %s", .log_plural(Matrix::nnzero(m), "peak-region pair")),
      if (n_dropped > 0) sprintf(", dropped %s with no overlaps", .log_plural(n_dropped, "region set"))
    ), since = t0)
  }
  m          <- m[, keep, drop = FALSE]
  region_grl <- region_grl[keep]

  proj$peak_annotations[[name]] <- list(
    name      = name,
    type      = "regions",
    matches   = m,
    positions = region_grl
  )

  if (verbose) {
    .log_finish(run, sprintf(
      "added peak annotation '%s' (%s)", name, .log_plural(ncol(m), "region set")
    ))
  }
  proj
}

########################################################################
# add_motif_annotations() method definition
########################################################################

#' Annotate peaks with TF motif matches
#'
#' Scans peaks against a `PWMatrixList` (from chromVARmotifs, JASPAR2020, or
#' user-supplied) and stores a peak x motif binary match matrix plus
#' per-motif position GRangesList on the project.
#'
#' @param proj (MarchRProject) Project with a populated peak set.
#' @param motif_set (character) PWM source. One of `"cisbp"`, `"encode"`,
#'   `"homer"`, `"JASPAR2020"`. Ignored when `motif_pwms` is supplied.
#'   Default `"cisbp"`.
#' @param motif_pwms (PWMatrixList or NULL) User-supplied PWMatrixList.
#'   When non-NULL, bypasses `motif_set`.
#' @param anno_name (character) Name to store under
#'   `proj$peak_annotations[[anno_name]]`. Default `"Motif"`.
#' @param species (character or NULL) Species for chromVARmotifs/JASPAR2020
#'   resolution. Auto-derived from the resolved BSgenome via
#'   `BSgenome::organism()` when NULL.
#' @param collection (character) JASPAR collection. Only used when
#'   `motif_set = "JASPAR2020"`. Default `"CORE"`.
#' @param cutoff (numeric) MOODS p-value cutoff for `motifmatchr::matchMotifs`.
#'   Default `5e-05` (matches ArchR).
#' @param width (integer) `w` argument to `motifmatchr::matchMotifs`. Default
#'   `7L` (matches ArchR).
#' @param pwm_version (integer) chromVARmotifs PWM version. Used only for
#'   `motif_set = "cisbp"`. Default `2L`.
#' @param bsgenome (BSgenome or NULL) Reference genome for sequence
#'   extraction. When `NULL` (default), resolved from `proj$genome$sequence`
#'   (set via `set_genome_sequence()`).
#' @param overwrite (logical) Overwrite existing annotation with the same
#'   name. Default `FALSE`.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @param ... Currently unused.
#'
#' @return The modified `MarchRProject` with the motif annotation stored at
#'   `proj$peak_annotations[[anno_name]]`. Match matrix rows carry
#'   coordinate-key rownames (`<chr>_<start>_<end>`).
#'
#' @details
#' Wraps `motifmatchr::matchMotifs(..., out = "positions")` to produce
#' per-motif `GRangesList` of hits, then builds a sparse `Matrix::dgCMatrix`
#' of size n_peaks x n_motifs. Motifs with zero peak overlaps are dropped
#' (matches ArchR's behavior).
#'
#' The stored annotation also carries `pwms`, the motif profiles filtered to
#' the motifs that survive that overlap check, in the same order as
#' `positions` and the columns of `matches`. Profiles keep whichever scale
#' their source uses: `motif_set = "JASPAR2020"` yields counts (`PFMatrix`),
#' while `"cisbp"`, `"encode"`, and `"homer"` yield log2 odds (`PWMatrix`).
#' Because scanning runs against the peak set, stored positions only ever fall
#' inside called peaks.
#'
#' Equivalent to ArchR's `addMotifAnnotations()` (AnnotationPeaks.R:355), whose
#' `peakAnnotation[[annoName]]$motifs` corresponds to `pwms` here.
#'
#' @seealso `add_peak_annotations()` for region-based annotations,
#'   `get_matches()`, `get_positions()`, and `get_motifs()` for accessors,
#'   `plot_motif_logo()` to render a stored profile.
#'
#' @name add_motif_annotations
NULL

#' @export
#' @noRd
add_motif_annotations <- function(proj, ...) {
  UseMethod("add_motif_annotations")
}

#' @rdname add_motif_annotations
#' @export
add_motif_annotations.MarchRProject <- function(
  proj,
  motif_set    = c("cisbp", "encode", "homer", "JASPAR2020"),
  motif_pwms   = NULL,
  anno_name    = "Motif",
  species      = NULL,
  collection   = "CORE",
  cutoff       = 5e-05,
  width        = 7L,
  pwm_version  = 2L,
  bsgenome     = NULL,
  overwrite    = FALSE,
  verbose      = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  motif_set <- match.arg(motif_set)
  assert_for(proj, "MarchRProject")
  assert_for(anno_name, "character")
  assertthat::assert_that(length(anno_name) == 1,
                          msg = "`anno_name` must be a single character string.")

  if (is.null(proj$peak_set) || nrow(proj$peak_set) == 0) {
    rlang::abort("Project has no peak set. Run add_reproducible_peak_set() first.")
  }
  if (anno_name %in% names(proj$peak_annotations) && !overwrite) {
    rlang::abort(sprintf(
      "Annotation '%s' already exists. Use overwrite = TRUE to replace.",
      anno_name
    ))
  }
  if (!requireNamespace("motifmatchr", quietly = TRUE)) {
    rlang::abort(
      "motifmatchr is required for add_motif_annotations(). Install: BiocManager::install('motifmatchr')"
    )
  }

  # Resolve BSgenome from arg or proj$genome$sequence; derive species from BSgenome if not given.
  bsgenome <- .resolve_bsgenome(proj, bsgenome)
  if (!methods::is(bsgenome, "BSgenome")) {
    rlang::abort("`bsgenome` must be a BSgenome object.")
  }
  if (is.null(species)) {
    species <- BSgenome::organism(bsgenome)
  }

  # Determine pwm_source label.
  pwm_source <- if (!is.null(motif_pwms)) "user"
                else if (motif_set == "JASPAR2020") sprintf("JASPAR2020_%s", collection)
                else if (motif_set == "cisbp") sprintf("cisbp_v%d", pwm_version)
                else motif_set

  if (verbose) {
    run <- .log_start("Motif annotation", sprintf(
      "'%s', %s, %s (p.cutoff %s, w %s)", anno_name, .log_plural(nrow(proj$peak_set), "peak"),
      pwm_source, format(cutoff), format(width)
    ))
  }

  # Resolve PWMatrixList. Three paths:
  #   - motif_pwms non-NULL: pass user-supplied PWMatrixList through.
  #   - motif_set == "JASPAR2020": load via TFBSTools::getMatrixSet.
  #   - motif_set in {"cisbp","encode","homer"}: load chromVARmotifs data file.
  t0 <- steady_clock_seconds_rcpp()
  if (!is.null(motif_pwms)) {
    raw_pwms <- motif_pwms
  } else if (identical(motif_set, "JASPAR2020")) {
    if (!requireNamespace("TFBSTools", quietly = TRUE) ||
        !requireNamespace("JASPAR2020", quietly = TRUE)) {
      rlang::abort(
        "TFBSTools and JASPAR2020 are required for motif_set = 'JASPAR2020'. Install: BiocManager::install(c('TFBSTools', 'JASPAR2020'))"
      )
    }
    taxid <- switch(
      species,
      "Homo sapiens" = 9606L,
      "Mus musculus" = 10090L,
      rlang::abort(sprintf(
        "Species '%s' not supported for JASPAR2020. Supported: 'Homo sapiens', 'Mus musculus'.",
        species
      ))
    )
    raw_pwms <- TFBSTools::getMatrixSet(
      JASPAR2020::JASPAR2020,
      opts = list(species = taxid, collection = collection)
    )
  } else {
    if (!motif_set %in% c("cisbp", "encode", "homer")) {
      rlang::abort(sprintf(
        "Unknown motif_set: '%s'. Supported: 'cisbp', 'encode', 'homer', 'JASPAR2020'.",
        motif_set
      ))
    }
    if (!requireNamespace("chromVARmotifs", quietly = TRUE)) {
      rlang::abort(
        "chromVARmotifs is required for motif_set in {'cisbp','encode','homer'}. Install: remotes::install_github('GreenleafLab/chromVARmotifs')"
      )
    }
    data_name <- switch(
      motif_set,
      cisbp = sprintf(
        "%s_pwms_v%d",
        switch(
          species,
          "Homo sapiens" = "human",
          "Mus musculus" = "mouse",
          rlang::abort(sprintf(
            "Species '%s' not supported by chromVARmotifs. Supported: 'Homo sapiens', 'Mus musculus'.",
            species
          ))
        ),
        pwm_version
      ),
      encode = "encode_pwms",
      homer  = "homer_pwms"
    )
    e <- new.env()
    utils::data(list = data_name, package = "chromVARmotifs", envir = e)
    if (is.null(e[[data_name]])) {
      rlang::abort(sprintf(
        "PWM dataset '%s' not found in chromVARmotifs. Check `pwm_version` (1 or 2) and `species`.",
        data_name
      ))
    }
    raw_pwms <- e[[data_name]]
  }
  pwms <- .summarize_chromvar_motifs(raw_pwms)
  if (verbose) .log_step(sprintf("Loaded %s", .log_plural(length(pwms), "motif")), since = t0)

  # Run motifmatchr to get positions.
  t0 <- steady_clock_seconds_rcpp()
  peak_gr <- .peak_set_to_granges(proj$peak_set)
  motif_positions <- motifmatchr::matchMotifs(
    pwms     = pwms,
    subject  = peak_gr,
    genome   = bsgenome,
    out      = "positions",
    p.cutoff = cutoff,
    w        = width
  )

  # Drop motifs with zero hits.
  hit_counts      <- lengths(motif_positions)
  if (verbose) {
    .log_step(sprintf(
      "Scanned %s, found %s", .log_plural(length(pwms), "motif"),
      .log_plural(sum(hit_counts), "motif site")
    ), since = t0)
  }
  motif_positions <- motif_positions[hit_counts > 0]
  if (length(motif_positions) == 0) {
    rlang::abort("No motif hits found in any peak. Lower `cutoff` or check inputs.")
  }

  # Build peak x motif binary match matrix.
  unlisted   <- unlist(motif_positions)
  hits       <- GenomicRanges::findOverlaps(peak_gr, unlisted, ignore.strand = TRUE)
  parent_idx <- rep(seq_along(motif_positions), lengths(motif_positions))

  m <- Matrix::sparseMatrix(
    i    = S4Vectors::queryHits(hits),
    j    = parent_idx[S4Vectors::subjectHits(hits)],
    x    = 1.0,
    dims = c(length(peak_gr), length(motif_positions))
  )
  
  m@x <- rep.int(1, length(m@x))
  rownames(m) <- .peak_set_keys(proj$peak_set)
  colnames(m) <- names(motif_positions)

  # Drop motifs that have positions but no peak overlaps after the join
  keep <- Matrix::colSums(m) > 0
  m    <- m[, keep, drop = FALSE]
  motif_positions <- motif_positions[keep]
  # Name-indexed (not %in%-filtered) so motif_summary rows align with motif_positions order.
  pwms_kept <- pwms[names(motif_positions)]
  if (verbose && length(pwms_kept) < length(pwms)) {
    n_dropped <- length(pwms) - length(pwms_kept)
    .log_step(sprintf("Dropped %s with no peak hits", .log_plural(n_dropped, "motif")))
  }

  # Build motif_summary tibble.
  motif_summary <- tibble::tibble(
    name      = names(motif_positions),
    source_id = vapply(pwms_kept, function(p) p@ID, character(1)),
    length    = vapply(pwms_kept, function(p) ncol(p@profileMatrix), integer(1))
  )

  proj$peak_annotations[[anno_name]] <- list(
    name          = anno_name,
    type          = "motif",
    matches       = m,
    positions     = motif_positions,
    motif_summary = motif_summary,
    pwms          = pwms_kept,
    pwm_source    = pwm_source
  )

  if (verbose) {
    n_matches <- Matrix::nnzero(m)
    .log_finish(run, sprintf(
      "added peak annotation '%s' (%s, %s %s)", anno_name, .log_plural(ncol(m), "motif"),
      .log_count(n_matches), if (n_matches == 1) "match" else "matches"
    ))
  }
  proj
}

########################################################################
# Peak annotation accessors
########################################################################

#' Retrieve a stored peak annotation
#'
#' @param proj (MarchRProject) Project with stored annotations.
#' @param name (character) Annotation name.
#' @param ... Currently unused.
#' @return A list with elements `name`, `type`, `matches`, `positions`, and
#'   (for `type = "motif"`) `motif_summary` and `pwm_source`.
#'
#' @name get_peak_annotation
NULL

#' @export
#' @noRd
get_peak_annotation <- function(proj, name, ...) {
  UseMethod("get_peak_annotation")
}

#' @rdname get_peak_annotation
#' @export
get_peak_annotation.MarchRProject <- function(proj, name, ...) {
  assert_for(proj, "MarchRProject")
  assert_for(name, "character")
  assertthat::assert_that(length(name) == 1, msg = "`name` must be a single character string.")
  if (!name %in% names(proj$peak_annotations)) {
    rlang::abort(sprintf(
      "Annotation '%s' not found. Available: %s",
      name,
      ifelse(length(proj$peak_annotations) == 0, "(none)",
             paste(names(proj$peak_annotations), collapse = ", "))
    ))
  }
  proj$peak_annotations[[name]]
}

#' Retrieve the peak x annotation match matrix
#'
#' @param proj (MarchRProject)
#' @param name (character) Annotation name.
#' @param ... Currently unused.
#' @return `Matrix::dgCMatrix` of dimensions n_peaks x n_annotations.
#' @name get_matches
NULL

#' @export
#' @noRd
get_matches <- function(proj, name, ...) {
  UseMethod("get_matches")
}

#' @rdname get_matches
#' @export
get_matches.MarchRProject <- function(proj, name, ...) {
  get_peak_annotation(proj, name)$matches
}

#' Retrieve per-annotation positions
#'
#' @param proj (MarchRProject)
#' @param name (character) Annotation name.
#' @param anno (character or NULL) Optional partial / case-insensitive match
#'   pattern. If NULL (default), returns the full GRangesList. If set, returns
#'   a subset GRangesList containing all entries whose names match `anno` via
#'   `grep(anno, names(pos), ignore.case = TRUE)`. Matches ArchR's
#'   `getPositions(annoName = ...)` behavior.
#' @param ... Currently unused.
#' @return `GRangesList` in both cases. When `anno` is set, the list is
#'   subset to matching entries (use `[[1]]` to unwrap a single match).
#' @name get_positions
NULL

#' @export
#' @noRd
get_positions <- function(proj, name, anno = NULL, ...) {
  UseMethod("get_positions")
}

#' @rdname get_positions
#' @export
get_positions.MarchRProject <- function(proj, name, anno = NULL, ...) {
  pos <- get_peak_annotation(proj, name)$positions
  if (is.null(anno)) {
    return(pos)
  }
  idx <- grep(anno, names(pos), ignore.case = TRUE)
  if (length(idx) == 0L) {
    rlang::abort(sprintf(
      "Annotation entry '%s' not found within '%s'. Available: %s",
      anno, name, paste(names(pos), collapse = ", ")
    ))
  }
  pos[idx]
}

#' Retrieve per-annotation motif profiles
#'
#' @param proj (MarchRProject)
#' @param name (character) Annotation name.
#' @param anno (character or NULL) Optional partial / case-insensitive match
#'   pattern, applied exactly as in `get_positions()`. If NULL (default),
#'   returns every stored profile.
#' @param ... Currently unused.
#' @return A `PWMatrixList`, `PFMatrixList`, or plain list of profile matrices,
#'   in the same order as `get_positions()` and the columns of `get_matches()`.
#' @details Corresponds to ArchR's `peakAnnotation[[name]]$motifs`.
#' @name get_motifs
NULL

#' @export
#' @noRd
get_motifs <- function(proj, name, anno = NULL, ...) {
  UseMethod("get_motifs")
}

#' @rdname get_motifs
#' @export
get_motifs.MarchRProject <- function(proj, name, anno = NULL, ...) {
  pwms <- get_peak_annotation(proj, name)$pwms
  if (is.null(pwms)) {
    rlang::abort(c(
      sprintf("Peak annotation '%s' does not carry motif profiles.", name),
      i = "Re-run add_motif_annotations() to store them."
    ))
  }
  if (is.null(anno)) {
    return(pwms)
  }
  idx <- grep(anno, names(pwms), ignore.case = TRUE)
  if (length(idx) == 0L) {
    rlang::abort(sprintf(
      "Annotation entry '%s' not found within '%s'. Available: %s",
      anno, name, paste(names(pwms), collapse = ", ")
    ))
  }
  pwms[idx]
}

#' Resolve a peak annotation name that carries motif profiles
#'
#' @param proj (MarchRProject) Project with stored annotations.
#' @param name (character) Annotation name, or `character(0)` to auto-select.
#' @return (character) A single annotation name.
#' @keywords internal
#' @noRd
select_motif_annotation_name <- function(proj, name = character(0)) {
  assert_for(proj, "MarchRProject")
  assert_is_character(name)

  if (length(name) > 0) {
    assert_len(name, 1)
    if (!name %in% names(proj$peak_annotations)) {
      rlang::abort(sprintf(
        "Peak annotation '%s' not found. Available: %s",
        name, paste(names(proj$peak_annotations), collapse = ", ")
      ))
    }
    return(name)
  }

  candidates <- names(proj$peak_annotations)[
    vapply(proj$peak_annotations, function(a) !is.null(a$pwms), logical(1))
  ]
  if (length(candidates) == 0L) {
    rlang::abort(c(
      "No peak annotation carries motif profiles.",
      i = "Run add_motif_annotations() to create one."
    ))
  }
  if (length(candidates) > 1L) {
    rlang::abort(sprintf(
      "Multiple annotations carry motif profiles; specify `name`. Available: %s",
      paste(candidates, collapse = ", ")
    ))
  }
  candidates
}
