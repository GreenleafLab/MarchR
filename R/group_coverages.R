########################################################################
# add_group_coverages() method definition
########################################################################

#' Create pseudobulk replicate groups for coverage-based analyses
#'
#' Partitions cells into pseudobulk replicate groups suitable for downstream
#' peak calling (\code{add_reproducible_peak_set}), differential testing, and
#' coverage track visualization. For each cell group (e.g., cluster), cells
#' are assigned to replicates that balance sample-of-origin labels and cell
#' counts.
#'
#' @param proj (named character vector or MarchRProject) Input to create
#'   pseudobulk replicates from. For character vectors, this is a named vector
#'   of group assignments (names = cell names, values = group labels).
#' @param group_by (character or named character vector) Either a metadata
#'   column name (e.g., \code{"clusters"}) or a named character vector of
#'   custom group labels (names = cell names, values = group labels). When a
#'   column name is given, each unique value becomes a group. When a named
#'   vector is given, groups are stored under \code{"custom_groups"}.
#'   Default is \code{"clusters"} (matching \code{add_clusters()} default).
#'   Not used for the default method.
#' @param min_cells (integer) Minimum number of cells per replicate. Groups
#'   with fewer than \code{min_cells * min_replicates} cells use overlap-
#'   minimizing sampling. Default is 40 (matching ArchR).
#' @param max_cells (integer) Maximum number of cells per replicate. Replicates
#'   exceeding this are randomly downsampled. Default is 500 (matching ArchR).
#' @param min_replicates (integer) Minimum number of pseudobulk replicates per
#'   group. Default is 2 (matching ArchR).
#' @param max_replicates (integer) Maximum number of replicates per group.
#'   Default is 5 (matching ArchR).
#' @param sample_ratio (numeric) Fraction of cells to sample when the group
#'   has fewer than \code{min_cells * min_replicates} cells. Default is 0.8
#'   (matching ArchR).
#' @param sample_labels (character or named vector) NULL or metadata column
#'   name or named character vector (names = cell names) of sample-of-origin
#'   labels. NULL on the project method uses dataset membership; NULL on the
#'   default method disables label-aware assignment. Default NULL.
#' @param seed (integer) Random seed for reproducibility. Default is 1.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#'
#' @return
#' \itemize{
#'   \item \strong{default method}: A named list (one entry per group) where
#'     each entry is a list of character vectors (one per replicate) containing
#'     cell names.
#'   \item \strong{MarchRProject method}: The modified MarchRProject with
#'     group coverages stored in \code{proj$group_coverages[[group_by]]}.
#' }
#'
#' @details
#' **Algorithm** (matching ArchR's \code{addGroupCoverages()}):
#'
#' For each cell group, cells are assigned to replicates using one of three
#' strategies based on available cell count:
#'
#' \enumerate{
#'   \item **Abundant cells** (\code{n >= min_cells * min_replicates} and
#'     labels available): Cells are split by sample label. Samples with
#'     >= \code{min_cells} cells become individual replicates. Leftover cells
#'     form the missing replicates, topped up to \code{min_cells} from passing
#'     samples if short (as ArchR).
#'   \item **Moderate cells** (\code{n >= min_cells / sample_ratio}):
#'     Overlap-minimizing random sampling creates \code{min_replicates}
#'     replicates of \code{min_cells} cells each.
#'   \item **Few cells** (\code{n < min_cells / sample_ratio}):
#'     Same as moderate but with replacement to reach \code{min_cells} per
#'     replicate.
#' }
#'
#' After assignment, each replicate is capped at \code{max_cells} and the
#' total number of replicates is capped at \code{max_replicates}.
#'
#' **ArchR correspondence**: This function implements the cell assignment
#' logic of ArchR's \code{addGroupCoverages()}. Coverage computation is
#' handled lazily via \code{BPCells::merge_cells()}.
#'
#' @seealso
#' \code{\link{get_group_coverages}} for retrieving stored groups
#' \code{BPCells::merge_cells} for creating pseudobulk fragment objects
#' \code{\link{get_marker_features}} for differential testing
#'
#' @name add_group_coverages
NULL

#' @export
#' @noRd
add_group_coverages <- function(proj, ...) {
  UseMethod("add_group_coverages")
}

#' @describeIn add_group_coverages Create pseudobulk replicates from a named
#'   group vector. Returns the bare list of replicate assignments.
#'
#' @param proj (named character vector) Group assignments where names are cell
#'   names and values are group labels.
#' @export
add_group_coverages.default <- function(
  proj,
  sample_labels = NULL,
  min_cells = 40L,
  max_cells = 500L,
  min_replicates = 2L,
  max_replicates = 5L,
  sample_ratio = 0.8,
  seed = 1L,
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assertthat::assert_that(
    !is.null(names(proj)),
    msg = "Input must be a named vector (names = cell names, values = group labels)."
  )

  groups <- proj
  all_cells <- names(groups)

  labels <- NULL
  if (!is.null(sample_labels)) {
    assertthat::assert_that(
      !is.null(names(sample_labels)),
      msg = "sample_labels must be a named vector (names = cell names)."
    )
    labels <- sample_labels[all_cells]
  }

  if (verbose) {
    run <- .log_start("Group coverages", sprintf(
      "%s in %s", .log_plural(length(all_cells), "cell"), .log_plural(length(unique(groups)), "group")
    ))
  }

  cell_groups <- .build_group_coverages(
    groups = groups,
    all_cells = all_cells,
    labels = labels,
    min_cells = min_cells,
    max_cells = max_cells,
    min_replicates = min_replicates,
    max_replicates = max_replicates,
    sample_ratio = sample_ratio,
    seed = seed,
    verbose = verbose
  )

  if (verbose) {
    .log_finish(run, sprintf(
      "%s, %s", .log_plural(length(cell_groups), "group"),
      .log_plural(sum(lengths(cell_groups)), "replicate")
    ))
  }
  cell_groups
}

#' @describeIn add_group_coverages Create pseudobulk replicates for a
#'   MarchRProject and store in \code{proj$group_coverages[[group_by]]}.
#' @param dataset_names (character) Names of datasets to include. Defaults to
#'   all datasets.
#' @export
add_group_coverages.MarchRProject <- function(
  proj,
  group_by = "clusters",
  sample_labels = NULL,
  dataset_names = character(0),
  min_cells = 40L,
  max_cells = 500L,
  min_replicates = 2L,
  max_replicates = 5L,
  sample_ratio = 0.8,
  seed = 1L,
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(proj, "MarchRProject")
  assert_is_character(dataset_names)
  dataset_names <- select_dataset_names(proj, dataset_names)

  # group_by can be either:
  #   1. A column name (character length 1) to pull from cell metadata
  #   2. A named vector of group labels (names = cell names)
  if (is.character(group_by) && length(group_by) == 1 && is.null(names(group_by))) {
    # Column name - extract from metadata
    group_by_name <- group_by
    extra_cells <- character(0)
    all_cell_names <- unlist(
      lapply(dataset_names, function(ds) cell_names(proj$datasets[[ds]])),
      use.names = FALSE
    )

    # Validate that the grouping column exists in cell metadata
    tryCatch(
      groups <- extract_metadata_column(proj, group_by),
      error = function(e) {
        rlang::abort(sprintf(
          paste0(
            "Column '%s' not found in cell metadata. ",
            "Run add_clusters() first, or pass a named vector of group labels."
          ),
          group_by
        ))
      }
    )

    # Every cell must have a group assignment. No gaps allowed
    missing <- setdiff(all_cell_names, names(groups))
    if (length(missing) > 0) {
      rlang::abort(sprintf(
        "%d cells have no group assignment in column '%s'. All cells must have a group label.",
        length(missing), group_by
      ))
    }
  } else {
    # Named vector of group labels
    assertthat::assert_that(
      !is.null(names(group_by)),
      msg = "group_by must be a metadata column name or a named vector (names = cell names, values = group labels)."
    )
    groups <- group_by
    group_by_name <- "custom_groups"

    # Cross-check the user-provided group labels against the project's actual cells
    all_cell_names <- unlist(
      lapply(dataset_names, function(ds) cell_names(proj$datasets[[ds]])),
      use.names = FALSE
    )
    missing_cells <- setdiff(all_cell_names, names(groups))
    extra_cells <- setdiff(names(groups), all_cell_names)
    if (length(missing_cells) > 0) {
      rlang::abort(sprintf(
        "%d project cells missing from group_by vector. All project cells must have a group label.",
        length(missing_cells)
      ))
    }
    groups <- groups[intersect(names(groups), all_cell_names)]
  }

  # Drop cells with missing group assignments
  na_idx <- is.na(groups)
  groups <- groups[!na_idx]

  # Resolve sample-of-origin labels for replicate-aware assignment
  labels <- .resolve_sample_labels(proj, sample_labels, dataset_names)

  all_cells <- names(groups)

  if (verbose) {
    run <- .log_start("Group coverages", sprintf(
      "%s in %s by '%s', %s", .log_plural(length(all_cells), "cell"),
      .log_plural(length(unique(groups)), "group"), group_by_name,
      .log_plural(length(setdiff(labels[all_cells], NA)), "sample")
    ))
    if (any(na_idx)) {
      .log_step(sprintf("Dropped %s with NA group labels", .log_plural(sum(na_idx), "cell")))
    }
    if (length(extra_cells) > 0) {
      .log_step(sprintf(
        "Ignored %s not in the project", .log_plural(length(extra_cells), "group_by cell")
      ))
    }
  }

  cell_groups <- .build_group_coverages(
    groups = groups,
    all_cells = all_cells,
    labels = labels,
    min_cells = min_cells,
    max_cells = max_cells,
    min_replicates = min_replicates,
    max_replicates = max_replicates,
    sample_ratio = sample_ratio,
    seed = seed,
    verbose = verbose
  )

  # Attach the replicate assignments to the project for downstream peak calling
  proj$group_coverages[[group_by_name]] <- cell_groups

  if (verbose) {
    .log_finish(run, sprintf(
      "added group coverages '%s' (%s, %s)", group_by_name, .log_plural(length(cell_groups), "group"),
      .log_plural(sum(lengths(cell_groups)), "replicate")
    ))
  }
  return(proj)
}


########################################################################
# get_group_coverages()
########################################################################

#' Retrieve stored pseudobulk replicate groups
#'
#' @param proj (MarchRProject or MarchRDataset) Object with stored group
#'   coverages.
#' @param group_by (character) Name of the grouping variable used when
#'   \code{add_group_coverages()} was called. If not specified and only one
#'   grouping exists, it is auto-selected.
#'
#' @return A named list (one entry per group) of lists of character vectors
#'   (cell names per replicate), or \code{NULL} if not found.
#'
#' @export
get_group_coverages <- function(proj, group_by = character(0)) {
  if (is.null(proj$group_coverages) || length(proj$group_coverages) == 0) {
    message("No group coverages found. Run add_group_coverages() first.")
    return(NULL)
  }

  if (length(group_by) == 0) {
    if (length(proj$group_coverages) == 1) {
      return(proj$group_coverages[[1]])
    } else {
      rlang::abort(sprintf(
        "Multiple group coverages found: %s. Specify group_by explicitly.",
        paste(names(proj$group_coverages), collapse = ", ")
      ))
    }
  }

  assert_is_character(group_by)
  assert_len(group_by, 1)

  if (!group_by %in% names(proj$group_coverages)) {
    rlang::abort(sprintf(
      "Group coverage '%s' not found. Available: %s",
      group_by,
      paste(names(proj$group_coverages), collapse = ", ")
    ))
  }

  proj$group_coverages[[group_by]]
}


########################################################################
# Internal helpers
########################################################################

#' Resolve sample-of-origin labels for the project method
#'
#' NULL  -> dataset membership (cell -> dataset_name).
#' length-1 character -> metadata column name lookup.
#' named character vector -> used directly.
#'
#' @keywords internal
#' @noRd
.resolve_sample_labels <- function(proj, sample_labels, dataset_names) {
  if (is.null(sample_labels)) {
    cells_list <- cell_names(proj)[dataset_names]
    return(do.call(c, lapply(names(cells_list), function(ds) {
      setNames(rep(ds, length(cells_list[[ds]])), cells_list[[ds]])
    })))
  }
  if (is.character(sample_labels) && length(sample_labels) == 1 && is.null(names(sample_labels))) {
    return(extract_metadata_column(proj, sample_labels))
  }
  assertthat::assert_that(
    !is.null(names(sample_labels)),
    msg = "sample_labels must be NULL, a metadata column name, or a named vector (names = cell names)."
  )
  sample_labels
}


#' Build group coverages from resolved inputs
#'
#' Shared logic used by all S3 methods. Takes already-resolved group
#' assignments and sample labels.
#'
#' @keywords internal
#' @noRd
.build_group_coverages <- function(
  groups,
  all_cells,
  labels,
  min_cells,
  max_cells,
  min_replicates,
  max_replicates,
  sample_ratio,
  seed,
  verbose
) {
  t0 <- steady_clock_seconds_rcpp()
  unique_groups <- unique(groups)
  set.seed(seed)

  cell_groups <- lapply(purrr::set_names(unique_groups), function(grp) {
    grp_cells <- all_cells[groups == grp]
    n_cells <- length(grp_cells)

    if (n_cells == 0) return(NULL)

    grp_labels <- if (!is.null(labels)) labels[grp_cells] else NULL

    reps <- .assign_pseudobulk_replicates(
      cell_names = grp_cells,
      sample_labels = grp_labels,
      min_cells = min_cells,
      max_cells = max_cells,
      min_replicates = min_replicates,
      max_replicates = max_replicates,
      sample_ratio = sample_ratio
    )

    reps
  })

  # Remove NULL groups (empty)
  cell_groups <- Filter(Negate(is.null), cell_groups)

  if (verbose && length(cell_groups) > 0) {
    sizes <- lengths(unlist(cell_groups, recursive = FALSE, use.names = FALSE))
    rng <- unique(range(sizes))
    span <- .log_plural(rng[length(rng)], "cell")
    if (length(rng) == 2) span <- paste0(.log_count(rng[1]), "-", span)
    .log_step(sprintf(
      "Split %s into %s (%s each)", .log_plural(length(cell_groups), "group"),
      .log_plural(length(sizes), "replicate"), span
    ), since = t0)
  }
  cell_groups
}


#' Assign cells to pseudobulk replicates
#'
#' Core algorithm matching ArchR's \code{.identifyGroupsForPseudoBulk()}.
#' Three strategies based on cell abundance: label-aware splitting,
#' overlap-minimizing sampling, or sampling with replacement.
#'
#' @param cell_names (character) Cell names in this group.
#' @param sample_labels (character or NULL) Sample-of-origin labels per cell.
#' @param min_cells (integer) Min cells per replicate.
#' @param max_cells (integer) Max cells per replicate.
#' @param min_replicates (integer) Min replicates to create.
#' @param max_replicates (integer) Max replicates to create.
#' @param sample_ratio (numeric) Sampling fraction for low-cell groups.
#' @return A list of character vectors (cell names per replicate).
#' @keywords internal
#' @noRd
.assign_pseudobulk_replicates <- function(
  cell_names,
  sample_labels = NULL,
  min_cells = 40L,
  max_cells = 500L,
  min_replicates = 2L,
  max_replicates = 5L,
  sample_ratio = 0.8
) {
  n_cells <- length(cell_names)

  # Strategy 1: Enough cells to split by sample. Each large sample becomes its own replicate
  if (n_cells >= min_cells * min_replicates && !is.null(sample_labels)) {
    reps <- .assign_by_labels(
      cell_names = cell_names,
      sample_labels = sample_labels,
      min_cells = min_cells,
      min_replicates = min_replicates
    )
  } else if (n_cells >= ceiling(min_cells / sample_ratio)) {
    # Strategy 2: Not enough to split by sample, but enough for non-overlapping random sampling
    reps <- .least_overlap_cells(
      cell_names = cell_names,
      n = min_replicates,
      n_sample = min_cells,
      replace = FALSE
    )
  } else {
    # Strategy 3: Very few cells. Must sample with replacement to reach min_cells per replicate
    reps <- .least_overlap_cells(
      cell_names = cell_names,
      n = min_replicates,
      n_sample = min_cells,
      replace = TRUE
    )
  }

  # Downsample oversized replicates to keep pseudobulk coverage balanced
  reps <- lapply(reps, function(r) {
    if (length(r) > max_cells) {
      sample(r, max_cells)
    } else {
      r
    }
  })

  # Keep the most informative replicates (most unique cells) and discard extras
  n_unique <- vapply(reps, function(r) length(unique(r)), integer(1))
  reps <- reps[order(n_unique, decreasing = TRUE)]
  if (length(reps) > max_replicates) {
    reps <- reps[seq_len(max_replicates)]
  }

  # Label replicates Rep1, Rep2, ... for downstream reference
  names(reps) <- paste0("Rep", seq_along(reps))

  reps
}


#' Assign replicates using sample-of-origin labels
#'
#' Matches ArchR's label-aware strategy: samples with >= min_cells become
#' individual replicates, remaining cells are merged or redistributed.
#'
#' @keywords internal
#' @noRd
.assign_by_labels <- function(
  cell_names,
  sample_labels,
  min_cells,
  min_replicates
) {
  # Partition cells by their sample of origin to respect biological replicates
  cells_by_sample <- split(cell_names, sample_labels)

  # Large samples naturally form individual replicates
  passing <- vapply(cells_by_sample, length, integer(1)) >= min_cells
  pass_reps <- cells_by_sample[passing]
  remaining_cells <- unlist(cells_by_sample[!passing], use.names = FALSE)
  n_missing <- min_replicates - length(pass_reps)

  if (length(pass_reps) >= min_replicates) {
    # If enough large samples exist, pool leftover cells into one extra replicate
    reps <- unname(pass_reps)
    if (length(remaining_cells) >= min_cells) {
      reps <- c(reps, list(remaining_cells))
    }
  } else if (length(remaining_cells) %/% min_cells >= n_missing) {
    # Leftovers fill the missing replicates
    shuffled <- sample(remaining_cells)
    extra <- split(shuffled, ceiling(seq_along(shuffled) / ceiling(length(shuffled) / n_missing)))
    reps <- c(unname(pass_reps), unname(extra))
  } else if (length(pass_reps) > 0) {
    # Top leftovers up to min_cells from passing samples (ArchR)
    n_needed <- min_cells * n_missing - length(remaining_cells)
    from_pass <- sample(unlist(pass_reps, use.names = FALSE), n_needed)
    reps <- lapply(unname(pass_reps), function(x) x[!x %in% from_pass])
    reps <- c(reps, list(c(remaining_cells, from_pass)))
  } else {
    # Fall back to random even partitioning when sample structure doesn't yield enough replicates
    all_cells <- c(unlist(pass_reps, use.names = FALSE), remaining_cells)
    shuffled <- sample(all_cells)
    reps <- split(shuffled, ceiling(seq_along(shuffled) / max(ceiling(length(shuffled) / min_replicates), 1)))
    reps <- unname(reps)
  }

  reps
}


#' Create replicates with minimal overlap via random sampling
#'
#' Matches ArchR's \code{.leastOverlapCells()}: runs 100 random iterations,
#' selects the assignment that maximizes Euclidean distance between replicate
#' columns (minimizes cell overlap across replicates).
#'
#' @param cell_names (character) Cell names.
#' @param n (integer) Number of replicates.
#' @param n_sample (integer) Cells per replicate.
#' @param replace (logical) Whether to sample with replacement.
#' @param n_iter (integer) Number of random iterations. Default 100.
#' @return List of character vectors.
#' @keywords internal
#' @noRd
.least_overlap_cells <- function(
  cell_names,
  n,
  n_sample,
  replace = FALSE,
  n_iter = 100L
) {
  n_cells <- length(cell_names)
  best_dist <- -Inf
  best_mat <- NULL

  for (iter in seq_len(n_iter)) {
    # Binary assignment matrix: rows = cells, cols = replicates
    assignment <- matrix(0L, nrow = n_cells, ncol = n)
    for (j in seq_len(n)) {
      idx <- sample(n_cells, n_sample, replace = replace)
      assignment[idx, j] <- 1L
    }

    # Euclidean distance between columns measures overlap. Maximize to minimize shared cells
    d <- sum(stats::dist(t(assignment))^2)
    if (d > best_dist) {
      best_dist <- d
      best_mat <- assignment
    }
  }

  # Extract cell names for each replicate from the best (least-overlapping) assignment
  reps <- lapply(seq_len(n), function(j) {
    cell_names[which(best_mat[, j] == 1L)]
  })

  reps
}
