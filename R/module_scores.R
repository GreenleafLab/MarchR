########################################################################
# add_module_score() method definition
########################################################################

#' Add module scores to a MarchR object
#'
#' Compute per-cell module scores for user-defined gene sets by comparing
#' mean foreground gene signal to a background of expression-matched control
#' genes. This is the MarchR equivalent of ArchR's \code{addModuleScore()}.
#'
#' @param proj (MarchRProject or MarchRDataset) Object to compute module
#'   scores on.
#' @param ... Additional arguments passed to methods.
#'
#' @details
#' \strong{Algorithm:}
#' \enumerate{
#'   \item Compute the mean signal of each feature (row) across all cells using
#'         \code{BPCells::matrix_stats()} to remain disk-backed.
#'   \item Rank features by mean signal and divide into \code{n_bins}
#'         equal-frequency quantile bins.
#'   \item For each module, identify the bin of each foreground gene and sample
#'         \code{n_background} control genes from the same bin.
#'   \item For each cell, score = \code{mean(foreground genes)} -
#'         \code{mean(background genes)}.
#'   \item Store scores as cell metadata columns named
#'         \code{{name}.{module_name}}.
#' }
#'
#' \strong{ArchR correspondence:}
#' This function corresponds to ArchR's \code{addModuleScore()}.
#' \itemize{
#'   \item ArchR parameter \code{useMatrix} maps to MarchR \code{assay_name}.
#'   \item ArchR parameter \code{nBin} maps to MarchR \code{n_bins}.
#'   \item ArchR parameter \code{nBgd} maps to MarchR \code{n_background}.
#'   \item MarchR accepts any matrix assay (GeneScoreMatrix, RNA, etc.),
#'         while ArchR restricts to GeneScoreMatrix and TileMatrix.
#' }
#'
#' @seealso \code{\link{get_marker_features}} for differential marker analysis,
#'   \code{\link{add_gene_score_matrix}} for gene activity scoring.
#' @name add_module_score
NULL

#' @export
#' @noRd
add_module_score <- function(proj, ...) {
  UseMethod("add_module_score")
}

#' @describeIn add_module_score Compute module scores for a MarchRDataset
#'
#' @param proj (MarchRDataset) Dataset containing the assay matrix.
#' @param features (named list of character vectors) Each element is a gene
#'   set (character vector of feature/gene names). Names become column suffixes
#'   in cell metadata. If unnamed, modules are numbered sequentially.
#' @param assay_name (character) Name of the matrix assay to score against
#'   (e.g. \code{"GeneScoreMatrix"}, \code{"RNA"}). Auto-selected if only one
#'   assay exists.
#' @param name (character) Prefix for output cell metadata columns. Columns
#'   are named \code{{name}.{module_name}}. Default is \code{"Module"}.
#' @param n_bins (integer) Number of quantile bins for grouping features by
#'   mean expression. Default is 25 (matching ArchR).
#' @param n_background (integer) Number of background genes to sample per
#'   foreground gene from the matching expression bin. Default is 100
#'   (matching ArchR).
#' @param seed (integer) Random seed for background gene sampling.
#' @param overwrite (logical) If \code{TRUE}, overwrite existing cell metadata
#'   columns with the same name. Default is \code{FALSE}.
#' @param threads (integer) Threads for the `matrix_stats()` pass. Default `1L`; not read from
#'   `set_threads()`.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#'
#' @return The modified MarchRDataset with module score columns added to cell
#'   metadata.
#' @export
add_module_score.MarchRDataset <- function(
  proj,
  features,
  assay_name = character(0),
  name = "Module",
  n_bins = 25L,
  n_background = 100L,
  seed = 1L,
  overwrite = FALSE,
  threads = 1L,
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(proj, "MarchRDataset")
  assertthat::assert_that(
    is.list(features),
    msg = "`features` must be a non-empty list of character vectors."
  )
  assertthat::assert_that(
    length(features) > 0,
    msg = "`features` must be a non-empty list of character vectors."
  )
  assertthat::assert_that(
    all(vapply(features, is.character, logical(1))),
    msg = "Each element of `features` must be a character vector of gene names."
  )

  assay_name <- select_assay_name(proj, assay_name)
  mat <- proj[[assay_name]]

  # Name modules sequentially if unnamed
  if (is.null(names(features))) {
    names(features) <- seq_along(features)
  }

  all_feature_names <- rownames(mat)
  assertthat::assert_that(
    !is.null(all_feature_names),
    msg = "Matrix must have rownames (feature names)."
  )

  # Validate that at least some features match
  for (mod_name in names(features)) {
    matched <- features[[mod_name]] %in% all_feature_names
    if (!any(matched)) {
      rlang::abort(sprintf(
        "No features in module '%s' found in assay '%s'. Check feature names.",
        mod_name, assay_name
      ))
    }
    if (!all(matched)) {
      missing <- features[[mod_name]][!matched]
      if (verbose) {
        log_progress(sprintf(
          "Module '%s': %d of %d features not found in assay, skipping: %s",
          mod_name, length(missing), length(features[[mod_name]]),
          paste(head(missing, 5), collapse = ", ")
        ))
      }
      features[[mod_name]] <- features[[mod_name]][matched]
    }
  }

  # Compute per-feature mean signal (disk-backed via BPCells)
  if (verbose) log_progress("Computing per-feature mean signal")
  feature_means <- matrix_stats(
    mat, row_stats = "mean", threads = threads
  )$row_stats["mean", ]

  # Exclude zero-signal features from binning (matches ArchR behavior)
  nonzero_mask <- feature_means > 0
  if (verbose && any(!nonzero_mask)) {
    log_progress(sprintf(
      "Excluding %d zero-signal features from expression bins",
      sum(!nonzero_mask)
    ))
  }

  # Bin only non-zero features by mean signal into n_bins quantile groups
  bin_assignments <- rep(NA_integer_, length(feature_means))
  bin_assignments[nonzero_mask] <- .assign_feature_bins(
    feature_means[nonzero_mask], n_bins
  )

  # Build a lookup: bin -> vector of feature indices (zero-signal excluded)
  nonzero_indices <- which(nonzero_mask)
  bin_to_features <- split(
    nonzero_indices, bin_assignments[nonzero_indices]
  )

  # Strict bin size validation: error if n_background exceeds smallest bin
  min_bin_size <- min(vapply(bin_to_features, length, integer(1)))
  if (n_background > min_bin_size) {
    rlang::abort(sprintf(
      paste0(
        "n_background (%d) exceeds smallest expression bin size (%d). ",
        "Reduce n_background or n_bins to ensure sufficient background ",
        "genes per bin."
      ),
      n_background, min_bin_size
    ))
  }

  set.seed(seed)

  # Score each module
  for (mod_name in names(features)) {
    if (verbose) log_progress(sprintf("Scoring module '%s'", mod_name))

    fg_genes <- features[[mod_name]]
    fg_idx <- match(fg_genes, all_feature_names)

    # Sample background genes from matching expression bins
    bg_idx <- .sample_background_genes(
      fg_idx, bin_assignments, bin_to_features, n_background
    )

    # Fallback: if no background genes sampled (e.g. very few features),
    # use all non-foreground features as background
    if (length(bg_idx) == 0) {
      bg_idx <- setdiff(seq_along(all_feature_names), fg_idx)
    }

    # BPCells streams these reductions without materializing feature x cell blocks.
    fg_means <- colMeans(mat[fg_idx, , drop = FALSE])

    # Background subtraction (0 if all features are foreground)
    if (length(bg_idx) > 0) {
      bg_means <- colMeans(mat[bg_idx, , drop = FALSE])
    } else {
      bg_means <- 0
    }

    module_scores <- fg_means - bg_means
    names(module_scores) <- colnames(mat)

    col_name <- paste0(name, ".", mod_name)
    proj <- add_cell_metadata_col(
      proj,
      values = module_scores,
      col_name = col_name,
      overwrite = overwrite
    )
  }

  return(proj)
}

#' @describeIn add_module_score Compute module scores for a MarchRProject
#'
#' @param proj (MarchRProject) Project containing datasets with the assay.
#' @param dataset_names (character) Names of datasets to score. Defaults to
#'   all datasets containing the specified assay.
#'
#' @return The modified MarchRProject with module score columns added to cell
#'   metadata in each scored dataset.
#' @export
add_module_score.MarchRProject <- function(
  proj,
  features,
  assay_name = character(0),
  dataset_names = character(0),
  name = "Module",
  n_bins = 25L,
  n_background = 100L,
  seed = 1L,
  overwrite = FALSE,
  threads = 1L,
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(proj, "MarchRProject")
  assert_is_character(dataset_names)
  dataset_names <- select_dataset_names(proj, dataset_names)

  for (ds in dataset_names) {
    if (verbose) {
      log_progress(sprintf("Computing module scores for dataset '%s'", ds))
    }

    proj$datasets[[ds]] <- add_module_score(
      proj$datasets[[ds]],
      features = features,
      assay_name = assay_name,
      name = name,
      n_bins = n_bins,
      n_background = n_background,
      seed = seed,
      overwrite = overwrite,
      threads = threads,
      verbose = verbose
    )
  }

  return(proj)
}

########################################################################
# Internal helpers
########################################################################

#' Assign features to quantile bins based on mean signal
#'
#' @param feature_means Named numeric vector of per-feature means. Should
#'   contain only non-zero values (zero-signal features are excluded upstream).
#' @param n_bins Integer number of bins.
#' @return Integer vector of bin assignments (same length as feature_means).
#' @noRd
.assign_feature_bins <- function(feature_means, n_bins) {
  n_features <- length(feature_means)
  rank_order <- rank(feature_means, ties.method = "first")
  # ntile-style assignment: ceiling(rank / n * n_bins)
  as.integer(ceiling(rank_order / n_features * n_bins))
}

#' Sample background gene indices from expression-matched bins
#'
#' For each foreground gene, sample n_background genes from the same expression
#' bin. The union of all sampled background genes (deduplicated) is returned.
#'
#' @param fg_idx Integer vector of foreground feature indices.
#' @param bin_assignments Integer vector of bin assignments for all features.
#' @param bin_to_features Named list mapping bin -> feature indices.
#' @param n_background Integer number of background genes per foreground gene.
#' @return Integer vector of unique background feature indices.
#' @noRd
.sample_background_genes <- function(
  fg_idx, bin_assignments, bin_to_features, n_background
) {
  bg_idx <- integer(0)
  for (idx in fg_idx) {
    bin <- bin_assignments[idx]
    # Skip foreground genes with no bin (zero-signal features)
    if (is.na(bin)) next
    bin <- as.character(bin)
    candidates <- bin_to_features[[bin]]
    # Exclude foreground genes from background sampling
    candidates <- setdiff(candidates, fg_idx)
    if (length(candidates) == 0) next
    n_sample <- min(n_background, length(candidates))
    bg_idx <- c(bg_idx, sample(candidates, n_sample))
  }
  unique(bg_idx)
}
