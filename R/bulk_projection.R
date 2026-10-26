########################################################################
# Bulk ATAC projection into a fitted scATAC latent space
########################################################################

# Convert BPCells-style feature keys
# @noRd
.feature_keys_to_granges <- function(keys) {
  assert_has_package(c("GenomicRanges", "IRanges"))
  parsed <- stringr::str_match(keys, "^(.*):([0-9]+)-([0-9]+)$")
  unparsed <- is.na(parsed[, 1])
  if (any(unparsed)) {
    rlang::abort(sprintf(
      paste0(
        "Cannot parse %d of %d reduction feature name(s) as genomic ranges. ",
        "Expected 'chr:start-end', got: %s. ",
        "Bulk projection requires a reduction fit on a TileMatrix or PeakMatrix."
      ),
      sum(unparsed), length(keys), pretty_print_vector(keys[unparsed])
    ))
  }
  GenomicRanges::GRanges(
    seqnames = parsed[, 2],
    ranges = IRanges::IRanges(
      start = as.integer(parsed[, 3]) + 1L,
      end   = as.integer(parsed[, 4])
    )
  )
}

.assert_bulk_se <- function(se_atac) {
  if (!methods::is(se_atac, "RangedSummarizedExperiment")) {
    rlang::abort(paste0(
      "`se_atac` must be a RangedSummarizedExperiment carrying rowRanges. ",
      "Build one with SummarizedExperiment(assays = ..., rowRanges = <GRanges>)."
    ))
  }
}

# Overlap bulk ATAC peaks onto the reduction's feature ranges and return a sparse
# (reduction features x bulk samples) count matrix in reduction feature order.
# @noRd
.match_bulk_features <- function(se_atac, feature_gr, assay_name = "counts",
                                 force = FALSE, verbose) {
  assert_has_package(c("SummarizedExperiment", "GenomicRanges", "S4Vectors"))
  .assert_bulk_se(se_atac)
  available <- SummarizedExperiment::assayNames(se_atac)
  if (!assay_name %in% available) {
    rlang::abort(sprintf(
      "Assay '%s' not found in `se_atac`. Available: %s",
      assay_name, paste(available, collapse = ", ")
    ))
  }

  bulk_counts <- SummarizedExperiment::assay(se_atac, assay_name)
  bulk_gr <- SummarizedExperiment::rowRanges(se_atac)
  if (is.null(colnames(bulk_counts))) {
    colnames(bulk_counts) <- paste0("Sample", seq_len(ncol(bulk_counts)))
  }
  if (any(bulk_counts < 0)) {
    rlang::abort("`se_atac` counts must be non-negative.")
  }

  signal_order <- order(Matrix::rowSums(bulk_counts), decreasing = TRUE)
  bulk_counts <- bulk_counts[signal_order, , drop = FALSE]
  bulk_gr <- bulk_gr[signal_order]

  hits <- GenomicRanges::findOverlaps(bulk_gr, feature_gr, ignore.strand = TRUE)
  covered <- unique(S4Vectors::subjectHits(hits))
  if (length(covered) == 0) {
    rlang::abort(paste0(
      "No overlap between the bulk ATAC ranges and the reduction features. ",
      "Rebuild the bulk counts on a compatible peak set, or these datasets ",
      "are from incompatible genome builds."
    ))
  }

  overlap_ratio <- length(covered) / length(feature_gr)
  if (overlap_ratio < 0.25) {
    msg <- sprintf(
      "Only %.1f%% of reduction features are covered by the bulk ATAC data (floor is 25%%).",
      100 * overlap_ratio
    )
    if (force) {
      rlang::warn(paste(msg, "Continuing because force = TRUE."))
    } else {
      rlang::abort(paste(msg, "Set force = TRUE to continue anyway."))
    }
  }
  if (verbose) {
    .log_step(sprintf(
      "Matched %s of %s reduction features to bulk peaks (%.1f%%)",
      .log_count(length(covered)), .log_count(length(feature_gr)), 100 * overlap_ratio
    ))
  }

  keep <- !duplicated(S4Vectors::subjectHits(hits))
  query_idx <- S4Vectors::queryHits(hits)[keep]
  subject_idx <- S4Vectors::subjectHits(hits)[keep]

  matched <- as(bulk_counts[query_idx, , drop = FALSE], "dgCMatrix")
  triplets <- Matrix::summary(matched)
  mapped <- Matrix::sparseMatrix(
    i = subject_idx[triplets$i],
    j = triplets$j,
    x = triplets$x,
    dims = c(length(feature_gr), ncol(matched)),
    dimnames = list(NULL, colnames(matched))
  )

  list(counts = mapped, overlap_ratio = overlap_ratio)
}

# Mean per-cell count within the reduction feature set
# @noRd
.reduction_depth <- function(dim_reduction, iteration) {
  fitted_params <- dim_reduction$fitted_params
  iter_info <- fitted_params$iter_info
  if (!is.null(iter_info) && "feature_means" %in% colnames(iter_info) &&
      !is.null(iter_info$feature_means[[iteration]])) {
    means <- iter_info$feature_means[[iteration]]
  } else {
    means <- fitted_params$feature_means
    if (!is.null(iter_info)) {
      selected <- .reduction_selected_features(dim_reduction, iteration)
      if (is.null(names(means)) && length(means) == length(dim_reduction$feature_names)) {
        names(means) <- dim_reduction$feature_names
      }
      means <- means[match(selected, names(means))]
    }
  }
  if (anyNA(means)) {
    rlang::abort(
      "The reduction does not contain feature means aligned to the selected iteration."
    )
  }
  max(1L, round(sum(means)))
}

# Names of the features the reduction was fit on for a given iteration.
# @noRd
.reduction_selected_features <- function(dim_reduction, iteration) {
  iter_info <- dim_reduction$fitted_params$iter_info
  if (is.null(iter_info)) {
    return(dim_reduction$feature_names)
  }
  selected <- iter_info$feature_names[[iteration]]
  if (is.character(selected)) selected else dim_reduction$feature_names[selected]
}

# Depth ratios the simulation spans
.BULK_DEPTH_RATIOS <- c(2, 1.5, 1, 0.5, 0.25)

# Draw pseudo-single-cells from one bulk sample count vector
# @noRd
.simulate_bulk_pseudocells <- function(feature_counts, n_features, depth_n, n, seed) {
  nonzero <- which(feature_counts > 0)
  if (length(nonzero) == 0) {
    rlang::abort(
      "A bulk sample has no non-zero counts in the reduction's features and cannot be simulated."
    )
  }
  weights <- feature_counts[nonzero]
  n_rep <- length(.BULK_DEPTH_RATIOS)
  n_per <- ceiling(n / n_rep)

  set.seed(seed)
  batches <- lapply(seq_len(n_rep), function(k) {
    depth <- max(1L, as.integer(ceiling(.BULK_DEPTH_RATIOS[k] * depth_n)))
    list(
      i = sample(nonzero, size = depth * n_per, replace = TRUE, prob = weights),
      j = rep(seq_len(n_per), each = depth) + (k - 1L) * n_per
    )
  })

  Matrix::sparseMatrix(
    i = unlist(lapply(batches, `[[`, "i")),
    j = unlist(lapply(batches, `[[`, "j")),
    x = 1,
    dims = c(n_features, n_per * n_rep)
  )
}

# Simulate every bulk sample and bind into one (features x pseudo-cells) matrix.
# @noRd
.simulate_all_bulk_samples <- function(mapped_counts, feature_names, depth_n, n,
                                       seed, verbose) {
  t0 <- steady_clock_seconds_rcpp()
  sample_names <- colnames(mapped_counts)
  sims <- lapply(seq_along(sample_names), function(s) {
    one <- .simulate_bulk_pseudocells(
      feature_counts = mapped_counts[, s],
      n_features = nrow(mapped_counts),
      depth_n = depth_n,
      n = n,
      seed = seed + s
    )
    colnames(one) <- paste0(sample_names[s], "#", seq_len(ncol(one)))
    one
  })
  combined <- do.call(cbind, sims)
  rownames(combined) <- feature_names
  if (verbose) {
    .log_step(sprintf(
      "Simulated %s from %s (%s each, mean depth %s)", .log_plural(ncol(combined), "pseudo-cell"),
      .log_plural(length(sample_names), "sample"), .log_count(ncol(sims[[1]])), .log_count(depth_n)
    ), since = t0)
  }
  combined
}

#' Project bulk ATAC-seq samples into a single-cell latent space
#'
#' Simulates pseudo-single-cells from each bulk sample's peak counts and projects them
#' through a fitted reduction, placing bulk samples alongside single cells in LSI and
#' UMAP space.
#'
#' @param x (DimReduction or MarchRProject) Fitted reduction, or a project holding one.
#' @param se_atac (RangedSummarizedExperiment) Bulk ATAC counts with \code{rowRanges}
#'   peak coordinates.
#' @param dim_reduction_name (character) Reduction to project into. Auto-selected if only
#'   one exists.
#' @param embedding_name (character; optional) UMAP cell metadata column prefix.
#'   \code{NULL} returns reduced dimensions only. Default: \code{"UMAP"}.
#' @param assay_name (character) Assay in \code{se_atac} holding counts. Default:
#'   \code{"counts"}.
#' @param reduced_dims_assay (character; optional) Assay holding cell embeddings. Defaults
#'   to \code{dim_reduction_name}.
#' @param dataset_names (character) Datasets to draw cells from. Defaults to all.
#' @param n (numeric) Pseudo-cells per bulk sample. Default: 250.
#' @param iteration (numeric; optional) Reduction iteration whose features set the
#'   simulated depth. Defaults to the final iteration.
#' @param umap_params (list) Arguments for \code{uwot::umap()} when rebuilding the model.
#'   Should match those passed to \code{\link{add_umap}}. Default: \code{list()}.
#' @param n_check_cells (numeric) Real cells re-transformed to validate the model.
#'   Default: 5000.
#' @param min_corr (numeric) Reprojection correlation below which a warning is raised.
#'   Default: 0.8.
#' @param force (logical) Proceed when under 25% of reduction features are covered.
#'   Default: \code{FALSE}.
#' @param seed (numeric) Random seed. Default: 1.
#' @param threads (integer) Threads for the UMAP transform in the MarchRProject method. Default
#'   `get_threads()`. The DimReduction method projects single-threaded (default NULL).
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @param ... Passed to methods.
#'
#' @return A list with \code{simulated_reduced_dims}, \code{overlap_ratio} and
#'   \code{depth_n}, plus \code{simulated_umap}, \code{cell_umap} and
#'   \code{projection_corr} unless \code{embedding_name} is \code{NULL}.
#'
#' @details
#' Bulk counts are treated as a multinomial over the reduction's features.
#' New projects use the exact transform model persisted by \code{add_umap()}.
#' Projects created before transform-model persistence fall back to rebuilding
#' a model pinned to their stored coordinates, with a warning.
#'
#' @section ArchR correspondence:
#' Corresponds to ArchR's \code{projectBulkATAC()}. Scaling follows the reduction's
#' \code{scale_dims} setting rather than being applied unconditionally, and features are
#' drawn by weight rather than by count expansion, which keeps non-integer counts intact.
#'
#' @seealso \code{\link{project}} \code{\link{add_umap}} \code{\link{IterativeLSI}}
#' @export
project_bulk_atac <- function(x, se_atac, ...) {
  UseMethod("project_bulk_atac")
}

#' @export
project_bulk_atac.default <- function(x, se_atac, ...) {
  rlang::abort(
    "project_bulk_atac() requires a fitted DimReduction or a MarchRProject."
  )
}

#' @export
project_bulk_atac.DimReduction <- function(
  x,
  se_atac,
  embedding_name = NULL,
  assay_name = "counts",
  n = 250L,
  iteration = NULL,
  force = FALSE,
  seed = 1L,
  threads = NULL,
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_has_package(c("SummarizedExperiment", "GenomicRanges", "IRanges", "S4Vectors"))
  .assert_bulk_se(se_atac)
  assert_is_wholenumber(n)
  assert_greater_than_zero(n)
  .resolve_threads(threads, default = 1L, warn_as = "project_bulk_atac() on a DimReduction")

  if (is.null(iteration)) {
    iteration <- x$fitted_params$iterations %||% 1L
  }
  assert_is_wholenumber(iteration)

  selected <- .reduction_selected_features(x, iteration)
  feature_gr <- .feature_keys_to_granges(selected)
  iterative <- !is.null(x$fitted_params$iter_info)
  if (verbose) {
    run <- .log_start("Bulk projection", sprintf(
      "%s into %s (%s%s)", .log_plural(ncol(se_atac), "sample"), class(x)[1],
      if (iterative) sprintf("iteration %d, ", iteration) else "",
      .log_plural(length(selected), "feature")
    ))
  }
  matched <- .match_bulk_features(
    se_atac, feature_gr, assay_name = assay_name, force = force, verbose = verbose
  )
  depth_n <- .reduction_depth(x, iteration)

  sim <- .simulate_all_bulk_samples(
    matched$counts, selected, depth_n = depth_n, n = n,
    seed = seed, verbose = verbose
  )
  t0 <- steady_clock_seconds_rcpp()
  project_args <- list(x, as(sim, "IterableMatrix"))
  if (iterative) {
    project_args$iteration <- iteration
  }
  simulated_reduced_dims <- as.matrix(do.call(project, project_args))
  if (verbose) {
    .log_step(sprintf(
      "Projected %s into %s", .log_plural(nrow(simulated_reduced_dims), "pseudo-cell"),
      sub("^Iterative", "", class(x)[1])
    ), since = t0)
    .log_finish(run, sprintf(
      "%s x %d reduced dims", .log_count(nrow(simulated_reduced_dims)), ncol(simulated_reduced_dims)
    ))
  }

  list(
    simulated_reduced_dims = simulated_reduced_dims,
    overlap_ratio = matched$overlap_ratio,
    depth_n = depth_n
  )
}

# Rebuild a transformable uwot model whose embedding is exactly `umap_coords`.
# @noRd
.pinned_umap_model <- function(reduced_dims, umap_coords, umap_params = list(),
                               threads = get_threads(), verbose = FALSE) {
  assert_has_package("uwot")

  args <- modifyList(
    list(
      X = reduced_dims,
      n_neighbors = 40L,
      min_dist = 0.4,
      metric = "cosine",
      n_threads = threads,
      verbose = verbose
    ),
    umap_params
  )
  args$X <- reduced_dims
  args$init <- umap_coords
  args$n_epochs <- 0
  args$ret_model <- TRUE

  do.call(uwot::umap, args)
}

# Extract a joint cell-by-dimension embedding with explicit feature and dataset ordering.
# @noRd
.project_embedding_matrix <- function(x, assay_name, dataset_names,
                                      feature_names = NULL) {
  mats <- lapply(dataset_names, function(dset) {
    if (!assay_name %in% names(x$datasets[[dset]]$matrices)) {
      rlang::abort(sprintf(
        "Assay '%s' not found in dataset '%s'.", assay_name, dset
      ))
    }
    rlang::with_options(
      as.matrix(x$datasets[[dset]]$matrices[[assay_name]]), rlib_message_verbosity = "quiet"
    )
  })
  if (is.null(feature_names)) feature_names <- rownames(mats[[1]])
  if (is.null(feature_names)) {
    rlang::abort("Reduced-dimension assays must have feature names.")
  }
  for (i in seq_along(mats)) {
    if (!setequal(rownames(mats[[i]]), feature_names)) {
      rlang::abort(sprintf(
        "Assay '%s' is not feature-aligned in dataset '%s'.",
        assay_name, dataset_names[[i]]
      ))
    }
    mats[[i]] <- mats[[i]][feature_names, , drop = FALSE]
  }
  embedding <- do.call(rbind, lapply(mats, t))
  if (anyDuplicated(rownames(embedding))) {
    rlang::abort("Cell names must be globally unique across selected datasets.")
  }
  embedding
}

#' @export
project_bulk_atac.MarchRProject <- function(
  x,
  se_atac,
  dim_reduction_name = character(0),
  embedding_name = "UMAP",
  assay_name = "counts",
  reduced_dims_assay = NULL,
  dataset_names = character(0),
  n = 250L,
  iteration = NULL,
  umap_params = list(),
  n_check_cells = 5000L,
  min_corr = 0.8,
  force = FALSE,
  seed = 1L,
  threads = get_threads(),
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(x, "MarchRProject")
  threads <- .resolve_threads(threads)
  dim_reduction_name <- select_embedding_name(x, dim_reduction_name)
  dataset_names <- select_dataset_names(x, dataset_names)
  dim_reduction <- get_dim_reduction(x, dim_reduction_name)
  # The cell-embedding assay usually shares the reduction's name. IterativeLSI() sets output_assay_name.
  if (is.null(reduced_dims_assay)) reduced_dims_assay <- dim_reduction_name
  .assert_bulk_se(se_atac)
  if (is.null(iteration)) {
    iteration <- dim_reduction$fitted_params$iterations %||% 1L
  }
  assert_is_wholenumber(iteration)
  assert_is_wholenumber(n)
  assert_greater_than_zero(n)

  if (!is.null(embedding_name)) {
    available_assays <- unique(unlist(get_assay_names(x)))
    if (!reduced_dims_assay %in% available_assays) {
      rlang::abort(sprintf(
        "Assay '%s' not found. Pass `reduced_dims_assay` naming the cell embeddings. Available: %s",
        reduced_dims_assay, paste(available_assays, collapse = ", ")
      ))
    }
  }
  if (verbose) {
    n_cells <- sum(purrr::map_int(
      x$datasets[dataset_names], ~ ncol(.x$matrices[[reduced_dims_assay]]) %||% 0L
    ))
    run <- .log_start("Bulk projection", sprintf(
      "%s into '%s' (%s%s)%s", .log_plural(ncol(se_atac), "sample"), dim_reduction_name,
      if (is.null(dim_reduction$fitted_params$iter_info)) "" else sprintf("iteration %d, ", iteration),
      .log_plural(length(.reduction_selected_features(dim_reduction, iteration)), "feature"),
      if (is.null(embedding_name)) "" else paste0(", ", .log_plural(n_cells, "cell"))
    ))
  }

  res <- project_bulk_atac(
    dim_reduction, se_atac,
    embedding_name = NULL, assay_name = assay_name, n = n, iteration = iteration,
    force = force, seed = seed, verbose = verbose
  )
  if (verbose) {
    sim_summary <- sprintf(
      "%s from %s in %s", .log_plural(nrow(res$simulated_reduced_dims), "pseudo-cell"),
      .log_plural(ncol(se_atac), "sample"), sub("^Iterative", "", class(dim_reduction)[1])
    )
  }
  if (is.null(embedding_name)) {
    if (verbose) .log_finish(run, sim_summary)
    return(res)
  }

  embedding_record <- x$embeddings[[embedding_name]] %||% NULL
  if (!is.null(embedding_record)) {
    if (!identical(embedding_record$method, "umap")) {
      rlang::abort(sprintf("Embedding '%s' is not a UMAP model.", embedding_name))
    }
    if (!identical(embedding_record$input_assay, reduced_dims_assay)) {
      rlang::abort(sprintf(
        "Embedding '%s' was fit from assay '%s', not '%s'.",
        embedding_name, embedding_record$input_assay, reduced_dims_assay
      ))
    }
    if (!identical(embedding_record$dataset_names, dataset_names)) {
      rlang::abort(sprintf(
        paste0(
          "Embedding '%s' was fit with datasets in order [%s], but projection ",
          "selected [%s]. Use the recorded dataset order."
        ),
        embedding_name,
        paste(embedding_record$dataset_names, collapse = ", "),
        paste(dataset_names, collapse = ", ")
      ))
    }
    reduced_dims <- .project_embedding_matrix(
      x, reduced_dims_assay, dataset_names,
      feature_names = embedding_record$feature_names
    )
    if (!identical(rownames(reduced_dims), embedding_record$cell_names)) {
      rlang::abort(sprintf(
        "Cell alignment for embedding '%s' has changed. Re-run add_umap().",
        embedding_name
      ))
    }
    umap_cols <- embedding_record$coordinate_columns
  } else {
    reduced_dims <- .project_embedding_matrix(x, reduced_dims_assay, dataset_names)
    umap_cols <- paste0(embedding_name, "_", seq_len(2))
  }
  metadata <- get_cell_metadata(x, dataset_names = dataset_names)
  missing_cols <- setdiff(umap_cols, colnames(metadata))
  if (length(missing_cols) > 0) {
    rlang::abort(sprintf(
      "Cell metadata columns %s not found. Run add_umap(output_assay_name = '%s') first.",
      paste(missing_cols, collapse = ", "), embedding_name
    ))
  }
  umap_coords <- as.matrix(metadata[rownames(reduced_dims), umap_cols, drop = FALSE])

  if (!is.null(embedding_record)) {
    model_path <- embedding_record$model_path
    if (!.is_absolute_path(model_path)) model_path <- file.path(x$dir, model_path)
    if (!file.exists(model_path)) {
      rlang::abort(sprintf(
        "Stored UMAP model archive is missing: %s", model_path
      ))
    }
    t0 <- steady_clock_seconds_rcpp()
    model <- uwot::load_uwot(model_path)
    on.exit(uwot::unload_uwot(model), add = TRUE)
    if (verbose) .log_step(sprintf("Loaded UMAP model '%s'", embedding_name), since = t0)
  } else {
    rlang::warn(paste0(
      "No project-level UMAP transform model is stored for '", embedding_name,
      "'. Reconstructing a legacy pinned model; re-run add_umap() for exact projection."
    ))
    t0 <- steady_clock_seconds_rcpp()
    model <- .pinned_umap_model(
      reduced_dims, umap_coords, umap_params = umap_params,
      threads = threads, verbose = FALSE
    )
    on.exit(uwot::unload_uwot(model), add = TRUE)
    if (verbose) .log_step("Rebuilt legacy UMAP model from stored coordinates", since = t0)
  }

  t0 <- steady_clock_seconds_rcpp()
  set.seed(seed)
  check_idx <- sort(sample(
    nrow(reduced_dims), min(nrow(reduced_dims), n_check_cells)
  ))
  reprojected <- uwot::umap_transform(
    reduced_dims[check_idx, , drop = FALSE], model, n_threads = threads,
    n_sgd_threads = .umap_sgd_threads(model), verbose = FALSE
  )
  projection_corr <- c(
    dim1 = stats::cor(reprojected[, 1], umap_coords[check_idx, 1]),
    dim2 = stats::cor(reprojected[, 2], umap_coords[check_idx, 2])
  )
  below <- min(projection_corr) < min_corr
  if (verbose) {
    .log_step(sprintf(
      "Re-projected %s to check UMAP, r = %.3f%s", .log_plural(length(check_idx), "cell"),
      min(projection_corr), if (below) sprintf(" (below %.2f)", min_corr) else ""
    ), since = t0)
  }
  if (below) {
    rlang::warn(sprintf(
      paste0(
        "UMAP reprojection correlation is %.4f, below the %.2f threshold. ",
        "The single-cell data may be too homogeneous for the bulk placement to be reliable."
      ),
      min(projection_corr), min_corr
    ))
  }

  t0 <- steady_clock_seconds_rcpp()
  simulated_umap <- uwot::umap_transform(
    res$simulated_reduced_dims, model, n_threads = threads,
    n_sgd_threads = .umap_sgd_threads(model), verbose = FALSE
  )
  if (verbose) {
    .log_step(
      sprintf("Projected %s into UMAP", .log_plural(nrow(simulated_umap), "pseudo-cell")), since = t0
    )
    .log_finish(run, paste(sim_summary, "and UMAP"))
  }
  sim_names <- rownames(res$simulated_reduced_dims)

  list(
    simulated_umap = tibble::tibble(
      sample = sub("#.*", "", sim_names),
      cell = sim_names,
      UMAP_1 = unname(simulated_umap[, 1]),
      UMAP_2 = unname(simulated_umap[, 2])
    ),
    cell_umap = tibble::tibble(
      cell = rownames(umap_coords),
      UMAP_1 = unname(umap_coords[, 1]),
      UMAP_2 = unname(umap_coords[, 2])
    ),
    simulated_reduced_dims = res$simulated_reduced_dims,
    projection_corr = projection_corr,
    overlap_ratio = res$overlap_ratio,
    depth_n = res$depth_n
  )
}
