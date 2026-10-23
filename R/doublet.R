########################################################################
# add_doublet_scores() method definition
########################################################################

#' Add doublet scores to a MarchR object
#' 
#' For a TileMatrix or other count assay in a MarchRDataset or MarchRProject,
#' simulate synthetic doublets and score each observed cell by its proximity to
#' synthetic doublets. These scores can then be used by [filter_doublets()].
#' 
#' @param x A MarchRDataset or MarchRProject.
#' @param assay_name (character) The name of the matrix/assay to perform operation on. If not provided,
#'   will use smart selection when only one assay is present.
#' @param dataset_names (character) For MarchRProject only. The name(s) of the dataset(s) containing input tile matrix.
#'   If not provided, will use smart selection when only one dataset is present.
#' 
#' @param n_doublets (numeric) Number of doublets to simulate from the total cells in the sample.
#' @param n_trials (numeric or NULL) Number of simulation trials (each producing \code{n_doublets} synthetic doublets).
#'   If \code{NULL} (default), \code{5 * max(floor(n_cells / n_doublets), 1)}.
#' @param sample_ratio (numeric) Downsample of non-zero input matrix entries to run simulation on.
#' 
#' @param n_dimensions (numeric) Number of dimensions in LSI DimReduction model.
#' @param n_iterations (numeric) Number of LSI iterations to run.
#' @param lsi_method (integer or character) Method for TF-IDF normalization. Default is 1 (tf-logidf) to match ArchR doublet inference.
#'   See `IterativeLSI()` for details.
#' @param binarize (logical) Binarize input matrix prior to LSI (ArchR default is TRUE)
#' @param corr_cutoff (numeric) Numeric filter for the correlation of a PC to the sequencing depth.  If the PC has a correlation that is greater or equal to
#' the corr_cutoff, it will be excluded from the final matrix.
#' @param scale_dims (logical) Whether to apply row-wise z-score scaling to
#'   the LSI embedding during doublet inference. Default is \code{FALSE},
#'   matching ArchR's \code{addDoubletScores(scaleDims = FALSE)}. Passed
#'   through to \code{IterativeLSI()}.
#' @param umap_params (list) List of parameters to pass to the UMAP function if "UMAP" is designated to `scoring_method`.
#' @param lsi_params (list) Named overrides for the internal \code{IterativeLSI()} fit, e.g.
#'   \code{list(preset = "archr")}. Defaults set here take precedence only where unspecified.
#'   See the function `umap` in the `uwot` package.
#'
#' @param scoring_method (character) The name of the dimensionality reduction method to be used for k-nearest neighbors calculation.
#'   This affects results in output columns: `doublet_enrichment` and `doublet_score`.
#'   Possible values are "UMAP" or "LSI". Default is "UMAP".
#' @param knn_method (function) KNN method. Default
#'   \code{knn_hnsw(k = 10L, metric = "euclidean", ef = 200L)}. Put KNN-specific
#'   arguments such as \code{k} or \code{metric} inside the partial function.
#' 
#' @param combine (logical) MarchRProject only. If `TRUE`, combine matrices
#'   from `dataset_names` as replicates of one experiment and store the scored
#'   result as a new dataset whose name joins the source dataset names.
#'   Matrices must have the same `assay_name`.
#' @param force (logical) Force through UMAP projection to scoring even if R^2 < 0.9 for re-projection of training data.
#'   This typically indicates a very homogenous population of cells, and is not recommended to continue. Default is FALSE. 
#' @param seed (integer) Random seed used for doublet simulation and UMAP.
#' @param batch (logical) Use uwot's deterministic batch UMAP optimization. Default TRUE,
#' @param threads (integer) Per-call override of `set_threads()`. Default NULL uses [get_threads()]
#'   for the LSI SVD and UMAP, and single-threads IterativeLSI clustering KNN.
#'   Note that an explicit value also threads clustering, which makes doublet scores non-deterministic.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @param ... Additional arguments passed to methods.
#'
#' @return The modified MarchRDataset or MarchRProject with a
#'   \code{$doublet_data} slot added to each processed dataset.
#'   \code{$doublet_data} is a named list containing:
#'   \describe{
#'     \item{scores}{data.frame (rownames = cell IDs) with columns \code{doublet_score} and \code{doublet_enrichment}}
#'     \item{cell_umap}{data.frame (rownames = cell IDs) with columns \code{UMAP1}, \code{UMAP2}; \code{NULL} if UMAP projection failed}
#'     \item{sim_umap}{data.frame with columns \code{UMAP1}, \code{UMAP2} for simulated doublets; \code{NULL} if UMAP projection failed}
#'     \item{lsi_cells}{Dense matrix (cells x dims) of the LSI cell embedding for downstream iteration}
#'   }
#'   All doublet data is removed in a single operation by \code{filter_doublets(clear_doublet_data = TRUE)},
#'   or manually via \code{proj$doublet_data <- NULL}.
#'
#' @details
#' The function performs the following steps:
#' \enumerate{
#'   \item Simulate \code{n_doublets} for each of \code{n_trials} from the
#'     input ATAC `(features x cells)` matrix.
#'   \item Fit IterativeLSI to produce real-cell embeddings with shape
#'     `(cells x retained dimensions)`.
#'   \item Project the simulated doublets into the fitted LSI space and,
#'     when requested, into the fitted UMAP space.
#'   \item Calculate KNN-based doublet enrichment and adjusted-binomial scores
#'     for every observed cell.
#' }
#' @seealso `IterativeLSI()` `uwot::umap2()` `BPCells::knn_hnsw()` `BPCells::knn_annoy()`
#' @export
add_doublet_scores <- function(
  x,
  n_doublets = 1000,
  n_trials = NULL,
  sample_ratio = 0.5,
  n_dimensions = 30L,
  n_iterations = 2,
  lsi_method = 1,
  binarize = TRUE,
  corr_cutoff = 0.75,
  scale_dims = FALSE,
  umap_params = list(),
  lsi_params = list(),
  scoring_method = c("UMAP", "LSI"),
  knn_method = knn_hnsw(k = 10L, metric = "euclidean", ef = 200L),
  force = FALSE,
  seed = 1,
  batch = TRUE,
  threads = NULL,
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  UseMethod("add_doublet_scores")
}

#' @rdname add_doublet_scores
#' @export
add_doublet_scores.MarchRDataset <- function(
  x,
  assay_name = character(0),
  n_doublets = 1000,
  n_trials = NULL,
  sample_ratio = 0.5,
  n_dimensions = 30L,
  n_iterations = 2,
  lsi_method = 1,
  binarize = TRUE,
  corr_cutoff = 0.75,
  scale_dims = FALSE,
  umap_params = list(),
  lsi_params = list(),
  scoring_method = c("UMAP", "LSI"),
  knn_method = knn_hnsw(k = 10L, metric = "euclidean", ef = 200L),
  force = FALSE,
  seed = 1,
  batch = TRUE,
  threads = NULL,
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_is_character(assay_name)
  assert_that(is.list(lsi_params))
  assay_name <- select_assay_name(x, assay_name)
  input_mat <- x[[assay_name]]

  # Stored per-feature totals stand in for the doublet LSI's own pass over the matrix
  totals <- x$feature_totals[[assay_name]]
  if (binarize && !isFALSE(lsi_params$binarize) && is.null(lsi_params$feature_means) &&
        .feature_totals_valid(totals, input_mat)) {
    lsi_params$feature_means <- stats::setNames(
      .read_feature_counts(totals) / ncol(input_mat), rownames(input_mat)
    )
  }

  scoring_method <- match.arg(scoring_method)
  assert_that(is.function(knn_method))
  if (verbose) {
    run <- .log_start("Doublet scoring", sprintf(
      "%s, %s", .log_plural(ncol(input_mat), "cell"), .log_plural(.resolve_threads(threads), "thread")
    ))
  }

  # Re-orient input matrix if transposed
  t0 <- steady_clock_seconds_rcpp()
  if (input_mat@transpose) {
    src_dir <- tempfile("doublet_src_")
    on.exit(unlink(src_dir, recursive = TRUE, expand = FALSE), add = TRUE)
    input_mat <- transpose_storage_order(input_mat, src_dir)
    if (verbose) .log_step(sprintf("Transposed %s storage order", assay_name), since = t0)
  }

  sim_doublets <- simulate_doublets(
    input_mat,
    n_doublets = n_doublets,
    n_trials = n_trials,
    sample_ratio = sample_ratio,
    seed = seed,
    verbose = verbose
  )

  # Embed real cells and synthetic doublets into shared LSI/UMAP space for proximity scoring
  project_res <- project_doublets(
    input_mat,
    sim_doublets,
    n_dimensions = n_dimensions,
    n_iterations = n_iterations,
    lsi_method = lsi_method,
    binarize = binarize,
    corr_cutoff = corr_cutoff,
    scale_dims = scale_dims,
    umap_params = umap_params,
    lsi_params = lsi_params,
    force = force,
    seed = seed,
    batch = batch,
    threads = threads,
    verbose = verbose
 )
 
  # Quantify each cell's proximity to simulated doublets via KNN-based enrichment
  scores <- score_doublets(
    project_res,
    scoring_method = scoring_method,
    knn_method = knn_method,
    verbose = verbose
  )

  # Store all doublet inference artifacts in a single $doublet_data slot
  x$doublet_data <- list(
    scores    = scores,
    cell_umap = if (!is.null(project_res$umap_cells))    as.data.frame(project_res$umap_cells)    else NULL,
    sim_umap  = if (!is.null(project_res$umap_doublets)) as.data.frame(project_res$umap_doublets) else NULL,
    lsi_cells = project_res$lsi_cells
  )

  if (verbose) .log_finish(run, sprintf("added doublet scores (%s)", .log_plural(nrow(scores), "cell")))
  return(x)
}

#' @rdname add_doublet_scores
#' @export
add_doublet_scores.MarchRProject <- function(
  x,
  assay_name = character(0),
  dataset_names = character(0),
  n_doublets = 1000,
  n_trials = NULL,
  sample_ratio = 0.5,
  n_dimensions = 30L,
  n_iterations = 2,
  lsi_method = 1,
  binarize = TRUE,
  corr_cutoff = 0.75,
  scale_dims = FALSE,
  umap_params = list(),
  lsi_params = list(),
  scoring_method = c("UMAP", "LSI"),
  knn_method = knn_hnsw(k = 10L, metric = "euclidean", ef = 200L),
  combine = FALSE,
  force = FALSE,
  seed = 1,
  batch = TRUE,
  threads = NULL,
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_is_character(assay_name)
  assert_is_character(dataset_names)
  dataset_names <- select_dataset_names(x, dataset_names)
  assay_name <- select_assay_name(x, assay_name)

  scoring_method <- match.arg(scoring_method)
  assert_that(is.function(knn_method))
  combined <- combine && length(dataset_names) > 1
  if (verbose) {
    n_cells <- sum(purrr::map_int(dataset_names, function(ds) {
      ncol(get_matrix(x, assay_name = assay_name, dataset_name = ds))
    }))
    run <- .log_start("Doublet scoring", sprintf(
      "%s%s, %s, %s", .log_plural(length(dataset_names), "dataset"),
      if (combined) " combined as replicates" else "", .log_plural(n_cells, "cell"),
      .log_plural(.resolve_threads(threads), "thread")
    ))
  }

  # Replicates must be merged before doublet scoring so cross-sample doublets are detectable
  if (combined) {
    input_mats <- lapply(seq_along(dataset_names), function(i) {
      ds <- dataset_names[i]
      mat <- get_matrix(x, assay_name = assay_name, dataset_name = ds)
      colnames(mat) <- paste0(colnames(mat), "_", ds)
      mat
    })
    input_mat <- do.call(cbind, input_mats)
    new_dataset_name <- paste(dataset_names, collapse = "_")

    # Store the merged replicate matrix as a new virtual dataset for joint scoring
    x <- add_matrix(
      x,
      input_mat,
      dataset_name = new_dataset_name,
      mat_name = assay_name,
      overwrite = TRUE,
      prefix_cells = FALSE
    )

    if (verbose) pass <- .log_pass(new_dataset_name, "Dataset")
    x$datasets[[new_dataset_name]] <- add_doublet_scores(
      x$datasets[[new_dataset_name]],
      assay_name = assay_name,
      n_doublets = n_doublets,
      n_trials = n_trials,
      sample_ratio = sample_ratio,
      n_dimensions = n_dimensions,
      n_iterations = n_iterations,
      lsi_method = lsi_method,
      binarize = binarize,
      corr_cutoff = corr_cutoff,
      scale_dims = scale_dims,
      umap_params = umap_params,
      lsi_params = lsi_params,
      scoring_method = scoring_method,
      knn_method = knn_method,
      force = force,
      seed = seed,
      batch = batch,
      threads = threads,
      verbose = verbose
    )
    if (verbose) .log_pass_end(pass)
  } else {
    # TODO parallelize this (based on threads)
    for (ds in dataset_names) {
      if (verbose) pass <- .log_pass(ds, "Dataset")
      x$datasets[[ds]] <- add_doublet_scores(
        x$datasets[[ds]],
        assay_name = assay_name,
        n_doublets = n_doublets,
        n_trials = n_trials,
        sample_ratio = sample_ratio,
        n_dimensions = n_dimensions,
        n_iterations = n_iterations,
        lsi_method = lsi_method,
        binarize = binarize,
        corr_cutoff = corr_cutoff,
        scale_dims = scale_dims,
        umap_params = umap_params,
        lsi_params = lsi_params,
        scoring_method = scoring_method,
        knn_method = knn_method,
        force = force,
        seed = seed,
        batch = batch,
        threads = threads,
        verbose = verbose
      )
      if (verbose) .log_pass_end(pass)
    }
  }

  if (verbose) {
    target <- if (combined) sprintf("dataset '%s'", new_dataset_name) else
      .log_plural(length(dataset_names), "dataset")
    .log_finish(run, sprintf("added doublet scores to %s (%s)", target, .log_plural(n_cells, "cell")))
  }
  return(x)
}

########################################################################
# simulate_doublets() method definition
########################################################################

#' Generate matrix of simulated doublets
#'
#' Generate a matrix of simulated doublets from a non-normalized
#' `(features x cells)` matrix. Random cell pairs are drawn with replacement,
#' each side is independently downsampled at the entry level via
#' \code{BPCells::sample_bernoulli()}, and the two sides are added with the
#' lazy \code{IterableMatrix} \code{+} operator. The whole pipeline is one
#' streaming C++ pass over \code{mat}; no full-matrix materialization occurs.
#'
#' @param mat (IterableMatrix) Input matrix to generate simulated doublets from.
#' @param n_doublets (numeric) Number of doublets per trial.
#' @param n_trials (numeric or NULL) Number of simulation trials.
#'   If \code{NULL} (default), \code{5 * max(floor(n_cells / n_doublets), 1)}.
#' @param sample_ratio (numeric, (0, 1]) Per-entry keep probability applied
#'   independently to each side of the pair before summing. Default 0.5.
#' @param seed (integer) Reproducibility seed for both the cell-pair draws
#'   and the Bernoulli downsampling. Default 1L.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @returns A lazy IterableMatrix chain (bernoulli + bernoulli + add) with
#'   dimensions `(features x (n_doublets x n_trials))`. Downstream callers
#'   materialize it via \code{write_matrix_dir()} (e.g. inside
#'   \code{project.IterativeLSI()}), so no tempdir is created here.
#' @export
simulate_doublets <- function(
  mat,
  n_doublets = 1000,
  n_trials = NULL,
  sample_ratio = 0.5,
  seed = 1L,
  verbose = getOption("MarchR.verbose", FALSE),
  ...
  ) {
  if (rlang::is_missing(mat)) {
    return(create_s3_partial())
  }
  UseMethod("simulate_doublets")
}

#' @export
simulate_doublets.default <- function(
  mat,
  n_doublets = 1000,
  n_trials = NULL,
  sample_ratio = 0.5,
  seed = 1L,
  verbose = getOption("MarchR.verbose", FALSE)
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_greater_than_zero(n_doublets)
  assert_true(
    is.numeric(sample_ratio) && length(sample_ratio) == 1 &&
      !is.na(sample_ratio) && sample_ratio > 0 && sample_ratio <= 1
  )
  assert_is_mat(mat)
  n_cells <- ncol(mat)

  if (is.null(n_trials)) {
    n_trials <- 5L * max(floor(n_cells / n_doublets), 1L)
  } else {
    assert_greater_than_zero(n_trials)
  }

  n_total <- n_doublets * n_trials
  if (verbose) {
    run <- .log_start("Doublet simulation", .log_plural(n_cells, "cell"), compact = TRUE)
    .log_step(sprintf(
      "Simulated %s (%s x %s)", .log_plural(n_total, "doublet"), .log_count(n_doublets),
      .log_plural(n_trials, "trial")
    ))
  }

  set.seed(seed)
  idx1_all <- sample.int(n_cells, n_total, replace = TRUE)
  idx2_all <- sample.int(n_cells, n_total, replace = TRUE)

  mat_u32 <- convert_matrix_type(mat, type = "uint32_t")

  left  <- sample_bernoulli(.repeating_col_select(mat_u32, idx1_all), sample_ratio, seed = seed)
  right <- sample_bernoulli(.repeating_col_select(mat_u32, idx2_all), sample_ratio, seed = seed + 1L)
  colnames(right) <- colnames(left)
  doublets <- left + right
  if (verbose) .log_finish(run, .log_plural(n_total, "simulated doublet"))
  doublets
}

#' Lazy column selection that permits duplicates
#'
#' Used by \code{simulate_doublets()} to build cell-pair index sequences
#' (sampled with replacement) without materializing the matrix.
#'
#' @param mat (IterableMatrix) Non-transposed, standard orientation.
#' @param j (integer) Column indices (1-based). Duplicates allowed.
#' @return IterableMatrix of `nrow(mat)` rows and `length(j)` columns.
#' @noRd
.repeating_col_select <- function(mat, j) {
  assert_is_mat(mat)
  assert_true(!mat@transpose)
  j <- as.integer(j)
  if (length(j) > 0 && (min(j) < 1L || max(j) > ncol(mat))) {
    rlang::abort("column indices out of bounds")
  }
  ret <- BPCells:::wrapMatrix("MatrixSubset", mat)
  ret@col_selection <- j
  ret@zero_dims[2] <- length(j) == 0L
  BPCells:::selection_fix_dims(ret, rlang::missing_arg(), j)
}

#' Fit UMAP on cell LSI embedding and validate projection
#' 
#' Fit a UMAP model on IterativeLSI reduced dimension of `(features x cells)` matrix.
#' If correlation of UMAP projection is below \code{min_corr_threshold}, indicates little heterogeneity in sample and inaccurate doublet calling, function returns NULL.
#' If \code{force} is TRUE, returns the model even when minimum correlation threshold is unmet (not recommended)
#' 
#' @param lsi_cells (IterableMatrix) LSI Reduced dimension matrix of `cells x n_dimensions`
#' @param umap_params (list) Additional UMAP arguments to pass to \code{uwot::umap2}
#' @param min_corr_threshold (numeric) Minimum acceptable Pearson R^2 for UMAP re-projection. ArchR default is 0.9.
#' @param force (logical) If TRUE, return the model even when R^2 < \code{min_corr_threshold}
#' @param seed (integer) RNG seed
#' @param batch (logical) Use uwot's batch optimization.
#' @param verbose (logical) Print progress messages. Default is FALSE.
#'
#' @return Named list or NULL:
#'     \item{umap_model}{Fitted uwot model projected from LSI cells)
#' @noRd
.run_umap_projections <- function(
  lsi_cells,
  umap_params = list(),
  min_corr_threshold = 0.9,
  force = FALSE,
  seed = 1L,
  batch = TRUE,
  threads = get_threads(),
  verbose = FALSE
) {
  t0 <- steady_clock_seconds_rcpp()
  umap_defaults <- c(
    list(
      X = as.matrix(lsi_cells),
      n_neighbors  = 40,
      min_dist     = 0.4,
      metric       = "euclidean",
      ret_nn       = TRUE,
      ret_model    = TRUE,
      verbose      = FALSE
    ),
    .umap2_defaults(seed = seed, batch = batch, threads = threads)
  )
  umap_args <- modifyList(umap_defaults, umap_params)
  umap_model <- do.call(uwot::umap2, umap_args)
  umap_cells <- umap_model$embedding

  umap_reprojected <- uwot::umap_transform(
    as.matrix(lsi_cells),
    umap_model,
    n_threads = threads,
    n_sgd_threads = .umap_sgd_threads(umap_model),
    verbose = FALSE
  )

  corr_projection <- c(
    dim1 = cor(umap_cells[, 1], umap_reprojected[, 1]),
    dim2 = cor(umap_cells[, 2], umap_reprojected[, 2])
  )
  R_squared = round(mean(corr_projection)^2, 5)
  projection_ok <- R_squared >= min_corr_threshold

  if (verbose) {
    fit <- if (projection_ok) {
      sprintf("Fit UMAP, re-projection R^2 = %.3f", R_squared)
    } else {
      sprintf(
        "Fit UMAP, re-projection R^2 = %.4f (below %.2f), %s", R_squared, min_corr_threshold,
        if (force) "proceeding (force = TRUE)" else "scoring in LSI instead"
      )
    }
    .log_step(fit, since = t0)
  }

  if (!projection_ok) {
    below <- sprintf(paste(
      "Projection R^2 = %.4f is below %.2f; the population may be too homogeneous for reliable",
      "doublet scoring."
    ), R_squared, min_corr_threshold)
    if (force) {
      warning(paste(below, "Proceeding anyway (force = TRUE)."), call. = FALSE)
    } else {
      warning(paste(below, "Returning NULL UMAP model; use force = TRUE to override."), call. = FALSE)
      return(NULL)
    }
  }

  return(umap_model)
}

########################################################################
# project_doublets() method definition
########################################################################

#' Compute models and embeddings of cells and simulated doublets onto a shared lower-dimensional space (LSI and UMAP)
#' 
#' \enumerate{
#'   \item Run \code{IterativeLSI} on input cells; re-project both input cells and
#'         simulated doublets through LSI dimension reduction model.
#'   \item Optionally fit a UMAP on the LSI cell embeddings (with
#'         re-projection validation). Transform doublets onto model space.
#' }
#' 
#' Return list of cell embeddings, doublet embeddings, and dimension reduction models. 
#' 
#' @param mat (IterableMatrix, dgCMatrix) `(features x cells)` Matrix
#' @param sim_doublets (IterableMatrix, dgCMatrix) Input matrix of simulated doublets
#' @param n_dimensions (numeric) Number of LSI dimensions to retain
#' @param n_iterations (numeric) Number of LSI iterations
#' @param lsi_method (integer or character) Method for TF-IDF normalization. Default is 1 (tf-logidf) to match ArchR doublet inference.
#'   See `IterativeLSI()` for details.
#' @param binarize (logical) Binarize input matrix prior to LSI (ArchR default is TRUE)
#' @param corr_cutoff (numeric) Numeric filter for the correlation of a PC to the sequencing depth.  If the PC has a correlation that is greater or equal to
#' the corr_cutoff, it will be excluded from the final matrix.
#' @param umap_params (list) List of parameters to pass to the UMAP function when UMAP projections are computed.
#' @param lsi_params (list) Named overrides for the internal \code{IterativeLSI()} fit, e.g.
#'   \code{list(preset = "archr")}. Defaults set here take precedence only where unspecified.
#'   See the function `umap` in the `uwot` package.
#' @param force (logical) Return UMAP models regardless of correlation threshold. 
#' @param seed (integer) UMAP RNG seed
#' @param batch (logical) Use uwot's batch UMAP optimizations. Default TRUE.
#' @param threads (integer) Per-call override of `set_threads()`, as in [add_doublet_scores()]. Default NULL.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' 
#' @return A Named list with following elements:
#'   \describe{
#'     \item{lsi_cells}{Dense matrix, cells x dims}
#'     \item{lsi_doublets}{Dense matrix, simulated_doublets x dims}
#'     \item{umap_cells}{Dense matrix, cells x 2; NULL if UMAP projection failed}
#'     \item{umap_doublets}{Dense matrix, simulated_doublets x 2; NULL if UMAP projection failed}
#'   }
#' @export
project_doublets <- function(
  mat,
  sim_doublets,
  n_dimensions = 30L,
  n_iterations = 2,
  lsi_method = 1,
  binarize = TRUE,
  corr_cutoff = 0.75,
  scale_dims = FALSE,
  umap_params = list(),
  lsi_params = list(),
  force = FALSE,
  seed = 1,
  batch = TRUE,
  threads = NULL,
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  if (rlang::is_missing(sim_doublets)) {
    return(create_s3_partial())
  }
  UseMethod("project_doublets")
}

#' @export
project_doublets.default <- function(
  mat,
  sim_doublets,
  n_dimensions = 30L,
  n_iterations = 2,
  lsi_method = 1,
  binarize = TRUE,
  corr_cutoff = 0.75,
  scale_dims = FALSE,
  umap_params = list(),
  lsi_params = list(),
  force = FALSE,
  seed = 1,
  batch = TRUE,
  threads = NULL,
  verbose = getOption("MarchR.verbose", FALSE)
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_is_mat(mat)
  assert_is_mat(sim_doublets)
  assert_that(is.list(lsi_params))
  # `threads` stays unresolved for IterativeLSI(), which threads its clustering only when the
  # value was given explicitly
  umap_threads <- .resolve_threads(threads)
  if (verbose) {
    run <- .log_start("Doublet projection", sprintf(
      "%s, %s", .log_plural(ncol(mat), "cell"), .log_plural(ncol(sim_doublets), "doublet")
    ), compact = TRUE)
  }

  # Compute IterativeLSI given input matrix
  # ArchR defaults to LSIMethod = 1 (tf-logidf) for doublet inference
  lsi_defaults <- list(
    n_iterations = n_iterations,
    n_dimensions = n_dimensions,
    corr_cutoff = corr_cutoff,
    scale_dims = scale_dims,
    lsi_method = lsi_method,
    binarize = binarize,
    outlier_quantiles = NULL,
    threads = threads,
    verbose = verbose
  )
  lsi_result <- do.call(
    IterativeLSI,
    c(list(mat), modifyList(lsi_defaults, lsi_params))
  )

  # Extract the fitted LSI model to re-project simulated doublets into the same space
  lsi_dimred <- lsi_result$dim_reduction
  lsi_cells <- lsi_result$cell_embeddings

  t0 <- steady_clock_seconds_rcpp()
  lsi_doublets <- project(
    lsi_dimred,
    sim_doublets
  )
  if (verbose) {
    .log_step(sprintf("Projected %s into LSI", .log_plural(nrow(lsi_doublets), "doublet")), since = t0)
  }

  # UMAP provides a 2D space where doublet proximity is more interpretable than high-dim LSI
  umap_model <- .run_umap_projections(
    lsi_cells = lsi_cells,
    umap_params = umap_params,
    min_corr_threshold = 0.9,
    force = force,
    seed = seed,
    batch = batch,
    threads = umap_threads,
    verbose = verbose
  )

  if (!is.null(umap_model)) {
    umap_cells <- umap_model$embedding

    # Project simulated doublets into the fitted UMAP space
    t0 <- steady_clock_seconds_rcpp()
    umap_doublets <- uwot::umap_transform(
      as.matrix(lsi_doublets),
      umap_model,
      n_threads = umap_threads,
      n_sgd_threads = .umap_sgd_threads(umap_model),
      verbose = FALSE
    )
    if (verbose) {
      .log_step(
        sprintf("Projected %s into UMAP", .log_plural(nrow(umap_doublets), "doublet")), since = t0
      )
    }
    colnames(umap_cells) <- c("UMAP1", "UMAP2")
    colnames(umap_doublets) <- c("UMAP1", "UMAP2")
  } else {
    umap_cells <- NULL
    umap_doublets <- NULL
  }

  if (verbose) {
    .log_finish(run, sprintf(
      "%s embeddings for %s and %s", if (is.null(umap_model)) "LSI" else "LSI and UMAP",
      .log_plural(nrow(lsi_cells), "cell"), .log_plural(nrow(lsi_doublets), "doublet")
    ))
  }
  list(
    lsi_cells = lsi_cells,
    lsi_doublets = lsi_doublets,
    umap_cells = umap_cells,
    umap_doublets = umap_doublets
  )
}

########################################################################
# score_doublets() method definition
########################################################################

#' Score cells based on their proximity to simulated doublets using k-nearest neighbors algorithms
#'
#' For each real cell, compute the fraction of its k-nearest neighbors in a
#' combined (cells + simulated doublets) embedding that are simulated doublets,
#' then normalise to an enrichment score relative to the expected fraction
#'
#' @param project_res (list) Named list containing reduced dimension projection results returned by \code{project_doublets}.
#' @param scoring_method (character) The name of the dimensionality reduction method to use for k-nearest neighbors calculation and scoring.
#'   Possible values are "UMAP" or "LSI". Default and recommended is "UMAP".
#' @param knn_method (function) KNN method. Default
#'   \code{knn_hnsw(k = 10L, metric = "euclidean", ef = 200L)}. Put KNN-specific
#'   arguments such as \code{k} or \code{metric} inside the partial function.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#'
#' @return A list with one row per real cell:
#'   \describe{
#'     \item{doublet_score}{log10(doublet_enrichment + 1) - primary scalar score}
#'     \item{doublet_enrichment}{observed / expected doublet neighbor fraction}
#'   }
#' @export
score_doublets <- function(
  project_res,
  scoring_method = c("UMAP", "LSI"),
  knn_method = knn_hnsw(k = 10L, metric = "euclidean", ef = 200L),
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  UseMethod("score_doublets")
}

#' @export
score_doublets.default <- function(
  project_res,
  scoring_method = c("UMAP", "LSI"),
  knn_method = knn_hnsw(k = 10L, metric = "euclidean", ef = 200L),
  verbose = getOption("MarchR.verbose", FALSE)
) {
  .start_log_clock()
  assert_for(verbose, "logical")

  .run_knn <- function(cells_embed, doublets_embed, knn_method) {

    n_cells <- nrow(cells_embed)

    # Match ArchR: data = real cells, query = simulated doublets.
    # Count how often each real cell is returned as a doublet neighbor.
    knn_doub <- knn_method(data = cells_embed, query = doublets_embed)

    # Count how many times each real cell appears as a k-NN of a simulated
    # doublet. Cells near many doublets get high counts.
    count_knn <- rep(0L, n_cells)
    tab_doub <- table(as.vector(knn_doub$idx))
    count_knn[as.integer(names(tab_doub))] <- as.integer(tab_doub)

    # ArchR scoring: binomial enrichment
    scale_to <- 10000
    scale_by <- scale_to / n_cells
    sum_knn_scaled <- round(sum(count_knn) * scale_by)

    pval_binom <- purrr::map_dbl(seq_along(count_knn), function(i) {
      count_knn_scaled <- round(count_knn[i] * scale_by)
      stats::pbinom(
        count_knn_scaled - 1,
        sum_knn_scaled,
        1 / scale_to,
        lower.tail = FALSE
      )
    })

    padj <- p.adjust(pval_binom, method = "bonferroni")
    doublet_score  <- -log10(pmax(padj, 4.940656e-324))
    doublet_enrichment <- (count_knn / sum(count_knn)) / (1 / n_cells)
    doublet_enrichment <- scale_to * doublet_enrichment / n_cells

    data.frame(
        doublet_score = doublet_score,
        doublet_enrichment = doublet_enrichment
    )
  }

  scoring_method <- match.arg(scoring_method)
  assert_that(is.function(knn_method))
  knn_method <- partial_apply(knn_method, verbose = FALSE, .missing_args_error = FALSE)

  lsi_cells <- as.matrix(project_res$lsi_cells)
  lsi_doublets <- as.matrix(project_res$lsi_doublets)

  # Fall back to LSI space when UMAP projection failed (NULL model) or user explicitly chose LSI
  space <- if (scoring_method == "LSI" || is.null(project_res$umap_cells)) "LSI" else "UMAP"
  if (verbose) {
    run <- .log_start("Doublet neighbor scoring", sprintf(
      "%s in %s", .log_plural(nrow(lsi_cells), "cell"), space
    ), compact = TRUE)
  }
  t0 <- steady_clock_seconds_rcpp()
  if (space == "LSI") {
    # Use higher-dimensional LSI embedding for KNN doublet scoring
    scores <- .run_knn(
      cells_embed = lsi_cells,
      doublets_embed = lsi_doublets,
      knn_method = knn_method
    )

    cell_ids <- rownames(lsi_cells)
  } else {
    umap_cells <- as.matrix(project_res$umap_cells)
    umap_doublets <- as.matrix(project_res$umap_doublets)

    # UMAP preserves local structure, making KNN doublet detection more sensitive
    scores <- .run_knn(
      cells_embed = umap_cells,
      doublets_embed = umap_doublets,
      knn_method = knn_method
    )

    cell_ids <- rownames(umap_cells)
  }

  # BPCells knn_hnsw strips rownames from results, so restore cell IDs for downstream joins
  rownames(scores) <- cell_ids

  if (verbose) {
    .log_step(sprintf(
      "Scored %s by doublet neighbors in %s", .log_plural(nrow(scores), "cell"), space
    ), since = t0)
    .log_finish(run, sprintf("scores for %s", .log_plural(nrow(scores), "cell")))
  }
  return(scores)
}

########################################################################
# filter_doublets() method definition
########################################################################

#' Filter doublets from MarchRProject
#' 
#' This function will filter doublets from in MarchRProject or MarchRDataset after add_doublet_scores() has been run
#' 
#' @param proj (MarchRProject or MarchRDataset)
#' @param dataset_name (character) MarchRProject only. The name of the dataset to apply doublet filtering on
#' @param enrich_cutoff (numeric) The minimum cutoff for `doublet_enrichment`. This number is equivalent to the number of simulated
#' doublets identified as a nearest neighbor to the cell divided by the expected number given a random uniform distribution. Default is 1.
#' @param score_cutoff (numeric) The minimum cutoff for `doublet_score`, which represents the `-log10(binomial adjusted p-value)`. Default is -Inf. (disabled)
#' @param filter_ratio (numeric) The maximum ratio of predicted doublets to remove based on the number of pass-filter cells.
#'   For example, if there are 5000 cells, the maximum would be `filter_ratio * 5000^2 / (100000)` (which simplifies to `filter_ratio * 5000 * 0.05`).
#'   This `filter_ratio` allows you to apply a consistent filter across multiple different samples that may have different
#'   percentages of doublets because they were run with different cell loading concentrations.
#'   The higher the `filter_ratio`, the greater the number of cells potentially removed as doublets.
#' @param clear_doublet_data (logical) Remove all stale doublet data from project (UMAPs, doublet scores & enrichments). Default is TRUE.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @param ... Additional arguments passed to methods.
#' 
#' @return MarchRProject or MarchRDataset modified to have doublets removed from matrices/fragments/cell_metadata
#' 
#' @export
filter_doublets <- function(
  proj,
  enrich_cutoff = 1,
  score_cutoff = -Inf,
  filter_ratio = 1,
  clear_doublet_data = TRUE,
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  UseMethod("filter_doublets")
}

#' @export
filter_doublets.MarchRDataset <- function(
  proj,
  enrich_cutoff = 1,
  score_cutoff = -Inf,
  filter_ratio = 1,
  clear_doublet_data = TRUE,
  verbose = getOption("MarchR.verbose", FALSE)
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  if (!is.null(proj$filtered_doublets) && proj$filtered_doublets == TRUE) {
    warning("filter_doublets() has already been run on this dataset. Skipping...")
    return(proj)
  }

  if (is.null(proj$doublet_data) || is.null(proj$doublet_data$scores)) {
    rlang::abort("Doublet scores not found. Run add_doublet_scores() first.")
  }

  scores <- proj$doublet_data$scores
  if (verbose) {
    run <- .log_start("Doublet filtering", sprintf(
      "%s (%s)", .log_plural(nrow(scores), "cell"),
      .doublet_cutoffs(enrich_cutoff, score_cutoff, filter_ratio)
    ))
  }

  # Rank cells by enrichment so the most doublet-like cells are removed first up to the cap
  n <- nrow(scores)
  scores <- scores[order(scores$doublet_enrichment, decreasing = TRUE), , drop = FALSE]

  # ArchR-style threshold gates: only cells exceeding both cutoffs are candidates for removal
  if (!is.null(enrich_cutoff)) {
    scores <- scores[which(scores$doublet_enrichment >= enrich_cutoff), , drop = FALSE]
  }
  if (!is.null(score_cutoff)) {
    scores <- scores[which(scores$doublet_score >= score_cutoff), , drop = FALSE]
  }

  # ArchR caps removal count proportional to n^2, scaling with expected doublet rate at higher loading
  max_cap <- filter_ratio * n * (n / 1e+05)
  remove_cells <- if (n > 0) {
    rownames(head(scores, max_cap))
  } else {
    character(0)
  }
  n_remove <- length(remove_cells)

  if (n_remove > 0) {
    # Remove doublet cells from the primary assay, then propagate via align_cells to all assays/fragments
    before <- proj
    assay_name <- get_assay_names(proj)[1]
    mat <- proj$matrices[[assay_name]]
    proj$matrices[[assay_name]] <- mat[, !colnames(mat) %in% remove_cells, drop = FALSE]
    proj <- align_cells(proj, how = "intersect")
    proj <- .update_feature_totals(proj, before)

    # Metadata must be synced separately since align_cells only handles matrices and fragments
    proj$cell_metadata <- proj$cell_metadata[
      !rownames(proj$cell_metadata) %in% remove_cells, , drop = FALSE
    ]

    # Prevent accidental double-filtering by marking this dataset as already processed
    proj$filtered_doublets <- TRUE
  }

  if (clear_doublet_data) {
    proj$doublet_data <- NULL
  }

  if (verbose) {
    .log_finish(run, paste0(
      .doublet_removed(n_remove, n), if (clear_doublet_data) ", cleared doublet data"
    ))
  }
  return(proj)
}

#' @export
filter_doublets.MarchRProject <- function(
  proj,
  dataset_names = character(0),
  enrich_cutoff = 1,
  score_cutoff = -Inf,
  filter_ratio = 1,
  clear_doublet_data = TRUE,
  verbose = getOption("MarchR.verbose", FALSE)
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_is_character(dataset_names)
  dataset_names <- select_dataset_names(proj, dataset_names)

  # Counts the primary-assay matrix, which is the matrix the dataset method filters
  count_cells <- function(ds) {
    dataset <- proj$datasets[[ds]]
    if (length(dataset$matrices) == 0) 0L else ncol(dataset$matrices[[get_assay_names(dataset)[1]]])
  }
  if (verbose) {
    n_cells <- sum(purrr::map_int(dataset_names, count_cells))
    n_removed <- 0L
    n_processed <- 0L
    run <- .log_start("Doublet filtering", sprintf(
      "%s, %s (%s)", .log_plural(length(dataset_names), "dataset"), .log_plural(n_cells, "cell"),
      .doublet_cutoffs(enrich_cutoff, score_cutoff, filter_ratio)
    ))
  }

  for (ds in dataset_names) {
    already_filtered <- isTRUE(proj$datasets[[ds]]$filtered_doublets)
    if (verbose && already_filtered) .log_step(paste0(ds, ": already filtered, skipped"))
    t0 <- steady_clock_seconds_rcpp()
    if (verbose) n_before <- count_cells(ds)

    proj$datasets[[ds]] <- filter_doublets(
      proj$datasets[[ds]],
      enrich_cutoff = enrich_cutoff,
      score_cutoff = score_cutoff,
      filter_ratio = filter_ratio,
      clear_doublet_data = clear_doublet_data,
      verbose = FALSE
    )

    if (verbose && !already_filtered) {
      n_ds_removed <- n_before - count_cells(ds)
      n_removed <- n_removed + n_ds_removed
      n_processed <- n_processed + 1L
      .log_step(paste0(ds, ": ", .doublet_removed(n_ds_removed, n_before)), since = t0)
    }
  }

  if (verbose) {
    .log_finish(run, paste0(
      .doublet_removed(n_removed, n_cells),
      if (clear_doublet_data && n_processed > 0) ", cleared doublet data"
    ))
  }
  return(proj)
}

.doublet_cutoffs <- function(enrich_cutoff, score_cutoff, filter_ratio) {
  paste(c(
    if (!is.null(enrich_cutoff)) paste("enrichment >=", enrich_cutoff),
    if (!is.null(score_cutoff) && is.finite(score_cutoff)) paste("score >=", score_cutoff),
    paste("filter ratio", filter_ratio)
  ), collapse = ", ")
}

.doublet_removed <- function(k, n) {
  sprintf(
    "removed %s of %s (%s)", .log_count(k), .log_plural(n, "cell"),
    if (n > 0) sprintf("%.1f%%", 100 * k / n) else "0.0%"
  )
}

########################################################################
# add_doublet_umap() method definition
########################################################################
#' Store a simulated doublet UMAP coordinates on a dataset
#'
#' @param proj (MarchRProject or MarchRDataset)
#' @param umap_doublets (matrix or IterableMatrix) Simulated doublet UMAP with shape \code{(n_doublets x n_trials) x 2}.
#' @param dataset_names (character) Name of dataset(s) to store matrix on.
#' @param overwrite (logical) Overwrite existing entry. Default FALSE.
#' @param ... Additional arguments passed to methods.
#'
#' @return MarchRProject or MarchRDataset modified to include UMAP doublet embedding matrix
#' @export
add_doublet_umap <- function(proj, umap_doublets, ...) {
  UseMethod("add_doublet_umap")
}

#' @export
#' @rdname add_doublet_umap
add_doublet_umap.MarchRDataset <- function(
  proj,
  umap_doublets,
  overwrite = FALSE
) {
  assert_is_mat(umap_doublets)

  if (!overwrite && !is.null(proj$doublet_data$sim_umap)) {
    rlang::abort(
      "A Doublet UMAP already exists on dataset. Use overwrite = TRUE.",
    )
  }

  # Downstream plotting and accessors expect UMAP1/UMAP2 column names
  if (is.null(colnames(umap_doublets))) {
    colnames(umap_doublets) <- paste0("UMAP", seq_len(ncol(umap_doublets)))
  }

  if (is.null(proj$doublet_data)) proj$doublet_data <- list()
  proj$doublet_data$sim_umap <- data.frame(umap_doublets)
  return(proj)
}

#' @export
#' @rdname add_doublet_umap
add_doublet_umap.MarchRProject <- function(
  proj,
  umap_doublets,
  dataset_names = character(0),
  overwrite = FALSE
) {
  dataset_names <- select_dataset_names(proj, dataset_names)

  if (length(dataset_names) == 1) {
    proj$datasets[[dataset_names]] <- add_doublet_umap.MarchRDataset(
      proj$datasets[[dataset_names]],
      umap_doublets = umap_doublets,
      overwrite = overwrite
    )
  } else {
    # Split sim_umap rows by dataset via cell name matching
    dataset_cell_names <- purrr::map(proj$datasets[dataset_names], ~ cell_names(.x))
    for (dset in dataset_names) {
      cells_in_dset <- dataset_cell_names[[dset]]
      umap_doublets_in_dset <- umap_doublets[
        rownames(umap_doublets) %in% cells_in_dset, , drop = FALSE
      ]
      proj$datasets[[dset]] <- add_doublet_umap.MarchRDataset(
        proj$datasets[[dset]],
        umap_doublets = umap_doublets_in_dset,
        overwrite = overwrite
      )
    }
  }
  return(proj)
}

########################################################################
# get_doublet_umap() method definition
########################################################################

#' Retrieve simulated doublet UMAP from a dataset
#'
#' @param proj (MarchRProject or MarchRDataset)
#' @param dataset_name (character) For MarchRProject only.
#' @param ... Additional arguments passed to methods.
#'
#' @return UMAP doublet embedding matrix
#' @export
get_doublet_umap <- function(proj, ...) {
  UseMethod("get_doublet_umap")
}

#' @export
#' @rdname get_doublet_umap
get_doublet_umap.MarchRDataset <- function(
  proj
) {
  if (is.null(proj$doublet_data) || is.null(proj$doublet_data$sim_umap)) {
    rlang::abort("Doublet UMAP not found. Run add_doublet_scores() first.")
  }
  return(proj$doublet_data$sim_umap)
}

#' @export
#' @rdname get_doublet_umap
get_doublet_umap.MarchRProject <- function(
  proj,
  dataset_name = character(0)
) {
  dataset_name <- select_dataset_names(proj, dataset_name)
  assert_len(dataset_name, 1)

  get_doublet_umap.MarchRDataset(proj$datasets[[dataset_name]])
}

########################################################################
# remove_doublet_umap() method definition
########################################################################

#' Remove doublet_umap matrix from a dataset
#'
#' Called automatically by \code{filter_doublets} to remove stale doublet
#' embeddings from project after cells have been removed.
#'
#' @param proj (MarchRProject or MarchRDataset)
#' @param dataset_name (character) For MarchRProject only.
#' @param ... Additional arguments passed to methods.
#'
#' @return Modified MarchRDataset or MarchRProject without doublet UMAP matrix
#' @export
remove_doublet_umap <- function(proj, ...) {
  UseMethod("remove_doublet_umap")
}

#' @export
#' @rdname remove_doublet_umap
remove_doublet_umap.MarchRDataset <- function(
  proj
) {
  if (is.null(proj$doublet_data) || is.null(proj$doublet_data$sim_umap)) {
    rlang::abort("Doublet UMAP not found in specified dataset.")
  }
  proj$doublet_data$sim_umap <- NULL
  return(proj)
}

#' @export
#' @rdname remove_doublet_umap
remove_doublet_umap.MarchRProject <- function(
  proj,
  dataset_name = character(0)
) {
  dataset_name <- select_dataset_names(proj, dataset_name)

  proj$datasets[[dataset_name]] <- remove_doublet_umap.MarchRDataset(
    proj$datasets[[dataset_name]]
  )
  return(proj)
}
