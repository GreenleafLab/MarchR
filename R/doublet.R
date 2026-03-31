#################
# add_doublet_scores() method definition
#################

#' Add doublet clustering and scores to a MarchRProject
#' 
#' For a given Tile (ATAC) Matrix in each sample in the MarchRProject provided, this function will independently score and assign doublet information to each cell.
#' This allows for removing strong heterotypic doublet-based clusters downstream. A doublet results from a droplet that
#' contained two cells, causing the ATAC-seq data to be a mixture of the signal from each cell. 
#' 
#' @param x (MarchRDataset or MarchRProject)
#' @param assay_name (character) The name of the matrix/assay to perform operation on. If not provided,
#'   will use smart selection when only one assay is present.
#' @param dataset_names (character) For MarchRProject only. The name(s) of the dataset(s) containing input tile matrix.
#'   If not provided, will use smart selection when only one dataset is present.
#' 
#' @param n_doublets (numeric) Number of doublets to simulate from the total cells in the sample.
#' @param n_trials (numeric or NULL) Number of simulation trials (each producing \code{n_doublets} synthetic doublets).
#'   If \code{NULL} (default), calculated so total simulated doublets approximately 3x the number of cells.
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
#' @param umap_params (list) List of parameters to pass to the UMAP function if "UMAP" is designated to `knn_method`.
#'   See the function `umap` in the `uwot` package.
#'
#' @param k (numeric) The number of cells neighboring a stimulated doublet to be considered as putative doublets.
#' @param knn_method (character) The name of the dimensionality reduction method to be used for k-nearest neighbors calculation.
#'   This effects results in output columns: `doublet_enrichment` and `doublet_scores`
#'   Possible values are "UMAP" or "LSI". Default is "UMAP".
#' @param knn_algo (character) The name of the k-nearest neighbors algorithm to use. See `knn_hnsw` and `knn_annoy` in the `BPCells` package.
#'   Possible values are "hnsw" or "annoy". Default is "hnsw".
#' @param knn_params (list) A list of parameters to pass to the BPCells::knn_hnsw or BPCells::knn_annoy functions.
#' 
#' @param combine (logical) MarchRProject only. If TRUE, will combine matrices from `dataset_names` as replicates of the same experiment.
#'   Matricies must have the same `assay_name`. 
#' @param force (logical) Force through UMAP projection to scoring even if R^2 < 0.9 for re-projection of training data.
#'   This typically indicates a very homogenous population of cells, and is not recommended to continue. Default is FALSE. 
#' @param seed (integer) UMAP generation RNG seed
#' @param threads (integer) Number of threads for parallel computation. Passed `project_doublets`, `score_doublets`. Default is 1.
#' @param verbose (logical) Print progress messages. Default is FALSE.
#' @param ... Additional arguments passed to methods.
#'
#' @return MarchRDataset or MarchRProject with a \code{$doublet_data} slot added to each processed dataset.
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
#'   \item Simulates \code{n_doublets} per \code{n_trial} given input ATAC `features x cell` matrix
#'   \item Perform IterativeLSI with \code{n_iterations} to produce reduced `n_dimensions x cell` matrix
#'   \item Project the simulated doublets onto the 
#'   \item Score the simulated doublets based on KNN-cluster identification
#' }
#'#' @seealso `IterativeLSI()` `uwot::umap()` `BPCells::knn_hnsw()` `BPCells::knn_annoy()`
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
  k = 10,
  knn_method = c("UMAP", "LSI"),
  knn_algo = c("hnsw", "annoy"),
  knn_params = list(metric="euclidean"),
  force = FALSE,
  seed = 1,
  threads = 1L,
  verbose=FALSE,
  ...
) {
  UseMethod("add_doublet_scores")
}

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
  k = 10,
  knn_method = c("UMAP", "LSI"),
  knn_algo = c("hnsw", "annoy"),
  knn_params = list(metric="euclidean"),
  force = FALSE,
  seed = 1,
  threads = 1L,
  verbose=FALSE
) {
  assert_is_character(assay_name)
  assay_name <- select_assay_name(x, assay_name)
  input_mat <- x[[assay_name]]

  knn_method <- match.arg(knn_method)
  knn_algo <- match.arg(knn_algo)

  # Generate synthetic doublets by sampling and summing cell pairs from the input
  sim_doublets <- simulate_doublets(
    input_mat,
    n_doublets = n_doublets,
    n_trials = n_trials,
    sample_ratio = sample_ratio,
    verbose = verbose
  )
  on.exit(
    unlink(attr(sim_doublets, "tmp_dirs"), recursive = TRUE, expand = FALSE),
    add = TRUE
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
    force = force,
    seed = seed,
    threads = threads,
    verbose = verbose
 )
 
  # Quantify each cell's proximity to simulated doublets via KNN-based enrichment
  scores <- score_doublets(
    project_res,
    k = k,
    knn_method = knn_method,
    knn_algo = knn_algo,
    knn_params = knn_params,
    verbose = verbose
  )

  # Store all doublet inference artifacts in a single $doublet_data slot
  x$doublet_data <- list(
    scores    = scores,
    cell_umap = if (!is.null(project_res$umap_cells))    as.data.frame(project_res$umap_cells)    else NULL,
    sim_umap  = if (!is.null(project_res$umap_doublets)) as.data.frame(project_res$umap_doublets) else NULL,
    lsi_cells = project_res$lsi_cells
  )

  return(x)
}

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
  k = 10,
  knn_method = c("UMAP", "LSI"),
  knn_algo = c("hnsw", "annoy"),
  knn_params = list(metric="euclidean"),
  combine = FALSE,
  force = FALSE,
  seed = 1,
  threads = 1L,
  verbose=FALSE
) {
  assert_is_character(assay_name)
  assert_is_character(dataset_names)
  dataset_names <- select_dataset_names(x, dataset_names)
  assay_name <- select_assay_name(x, assay_name)

  knn_method <- match.arg(knn_method)
  knn_algo <- match.arg(knn_algo)

  # Replicates must be merged before doublet scoring so cross-sample doublets are detectable
  if (combine && length(dataset_names) > 1) {
    log_progress(sprintf(
      "Processing dataset(s): %s as replicates",
      paste(dataset_names, collapse = ", ")
    ))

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
      k = k,
      knn_method = knn_method,
      knn_algo = knn_algo,
      knn_params = knn_params,
      force = force,
      seed = seed,
      threads = threads,
      verbose = verbose
    )
  } else {
    n_datasets <- length(dataset_names)
    # TODO parallelize this (based on threads)
    for (i in seq_along(dataset_names)) {
      ds <- dataset_names[i]
      log_progress(sprintf(
        "Processing dataset %d of %d: %s",
        i, n_datasets, ds
      ))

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
        k = k,
        knn_method = knn_method,
        knn_algo = knn_algo,
        knn_params = knn_params,
        force = force,
        seed = seed,
        threads = threads,
        verbose = verbose
      )
    }
  }

  return(x)
}

#################
# simulate_doublets() method definition
#################

#' Generate matrix of simulated doublets
#' 
#' Generate a matrix of simulated doublets from a non-normalized `(features x cells)` matrix.
#' Down-sampled cell pairs from input matrix are summed to produce synthetic doublets.
#' 
#' @param mat (IterableMatrix) Input matrix to generate simulated doublets from
#' @param n_doublets (numeric) Number of doublets to simulate
#' @param n_trials (numeric or NULL) Number of simulation trials. If \code{NULL} (default), calculated so total simulated doublets approximately 3x the number of cells.
#' @param sample_ratio (numeric) Fraction of non-zero entries to keep from each cell before doublet simulation (downsample)
#' @param verbose (logical) Print progress messages. Default is FALSE.
#' @returns an IterableMatrix of simulated doublets with dimensions `(features x (n_doublets x n_cells))`
#' @export
simulate_doublets <- function(
  mat,
  n_doublets = 1000,
  n_trials = NULL,
  sample_ratio = 0.5,
  verbose = FALSE,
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
  verbose = FALSE
) {
  assert_greater_than_zero(n_doublets)
  assert_greater_than_zero(sample_ratio)
  assert_is_mat(mat)
  n_cells <- ncol(mat)

  if (is.null(n_trials)) {
    n_trials <- max(ceiling(3 * n_cells / n_doublets), 1L)
  } else {
    assert_greater_than_zero(n_trials)
  }

  if (verbose) {
    log_progress(sprintf(
      "Simulating %d synthetic doublets (%d doublets x %d trials)",
      n_doublets * n_trials, n_doublets, n_trials
    ))
  }

  # Downsample matrix by zeroing out `1 - sample-ratio` of non-zero entries
  .sampledMatrix <- function(mat_dgc, sample_ratio) {
    total <- length(mat_dgc@x)
    sample_to <- floor(total * (1 - sample_ratio))
    mat_dgc@x[sample(seq_len(total), sample_to)] <- 0
    Matrix::drop0(mat_dgc)
  }

  # Materialize the full matrix once for fast in-memory column subsetting.
  # Still very inefficient (TODO: Addition in BPCells needed)
  mat_dgc <- as(convert_matrix_type(mat, type = "uint32_t"), "dgCMatrix")

  # Batch trials to periodically flush to disk, preventing memory buildup from many sparse matrices
  flush_every <- min(10L, n_trials)
  trial_batches <- split(seq_len(n_trials), ceiling(seq_len(n_trials) / flush_every))
  tmp_dirs <- character(0)
  flushed <- lapply(trial_batches, function(batch_trials) {
    if (verbose) {
      log_progress(sprintf(
        " Doublet Simulation trials %d-%d of %d",
        min(batch_trials), max(batch_trials), n_trials
      ))
    }

    # Each trial samples random cell pairs, downsamples their counts, and sums to create synthetic doublets
    batch_results <- lapply(batch_trials, function(trial) {
      idx1 <- sample(n_cells, n_doublets, replace = TRUE)
      idx2 <- sample(n_cells, n_doublets, replace = TRUE)
      .sampledMatrix(mat_dgc[, idx1], sample_ratio) +
      .sampledMatrix(mat_dgc[, idx2], sample_ratio)
    })

    combined_batch <- do.call(cbind, batch_results)
    combined_batch@x <- as.integer(combined_batch@x)
    tmp_dir <- tempfile("doublet_sim_")
    result <- write_matrix_dir(combined_batch, tmp_dir)
    tmp_dirs <<- c(tmp_dirs, tmp_dir)
    result
  })

  sim_doublets <- do.call(cbind, flushed)

  rm(mat_dgc, flushed)
  attr(sim_doublets, "tmp_dirs") <- tmp_dirs

  # Concatenated disk-backed matrix of all synthetic doublets across trials
  return(sim_doublets)
}

#' Fit UMAP on cell LSI embedding and validate projection
#' 
#' Fit a UMAP model on IterativeLSI reduced dimension of `(features x cells)` matrix.
#' If correlation of UMAP projection is below \code{min_corr_threshold}, indicates little heterogeneity in sample and inaccurate doublet calling, function returns NULL.
#' If \code{force} is TRUE, returns the model even when minimum correlation threshold is unmet (not recommended)
#' 
#' @param lsi_cells (IterableMatrix) LSI Reduced dimension matrix of `cells x n_dimensions`
#' @param umap_params (list) Additional UMAP arguments to pass to \code{uwot::umap}
#' @param min_corr_threshold (numeric) Minimum acceptable Pearson R^2 for UMAP re-projection. ArchR default is 0.9.
#' @param force (logical) If TRUE, return the model even when R^2 < \code{min_corr_threshold}
#' @param seed (integer) RNG seed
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
  seed = 1,
  verbose = FALSE
) {
  if (verbose) {
    log_progress("Running UMAP fitting on LSI matrix")
  }

  set.seed(seed)

  umap_defaults <- list(
    X = as.matrix(lsi_cells),
    n_neighbors  = 40,
    min_dist     = 0.4,
    metric       = "euclidean",
    ret_nn       = TRUE,
    ret_model    = TRUE,
    verbose      = verbose
  )
  umap_args <- modifyList(umap_defaults, umap_params)
  umap_model <- do.call(uwot::umap, umap_args)
  umap_cells <- umap_model$embedding

  if (verbose) {
    log_progress("Validating re-projection Pearson correlation")
  }
  umap_reprojected <- uwot::umap_transform(
    as.matrix(lsi_cells),
    umap_model,
    verbose = verbose
  )

  corr_projection <- c(
    dim1 = cor(umap_cells[, 1], umap_reprojected[, 1]),
    dim2 = cor(umap_cells[, 2], umap_reprojected[, 2])
  )
  R_squared = round(mean(corr_projection)^2, 5)
  projection_ok <- R_squared >= min_corr_threshold

  if (!projection_ok) {
    log_progress(sprintf("Projection R^2 is below minimum threshold: R^2 = %.4f, min = %.2f. Population may be too homogeneous for reliable doublet scoring.",
                                R_squared, min_corr_threshold))
    if (force) {
      warning(" Proceeding anyway (force = TRUE).")
    } else {
      warning(" Returning NULL UMAP model. Use force = TRUE to override.")
      return(NULL)
    }
  }

  log_progress(sprintf("UMAP Re-projection Correlation: R^2 = %.3f", R_squared))

  return(umap_model)
}

#################
# project_doublets() method definition
#################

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
#' @param umap_params (list) List of parameters to pass to the UMAP function if "UMAP" is designated to `knn_method`.
#'   See the function `umap` in the `uwot` package.
#' @param force (logical) Return UMAP models regardless of correlation threshold. 
#' @param seed (integer) UMAP RNG seed
#' @param threads (integer) Number of threads for parallel computation. Default is 1.
#' @param verbose (logical) Print progress messages. Default FALSE.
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
  force = FALSE,
  seed = 1,
  threads = 1L,
  verbose= FALSE,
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
  force = FALSE,
  seed = 1,
  threads = 1L,
  verbose= FALSE
) {
  assert_is_mat(mat)
  assert_is_mat(sim_doublets)

  if (verbose) log_progress("Running Iterative LSI on input matrix")

  # Compute IterativeLSI given input matrix
  # ArchR defaults to LSIMethod = 1 (tf-logidf) for doublet inference
  lsi_result <- IterativeLSI(
    mat,
    n_iterations = n_iterations,
    n_dimensions = n_dimensions,
    corr_cutoff = corr_cutoff,
    scale_dims = scale_dims,
    lsi_method = lsi_method,
    binarize = binarize,
    threads = threads,
    verbose = verbose
  )

  # Extract the fitted LSI model to re-project simulated doublets into the same space
  lsi_dimred <- lsi_result$dim_reduction
  lsi_cells <- lsi_result$cell_embeddings

  if (verbose) log_progress("Projecting simulated doublets on LSI space")
  lsi_doublets <- project(
    lsi_dimred,
    sim_doublets,
    threads = threads
  )

  # UMAP provides a 2D space where doublet proximity is more interpretable than high-dim LSI
  umap_model <- .run_umap_projections(
    lsi_cells = lsi_cells,
    umap_params = umap_params,
    min_corr_threshold = 0.9,
    force = force,
    verbose = verbose
  )

  if (!is.null(umap_model)) {
    umap_cells <- umap_model$embedding

    # Project simulated doublets into the fitted UMAP space
    if (verbose) log_progress("Projecting simulated doublets on UMAP space")

    umap_doublets <- uwot::umap_transform(
      as.matrix(lsi_doublets),
      umap_model,
      verbose = verbose
    )
    colnames(umap_cells) <- c("UMAP1", "UMAP2")
    colnames(umap_doublets) <- c("UMAP1", "UMAP2")
  } else {
    umap_cells <- NULL
    umap_doublets <- NULL
  }

  list(
    lsi_cells = lsi_cells,
    lsi_doublets = lsi_doublets,
    umap_cells = umap_cells,
    umap_doublets = umap_doublets
  )
}

#################
# score_doublets() method definition
#################

#' Score cells based on their proximity to simulated doublets using k-nearest neighbors algorithms
#'
#' For each real cell, compute the fraction of its k-nearest neighbors in a
#' combined (cells + simulated doublets) embedding that are simulated doublets,
#' then normalise to an enrichment score relative to the expected fraction
#'
#' @param project_res (list) Named list containing reduced dimension projection results returned by \code{project_doublets}.
#' @param k (numeric) The number of cells neighboring a stimulated doublet to be considered as putative doublets.
#' @param knn_method (character) The name of the dimensionality reduction method to use for k-nearest neighbors calculation and scoring.
#'   Possible values are "UMAP" or "LSI". Default and recommended is "UMAP".
#' @param knn_algo (character) The name of the k-nearest neighbors algorithm to use. See `knn_hnsw` and `knn_annoy` in the `BPCells` package.
#'   Possible values are "hnsw" or "annoy". Default is "hnsw".
#' @param knn_params (list) A list of parameters to pass to the BPCells::knn_hnsw or BPCells::knn_annoy functions.
#' @param verbose (logical) Default FALSE.
#'
#' @return A list with one row per real cell:
#'   \describe{
#'     \item{doublet_score}{log10(doublet_enrichment + 1) - primary scalar score}
#'     \item{doublet_enrichment}{observed / expected doublet neighbor fraction}
#'   }
#' @export
score_doublets <- function(
  project_res,
  k = 10,
  knn_method = c("UMAP", "LSI"),
  knn_algo  = c("hnsw", "annoy"),
  knn_params = list(metric = "euclidean"),
  verbose = FALSE,
  ...
) {
  UseMethod("score_doublets")
}

#' @export
score_doublets.default <- function(
  project_res,
  k = 10,
  knn_method = c("UMAP", "LSI"),
  knn_algo  = c("hnsw", "annoy"),
  knn_params = list(metric = "euclidean"),
  verbose = FALSE
) {

  .run_knn <- function(cells_embed, doublets_embed, k, algo, params) {

    rownames(cells_embed) <- NULL
    rownames(doublets_embed) <- NULL

    n_cells <- nrow(cells_embed)

    # Match ArchR: data = real cells, query = simulated doublets.
    # For each simulated doublet, find its k nearest real cells, then tabulate
    # how many times each real cell appears as a neighbor across all doublets.
    args <- list()
    knn_doub <- switch(algo,
      hnsw = {
        args$data <- cells_embed
        args$query <- doublets_embed
        args$k <- k
        args$ef <- max(k * 2, 50L)
        args <- modifyList(args, params)
        do.call(knn_hnsw, args)
      },
      annoy = {
        args$data <- cells_embed
        args$query <- doublets_embed
        args$k <- k
        args <- modifyList(args, params)
        do.call(knn_annoy, args)
      }
    )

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

  knn_method <- match.arg(knn_method)
  knn_algo <- match.arg(knn_algo)

  lsi_cells <- as.matrix(project_res$lsi_cells)
  lsi_doublets <- as.matrix(project_res$lsi_doublets)

  # Fall back to LSI space when UMAP projection failed (NULL model) or user explicitly chose LSI
  if (knn_method == "LSI" || (is.null(project_res$umap_cells))) {
    # Use higher-dimensional LSI embedding for KNN doublet scoring
    if (verbose) log_progress("Compute doublet scores and enrichments from LSI")
    scores <- .run_knn(
      cells_embed = lsi_cells,
      doublets_embed = lsi_doublets,
      k = k,
      algo = knn_algo,
      params = knn_params
    )

    cell_ids <- rownames(lsi_cells)
  } else {
    umap_cells <- as.matrix(project_res$umap_cells)
    umap_doublets <- as.matrix(project_res$umap_doublets)

    # UMAP preserves local structure, making KNN doublet detection more sensitive
    if (verbose) log_progress("Compute doublet scores and enrichments from UMAP")
    scores <- .run_knn(
      cells_embed = umap_cells,
      doublets_embed = umap_doublets,
      k = k,
      algo = knn_algo,
      params = knn_params
    )

    cell_ids <- rownames(umap_cells)
  }

  # BPCells knn_hnsw strips rownames from results, so restore cell IDs for downstream joins
  rownames(scores) <- cell_ids

  return(scores)
}

#################
# filter_doublets() method definition
#################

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
#' @param verbose (logical) Print progress messages. Default is FALSE.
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
  verbose=FALSE,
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
  verbose=FALSE
) {
  if (!is.null(proj$filtered_doublets) && proj$filtered_doublets == TRUE) {
    warning("filter_doublets() has already been run on this dataset. Skipping...")
    return(proj)
  }

  if (is.null(proj$doublet_data) || is.null(proj$doublet_data$scores)) {
    rlang::abort("Doublet scores not found. Run add_doublet_scores() first.")
  }

  scores <- proj$doublet_data$scores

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

  if (n_remove == 0) {
    if (verbose) log_progress("Doublet filtering has removed no cells.")

  } else {
    if (verbose) {
      log_progress(sprintf(
        "Filtering %d doublets from %d cells (%.1f%%)",
        n_remove, n, (100 * n_remove / n)
      ))
    }
    # Remove doublet cells from the primary assay, then propagate via align_cells to all assays/fragments
    assay_name <- get_assay_names(proj)[1]
    mat <- proj$matrices[[assay_name]]
    proj$matrices[[assay_name]] <- mat[, !colnames(mat) %in% remove_cells, drop = FALSE]
    proj <- align_cells(proj, how = "intersect")

    # Metadata must be synced separately since align_cells only handles matrices and fragments
    proj$cell_metadata <- proj$cell_metadata[
      !rownames(proj$cell_metadata) %in% remove_cells, , drop = FALSE
    ]

    # Prevent accidental double-filtering by marking this dataset as already processed
    proj$filtered_doublets <- TRUE
    if (verbose) log_progress("Dataset successfully filtered.")
  }

  if (clear_doublet_data) {
    if (verbose) log_progress("Removing stale doublet data")
    proj$doublet_data <- NULL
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
  verbose=FALSE
) {
  assert_is_character(dataset_names)
  dataset_names <- select_dataset_names(proj, dataset_names)

  if (verbose) message(sprintf(
    "Filtering doublets in %d dataset(s): %s",
    length(dataset_names),
    paste(dataset_names, collapse = ", ")
  ))

  for (ds in dataset_names) {
    if (verbose) log_progress(sprintf(
      "filtering dataset: %s.",
      ds
    ))

    proj$datasets[[ds]] <- filter_doublets(
      proj$datasets[[ds]],
      enrich_cutoff = enrich_cutoff,
      score_cutoff = score_cutoff,
      filter_ratio = filter_ratio,
      clear_doublet_data = clear_doublet_data,
      verbose = verbose
    )

    if (verbose) log_progress("doublet filtering complete.")
  }
  return(proj)
}

#################
# Doublet MarchRProject Storage
#################

#' All doublet inference artifacts are stored together in \code{$doublet_data} on each MarchRDataset.
#' This slot is a named list containing: \code{scores} (per-cell scores data.frame), \code{cell_umap}
#' (cell UMAP embedding), \code{sim_umap} (simulated doublet UMAP embedding), and \code{lsi_cells}
#' (LSI cell embedding matrix for downstream iteration).
#' The simulated doublet UMAP (\code{sim_umap}) cannot be stored in \code{cell_metadata} because its
#' row count differs from the number of real cells (n_doublets x n_trials rows).
#' Convenience accessors \code{get_doublet_umap()}, \code{add_doublet_umap()}, and \code{remove_doublet_umap()}
#' operate on \code{$doublet_data$sim_umap}. The entire slot is freed by \code{proj$doublet_data <- NULL}.

#################
# add_doublet_umap() method definition
#################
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

#################
# get_doublet_umap() method definition
#################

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

#################
# remove_doublet_umap() method definition
#################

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

#################
# Plotting functions for Doublet Inference
#################

# Assign a 2D KDE density value to each input point.
# Uses MASS::kde2d on an n x n grid, then does a nearest-grid-cell lookup.
# This mirrors ArchR's per-point density colouring for the sim-doublet overlay.
#
# @param x,y   Numeric vectors of coordinates
# @param n     Grid resolution for MASS::kde2d (higher = smoother but slower)
# @return      Numeric vector, one density value per point
# @noRd
.kde2d_point_density <- function(x, y, n = 100L, density_max = 0.95) {
  dens <- MASS::kde2d(x, y, n = n)
  ix   <- pmin(pmax(findInterval(x, dens$x), 1L), length(dens$x) - 1L)
  iy   <- pmin(pmax(findInterval(y, dens$y), 1L), length(dens$y) - 1L)
  d    <- dens$z[cbind(ix, iy)]
  cap  <- quantile(unique(d), density_max)
  pmin(d, cap)
}

#' Doublet UMAP Plotting Function
#' 
#' Plotting cell UMAP colored by doublet enrichment, score, or density to match ArchR
#' Must be run after add_doublet_scores() and before filter_doublets()
#' Utilizes BPCells::plot_embedding
#' 
#' @param proj (MarchRDataset or MarchRProject)
#' @param dataset_name (character) For MarchRProject only.
#' @param plot (character) doublet score type(s) to plot as `plot_embeddings` sources
#'   One or more of ("enrichment", "score", "density"). Default plots all panels.
#'   Note: "density" requires \code{$doublet_data$sim_umap} to be present (populated by \code{add_doublet_scores()}).
#' @param plot_params (list) Overwrite plotting params for `plot_embeddings`. See `BPCells` reference for more information.
#' @param verbose (logical) Print progress messages. Default is FALSE.
#' @param ... Additional arguments passed to methods.
#' @return ggplot object plotting doublet UMAP
#' @export
plot_doublet_scores <- function(proj, ...) {
  UseMethod("plot_doublet_scores")
}

#' @export
#' @rdname plot_doublet_scores
plot_doublet_scores.MarchRDataset <- function(
  proj,
  plot = c("enrichment", "score", "density"),
  plot_params = list(),
  verbose = FALSE
) {
  plot <- match.arg(plot, several.ok = TRUE)

  if (is.null(proj$doublet_data) || is.null(proj$doublet_data$scores)) {
    rlang::abort("Doublet data not found. Run add_doublet_scores() first.")
  }

  # Default params to match ArchR as closely as possible
  default_params <- list(
    quantile_range  = c(0.00, 0.95),
    colors_continuous = c("grey", "#FB8861FF", "#B63679FF", "#51127CFF", "#000004FF"), # ArchR greyMagma
    legend_continuous = "quantile",
    rasterize = FALSE
  )
  plot_params <- modifyList(default_params, plot_params)

  scores    <- proj$doublet_data$scores
  cell_umap <- proj$doublet_data$cell_umap

  if (is.null(cell_umap)) {
    rlang::abort("Cell UMAP not found in doublet_data (UMAP projection may have failed). Cannot plot.")
  }

  umap_cells <- as.matrix(cell_umap[, c("UMAP1", "UMAP2")])
  rownames(umap_cells) <- NULL

  # Could run plot_embedding that wraps plots itself, but minimizes customizability
  panels <- list()
  if ("enrichment" %in% plot) {
    panels$enrichment <- do.call(plot_embedding,
      c(list(
        source = scores,
        embedding = umap_cells,
        features = "doublet_enrichment"),
        plot_params
      )) + ggplot2::ggtitle("Doublet Enrichment")
  }
  if ("score" %in% plot) {
    panels$score <- do.call(plot_embedding,
      c(list(
        source = scores,
        embedding = umap_cells,
        features = "doublet_score"),
        plot_params
      )) + ggplot2::ggtitle("Doublet Score [-log10(P-adj)]")
  }
  if ("density" %in% plot) {
    sim_umap <- proj$doublet_data$sim_umap
    if (is.null(sim_umap)) {
      warning("'density' panel skipped: sim_umap not found in doublet_data. Ensure add_doublet_scores() was run before filter_doublets().")
    } else if (!requireNamespace("MASS", quietly = TRUE)) {
      warning("'density' panel skipped: package 'MASS' is required. Install it with install.packages('MASS').")
    } else {
      sim_mat <- as.matrix(sim_umap[, c("UMAP1", "UMAP2")])

      # Compute per-point 2D kernel density of simulated doublet positions.
      # Matches ArchR: each simulated doublet point is coloured by its local density,
      # revealing where doublets concentrate (between singlet clusters).
      sim_density <- .kde2d_point_density(sim_mat[, 1L], sim_mat[, 2L])

      sim_df <- data.frame(
        UMAP1   = sim_mat[, 1L],
        UMAP2   = sim_mat[, 2L],
        density = sim_density
      )
      # Render low-density points first so high-density points sit on top
      sim_df <- sim_df[order(sim_df$density), ]

      panels$density <- ggplot2::ggplot() +
        # Real cells as grey background
        ggplot2::geom_point(
          data   = as.data.frame(umap_cells),
          ggplot2::aes(x = UMAP1, y = UMAP2),
          colour = "grey85", size = 0.3, alpha = 0.6
        ) +
        # Simulated doublets coloured by local density (ArchR solarExtra palette)
        ggplot2::geom_point(
          data = sim_df,
          ggplot2::aes(x = UMAP1, y = UMAP2, colour = density),
          size = 0.5, alpha = 0.8
        ) +
        ggplot2::scale_colour_gradientn(
          colours = c("grey", "#FB8861FF", "#B63679FF", "#51127CFF", "#000004FF"), # ArchR greyMagma
          name    = "Density"
        ) +
        ggplot2::ggtitle("Simulated Doublet Density") +
        ggplot2::theme_bw(base_size = 11) +
        ggplot2::theme(axis.title = ggplot2::element_blank())
    }
  }

  if (length(panels) == 1) {
    return(panels[[1]])
  } else {
    if (!requireNamespace("patchwork", quietly = TRUE)) return(panels)
    patchwork::wrap_plots(panels, ncol=length(panels))
  }
}

#' @export
#' @rdname plot_doublet_scores
plot_doublet_scores.MarchRProject <- function(
  proj,
  dataset_name = character(0),
  plot = c("enrichment", "score", "density"),
  plot_params = list(),
  verbose = FALSE
) {
  dataset_name <- select_dataset_name(proj, dataset_name)

  plot_doublet_scores(
    proj$datasets[[dataset_name]],
    plot = plot,
    plot_params = plot_params,
    verbose = verbose
  )
}
