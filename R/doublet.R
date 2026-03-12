########################################################################
# add_doublet_scores() method definition
########################################################################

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
#' @param n_trials (numeric) Number of times to simulate `n_doublets` per sample.
#' @param sample_ratio (numeric) Downsample of non-zero input matrix entries to run simulation on.
#' 
#' @param n_dimensions (numeric) Number of dimensions in LSI DimReduction model.
#' @param n_iterations (numeric) Number of LSI iterations to run.
#' @param lsi_method (integer or character) Method for TF-IDF normalization. Default is 1 (tf-logidf) to match ArchR doublet inference.
#'   See `IterativeLSI()` for details.
#' @param corr_cutoff (numeric) Numeric filter for the correlation of a PC to the sequencing depth.  If the PC has a correlation that is greater or equal to
#' the corr_cutoff, it will be excluded from the final matrix.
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
#' @return named list of doublet information generated from input matrix.
#'   For MarchRProject input, returns doublet information appended
#'   \enumerate{
#'     \item doublet_scores - significance (\code{-log10(binomial adjusted p-value)} of simulated doublets nearby each single cell compared to uniform distribution)
#'     \item doublet_enrichment - enrichment of simulated doublets nearby each single cell compared to uniform distribution
#'     \item UMAP1, UMAP2 - columns correlating to the cell UMAP embedding
#'     \item doublet_umap - simulated doublets UMAP embedding
#'   }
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
  n_trials = 5,
  sample_ratio = 0.5,
  n_dimensions = 30L,
  n_iterations = 2,
  lsi_method = 1,
  corr_cutoff = 0.75,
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
  n_trials = 5,
  sample_ratio = 0.5,
  n_dimensions = 30L,
  n_iterations = 2,
  lsi_method = 1,
  corr_cutoff = 0.75,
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

  # Simulate doublets given input matrix
  sim_doublets <- simulate_doublets(
    input_mat,
    n_doublets = n_doublets,
    n_trials = n_trials,
    sample_ratio = sample_ratio,
    verbose = verbose
  )
  gc()

  # Project doublets in LSI and UMAP spaces
  project_res <- project_doublets(
    input_mat,
    sim_doublets,
    n_dimensions = n_dimensions,
    n_iterations = n_iterations,
    lsi_method = lsi_method,
    corr_cutoff = corr_cutoff,
    umap_params = umap_params,
    force = force,
    seed = seed,
    threads = threads,
    verbose = verbose
 )
 
  # Score Doublets
  scores <- score_doublets(
    project_res,
    k = k,
    knn_method = knn_method,
    knn_algo = knn_algo,
    knn_params = knn_params,
    verbose = verbose
  )

  # Store Doublet Scores and Cell UMAP as cell metadata
  new_metadata <- cbind(project_res$umap_cells, scores) %>% as.data.frame()
  for (col in colnames(new_metadata)) {
    x <- add_cell_metadata_col(
      x,
      values = new_metadata[[col]],
      col_name = col,
      overwrite = TRUE
    )
  }

  # Add Doublet UMAP matrix to dataset
  x <- add_doublet_umap(
    x,
    umap_doublets = project_res$umap_doublets,
    overwrite = TRUE
  )

  # Add separate doublet LSI dimension reduction object
  x$doublet_lsi <- project_res$lsi_dimred

  return(x)
}

#' @export
add_doublet_scores.MarchRProject <- function(
  x,
  assay_name = character(0),
  dataset_names = character(0),
  n_doublets = 1000,
  n_trials = 5,
  sample_ratio = 0.5,
  n_dimensions = 30L,
  n_iterations = 2,
  lsi_method = 1,
  corr_cutoff = 0.75,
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

  # Split scoring process depending on if samples are replicates
  if (combine && length(dataset_names) > 1) {
    if (verbose) {
      log_progress(sprintf(
        "Processing dataset(s): %s as replicates",
        paste(dataset_names, collapse = ", ")
      ))
    }

    input_mats <- lapply(seq_along(dataset_names), function(i) {
      ds <- dataset_names[i]
      mat <- get_matrix(x, assay_name = assay_name, dataset_name = ds)
      colnames(mat) <- paste0(colnames(mat), "_", ds)
      mat
    })
    input_mat <- do.call(cbind, input_mats)
    new_dataset_name <- paste(dataset_names, collapse = "_")

    # Add new dataset with combined replicates    
    x <- add_matrix(
      x,
      input_mat,
      dataset_name = new_dataset_name,
      mat_name = assay_name,
      overwrite = TRUE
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
      corr_cutoff = corr_cutoff,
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
      if (verbose) {
        log_progress(sprintf(
          "Processing dataset %d of %d: %s",
          i, n_datasets, ds
        ))
      }
      x$datasets[[ds]] <- add_doublet_scores(
        x$datasets[[ds]],
        assay_name = assay_name,
        n_doublets = n_doublets,
        n_trials = n_trials,
        sample_ratio = sample_ratio,
        n_dimensions = n_dimensions,
        n_iterations = n_iterations,
        lsi_method = lsi_method,
        corr_cutoff = corr_cutoff,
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

########################################################################
# simulate_doublets() method definition
########################################################################

#' Generate matrix of simulated doublets
#' 
#' Generate a matrix of simulated doublets from a non-normalized `(features x cells)` matrix.
#' Down-sampled cell pairs from input matrix are summed to produce synthetic doublets.
#' 
#' @param mat (IterableMatrix) Input matrix to generate simulated doublets from
#' @param n_doublets (numeric) Number of doublets to simulate
#' @param n_trials (numeric) Number of times to simulate n_cells (number of cells in sample) doublets (un-scaled to number of cells)
#' @param sample_ratio (numeric) Fraction of non-zero entries to keep from each cell before doublet simulation (downsample)
#' @param verbose (logical) Print progress messages. Default is FALSE.
#' @returns an IterableMatrix of simulated doublets with dimensions `(features x (n_doublets x n_cells))`
#' @export
simulate_doublets <- function(
  mat,
  n_doublets = 1000,
  n_trials = 5,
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
  n_trials = 5,
  sample_ratio = 0.5,
  verbose = FALSE
) {
  assert_greater_than_zero(n_doublets)
  assert_greater_than_zero(n_trials)
  assert_greater_than_zero(sample_ratio)
  assert_is_mat(mat)
  n_cells <- ncol(mat)

  # Scale number of trials by cell count to match ArchR:
  # n_trials <- n_trials * max(floor(n_cells / n_doublets), 1L)
  n_trials <- 25

  # Hardcode N-Trials for testing

  if (verbose) {
    log_progress(sprintf(
      "Simulating %d synthetic doublets (%d doublets x %d trials)",
      n_doublets * n_trials, n_doublets, n_trials
    ))
  }

  # Downsample a dgCMatrix by zeroing out exactly (1 - sample_ratio) of non-zero
  # entries. Matches ArchR's .sampleSparseMat which selects an exact count to
  # zero out.
  .sampledMatrix <- function(mat_dgc, sample_ratio) {
    total <- length(mat_dgc@x)
    sample_to <- floor(total * (1 - sample_ratio))
    mat_dgc@x[sample(seq_len(total), sample_to)] <- 0
    Matrix::drop0(mat_dgc)
  }

  # Estimate dgCMatrix memory before allocating to avoid OOM kills that crash R session
  nnz <- BPCells::matrix_stats(mat, row_stats = "none", col_stats = "nonzero")$col_stats
  est_nnz <- sum(nnz)
  est_bytes <- est_nnz * 12 + n_cells * 4
  avail_bytes <- as.numeric(system("awk '/MemAvailable/{print $2}' /proc/meminfo", intern = TRUE)) * 1024
  # Leave a 2x safety margin for intermediate copies during simulation
  if (!is.na(avail_bytes) && est_bytes * 2 > avail_bytes) {
    est_gb <- round(est_bytes / 1e9, 1)
    avail_gb <- round(avail_bytes / 1e9, 1)
    stop(sprintf(
      paste0(
        "Estimated dgCMatrix size (%.1f GB, %s non-zero entries) would exceed ",
        "available memory (%.1f GB) with safety margin. Consider reducing the ",
        "number of cells or features before doublet simulation."
      ),
      est_gb, format(est_nnz, big.mark = ","), avail_gb
    ))
  }

  # Materialize the full matrix once for fast in-memory column subsetting.
  mat_dgc <- as(convert_matrix_type(mat, type = "uint32_t"), "dgCMatrix")

  if (verbose) {
    est_gb <- round(est_bytes / 1e9, 2)
    log_progress(sprintf(
      "Input matrix materialized as dgCMatrix (~%.2f GB, %s non-zero entries)",
      est_gb, format(est_nnz, big.mark = ",")
    ))
  }

  # Accumulate trials in-memory and batch-flush to disk every `flush_every`
  # trials. This balances write overhead against peak memory:
  #   peak ≈ dgCMatrix + flush_every × (n_doublets × n_features) sparse matrices
  flush_every <- min(5L, n_trials)
  batch <- vector("list", flush_every)
  flushed <- list()
  batch_idx <- 0L

  for (trial in seq_len(n_trials)) {
    if (verbose) {
      log_progress(sprintf(
        " Doublet Simulation %d of %d", trial, n_trials
      ))
    }

    idx1 <- sample(n_cells, n_doublets, replace = TRUE)
    idx2 <- sample(n_cells, n_doublets, replace = TRUE)

    simulated <- .sampledMatrix(mat_dgc[, idx1], sample_ratio) +
                 .sampledMatrix(mat_dgc[, idx2], sample_ratio)

    batch_idx <- batch_idx + 1L
    batch[[batch_idx]] <- simulated

    # Flush batch to disk when full or on the last trial
    if (batch_idx == flush_every || trial == n_trials) {
      combined_batch <- do.call(cbind, batch[seq_len(batch_idx)])
      tmp_dir <- tempfile("doublet_sim_")
      flushed[[length(flushed) + 1L]] <- BPCells::write_matrix_dir(
        convert_matrix_type(as(combined_batch, "IterableMatrix"), type = "uint32_t"),
        tmp_dir
      )
      batch_idx <- 0L
      gc()
    }
  }

  sim_doublets <- do.call(cbind, flushed)

  # Free the source dgCMatrix now that all trials are on disk
  rm(mat_dgc, batch, flushed); gc()

  # Result is (features x (n_doublets x n_trials))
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
  
  if (verbose) {
    log_progress(sprintf("Re-projection Correlation: R^2 = %.3f", R_squared))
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
#'     \item{lsi_cells}{Dense matrix, cells × dims}
#'     \item{lsi_doublets}{Dense matrix, simulated_doublets × dims}
#'     \item{umap_cells}{Dense matrix, cells × 2 (NULL if run_umap = FALSE)}
#'     \item{umap_doublets}{Dense matrix, simulated_doublets (NULL if run_umap = FALSE)}
#'   }
#' @export
project_doublets <- function(
  mat,
  sim_doublets,
  n_dimensions = 30L,
  n_iterations = 2,
  lsi_method = 1,
  corr_cutoff = 0.75,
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
  corr_cutoff = 0.75,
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
    lsi_method = lsi_method,
    feature_selection_method = select_features_variance(
      normalize_method = normalize_tfidf(lsi_method = lsi_method)
    ),
    threads = threads,
    verbose = verbose
  )

  # Project LSI dimension reduction model
  lsi_dimred <- lsi_result$dim_reduction
  lsi_cells <- lsi_result$cell_embeddings

  if (verbose) log_progress("Projecting simulated doublets on LSI space")
  lsi_doublets <- project(
    lsi_dimred,
    sim_doublets,
    threads = threads
  )

  # Create UMAP model from LSI embeddings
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
    lsi_dimred = lsi_dimred,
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

    pval_binom <- vapply(seq_along(count_knn), function(i) {
      count_knn_scaled <- round(count_knn[i] * scale_by)
      stats::pbinom(
        count_knn_scaled - 1,
        sum_knn_scaled,
        1 / scale_to,
        lower.tail = FALSE
      )
    }, numeric(1))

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

  # Depending on knn_methods argument AND correlation validation, choose dim reduction to run
  # Check if umap_cells is empty (NULL model)
  if (knn_method == "LSI" || (is.null(project_res$umap_cells))) {
    # Run KNN on LSI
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

    # Run KNN on UMAP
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

  # Re-attach cell names (BPCells knn_hnsw bug)
  rownames(scores) <- cell_ids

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
  metadata <- get_cell_metadata(proj)
  scores <- subset(metadata, select = c(doublet_score, doublet_enrichment))

  if (!is.null(proj$filtered_doublets) && proj$filtered_doublets == TRUE) {
    warning(sprintf(
      "filter_doublets() has already been run on this dataset. Skipping...",
    ))
  }

  missing_cols <- setdiff(c("doublet_score", "doublet_enrichment"), colnames(metadata))
  if (length(missing_cols) > 0) {
    rlang::abort(sprintf(
      "Doublet metadata column(s) not found: %s. Run add_doublet_scores() first.",
      paste(missing_cols, collapse = ", ")
    ))
  }

  # Sort enrichment descending
  n <- nrow(scores)
  scores <- scores[order(scores$doublet_enrichment, decreasing = TRUE), , drop = FALSE ]

  # Apply pre-filter thresholds (ArchR)
  if (!is.null(enrich_cutoff)) {
    scores <- scores[which(scores$doublet_enrichment >= enrich_cutoff), , drop = FALSE]
  }
  if (!is.null(score_cutoff)) {
    scores <- scores[which(scores$doublet_score >= score_cutoff), , drop = FALSE]
  }

  # Filtering max cap from ArchR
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
    # Subset primary assay before aligning matrices to filter all
    assay_name <- get_assay_names(proj)[1]
    mat <- proj$matrices[[assay_name]]
    proj$matrices[[assay_name]] <- mat[, !colnames(mat) %in% remove_cells, drop = FALSE]
    proj <- align_cells(proj, how = "intersect")

    # Remove cells from metadata
    proj$cell_metadata <- proj$cell_metadata[
      !rownames(proj$cell_metadata) %in% remove_cells, , drop = FALSE
    ]

    # Add tag to indicate doublets filtered
    proj$filtered_doublets <- TRUE
    if (verbose) log_progress("Dataset successfully filtered.")
  }

  if (clear_doublet_data){
    if (verbose) log_progress("Removing stale doublet metadata and matricies")
    doublet_cols <- c("doublet_enrichment", "doublet_score", "UMAP1", "UMAP2")
    proj <- remove_cell_metadata(proj, col_name = doublet_cols)
    proj <- remove_doublet_umap(proj)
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

########################################################################
# Doublet UMAP MarchRProject Storage
########################################################################

#' Simulated doublet UMAP coordinates cannot be stored as standard cell_metadata
#' or as assays as the number of rows may not align with dataset cells (n_doublets x n_trials).
#' Instead they are stored as a named matrix directly on the dataset as `doublet_umap`
#' Operations can be performed on this matrix with `get_doublet_umap()`, `add_doublet_umap()`, and `remove_doublet_umap()`

########################################################################
# add_cell_metadata() method definition
########################################################################
#' Store a simulated doublet UMAP coordinates on a dataset
#'
#' @param proj (MarchRProject or MarchRDataset)
#' @param umap_doublets (matrix or IterableMatrix) Simulated doublet UMAP with shape \code{(n_doublets × n_trials) × 2}.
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

  if (!overwrite && (!is.null(proj$doublet_umap))) {
    rlang::abort(
      "A Doublet UMAP already exists on dataset. Use overwrite = TRUE.",
    )
  }

  # Ensure columns are properly named
  if (is.null(colnames(umap_doublets))) {
    colnames(umap_doublets) <- paste0("UMAP", seq_len(ncol(umap_doublets)))
  }

  proj$doublet_umap <- data.frame(umap_doublets)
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
  if (length(dataset_names) == 1) {
    dataset_name <- select_dataset_name(proj, dataset_names)
    proj$datasets[[dataset_name]] <- add_doublet_umap.MarchRDataset(
      proj$datasets[[dataset_name]],
      umap_doublets = umap_doublets,
      overwrite = overwrite
    )

  } else {
    dataset_names <- select_dataset_names(proj, dataset_names)
    # Split metadata by dataset
    dataset_cell_names <- purrr::map(
      proj$datasets[dataset_names],
      ~ cell_names(.x)
    )
    for (dset in dataset_names) {
      cells_in_dset <- dataset_cell_names[[dset]]
      umap_doublets_in_dset <- umap_doublets[
        rownames(umap_doublets) %in% cells_in_dset,
        ,
        drop = FALSE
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
  if (is.null(proj$doublet_umap)) {
    rlang::abort(
      "Doublet UMAP not found."
    )
  }
  return(proj$doublet_umap)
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
  if (is.null(proj$doublet_umap)) {
    rlang::abort(
      "Doublet UMAP not found in specified dataset."
    )
  }
  proj$doublet_umap <- NULL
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

###########################################
# Plotting functions for Doublet Inference
###########################################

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
#'   Note: "density" requires the `doublet_umap` matrix from `add_doublet_scores()` present in dataset
#' @param umap_col_1 (character) Column name for UMAP dimension 1 in cell metadata. Default "UMAP1".
#' @param umap_col_2 (character) Column name for UMAP dimension 2 in cell metadata. Default "UMAP2".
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
  umap_col_1 = "UMAP1",
  umap_col_2 = "UMAP2",
  plot_params = list(),
  verbose = FALSE
) {
  plot <- match.arg(plot, several.ok = TRUE)

  # Default params to match ArchR as closely as possible
  default_params <- list(
    quantile_range  = c(0.00, 0.95),
    colors_continuous = c("grey", "#FB8861FF", "#B63679FF", "#51127CFF", "#000004FF"), # ArchR greyMagma
    legend_continuous = "quantile",
    rasterize = FALSE
  )
  plot_params <- modifyList(default_params, plot_params)
  metadata <- get_cell_metadata(proj)

  missing_cols <- setdiff(c("doublet_score", "doublet_enrichment", umap_col_1, umap_col_2), colnames(metadata))
  if (length(missing_cols) > 0) {
    rlang::abort(sprintf(
      "Doublet metadata column(s) not found: %s. Run add_doublet_scores() first or specify UMAP column name.",
      paste(missing_cols, collapse = ", ")
    ))
  }

  umap_cells <- as.matrix(metadata[, c(umap_col_1, umap_col_2)])
  rownames(umap_cells) <- NULL

  # Could run plot_embedding that wraps plots itself, but minimizes customizability
  panels <- list()
  if ("enrichment" %in% plot) {
    panels$enrichment <- do.call(plot_embedding,
      c(list(
        source = metadata,
        embedding = umap_cells,
        features = "doublet_enrichment"),
        plot_params
      )) + ggplot2::ggtitle("Doublet Enrichment")
  }
  if ("score" %in% plot) {
    panels$score <- do.call(plot_embedding,
      c(list(
        source = metadata,
        embedding = umap_cells,
        features = "doublet_score"),
        plot_params
      )) + ggplot2::ggtitle("Doublet Score [-log10(P-adj)]")
  }
  if ("density" %in% plot) {
    warning("Density plot WIP")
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
  umap_col_1 = "UMAP1",
  umap_col_2 = "UMAP2",
  plot_params = list(),
  verbose = FALSE
) {
  dataset_name <- select_dataset_name(proj, dataset_name)

  plot_doublet_scores(
    proj$datasets[[dataset_name]],
    plot = plot,
    umap_col_1 = umap_col_1,
    umap_col_2 = umap_col_2,
    plot_params = plot_params,
    verbose = verbose
  )
}
