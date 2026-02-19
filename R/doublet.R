########################################################################
# AddDoubletScores() method definition
########################################################################

#' Add doublet scores to a MarchRProject
#' 
#' For each sample in the MarchRProject provided, this function will independently score and assign doublet information to each cell.
#' This allows for removing strong heterotypic doublet-based clusters downstream. A doublet results from a droplet that
#' contained two cells, causing the ATAC-seq data to be a mixture of the signal from each cell. 
#' 
#' @param x (IterableMatrix, MarchRDataset, or MarchRProject) Input matrix or MarchR object.
#' @param assay_name (character) The name of the matrix/assay to perform operation on. If not provided,
#'   will use smart selection when only one assay is present.
#' @param dataset_name (character) For MarchRProject only. The name of the dataset containing
#'    the matrix. If not provided, will use smart selection when only one dataset is present.
#' @param n_doublets (numeric) Number of doublets to simulate per dataset per trial
#' @param n_trials (numeric) Number of doublet simulation trials for n_cells (each with n_doublets)
#' @param sample_ratio (numeric) Downsample of non-zero input matrix entries to run simulation on (dropout)
#' @param n_dimensions (numeric) TODO
#' @param n_iterations (numeric) Number of IterativeLSI iterations to run
#' @param n_feats (numeric) Number of features selected from input matrix.
#'     ArchR defaults to (n_feats = 25000),  If 0 < `n_feats` < 1, then interpret as a fraction of features.
#' @param corr_cutoff (numeric) Cutoff for the correlation of each dimension to the sequencing depth.
#'   Dimensions with correlation to sequencing depth greater than `corr_cutoff` will be excluded from analysis
#' @param run_umap description
#' @param umap_params description
#' @param knn_method
#' @param knn_dimred
#' @param k
#' @param seed (integer) RNG seed
#' @param threads (integer) Number of threads for parallel computation. Default is 1.
#' @param verbose (logical) Whether to print progress messages. Default is FALSE.
#' @param ... Additional arguments passed to methods.
#'
#' @return The input object with assigned doublet information for each cell of specified matrix
#'   Returns doublet information in \code{doublet_info} slot
#'   TODO: Figure out how to save this information to be used later downstream
#'
#' @details
#' The function performs the following steps:
#' \enumerate{
#'   \item Simulates \code{n_doublets} per trial given input `features x cell` matrix
#'   \item Perform IterativeLSI with \code{n_iterations} to produce reduced dimension matrix
#'   \item Project the simulated doublets onto the IterativeLSI matrix.
#'   \item Score the simulated doublets based on KNN-cluster identification
#' }
#'
#' @export
AddDoubletScores <- function(
  x,
  n_doublets = 1000,
  n_trials = 100,
  sample_ratio = 0.5,
  n_dimensions=50L,
  n_iterations=5,
  n_feats = 0.05,
  corr_cutoff=1,
  run_umap = TRUE,
  umap_params = list(),
  knn_method = "hnsw",
  knn_dimred = "UMAP",
  k = 40,
  verbose=FALSE,
  seed=1,
  ...
) {
  UseMethod("AddDoubletScores")
}

#' @export
AddDoubletScores.default <- function(
  x,
  n_doublets = 1000,
  n_trials = 100,
  sample_ratio = 0.5,
  n_dimensions=50L,
  n_iterations=5,
  n_feats = 0.05,
  corr_cutoff=1,
  run_umap = TRUE,
  umap_params = list(),
  knn_method = "hnsw",
  knn_dimred = "UMAP",
  k = 40,
  verbose=FALSE,
  seed=1
) {
  assert_is_mat(x)
  n_cells <- ncol(x)

  # Simulate doublets given input matrix
  sim_doublets <- SimulateDoublets(
    x,
    n_doublets = n_doublets,
    n_trials = n_trials,
    sample_ratio = sample_ratio,
    verbose = verbose,
    seed = seed
  )
  n_sim <- ncol(sim_doublets)

  # Project doublets in LSI and UMAP spaces
  project_res <- ProjectDoublets(
    x,
    sim_doublets,
    n_dimensions = n_dimensions,
    n_iterations = n_iterations,
    n_feats = n_feats,
    corr_cutoff = corr_cutoff,
    run_umap = run_umap,
    umap_params = umap_params,
    verbose = verbose,
    seed = seed
 )
 
  # Score Doublets
  doublet_scores <- ScoreDoublets(
    project_res,
    knn_method = knn_method,
    dim_reduction= knn_dimred,
    k = k,
    verbose = verbose
  )

  # There are many outputs that we don't need
  # umap_model only needed if I want to project later, unlikely, but can keep using "ret_model" variable possibly
  # Currently only keping:
  # "umap_cells" -> Plotting
  # "umap_doublets" -> Plotting
  # "ScoreDoublets" -> Keep all for filtering/plotting.

  list(
    umap_cells = project_res$umap_cells,
    umap_doublet = project_res$umap_doublet,
    doublet_scores = doublet_scores
  )
}

#' @export
AddDoubletScores.MarchRProject <- function(
  x,
  assay_name = character(0),
  dataset_name = character(0),
  output_assay_prefix = "Doublet",
  dim_reduction_prefix = "Doublet",
  n_doublets = 1000,
  n_trials = 100,
  sample_ratio = 0.5,
  n_dimensions=50L,
  n_iterations=5,
  n_feats = 0.05,
  corr_cutoff=1,
  run_umap = TRUE,
  umap_params = list(),
  knn_method = "hnsw",
  knn_dimred = "UMAP",
  k = 40,
  verbose=FALSE,
  overwrite=FALSE,
  seed=1
) {
  assert_is_character(assay_name)
  assert_is_character(dataset_names)
  dataset_name <- select_dataset_name(x, dataset_names)
  assay_name <- select_assay_name(x, assay_name)

  input_mat <- x[[assay_name, dataset_names]]

  if (verbose) {
    log_progress(sprintf(
      "[AddDoubletScores] Processing dataset: %s", dataset_name
    ))
  }

  doublet_info <- AddDoubletScores(
    input_mat,
    n_doublets = n_doublets,
    n_trials = n_trials,
    sample_ratio = sample_ratio,
    n_dimensions = n_dimensions,
    n_iterations = n_iterations,
    n_feats = n_feats,
    corr_cutoff = corr_cutoff,
    run_umap = run_umap,
    umap_params = umap_params,
    knn_method = knn_method,
    knn_dimred = knn_dimred,
    verbose = verbose,
    seed = seed
  )

  # Store Doublet Scores as metadata matching cells

  # Store UMAP Cells as metadata
  # Store UMAP Doublets as ???

}

########################################################################
# SimulateDoublets() method definition
########################################################################

#' Generate matrix of simulated doublets
#' 
#' Generate a matrix of simulated doublets from a non-normalized `(features x cells)` matrix.
#' Down-sampled cell pairs from input matrix are summed to produce synthetic doublets.
#' 
#' @param mat (IterableMatrix) Input matrix to generate simulated doublets from
#' @param n_doublets (numeric) Number of doublets to simulate
#' @param n_trials (numeric) Number of times to simulate n_cells (number of cells in sample) doublets
#' @param sample_ratio (numeric) Fraction of non-zero entries to keep from each cell before doublet simulation (downsample)
#' @param verbose (logical) Whether to print progress messages. Default is FALSE.
#' @param seed (integer) RNG seed
#' @returns an IterableMatrix of simulated doublets with dimensions `(features x (n_doublets x n_cells))`
#' @export
SimulateDoublets <- function(
  mat,
  n_doublets = 1000,
  n_trials = 100,
  sample_ratio = 0.5,
  verbose = FALSE,
  seed = 1,
  ...
  ) {
  if (rlang::is_missing(mat)) {
    return(create_s3_partial())
  }
  UseMethod("SimulateDoublets")
}

#' @export
SimulateDoublets.default <- function(
  mat,
  n_doublets = 1000,
  n_trials = 100,
  sample_ratio = 0.5,
  verbose = FALSE,
  seed = 1
) {
  assert_greater_than_zero(n_doublets)
  assert_greater_than_zero(n_trials)
  assert_greater_than_zero(sample_ratio)
  assert_is_mat(mat)
  n_cells <- ncol(mat)

  # Downsample of non-zero entries (Dropout)
  .sampledMatrix <- function (mat = NULL, sample_ratio=0.5) {
    total <- length(mat@x)
    n_keep <- floor(total * sample_ratio)
    keep_idx <- sample(seq_len(total), n_keep)
    mat@x[-keep_idx] <- 0L
    Matrix::drop0(mat)
  }

  set.seed(seed)
  
  # Convert to dgCMatrix for efficienct column subsetting operations
  mat <- as(mat, "dgCMatrix")

  if (verbose) {
    log_progress(" [SimulateDoublets] Producing matrix of simulated doublets")
  }
  sim_doublets <- lapply(seq_len(n_trials), function(x) {
    # Produce list of cell indices
    idx1 <- sample(seq_len(n_cells), n_doublets, replace=TRUE)
    idx2 <- sample(seq_len(n_cells), n_doublets, replace=TRUE)

    # Simulate doublets from dropout Matrices
    simulated <- .sampledMatrix(mat[, idx1], sample_ratio) +
                 .sampledMatrix(mat[, idx2], sample_ratio)
  }) %>% do.call(cbind, .) %>% as("IterableMatrix")

  # Result is (features x (n_doublets x n_trials))
  return(sim_doublets)
}

#' Fit UMAP on cell LSI embedding and validate projection
#' 
#' Fit a UMAP model on IterativeLSI of `(features x cells)` matrix.
#' Re-project training matrix through model to calculate Pearson R for each dimension.
#' If correlation of UMAP projection is below \code{min_corr_threshold}, indicates little heterogeneity in sample and inaccurate doublet calling, function returns NULL.
#' If \code{force} is TRUE, returns the model even when minimum correlation threshold is unmet (not recommended)
#' 
#' @param lsi_cells (IterativeMatrix) LSI matrix of cells x n_dimensions
#' @param umap_params (list) Additional UMAP arguments to pass to \code{uwot::umap}
#' @param min_corr_threshold Minimum acceptable Pearson R for UMAP re-projection.
#'   ArchR default is 0.9
#' @param force (logical) If TRUE, return the model even when R < \code{min_corr_threshold}
#' @param verbose (logical) Print progress messages. Default FALSE.
#' @param seed (integer) RNG seed
#'
#' @return Named list or NULL:
#'   \describe{
#'     \item{umap_model}{Fitted uwot model projected from LSI cells)
#'     \item{corr_projection}{Named numeric(2): R for each UMAP dimension}
#'   }
#' @noRd
.run_umap_projections <- function(
  lsi_cells,
  umap_params = list(),
  min_corr_threshold = 0.9,
  force = FALSE,
  verbose = FALSE,
  seed = 1
) {
  if (verbose) {
    log_progress(" [UMAP] Running UMAP fitting on LSI Cell Embedding")
  }

  umap_defaults <- list(
    X = as.matrix(lsi_cells),
    n_neighbors  = 40L,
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
    log_progress(" [UMAP] Validating re-projection Pearson correlation")
  }
  umap_reprojected <- uwot::umap_transform(as.matrix(lsi_cells), umap_model, verbose = verbose)

  corr_projection <- c(
    dim1 = cor(umap_cells[, 1], umap_reprojected[, 1]),
    dim2 = cor(umap_cells[, 2], umap_reprojected[, 2])
  )
  R_squared = round(mean(corr_projection)^2, 5)
  projection_ok <- R_squared >= min_corr_threshold

  if (!projection_ok) {
    log_progress(sprintf(" [UMAP] Projection R^2 is below minimum threshold: R^2 = %.4f, min = %.2f. Population may be too homogeneous for reliable doublet scoring.",
                                R_squared, min_corr_threshold))
    if (force) {
      warning(" Proceeding anyway (force = TRUE).")
    } else {
      warning(" Returning NULL model. Use force = TRUE to override.")
      return(NULL)
    }
  }
  
  if (verbose) {
    log_progress(sprintf(" [UMAP] Re-projection Correlation: R^2 = %.3f", R_squared))
  }

  list(
    umap_model = umap_model,
    corr_projection = corr_projection
  )
}
########################################################################
# ProjectDoublets() method definition
########################################################################

#' Computer embeddings of cells and simulated doublets onto a shared lower-dimensional space (LSI, UMAP)
#' 
#' \enumerate{
#'   \item Run \code{IterativeLSI} on input cells; re-project both input cells and
#'         simulated doublets through LSI dimension reduction model.
#'   \item Optionally fit a UMAP on the LSI cell embeddings (with
#'         re-projection validation). Transform doublets into UMAP sapce
#' }
#' 
#' Return list of cell embeddings, doublet embeddings, and dimension reduction models. 
#' 
#' @param mat (IterableMatrix, dgCMatrix) `(features x cells)` Matrix
#' @param sim_doublets (IterableMatrix, dgCMatrix) Input matrix of simulated doublets
#' @param n_dimensions (numeric) Number of LSI dimensions to retain
#' @param n_iterations (numeric) Number of LSI iterations
#' @param n_feats (numeric) Number of features for LSI. If between 0 and 1,
#'   treated as a fraction of total features (default 25000 to match ArchR).
#' @param corr_cutoff (numeric) Cutoff for the correlation of each dimension to the sequencing depth.
#'   Dimensions with correlation to sequencing depth greater than `corr_cutoff` will be excluded from analysis
#' @param run_umap (logical) Fit a UMAP on LSI cell embeddings and transform doublets onto space. (default = TRUE)
#' @param umap_params (list) Additional UMAP arguments to pass to \code{uwot::umap}
#' @param verbose (logical) Print progress messages. Default FALSE.
#' @param force (logical) Return UMAP models regardless of correlation threshold. 
#' @param seed (integer) RNG seed
#' 
#' @return A named list with components:
#'   \describe{
#'     \item{lsi_cells}{Dense matrix, cells × dims}
#'     \item{lsi_doublets}{Dense matrix, simulated_doublets × dims}
#'     \item{lsi_model}{Fitted LSI rotation model}
#'     \item{umap_cells}{Dense matrix, cells × 2 (NULL if run_umap = FALSE)}
#'     \item{umap_doublets}{Dense matrix, simulated_doublets (NULL if run_umap = FALSE)}
#'     \item{umap_model}{Fitted uwot::umap model for future transforms (NULL if run_umap = FALSE)}
#'     \item{corr_proj}{UMAP projection correlation coefficients per dimension (NULL if run_umap = FALSE)}
#'   }
#' @export
ProjectDoublets <- function(
  mat,
  sim_doublets,
  n_dimensions = 50L,
  n_iterations = 5,
  n_feats = 25000,
  corr_cutoff = 1,
  run_umap = TRUE,
  umap_params = list(),
  verbose= FALSE,
  force = FALSE,
  seed = 1,
  ...
) { 
  if (rlang::is_missing(sim_doublets)) {
    return(create_s3_partial())
  }
  UseMethod("ProjectDoublets")
}

#' @export
ProjectDoublets.default <- function(
  mat,
  sim_doublets,
  n_dimensions = 50L,
  n_iterations = 5,
  n_feats = 25000,
  corr_cutoff = 1,
  run_umap = TRUE,
  umap_params = list(),
  verbose = FALSE,
  force = FALSE,
  seed = 1
) {

  # Adjust n_features to not exceed the number of available features
  n_feats <- min(nrow(mat), n_feats)

  # Compute IterativeLSI given input matrix
  lsi_result <- IterativeLSI(
    mat,
    n_iterations = n_iterations,
    n_dimensions = n_dimensions,
    corr_cutoff = corr_cutoff,
    feature_selection_method = select_features_variance(
      num_feats = n_feats,
      normalize_method = normalize_tfidf()
    ),
    verbose = verbose
  )

  # Project LSI dimension reduction model
  lsi_model <- lsi_result$dim_reduction
  lsi_cells <- lsi_result$cell_embeddings %>% as("dgCMatrix") %>% as("IterableMatrix")
  lsi_doublets <- project(lsi_model, sim_doublets) %>% as("dgCMatrix") %>% as("IterableMatrix")

  # Run uwot::umap projection on LSI space (default run_umap=TRUE)
  umap_model <- NULL
  umap_cells <- NULL
  umap_doublets <- NULL
  corr_proj <- NULL

  if (run_umap) {
    umap_result <- .run_umap_projections(
      lsi_cells = lsi_cells,
      umap_params = umap_params,
      min_corr_threshold = 0.9,
      force = force,
      verbose = verbose
    )

    if (!is.null(umap_result)) {
      umap_model <- umap_result$umap_model 
      umap_cells <- umap_model$embedding %>% as("dgCMatrix") %>% as("IterableMatrix")
      corr_proj  <- umap_result$corr_projection

      # Project simulated doublets into the fitted UMAP space
      if (verbose) message(" [UMAP] Projecting simulated doublets...")

      umap_doublets <- uwot::umap_transform(
        as.matrix(lsi_doublets), umap_model, verbose = verbose
      ) %>% as("dgCMatrix") %>% as("IterableMatrix")

      colnames(umap_cells) <- c("UMAP1", "UMAP2")
      colnames(umap_doublets) <- c("UMAP1", "UMAP2")
    }
  }

  list(
    lsi_cells = lsi_cells,
    lsi_doublets = lsi_doublets,
    lsi_model = lsi_model,
    umap_cells = umap_cells,
    umap_doublets = umap_doublets,
    umap_model = umap_model,
    corr_proj = corr_proj
  )
}

########################################################################
# ScoreDoublets() method definition
########################################################################

#' Score cells based on their proximity to simulated doublets
#'
#' For each real cell, compute the fraction of its k-nearest neighbors in a
#' combined (cells + simulated doublets) embedding that are simulated doublets,
#' then normalises to an enrichment score relative to the null expectation.
#'
#' @param project_res (list) Named list returned by \code{ProjectDoublets}.
#' @param knn_method (character) KNN method for nearest neighbors approximation
#'   \code{"hnsw"} (default, BPCells RcppHNSW KNN engine),
#'   \code{"annoy"} (BPCells RcppAnnoy KNN engine)
#' @param dim_reduction (character) Which dimension reduction space to use for KNN.
#'   \code{"UMAP"} (default - recommended, see \code{?ProjectDoublets}),
#'   \code{"LSI"} (Alternate method, if \code{"UMAP"} is chosen but \code{umap_cells} is NULL.)
#' @param k (integer) Number of nearest neighbors. (default = 40)
#' @param verbose (logical) Default FALSE.
#'
#' @return A list with one row per real cell:
#'   \describe{
#'     \item{DoubletScore}{log10(DoubletEnrichment + 1) - primary scalar score}
#'     \item{DoubletEnrichment}{observed / expected doublet neighbor fraction}
#'     \item{DoubletRawScore}{raw fraction of k-NN that are simulated doublets}
#'   }
#' @export
ScoreDoublets <- function(
  project_res,
  knn_method  = c("hnsw", "annoy"),
  dim_reduction = c("UMAP", "LSI"),
  k = 40,
  verbose = FALSE,
  ...
) {
  UseMethod("ScoreDoublets")
}

#' @export
ScoreDoublets.default <- function(
  project_res,
  knn_method  = c("hnsw", "annoy"),
  dim_reduction = c("UMAP", "LSI"),
  k = 40,
  verbose = FALSE,
  ...
) {

  .run_knn <- function(query, reference, k, method) {
    args <- list()
    switch(method,
      hnsw = {
        args$query <- query
        args$data <- reference
        args$ef <- 500L
        args$k <- k
        args$metric <- "euclidean"
        do.call(knn_hnsw, args)
      },
      annoy = {
        args$query  <- query
        args$data   <- reference
        args$k <- k
        args$metric <- "euclidean"
        do.call(knn_annoy, args)
      }
    )
  }

  if ((dim_reduction == "UMAP" && is.null(project_res$umap_cells)) || dim_reduction == "LSI") {
    cells_emb <- as.matrix(project_res$lsi_cells)
    doublets_emb <- as.matrix(project_res$lsi_doublets)
  } else {
    cells_emb <- as.matrix(project_res$umap_cells)
    doublets_emb <- as.matrix(project_res$umap_doublets)
  }
  
  n_cells <- nrow(cells_emb)
  n_sim <- nrow(doublets_emb)
  combined <- rbind(cells_emb, doublets_emb)
  combined_labels <- c(rep("cell", n_cells), rep("doublet", n_sim))

  # Temporary Fix awaiting BPCells correction
  cell_ids <- rownames(cells_emb)
  rownames(cells_emb) <- NULL
  rownames(combined) <- NULL

  # Run KNN querying cells against reference of combined cell + doublets
  knn_result <- .run_knn(
    query = cells_emb,
    reference = combined,
    k = k,
    method = knn_method
  )

  # Calculate fraction of neighbours which are doublets
  raw_scores <- vapply(seq_len(n_cells), function(i) {
    mean(combined_labels[knn_result$idx[i, ]] == "doublet")
  }, numeric(1))

  # Null expectation: if doublets were uniformly distributed
  expected_frac <- n_sim / (n_cells + n_sim)

  enrichment  <- raw_scores / expected_frac
  doublet_score  <- log10(enrichment + 1)   # log-compress; matches ArchR's DoubletScore

  # Probably a better way to coerce this
  doublet_scores <- as(data.frame(
    DoubletScore = doublet_score,
    DoubletEnrichment = enrichment,
    DoubletRawScore = raw_scores
    ), "matrix") %>% as("IterableMatrix")

  # Re-attach cell names
  rownames(doublet_scores) <- cell_ids

  return(doublet_scores)
}