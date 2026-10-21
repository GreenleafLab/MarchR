########################################################################
# add_umap() method definition
########################################################################

#' Add UMAP embedding to a MarchR object
#'
#' Computes a UMAP (Uniform Manifold Approximation and Projection) embedding
#' from a previously computed dimensionality reduction (e.g. LSI, PCA, Harmony)
#' and stores the result in cell metadata. Uses the \code{uwot} package.
#'
#' @param x (matrix, MarchRDataset, MarchRProject) Input containing an
#'   embedding to compute UMAP on.
#' @param ... Additional arguments passed to specific methods.
#'
#' @details
#' UMAP is computed on a cells x dimensions dense matrix extracted from a
#' stored embedding assay (e.g. PCA or LSI output). The result is a 2D (or
#' \code{n_components}-dimensional) embedding stored as columns in cell
#' metadata (e.g. \code{UMAP_1}, \code{UMAP_2}). Optionally, the embedding
#' can also be stored as a matrix assay by setting \code{store_as_matrix = TRUE}.
#'
#' The backend is \code{uwot::umap2()}, which uses RcppHNSW, multithreading optimizations and
#' defaults closer to the Python UMAP implementation. Results will slightly differ from ArchR's \code{addUMAP()} as a result.
#'
#' @section ArchR correspondence:
#' This function is analogous to ArchR's \code{addUMAP()}.
#' ArchR defaults: \code{nNeighbors = 40}, \code{minDist = 0.4},
#' \code{metric = "cosine"}.
#' MarchR defaults match these values.
#'
#' @seealso \code{\link{add_tsne}} \code{\link{add_clusters}}
#'   \code{\link{PCA}} \code{\link{IterativeLSI}}
#' @name add_umap
NULL

#' @export
#' @noRd
add_umap <- function(x, ...) {
  UseMethod("add_umap")
}

# Shared uwot::umap2() parameters for deterministic multi-threading
.umap2_defaults <- function(seed, batch, threads) {
  list(
    n_threads = threads,
    n_build_threads = 1L, # maintain reproducibility
    batch = batch,
    seed = seed
  )
}

# SGD threads for uwot::umap_transform().
# Only batch models stay reproducible when the SGD is threaded. "auto" follows n_threads.
.umap_sgd_threads <- function(model) {
  if (isTRUE(model$batch)) "auto" else 0L
}

# Finished-line summary of what an embedding run added.
.embedding_added_summary <- function(coords, assay = NULL, model = NULL) {
  paste0(
    "added cell metadata ", if (ncol(coords) == 1) "column " else "columns ",
    paste0("'", colnames(coords), "'", collapse = ", "),
    if (!is.null(assay)) sprintf(", assay '%s'", assay),
    if (!is.null(model)) sprintf(", embedding model '%s'", model)
  )
}

#' @describeIn add_umap Compute UMAP on a cells x dimensions matrix
#'
#' @param x (matrix, dgCMatrix, IterableMatrix) An embedding matrix.
#'   For \code{matrix} and \code{dgCMatrix}: rows are cells, columns are
#'   dimensions. For \code{IterableMatrix}: dimensions (features) x cells
#'   (following BPCells convention), which is transposed internally.
#' @param n_neighbors (integer) Number of nearest neighbors for UMAP.
#'   Default is 40 (matching ArchR).
#' @param min_dist (numeric) Minimum distance parameter for UMAP.
#'   Default is 0.4 (matching ArchR).
#' @param metric (character) Distance metric. Default is \code{"cosine"}
#'   (matching ArchR). See \code{uwot::umap2()} for available metrics.
#' @param n_components (integer) Number of UMAP dimensions. Default is 2.
#' @param seed (integer) Random seed for reproducibility.
#' @param batch (logical) Use uwot's deterministic batch optimization. Default \code{TRUE}.
#' @param threads (integer) Number of threads.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @param umap_params (list) Additional parameters passed to \code{uwot::umap2()}.
#'   These override any other arguments when there is a conflict.
#' @param return_model (logical) For matrix inputs, return the fitted uwot
#'   transform model and effective parameters with the coordinates. For
#'   MarchRProject inputs, persist and register the model in the project.
#'   Defaults to \code{FALSE} for matrices and \code{TRUE} for projects.
#' @return A matrix of UMAP coordinates (cells x \code{n_components}) with
#'   rownames as cell names and colnames as \code{UMAP_1}, \code{UMAP_2}, etc.
#' @export
add_umap.default <- function(
  x,
  n_neighbors = 40L,
  min_dist = 0.4,
  metric = "cosine",
  n_components = 2L,
  seed = 1L,
  batch = TRUE,
  threads = get_threads(),
  verbose = getOption("MarchR.verbose", FALSE),
  umap_params = list(),
  return_model = FALSE,
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_has_package("uwot")
  threads <- .resolve_threads(threads)
  assert_for(batch, "logical")
  assert_len(batch, 1)

  # BPCells stores as features x cells; uwot/Rtsne expect cells x dims
  if (is(x, "IterableMatrix")) {
    x <- rlang::with_options(as.matrix(t(x)), rlib_message_verbosity = "quiet")
  }
  # Sparse matrices need densification for uwot/Rtsne
  if (is(x, "dgCMatrix")) {
    x <- as.matrix(x)
  }

  assert_for(x, "matrix")
  assertthat::assert_that(
    !is.null(rownames(x)),
    msg = "Input matrix must have rownames (cell names)."
  )
  assertthat::assert_that(
    nrow(x) >= 2,
    msg = "Input matrix must have at least 2 cells."
  )
  if (verbose) {
    run <- .log_start("UMAP", sprintf(
      "%s, %s, %s", .log_plural(nrow(x), "cell"), .log_plural(ncol(x), "dim"),
      .log_plural(threads, "thread")
    ))
  }

  # uwot requires n_neighbors < nrow; cap to avoid errors on small datasets
  max_neighbors <- nrow(x) - 1
  if (n_neighbors > max_neighbors) {
    if (verbose) {
      .log_step(sprintf(
        "Reduced n_neighbors from %s to %s (%s)", n_neighbors, max_neighbors,
        .log_plural(nrow(x), "cell")
      ))
    }
    n_neighbors <- max_neighbors
  }

  umap_defaults <- c(
    list(
      X = x,
      n_neighbors = n_neighbors,
      min_dist = min_dist,
      metric = metric,
      n_components = n_components,
      verbose = FALSE
    ),
    .umap2_defaults(seed = seed, batch = batch, threads = threads)
  )
  umap_args <- modifyList(umap_defaults, umap_params)
  if (return_model) {
    umap_args$X <- x
    umap_args$ret_model <- TRUE
  }
  t0 <- steady_clock_seconds_rcpp()
  umap_result <- do.call(uwot::umap2, umap_args)
  if (verbose) {
    .log_step(sprintf(
      "Fit %dD UMAP (%s neighbors, min_dist %s, %s)", umap_args$n_components, umap_args$n_neighbors,
      umap_args$min_dist, paste(names(umap_args$metric) %||% umap_args$metric, collapse = "+")
    ), since = t0)
  }

  # uwot returns either a bare matrix or a list with $embedding depending on ret_model
  if (is.list(umap_result)) {
    umap_coords <- umap_result$embedding
  } else {
    umap_coords <- umap_result
  }

  rownames(umap_coords) <- rownames(x)
  colnames(umap_coords) <- paste0("UMAP_", seq_len(ncol(umap_coords)))
  if (verbose) {
    .log_finish(run, sprintf("%s x %d embedding", .log_count(nrow(umap_coords)), ncol(umap_coords)))
  }

  if (return_model) {
    effective_params <- umap_args[setdiff(names(umap_args), c("X", "ret_model"))]
    return(list(
      coordinates = umap_coords,
      model = umap_result,
      params = effective_params
    ))
  }

  return(umap_coords)
}

#' @describeIn add_umap Compute UMAP for a MarchRDataset and store in cell
#'   metadata
#'
#' @param x (MarchRDataset) Dataset containing an embedding assay.
#' @param embedding_name (character) Name of the embedding assay to use as
#'   input (e.g. \code{"PCA"}, \code{"LSI"}). Auto-selected if only one exists.
#' @param output_assay_name (character) Prefix for the output columns stored in
#'   cell metadata. Default is \code{"UMAP"}, producing columns \code{UMAP_1},
#'   \code{UMAP_2}, etc. Also used as the assay name when
#'   \code{store_as_matrix = TRUE}.
#' @param store_as_matrix (logical) If \code{TRUE}, also store the UMAP
#'   coordinates as an \code{IterableMatrix} assay in addition to cell metadata.
#'   Default is \code{FALSE}.
#' @param overwrite (logical) If \code{TRUE}, overwrite existing metadata
#'   columns or assays with the same name.
#' @return The modified MarchRDataset with UMAP coordinates added as cell
#'   metadata columns (and optionally as a matrix assay).
#' @export
add_umap.MarchRDataset <- function(
  x,
  embedding_name = character(0),
  output_assay_name = "UMAP",
  n_neighbors = 40L,
  min_dist = 0.4,
  metric = "cosine",
  n_components = 2L,
  seed = 1L,
  batch = TRUE,
  store_as_matrix = FALSE,
  overwrite = FALSE,
  threads = get_threads(),
  verbose = getOption("MarchR.verbose", FALSE),
  umap_params = list(),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(x, "MarchRDataset")
  assert_is_character(output_assay_name)
  assert_len(output_assay_name, 1)

  # Matrices and fragments must share the same cell set before computing embeddings
  if (!validate_cell_alignment(x)) {
    rlang::abort(
      "Cells must be aligned across matrices and fragments before computing UMAP. Run align_cells() first."
    )
  }

  # Auto-select if only one embedding exists, error if ambiguous
  embedding_name <- select_assay_name(x, embedding_name)

  # Guard against silently overwriting existing assays
  if (
    store_as_matrix && !overwrite &&
    output_assay_name %in% names(x$matrices)
  ) {
    rlang::abort(sprintf(
      "Assay '%s' already exists. Use overwrite = TRUE to overwrite.",
      output_assay_name
    ))
  }

  # BPCells stores embeddings as features x cells; transpose to cells x dims for uwot/Rtsne
  embedding <- rlang::with_options(
    as.matrix(t(x$matrices[[embedding_name]])),
    rlib_message_verbosity = "quiet"
  )
  if (verbose) {
    run <- .log_start("UMAP", sprintf(
      "%s on '%s' (%s), %s", .log_plural(nrow(embedding), "cell"), embedding_name,
      .log_plural(ncol(embedding), "dim"), .log_plural(.resolve_threads(threads), "thread")
    ))
  }

  umap_coords <- add_umap.default(
    embedding,
    n_neighbors = n_neighbors,
    min_dist = min_dist,
    metric = metric,
    n_components = n_components,
    seed = seed,
    batch = batch,
    threads = threads,
    verbose = verbose,
    umap_params = umap_params
  )

  # Name metadata columns by output_assay_name (default "UMAP" -> UMAP_1, UMAP_2, ...)
  colnames(umap_coords) <- paste0(output_assay_name, "_", seq_len(ncol(umap_coords)))

  # Write each UMAP/t-SNE dimension as a separate metadata column
  for (i in seq_len(ncol(umap_coords))) {
    col_values <- umap_coords[, i]
    names(col_values) <- rownames(umap_coords)
    x <- add_cell_metadata_col(
      x,
      values = col_values,
      col_name = colnames(umap_coords)[i],
      overwrite = overwrite
    )
  }

  # Optionally persist as a full IterableMatrix for downstream matrix operations
  if (store_as_matrix) {
    umap_mat <- t(umap_coords) %>% as("IterableMatrix")
    rownames(umap_mat) <- paste0("dim_", seq_len(nrow(umap_mat)))

    x <- add_matrix(
      x,
      umap_mat,
      mat_name = output_assay_name,
      overwrite = overwrite
    )
  }

  if (verbose) {
    .log_finish(run, .embedding_added_summary(
      umap_coords, assay = if (store_as_matrix) output_assay_name
    ))
  }

  return(x)
}

#' @describeIn add_umap Compute UMAP for a MarchRProject and store in cell
#'   metadata
#'
#' @param x (MarchRProject) Project containing embedding assays.
#' @param embedding_name (character) Name of the embedding assay to use as
#'   input (e.g. \code{"PCA"}, \code{"LSI"}, \code{"Harmony"}).
#'   Auto-selected if only one dimensionality reduction exists.
#' @param dataset_names (character) Names of datasets to include. Defaults to
#'   all datasets.
#' @param output_assay_name (character) Prefix for the output columns stored in
#'   cell metadata. Default is \code{"UMAP"}, producing columns \code{UMAP_1},
#'   \code{UMAP_2}, etc. Also used as the assay name when
#'   \code{store_as_matrix = TRUE}.
#' @param store_as_matrix (logical) If \code{TRUE}, also store the UMAP
#'   coordinates as \code{IterableMatrix} assays in addition to cell metadata.
#'   Default is \code{FALSE}.
#' @param overwrite (logical) If \code{TRUE}, overwrite existing metadata
#'   columns or assays.
#' @return The modified MarchRProject with UMAP coordinates added as cell
#'   metadata columns (and optionally as matrix assays) in each dataset.
#' @details
#' The MarchRProject method extracts the joint embedding across all selected
#' datasets, computes UMAP on the concatenated embedding (so coordinates are
#' comparable across datasets), then distributes results back to each dataset
#' as cell metadata columns. By default, the exact transformable uwot model is
#' persisted in the project directory and registered at project level.
#' Set \code{return_model = FALSE} to store coordinates without the transform.
#' When \code{store_as_matrix = TRUE}, the coordinates are additionally stored
#' as matrix assays.
#' @export
add_umap.MarchRProject <- function(
  x,
  embedding_name = character(0),
  dataset_names = character(0),
  output_assay_name = "UMAP",
  n_neighbors = 40L,
  min_dist = 0.4,
  metric = "cosine",
  n_components = 2L,
  seed = 1L,
  batch = TRUE,
  store_as_matrix = FALSE,
  overwrite = FALSE,
  threads = get_threads(),
  verbose = getOption("MarchR.verbose", FALSE),
  umap_params = list(),
  return_model = TRUE,
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(x, "MarchRProject")
  assert_is_character(output_assay_name)
  assert_len(output_assay_name, 1)
  assert_is_character(dataset_names)
  assert_is_character(embedding_name)
  assert_for(return_model, "logical")
  assert_len(return_model, 1)

  if (return_model && grepl("[/\\\\]", output_assay_name)) {
    rlang::abort("Embedding names cannot contain path separators.")
  }
  if (is.null(x$embeddings)) x$embeddings <- list()
  if (!overwrite && output_assay_name %in% names(x$embeddings)) {
    rlang::abort(sprintf(
      "Embedding model '%s' already exists. Use overwrite = TRUE to overwrite.",
      output_assay_name
    ))
  }

  # Validate the selected reference data before fitting a joint embedding.
  dataset_names <- select_dataset_names(x, dataset_names)
  alignment <- validate_cell_alignment(x)[dataset_names]
  if (!all(unlist(alignment))) {
    rlang::abort(
      "Selected datasets must have aligned cells before computing UMAP. Run align_cells() first."
    )
  }

  # Auto-select if only one embedding exists, error if ambiguous
  embedding_name <- select_embedding_name(x, embedding_name)

  # Ensure all datasets have the requested embedding before computing
  for (dset in dataset_names) {
    if (!embedding_name %in% names(x$datasets[[dset]]$matrices)) {
      rlang::abort(sprintf(
        "Embedding assay '%s' not found in dataset '%s'. Available assays: %s",
        embedding_name,
        dset,
        paste(names(x$datasets[[dset]]$matrices), collapse = ", ")
      ))
    }
  }

  # Guard against silently overwriting existing assays in any dataset
  if (store_as_matrix) {
    for (dset in dataset_names) {
      if (!overwrite && output_assay_name %in% names(x$datasets[[dset]]$matrices)) {
        rlang::abort(sprintf(
          "Assay '%s' already exists in dataset '%s'. Use overwrite = TRUE to overwrite.",
          output_assay_name, dset
        ))
      }
    }
  }

  # Pull the shared embedding across datasets in an explicit feature order.
  embedding_matrices <- rlang::with_options(
    lapply(dataset_names, function(dset) {
      as.matrix(x$datasets[[dset]]$matrices[[embedding_name]])
    }),
    rlib_message_verbosity = "quiet"
  )
  canonical_features <- rownames(embedding_matrices[[1]])
  if (is.null(canonical_features)) {
    rlang::abort("Embedding assays must have feature names before computing UMAP.")
  }
  for (i in seq_along(embedding_matrices)) {
    current_features <- rownames(embedding_matrices[[i]])
    if (!setequal(current_features, canonical_features)) {
      rlang::abort(sprintf(
        paste0(
          "Embedding assay '%s' has a different feature set in dataset '%s'. ",
          "Run align_assays() first."
        ),
        embedding_name, dataset_names[[i]]
      ))
    }
    embedding_matrices[[i]] <- embedding_matrices[[i]][
      canonical_features, , drop = FALSE
    ]
  }
  embedding <- do.call(rbind, lapply(embedding_matrices, t))
  if (anyDuplicated(rownames(embedding))) {
    rlang::abort(
      "Cell names must be globally unique across selected datasets before computing UMAP."
    )
  }
  if (verbose) {
    run <- .log_start("UMAP", sprintf(
      "%s on '%s' (%s), %s", .log_plural(nrow(embedding), "cell"), embedding_name,
      .log_plural(ncol(embedding), "dim"), .log_plural(.resolve_threads(threads), "thread")
    ))
  }

  # Compute UMAP on the concatenated embedding so coordinates are comparable across datasets
  umap_result <- add_umap.default(
    embedding,
    n_neighbors = n_neighbors,
    min_dist = min_dist,
    metric = metric,
    n_components = n_components,
    seed = seed,
    batch = batch,
    threads = threads,
    verbose = verbose,
    umap_params = umap_params,
    return_model = return_model
  )
  umap_coords <- if (return_model) umap_result$coordinates else umap_result

  # Name metadata columns by output_assay_name so distinct embeddings don't collide
  colnames(umap_coords) <- paste0(output_assay_name, "_", seq_len(ncol(umap_coords)))

  existing_metadata <- unique(unlist(lapply(
    x$datasets[dataset_names],
    function(dset) colnames(dset$cell_metadata)
  )))
  existing_columns <- intersect(colnames(umap_coords), existing_metadata)
  if (!overwrite && length(existing_columns) > 0) {
    rlang::abort(sprintf(
      "Cell metadata column(s) already exist: %s. Use overwrite = TRUE to overwrite.",
      paste(existing_columns, collapse = ", ")
    ))
  }

  if (return_model) {
    # Store the exact transform model next to the project.
    existing_record <- x$embeddings[[output_assay_name]] %||% NULL
    model_file <- existing_record$model_path %||% file.path(
      x$dir, "embeddings", output_assay_name, "uwot-model.tar"
    )
    if (!.is_absolute_path(model_file)) {
      model_file <- file.path(x$dir, model_file)
    }
    if (!overwrite && file.exists(model_file)) {
      model_dir <- tempfile(
        pattern = paste0(output_assay_name, "-"),
        tmpdir = file.path(x$dir, "embeddings")
      )
      model_file <- file.path(model_dir, "uwot-model.tar")
    }
    dir.create(dirname(model_file), recursive = TRUE, showWarnings = FALSE)
    if (overwrite && file.exists(model_file)) {
      unlink(model_file)
    }
    t0 <- steady_clock_seconds_rcpp()
    uwot::save_uwot(umap_result$model, model_file, unload = TRUE)
    if (verbose) .log_step("Saved UMAP model", since = t0)
    model_file <- normalizePath(model_file, mustWork = TRUE)
  }

  # Distribute the joint UMAP coordinates back to each dataset's cell metadata
  for (i in seq_len(ncol(umap_coords))) {
    col_values <- umap_coords[, i]
    names(col_values) <- rownames(umap_coords)
    x <- add_cell_metadata_col(
      x,
      values = col_values,
      col_name = colnames(umap_coords)[i],
      overwrite = overwrite
    )
  }

  # Optionally persist as IterableMatrix assays for downstream matrix operations
  if (store_as_matrix) {
    x <- add_dimred_embeddings_as_assays(
      x,
      umap_coords,
      dataset_names = dataset_names,
      assay_name = embedding_name,
      output_assay_name = output_assay_name,
      overwrite = overwrite
    )
  }

  if (return_model) {
    x$embeddings[[output_assay_name]] <- structure(
      list(
        method = "umap",
        model_path = model_file,
        input_assay = embedding_name,
        dataset_names = dataset_names,
        cell_names = rownames(embedding),
        feature_names = colnames(embedding),
        coordinate_columns = colnames(umap_coords),
        params = umap_result$params,
        uwot_version = as.character(utils::packageVersion("uwot"))
      ),
      class = "MarchREmbedding"
    )
  } else if (overwrite && output_assay_name %in% names(x$embeddings)) {
    x$embeddings[[output_assay_name]] <- NULL
  }

  if (verbose) {
    .log_finish(run, .embedding_added_summary(
      umap_coords,
      assay = if (store_as_matrix) output_assay_name,
      model = if (return_model) output_assay_name
    ))
  }

  return(x)
}


########################################################################
# add_tsne() method definition
########################################################################

#' Add t-SNE embedding to a MarchR object
#'
#' Computes a t-SNE (t-distributed Stochastic Neighbor Embedding) embedding
#' from a previously computed dimensionality reduction (e.g. LSI, PCA, Harmony)
#' and stores the result in cell metadata. Uses the \code{Rtsne} package.
#'
#' @param x (matrix, MarchRDataset, MarchRProject) Input containing an
#'   embedding to compute t-SNE on.
#' @param ... Additional arguments passed to specific methods.
#'
#' @details
#' t-SNE is computed on a cells x dimensions dense matrix extracted from a
#' stored embedding assay (e.g. PCA or LSI output). The result is a 2D (or
#' \code{n_components}-dimensional) embedding stored as columns in cell
#' metadata (e.g. \code{TSNE_1}, \code{TSNE_2}). Optionally, the embedding
#' can also be stored as a matrix assay by setting \code{store_as_matrix = TRUE}.
#'
#' The \code{Rtsne} package is used as the backend, matching ArchR's default.
#'
#' @section ArchR correspondence:
#' This function is analogous to ArchR's \code{addTSNE()}.
#' ArchR defaults: \code{perplexity = 50}, \code{maxIterations = 1000}.
#' MarchR defaults match these values.
#'
#' @seealso \code{\link{add_umap}} \code{\link{add_clusters}}
#'   \code{\link{PCA}} \code{\link{IterativeLSI}}
#' @name add_tsne
NULL

#' @export
#' @noRd
add_tsne <- function(x, ...) {
  UseMethod("add_tsne")
}

#' @describeIn add_tsne Compute t-SNE on a cells x dimensions matrix
#'
#' @param x (matrix, dgCMatrix, IterableMatrix) An embedding matrix.
#'   For \code{matrix} and \code{dgCMatrix}: rows are cells, columns are
#'   dimensions. For \code{IterableMatrix}: dimensions (features) x cells
#'   (following BPCells convention), which is transposed internally.
#' @param perplexity (numeric) Perplexity parameter for t-SNE. Default is 50
#'   (matching ArchR).
#' @param max_iterations (integer) Maximum number of iterations. Default is 1000
#'   (matching ArchR).
#' @param n_components (integer) Number of t-SNE dimensions. Default is 2.
#' @param seed (integer) Random seed for reproducibility.
#' @param threads (integer) Number of threads.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @param tsne_params (list) Additional parameters passed to
#'   \code{Rtsne::Rtsne()}. These override any other arguments when there is
#'   a conflict.
#' @return A matrix of t-SNE coordinates (cells x \code{n_components}) with
#'   rownames as cell names and colnames as \code{TSNE_1}, \code{TSNE_2}, etc.
#' @export
add_tsne.default <- function(
  x,
  perplexity = 50,
  max_iterations = 1000L,
  n_components = 2L,
  seed = 1L,
  threads = get_threads(),
  verbose = getOption("MarchR.verbose", FALSE),
  tsne_params = list(),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_has_package("Rtsne")
  threads <- .resolve_threads(threads)

  # BPCells stores as features x cells; uwot/Rtsne expect cells x dims
  if (is(x, "IterableMatrix")) {
    x <- rlang::with_options(as.matrix(t(x)), rlib_message_verbosity = "quiet")
  }
  # Sparse matrices need densification for uwot/Rtsne
  if (is(x, "dgCMatrix")) {
    x <- as.matrix(x)
  }

  assert_for(x, "matrix")
  assertthat::assert_that(
    !is.null(rownames(x)),
    msg = "Input matrix must have rownames (cell names)."
  )
  assertthat::assert_that(
    nrow(x) >= 2,
    msg = "Input matrix must have at least 2 cells."
  )
  if (verbose) {
    run <- .log_start("t-SNE", sprintf(
      "%s, %s, %s", .log_plural(nrow(x), "cell"), .log_plural(ncol(x), "dim"),
      .log_plural(threads, "thread")
    ))
  }

  # Rtsne requires perplexity < n/3; cap to avoid errors on small datasets
  max_perplexity <- floor((nrow(x) - 1) / 3)
  if (perplexity > max_perplexity) {
    if (verbose) {
      .log_step(sprintf(
        "Reduced perplexity from %s to %s (%s)", perplexity, max_perplexity,
        .log_plural(nrow(x), "cell")
      ))
    }
    perplexity <- max_perplexity
  }

  set.seed(seed)

  tsne_defaults <- list(
    X = x,
    dims = n_components,
    perplexity = perplexity,
    max_iter = max_iterations,
    num_threads = threads,
    verbose = FALSE,
    pca = FALSE,
    check_duplicates = FALSE
  )
  tsne_args <- modifyList(tsne_defaults, tsne_params)
  t0 <- steady_clock_seconds_rcpp()
  tsne_result <- do.call(Rtsne::Rtsne, tsne_args)
  if (verbose) {
    .log_step(sprintf("Fit %dD t-SNE (perplexity %s)", tsne_args$dims, tsne_args$perplexity), since = t0)
  }

  tsne_coords <- tsne_result$Y
  rownames(tsne_coords) <- rownames(x)
  colnames(tsne_coords) <- paste0("TSNE_", seq_len(ncol(tsne_coords)))
  if (verbose) {
    .log_finish(run, sprintf("%s x %d embedding", .log_count(nrow(tsne_coords)), ncol(tsne_coords)))
  }

  return(tsne_coords)
}

#' @describeIn add_tsne Compute t-SNE for a MarchRDataset and store in cell
#'   metadata
#'
#' @param x (MarchRDataset) Dataset containing an embedding assay.
#' @param embedding_name (character) Name of the embedding assay to use as
#'   input (e.g. \code{"PCA"}, \code{"LSI"}). Auto-selected if only one exists.
#' @param output_assay_name (character) Prefix for the output columns stored in
#'   cell metadata. Default is \code{"TSNE"}, producing columns \code{TSNE_1},
#'   \code{TSNE_2}, etc. Also used as the assay name when
#'   \code{store_as_matrix = TRUE}.
#' @param store_as_matrix (logical) If \code{TRUE}, also store the t-SNE
#'   coordinates as an \code{IterableMatrix} assay in addition to cell metadata.
#'   Default is \code{FALSE}.
#' @param overwrite (logical) If \code{TRUE}, overwrite existing metadata
#'   columns or assays with the same name.
#' @return The modified MarchRDataset with t-SNE coordinates added as cell
#'   metadata columns (and optionally as a matrix assay).
#' @export
add_tsne.MarchRDataset <- function(
  x,
  embedding_name = character(0),
  output_assay_name = "TSNE",
  perplexity = 50,
  max_iterations = 1000L,
  n_components = 2L,
  seed = 1L,
  store_as_matrix = FALSE,
  overwrite = FALSE,
  threads = get_threads(),
  verbose = getOption("MarchR.verbose", FALSE),
  tsne_params = list(),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(x, "MarchRDataset")
  assert_is_character(output_assay_name)
  assert_len(output_assay_name, 1)

  # Matrices and fragments must share the same cell set before computing embeddings
  if (!validate_cell_alignment(x)) {
    rlang::abort(
      "Cells must be aligned across matrices and fragments before computing t-SNE. Run align_cells() first."
    )
  }

  # Auto-select if only one embedding exists, error if ambiguous
  embedding_name <- select_assay_name(x, embedding_name)

  # Guard against silently overwriting existing assays
  if (
    store_as_matrix && !overwrite &&
    output_assay_name %in% names(x$matrices)
  ) {
    rlang::abort(sprintf(
      "Assay '%s' already exists. Use overwrite = TRUE to overwrite.",
      output_assay_name
    ))
  }

  # BPCells stores embeddings as features x cells; transpose to cells x dims for uwot/Rtsne
  embedding <- rlang::with_options(
    as.matrix(t(x$matrices[[embedding_name]])),
    rlib_message_verbosity = "quiet"
  )
  if (verbose) {
    run <- .log_start("t-SNE", sprintf(
      "%s on '%s' (%s), %s", .log_plural(nrow(embedding), "cell"), embedding_name,
      .log_plural(ncol(embedding), "dim"), .log_plural(.resolve_threads(threads), "thread")
    ))
  }

  tsne_coords <- add_tsne.default(
    embedding,
    perplexity = perplexity,
    max_iterations = max_iterations,
    n_components = n_components,
    seed = seed,
    threads = threads,
    verbose = verbose,
    tsne_params = tsne_params
  )

  # Name metadata columns by output_assay_name (default "TSNE" -> TSNE_1, TSNE_2, ...)
  colnames(tsne_coords) <- paste0(output_assay_name, "_", seq_len(ncol(tsne_coords)))

  # Write each dimension as a separate metadata column
  for (i in seq_len(ncol(tsne_coords))) {
    col_values <- tsne_coords[, i]
    names(col_values) <- rownames(tsne_coords)
    x <- add_cell_metadata_col(
      x,
      values = col_values,
      col_name = colnames(tsne_coords)[i],
      overwrite = overwrite
    )
  }

  # Optionally persist as a full IterableMatrix for downstream matrix operations
  if (store_as_matrix) {
    tsne_mat <- t(tsne_coords) %>% as("IterableMatrix")
    rownames(tsne_mat) <- paste0("dim_", seq_len(nrow(tsne_mat)))

    x <- add_matrix(
      x,
      tsne_mat,
      mat_name = output_assay_name,
      overwrite = overwrite
    )
  }

  if (verbose) {
    .log_finish(run, .embedding_added_summary(
      tsne_coords, assay = if (store_as_matrix) output_assay_name
    ))
  }

  return(x)
}

#' @describeIn add_tsne Compute t-SNE for a MarchRProject and store in cell
#'   metadata
#'
#' @param x (MarchRProject) Project containing embedding assays.
#' @param embedding_name (character) Name of the embedding assay to use as
#'   input (e.g. \code{"PCA"}, \code{"LSI"}, \code{"Harmony"}).
#'   Auto-selected if only one dimensionality reduction exists.
#' @param dataset_names (character) Names of datasets to include. Defaults to
#'   all datasets.
#' @param output_assay_name (character) Prefix for the output columns stored in
#'   cell metadata. Default is \code{"TSNE"}, producing columns \code{TSNE_1},
#'   \code{TSNE_2}, etc. Also used as the assay name when
#'   \code{store_as_matrix = TRUE}.
#' @param store_as_matrix (logical) If \code{TRUE}, also store the t-SNE
#'   coordinates as \code{IterableMatrix} assays in addition to cell metadata.
#'   Default is \code{FALSE}.
#' @param overwrite (logical) If \code{TRUE}, overwrite existing metadata
#'   columns or assays.
#' @return The modified MarchRProject with t-SNE coordinates added as cell
#'   metadata columns (and optionally as matrix assays) in each dataset.
#' @details
#' The MarchRProject method extracts the joint embedding across all selected
#' datasets, computes t-SNE on the concatenated embedding (so coordinates are
#' comparable across datasets), then distributes results back to each dataset
#' as cell metadata columns. When \code{store_as_matrix = TRUE}, the
#' coordinates are additionally stored as matrix assays.
#' @export
add_tsne.MarchRProject <- function(
  x,
  embedding_name = character(0),
  dataset_names = character(0),
  output_assay_name = "TSNE",
  perplexity = 50,
  max_iterations = 1000L,
  n_components = 2L,
  seed = 1L,
  store_as_matrix = FALSE,
  overwrite = FALSE,
  threads = get_threads(),
  verbose = getOption("MarchR.verbose", FALSE),
  tsne_params = list(),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(x, "MarchRProject")
  assert_is_character(output_assay_name)
  assert_len(output_assay_name, 1)
  assert_is_character(dataset_names)
  assert_is_character(embedding_name)

  # Matrices and fragments must share the same cell set before computing embeddings
  alignment <- validate_cell_alignment(x)
  if (!all(unlist(alignment))) {
    rlang::abort(
      "All datasets must have aligned cells before computing t-SNE. Run align_cells() first."
    )
  }

  # Auto-select if only one embedding exists, error if ambiguous
  embedding_name <- select_embedding_name(x, embedding_name)

  # Select datasets
  dataset_names <- select_dataset_names(x, dataset_names)

  # Ensure all datasets have the requested embedding before computing
  for (dset in dataset_names) {
    if (!embedding_name %in% names(x$datasets[[dset]]$matrices)) {
      rlang::abort(sprintf(
        "Embedding assay '%s' not found in dataset '%s'. Available assays: %s",
        embedding_name,
        dset,
        paste(names(x$datasets[[dset]]$matrices), collapse = ", ")
      ))
    }
  }

  # Guard against silently overwriting existing assays in any dataset
  if (store_as_matrix) {
    for (dset in dataset_names) {
      if (!overwrite && output_assay_name %in% names(x$datasets[[dset]]$matrices)) {
        rlang::abort(sprintf(
          "Assay '%s' already exists in dataset '%s'. Use overwrite = TRUE to overwrite.",
          output_assay_name, dset
        ))
      }
    }
  }

  # Pull the shared embedding across datasets; BPCells returns features x cells
  embedding <- rlang::with_options(
    as.matrix(t(x[[embedding_name, dataset_names]])),
    rlib_message_verbosity = "quiet"
  )
  if (verbose) {
    run <- .log_start("t-SNE", sprintf(
      "%s on '%s' (%s), %s", .log_plural(nrow(embedding), "cell"), embedding_name,
      .log_plural(ncol(embedding), "dim"), .log_plural(.resolve_threads(threads), "thread")
    ))
  }

  # Compute t-SNE on the concatenated embedding so coordinates are comparable across datasets
  tsne_coords <- add_tsne.default(
    embedding,
    perplexity = perplexity,
    max_iterations = max_iterations,
    n_components = n_components,
    seed = seed,
    threads = threads,
    verbose = verbose,
    tsne_params = tsne_params
  )

  # Name metadata columns by output_assay_name so distinct embeddings don't collide
  colnames(tsne_coords) <- paste0(output_assay_name, "_", seq_len(ncol(tsne_coords)))

  # Distribute the joint t-SNE coordinates back to each dataset's cell metadata
  for (i in seq_len(ncol(tsne_coords))) {
    col_values <- tsne_coords[, i]
    names(col_values) <- rownames(tsne_coords)
    x <- add_cell_metadata_col(
      x,
      values = col_values,
      col_name = colnames(tsne_coords)[i],
      overwrite = overwrite
    )
  }

  # Optionally persist as IterableMatrix assays for downstream matrix operations
  if (store_as_matrix) {
    x <- add_dimred_embeddings_as_assays(
      x,
      tsne_coords,
      dataset_names = dataset_names,
      assay_name = embedding_name,
      output_assay_name = output_assay_name,
      overwrite = overwrite
    )
  }

  if (verbose) {
    .log_finish(run, .embedding_added_summary(
      tsne_coords, assay = if (store_as_matrix) output_assay_name
    ))
  }

  return(x)
}
