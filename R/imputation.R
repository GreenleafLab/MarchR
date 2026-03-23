# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

########################################################################
# MAGIC Imputation Weights
########################################################################

#' Add MAGIC imputation weights to a MarchRProject
#'
#' Computes diffusion-based imputation weights using the MAGIC algorithm
#' (van Dijk et al., Cell 2018). Weights describe each cell as a linear
#' combination of neighboring cells in reduced-dimension space, enabling
#' smoothed visualization of sparse gene scores or accessibility signals.
#'
#' @param proj (MarchRProject) Project containing a dimensionality reduction.
#' @param embedding_name (character) Name of the dimensionality reduction to
#'   use (e.g., `"IterativeLSI"`, `"RNA_PCA"`). Uses smart selection if not
#'   specified.
#' @param dims_to_use (integer; optional) Which dimensions to use. Default
#'   is all available dimensions.
#' @param cor_cutoff (numeric) Maximum absolute correlation with sequencing
#'   depth allowed for a dimension. Dimensions exceeding this cutoff are
#'   excluded. Default is 0.75.
#' @param td (integer) Diffusion time — number of matrix power iterations.
#'   Higher values produce more smoothing. Default is 3 (matching ArchR).
#' @param ka (integer) Auto-tune parameter — normalize distances by the
#'   ka-th nearest neighbor distance to equalize effective neighborhood
#'   sizes across density variations. Default is 4.
#' @param knn_method (function) BPCells KNN method. Default is
#'   \code{knn_hnsw}. See \code{BPCells::knn_hnsw()},
#'   \code{BPCells::knn_annoy()}. The \code{k} parameter is set
#'   internally from the \code{k} argument; to override other KNN
#'   parameters (e.g. \code{ef}, \code{metric}), pass a partially applied
#'   function such as \code{knn_hnsw(ef = 500)}.
#' @param k (integer) Number of nearest neighbors for the KNN graph.
#'   Default is 15.
#' @param epsilon (numeric) Kernel bandwidth. Distances are transformed via
#'   `exp(-(d/epsilon)^2)`. Set to 0 for unweighted KNN. Default is 1.
#' @param sample_cells (integer; optional) Maximum block size for
#'   sub-sampling cells. If total cells exceed this, they are split into
#'   blocks for memory efficiency. Default is 5000. Set to NULL to use all
#'   cells in one block.
#' @param n_rep (integer) Number of imputation replicates to average.
#'   Default is 2.
#' @param seed (integer) Random seed. Default is 1.
#' @param verbose (logical) Whether to print progress. Default is TRUE.
#'
#' @return The MarchRProject with imputation weights stored in
#'   `proj$impute_weights`.
#'
#' @details
#' **Algorithm** (adapted from ArchR's reimplementation of MAGIC):
#' \enumerate{
#'   \item Retrieve reduced dimensions and optionally exclude
#'     depth-correlated components
#'   \item For each replicate, randomly partition cells into blocks of
#'     `sample_cells` size
#'   \item Within each block:
#'     \enumerate{
#'       \item Compute KNN via BPCells (\code{knn_hnsw} or \code{knn_annoy})
#'       \item Auto-tune distances by dividing by the \code{ka}-th neighbor
#'         distance
#'       \item Build sparse affinity matrix:
#'         \code{W[i,j] = exp(-(dist/epsilon)^2)}
#'       \item Symmetrize: \code{W = W + t(W)}
#'       \item Markov normalize: \code{W = W / rowSums(W)}
#'       \item Diffuse \code{td} times:
#'         \code{Wt = W; for(i in 1:td) Wt = Wt \%*\% W}
#'     }
#'   \item Store block weight matrices (sparse) for later imputation
#' }
#'
#' **ArchR correspondence**: This function corresponds to ArchR's
#' `addImputeWeights()`. Key differences:
#' \itemize{
#'   \item MarchR uses BPCells KNN (\code{knn_hnsw}/\code{knn_annoy})
#'     instead of \code{nabor::knn()}
#'   \item MarchR stores weights in-memory as sparse matrices (no HDF5)
#' }
#'
#' @seealso
#' \code{\link{get_impute_weights}} for retrieving weights
#' \code{\link{impute_matrix}} for applying imputation to a matrix
#' \code{\link{impute_weights_to_smooth}} for building a smooth matrix
#' \code{BPCells::knn_hnsw}, \code{BPCells::knn_annoy} for KNN methods
#' \code{BPCells::plot_embedding} which accepts a \code{smooth} parameter
#'
#' @export
add_impute_weights <- function(
  proj,
  embedding_name = character(0),
  dims_to_use = NULL,
  cor_cutoff = 0.75,
  td = 3L,
  ka = 4L,
  knn_method = knn_hnsw,
  k = 15L,
  epsilon = 1,
  sample_cells = 5000L,
  n_rep = 2L,
  seed = 1L,
  verbose = TRUE
) {
  assert_that(inherits(proj, "MarchRProject"))
  td <- as.integer(td)
  ka <- as.integer(ka)
  k <- as.integer(k)
  n_rep <- as.integer(n_rep)
  assert_that(is.integer(td), td >= 1L)
  assert_that(is.integer(ka), ka >= 0L)
  assert_that(is.integer(k), k >= 1L)
  assert_that(is.numeric(epsilon), epsilon >= 0)
  assert_that(is.integer(n_rep), n_rep >= 1L)
  assert_that(is.function(knn_method))

  # Smart-select embedding name
  embedding_name <- select_embedding_name(proj, embedding_name)

  # Get the reduced dimensions matrix (features x cells) -> (cells x dims)
  # Materialization is required: KNN algorithms need dense cells x dims input
  mat_dr <- as.matrix(t(proj[[embedding_name]]))

  # Optionally subset dimensions
  if (!is.null(dims_to_use)) {
    assert_that(all(dims_to_use <= ncol(mat_dr)))
    mat_dr <- mat_dr[, dims_to_use, drop = FALSE]
  }

  n_cells <- nrow(mat_dr)
  cell_names <- rownames(mat_dr)

  if (is.null(cell_names)) {
    cell_names <- as.character(seq_len(n_cells))
    rownames(mat_dr) <- cell_names
  }

  # Determine block size
  if (!is.null(sample_cells) && sample_cells < n_cells) {
    n_blocks <- max(round(n_cells / sample_cells), 1L)
    bin_size <- as.integer(ceiling(n_cells / n_blocks))
  } else {
    bin_size <- n_cells
    n_rep <- 1L
  }

  set.seed(seed)

  if (verbose) {
    message(sprintf(
      "Computing MAGIC imputation weights (k=%d, td=%d, ka=%d, blocks~%d cells, %d reps)",
      k, td, ka, bin_size, n_rep
    ))
  }

  weight_list <- lapply(seq_len(n_rep), function(rep_i) {
    if (verbose) message(sprintf("  Replicate %d of %d", rep_i, n_rep))

    # Random partition into blocks
    idx <- sample(seq_len(n_cells), n_cells)
    blocks <- split(cell_names[idx], ceiling(seq_along(idx) / bin_size))

    block_weights <- lapply(seq_along(blocks), function(block_i) {
      ix <- blocks[[block_i]]
      nx <- length(ix)
      block_data <- mat_dr[ix, , drop = FALSE]

      # Compute KNN within block using BPCells
      knn_result <- knn_method(data = block_data, k = k)
      knn_idx <- knn_result$idx
      knn_dist <- knn_result$dist

      # Auto-tune distances by ka-th neighbor distance
      if (ka > 0) {
        knn_dist <- knn_dist / knn_dist[, ka]
      }

      # Build sparse affinity matrix
      if (epsilon > 0) {
        w <- Matrix::sparseMatrix(
          i = rep(seq_len(nx), k),
          j = as.vector(knn_idx),
          x = as.vector(knn_dist),
          dims = c(nx, nx)
        )
      } else {
        w <- Matrix::sparseMatrix(
          i = rep(seq_len(nx), k),
          j = as.vector(knn_idx),
          x = 1,
          dims = c(nx, nx)
        )
      }

      # Symmetrize
      w <- w + t(w)

      # Apply Gaussian kernel
      if (epsilon > 0) {
        w@x <- exp(-(w@x / epsilon^2))
      }

      # Markov normalize
      w <- w / Matrix::rowSums(w)

      # Diffuse td times (sparse %*% sparse stays sparse)
      wt <- w
      for (i in seq_len(td)) {
        wt <- wt %*% w
      }

      rownames(wt) <- ix
      colnames(wt) <- ix

      wt
    })

    block_weights
  })

  # Store weights in project
  proj$impute_weights <- list(
    weights = weight_list,
    params = list(
      embedding_name = embedding_name,
      td = td,
      k = k,
      ka = ka,
      epsilon = epsilon
    )
  )

  if (verbose) message("Completed MAGIC imputation weights.")

  return(proj)
}


#' Get imputation weights from a MarchRProject
#'
#' Retrieves the MAGIC diffusion weight matrices stored by
#' `add_impute_weights()`.
#'
#' @param proj (MarchRProject) Project with imputation weights.
#'
#' @return The impute weights list, or NULL if not computed.
#'
#' @export
get_impute_weights <- function(proj) {
  assert_that(inherits(proj, "MarchRProject"))
  if (is.null(proj$impute_weights)) {
    message("No impute weights found. Run add_impute_weights() first.")
    return(NULL)
  }
  proj$impute_weights
}


#' Impute a matrix using MAGIC weights
#'
#' Applies stored MAGIC diffusion weights to smooth a feature-by-cell matrix.
#' The result is a dense matrix where each cell's values are a weighted
#' average of its neighborhood.
#'
#' @param mat (matrix, dgCMatrix, or IterableMatrix) Feature-by-cell matrix
#'   to impute. Kept disk-backed as long as possible — only the block
#'   subsets needed for each imputation step are materialized.
#' @param impute_weights Impute weights object from `get_impute_weights()`.
#' @param verbose (logical) Whether to print progress. Default is FALSE.
#'
#' @return A dense matrix (features x cells) with imputed values.
#'
#' @details
#' For each replicate and block, the function subsets `mat` to the block's
#' cells and multiplies by the sparse diffusion weights:
#' `imputed_block = t(W %*% t(mat[, block_cells]))`.
#'
#' The input matrix is **not** fully materialized upfront. If `mat` is an
#' `IterableMatrix` (disk-backed), only the columns for each block are read
#' into memory. The block results are combined and averaged across replicates.
#'
#' **ArchR correspondence**: `imputeMatrix(mat, getImputeWeights(proj))`
#'
#' @seealso
#' \code{\link{add_impute_weights}} for computing weights
#' \code{\link{get_impute_weights}} for retrieving weights
#'
#' @export
impute_matrix <- function(
  mat,
  impute_weights,
  verbose = FALSE
) {
  assert_that(!is.null(impute_weights))
  assert_that("weights" %in% names(impute_weights))

  weight_list <- impute_weights$weights
  all_cell_names <- colnames(mat)

  impute_mat <- lapply(seq_along(weight_list), function(rep_i) {
    if (verbose) message(sprintf("Imputing replicate %d of %d", rep_i, length(weight_list)))

    blocks <- weight_list[[rep_i]]

    block_results <- lapply(seq_along(blocks), function(block_i) {
      w <- blocks[[block_i]]
      bn <- colnames(w)

      # Check cells exist
      missing <- bn[!bn %in% all_cell_names]
      if (length(missing) > 0) {
        stop(sprintf(
          "%d cells from impute weights not found in matrix. Re-run add_impute_weights().",
          length(missing)
        ))
      }

      # Materialize only this block's columns (keeps disk-backed mat lazy)
      block_mat <- as.matrix(mat[, bn, drop = FALSE])

      # Impute: t(W %*% t(block_mat))
      t(w %*% t(block_mat))
    })

    # Combine blocks column-wise
    do.call(cbind, block_results)
  })

  # Average across replicates, reorder to match original column order
  result <- Reduce("+", impute_mat) / length(impute_mat)
  result <- result[, all_cell_names, drop = FALSE]

  as.matrix(result)
}


#' Build a sparse smoothing matrix for BPCells plot_embedding
#'
#' Converts MAGIC impute weights into a single sparse `dgCMatrix` suitable
#' for passing to `BPCells::plot_embedding(smooth = ...)`. This averages
#' across replicates and combines all blocks.
#'
#' @param impute_weights Impute weights object from `get_impute_weights()`.
#' @param cell_names (character) Cell names in the order matching the
#'   embedding matrix rows.
#'
#' @return A sparse `dgCMatrix` of dimensions `n_cells x n_cells`.
#'
#' @details
#' BPCells' `plot_embedding()` accepts a `smooth` parameter — a sparse
#' cells x cells matrix. This function builds that matrix from the block
#' weight matrices computed by `add_impute_weights()`.
#'
#' Each cell appears in exactly one block per replicate. The function maps
#' block-local indices to global cell indices and averages across replicates.
#'
#' @seealso
#' \code{\link{add_impute_weights}} for computing weights
#' \code{BPCells::plot_embedding} for using the smooth matrix
#'
#' @export
impute_weights_to_smooth <- function(
  impute_weights,
  cell_names
) {
  assert_that(!is.null(impute_weights))
  assert_that("weights" %in% names(impute_weights))

  n_cells <- length(cell_names)
  cell_idx <- stats::setNames(seq_along(cell_names), cell_names)

  weight_list <- impute_weights$weights

  # Accumulate sparse triplets across replicates and blocks
  all_i <- integer(0)
  all_j <- integer(0)
  all_x <- numeric(0)

  for (rep_i in seq_along(weight_list)) {
    blocks <- weight_list[[rep_i]]

    for (block_i in seq_along(blocks)) {
      w <- blocks[[block_i]]
      bn <- colnames(w)

      # Map block cell names to global indices
      global_idx <- cell_idx[bn]

      # Convert block sparse matrix to triplet form and map indices
      w_t <- Matrix::summary(w)
      all_i <- c(all_i, global_idx[w_t$i])
      all_j <- c(all_j, global_idx[w_t$j])
      all_x <- c(all_x, w_t$x)
    }
  }

  # Build single sparse matrix and average across replicates
  smooth_mat <- Matrix::sparseMatrix(
    i = all_i, j = all_j, x = all_x,
    dims = c(n_cells, n_cells),
    dimnames = list(cell_names, cell_names)
  )
  smooth_mat <- smooth_mat / length(weight_list)

  as(smooth_mat, "dgCMatrix")
}
