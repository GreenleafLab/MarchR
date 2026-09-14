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
#' @param td (integer) Diffusion time - number of matrix power iterations.
#'   Higher values produce more smoothing. Default is 3 (matching ArchR).
#' @param ka (integer) Auto-tune parameter - normalize distances by the
#'   ka-th nearest neighbor distance to equalize effective neighborhood
#'   sizes across density variations. Default is 4.
#' @param knn_method (function) BPCells KNN method. Default is
#'   \code{knn_hnsw(k = 15L)}. Put KNN-specific arguments such as \code{k},
#'   \code{metric}, or \code{ef} inside the partial function. See
#'   \code{BPCells::knn_hnsw()} and \code{BPCells::knn_annoy()}.
#' @param epsilon (numeric) Kernel bandwidth. Distances are transformed via
#'   `exp(-(d/epsilon)^2)`. Set to 0 for unweighted KNN. Default is 1.
#' @param sample_cells (integer; optional) Maximum block size for sub-sampling cells.
#'   If total cells exceed this, they are split into blocks for memory efficiency.
#'   Default is 5000. Set to NULL to use all cells in one block.
#' @param n_rep (integer) Number of imputation replicates to average.
#'   Default is 2.
#' @param seed (integer) Random seed. Default is 1.
#' @param verbose (logical) Whether to print progress. Default is TRUE.
#'
#' @return The MarchRProject with imputation weights stored in
#'   `proj$impute_weights`.
#'
#' @details
#' **ArchR correspondence**: This function corresponds to ArchR's `addImputeWeights()`.
#'  MarchR uses BPCells KNN (\code{knn_hnsw}/\code{knn_annoy}) instead of \code{nabor::knn()}
#'
#' @seealso
#' \code{\link{get_impute_weights}} for retrieving weights
#' \code{\link{impute_matrix}} for applying imputation to a matrix
#' \code{BPCells::knn_hnsw}, \code{BPCells::knn_annoy} for KNN methods
#'
#' @export
add_impute_weights <- function(
  proj,
  embedding_name = character(0),
  dims_to_use = NULL,
  td = 3L,
  ka = 4L,
  knn_method = knn_hnsw(k = 15L),
  epsilon = 1,
  sample_cells = 5000L,
  n_rep = 2L,
  seed = 1L,
  verbose = TRUE
) {
  assert_that(inherits(proj, "MarchRProject"))
  td <- as.integer(td)
  ka <- as.integer(ka)
  n_rep <- as.integer(n_rep)
  assert_that(is.integer(td), td >= 1L)
  assert_that(is.integer(ka), ka >= 0L)
  assert_that(is.numeric(epsilon), epsilon >= 0)
  assert_that(is.integer(n_rep), n_rep >= 1L)
  assert_that(is.function(knn_method))

  # Resolve which dimensionality reduction to use for building the KNN graph
  embedding_name <- select_embedding_name(proj, embedding_name)
  mat_dr <- as.matrix(t(proj[[embedding_name]]))

  # Restrict dimensions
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

  if (!is.null(sample_cells) && sample_cells < n_cells) {
    n_blocks <- max(round(n_cells / sample_cells), 1L)
    bin_size <- as.integer(ceiling(n_cells / n_blocks))
  } else {
    bin_size <- n_cells
    n_rep <- 1L
  }

  set.seed(seed)

  # Weight matrices are written to disk to avoid holding large sparse
  # matrices in memory across all replicates and blocks simultaneously
  weight_dir <- tempfile("impute_weights_")
  dir.create(weight_dir, recursive = TRUE)

  if (verbose) {
    message(sprintf(
      "Computing MAGIC imputation weights (td=%d, ka=%d, blocks~%d cells, %d reps)",
      td, ka, bin_size, n_rep
    ))
  }

  weight_list <- lapply(seq_len(n_rep), function(rep_i) {
    if (verbose) message(sprintf("  Replicate %d of %d", rep_i, n_rep))

    idx <- sample(seq_len(n_cells), n_cells)
    blocks <- split(cell_names[idx], ceiling(seq_along(idx) / bin_size))

    block_weights <- lapply(seq_along(blocks), function(block_i) {
      ix <- blocks[[block_i]]
      nx <- length(ix)
      block_data <- mat_dr[ix, , drop = FALSE]

      # Build the local KNN graph
      knn_result <- knn_method(data = block_data)
      knn_idx <- knn_result$idx
      knn_dist <- knn_result$dist
      k <- ncol(knn_idx)

      # Normalize distances by the ka-th neighbor distance
      if (ka > 0) {
        knn_dist <- knn_dist / knn_dist[, ka]
      }

      # Convert KNN distances to a sparse affinity matrix using a Gaussian kernel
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

      w <- w + t(w)
      if (epsilon > 0) {
        w@x <- exp(-(w@x / epsilon^2))
      }
      w <- w / Matrix::rowSums(w)
      wt <- w
      for (i in seq_len(td)) {
        wt <- wt %*% w
      }

      rownames(wt) <- ix
      colnames(wt) <- ix

      # Flush blocks to disk
      block_dir <- tempfile(
        pattern = sprintf("impute_rep%d_block%d_", rep_i, block_i),
        tmpdir = weight_dir
      )
      write_matrix_dir(
        as(wt, "dgCMatrix") %>% as("IterableMatrix"),
        block_dir,
        compress = TRUE
      )
    })

    block_weights
  })

  # Attach weights and their disk directory to the project for later imputation
  proj$impute_weights <- list(
    weights = weight_list,
    weight_dir = weight_dir,
    params = list(
      embedding_name = embedding_name,
      td = td,
      ka = ka,
      epsilon = epsilon
    )
  )

  if (verbose) message("Completed MAGIC imputation weights.")

  return(proj)
}


#' Get imputation weights from a MarchRProject
#'
#' Retrieves the MAGIC diffusion weight matrices stored by `add_impute_weights()`.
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
#' @param mat (matrix, dgCMatrix, or IterableMatrix) Feature-by-cell matrix to impute.
#' @param impute_weights Impute weights object from `get_impute_weights()`.
#' @param verbose (logical) Whether to print progress. Default is FALSE.
#'
#' @return A dense matrix (features x cells) with imputed values.
#'
#' @details
#' For each replicate and block, the function subsets `mat` to the block's
#' cells and multiplies by the sparse diffusion weights:
#' `imputed_block = t(W %*% t(mat[, block_cells]))`.
#' Each replicate must cover all input cells exactly once. Replicate outputs
#' are aligned by cell name before averaging, regardless of block order.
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
  assert_that(is.list(weight_list), length(weight_list) > 0L,
              msg = "Impute weights must contain at least one replicate.")
  all_cell_names <- colnames(mat)
  assert_that(
    !is.null(all_cell_names), !anyNA(all_cell_names),
    !anyDuplicated(all_cell_names), all(nzchar(all_cell_names)),
    msg = "Matrix must have unique, non-missing cell names to match impute weights."
  )

  impute_mat <- lapply(seq_along(weight_list), function(rep_i) {
    if (verbose) message(sprintf("Imputing replicate %d of %d", rep_i, length(weight_list)))

    blocks <- weight_list[[rep_i]]
    assert_that(is.list(blocks), length(blocks) > 0L,
                msg = "Each imputation replicate must contain at least one block.")

    block_results <- lapply(seq_along(blocks), function(block_i) {
      w <- blocks[[block_i]]
      bn <- colnames(w)
      rn <- rownames(w)
      assert_that(
        !is.null(bn), !is.null(rn), !anyNA(bn), !anyNA(rn),
        !anyDuplicated(bn), !anyDuplicated(rn),
        all(nzchar(bn)), all(nzchar(rn)), setequal(bn, rn),
        msg = "Each imputation block must have matching, unique row and column cell names."
      )

      missing <- bn[!bn %in% all_cell_names]
      if (length(missing) > 0) {
        stop(sprintf(
          "%d cells from impute weights not found in matrix. Re-run add_impute_weights().",
          length(missing)
        ))
      }

      # Materialize only this block's columns
      block_mat <- as.matrix(mat[, bn, drop = FALSE])

      t(w %*% t(block_mat))
    })

    rep_result <- do.call(cbind, block_results)
    assert_that(
      !anyDuplicated(colnames(rep_result)),
      setequal(colnames(rep_result), all_cell_names),
      msg = "Each imputation replicate must cover every matrix cell exactly once. Re-run add_impute_weights()."
    )
    rep_result[, all_cell_names, drop = FALSE]
  })

  # Replicates have independent shuffled block orders: align BEFORE averaging.
  result <- Reduce("+", impute_mat) / length(impute_mat)
  result <- result[, all_cell_names, drop = FALSE]

  as.matrix(result)
}
