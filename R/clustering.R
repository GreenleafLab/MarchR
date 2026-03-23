# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

########################################################################
# add_clusters() method definition
########################################################################

#' Add cluster labels to cell metadata
#'
#' Wrapper around \code{BPCells::cluster_cells_graph()} that extracts an
#' embedding from a MarchR object, clusters cells, and writes the resulting
#' labels back as a cell metadata column.
#'
#' @param x (matrix, MarchRProject) Input to cluster.
#' @param ... Additional arguments passed to specific methods.
#'
#' @details
#' This function delegates graph-based clustering to
#' \code{BPCells::cluster_cells_graph()}, then applies ArchR-compatible
#' post-processing: outlier reassignment, max-cluster merging, and
#' hierarchical relabeling.
#'
#' Users can configure the KNN method, graph construction, and graph clustering
#' algorithm by passing pre-parameterized BPCells functions, exactly as in
#' \code{IterativeLSI()}'s \code{cluster_method} parameter.
#'
#' For example, to use Leiden clustering at resolution 0.5 with annoy KNN:
#' \preformatted{
#'   add_clusters(proj,
#'     embedding_name = "RNA_PCA",
#'     knn_method = knn_annoy(k = 25),
#'     cluster_graph_method = cluster_graph_leiden(resolution = 0.5)
#'   )
#' }
#'
#' The defaults (\code{knn_hnsw(k = 20)}, \code{knn_to_snn_graph},
#' \code{cluster_graph_louvain(resolution = 0.8)}) match ArchR's
#' \code{addClusters()} defaults (Seurat's \code{FindNeighbors(k.param = 20)}
#' and \code{FindClusters(resolution = 0.8)}).
#'
#' @section Post-processing (matching ArchR):
#' After initial graph clustering, three post-processing steps are applied:
#' \enumerate{
#'   \item \strong{Outlier reassignment}: Clusters with fewer than
#'     \code{n_outlier} cells are dissolved — each outlier cell is reassigned
#'     to the most frequent cluster among its 10 nearest neighbors.
#'   \item \strong{Max-cluster merging}: If the number of clusters exceeds
#'     \code{max_clusters}, cluster centroids are hierarchically clustered
#'     and merged via \code{cutree}.
#'   \item \strong{Hierarchical relabeling}: Final clusters are relabeled
#'     \code{C1, C2, ...} in hierarchical order of their centroids, so
#'     similar clusters receive adjacent numbers.
#' }
#'
#' @section ArchR correspondence:
#' This function is analogous to ArchR's \code{addClusters()}.
#' ArchR's \code{method = "Seurat"} corresponds to Louvain clustering
#' (\code{cluster_graph_louvain}), which is MarchR's default.
#' ArchR's \code{knnAssign} maps to the \code{k} argument inside
#' \code{knn_method} (e.g. \code{knn_hnsw(k = 20)}).
#' ArchR's \code{nOutlier} maps to \code{n_outlier}.
#' ArchR's \code{maxClusters} maps to \code{max_clusters}.
#'
#' @seealso \code{BPCells::cluster_cells_graph()} \code{IterativeLSI()}
#'   \code{add_cell_metadata_col()}
#' @name add_clusters
NULL

#' @export
#' @noRd
add_clusters <- function(x, ...) {
  UseMethod("add_clusters")
}

#' @describeIn add_clusters Cluster a cells x dimensions embedding matrix
#'
#' @param x (matrix, dgCMatrix, IterableMatrix) An embedding to cluster.
#'   For \code{matrix} and \code{dgCMatrix}: rows are cells, columns are
#'   dimensions. For \code{IterableMatrix}: dimensions (features) x cells
#'   (following BPCells convention), which is transposed internally.
#' @param knn_method (function) BPCells KNN method. Default is
#'   \code{knn_hnsw(k = 20)}, matching ArchR/Seurat's \code{k.param = 20}.
#'   See \code{BPCells::knn_hnsw()}, \code{BPCells::knn_annoy()}.
#' @param knn_to_graph_method (function) BPCells graph construction method.
#'   Default is \code{knn_to_snn_graph}.
#'   See \code{BPCells::knn_to_snn_graph()}, \code{BPCells::knn_to_geodesic_graph()}.
#' @param cluster_graph_method (function) BPCells graph clustering method.
#'   Default is \code{cluster_graph_louvain(resolution = 0.8)}, matching
#'   ArchR/Seurat's default resolution.
#'   See \code{BPCells::cluster_graph_louvain()}, \code{BPCells::cluster_graph_leiden()}.
#'   \code{BPCells::cluster_graph_seurat()} also available (requires Seurat installation).
#' @param n_outlier (integer) Minimum cluster size. Clusters with fewer than
#'   this many cells are reassigned to the nearest larger cluster via KNN.
#'   Default is 5, matching ArchR's \code{nOutlier}.
#' @param max_clusters (integer) Maximum number of clusters. If the initial
#'   clustering exceeds this, clusters are merged via hierarchical clustering
#'   on cluster centroids. Default is 25, matching ArchR's \code{maxClusters}.
#'   Set to \code{NULL} to disable.
#' @param prefix (character) Prefix for cluster labels. Default is \code{"C"},
#'   producing labels \code{"C1"}, \code{"C2"}, etc.
#' @param seed (integer) Random seed for reproducibility.
#' @param threads (integer) Number of threads. Injected into BPCells functions
#'   via \code{partial_apply()}.
#' @param verbose (logical) Whether to print progress messages.
#' @return A named character vector of cluster labels (names = cell names).
#' @export
add_clusters.default <- function(
  x,
  knn_method = knn_hnsw(k = 20L),
  knn_to_graph_method = knn_to_snn_graph,
  cluster_graph_method = cluster_graph_louvain(resolution = 0.8),
  n_outlier = 5L,
  max_clusters = 25L,
  prefix = "C",
  seed = 1L,
  threads = 1L,
  verbose = FALSE,
  ...
) {
  # Convert IterableMatrix (features x cells) to dense (cells x dims)
  if (is(x, "IterableMatrix")) {
    x <- as.matrix(t(x))
  }
  # Convert dgCMatrix to dense matrix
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

  set.seed(seed)

  cluster_method <- partial_apply(
    cluster_cells_graph,
    knn_method = knn_method,
    knn_to_graph_method = knn_to_graph_method,
    cluster_graph_method = cluster_graph_method,
    threads = threads,
    .missing_args_error = FALSE
  )
  clusters <- cluster_method(x)
  names(clusters) <- rownames(x)

  # --- Post-processing (matching ArchR's addClusters) ---

  # 1. Reassign outlier clusters (< n_outlier cells) via KNN
  if (n_outlier > 0) {
    tab <- table(clusters)
    small_clusts <- names(tab[tab < n_outlier])
    if (length(small_clusts) > 0) {
      if (verbose) {
        message(sprintf(
          "Reassigning %d outlier cluster(s) with < %d cells",
          length(small_clusts), n_outlier
        ))
      }
      # Batch all outlier cells into a single KNN query to avoid rebuilding
      # the HNSW index per cluster
      all_outlier_idx <- which(clusters %in% small_clusts)
      non_outlier_idx <- which(!clusters %in% small_clusts)
      knn_res <- knn_method(
        data = x[non_outlier_idx, , drop = FALSE],
        query = x[all_outlier_idx, , drop = FALSE],
        k = min(10L, length(non_outlier_idx))
      )
      for (j in seq_along(all_outlier_idx)) {
        neighbor_clusters <- clusters[non_outlier_idx[knn_res$idx[j, ]]]
        clusters[all_outlier_idx[j]] <- names(sort(
          table(neighbor_clusters),
          decreasing = TRUE
        ))[1]
      }
    }
  }

  # 2. Merge clusters if exceeding max_clusters via hierarchical clustering
  if (!is.null(max_clusters) && length(unique(clusters)) > max_clusters) {
    if (verbose) {
      message(sprintf(
        "Merging %d clusters down to %d via hierarchical clustering",
        length(unique(clusters)), max_clusters
      ))
    }
    cluster_means <- .compute_cluster_means(x, clusters)
    hc <- stats::hclust(stats::dist(cluster_means))
    ct <- stats::cutree(hc, k = max_clusters)
    clusters <- ct[clusters]
    names(clusters) <- rownames(x)
  }

  # 3. Relabel clusters by hierarchical order (similar clusters get adjacent labels)
  unique_clusts <- unique(clusters)
  if (length(unique_clusts) > 1) {
    cluster_means <- .compute_cluster_means(x, clusters)
    hc <- stats::hclust(stats::dist(cluster_means))
    old_labels <- as.character(hc$labels[hc$order])
    new_labels <- paste0(prefix, seq_along(old_labels))
    label_map <- stats::setNames(new_labels, old_labels)
    clusters <- label_map[as.character(clusters)]
    names(clusters) <- rownames(x)
  } else {
    clusters <- rep(paste0(prefix, "1"), length(clusters))
    names(clusters) <- rownames(x)
  }

  if (verbose) {
    message(sprintf("Found %d clusters", length(unique(clusters))))
  }

  return(clusters)
}

#' Compute per-cluster mean coordinates in reduced dimension space
#'
#' @param mat (matrix) Cells x dimensions embedding matrix.
#' @param clusters (vector) Cluster labels, one per row of \code{mat}.
#' @return A matrix of cluster centroids (clusters x dimensions).
#' @keywords internal
#' @noRd
.compute_cluster_means <- function(mat, clusters) {
  unique_clusts <- unique(clusters)
  means <- matrix(
    nrow = length(unique_clusts),
    ncol = ncol(mat),
    dimnames = list(unique_clusts, colnames(mat))
  )
  for (cl in unique_clusts) {
    idx <- which(clusters == cl)
    means[cl, ] <- colMeans(mat[idx, , drop = FALSE])
  }
  means
}

#' @describeIn add_clusters Cluster cells in a MarchRDataset and store labels
#'   in cell metadata
#'
#' @param x (MarchRDataset) Dataset containing an embedding assay.
#' @param embedding_name (character) Name of the embedding assay to cluster on.
#'   If not provided and only one assay exists, it is auto-selected.
#' @param col_name (character) Name of the metadata column to write cluster
#'   labels to. Default is \code{"clusters"}.
#' @param overwrite (logical) If \code{TRUE}, overwrite an existing metadata
#'   column with the same name.
#' @return The modified MarchRDataset with cluster labels in cell metadata.
#' @export
add_clusters.MarchRDataset <- function(
  x,
  embedding_name = character(0),
  col_name = "clusters",
  knn_method = knn_hnsw(k = 20L),
  knn_to_graph_method = knn_to_snn_graph,
  cluster_graph_method = cluster_graph_louvain(resolution = 0.8),
  n_outlier = 5L,
  max_clusters = 25L,
  prefix = "C",
  seed = 1L,
  overwrite = FALSE,
  threads = 1L,
  verbose = FALSE,
  ...
) {
  assert_for(x, "MarchRDataset")
  assert_is_character(col_name)
  assert_len(col_name, 1)

  # Validate cell alignment
  if (!validate_cell_alignment(x)) {
    rlang::abort(
      "Cells must be aligned across matrices and fragments before clustering. Run align_cells() first."
    )
  }

  # Smart-select embedding name
  embedding_name <- select_assay_name(x, embedding_name)

  # Check overwrite
  if (
    !overwrite &&
    !is.null(x$cell_metadata) &&
    col_name %in% colnames(x$cell_metadata)
  ) {
    rlang::abort(sprintf(
      "Cell metadata column '%s' already exists. Use overwrite = TRUE to overwrite.",
      col_name
    ))
  }

  # Extract embedding (features x cells) -> transpose to (cells x dims)
  embedding <- as.matrix(t(x$matrices[[embedding_name]]))

  if (verbose) {
    log_progress(sprintf(
      "Clustering %d cells with %d dimensions from '%s'",
      nrow(embedding), ncol(embedding), embedding_name
    ))
  }

  clusters <- add_clusters.default(
    embedding,
    knn_method = knn_method,
    knn_to_graph_method = knn_to_graph_method,
    cluster_graph_method = cluster_graph_method,
    n_outlier = n_outlier,
    max_clusters = max_clusters,
    prefix = prefix,
    seed = seed,
    threads = threads,
    verbose = verbose
  )

  x <- add_cell_metadata_col(
    x,
    values = clusters,
    col_name = col_name,
    overwrite = overwrite
  )

  return(x)
}

#' @describeIn add_clusters Cluster cells in a MarchRProject and store labels
#'   in cell metadata
#'
#' @param x (MarchRProject) Project containing embedding assays.
#' @param embedding_name (character) Name of the embedding assay to cluster on
#'   (e.g. \code{"RNA_PCA"}, \code{"ATAC_LSI"}, \code{"Harmony"}).
#'   If not provided and only one dimensionality reduction exists, it is
#'   auto-selected.
#' @param dataset_names (character) Names of datasets to include. Defaults to
#'   all datasets.
#' @param col_name (character) Name of the metadata column to write cluster
#'   labels to. Default is \code{"clusters"}.
#' @param overwrite (logical) If \code{TRUE}, overwrite an existing metadata
#'   column with the same name.
#' @return The modified MarchRProject with cluster labels in cell metadata.
#' @details
#' The MarchRProject method extracts the joint embedding across all selected
#' datasets, clusters all cells together (so cluster labels are comparable
#' across datasets), then writes labels back to each dataset's cell metadata.
#' The joint clustering is performed on the concatenated embedding, which is
#' the correct approach when embeddings were computed jointly (e.g. via
#' \code{IterativeLSI()}, \code{PCA()}, or \code{run_harmony()}).
#' @export
add_clusters.MarchRProject <- function(
  x,
  embedding_name = character(0),
  dataset_names = character(0),
  col_name = "clusters",
  knn_method = knn_hnsw(k = 20L),
  knn_to_graph_method = knn_to_snn_graph,
  cluster_graph_method = cluster_graph_louvain(resolution = 0.8),
  n_outlier = 5L,
  max_clusters = 25L,
  prefix = "C",
  seed = 1L,
  overwrite = FALSE,
  threads = 1L,
  verbose = FALSE,
  ...
) {
  assert_for(x, "MarchRProject")
  assert_is_character(col_name)
  assert_len(col_name, 1)
  assert_is_character(dataset_names)
  assert_is_character(embedding_name)

  # Validate cell alignment
  alignment <- validate_cell_alignment(x)
  if (!all(unlist(alignment))) {
    rlang::abort(
      "All datasets must have aligned cells before clustering. Run align_cells() first."
    )
  }

  # Smart-select embedding name
  embedding_name <- select_embedding_name(x, embedding_name)

  # Select datasets
  dataset_names <- select_dataset_names(x, dataset_names)

  # Check that embedding assay exists in all selected datasets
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

  # Check overwrite across all datasets before clustering
  for (dset in dataset_names) {
    meta <- x$datasets[[dset]]$cell_metadata
    if (!overwrite && !is.null(meta) && col_name %in% colnames(meta)) {
      rlang::abort(sprintf(
        "Cell metadata column '%s' already exists in dataset '%s'. Use overwrite = TRUE to overwrite.",
        col_name, dset
      ))
    }
  }

  # Extract joint embedding across all datasets (features x cells) -> (cells x dims)
  if (verbose) {
    log_progress(sprintf("Extracting embedding '%s'", embedding_name))
  }
  embedding <- as.matrix(t(x[[embedding_name, dataset_names]]))

  # Cluster jointly across all datasets
  if (verbose) {
    log_progress(sprintf(
      "Clustering %d cells with %d dimensions",
      nrow(embedding), ncol(embedding)
    ))
  }
  clusters <- add_clusters.default(
    embedding,
    knn_method = knn_method,
    knn_to_graph_method = knn_to_graph_method,
    cluster_graph_method = cluster_graph_method,
    n_outlier = n_outlier,
    max_clusters = max_clusters,
    prefix = prefix,
    seed = seed,
    threads = threads,
    verbose = verbose
  )

  # Write cluster labels back to each dataset's cell metadata
  for (dset in dataset_names) {
    ds_cells <- cell_names(x$datasets[[dset]])
    ds_clusters <- clusters[ds_cells]
    x$datasets[[dset]] <- add_cell_metadata_col(
      x$datasets[[dset]],
      values = ds_clusters,
      col_name = col_name,
      overwrite = overwrite
    )
  }

  if (verbose) {
    log_progress(sprintf(
      "Added %d clusters as '%s' in cell metadata",
      length(unique(clusters)), col_name
    ))
  }

  return(x)
}

########################################################################
# Helper: select_embedding_name
########################################################################

#' Smart selection for an embedding assay name
#'
#' If \code{embedding_name} is provided, validates it exists as an assay.
#' If empty and exactly one dimensionality reduction exists, auto-selects
#' its name as the embedding assay. Otherwise, errors with available options.
#'
#' @param proj (MarchRProject) The project.
#' @param embedding_name (character) User-supplied embedding name, or
#'   \code{character(0)} for auto-selection.
#' @return (character) The resolved embedding assay name.
#' @keywords internal
select_embedding_name <- function(proj, embedding_name) {
  assert_for(proj, "MarchRProject")
  assert_is_character(embedding_name)

  all_assays <- unique(unlist(get_assay_names(proj)))

  if (length(embedding_name) == 0) {
    # Try auto-selecting from dim reduction names
    dr_names <- dim_reduction_names(proj)
    if (length(dr_names) == 1) {
      embedding_name <- dr_names
    } else if (length(dr_names) == 0) {
      rlang::abort(
        "No embedding_name provided and no dimensionality reductions found. Run IterativeLSI(), PCA(), or similar first."
      )
    } else {
      rlang::abort(sprintf(
        "Multiple dimensionality reductions found: %s. Please specify embedding_name explicitly.",
        paste(dr_names, collapse = ", ")
      ))
    }
  }

  assertthat::assert_that(
    length(embedding_name) == 1,
    msg = "embedding_name must be a single character string."
  )

  # Validate that the embedding exists as an assay
  if (!embedding_name %in% all_assays) {
    rlang::abort(sprintf(
      "Embedding assay '%s' not found. Available assays: %s",
      embedding_name,
      paste(all_assays, collapse = ", ")
    ))
  }

  return(embedding_name)
}