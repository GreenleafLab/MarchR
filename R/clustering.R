########################################################################
# add_clusters
########################################################################

#' Perform clustering and add labels to cell metadata
#'
#' Graph-based clustering via \code{BPCells::cluster_cells_graph()} with
#' ArchR-compatible post-processing: outlier reassignment, max-cluster
#' merging, and hierarchical relabeling.
#'
#' @param x (matrix, MarchRProject) Input to cluster.
#' @param ... Additional arguments passed to specific methods.
#'
#' @details
#' Defaults follow ArchR's \code{addClusters()}: SNN graph with k=20
#' (\code{FindNeighbors}), resolution 0.8, outlier reassignment
#' (\code{nOutlier = 5}), and max-cluster merging (\code{maxClusters = 25}).
#'
#' ArchR clusters with \code{Seurat::FindClusters()}, whereas MarchR defaults to \code{cluster_graph_leiden()}, so that clustering
#' works without the optional Seurat package. Leiden and Seurat's Louvain both
#' optimize modularity and the resolution parameter is on a comparable scale, but
#' labels are not identical. Pass \code{cluster_graph_method = cluster_graph_seurat(resolution = 0.8)} to reproduce ArchR exactly.
#'
#' Depth-correlated dimensions are already filtered during
#' \code{IterativeLSI()} / \code{LSI()} via \code{corr_cutoff}.
#'
#' @seealso \code{BPCells::cluster_cells_graph()}, \code{IterativeLSI()},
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
#' @param x (matrix, dgCMatrix, IterableMatrix) Embedding to cluster.
#' @param knn_method (function) KNN method. Default \code{knn_hnsw(k = 20L)}.
#' @param knn_to_graph_method (function) Graph construction. Default
#'   \code{knn_to_snn_graph}.
#' @param cluster_graph_method (function) Graph clustering. Default
#'   \code{cluster_graph_leiden(resolution = 0.8)}. Pass
#'   \code{cluster_graph_seurat(resolution = 0.8)} to use Seurat instead, which
#'   requires the optional Seurat package.
#' @param n_outlier (integer) Minimum cluster size; smaller clusters are
#'   reassigned via KNN; errors if every cluster is smaller. Default 5.
#' @param max_clusters (integer) Maximum clusters; excess merged via
#'   hierarchical clustering on centroids. Default 25. \code{NULL} to disable.
#' @param prefix (character) Label prefix. Default \code{"C"}.
#' @param seed (integer) Random seed.
#' @param threads (integer) Threads for the KNN search. Default runs single-threaded.
#'   Note that result is non-deterministic if threads > 1.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @return Named character vector of cluster labels.
#' @export
add_clusters.default <- function(
  x,
  knn_method = knn_hnsw(k = 20L),
  knn_to_graph_method = knn_to_snn_graph,
  cluster_graph_method = cluster_graph_leiden(resolution = 0.8),
  n_outlier = 5L,
  max_clusters = 25L,
  prefix = "C",
  seed = 1L,
  threads = NULL,
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  # Muffles BPCells' periodic note about dense conversion without using up its display slot.
  if (is(x, "IterableMatrix")) {
    x <- rlang::with_options(as.matrix(t(x)), rlib_message_verbosity = "quiet")
  }
  if (is(x, "dgCMatrix")) x <- as.matrix(x)

  assert_for(x, "matrix")
  assertthat::assert_that(!is.null(rownames(x)),
    msg = "Input matrix must have rownames (cell names).")
  assertthat::assert_that(nrow(x) >= 2,
    msg = "Input matrix must have at least 2 cells.")
  if (verbose) {
    run <- .log_start("Clustering", sprintf(
      "%s, %s", .log_plural(nrow(x), "cell"), .log_plural(ncol(x), "dim")
    ))
  }

  set.seed(seed)
  # Threaded knn_hnsw() is non-deterministic, so it needs an explicit request
  threads <- .resolve_threads(threads, default = 1L)

  clusters <- partial_apply(
    cluster_cells_graph,
    knn_method = knn_method,
    knn_to_graph_method = knn_to_graph_method,
    cluster_graph_method = .name_graph_rows(cluster_graph_method),
    threads = threads,
    verbose = FALSE,
    .missing_args_error = FALSE
  )(x)
  names(clusters) <- rownames(x)
  n_found <- length(unique(clusters))
  n_small <- 0L
  n_moved <- 0L

  # Reassign outlier cells (small clusters) to nearest large cluster
  if (n_outlier > 0) {
    tab <- table(clusters)
    small_clusts <- names(tab[tab < n_outlier])
    if (length(small_clusts) > 0) {
      all_outlier_idx <- which(clusters %in% small_clusts)
      non_outlier_idx <- which(!clusters %in% small_clusts)
      if (length(non_outlier_idx) == 0) {
        rlang::abort(c(
          sprintf(
            "All %d clusters have fewer than `n_outlier` = %d cells (largest has %d).",
            length(tab), n_outlier, max(tab)
          ),
          i = "Lower `n_outlier`, or set it to 0 to skip reassigning small clusters."
        ))
      }
      n_small <- length(small_clusts)
      n_moved <- length(all_outlier_idx)
      outlier_knn_method <- partial_apply(
        knn_method,
        k = min(10L, length(non_outlier_idx)),
        verbose = FALSE,
        .overwrite = TRUE,
        .missing_args_error = FALSE
      )
      knn_res <- outlier_knn_method(
        data = x[non_outlier_idx, , drop = FALSE],
        query = x[all_outlier_idx, , drop = FALSE]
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

  n_unmerged <- length(unique(clusters))
  clusters <- .merge_clusters(x, clusters, max_clusters)

  # Relabel so similar clusters get adjacent numbers (C1, C2, ...)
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
    n_final <- length(unique(clusters))
    found <- paste("Found", .log_plural(n_found, "cluster"))
    if (n_small > 0) {
      found <- sprintf("%s, reassigned %s (%s)", found, .log_plural(n_small, "small cluster"),
                       .log_plural(n_moved, "cell"))
    }
    if (n_final < n_unmerged) found <- paste0(found, ", merged to ", .log_count(n_final))
    .log_step(found, since = run$start)
    .log_finish(run, .log_plural(n_final, "cluster"))
  }

  return(clusters)
}


#' @describeIn add_clusters Cluster cells across datasets in a MarchRProject
#'
#' @param x (MarchRProject) Project containing embedding assays.
#' @param embedding_name (character) Embedding to cluster on. Auto-selected
#'   if only one exists.
#' @param dataset_names (character) Datasets to include. Default all.
#' @param col_name (character) Metadata column for labels. Default
#'   \code{"clusters"}.
#' @param overwrite (logical) Overwrite existing column.
#' @return Modified MarchRProject with cluster labels in cell metadata.
#' @export
add_clusters.MarchRProject <- function(
  x,
  embedding_name = character(0),
  dataset_names = character(0),
  col_name = "clusters",
  knn_method = knn_hnsw(k = 20L),
  knn_to_graph_method = knn_to_snn_graph,
  cluster_graph_method = cluster_graph_leiden(resolution = 0.8),
  n_outlier = 5L,
  max_clusters = 25L,
  prefix = "C",
  seed = 1L,
  overwrite = FALSE,
  threads = NULL,
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(x, "MarchRProject")
  assert_is_character(col_name)
  assert_len(col_name, 1)
  assert_is_character(dataset_names)
  assert_is_character(embedding_name)

  alignment <- validate_cell_alignment(x)
  if (!all(unlist(alignment))) {
    rlang::abort(
      "All datasets must have aligned cells before clustering. Run align_cells() first."
    )
  }

  embedding_name <- select_embedding_name(x, embedding_name)
  dataset_names <- select_dataset_names(x, dataset_names)

  for (dset in dataset_names) {
    if (!embedding_name %in% names(x$datasets[[dset]]$matrices)) {
      rlang::abort(sprintf(
        "Embedding assay '%s' not found in dataset '%s'. Available assays: %s",
        embedding_name, dset,
        paste(names(x$datasets[[dset]]$matrices), collapse = ", ")
      ))
    }
  }

  for (dset in dataset_names) {
    meta <- x$datasets[[dset]]$cell_metadata
    if (!overwrite && !is.null(meta) && col_name %in% colnames(meta)) {
      rlang::abort(sprintf(
        "Cell metadata column '%s' already exists in dataset '%s'. Use overwrite = TRUE to overwrite.",
        col_name, dset
      ))
    }
  }

  embedding <- rlang::with_options(
    as.matrix(t(x[[embedding_name, dataset_names]])),
    rlib_message_verbosity = "quiet"
  )
  if (verbose) {
    run <- .log_start("Clustering", sprintf(
      "%s on '%s' (%s)", .log_plural(nrow(embedding), "cell"), embedding_name,
      .log_plural(ncol(embedding), "dim")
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
    .log_finish(run, sprintf(
      "added cell metadata column '%s' (%s)", col_name, .log_plural(length(unique(clusters)), "cluster")
    ))
  }

  return(x)
}

# Seurat needs rownames on the SNN graph; BPCells' graphs have none.
.name_graph_rows <- function(cluster_graph_method) function(mat, ...) {
  if (is.null(rownames(mat))) rownames(mat) <- colnames(mat) <- seq_len(nrow(mat))
  cluster_graph_method(mat, ...)
}

# .name_graph_rows() inside a cluster_cells_graph() partial.
.name_cluster_graph_rows <- function(cluster_method) {
  graph_method <- attr(cluster_method, "args")$cluster_graph_method
  if (is.null(graph_method)) return(cluster_method)
  partial_apply(cluster_method, cluster_graph_method = .name_graph_rows(graph_method))
}

########################################################################
# select_embedding_name
########################################################################

#' Auto-select or validate an embedding assay name
#' @param proj (MarchRProject)
#' @param embedding_name (character) Name or \code{character(0)} for auto-selection.
#' @return Resolved embedding name.
#' @keywords internal
select_embedding_name <- function(proj, embedding_name) {
  assert_for(proj, "MarchRProject")
  assert_is_character(embedding_name)

  all_assays <- unique(unlist(get_assay_names(proj)))

  if (length(embedding_name) == 0) {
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

  if (!embedding_name %in% all_assays) {
    rlang::abort(sprintf(
      "Embedding assay '%s' not found. Available assays: %s",
      embedding_name,
      paste(all_assays, collapse = ", ")
    ))
  }

  return(embedding_name)
}

#' @keywords internal
#' @noRd
.compute_cluster_means <- function(mat, clusters) {
  unique_clusts <- unique(clusters)
  means <- purrr::map(unique_clusts, function(cl) {
    colMeans(mat[clusters == cl, , drop = FALSE])
  }) %>% do.call(rbind, .)
  rownames(means) <- unique_clusts
  colnames(means) <- colnames(mat)
  means
}

#' Merge clusters via hierarchical clustering on centroids
#' @keywords internal
#' @noRd
.merge_clusters <- function(mat, clusters, max_clusters) {
  if (is.null(max_clusters) || length(unique(clusters)) <= max_clusters) {
    return(droplevels(as.factor(clusters)))
  }
  cluster_means <- .compute_cluster_means(mat, clusters)
  hc <- stats::hclust(stats::dist(cluster_means))
  ct <- stats::cutree(hc, k = max_clusters)
  merged <- ct[as.character(clusters)]
  names(merged) <- names(clusters)
  droplevels(as.factor(merged))
}