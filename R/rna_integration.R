########################################################################
# scRNA reference integration / label transfer
########################################################################

#' Integrate scATAC gene scores with an scRNA reference
#'
#' Aligns ATAC cells to an scRNA-seq reference via CCA, transferring reference
#' cell-type labels and (optionally) imputing a per-cell gene expression matrix.
#'
#' @param proj (MarchRProject) Project holding both the ATAC datasets and the
#'   scRNA reference dataset.
#' @param reference_dataset_name (character) Name of the dataset carrying the
#'   scRNA reference assay and cell-type labels.
#' @param method (character) `"marchr"` (default, native BPCells anchor transfer) or
#'   `"seurat"` (requires Seurat). Default `"marchr"`.
#' @param atac_dataset_names (character) ATAC datasets to integrate. Defaults to
#'   every non-reference dataset that carries `use_matrix`.
#' @param use_matrix (character) ATAC gene activity assay name. Default `"GeneScoreMatrix"`.
#' @param rna_assay_name (character) Reference expression assay name. Default `"RNA"`.
#' @param reduced_dims (character) Reduced-dimension embedding used to weight
#'   label transfer and imputation. Default `"IterativeLSI"`.
#' @param reduction (character) Anchor reduction. Only `"cca"` is available under
#'   `method = "marchr"`. Default `"cca"`.
#' @param group_rna (character) Reference metadata column holding the labels to transfer.
#' @param matrix_name (character) Output assay name. Default `"GeneIntegrationMatrix"`.
#' @param group_atac,group_rna_constraint,group_list (character/list; optional)
#'   Constraints pairing ATAC groups to reference groups.
#' @param sample_cells_atac,sample_cells_rna (integer) Block / sampling caps for
#'   ATAC and RNA cells. Default 10000 each. `sample_cells_atac` applies to
#'   `method = "seurat"` only.
#' @param embedding_atac,embedding_rna (matrix; optional) Embeddings used for
#'   density-aware blocking and sampling. `embedding_atac` applies to
#'   `method = "seurat"` only.
#' @param dims_to_use (integer) Embedding dimensions to use. Default `1:30`.
#' @param corr_cutoff (numeric) Drop dimensions correlated with sequencing
#'   depth above this value. Default 0.75.
#' @param scale_dims (logical; optional) Whether to z-score embedding dimensions.
#' @param n_genes (integer) Variable features for anchor finding. Default 2000.
#' @param knn_method (function) KNN backend for anchor finding and weighting. Default
#'   \code{knn_hnsw}. Pass \code{knn_annoy(n_trees = 50)} to match Seurat's backend.
#'   Applies to \code{method = "marchr"} only.
#' @param use_imputation (logical) Smooth gene scores via MAGIC before
#'   integration. Default TRUE.
#' @param transfer_params (list) Extra arguments forwarded to label transfer.
#'   `method = "marchr"` accepts `k.weight` and `sd.weight` only.
#' @param add_matrix_to_project (logical) Build the imputed `GeneIntegrationMatrix`
#'   expression assay and attach it to each ATAC dataset. When FALSE, only the
#'   predicted-label metadata columns are written. Default TRUE.
#' @param scale_to (numeric) Column sum target for the output matrix. Default 10000.
#' @param name_cell,name_group,name_score (character) Output metadata column
#'   names for the matched reference cell, transferred label, and label score.
#' @param genes_use (character; optional) Override the shared gene set.
#' @param threads (integer) Threads for the normalization and `matrix_stats()` passes. Default `1L`;
#'   not read from `set_threads()`.
#' @param seed (integer) Random seed. Default 1.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @param overwrite (logical) Overwrite existing columns / assay. Default FALSE.
#' @param ... Passed to methods.
#'
#' @return The MarchRProject with predicted-label metadata columns and, when
#'   `add_matrix_to_project = TRUE`, the integrated expression assay added to each
#'   ATAC dataset.
#'
#' @details
#' **ArchR correspondence**: corresponds to ArchR's `addGeneIntegrationMatrix()`.
#' ArchR wraps `Seurat::FindTransferAnchors()` / `TransferData()`; `method = "seurat"`
#' reproduces that path, and `method = "marchr"` reimplements it on BPCells primitives.
#'
#' The native path differs from Seurat in three documented ways. Anchors are found once per
#' constrained group over all cells rather than per sampled block, because the block loop
#' existed only to bound Seurat's dense cell-by-cell cross-product. When every anchor
#' receives an identical support score, all scores are set to 1 rather than propagating the
#' `NaN` that Seurat's percentile rescaling produces. Only `reduction = "cca"` is
#' implemented; `"pcaproject"` and `"rpca"` require `method = "seurat"`.
#'
#' `sample_cells_atac` and `embedding_atac` are ignored when `method = "marchr"`.
#'
#' @export
add_gene_integration_matrix <- function(proj, ...) {
  UseMethod("add_gene_integration_matrix")
}

#' @rdname add_gene_integration_matrix
#' @export
add_gene_integration_matrix.MarchRProject <- function(
  proj,
  reference_dataset_name,
  method                = c("marchr", "seurat"),
  atac_dataset_names    = character(0),
  use_matrix            = "GeneScoreMatrix",
  rna_assay_name        = "RNA",
  reduced_dims          = "IterativeLSI",
  reduction             = "cca",
  group_rna,
  matrix_name           = "GeneIntegrationMatrix",
  group_atac            = NULL,
  group_rna_constraint  = NULL,
  group_list            = NULL,
  sample_cells_atac     = 10000L,
  sample_cells_rna      = 10000L,
  embedding_atac        = NULL,
  embedding_rna         = NULL,
  dims_to_use           = 1:30,
  corr_cutoff           = 0.75,
  scale_dims            = NULL,
  n_genes               = 2000L,
  knn_method            = knn_hnsw,
  use_imputation        = TRUE,
  transfer_params       = list(),
  add_matrix_to_project = TRUE,
  scale_to              = 10000,
  name_cell             = "predictedCell",
  name_group            = "predictedGroup",
  name_score            = "predictedScore",
  genes_use             = NULL,
  threads               = 1L,
  seed                  = 1L,
  verbose               = getOption("MarchR.verbose", FALSE),
  overwrite             = FALSE,
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(proj, "MarchRProject")
  assert_for(reference_dataset_name, "character")
  assert_for(group_rna, "character")
  assert_len(sample_cells_atac, 1)
  assert_greater_than_zero(sample_cells_atac)
  method <- match.arg(method)
  if (identical(method, "seurat") && !requireNamespace("Seurat", quietly = TRUE)) {
    rlang::abort(
      "method = 'seurat' requires Seurat. Install: install.packages('Seurat'), or use method = 'marchr'."
    )
  }
  if (identical(method, "marchr")) {
    if (!identical(reduction, "cca")) {
      rlang::abort(sprintf(
        "method = 'marchr' supports reduction = 'cca' only (got '%s'). Use method = 'seurat'.",
        reduction
      ))
    }
    unmapped <- setdiff(names(transfer_params), c("k.weight", "sd.weight"))
    if (length(unmapped) > 0L) {
      rlang::abort(c(
        sprintf("transfer_params entries not supported by method = 'marchr': %s.",
                toString(unmapped)),
        i = "Supported: k.weight, sd.weight. Use method = 'seurat' for the full set."
      ))
    }
  }
  if (identical(method, "marchr") &&
      (!is.null(embedding_atac) || !identical(as.integer(sample_cells_atac), 10000L))) {
    rlang::warn(paste0("method = 'marchr' integrates all cells at once; ",
                       "sample_cells_atac and embedding_atac are ignored."))
  }

  if (length(atac_dataset_names) == 0L) {
    atac_dataset_names <- setdiff(names(proj$datasets), reference_dataset_name)
    atac_dataset_names <- Filter(function(d) {
      use_matrix %in% names(proj$datasets[[d]]$matrices)
    }, atac_dataset_names)
  }

  ref_meta <- get_cell_metadata(proj, dataset_names = reference_dataset_name)
  if (!group_rna %in% colnames(ref_meta)) {
    rlang::abort(sprintf("group_rna column '%s' not found in the reference dataset.", group_rna))
  }

  rna_mat    <- get_matrix(proj, assay_name = rna_assay_name,
                           dataset_name = reference_dataset_name)
  gene_score <- proj[[use_matrix, atac_dataset_names]]

  shared_genes <- .intersect_integration_genes(
    rna_features = rownames(rna_mat),
    gene_score_features = rownames(gene_score)
  )
  feature_set <- if (is.null(genes_use)) shared_genes else genes_use

  rna_ids    <- colnames(rna_mat)
  atac_cells <- colnames(gene_score)
  weight_emb <- .get_weight_reduction(proj, reduced_dims, atac_dataset_names,
                                      dims_to_use, corr_cutoff, scale_dims)

  atac_meta <- if (!is.null(group_atac)) {
    get_cell_metadata(proj, dataset_names = atac_dataset_names)
  } else {
    NULL
  }
  constrained <- !is.null(group_list) || !is.null(group_atac)
  groups <- .build_integration_groups(
    atac_cells           = atac_cells,
    rna_cells            = rna_ids,
    group_atac           = group_atac,
    group_rna_constraint = group_rna_constraint,
    group_list           = group_list,
    atac_meta            = atac_meta,
    rna_meta             = ref_meta
  )

  out_dir     <- file.path(proj$dir, paste0(matrix_name, "_", seed))
  staging_dir <- NULL
  if (isTRUE(add_matrix_to_project)) {
    if (dir.exists(out_dir)) {
      if (!overwrite) {
        rlang::abort(sprintf(
          "Output directory '%s' already exists; set overwrite = TRUE.", out_dir
        ))
      }
      unlink(out_dir, recursive = TRUE)
    }
    staging_dir <- tempfile("matched_rna_blocks_")
    dir.create(staging_dir, recursive = TRUE)
    on.exit(unlink(staging_dir, recursive = TRUE), add = TRUE)
  }

  if (identical(method, "seurat")) {
    block_specs <- list()
    for (gname in names(groups)) {
      blocks <- .assign_integration_blocks(groups[[gname]]$ATAC, sample_cells_atac,
                                           embedding_atac, seed)
      rna_g <- groups[[gname]]$RNA
      for (bi in seq_along(blocks)) {
        rna_sample <- if (length(rna_g) <= sample_cells_rna) {
          rna_g
        } else {
          .sample_rna_cells(rna_g, sample_cells_rna, embedding_rna, seed)
        }
        block_specs[[length(block_specs) + 1L]] <- list(
          atac = blocks[[bi]], rna = rna_sample
        )
      }
    }
    n_blocks <- length(block_specs)
  }

  if (verbose) {
    run <- .log_start("Gene integration", paste0(
      sprintf(
        "%s (%s) vs '%s' (%s), %s", .log_plural(length(atac_cells), "ATAC cell"),
        .log_plural(length(atac_dataset_names), "dataset"), reference_dataset_name,
        .log_plural(length(rna_ids), "cell"), .log_plural(length(shared_genes), "shared gene")
      ),
      if (constrained) paste0(", ", .log_plural(length(groups), "constrained group")),
      if (identical(method, "seurat")) {
        sprintf(", %s (~%s)", .log_plural(n_blocks, "block"),
                .log_plural(ceiling(length(atac_cells) / n_blocks), "cell"))
      },
      sprintf(", method '%s'", method)
    ))
  }

  if (identical(method, "marchr")) {
    results <- .run_integration_marchr(
      gene_score       = gene_score,
      rna_mat          = rna_mat,
      groups           = groups,
      feature_set      = feature_set,
      ref_meta         = ref_meta,
      group_rna        = group_rna,
      weight_emb       = weight_emb,
      n_genes          = n_genes,
      knn_method       = knn_method,
      use_imputation   = use_imputation,
      transfer_params  = transfer_params,
      build_matrix     = add_matrix_to_project,
      scale_to         = scale_to,
      staging_dir      = staging_dir,
      sample_cells_rna = sample_cells_rna,
      embedding_rna    = embedding_rna,
      seed             = seed,
      threads          = threads,
      constrained      = constrained,
      verbose          = verbose
    )
  } else {
    # A dense cast would allocate ~5 GB on a large reference; keep counts sparse.
    rna_counts <- as(rna_mat[shared_genes, ], "dgCMatrix")
    seurat_rna <- suppressWarnings(Seurat::CreateSeuratObject(counts = rna_counts))
    seurat_rna$Group <- as.character(ref_meta[rna_ids, group_rna])
    seurat_rna <- Seurat::NormalizeData(seurat_rna, verbose = FALSE)

    # Restrict every per-block step to the RNA reference subset's variable features
    # (~2k) so ScaleData / CCA / TransferData don't operate on the full shared set.
    results <- lapply(seq_along(block_specs), function(i) {
      t0          <- steady_clock_seconds_rcpp()
      spec        <- block_specs[[i]]
      block_cells <- spec$atac

      ref <- Seurat::FindVariableFeatures(seurat_rna[, spec$rna], nfeatures = n_genes,
                                          verbose = FALSE)
      ref <- Seurat::ScaleData(ref, verbose = FALSE)
      use_features <- intersect(Seurat::VariableFeatures(ref), feature_set)

      we <- weight_emb[block_cells, , drop = FALSE]
      # Dense only when imputation needs the matmul; otherwise sparse keeps the
      # peak dominated by Seurat's scale.data instead of a duplicate dense input.
      if (isTRUE(use_imputation)) {
        block_mat <- rlang::with_options(
          as.matrix(gene_score[use_features, block_cells]), rlib_message_verbosity = "quiet"
        )
        block_mat <- .impute_block(block_mat, we, seed = seed)
      } else {
        block_mat <- as(gene_score[use_features, block_cells], "dgCMatrix")
      }
      # Relabel to safe synthetic ids so Seurat cannot munge cell names, then
      # restore positionally (CreateSeuratObject preserves order).
      safe_ids <- paste0("cell", seq_along(block_cells))
      colnames(block_mat) <- safe_ids
      rownames(we) <- safe_ids

      res <- .run_integration_block(
        ref             = ref,
        gene_block      = block_mat,
        weight_emb      = we,
        genes_use       = use_features,
        reduction       = reduction,
        transfer_params = transfer_params,
        build_matrix    = add_matrix_to_project
      )
      res$match_df$cell_names <- block_cells

      if (isTRUE(add_matrix_to_project)) {
        colnames(res$matched_rna) <- block_cells
        block_dir <- file.path(staging_dir, paste0("block_", i))
        .spill_matched_rna_block(res$matched_rna, scale_to = scale_to,
                                 out_dir = block_dir)
        res$matched_rna <- block_dir
        gc()
      }
      if (verbose) {
        .log_step(sprintf(
          "Block %d/%d: transferred %s to %s", i, n_blocks,
          if (isTRUE(add_matrix_to_project)) "labels and expression" else "labels",
          .log_plural(length(block_cells), "cell")
        ), since = t0)
      }
      res
    })
  }

  df_all <- do.call(rbind, lapply(results, `[[`, "match_df"))

  write_pred <- function(proj, col_name, vals) {
    named <- stats::setNames(vals, df_all$cell_names)
    for (d in atac_dataset_names) {
      cells_d <- colnames(get_matrix(proj, assay_name = use_matrix, dataset_name = d))
      proj <- add_cell_metadata_col(proj, named[cells_d], col_name,
                                    dataset_name = d, overwrite = overwrite)
    }
    proj
  }
  proj <- write_pred(proj, name_group, df_all$predicted_group)
  proj <- write_pred(proj, name_score, df_all$predicted_score)
  proj <- write_pred(proj, name_cell,  df_all$predicted_cell)

  if (isTRUE(add_matrix_to_project)) {
    t0 <- steady_clock_seconds_rcpp()
    gim <- if (identical(method, "marchr")) {
      group_mats <- lapply(results, `[[`, "matched_rna")
      combined <- if (length(group_mats) == 1L) group_mats[[1]] else do.call(cbind, group_mats)
      rlang::with_options(
        write_matrix_dir(combined, out_dir, compress = TRUE), rlib_message_verbosity = "quiet"
      )
      open_matrix_dir(out_dir)
    } else {
      block_paths <- vapply(results, `[[`, character(1), "matched_rna")
      .build_integration_matrix(block_paths, out_dir = out_dir)
    }
    for (d in atac_dataset_names) {
      cells_d <- colnames(get_matrix(proj, assay_name = use_matrix, dataset_name = d))
      proj    <- add_matrix(proj, gim[, cells_d], mat_name = matrix_name,
                            dataset_name = d, prefix_cells = FALSE,
                            overwrite = overwrite)
    }
    if (verbose) {
      .log_step(sprintf("Wrote %s (%s x %s)", matrix_name, .log_plural(nrow(gim), "gene"),
                        .log_plural(ncol(gim), "cell")), since = t0)
    }
  }
  if (verbose) {
    .log_finish(run, paste0(
      "added cell metadata columns ",
      paste0("'", c(name_group, name_score, name_cell), "'", collapse = ", "),
      if (isTRUE(add_matrix_to_project)) sprintf(", assay '%s'", matrix_name)
    ))
  }
  proj
}

# Per-group ATAC/RNA pairing. NULL constraints -> one all-vs-all group.
.build_integration_groups <- function(atac_cells, rna_cells, group_atac,
                                      group_rna_constraint, group_list,
                                      atac_meta, rna_meta) {
  if (is.null(group_list) && is.null(group_atac)) {
    return(list(All = list(ATAC = atac_cells, RNA = rna_cells)))
  }
  if (is.null(group_list)) {
    atac_grp      <- as.character(atac_meta[atac_cells, group_atac])
    rna_grp       <- as.character(rna_meta[rna_cells, group_rna_constraint])
    shared_levels <- intersect(unique(atac_grp), unique(rna_grp))
    group_list <- stats::setNames(lapply(shared_levels, function(lvl) {
      list(ATAC = atac_cells[atac_grp == lvl], RNA = rna_cells[rna_grp == lvl])
    }), shared_levels)
  }
  assigned <- unlist(lapply(group_list, function(g) g$ATAC), use.names = FALSE)
  if (!setequal(assigned, atac_cells) || anyDuplicated(assigned) > 0L) {
    rlang::abort(
      "Constrained integration requires every ATAC cell to appear in exactly one group."
    )
  }
  group_list
}

# kde2d density per cell; uniform fallback if MASS is absent or no embedding.
.integration_density <- function(cells, embedding) {
  if (is.null(embedding) || !requireNamespace("MASS", quietly = TRUE)) {
    return(stats::setNames(rep(1, length(cells)), cells))
  }
  emb  <- embedding[cells, 1:2, drop = FALSE]
  dens <- MASS::kde2d(emb[, 1], emb[, 2], n = 50)
  ix   <- findInterval(emb[, 1], dens$x)
  iy   <- findInterval(emb[, 2], dens$y)
  ix[ix < 1L] <- 1L
  iy[iy < 1L] <- 1L
  w <- dens$z[cbind(pmin(ix, nrow(dens$z)), pmin(iy, ncol(dens$z)))]
  stats::setNames(w / sum(w), cells)
}

.intersect_integration_genes <- function(rna_features, gene_score_features) {
  shared <- gene_score_features[gene_score_features %in% rna_features]
  if (length(shared) < 5L) {
    rlang::abort(sprintf(
      "Found %d shared genes between the RNA assay and the gene-score matrix; need at least 5.",
      length(shared)
    ))
  }
  shared
}

.sample_rna_cells <- function(cells, sample_cells_rna, embedding_rna, seed) {
  if (length(cells) <= sample_cells_rna) {
    return(cells)
  }
  prob <- .integration_density(cells, embedding_rna)
  withr::with_seed(seed, sample(cells, size = sample_cells_rna, prob = prob[cells]))
}

.normalize_cols_to <- function(mat, scale_to = 10000) {
  col_sums <- Matrix::colSums(mat)
  scale <- rep(0, length(col_sums))
  nz <- col_sums != 0
  scale[nz] <- scale_to / col_sums[nz]
  scaled <- mat %*% Matrix::Diagonal(x = scale)
  dimnames(scaled) <- dimnames(mat)
  scaled
}

.scale_for_cca_bpcells <- function(mat, scale_factor = 1e4, scale_max = 10,
                                   normalization = c("library", "log1p", "none"),
                                   threads = 1L) {
  normalization <- match.arg(normalization)
  if (!is(mat, "IterableMatrix") && canCoerce(mat, "IterableMatrix")) {
    mat <- as(mat, "IterableMatrix")
  }
  mat <- switch(
    normalization,
    library = normalize_log(mat, scale_factor = scale_factor, threads = threads),
    log1p   = log1p(mat),
    none    = mat
  )
  mat <- .row_standardize_bpcells(mat, threads = threads)
  .clamp_bpcells(mat, upper = scale_max)
}

.row_standardize_bpcells <- function(mat, threads = 1L) {
  stats <- matrix_stats(mat, row_stats = "variance", threads = threads)
  means <- stats$row_stats["mean", ]
  vars <- stats$row_stats["variance", ]
  sds <- sqrt(vars)
  sds[!is.finite(sds) | sds == 0] <- 1
  centered <- mat - means
  centered / sds
}

.clamp_bpcells <- function(mat, lower = -Inf, upper = Inf) {
  if (is.finite(upper)) {
    mat <- min_scalar(mat, upper)
  }
  if (is.finite(lower)) {
    mat <- min_scalar(mat * -1, -lower) * -1
  }
  mat
}

.cca_dim_reduction <- function(fitted_params, feature_names) {
  dim_reduction <- DimReduction(
    fitted_params = fitted_params,
    feature_names = feature_names
  )
  class(dim_reduction) <- c("CCA", class(dim_reduction))
  dim_reduction
}

# t() is a free flag flip, so shifting rows of the transpose shifts columns of the original.
.standardize_cols_bpcells <- function(mat, threads = 1L) {
  cs <- matrix_stats(mat, col_stats = "variance", threads = threads)$col_stats
  sds <- sqrt(cs["variance", ])
  sds[!is.finite(sds) | sds == 0] <- 1
  t((t(mat) - as.numeric(cs["mean", ])) / as.numeric(sds))
}

# The reference-by-query cross-product is never formed. Centering leaves both matrices
# dense, so a matrix-free operator beats handing BPCells the lazy product by ~70x.
.cca_bpcells <- function(reference, query, n_dims, scale_factor = 1e4, scale_max = 10,
                         normalization_reference = "library",
                         normalization_query = "library",
                         l2_norm = TRUE, threads = 1L) {
  if (!identical(rownames(reference), rownames(query))) {
    rlang::abort(
      "CCA requires reference and query to share identical feature rows in the same order."
    )
  }
  max_dims <- min(nrow(reference), ncol(reference), ncol(query)) - 1L
  n_dims <- min(as.integer(n_dims), as.integer(max_dims))
  if (n_dims < 1L) {
    rlang::abort("CCA requires at least two features and two cells per side.")
  }

  ref_scaled <- .standardize_cols_bpcells(
    .scale_for_cca_bpcells(reference, scale_factor = scale_factor,
                           scale_max = scale_max,
                           normalization = normalization_reference,
                           threads = threads),
    threads = threads
  )
  query_scaled <- .standardize_cols_bpcells(
    .scale_for_cca_bpcells(query, scale_factor = scale_factor,
                           scale_max = scale_max,
                           normalization = normalization_query,
                           threads = threads),
    threads = threads
  )

  ref_dir <- tempfile("cca_ref_")
  query_dir <- tempfile("cca_query_")
  on.exit(unlink(c(ref_dir, query_dir), recursive = TRUE), add = TRUE)

  # Flushed because the operator re-reads both matrices on every Lanczos step.
  ref_flushed <- rlang::with_options(write_matrix_dir(
    convert_matrix_type(ref_scaled, type = "float"), ref_dir, compress = TRUE
  ), rlib_message_verbosity = "quiet")
  query_flushed <- rlang::with_options(write_matrix_dir(
    convert_matrix_type(query_scaled, type = "float"), query_dir, compress = TRUE
  ), rlib_message_verbosity = "quiet")

  fit <- RSpectra::svds(
    A = function(w, args) as.numeric(t(args$ref) %*% as.numeric(args$query %*% w)),
    Atrans = function(z, args) as.numeric(t(args$query) %*% as.numeric(args$ref %*% z)),
    k = n_dims, nu = n_dims, nv = n_dims,
    dim = c(ncol(ref_flushed), ncol(query_flushed)),
    args = list(ref = ref_flushed, query = query_flushed)
  )

  ref_emb <- fit$u
  query_emb <- fit$v
  signs <- ifelse(ref_emb[1, ] < 0, -1, 1)
  ref_emb <- sweep(ref_emb, 2, signs, `*`)
  query_emb <- sweep(query_emb, 2, signs, `*`)
  if (isTRUE(l2_norm)) {
    ref_emb <- .l2_norm_rows(ref_emb)
    query_emb <- .l2_norm_rows(query_emb)
  }
  rownames(ref_emb) <- colnames(reference)
  rownames(query_emb) <- colnames(query)
  colnames(ref_emb) <- paste0("CCA_", seq_len(n_dims))
  colnames(query_emb) <- paste0("CCA_", seq_len(n_dims))

  fitted_params <- list(
    n_dimensions = n_dims,
    singular_values = fit$d[seq_len(n_dims)],
    scale_factor = scale_factor,
    scale_max = scale_max,
    l2_norm = l2_norm
  )
  dim_reduction <- .cca_dim_reduction(
    fitted_params = fitted_params,
    feature_names = rownames(reference)
  )

  list(reference = ref_emb, query = query_emb, dim_reduction = dim_reduction)
}

.l2_norm_rows <- function(mat) {
  norm <- sqrt(rowSums(mat^2))
  norm[!is.finite(norm) | norm == 0] <- 1
  mat / norm
}

.select_features_vst <- function(mat, n_features = 2000L, loess_span = 0.3,
                                 clip_max = NULL, threads = 1L) {
  if (!is(mat, "IterableMatrix") && canCoerce(mat, "IterableMatrix")) {
    mat <- as(mat, "IterableMatrix")
  }
  assert_for(mat, "IterableMatrix")
  if (is.null(clip_max)) clip_max <- sqrt(ncol(mat))

  stats <- matrix_stats(mat, row_stats = "variance", threads = threads)
  means <- stats$row_stats["mean", ]
  vars <- stats$row_stats["variance", ]

  expected_sd <- rep(1, length(means))
  fit_rows <- vars > 0 & means > 0
  if (sum(fit_rows) >= 2L) {
    fit_df <- data.frame(lm = log10(means[fit_rows]), lv = log10(vars[fit_rows]))
    fit <- stats::loess(lv ~ lm, data = fit_df, span = loess_span)
    expected_sd[fit_rows] <- sqrt(10^stats::predict(fit, fit_df$lm))
  }
  expected_sd[!is.finite(expected_sd) | expected_sd <= 0] <- 1

  standardized <- .clamp_bpcells((mat - means) / expected_sd, upper = clip_max)
  sv <- matrix_stats(standardized, row_stats = "variance",
                     threads = threads)$row_stats["variance", ]
  names(sv) <- rownames(mat)

  head(names(sort(sv, decreasing = TRUE)), min(as.integer(n_features), length(sv)))
}

# nn_ab[i, ] holds query indices nearest reference cell i; nn_ba[j, ] the reverse.
.mutual_nearest_neighbors <- function(nn_ab, nn_ba, k_anchor = 5L) {
  k <- min(as.integer(k_anchor), ncol(nn_ab), ncol(nn_ba))
  if (k < k_anchor) {
    rlang::warn(sprintf("k_anchor = %d exceeds available neighbours; using %d.", k_anchor, k))
  }
  ab <- nn_ab[, seq_len(k), drop = FALSE]
  ba <- nn_ba[, seq_len(k), drop = FALSE]

  cell1 <- rep(seq_len(nrow(ab)), times = k)
  cell2 <- as.vector(ab)
  reciprocated <- Matrix::rowSums(ba[cell2, , drop = FALSE] == cell1) > 0

  data.frame(cell1 = cell1[reciprocated], cell2 = cell2[reciprocated])
}

# Scores live in a joint index space where query indices are offset past the reference block.
.score_anchors <- function(anchors, nn_aa, nn_ab, nn_ba, nn_bb, k_score = 30L) {
  k <- min(as.integer(k_score), ncol(nn_aa), ncol(nn_ab), ncol(nn_ba), ncol(nn_bb))
  offset <- nrow(nn_aa)

  nbr_a <- cbind(nn_aa[, seq_len(k), drop = FALSE],
                 nn_ab[, seq_len(k), drop = FALSE] + offset)
  nbr_b <- cbind(nn_ba[, seq_len(k), drop = FALSE],
                 nn_bb[, seq_len(k), drop = FALSE] + offset)

  raw <- vapply(seq_len(nrow(anchors)), function(p) {
    length(intersect(nbr_a[anchors$cell1[p], ], nbr_b[anchors$cell2[p], ]))
  }, integer(1))

  hi <- stats::quantile(raw, 0.9, names = FALSE)
  lo <- stats::quantile(raw, 0.01, names = FALSE)
  # An all-equal score set collapses the percentile range, which would divide by zero.
  anchors$score <- if (hi > lo) {
    pmin(pmax((raw - lo) / (hi - lo), 0), 1)
  } else {
    rep(1, length(raw))
  }
  anchors
}

.find_transfer_anchors_marchr <- function(ref_mat, query_mat, features,
                                          n_dims = 30L, k_anchor = 5L, k_score = 30L,
                                          normalization_reference = "library",
                                          knn_method = knn_hnsw,
                                          threads = 1L) {
  cca <- .cca_bpcells(ref_mat[features, ], query_mat[features, ],
                      n_dims = n_dims,
                      normalization_reference = normalization_reference,
                      normalization_query = "log1p",
                      threads = threads)
  a <- cca$reference
  b <- cca$query

  k <- min(max(as.integer(k_anchor), as.integer(k_score)), nrow(a), nrow(b))
  knn_k <- partial_apply(knn_method, k = k, verbose = FALSE, .overwrite = TRUE,
                         .missing_args_error = FALSE)
  nn_aa <- knn_k(a)$idx
  nn_bb <- knn_k(b)$idx
  nn_ab <- knn_k(b, query = a)$idx
  nn_ba <- knn_k(a, query = b)$idx

  anchors <- .mutual_nearest_neighbors(nn_ab, nn_ba, k_anchor = k_anchor)
  if (nrow(anchors) == 0L) {
    rlang::abort(c(
      "No mutual nearest-neighbor anchors found between reference and query.",
      i = sprintf("%d reference cells, %d query cells, k_anchor = %d.",
                  nrow(a), nrow(b), k_anchor),
      i = "Increase k_anchor, widen the feature set, or relax group constraints."
    ))
  }
  structure(.score_anchors(anchors, nn_aa, nn_ab, nn_ba, nn_bb, k_score = k_score),
            n_dims = ncol(a))
}

.anchor_weights <- function(anchors, weight_emb, k_weight = 50L, sd_weight = 1,
                            knn_method = knn_hnsw) {
  anchor_cells <- sort(unique(anchors$cell2))
  k <- min(as.integer(k_weight), length(anchor_cells))
  if (k < k_weight) {
    rlang::warn(sprintf("k_weight = %d exceeds %d anchor cells; using %d.",
                        k_weight, length(anchor_cells), k))
  }
  n_query <- nrow(weight_emb)

  nn <- partial_apply(knn_method, k = k, verbose = FALSE, .overwrite = TRUE,
                      .missing_args_error = FALSE)(
    weight_emb[anchor_cells, , drop = FALSE], query = weight_emb
  )
  sim <- 1 - nn$dist / nn$dist[, k]
  sim[!is.finite(sim)] <- 0

  # One anchor cell can back several anchors, so fan each hit onto every sharing row.
  anchor_by_cell <- split(seq_len(nrow(anchors)), anchors$cell2)
  hit_cells <- anchor_cells[as.vector(nn$idx)]
  hits <- anchor_by_cell[as.character(hit_cells)]
  n_hit <- lengths(hits)

  rank_of <- rep(rep(seq_len(k), each = n_query), n_hit)
  anchor_row <- unlist(hits, use.names = FALSE)
  query_col <- rep(rep(seq_len(n_query), times = k), n_hit)
  similarity <- rep(as.vector(sim), n_hit)

  ord <- order(query_col, rank_of)
  within <- sequence(rle(query_col[ord])$lengths)
  keep <- ord[within <= k]
  anchor_row <- anchor_row[keep]
  query_col <- query_col[keep]
  similarity <- similarity[keep]

  x <- 1 - exp(-similarity * anchors$score[anchor_row] / (2 / sd_weight)^2)
  w <- Matrix::sparseMatrix(i = anchor_row, j = query_col, x = x,
                            dims = c(nrow(anchors), n_query))

  col_sums <- Matrix::colSums(w)
  col_sums[col_sums == 0] <- 1
  w %*% Matrix::Diagonal(x = 1 / col_sums)
}

.transfer_data_marchr <- function(anchors, refdata, weight_emb, ref_cells, query_cells,
                                  k_weight = 50L, sd_weight = 1,
                                  knn_method = knn_hnsw) {
  w <- .anchor_weights(anchors, weight_emb, k_weight = k_weight,
                       sd_weight = sd_weight, knn_method = knn_method)

  labels <- factor(as.character(refdata)[anchors$cell1])
  indicator <- Matrix::sparseMatrix(
    i = seq_along(labels), j = as.integer(labels), x = 1,
    dims = c(length(labels), nlevels(labels))
  )
  colnames(indicator) <- levels(labels)

  scores <- as.matrix(Matrix::crossprod(w, indicator))
  best <- max.col(scores, ties.method = "first")

  trip <- Matrix::summary(w)
  ord <- order(trip$j, -trip$x)
  first <- ord[!duplicated(trip$j[ord])]
  predicted_cell <- rep(NA_character_, length(query_cells))
  predicted_cell[trip$j[first]] <- ref_cells[anchors$cell1[trip$i[first]]]

  list(
    predicted_id = stats::setNames(colnames(scores)[best], query_cells),
    predicted_score = stats::setNames(scores[cbind(seq_len(nrow(scores)), best)],
                                      query_cells),
    predicted_cell = stats::setNames(predicted_cell, query_cells),
    weights = w
  )
}

# The gene x query product is the only dense object here, so it is chunked and spilled.
.transfer_expression_chunked <- function(weights, ref_expr, query_cells, scale_to,
                                         out_dir, chunk_size = 10000L) {
  staging <- tempfile("matched_rna_chunks_")
  dir.create(staging, recursive = TRUE)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)

  starts <- seq(1L, length(query_cells), by = chunk_size)
  chunk_paths <- character(length(starts))

  for (ci in seq_along(starts)) {
    cols <- seq(starts[ci], min(starts[ci] + chunk_size - 1L, length(query_cells)))
    block <- as(ref_expr %*% weights[, cols, drop = FALSE], "CsparseMatrix")
    colnames(block) <- query_cells[cols]
    chunk_paths[ci] <- file.path(staging, paste0("chunk_", ci))
    .spill_matched_rna_block(block, scale_to = scale_to, out_dir = chunk_paths[ci])
  }

  .build_integration_matrix(chunk_paths, out_dir = out_dir)
}

# Density-stratified interleave of ATAC cells into blocks of ~sample_cells_atac.
.assign_integration_blocks <- function(atac_cells, sample_cells_atac,
                                       embedding_atac, seed) {
  if (length(atac_cells) <= sample_cells_atac) {
    return(list(atac_cells))
  }
  withr::with_seed(seed, {
    if (is.null(embedding_atac)) {
      ordered <- sample(atac_cells)
    } else {
      w       <- .integration_density(atac_cells, embedding_atac)
      ordered <- atac_cells[order(w)]
    }
  })
  n_blocks <- ceiling(length(atac_cells) / sample_cells_atac)
  lapply(seq_len(n_blocks), function(i) ordered[seq(i, length(ordered), n_blocks)])
}

# Cells x dims embedding used as the TransferData weight.reduction.
.get_weight_reduction <- function(proj, reduced_dims, dataset_names, dims_to_use,
                                  corr_cutoff, scale_dims) {
  mat_dr <- rlang::with_options(
    as.matrix(t(proj[[reduced_dims, dataset_names]])), rlib_message_verbosity = "quiet"
  )
  if (!is.null(dims_to_use)) {
    dims_to_use <- dims_to_use[dims_to_use <= ncol(mat_dr)]
    mat_dr      <- mat_dr[, dims_to_use, drop = FALSE]
  }
  if (!is.null(corr_cutoff)) {
    cm        <- get_cell_metadata(proj)
    depth_col <- intersect(c("n_frags", "nFrags", "ReadsInTSS"), colnames(cm))
    if (length(depth_col) > 0L) {
      depth  <- cm[rownames(mat_dr), depth_col[1]]
      keep   <- apply(mat_dr, 2, function(d) abs(stats::cor(d, depth)) <= corr_cutoff)
      mat_dr <- mat_dr[, keep, drop = FALSE]
    }
  }
  if (isTRUE(scale_dims)) {
    mat_dr <- t(.scale_dims(t(mat_dr)))
  }
  mat_dr
}

# CCA anchor finding + per-block label / nearest-cell / expression transfer.
.run_integration_block <- function(ref, gene_block, weight_emb, genes_use,
                                   reduction, transfer_params, build_matrix) {
  log_block   <- log1p(gene_block)
  dummy       <- log_block[head(seq_len(nrow(log_block)), 5L), , drop = FALSE]
  seurat_atac <- suppressWarnings(Seurat::CreateSeuratObject(counts = as.matrix(dummy)))
  seurat_atac[["GeneScore"]] <- Seurat::CreateAssayObject(counts = log_block)
  Seurat::DefaultAssay(seurat_atac) <- "GeneScore"
  seurat_atac <- Seurat::ScaleData(seurat_atac, verbose = FALSE)

  anchors <- Seurat::FindTransferAnchors(
    reference = ref,
    query     = seurat_atac,
    reduction = reduction,
    features  = genes_use,
    verbose   = FALSE
  )

  weight_reduc <- Seurat::CreateDimReducObject(
    embeddings = weight_emb[colnames(seurat_atac), , drop = FALSE],
    key        = "LSI_",
    assay      = Seurat::DefaultAssay(seurat_atac)
  )
  base_params <- utils::modifyList(
    transfer_params,
    list(anchorset        = anchors,
         weight.reduction = weight_reduc,
         dims             = seq_len(ncol(weight_emb)),
         verbose          = FALSE)
  )

  group_pred <- do.call(Seurat::TransferData,
                        c(base_params, list(refdata = ref$Group)))
  cell_pred  <- do.call(Seurat::TransferData,
                        c(base_params, list(refdata = colnames(ref))))

  match_df <- data.frame(
    cell_names      = colnames(seurat_atac),
    predicted_score = group_pred$prediction.score.max,
    predicted_group = group_pred$predicted.id,
    predicted_cell  = cell_pred$predicted.id,
    stringsAsFactors = FALSE
  )

  matched_rna <- NULL
  if (isTRUE(build_matrix)) {
    expr        <- Seurat::GetAssayData(ref, assay = "RNA", layer = "data")
    matched     <- do.call(Seurat::TransferData, c(base_params, list(refdata = expr)))
    matched_rna <- Seurat::GetAssayData(matched, layer = "data")
  }
  list(match_df = match_df, matched_rna = matched_rna)
}

.run_integration_marchr <- function(gene_score, rna_mat, groups, feature_set, ref_meta,
                                    group_rna, weight_emb, n_genes, knn_method, use_imputation,
                                    transfer_params, build_matrix, scale_to, staging_dir,
                                    sample_cells_rna, embedding_rna,
                                    seed, threads, constrained, verbose) {
  k_weight <- transfer_params$k.weight
  if (is.null(k_weight)) k_weight <- 50L
  sd_weight <- transfer_params$sd.weight
  if (is.null(sd_weight)) sd_weight <- 1
  chunk_size <- 10000L

  lapply(seq_along(groups), function(gi) {
    gname      <- names(groups)[gi]
    atac_cells <- groups[[gname]]$ATAC
    rna_cells  <- .sample_rna_cells(groups[[gname]]$RNA, sample_cells_rna,
                                    embedding_rna, seed)
    if (verbose && constrained) {
      pass <- .log_pass(sprintf(
        "Group %d/%d '%s' (%s ATAC vs %s RNA cells)", gi, length(groups), gname,
        .log_count(length(atac_cells)), .log_count(length(rna_cells))
      ), "Group")
    }

    t0 <- steady_clock_seconds_rcpp()
    ref_block <- rna_mat[feature_set, rna_cells]
    features <- .select_features_vst(ref_block, n_features = n_genes, threads = threads)
    if (verbose) {
      .log_step(sprintf("Selected %s from %s", .log_plural(length(features), "variable gene"),
                        .log_plural(length(rna_cells), "RNA cell")), since = t0)
    }
    # Depth normalization uses total counts across every shared gene, so it must happen
    # before subsetting to the variable features; those features carry a share of each
    # cell's counts that varies by an order of magnitude between cells.
    ref_norm <- normalize_log(ref_block, threads = threads)

    we <- weight_emb[atac_cells, , drop = FALSE]
    query_block <- gene_score[features, atac_cells]
    if (isTRUE(use_imputation)) {
      t0 <- steady_clock_seconds_rcpp()
      dense_query <- rlang::with_options(as.matrix(query_block), rlib_message_verbosity = "quiet")
      imputed <- .impute_block(dense_query, we, seed = seed)
      query_block <- as(as(imputed, "dgCMatrix"), "IterableMatrix")
      if (verbose && length(atac_cells) > 15L) {
        .log_step(sprintf("Imputed gene scores for %s", .log_plural(length(atac_cells), "cell")),
                  since = t0)
      }
    }

    t0 <- steady_clock_seconds_rcpp()
    anchors <- .find_transfer_anchors_marchr(
      ref_norm[features, ], query_block, features = features,
      normalization_reference = "none",
      knn_method = knn_method, threads = threads
    )
    if (verbose) {
      .log_step(sprintf("Found %s (%s)", .log_plural(nrow(anchors), "anchor"),
                        .log_plural(attr(anchors, "n_dims"), "CCA dim")), since = t0)
    }
    t0 <- steady_clock_seconds_rcpp()
    transferred <- .transfer_data_marchr(
      anchors,
      refdata = as.character(ref_meta[rna_cells, group_rna]),
      weight_emb = we,
      ref_cells = rna_cells,
      query_cells = atac_cells,
      k_weight = k_weight,
      sd_weight = sd_weight,
      knn_method = knn_method
    )
    if (verbose) {
      .log_step(sprintf("Transferred labels to %s", .log_plural(length(atac_cells), "cell")),
                since = t0)
    }

    matched <- NULL
    if (isTRUE(build_matrix)) {
      t0 <- steady_clock_seconds_rcpp()
      anchor_expr <- .anchor_reference_expression(ref_block, anchors$cell1)
      matched <- .transfer_expression_chunked(
        transferred$weights, anchor_expr, query_cells = atac_cells,
        scale_to = scale_to,
        out_dir = file.path(staging_dir, paste0("group_", make.names(gname))),
        chunk_size = chunk_size
      )
      if (verbose) {
        .log_step(sprintf(
          "Transferred expression for %s (%s)", .log_plural(length(atac_cells), "cell"),
          .log_plural(ceiling(length(atac_cells) / chunk_size), "chunk")
        ), since = t0)
      }
    }
    if (verbose && constrained) .log_pass_end(pass)

    list(
      match_df = data.frame(
        cell_names = atac_cells,
        predicted_score = as.numeric(transferred$predicted_score),
        predicted_group = as.character(transferred$predicted_id),
        predicted_cell = as.character(transferred$predicted_cell),
        stringsAsFactors = FALSE
      ),
      matched_rna = matched
    )
  })
}

# One column per anchor in cell1 order. BPCells rejects duplicated column selections, so
# distinct cells are materialized once and repeats come from an in-memory index expansion.
.anchor_reference_expression <- function(ref_block, cell1) {
  unique_cells <- sort(unique(cell1))
  expr <- as(normalize_log(ref_block)[, unique_cells], "dgCMatrix")
  expr[, match(cell1, unique_cells), drop = FALSE]
}

# Back-transform natural-log expression to counts, column-scale, spill to disk.
.spill_matched_rna_block <- function(matched_rna, scale_to, out_dir) {
  block_dgc <- as(matched_rna, "dgCMatrix")
  block_dgc@x <- exp(block_dgc@x) - 1
  scaled <- .normalize_cols_to(block_dgc, scale_to = scale_to)
  rlang::with_options(
    write_matrix_dir(as(as(scaled, "dgCMatrix"), "IterableMatrix"), out_dir, compress = TRUE),
    rlib_message_verbosity = "quiet"
  )
  invisible(out_dir)
}

# Lazy-cbind per-block disk-backed matrices, write the consolidated output.
.build_integration_matrix <- function(block_paths, out_dir) {
  blocks   <- lapply(block_paths, open_matrix_dir)
  first_rn <- rownames(blocks[[1]])
  if (!all(vapply(blocks[-1], function(b) identical(rownames(b), first_rn),
                  logical(1)))) {
    rlang::abort("Gene rows are inconsistent across integration blocks.")
  }
  combined <- do.call(cbind, blocks)
  rlang::with_options(
    write_matrix_dir(combined, out_dir, compress = TRUE), rlib_message_verbosity = "quiet"
  )
  open_matrix_dir(out_dir)
}

# MAGIC per-block imputation: sparse KNN affinity raised to power td.
.impute_block <- function(block_mat, block_emb, td = 3L, ka = 4L,
                          epsilon = 1, k = 15L, seed = 1L) {
  nx <- nrow(block_emb)
  if (nx <= k) return(block_mat)

  knn <- withr::with_seed(seed, BPCells::knn_hnsw(block_emb, k = k, verbose = FALSE))
  wt <- .magic_diffusion_weights(knn$idx, knn$dist, td, ka, epsilon)
  
  imputed <- as.matrix(block_mat %*% t(wt))
  dimnames(imputed) <- dimnames(block_mat)
  imputed
}
