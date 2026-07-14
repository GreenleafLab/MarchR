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
#' @param atac_dataset_names (character) ATAC datasets to integrate. Defaults to
#'   every non-reference dataset that carries `use_matrix`.
#' @param use_matrix (character) ATAC gene activity assay name. Default `"GeneScoreMatrix"`.
#' @param rna_assay_name (character) Reference expression assay name. Default `"RNA"`.
#' @param reduced_dims (character) Reduced-dimension embedding used to weight
#'   label transfer and imputation. Default `"IterativeLSI"`.
#' @param reduction (character) Seurat anchor reduction. Default `"cca"`.
#' @param group_rna (character) Reference metadata column holding the labels to transfer.
#' @param matrix_name (character) Output assay name. Default `"GeneIntegrationMatrix"`.
#' @param group_atac,group_rna_constraint,group_list (character/list; optional)
#'   Constraints pairing ATAC groups to reference groups.
#' @param sample_cells_atac,sample_cells_rna (integer) Block / sampling caps for
#'   ATAC and RNA cells. Default 10000 each.
#' @param embedding_atac,embedding_rna (matrix; optional) Embeddings used for
#'   density-aware blocking and sampling.
#' @param dims_to_use (integer) Embedding dimensions to use. Default `1:30`.
#' @param corr_cutoff (numeric) Drop dimensions correlated with sequencing
#'   depth above this value. Default 0.75.
#' @param scale_dims (logical; optional) Whether to z-score embedding dimensions.
#' @param n_genes (integer) Variable features for anchor finding. Default 2000.
#' @param use_imputation (logical) Smooth gene scores via MAGIC before
#'   integration. Default TRUE.
#' @param transfer_params (list) Extra arguments forwarded to label transfer.
#' @param add_matrix_to_project (logical) Build the imputed `GeneIntegrationMatrix`
#'   expression assay and attach it to each ATAC dataset. When FALSE, only the
#'   predicted-label metadata columns are written. Default FALSE.
#' @param scale_to (numeric) Column sum target for the output matrix. Default 10000.
#' @param name_cell,name_group,name_score (character) Output metadata column
#'   names for the matched reference cell, transferred label, and label score.
#' @param genes_use (character; optional) Override the shared gene set.
#' @param threads (integer) Thread count. Defaults to the project setting.
#' @param seed (integer) Random seed. Default 1.
#' @param verbose (logical) Print progress. Default TRUE.
#' @param overwrite (logical) Overwrite existing columns / assay. Default FALSE.
#' @param ... Passed to methods.
#'
#' @return The MarchRProject with predicted-label metadata columns and, when
#'   `add_matrix_to_project = TRUE`, the integrated expression assay added to each
#'   ATAC dataset.
#'
#' @details
#' **ArchR correspondence**: corresponds to ArchR's `addGeneIntegrationMatrix()`,
#' using Seurat label transfer and BPCells disk-backed matrices.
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
  use_imputation        = TRUE,
  transfer_params       = list(),
  add_matrix_to_project = FALSE, # TODO: default to TRUE once peak-to-gene linkage implemented
  scale_to              = 10000,
  name_cell             = "predictedCell",
  name_group            = "predictedGroup",
  name_score            = "predictedScore",
  genes_use             = NULL,
  threads               = get_threads(),
  seed                  = 1L,
  verbose               = TRUE,
  overwrite             = FALSE,
  ...
) {
  assert_for(proj, "MarchRProject")
  assert_for(reference_dataset_name, "character")
  assert_for(group_rna, "character")
  if (!requireNamespace("Seurat", quietly = TRUE)) {
    rlang::abort(
      "add_gene_integration_matrix() requires Seurat. Install: install.packages('Seurat')."
    )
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

  if (verbose) {
    message(sprintf("Integrating %d ATAC dataset(s) against '%s' (%d shared genes)...",
                    length(atac_dataset_names), reference_dataset_name, length(shared_genes)))
  }

  # Dense materialization on a large reference would allocate ~5 GB before
  # Seurat ever sees the matrix; keep counts sparse.
  rna_counts <- as(rna_mat[shared_genes, ], "dgCMatrix")
  rna_ids    <- colnames(rna_counts)
  seurat_rna <- suppressWarnings(Seurat::CreateSeuratObject(counts = rna_counts))
  seurat_rna$Group <- as.character(ref_meta[rna_ids, group_rna])
  seurat_rna <- Seurat::NormalizeData(seurat_rna, verbose = FALSE)

  atac_cells <- colnames(gene_score)
  weight_emb <- .get_weight_reduction(proj, reduced_dims, atac_dataset_names,
                                      dims_to_use, corr_cutoff, scale_dims)

  atac_meta <- if (!is.null(group_atac)) {
    get_cell_metadata(proj, dataset_names = atac_dataset_names)
  } else {
    NULL
  }
  groups <- .build_integration_groups(
    atac_cells           = atac_cells,
    rna_cells            = rna_ids,
    group_atac           = group_atac,
    group_rna_constraint = group_rna_constraint,
    group_list           = group_list,
    atac_meta            = atac_meta,
    rna_meta             = ref_meta
  )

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

  if (isTRUE(add_matrix_to_project)) {
    out_dir <- file.path(proj$dir, paste0(matrix_name, "_", seed))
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

  # Restrict every per-block step to the RNA reference subset's variable features
  # (~2k) so ScaleData / CCA / TransferData don't operate on the full shared set.
  n_blocks <- length(block_specs)
  results <- lapply(seq_along(block_specs), function(i) {
    spec        <- block_specs[[i]]
    block_cells <- spec$atac
    if (verbose) {
      message(sprintf("  Block %d of %d (%d ATAC cells)", i, n_blocks, length(block_cells)))
    }

    ref <- Seurat::FindVariableFeatures(seurat_rna[, spec$rna], nfeatures = n_genes,
                                        verbose = FALSE)
    ref <- Seurat::ScaleData(ref, verbose = FALSE)
    use_features <- intersect(Seurat::VariableFeatures(ref), feature_set)

    we <- weight_emb[block_cells, , drop = FALSE]
    # Dense only when imputation needs the matmul; otherwise sparse keeps the
    # peak dominated by Seurat's scale.data instead of a duplicate dense input.
    if (isTRUE(use_imputation)) {
      block_mat <- as.matrix(gene_score[use_features, block_cells])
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
    res
  })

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
    block_paths <- vapply(results, `[[`, character(1), "matched_rna")
    gim <- .build_integration_matrix(block_paths, out_dir = out_dir)
    for (d in atac_dataset_names) {
      cells_d <- colnames(get_matrix(proj, assay_name = use_matrix, dataset_name = d))
      proj    <- add_matrix(proj, gim[, cells_d], mat_name = matrix_name,
                            dataset_name = d, prefix_cells = FALSE,
                            overwrite = overwrite)
    }
  }
  if (verbose) message("Done.")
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
                                   threads = get_threads()) {
  if (!is(mat, "IterableMatrix") && canCoerce(mat, "IterableMatrix")) {
    mat <- as(mat, "IterableMatrix")
  }
  mat <- normalize_log(mat, scale_factor = scale_factor, threads = threads)
  mat <- .row_standardize_bpcells(mat, threads = threads)
  mat <- .clamp_bpcells(mat, upper = scale_max)
  .row_standardize_bpcells(mat, threads = threads)
}

.row_standardize_bpcells <- function(mat, threads = get_threads()) {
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

.cca_bpcells <- function(reference, query, n_dims, cca_rank = 100L,
                         scale_factor = 1e4, scale_max = 10, threads = get_threads()) {
  if (!identical(rownames(reference), rownames(query))) {
    rlang::abort(
      "CCA requires reference and query to share identical feature rows in the same order."
    )
  }
  max_rank <- min(nrow(reference), ncol(reference), ncol(query)) - 1L
  rank <- min(as.integer(cca_rank), as.integer(max_rank))
  if (rank < 1L) {
    rlang::abort("CCA requires at least two features and two cells per side.")
  }
  n_dims <- min(as.integer(n_dims), rank)

  ref_scaled <- .scale_for_cca_bpcells(reference, scale_factor = scale_factor,
                                       scale_max = scale_max, threads = threads)
  query_scaled <- .scale_for_cca_bpcells(query, scale_factor = scale_factor,
                                         scale_max = scale_max, threads = threads)

  ref_dir <- tempfile("cca_ref_")
  query_dir <- tempfile("cca_query_")
  on.exit(unlink(ref_dir, recursive = TRUE), add = TRUE)
  on.exit(unlink(query_dir, recursive = TRUE), add = TRUE)
  ref_scaled <- write_matrix_dir(
    convert_matrix_type(ref_scaled, type = "float"),
    ref_dir,
    compress = TRUE
  )
  query_scaled <- write_matrix_dir(
    convert_matrix_type(query_scaled, type = "float"),
    query_dir,
    compress = TRUE
  )

  ref_svd <- svds(ref_scaled, k = rank, threads = threads)
  query_svd <- svds(query_scaled, k = rank, threads = threads)
  m <- (diag(ref_svd$d, nrow = length(ref_svd$d)) %*%
          crossprod(ref_svd$u, query_svd$u)) %*%
    diag(query_svd$d, nrow = length(query_svd$d))
  small <- svd(m, nu = n_dims, nv = n_dims)

  ref_emb <- ref_svd$v %*% small$u[, seq_len(n_dims), drop = FALSE]
  query_emb <- query_svd$v %*% small$v[, seq_len(n_dims), drop = FALSE]
  signs <- ifelse(ref_emb[1, ] < 0, -1, 1)
  ref_emb <- sweep(ref_emb, 2, signs, `*`)
  query_emb <- sweep(query_emb, 2, signs, `*`)
  ref_emb <- .l2_norm_rows(ref_emb)
  query_emb <- .l2_norm_rows(query_emb)
  rownames(ref_emb) <- colnames(reference)
  rownames(query_emb) <- colnames(query)
  colnames(ref_emb) <- paste0("CCA_", seq_len(n_dims))
  colnames(query_emb) <- paste0("CCA_", seq_len(n_dims))

  fitted_params <- list(
    n_dimensions = n_dims,
    cca_rank = rank,
    singular_values = small$d[seq_len(n_dims)],
    scale_factor = scale_factor,
    scale_max = scale_max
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
  mat_dr <- as.matrix(t(proj[[reduced_dims, dataset_names]]))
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

# Back-transform Seurat's natural-log data to counts, column-scale, spill to disk.
.spill_matched_rna_block <- function(matched_rna, scale_to, out_dir) {
  block_dgc <- as(matched_rna, "dgCMatrix")
  block_dgc@x <- exp(block_dgc@x) - 1
  scaled <- .normalize_cols_to(block_dgc, scale_to = scale_to)
  write_matrix_dir(as(as(scaled, "dgCMatrix"), "IterableMatrix"),
                   out_dir, compress = TRUE)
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
  write_matrix_dir(combined, out_dir, compress = TRUE)
  open_matrix_dir(out_dir)
}

# MAGIC per-block imputation: sparse KNN affinity raised to power td.
.impute_block <- function(block_mat, block_emb, td = 3L, ka = 4L,
                          epsilon = 1, k = 15L, seed = 1L) {
  nx <- nrow(block_emb)
  if (nx <= k) return(block_mat)

  knn <- withr::with_seed(seed, BPCells::knn_hnsw(block_emb, k = k, verbose = FALSE))

  if (ka > 0L) {
    knn$dist <- knn$dist / knn$dist[, ka]
  }
  w <- Matrix::sparseMatrix(
    i    = rep(seq_len(nx), k),
    j    = as.vector(knn$idx),
    x    = if (epsilon > 0) as.vector(knn$dist) else 1,
    dims = c(nx, nx)
  )
  w <- w + t(w)
  if (epsilon > 0) {
    w@x <- exp(-(w@x / epsilon^2))
  }
  w <- w / Matrix::rowSums(w)

  wt <- w
  for (i in seq_len(td)) {
    wt <- wt %*% w
  }
  
  imputed <- as.matrix(block_mat %*% t(wt))
  dimnames(imputed) <- dimnames(block_mat)
  imputed
}
