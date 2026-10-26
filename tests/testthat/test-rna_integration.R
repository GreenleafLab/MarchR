test_that(".intersect_integration_genes returns the intersection, order preserved", {
  rna <- c("GENE3", "GENE1", "GENE5", "GENE2", "GENE7", "GENE6")
  atac <- c("GENE1", "GENE2", "GENE3", "GENE4", "GENE5", "GENE6")
  expect_identical(
    .intersect_integration_genes(rna_features = rna, gene_score_features = atac),
    c("GENE1", "GENE2", "GENE3", "GENE5", "GENE6")
  )
})

test_that(".intersect_integration_genes errors when fewer than 5 genes overlap", {
  expect_error(
    .intersect_integration_genes(
      rna_features = c("A", "B", "C"),
      gene_score_features = c("A", "B", "X")
    ),
    "shared genes"
  )
})

test_that(".build_integration_groups: unconstrained returns one all-vs-all group", {
  groups <- .build_integration_groups(
    atac_cells = c("a1", "a2", "a3"),
    rna_cells = c("r1", "r2"),
    group_atac = NULL, group_rna_constraint = NULL, group_list = NULL,
    atac_meta = NULL, rna_meta = NULL
  )
  expect_length(groups, 1L)
  expect_setequal(groups[[1]]$ATAC, c("a1", "a2", "a3"))
  expect_setequal(groups[[1]]$RNA, c("r1", "r2"))
})

test_that(".build_integration_groups: explicit group_list passes through", {
  gl <- list(
    T = list(ATAC = c("a1", "a2"), RNA = c("r1")),
    B = list(ATAC = c("a3"), RNA = c("r2"))
  )
  groups <- .build_integration_groups(
    atac_cells = c("a1", "a2", "a3"), rna_cells = c("r1", "r2"),
    group_atac = NULL, group_rna_constraint = NULL, group_list = gl,
    atac_meta = NULL, rna_meta = NULL
  )
  expect_length(groups, 2L)
  expect_setequal(groups$T$ATAC, c("a1", "a2"))
})

test_that(".build_integration_groups: derives groups from metadata columns", {
  atac_meta <- data.frame(lineage = c("T", "T", "B"),
                          row.names = c("a1", "a2", "a3"))
  rna_meta <- data.frame(lineage = c("T", "B"), row.names = c("r1", "r2"))
  groups <- .build_integration_groups(
    atac_cells = c("a1", "a2", "a3"), rna_cells = c("r1", "r2"),
    group_atac = "lineage", group_rna_constraint = "lineage", group_list = NULL,
    atac_meta = atac_meta, rna_meta = rna_meta
  )
  expect_setequal(names(groups), c("T", "B"))
  expect_setequal(groups$T$ATAC, c("a1", "a2"))
  expect_setequal(groups$B$RNA, "r2")
})

test_that(".build_integration_groups: errors when an ATAC cell is unassigned", {
  gl <- list(T = list(ATAC = c("a1"), RNA = c("r1")))
  expect_error(
    .build_integration_groups(
      atac_cells = c("a1", "a2"), rna_cells = c("r1"),
      group_atac = NULL, group_rna_constraint = NULL, group_list = gl,
      atac_meta = NULL, rna_meta = NULL
    ),
    "exactly one group"
  )
})

test_that(".assign_integration_blocks splits into interleaved blocks covering all cells", {
  cells <- paste0("a", 1:10)
  blocks <- .assign_integration_blocks(
    atac_cells = cells, sample_cells_atac = 4L, embedding_atac = NULL, seed = 1L
  )
  expect_setequal(unlist(blocks), cells)            # full coverage, no loss
  expect_true(all(lengths(blocks) <= 6L))           # each block bounded
  expect_equal(length(blocks), ceiling(10 / 4))     # 3 blocks
})

test_that(".assign_integration_blocks returns a single block when under the cap", {
  cells <- paste0("a", 1:3)
  blocks <- .assign_integration_blocks(cells, 10L, NULL, 1L)
  expect_length(blocks, 1L)
  expect_setequal(blocks[[1]], cells)
})

test_that(".sample_rna_cells caps at sample_cells_rna and is reproducible", {
  cells <- paste0("r", 1:20)
  s1 <- .sample_rna_cells(cells, sample_cells_rna = 5L, embedding_rna = NULL, seed = 7L)
  s2 <- .sample_rna_cells(cells, sample_cells_rna = 5L, embedding_rna = NULL, seed = 7L)
  expect_length(s1, 5L)
  expect_identical(s1, s2)
  expect_true(all(s1 %in% cells))
})

test_that(".sample_rna_cells returns all cells when under the cap", {
  cells <- paste0("r", 1:4)
  expect_setequal(.sample_rna_cells(cells, 10L, NULL, 1L), cells)
})

test_that(".normalize_cols_to scales each column to sum to scale_to", {
  m <- Matrix::sparseMatrix(
    i = c(1, 2, 1, 3), j = c(1, 1, 2, 2), x = c(1, 3, 2, 2), dims = c(3, 2)
  )
  out <- .normalize_cols_to(m, scale_to = 100)
  expect_equal(unname(Matrix::colSums(out)), c(100, 100))
})

test_that(".normalize_cols_to leaves all-zero columns at zero", {
  m <- Matrix::sparseMatrix(i = c(1), j = c(1), x = c(5), dims = c(2, 2))
  out <- .normalize_cols_to(m, scale_to = 10)
  expect_equal(unname(Matrix::colSums(out)), c(10, 0))
})

test_that(".get_weight_reduction returns cells x dims and applies dims_to_use", {
  proj <- create_test_project(rna_features = 5, atac_features = 6)
  dataset_names <- names(proj$datasets)
  # Cells live in the matrix colnames; a fresh fixture has empty cell_metadata.
  # proj[[assay, datasets]] is the combined-matrix idiom used across datasets.
  all_cells <- colnames(proj[["ATAC", dataset_names]])
  n <- length(all_cells)
  for (d in dataset_names) {
    cells_d <- colnames(get_matrix(proj, assay_name = "ATAC", dataset_name = d))
    emb_d <- matrix(rnorm(length(cells_d) * 4), nrow = 4,
                    dimnames = list(paste0("LSI_", 1:4), cells_d))
    emb_im <- as(as(emb_d, "dgCMatrix"), "IterableMatrix")
    proj <- add_matrix(proj, emb_im, mat_name = "LSI",
                       dataset_name = d, prefix_cells = FALSE, overwrite = TRUE)
  }
  wr <- .get_weight_reduction(proj, reduced_dims = "LSI", dataset_names = dataset_names,
                              dims_to_use = 1:3, corr_cutoff = NULL, scale_dims = NULL)
  expect_equal(nrow(wr), n)
  expect_equal(ncol(wr), 3L)
  expect_setequal(rownames(wr), all_cells)
})

test_that(".run_integration_block returns a per-cell prediction data.frame", {
  skip_if_not_installed("Seurat")
  set.seed(1)
  # Fixture sized above Seurat's default k.score (30) so default-k anchor finding
  # works without weakening assertions.
  n_atac <- 80L
  n_rna <- 120L
  genes <- paste0("G", 1:50)
  atac_cells <- paste0("a", seq_len(n_atac))
  rna_cells <- paste0("r", seq_len(n_rna))
  gene_block <- as(
    Matrix::Matrix(
      matrix(rpois(50 * n_atac, 3), nrow = 50,
             dimnames = list(genes, atac_cells)),
      sparse = TRUE
    ),
    "dgCMatrix"
  )
  rna_counts <- as(
    Matrix::Matrix(
      matrix(rpois(50 * n_rna, 3), nrow = 50,
             dimnames = list(genes, rna_cells)),
      sparse = TRUE
    ),
    "dgCMatrix"
  )
  seurat_rna <- Seurat::CreateSeuratObject(counts = rna_counts)
  seurat_rna$Group <- rep(c("T", "B"), each = n_rna / 2)
  seurat_rna <- Seurat::NormalizeData(seurat_rna, verbose = FALSE)
  # ref now arrives pre-built: caller does FindVariableFeatures + ScaleData
  # on the RNA subset, matching the function's new contract.
  ref <- Seurat::FindVariableFeatures(seurat_rna, nfeatures = 50L, verbose = FALSE)
  ref <- Seurat::ScaleData(ref, verbose = FALSE)
  weight_emb <- matrix(rnorm(n_atac * 5), nrow = n_atac,
                       dimnames = list(atac_cells, paste0("LSI_", 1:5)))

  res <- .run_integration_block(
    ref = ref, gene_block = gene_block,
    weight_emb = weight_emb, genes_use = genes, reduction = "cca",
    transfer_params = list(), build_matrix = FALSE
  )
  expect_s3_class(res$match_df, "data.frame")
  expect_setequal(res$match_df$cell_names, atac_cells)
  expect_true(all(c("predicted_group", "predicted_score", "predicted_cell")
                  %in% colnames(res$match_df)))
  expect_true(all(res$match_df$predicted_group %in% c("T", "B")))
})

test_that(".spill_matched_rna_block exp-back-transforms and column-scales to scale_to", {
  g <- paste0("G", 1:4)
  log_block <- as(Matrix::Matrix(log(matrix(1:8, 4, 2) + 1), sparse = TRUE), "dgCMatrix")
  dimnames(log_block) <- list(g, c("a1", "a2"))
  block_dir <- file.path(tempdir(), paste0("spill_", as.integer(runif(1, 1, 1e6))))

  .spill_matched_rna_block(log_block, scale_to = 100, out_dir = block_dir)
  im <- open_matrix_dir(block_dir)
  expect_s4_class(im, "IterableMatrix")
  expect_setequal(rownames(im), g)
  expect_setequal(colnames(im), c("a1", "a2"))
  expect_equal(unname(round(colSums(as.matrix(im)))), rep(100, 2))
})

test_that(".build_integration_matrix lazy-cbinds per-block disk paths into one matrix", {
  g <- paste0("G", 1:4)
  d1 <- file.path(tempdir(), paste0("blk1_", as.integer(runif(1, 1, 1e6))))
  d2 <- file.path(tempdir(), paste0("blk2_", as.integer(runif(1, 1, 1e6))))
  b1 <- as(Matrix::Matrix(matrix(1:8, 4, 2), sparse = TRUE), "dgCMatrix")
  b2 <- as(Matrix::Matrix(matrix(9:16, 4, 2), sparse = TRUE), "dgCMatrix")
  dimnames(b1) <- list(g, c("a1", "a2"))
  dimnames(b2) <- list(g, c("a3", "a4"))
  write_matrix_dir(as(b1, "IterableMatrix"), d1, compress = TRUE)
  write_matrix_dir(as(b2, "IterableMatrix"), d2, compress = TRUE)
  out_dir <- file.path(tempdir(), paste0("gim_", as.integer(runif(1, 1, 1e6))))

  im <- .build_integration_matrix(c(d1, d2), out_dir = out_dir)
  expect_s4_class(im, "IterableMatrix")
  expect_setequal(colnames(im), c("a1", "a2", "a3", "a4"))
  expect_setequal(rownames(im), g)
})

test_that(".cca_bpcells returns matched reference/query embeddings", {
  set.seed(10)
  genes <- paste0("G", 1:12)
  ref_cells <- paste0("r", 1:9)
  query_cells <- paste0("q", 1:8)
  ref <- matrix(rpois(length(genes) * length(ref_cells), 4), nrow = length(genes),
                dimnames = list(genes, ref_cells))
  query <- matrix(rpois(length(genes) * length(query_cells), 4), nrow = length(genes),
                  dimnames = list(genes, query_cells))

  cca <- .cca_bpcells(
    as(as(ref, "dgCMatrix"), "IterableMatrix"),
    as(as(query, "dgCMatrix"), "IterableMatrix"),
    n_dims = 3L, threads = 1L
  )

  expect_equal(dim(cca$reference), c(length(ref_cells), 3L))
  expect_equal(dim(cca$query), c(length(query_cells), 3L))
  expect_identical(rownames(cca$reference), ref_cells)
  expect_identical(rownames(cca$query), query_cells)
})

test_that(".cca_bpcells matches a dense reference CCA", {
  set.seed(21)
  n_genes <- 60L
  ref <- matrix(rpois(n_genes * 40, 4), nrow = n_genes,
                dimnames = list(paste0("G", seq_len(n_genes)), paste0("r", 1:40)))
  query <- matrix(rpois(n_genes * 35, 4), nrow = n_genes,
                  dimnames = list(paste0("G", seq_len(n_genes)), paste0("q", 1:35)))

  got <- .cca_bpcells(
    as(as(ref, "dgCMatrix"), "IterableMatrix"),
    as(as(query, "dgCMatrix"), "IterableMatrix"),
    n_dims = 5L, l2_norm = FALSE, threads = 1L
  )

  # Dense reference: standardize the same scaled matrices per cell, then take the SVD of
  # the explicit cross-product.
  scale_dense <- function(m) {
    s <- as.matrix(.scale_for_cca_bpcells(as(as(m, "dgCMatrix"), "IterableMatrix"),
                                          threads = 1L))
    scale(s)
  }
  cp <- crossprod(scale_dense(ref), scale_dense(query))
  want <- svd(cp, nu = 5L, nv = 5L)

  cos_min <- function(x, y) {
    min(svd(crossprod(qr.Q(qr(x)), qr.Q(qr(y))))$d)
  }
  expect_gt(cos_min(got$reference, want$u), 0.999)
  expect_gt(cos_min(got$query, want$v), 0.999)
})

# Build an ATAC project (GeneScoreMatrix + IterativeLSI embedding) plus a separate
# RNA reference dataset carrying an "RNA" assay and a known cell-type label column.
make_integration_project <- function() {
  set.seed(42)
  genes <- paste0("G", 1:40)
  atac_cells <- paste0("atac#c", 1:60)
  # tempfile(), not the seeded RNG: a seed-derived name repeats on every call, so two
  # tests that write GeneIntegrationMatrix would land in the same project directory.
  proj <- MarchRProject(dir = tempfile("intgr_"))

  gs <- matrix(rpois(40 * 60, 3), nrow = 40, dimnames = list(genes, atac_cells))
  gs_im <- as(as(gs, "dgCMatrix"), "IterableMatrix")
  proj <- insert_dataset(proj, dataset_name = "atac")
  proj <- add_matrix(proj, gs_im, mat_name = "GeneScoreMatrix",
                     dataset_name = "atac", prefix_cells = FALSE)

  emb <- matrix(rnorm(60 * 6), nrow = 6,
                dimnames = list(paste0("LSI_", 1:6), atac_cells))
  proj <- add_matrix(proj, as(as(emb, "dgCMatrix"), "IterableMatrix"),
                     mat_name = "IterativeLSI", dataset_name = "atac",
                     prefix_cells = FALSE)

  rna_cells <- paste0("ref#r", 1:80)
  rna <- matrix(rpois(40 * 80, 3), nrow = 40, dimnames = list(genes, rna_cells))
  rna_im <- as(as(rna, "dgCMatrix"), "IterableMatrix")
  proj <- insert_dataset(proj, dataset_name = "ref")
  proj <- add_matrix(proj, rna_im, mat_name = "RNA",
                     dataset_name = "ref", prefix_cells = FALSE)
  proj <- add_cell_metadata_col(proj, stats::setNames(rep(c("T", "B"), each = 40), rna_cells),
                                col_name = "cell_type", dataset_name = "ref")
  proj
}

test_that("add_gene_integration_matrix writes predicted columns (unconstrained)", {
  proj <- make_integration_project()
  proj <- suppressWarnings(
    add_gene_integration_matrix(
      proj, reference_dataset_name = "ref", atac_dataset_names = "atac",
      group_rna = "cell_type", add_matrix_to_project = FALSE,
      use_imputation = FALSE, verbose = FALSE
    )
  )
  cm <- get_cell_metadata(proj, dataset_names = "atac")
  expect_true(all(c("predictedGroup", "predictedScore", "predictedCell") %in% colnames(cm)))
  expect_true(all(cm$predictedGroup %in% c("T", "B")))
  expect_false(any(is.na(cm$predictedGroup)))
})

test_that("add_gene_integration_matrix builds the GeneIntegrationMatrix assay", {
  proj <- make_integration_project()
  proj <- suppressWarnings(
    add_gene_integration_matrix(
      proj, reference_dataset_name = "ref", atac_dataset_names = "atac",
      group_rna = "cell_type", add_matrix_to_project = TRUE,
      use_imputation = FALSE, verbose = FALSE
    )
  )
  gim <- get_matrix(proj, assay_name = "GeneIntegrationMatrix", dataset_name = "atac")
  expect_s4_class(gim, "IterableMatrix")
  expect_equal(ncol(gim), 60L)
})

test_that("add_gene_integration_matrix errors on a missing group_rna column", {
  proj <- make_integration_project()
  expect_error(
    add_gene_integration_matrix(proj, reference_dataset_name = "ref",
      atac_dataset_names = "atac", group_rna = "not_a_column", verbose = FALSE),
    "group_rna"
  )
})

test_that("add_gene_integration_matrix runs with MAGIC imputation enabled", {
  # use_imputation = TRUE must build impute weights over the ATAC cells only; the
  # reference dataset has no reduced-dims embedding, so this guards that scoping.
  proj <- make_integration_project()
  proj <- suppressWarnings(
    add_gene_integration_matrix(
      proj, reference_dataset_name = "ref", atac_dataset_names = "atac",
      group_rna = "cell_type", add_matrix_to_project = FALSE,
      use_imputation = TRUE, verbose = FALSE
    )
  )
  cm <- get_cell_metadata(proj, dataset_names = "atac")
  expect_true(all(cm$predictedGroup %in% c("T", "B")))
  expect_false(any(is.na(cm$predictedGroup)))
})

test_that(".select_features_vst ranks planted high-variance genes first", {
  set.seed(3)
  n_cells <- 200L
  # The loess trend needs many genes spanning a range of means, otherwise it has enough
  # freedom to interpolate every point and no gene reads as an outlier.
  lambdas <- seq(0.5, 20, length.out = 200)
  quiet <- t(vapply(lambdas, function(l) rpois(n_cells, lambda = l), numeric(n_cells)))
  # Five genes carry a strong bimodal signal at a mean level the trend already covers,
  # so only variance (not depth) can separate them.
  loud <- t(vapply(seq_len(5), function(i) {
    as.numeric(rep(c(0L, 10L), length.out = n_cells))
  }, numeric(n_cells)))
  mat <- rbind(quiet, loud)
  rownames(mat) <- c(paste0("quiet", 1:200), paste0("loud", 1:5))
  colnames(mat) <- paste0("c", seq_len(n_cells))
  im <- as(as(mat, "dgCMatrix"), "IterableMatrix")

  top <- .select_features_vst(im, n_features = 5L, threads = 1L)

  expect_length(top, 5L)
  expect_setequal(top, paste0("loud", 1:5))
})

test_that(".select_features_vst returns all features when n_features exceeds nrow", {
  set.seed(4)
  mat <- matrix(rpois(8 * 50, lambda = 4), nrow = 8,
                dimnames = list(paste0("g", 1:8), paste0("c", 1:50)))
  im <- as(as(mat, "dgCMatrix"), "IterableMatrix")

  top <- .select_features_vst(im, n_features = 100L, threads = 1L)

  expect_length(top, 8L)
  expect_setequal(top, rownames(mat))
})

test_that(".mutual_nearest_neighbors keeps only reciprocated pairs", {
  nn_ab <- rbind(c(1L, 2L),
                 c(2L, 3L))
  nn_ba <- rbind(c(1L, 2L),
                 c(2L, 1L),
                 c(2L, 1L))

  out <- .mutual_nearest_neighbors(nn_ab, nn_ba, k_anchor = 2L)

  expect_s3_class(out, "data.frame")
  expect_setequal(paste(out$cell1, out$cell2), c("1 1", "1 2", "2 2", "2 3"))
})

test_that(".mutual_nearest_neighbors clamps k_anchor to available neighbours", {
  nn_ab <- matrix(1L, nrow = 2, ncol = 2)
  nn_ba <- matrix(1L, nrow = 2, ncol = 2)
  expect_warning(
    .mutual_nearest_neighbors(nn_ab, nn_ba, k_anchor = 10L),
    "exceeds available"
  )
})

test_that(".score_anchors rescales shared-neighbour counts into [0, 1]", {
  nn_aa <- rbind(c(1L, 2L), c(2L, 1L))
  nn_bb <- rbind(c(1L, 2L), c(2L, 1L), c(3L, 1L))
  nn_ab <- rbind(c(1L, 2L), c(2L, 3L))
  nn_ba <- rbind(c(1L, 2L), c(2L, 1L), c(2L, 1L))
  anchors <- data.frame(cell1 = c(1L, 2L), cell2 = c(1L, 2L))

  out <- .score_anchors(anchors, nn_aa, nn_ab, nn_ba, nn_bb, k_score = 2L)

  expect_true(all(out$score >= 0 & out$score <= 1))
  expect_equal(nrow(out), 2L)
  expect_true("score" %in% names(out))
})

test_that(".score_anchors assigns score 1 when all raw scores are equal", {
  nn_aa <- rbind(c(1L, 2L), c(1L, 2L))
  nn_bb <- rbind(c(1L, 2L), c(1L, 2L))
  nn_ab <- rbind(c(1L, 2L), c(1L, 2L))
  nn_ba <- rbind(c(1L, 2L), c(1L, 2L))
  anchors <- data.frame(cell1 = c(1L, 2L), cell2 = c(1L, 2L))

  out <- .score_anchors(anchors, nn_aa, nn_ab, nn_ba, nn_bb, k_score = 2L)

  expect_equal(out$score, c(1, 1))
  expect_false(anyNA(out$score))
})

test_that(".find_transfer_anchors_marchr recovers planted correspondence", {
  set.seed(11)
  n_genes <- 80L
  n_cells <- 60L
  genes <- paste0("G", seq_len(n_genes))

  base <- matrix(rpois(n_genes * n_cells, lambda = 4), nrow = n_genes)
  ref <- base
  # Query cell j is a noisy copy of reference cell j, so the correct anchor is (j, j).
  query <- base + matrix(rpois(n_genes * n_cells, lambda = 1), nrow = n_genes)
  rownames(ref) <- rownames(query) <- genes
  colnames(ref) <- paste0("r", seq_len(n_cells))
  colnames(query) <- paste0("q", seq_len(n_cells))

  anchors <- .find_transfer_anchors_marchr(
    as(as(ref, "dgCMatrix"), "IterableMatrix"),
    as(as(query, "dgCMatrix"), "IterableMatrix"),
    features = genes, n_dims = 10L, threads = 1L
  )

  expect_s3_class(anchors, "data.frame")
  expect_setequal(names(anchors), c("cell1", "cell2", "score"))
  expect_gt(nrow(anchors), 0L)
  expect_true(all(anchors$score >= 0 & anchors$score <= 1))
  expect_gt(mean(anchors$cell1 == anchors$cell2), 3 / n_cells)
})

test_that(".anchor_weights produces column-normalized anchor x query weights", {
  set.seed(13)
  n_query <- 20L
  weight_emb <- matrix(rnorm(n_query * 4), nrow = n_query,
                       dimnames = list(paste0("q", seq_len(n_query)), NULL))
  anchors <- data.frame(cell1 = c(1L, 2L, 3L, 4L),
                        cell2 = c(1L, 2L, 3L, 4L),
                        score = c(1, 1, 0.5, 0.5))

  w <- .anchor_weights(anchors, weight_emb, k_weight = 3L, sd_weight = 1)

  expect_equal(dim(w), c(nrow(anchors), n_query))
  expect_equal(as.numeric(Matrix::colSums(w)), rep(1, n_query), tolerance = 1e-8)
  expect_true(all(w@x >= 0))
})

test_that(".anchor_weights clamps k_weight to the number of anchor cells", {
  set.seed(14)
  weight_emb <- matrix(rnorm(10 * 3), nrow = 10)
  anchors <- data.frame(cell1 = 1:2, cell2 = 1:2, score = c(1, 1))
  expect_warning(
    .anchor_weights(anchors, weight_emb, k_weight = 50L),
    "exceeds"
  )
})

test_that(".transfer_data_marchr recovers separable labels", {
  set.seed(15)
  n_query <- 30L
  weight_emb <- rbind(
    matrix(rnorm(15 * 3, mean = -5), ncol = 3),
    matrix(rnorm(15 * 3, mean =  5), ncol = 3)
  )
  rownames(weight_emb) <- paste0("q", seq_len(n_query))

  anchors <- data.frame(
    cell1 = c(1L, 2L, 3L, 4L),
    cell2 = c(1L, 2L, 16L, 17L),
    score = c(1, 1, 1, 1)
  )
  refdata <- c("A", "A", "B", "B")
  names(refdata) <- paste0("r", 1:4)

  out <- .transfer_data_marchr(
    anchors, refdata = refdata, weight_emb = weight_emb,
    ref_cells = paste0("r", 1:4), query_cells = rownames(weight_emb),
    k_weight = 2L
  )

  expect_length(out$predicted_id, n_query)
  expect_true(all(out$predicted_score >= 0 & out$predicted_score <= 1))
  expect_equal(unname(out$predicted_id[1:15]), rep("A", 15))
  expect_equal(unname(out$predicted_id[16:30]), rep("B", 15))
})

test_that(".transfer_data_marchr reports the highest-weight reference cell", {
  set.seed(16)
  weight_emb <- matrix(rnorm(6 * 2), nrow = 6,
                       dimnames = list(paste0("q", 1:6), NULL))
  anchors <- data.frame(cell1 = c(1L, 2L), cell2 = c(1L, 2L), score = c(1, 1))
  refdata <- c(r1 = "A", r2 = "B")

  out <- .transfer_data_marchr(
    anchors, refdata = refdata, weight_emb = weight_emb,
    ref_cells = c("r1", "r2"), query_cells = rownames(weight_emb), k_weight = 2L
  )

  expect_length(out$predicted_cell, 6L)
  expect_true(all(out$predicted_cell %in% c("r1", "r2")))
})

test_that(".transfer_expression_chunked reproduces the dense product", {
  set.seed(17)
  n_anchor <- 6L
  n_query <- 25L
  n_genes <- 10L

  w <- Matrix::rsparsematrix(n_anchor, n_query, density = 0.5)
  w@x <- abs(w@x) + 0.1
  # .anchor_weights gives every query cell at least one anchor, so keep the random
  # fixture inside that invariant rather than leaving all-zero columns behind.
  empty <- which(Matrix::colSums(w) == 0)
  if (length(empty) > 0L) w[1L, empty] <- 0.5
  ref_expr <- matrix(runif(n_genes * n_anchor), nrow = n_genes,
                     dimnames = list(paste0("g", seq_len(n_genes)), NULL))

  # Blocks are spilled through .spill_matched_rna_block, which back-transforms the
  # natural-log values with expm1 before rescaling each column to scale_to.
  expected <- expm1(as.matrix(ref_expr %*% w))

  out_dir <- file.path(tempdir(), paste0("chunk_", as.integer(runif(1, 1, 1e6))))
  got <- .transfer_expression_chunked(
    w, ref_expr, query_cells = paste0("q", seq_len(n_query)),
    scale_to = 10000, out_dir = out_dir, chunk_size = 7L
  )

  expect_equal(ncol(got), n_query)
  expect_equal(nrow(got), n_genes)
  expect_identical(colnames(got), paste0("q", seq_len(n_query)))
  got_dense <- as.matrix(got)
  cors <- vapply(seq_len(n_query), function(j) {
    stats::cor(got_dense[, j], expected[, j])
  }, numeric(1))
  expect_true(all(cors > 0.999))
})

test_that("add_gene_integration_matrix method='marchr' writes predicted columns", {
  proj <- make_integration_project()
  proj <- add_gene_integration_matrix(
    proj, reference_dataset_name = "ref", group_rna = "cell_type",
    method = "marchr", add_matrix_to_project = FALSE,
    use_imputation = FALSE, verbose = FALSE
  )
  cm <- get_cell_metadata(proj, dataset_names = "atac")
  expect_true(all(c("predictedGroup", "predictedScore", "predictedCell") %in% colnames(cm)))
  expect_false(anyNA(cm$predictedGroup))
  expect_true(all(cm$predictedScore >= 0 & cm$predictedScore <= 1))
})

test_that("add_gene_integration_matrix method='marchr' builds the assay", {
  proj <- make_integration_project()
  proj <- add_gene_integration_matrix(
    proj, reference_dataset_name = "ref", group_rna = "cell_type",
    method = "marchr", add_matrix_to_project = TRUE,
    use_imputation = FALSE, verbose = FALSE
  )
  gim <- get_matrix(proj, assay_name = "GeneIntegrationMatrix", dataset_name = "atac")
  expect_s4_class(gim, "IterableMatrix")
  expect_equal(ncol(gim),
               ncol(get_matrix(proj, assay_name = "GeneScoreMatrix", dataset_name = "atac")))
})

test_that("add_gene_integration_matrix method='marchr' combines constrained groups", {
  proj <- make_integration_project()
  atac_cells <- colnames(get_matrix(proj, assay_name = "GeneScoreMatrix",
                                    dataset_name = "atac"))
  rna_cells <- colnames(get_matrix(proj, assay_name = "RNA", dataset_name = "ref"))
  proj <- add_cell_metadata_col(
    proj, stats::setNames(rep(c("L1", "L2"), each = length(atac_cells) / 2), atac_cells),
    col_name = "lineage", dataset_name = "atac"
  )
  proj <- add_cell_metadata_col(
    proj, stats::setNames(rep(c("L1", "L2"), each = length(rna_cells) / 2), rna_cells),
    col_name = "lineage", dataset_name = "ref"
  )

  # Each group has 30 ATAC cells, so at most 30 anchor cells, below the default k.weight of 50.
  proj <- add_gene_integration_matrix(
    proj, reference_dataset_name = "ref", group_rna = "cell_type",
    group_atac = "lineage", group_rna_constraint = "lineage",
    method = "marchr", add_matrix_to_project = TRUE,
    use_imputation = FALSE, transfer_params = list(k.weight = 20L), verbose = FALSE
  )

  gim <- get_matrix(proj, assay_name = "GeneIntegrationMatrix", dataset_name = "atac")
  expect_setequal(colnames(gim), atac_cells)
  expect_equal(unname(round(colSums(as.matrix(gim)))), rep(10000, length(atac_cells)))
})

test_that("add_gene_integration_matrix method='seurat' still builds the assay", {
  skip_if_not_installed("Seurat")
  proj <- make_integration_project()
  proj <- suppressWarnings(
    add_gene_integration_matrix(
      proj, reference_dataset_name = "ref", group_rna = "cell_type",
      method = "seurat", add_matrix_to_project = TRUE,
      use_imputation = FALSE, verbose = FALSE
    )
  )
  gim <- get_matrix(proj, assay_name = "GeneIntegrationMatrix", dataset_name = "atac")
  cm <- get_cell_metadata(proj, dataset_names = "atac")
  expect_s4_class(gim, "IterableMatrix")
  expect_equal(ncol(gim), 60L)
  expect_true(all(cm$predictedGroup %in% c("T", "B")))
})

integration_columns <- "added cell metadata columns 'predictedGroup', 'predictedScore', 'predictedCell'"

test_that("add_gene_integration_matrix logs marchr steps for the default group", {
  withr::local_options(rlib_message_verbosity = "verbose")
  run <- function(...) {
    add_gene_integration_matrix(make_integration_project(), reference_dataset_name = "ref",
                                group_rna = "cell_type", ...)
  }
  setup <- paste0(
    "Gene integration: 60 ATAC cells (1 dataset) vs 'ref' (80 cells), 40 shared genes, ",
    "method 'marchr'"
  )
  anchors <- "^Found [0-9,]+ anchors \\(30 CCA dims\\) \\[Xs\\]$"

  lines <- .strip_log(capture_messages(run(verbose = TRUE)))
  expect_length(lines, 8L)
  expect_match(lines[4], anchors, perl = TRUE)
  expect_identical(lines[-4], c(
    setup,
    "Selected 40 variable genes from 80 RNA cells [Xs]",
    "Imputed gene scores for 60 cells [Xs]",
    "Transferred labels to 60 cells [Xs]",
    "Transferred expression for 60 cells (1 chunk) [Xs]",
    "Wrote GeneIntegrationMatrix (40 genes x 60 cells) [Xs]",
    paste0("Gene integration finished [Xs]: ", integration_columns,
           ", assay 'GeneIntegrationMatrix'")
  ))

  lines <- .strip_log(capture_messages(
    run(use_imputation = FALSE, add_matrix_to_project = FALSE, verbose = TRUE)
  ))
  expect_length(lines, 5L)
  expect_match(lines[3], anchors, perl = TRUE)
  expect_identical(lines[-3], c(
    setup,
    "Selected 40 variable genes from 80 RNA cells [Xs]",
    "Transferred labels to 60 cells [Xs]",
    paste0("Gene integration finished [Xs]: ", integration_columns)
  ))

  expect_no_message(run(verbose = FALSE))
})

test_that("add_gene_integration_matrix logs a block per constrained group", {
  withr::local_options(rlib_message_verbosity = "verbose", MarchR.verbose = NULL)
  atac <- paste0("atac#c", 1:60)
  rna <- paste0("ref#r", 1:80)
  group_list <- list(
    L1 = list(ATAC = atac[1:30], RNA = rna[1:40]),
    L2 = list(ATAC = atac[31:60], RNA = rna[41:80])
  )
  run <- function(...) {
    add_gene_integration_matrix(
      make_integration_project(), reference_dataset_name = "ref", group_rna = "cell_type",
      group_list = group_list, use_imputation = FALSE, transfer_params = list(k.weight = 20L), ...
    )
  }
  group_pass <- function(i, name) {
    c(sprintf("[Group %d/2 '%s' (30 ATAC vs 40 RNA cells)]", i, name),
      "  Selected 40 variable genes from 40 RNA cells [Xs]",
      "  Transferred labels to 30 cells [Xs]",
      "  Transferred expression for 30 cells (1 chunk) [Xs]",
      "  Group finished [Xs]")
  }

  lines <- .strip_log(capture_messages(run(verbose = TRUE)))
  expect_length(lines, 15L)
  expect_match(lines[c(4, 10)], "^  Found [0-9,]+ anchors \\(29 CCA dims\\) \\[Xs\\]$", perl = TRUE)
  expect_identical(lines[-c(4, 10)], c(
    paste0(
      "Gene integration: 60 ATAC cells (1 dataset) vs 'ref' (80 cells), 40 shared genes, ",
      "2 constrained groups, method 'marchr'"
    ),
    group_pass(1, "L1"),
    group_pass(2, "L2"),
    "Wrote GeneIntegrationMatrix (40 genes x 60 cells) [Xs]",
    paste0("Gene integration finished [Xs]: ", integration_columns,
           ", assay 'GeneIntegrationMatrix'")
  ))

  expect_no_message(run())
})

test_that("add_gene_integration_matrix logs one line per seurat block", {
  skip_if_not_installed("Seurat")
  withr::local_options(rlib_message_verbosity = "verbose")
  run <- function(...) {
    suppressWarnings(add_gene_integration_matrix(
      make_integration_project(), reference_dataset_name = "ref", group_rna = "cell_type",
      method = "seurat", ...
    ))
  }

  lines <- .strip_log(capture_messages(run(use_imputation = FALSE, verbose = TRUE)))
  expect_identical(lines, c(
    paste0(
      "Gene integration: 60 ATAC cells (1 dataset) vs 'ref' (80 cells), 40 shared genes, ",
      "1 block (~60 cells), method 'seurat'"
    ),
    "Block 1/1: transferred labels and expression to 60 cells [Xs]",
    "Wrote GeneIntegrationMatrix (40 genes x 60 cells) [Xs]",
    paste0("Gene integration finished [Xs]: ", integration_columns,
           ", assay 'GeneIntegrationMatrix'")
  ))
  expect_length(lines, 4L)

  lines <- .strip_log(capture_messages(
    run(use_imputation = FALSE, add_matrix_to_project = FALSE, verbose = TRUE)
  ))
  expect_identical(lines, c(
    paste0(
      "Gene integration: 60 ATAC cells (1 dataset) vs 'ref' (80 cells), 40 shared genes, ",
      "1 block (~60 cells), method 'seurat'"
    ),
    "Block 1/1: transferred labels to 60 cells [Xs]",
    paste0("Gene integration finished [Xs]: ", integration_columns)
  ))

  expect_no_message(run(verbose = FALSE))
})

test_that("add_gene_integration_matrix logs imputation only for groups large enough to impute", {
  withr::local_options(rlib_message_verbosity = "verbose")
  atac <- paste0("atac#c", 1:60)
  rna <- paste0("ref#r", 1:80)
  group_list <- list(
    small = list(ATAC = atac[1:12], RNA = rna[1:40]),
    large = list(ATAC = atac[13:60], RNA = rna[41:80])
  )
  lines <- .strip_log(capture_messages(add_gene_integration_matrix(
    make_integration_project(), reference_dataset_name = "ref", group_rna = "cell_type",
    group_list = group_list, add_matrix_to_project = FALSE,
    transfer_params = list(k.weight = 5L), verbose = TRUE
  )))
  expect_identical(lines[2], "[Group 1/2 'small' (12 ATAC vs 40 RNA cells)]")
  expect_identical(grep("Imputed", lines, value = TRUE), "  Imputed gene scores for 48 cells [Xs]")
})

test_that("add_gene_integration_matrix warns that marchr ignores the ATAC block arguments", {
  expect_warning(
    add_gene_integration_matrix(
      make_integration_project(), reference_dataset_name = "ref", group_rna = "cell_type",
      sample_cells_atac = 30L, add_matrix_to_project = FALSE, use_imputation = FALSE,
      verbose = FALSE
    ),
    "sample_cells_atac and embedding_atac are ignored"
  )
})

test_that("add_gene_integration_matrix rejects non-cca reduction under marchr", {
  proj <- make_integration_project()
  expect_error(
    add_gene_integration_matrix(
      proj, reference_dataset_name = "ref", group_rna = "cell_type",
      method = "marchr", reduction = "pcaproject", verbose = FALSE
    ),
    "cca"
  )
})

test_that("add_gene_integration_matrix rejects unmapped transfer_params under marchr", {
  proj <- make_integration_project()
  expect_error(
    add_gene_integration_matrix(
      proj, reference_dataset_name = "ref", group_rna = "cell_type",
      method = "marchr", transfer_params = list(bogus = 1), verbose = FALSE
    ),
    "transfer_params"
  )
})

test_that(".anchor_weights caps connections per query cell at k_weight", {
  set.seed(5)
  n_query <- 40L
  weight_emb <- matrix(rnorm(n_query * 4), nrow = n_query,
                       dimnames = list(paste0("q", seq_len(n_query)), NULL))
  # Twelve anchors spread over four anchor cells, so each neighbour backs three anchors.
  # Fanning out uncapped would give k * 3 connections per query cell.
  anchors <- data.frame(cell1 = 1:12, cell2 = rep(1:4, each = 3), score = 1)

  w <- .anchor_weights(anchors, weight_emb, k_weight = 4L)

  expect_lte(max(Matrix::colSums(w > 0)), 4L)
  expect_equal(as.numeric(Matrix::colSums(w)), rep(1, n_query), tolerance = 1e-8)
})
