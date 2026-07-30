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
    n_dims = 3L, cca_rank = 4L, threads = 1L
  )

  expect_equal(dim(cca$reference), c(length(ref_cells), 3L))
  expect_equal(dim(cca$query), c(length(query_cells), 3L))
  expect_identical(rownames(cca$reference), ref_cells)
  expect_identical(rownames(cca$query), query_cells)
})

# Build an ATAC project (GeneScoreMatrix + IterativeLSI embedding) plus a separate
# RNA reference dataset carrying an "RNA" assay and a known cell-type label column.
make_integration_project <- function() {
  set.seed(42)
  genes <- paste0("G", 1:40)
  atac_cells <- paste0("atac#c", 1:60)
  proj <- MarchRProject(dir = file.path(tempdir(),
                        paste0("intgr_", as.integer(runif(1, 1, 1e6)))))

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
  skip_if_not_installed("Seurat")
  proj <- make_integration_project()
  # Seurat warns that this deliberately small fixture has too few features for
  # its default CCA approximation; the integration behavior is still testable.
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
  skip_if_not_installed("Seurat")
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
  skip_if_not_installed("Seurat")
  proj <- make_integration_project()
  expect_error(
    add_gene_integration_matrix(proj, reference_dataset_name = "ref",
      atac_dataset_names = "atac", group_rna = "not_a_column", verbose = FALSE),
    "group_rna"
  )
})

test_that("add_gene_integration_matrix runs with MAGIC imputation enabled", {
  skip_if_not_installed("Seurat")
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
