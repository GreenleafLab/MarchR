# Helper: project with two synthetic embedding assays across two datasets.
# Embeddings are stored as dims x cells IterableMatrix assays, matching how
# IterativeLSI/PCA persist their output.
make_embedding_proj <- function(seed = 1L) {
  set.seed(seed)
  proj <- MarchRProject()
  for (d in c("dataset_1", "dataset_2")) {
    ncells <- if (d == "dataset_1") 20L else 15L
    atac <- matrix(rnorm(6L * ncells, sd = 3), nrow = 6L)   # high-variance modality
    rna  <- matrix(rnorm(4L * ncells, sd = 1), nrow = 4L)   # low-variance modality
    rownames(atac) <- paste0("dim_", seq_len(6L))
    rownames(rna)  <- paste0("dim_", seq_len(4L))
    colnames(atac) <- colnames(rna) <- paste0(d, "#bc_", seq_len(ncells))
    atac <- as(as(atac, "dgCMatrix"), "IterableMatrix")
    rna  <- as(as(rna,  "dgCMatrix"), "IterableMatrix")
    proj <- add_matrix(proj, atac, mat_name = "LSI_ATAC", dataset_name = d, prefix_cells = FALSE)
    proj <- add_matrix(proj, rna,  mat_name = "LSI_RNA",  dataset_name = d, prefix_cells = FALSE)
  }
  proj
}

test_that("add_combined_dims produces an assay with summed dimensions", {
  proj <- make_embedding_proj()
  proj <- add_combined_dims(proj, c("LSI_ATAC", "LSI_RNA"), output_name = "CombinedDims")

  combined <- proj[["CombinedDims", "dataset_1"]]
  expect_equal(nrow(combined), 6L + 4L)         # dims of both modalities
  expect_equal(ncol(combined), 20L)             # cells in dataset_1
  expect_true("CombinedDims" %in% names(proj$datasets[["dataset_2"]]$matrices))
})

test_that("add_combined_dims equalizes per-modality variance contribution", {
  proj <- make_embedding_proj()
  proj <- add_combined_dims(proj, c("LSI_ATAC", "LSI_RNA"), output_name = "CombinedDims")

  combined <- as.matrix(t(proj[["CombinedDims"]]))
  atac_block <- combined[, 1:6, drop = FALSE]
  rna_block  <- combined[, 7:10, drop = FALSE]

  expect_equal(sum(apply(atac_block, 2, stats::var)), 1, tolerance = 0.05)
  expect_equal(sum(apply(rna_block, 2, stats::var)),  1, tolerance = 0.05)
})

test_that("add_combined_dims applies dim_weights per modality", {
  proj <- make_embedding_proj()
  proj <- add_combined_dims(
    proj, c("LSI_ATAC", "LSI_RNA"),
    output_name = "Weighted", dim_weights = c(2, 1)
  )
  combined <- as.matrix(t(proj[["Weighted"]]))
  atac_block <- combined[, 1:6, drop = FALSE]
  rna_block  <- combined[, 7:10, drop = FALSE]
  expect_equal(sum(apply(atac_block, 2, stats::var)), 4, tolerance = 0.2)
  expect_equal(sum(apply(rna_block, 2, stats::var)),  1, tolerance = 0.05)
})

test_that("add_combined_dims validates inputs", {
  proj <- make_embedding_proj()
  expect_error(add_combined_dims(proj, "LSI_ATAC"), "at least two")
  expect_error(
    add_combined_dims(proj, c("LSI_ATAC", "LSI_RNA"), dim_weights = c(1)),
    "one weight per embedding"
  )
  expect_error(
    add_combined_dims(proj, c("LSI_ATAC", "MISSING")),
    "not found in dataset"
  )
  proj <- add_combined_dims(proj, c("LSI_ATAC", "LSI_RNA"), output_name = "CombinedDims")
  expect_error(
    add_combined_dims(proj, c("LSI_ATAC", "LSI_RNA"), output_name = "CombinedDims"),
    "already exists"
  )
})

test_that("add_combined_dims prints no BPCells notices", {
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- make_embedding_proj()
  expect_no_message(add_combined_dims(proj, c("LSI_ATAC", "LSI_RNA")))
})

test_that("add_umap consumes the combined embedding by name", {
  skip_if_not_installed("uwot")
  proj <- make_embedding_proj()
  proj <- add_combined_dims(proj, c("LSI_ATAC", "LSI_RNA"), output_name = "CombinedDims")
  proj <- add_umap(proj, embedding_name = "CombinedDims", n_neighbors = 5L)
  meta <- get_cell_metadata(proj)
  expect_true(all(c("UMAP_1", "UMAP_2") %in% colnames(meta)))
})

# Helper: write a small 10x-style HDF5 with mixed feature types to a tempfile.
# feature_names defaults to feature_ids; pass distinct symbols to test id/symbol handling.
write_test_10x_h5 <- function(path, barcodes, seed = 1L, feature_names = NULL) {
  set.seed(seed)
  ngenes <- 5L
  npeaks <- 3L
  nrows <- ngenes + npeaks
  m <- matrix(rpois(nrows * length(barcodes), lambda = 2), nrow = nrows)
  m <- as(as(m, "dgCMatrix"), "IterableMatrix")
  feature_ids   <- c(paste0("GENE", seq_len(ngenes)), paste0("PEAK", seq_len(npeaks)))
  if (is.null(feature_names)) feature_names <- feature_ids
  feature_types <- c(rep("Gene Expression", ngenes), rep("Peaks", npeaks))
  rownames(m) <- feature_ids
  colnames(m) <- barcodes
  suppressWarnings(
    write_matrix_10x_hdf5(
      m, path,
      barcodes = barcodes,
      feature_ids = feature_ids,
      feature_names = feature_names,
      feature_types = feature_types
    )
  )
  invisible(path)
}

# Helper: a project whose single dataset has an ATAC assay with known barcodes.
make_atac_proj <- function(barcodes, dataset = "sampleA") {
  proj <- MarchRProject()
  atac <- matrix(rpois(6L * length(barcodes), 2), nrow = 6L)
  rownames(atac) <- paste0("tile_", seq_len(6L))
  colnames(atac) <- barcodes
  atac <- as(as(atac, "dgCMatrix"), "IterableMatrix")
  add_matrix(proj, atac, mat_name = "TileMatrix", dataset_name = dataset, prefix_cells = TRUE)
}

test_that("import_feature_matrix_10x keeps only Gene Expression features", {
  bc <- paste0("bc_", 1:10)
  h5 <- withr::local_tempfile(fileext = ".h5")
  write_test_10x_h5(h5, bc)
  proj <- make_atac_proj(bc)

  proj <- import_feature_matrix_10x(proj, h5, dataset_name = "sampleA")
  rna <- proj[["GeneExpressionMatrix", "sampleA"]]
  expect_equal(nrow(rna), 5L)                       # 5 genes, 3 peaks dropped
  expect_true(all(grepl("^GENE", rownames(rna))))
})

test_that("import_feature_matrix_10x intersects barcodes and stays aligned", {
  atac_bc <- paste0("bc_", 1:10)
  rna_bc  <- paste0("bc_", 4:12)          # overlap = bc_4..bc_10 (7 cells)
  h5 <- withr::local_tempfile(fileext = ".h5")
  write_test_10x_h5(h5, rna_bc)
  proj <- make_atac_proj(atac_bc)

  proj <- import_feature_matrix_10x(proj, h5, dataset_name = "sampleA")

  rna  <- proj[["GeneExpressionMatrix", "sampleA"]]
  atac <- proj[["TileMatrix", "sampleA"]]
  expect_equal(ncol(rna), 7L)
  expect_identical(colnames(rna), colnames(atac))   # aligned after import
  expect_true(validate_cell_alignment(proj$datasets[["sampleA"]]))
})

test_that("import_feature_matrix_10x errors on empty barcode overlap", {
  h5 <- withr::local_tempfile(fileext = ".h5")
  write_test_10x_h5(h5, paste0("x_", 1:5))
  proj <- make_atac_proj(paste0("y_", 1:5))
  expect_error(
    import_feature_matrix_10x(proj, h5, dataset_name = "sampleA"),
    "No shared barcodes"
  )
})

test_that("import_feature_matrix_10x drops genes_to_exclude", {
  bc <- paste0("bc_", 1:8)
  h5 <- withr::local_tempfile(fileext = ".h5")
  write_test_10x_h5(h5, bc)
  proj <- make_atac_proj(bc)
  proj <- import_feature_matrix_10x(
    proj, h5, dataset_name = "sampleA", genes_to_exclude = c("GENE1", "GENE2")
  )
  rna <- proj[["GeneExpressionMatrix", "sampleA"]]
  expect_equal(nrow(rna), 3L)                        # 5 genes - 2 excluded
  expect_false(any(c("GENE1", "GENE2") %in% rownames(rna)))
})

# Feature IDs written by write_test_10x_h5 are GENE1..GENE5 (genes) and PEAK1..PEAK3;
# distinct symbols exercise the ID-vs-symbol handling.
gene_symbols_5 <- c("Xkr4", "Sox17", "Mrpl15", "Lypla1", "Tcea1")

test_that("import_feature_matrix_10x keeps feature IDs and stores symbols", {
  bc  <- paste0("bc_", 1:8)
  syms <- c(gene_symbols_5, "PEAK1", "PEAK2", "PEAK3")
  h5 <- withr::local_tempfile(fileext = ".h5")
  write_test_10x_h5(h5, bc, feature_names = syms)
  proj <- make_atac_proj(bc)
  proj <- import_feature_matrix_10x(proj, h5, dataset_name = "sampleA")

  rna <- proj[["GeneExpressionMatrix", "sampleA"]]
  expect_true(all(grepl("^GENE", rownames(rna))))    # feature IDs, not symbols
  expect_false(any(gene_symbols_5 %in% rownames(rna)))

  fmeta <- get_feature_metadata(proj, assay_names = "GeneExpressionMatrix")
  expect_true("gene_symbol" %in% colnames(fmeta))
  expect_equal(fmeta[paste0("GENE", 1:5), "gene_symbol"], gene_symbols_5)
})

test_that("import_feature_matrix_10x genes_to_exclude matches symbol or ID", {
  bc  <- paste0("bc_", 1:8)
  syms <- c(gene_symbols_5, "PEAK1", "PEAK2", "PEAK3")
  h5 <- withr::local_tempfile(fileext = ".h5")
  write_test_10x_h5(h5, bc, feature_names = syms)

  proj_sym <- make_atac_proj(bc)
  proj_sym <- import_feature_matrix_10x(
    proj_sym, h5, dataset_name = "sampleA", genes_to_exclude = "Sox17"
  )
  rna_sym <- proj_sym[["GeneExpressionMatrix", "sampleA"]]
  expect_equal(nrow(rna_sym), 4L)                    # 5 genes - 1 dropped by symbol
  expect_false("GENE2" %in% rownames(rna_sym))       # Sox17 maps to GENE2
  fmeta_sym <- get_feature_metadata(proj_sym, assay_names = "GeneExpressionMatrix")
  expect_false("Sox17" %in% fmeta_sym$gene_symbol)

  proj_id <- make_atac_proj(bc)
  proj_id <- import_feature_matrix_10x(
    proj_id, h5, dataset_name = "sampleA", genes_to_exclude = "GENE1"
  )
  rna_id <- proj_id[["GeneExpressionMatrix", "sampleA"]]
  expect_equal(nrow(rna_id), 4L)                     # 5 genes - 1 dropped by ID
  expect_false("GENE1" %in% rownames(rna_id))
})

test_that("import_feature_matrix_10x reports its steps and what it added", {
  withr::local_options(rlib_message_verbosity = "verbose")
  h5 <- withr::local_tempfile(fileext = ".h5")
  write_test_10x_h5(h5, paste0("bc_", 4:12))
  proj <- make_atac_proj(paste0("bc_", 1:10))

  lines <- .strip_log(capture_messages(import_feature_matrix_10x(
    proj, h5, dataset_name = "sampleA", genes_to_exclude = c("GENE1", "GENE2"), verbose = TRUE
  )))
  expect_length(lines, 4)
  expect_identical(lines, c(
    sprintf("Feature import: '%s' (Gene Expression) into 'sampleA'", basename(h5)),
    "Excluded 2 features matching genes_to_exclude",
    "Matched 7 barcodes, dropped 3 ATAC-only and 2 RNA-only cells",
    paste(
      "Feature import finished [Xs]: added assay 'GeneExpressionMatrix' (3 features x 7 cells),",
      "feature metadata 'gene_symbol'"
    )
  ))

  lines <- .strip_log(capture_messages(import_feature_matrix_10x(
    proj, h5, dataset_name = "sampleA", genes_to_exclude = "MISSING", verbose = TRUE
  )))
  expect_length(lines, 3)
  expect_identical(lines[2], "Matched 7 barcodes, dropped 3 ATAC-only and 2 RNA-only cells")

  expect_no_message(import_feature_matrix_10x(proj, h5, dataset_name = "sampleA", verbose = FALSE))
})

test_that("import_feature_matrix_10x warns when gene symbols are unreadable", {
  withr::local_options(rlib_message_verbosity = "verbose")
  bc <- paste0("bc_", 1:8)
  h5 <- withr::local_tempfile(fileext = ".h5")
  write_test_10x_h5(h5, bc)
  list_objects <- BPCells:::hdf5_group_objnames_cpp
  # BPCells' writer always writes features/name, so hide it to simulate a file without symbols.
  testthat::local_mocked_bindings(
    hdf5_group_objnames_cpp = function(path, group) {
      objs <- list_objects(path, group)
      if (group == "matrix/features") setdiff(objs, "name") else objs
    },
    .package = "BPCells"
  )
  fallback <- paste0(
    "^Gene symbols unavailable; genes_to_exclude matched IDs only and no symbol metadata was added\\.$"
  )

  expect_warning(
    lines <- .strip_log(capture_messages(
      proj <- import_feature_matrix_10x(make_atac_proj(bc), h5, dataset_name = "sampleA", verbose = TRUE)
    )),
    fallback
  )
  expect_identical(lines, c(
    sprintf("Feature import: '%s' (Gene Expression) into 'sampleA'", basename(h5)),
    "Matched 8 barcodes, dropped 0 ATAC-only and 0 RNA-only cells",
    "Feature import finished [Xs]: added assay 'GeneExpressionMatrix' (5 features x 8 cells)"
  ))
  fmeta <- get_feature_metadata(proj, assay_names = "GeneExpressionMatrix")
  expect_false("gene_symbol" %in% colnames(fmeta))
  expect_warning(
    import_feature_matrix_10x(make_atac_proj(bc), h5, dataset_name = "sampleA", verbose = FALSE),
    fallback
  )
})
