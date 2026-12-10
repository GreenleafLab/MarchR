# Helper: create a project with fragments and genome references for gene score testing
# Uses BPCells demo data (chr4, chr11, 2600 cells)
create_gene_score_test_project <- function() {
  frags <- BPCells::get_demo_frags()

  proj <- MarchRProject()
  proj <- insert_dataset(proj, dataset_name = "demo")
  proj <- add_fragments(proj, frags, frags_name = "ATAC", dataset_name = "demo")

  # Use a small synthetic gene set for chr4/chr11 to avoid needing GENCODE download
  genes <- tibble::tibble(
    chr = c("chr4", "chr4", "chr11", "chr11", "chr11"),
    start = c(1000000L, 5000000L, 2000000L, 60000000L, 100000000L),
    end = c(1010000L, 5050000L, 2020000L, 60040000L, 100020000L),
    strand = c("+", "-", "+", "+", "-"),
    gene_name = c("GENE_A", "GENE_B", "GENE_C", "GENE_D", "GENE_E")
  )

  chrom_sizes <- tibble::tibble(
    chr = c("chr4", "chr11"),
    start = c(0L, 0L),
    end = c(190214555L, 135086622L)
  )

  list(proj = proj, genes = genes, chrom_sizes = chrom_sizes)
}


########################################################################
# add_gene_score_matrix.MarchRDataset tests
########################################################################

test_that("add_gene_score_matrix.MarchRDataset adds gene score assay", {
  test_data <- create_gene_score_test_project()
  proj <- test_data$proj
  dataset <- proj$datasets[["demo"]]

  # Create a Genome object manually for dataset-level testing
  genome <- Genome()
  genome$chromosome_size <- test_data$chrom_sizes

  dataset <- add_gene_score_matrix(
    dataset,
    genome = genome,
    genes = test_data$genes,
    chrom_sizes = test_data$chrom_sizes,
    blacklist = FALSE,
    output_assay_name = "GeneScoreMatrix"
  )

  expect_true("GeneScoreMatrix" %in% names(dataset$matrices))
  gs_mat <- dataset$matrices[["GeneScoreMatrix"]]
  expect_s4_class(gs_mat, "IterableMatrix")
  # Should have genes as rows, cells as columns
  expect_equal(nrow(gs_mat), 5)
  expect_equal(ncol(gs_mat), 2600)
  expect_true(all(c("GENE_A", "GENE_B", "GENE_C", "GENE_D", "GENE_E") %in% rownames(gs_mat)))
})

test_that("add_gene_score_matrix.MarchRDataset returns matrix when return_matrix = TRUE", {
  test_data <- create_gene_score_test_project()
  dataset <- test_data$proj$datasets[["demo"]]

  genome <- Genome()
  genome$chromosome_size <- test_data$chrom_sizes

  gs_mat <- add_gene_score_matrix(
    dataset,
    genome = genome,
    genes = test_data$genes,
    chrom_sizes = test_data$chrom_sizes,
    blacklist = FALSE,
    return_matrix = TRUE
  )

  expect_s4_class(gs_mat, "IterableMatrix")
  expect_equal(nrow(gs_mat), 5)
  # Dataset should NOT be modified
  expect_false("GeneScoreMatrix" %in% names(dataset$matrices))
})

test_that("add_gene_score_matrix.MarchRDataset respects exclude_chr", {
  test_data <- create_gene_score_test_project()
  dataset <- test_data$proj$datasets[["demo"]]

  genome <- Genome()
  genome$chromosome_size <- test_data$chrom_sizes

  gs_mat <- add_gene_score_matrix(
    dataset,
    genome = genome,
    genes = test_data$genes,
    chrom_sizes = test_data$chrom_sizes,
    blacklist = FALSE,
    exclude_chr = "chr4",
    return_matrix = TRUE
  )

  expect_equal(sort(rownames(gs_mat)), c("GENE_C", "GENE_D", "GENE_E"))
})

test_that("add_gene_score_matrix.MarchRDataset errors without genes or genome", {
  test_data <- create_gene_score_test_project()
  dataset <- test_data$proj$datasets[["demo"]]

  expect_error(
    add_gene_score_matrix(dataset, blacklist = FALSE),
    "genes or genome"
  )
})

test_that("add_gene_score_matrix.MarchRDataset requires stored 'genes' annotations", {
  test_data <- create_gene_score_test_project()
  dataset <- test_data$proj$datasets[["demo"]]

  genome <- Genome()
  genome$chromosome_size <- test_data$chrom_sizes
  genome$annotations[["transcripts"]] <- test_data$genes

  expect_error(
    add_gene_score_matrix(
      dataset,
      genome = genome,
      chrom_sizes = test_data$chrom_sizes,
      blacklist = FALSE
    ),
    "annotations named 'genes'"
  )
})

########################################################################
# add_gene_score_matrix.MarchRProject tests
########################################################################

test_that("add_gene_score_matrix.MarchRProject adds gene scores across datasets", {
  test_data <- create_gene_score_test_project()
  proj <- test_data$proj

  proj <- add_gene_score_matrix(
    proj,
    genes = test_data$genes,
    chrom_sizes = test_data$chrom_sizes,
    blacklist = FALSE,
    output_assay_name = "GeneScoreMatrix"
  )

  expect_true("GeneScoreMatrix" %in% names(proj$datasets[["demo"]]$matrices))
  gs_mat <- proj$datasets[["demo"]]$matrices[["GeneScoreMatrix"]]
  expect_s4_class(gs_mat, "IterableMatrix")
  expect_equal(nrow(gs_mat), 5)
  expect_equal(ncol(gs_mat), 2600)
})

test_that("add_gene_score_matrix.MarchRProject returns matrix list when return_matrix = TRUE", {
  test_data <- create_gene_score_test_project()
  proj <- test_data$proj

  result <- add_gene_score_matrix(
    proj,
    genes = test_data$genes,
    chrom_sizes = test_data$chrom_sizes,
    blacklist = FALSE,
    return_matrix = TRUE
  )

  expect_type(result, "list")
  expect_true("demo" %in% names(result))
  expect_s4_class(result[["demo"]], "IterableMatrix")
  expect_equal(nrow(result[["demo"]]), 5)
})

test_that("add_gene_score_matrix.MarchRProject errors without genes or genome", {
  test_data <- create_gene_score_test_project()
  proj <- test_data$proj

  expect_error(
    add_gene_score_matrix(proj, blacklist = FALSE)
  )
})

test_that("add_gene_score_matrix.MarchRProject requires stored 'genes' annotations", {
  test_data <- create_gene_score_test_project()
  proj <- test_data$proj
  proj$genome$annotations[["transcripts"]] <- test_data$genes

  expect_error(
    add_gene_score_matrix(
      proj,
      chrom_sizes = test_data$chrom_sizes,
      blacklist = FALSE
    ),
    "annotations named 'genes'"
  )
})

test_that("add_gene_score_matrix respects custom output_assay_name", {
  test_data <- create_gene_score_test_project()
  proj <- test_data$proj

  proj <- add_gene_score_matrix(
    proj,
    genes = test_data$genes,
    chrom_sizes = test_data$chrom_sizes,
    blacklist = FALSE,
    output_assay_name = "CustomGS"
  )

  expect_true("CustomGS" %in% names(proj$datasets[["demo"]]$matrices))
  expect_false("GeneScoreMatrix" %in% names(proj$datasets[["demo"]]$matrices))
})

test_that("add_gene_score_matrix.MarchRProject respects exclude_chr", {
  test_data <- create_gene_score_test_project()
  proj <- test_data$proj

  proj <- add_gene_score_matrix(
    proj,
    genes = test_data$genes,
    chrom_sizes = test_data$chrom_sizes,
    blacklist = FALSE,
    exclude_chr = "chr11"
  )

  gs_mat <- proj$datasets[["demo"]]$matrices[["GeneScoreMatrix"]]
  expect_equal(sort(rownames(gs_mat)), c("GENE_A", "GENE_B"))
})

test_that("add_gene_score_matrix respects tile_width parameter", {
  test_data <- create_gene_score_test_project()
  proj <- test_data$proj

  # Compare with different tile widths. Both should work
  proj_500 <- add_gene_score_matrix(
    proj,
    genes = test_data$genes,
    chrom_sizes = test_data$chrom_sizes,
    blacklist = FALSE,
    tile_width = 500,
    output_assay_name = "GS_500"
  )
  proj_1000 <- add_gene_score_matrix(
    proj,
    genes = test_data$genes,
    chrom_sizes = test_data$chrom_sizes,
    blacklist = FALSE,
    tile_width = 1000,
    output_assay_name = "GS_1000"
  )

  gs_500 <- proj_500$datasets[["demo"]]$matrices[["GS_500"]]
  gs_1000 <- proj_1000$datasets[["demo"]]$matrices[["GS_1000"]]
  expect_s4_class(gs_500, "IterableMatrix")
  expect_s4_class(gs_1000, "IterableMatrix")
  # Both should have same number of genes
  expect_equal(nrow(gs_500), nrow(gs_1000))
})

test_that("gene scores are non-negative", {
  test_data <- create_gene_score_test_project()
  proj <- test_data$proj

  gs_mat <- add_gene_score_matrix(
    proj,
    genes = test_data$genes,
    chrom_sizes = test_data$chrom_sizes,
    blacklist = FALSE,
    return_matrix = TRUE
  )[["demo"]]

  # Pull a small sample to check values
  vals <- as.matrix(gs_mat[, 1:min(10, ncol(gs_mat))])
  expect_true(all(vals >= 0))
})

test_that("add_gene_score_matrix errors when overwrite = FALSE and assay exists", {
  test_data <- create_gene_score_test_project()
  proj <- test_data$proj

  proj <- add_gene_score_matrix(
    proj,
    genes = test_data$genes,
    chrom_sizes = test_data$chrom_sizes,
    blacklist = FALSE
  )

  expect_error(
    add_gene_score_matrix(
      proj,
      genes = test_data$genes,
      chrom_sizes = test_data$chrom_sizes,
      blacklist = FALSE,
      overwrite = FALSE
    )
  )

  # Should succeed with overwrite = TRUE
  expect_no_error(
    add_gene_score_matrix(
      proj,
      genes = test_data$genes,
      chrom_sizes = test_data$chrom_sizes,
      blacklist = FALSE,
      overwrite = TRUE
    )
  )
})

test_that("add_gene_score_matrix filters genes to valid chromosomes", {
  test_data <- create_gene_score_test_project()
  proj <- test_data$proj

  # Add a gene on chrM (not in chrom_sizes or fragments)
  genes_with_extra <- rbind(
    test_data$genes,
    tibble::tibble(
      chr = "chrM", start = 1000L, end = 2000L,
      strand = "+", gene_name = "MT_GENE"
    )
  )

  proj <- add_gene_score_matrix(
    proj,
    genes = genes_with_extra,
    chrom_sizes = test_data$chrom_sizes,
    blacklist = FALSE
  )

  gs_mat <- proj$datasets[["demo"]]$matrices[["GeneScoreMatrix"]]
  # chrM gene should be filtered out, leaving only the original 5
  expect_equal(nrow(gs_mat), 5)
  expect_false("MT_GENE" %in% rownames(gs_mat))
})

########################################################################
# Multi-dataset tests
########################################################################

test_that("add_gene_score_matrix works with multi-dataset project", {
  # Create a project with two datasets sharing the same fragments
  frags <- BPCells::get_demo_frags()
  proj <- MarchRProject()

  # Split cells into two datasets
  all_cells <- BPCells::cellNames(frags)
  half <- length(all_cells) %/% 2
  cells_1 <- all_cells[1:half]
  cells_2 <- all_cells[(half + 1):length(all_cells)]

  frags_1 <- frags %>% BPCells::select_cells(cells_1)
  frags_2 <- frags %>% BPCells::select_cells(cells_2)

  proj <- insert_dataset(proj, dataset_name = "ds1")
  proj <- insert_dataset(proj, dataset_name = "ds2")
  proj <- add_fragments(proj, frags_1, frags_name = "ATAC", dataset_name = "ds1")
  proj <- add_fragments(proj, frags_2, frags_name = "ATAC", dataset_name = "ds2")

  genes <- tibble::tibble(
    chr = c("chr4", "chr11"),
    start = c(1000000L, 2000000L),
    end = c(1010000L, 2020000L),
    strand = c("+", "+"),
    gene_name = c("GENE_A", "GENE_C")
  )
  chrom_sizes <- tibble::tibble(
    chr = c("chr4", "chr11"),
    start = c(0L, 0L),
    end = c(190214555L, 135086622L)
  )

  proj <- add_gene_score_matrix(
    proj,
    genes = genes,
    chrom_sizes = chrom_sizes,
    blacklist = FALSE
  )

  expect_true("GeneScoreMatrix" %in% names(proj$datasets[["ds1"]]$matrices))
  expect_true("GeneScoreMatrix" %in% names(proj$datasets[["ds2"]]$matrices))
  expect_equal(ncol(proj$datasets[["ds1"]]$matrices[["GeneScoreMatrix"]]), half)
  expect_equal(
    ncol(proj$datasets[["ds2"]]$matrices[["GeneScoreMatrix"]]),
    length(all_cells) - half
  )
})

########################################################################
# Gene score storage
########################################################################

test_that("add_gene_score_matrix.MarchRProject writes gene scores under proj$dir", {
  test_data <- create_gene_score_test_project()
  proj <- test_data$proj
  proj$dir <- withr::local_tempdir("gs_proj_")
  args <- list(genes = test_data$genes, chrom_sizes = test_data$chrom_sizes, blacklist = FALSE)
  lazy <- do.call(add_gene_score_matrix, c(list(proj, return_matrix = TRUE), args))[["demo"]]

  proj <- do.call(add_gene_score_matrix, c(list(proj), args))

  gs <- proj$datasets[["demo"]]$matrices[["GeneScoreMatrix"]]
  matrices_dir <- file.path(proj$dir, "datasets", "demo", "matrices")
  expect_s4_class(gs, "MatrixDir")
  expect_equal(gs@dir, normalizePath(file.path(matrices_dir, "GeneScoreMatrix")))
  stored <- as(gs, "dgCMatrix")
  exact <- as(lazy, "dgCMatrix")
  expect_identical(dimnames(stored), dimnames(exact))
  expect_identical(stored@i, exact@i)
  expect_equal(BPCells::matrix_type(gs), "float")
  expect_lt(max(abs(stored@x - exact@x) / exact@x), 2^-23)
  expect_identical(list.files(matrices_dir), "GeneScoreMatrix")
})

test_that("add_gene_score_matrix with overwrite = FALSE leaves stored gene scores untouched", {
  test_data <- create_gene_score_test_project()
  proj <- test_data$proj
  proj$dir <- withr::local_tempdir("gs_proj_")
  proj <- add_gene_score_matrix(
    proj, genes = test_data$genes, chrom_sizes = test_data$chrom_sizes, blacklist = FALSE
  )
  before <- as(proj$datasets[["demo"]]$matrices[["GeneScoreMatrix"]], "dgCMatrix")

  expect_error(
    add_gene_score_matrix(
      proj, genes = test_data$genes[1:2, ], chrom_sizes = test_data$chrom_sizes, blacklist = FALSE
    ),
    "already exists"
  )
  expect_identical(as(proj$datasets[["demo"]]$matrices[["GeneScoreMatrix"]], "dgCMatrix"), before)
})

test_that("add_gene_score_matrix.MarchRDataset stores a written matrix", {
  test_data <- create_gene_score_test_project()
  genome <- Genome()
  genome$chromosome_size <- test_data$chrom_sizes

  dataset <- add_gene_score_matrix(
    test_data$proj$datasets[["demo"]],
    genome = genome, genes = test_data$genes, chrom_sizes = test_data$chrom_sizes,
    blacklist = FALSE
  )

  expect_s4_class(dataset$matrices[["GeneScoreMatrix"]], "MatrixDir")
})

test_that("add_gene_score_matrix.MarchRProject computes the same scores in parallel workers", {
  test_data <- create_gene_score_test_project()
  frags <- BPCells::get_demo_frags()
  cells <- BPCells::cellNames(frags)
  proj <- MarchRProject(dir = withr::local_tempdir())
  proj <- add_fragments(proj, BPCells::select_cells(frags, cells[1:1000]), frags_name = "ATAC", dataset_name = "a")
  proj <- add_fragments(proj, BPCells::select_cells(frags, cells[1001:2600]), frags_name = "ATAC", dataset_name = "b")
  scores <- function(threads) {
    add_gene_score_matrix(
      proj, genes = test_data$genes, chrom_sizes = test_data$chrom_sizes, blacklist = FALSE, threads = threads
    )
  }
  serial <- scores(1)
  # Both runs write to the same paths, so keep the serial values in memory.
  serial_values <- lapply(serial$datasets, function(ds) as(ds$matrices$GeneScoreMatrix, "dgCMatrix"))
  parallel <- scores(2)

  for (ds in c("a", "b")) {
    expect_identical(parallel$datasets[[ds]]$matrices$GeneScoreMatrix, serial$datasets[[ds]]$matrices$GeneScoreMatrix)
    expect_identical(as(parallel$datasets[[ds]]$matrices$GeneScoreMatrix, "dgCMatrix"), serial_values[[ds]])
  }
  expect_equal(ncol(serial_values$b), 1600)
  expect_identical(parallel$project_attr, serial$project_attr)
})

test_that("gene scores from shared weights match BPCells::gene_score_archr()", {
  test_data <- create_gene_score_test_project()
  frags <- BPCells::get_demo_frags()
  scores <- function(...) as(MarchR:::.compute_gene_scores(frags, test_data$genes, test_data$chrom_sizes, NULL, ...), "dgCMatrix")
  weights <- function(chr) MarchR:::.gene_score_weights(chr, test_data$genes, test_data$chrom_sizes, NULL)
  expected <- as(BPCells::gene_score_archr(frags, test_data$genes, test_data$chrom_sizes, gene_name_column = "gene_name"), "dgCMatrix")

  expect_identical(scores(), expected)
  expect_identical(scores(weights = weights(BPCells::chrNames(frags))), expected)
  # Weights built for another chromosome order are rebuilt rather than misapplied.
  expect_identical(scores(weights = weights(rev(BPCells::chrNames(frags)))), expected)
})
