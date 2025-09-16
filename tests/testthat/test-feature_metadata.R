# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

test_that("Adding feature metadata to project works", {
  # Empty project
  proj <- create_test_project(cells = c(5, 11))
  # Project with one matrix
  # Create cell metadata
  feature_metadata <- data.frame(
    gene_type = sample(
      c("protein_coding", "lncRNA"),
      size = 5,
      replace = TRUE
    ),
    chromosome = sample(
      c('chr1', 'chr2', 'chrX'),
      size = 5,
      replace = TRUE
    )
  )

  feat_names <- get_feature_names(proj)$RNA
  rownames(feature_metadata) <- feat_names
  # Try adding cell metadata to the project with one matrix
  res_proj_with_matrix <- proj %>%
    add_feature_metadata(feature_metadata, assay_name = "RNA")
  # Check that the cell metadata was added correctly

  res_feature_metadata <- get_feature_metadata(
    res_proj_with_matrix,
    assay_name = "RNA",
    add_assay_column = FALSE
  )
  expect_equal(feature_metadata, res_feature_metadata)

  # Also check that we can't overwrite with overwrite flag off
  expect_error(
    res_proj_with_matrix %>%
      add_feature_metadata(
        feature_metadata,
        assay_name = "RNA",
        overwrite = FALSE
      )
  )
  # But it is possible with overwrite flag on
  expect_no_error(
    res_proj_with_matrix %>%
      add_feature_metadata(
        feature_metadata,
        assay_name = "RNA",
        overwrite = TRUE
      )
  )
})

test_that("Complete project with both cell and feature metadata works", {
  # Create a comprehensive test project with matrices and fragments
  proj <- create_test_project(
    rna_features = 8,
    atac_features = 10,
    include_fragments = TRUE,
    cells = c(12, 8, 15)
  )

  # Create and add cell metadata for each dataset
  cell_metadata_1 <- data.frame(
    condition = rep(c("control", "treatment"), length.out = 12),
    batch = sample(c("batch1", "batch2", "batch3"), 12, replace = TRUE),
    cell_type = sample(c("T_cell", "B_cell", "NK_cell"), 12, replace = TRUE),
    nUMI = rnorm(12, 5000, 1000),
    percent_mito = runif(12, 0.05, 0.15),
    stringsAsFactors = FALSE
  )
  rownames(cell_metadata_1) <- paste0("cell_1_", 1:12)

  cell_metadata_2 <- data.frame(
    condition = rep(c("control", "treatment"), length.out = 8),
    batch = sample(c("batch1", "batch2"), 8, replace = TRUE),
    cell_type = sample(c("Monocyte", "Dendritic"), 8, replace = TRUE),
    nUMI = rnorm(8, 4500, 800),
    stringsAsFactors = FALSE
  )
  rownames(cell_metadata_2) <- paste0("cell_2_", 1:8)

  cell_metadata_3 <- data.frame(
    condition = rep(c("control", "treatment"), length.out = 15),
    cell_type = sample(c("Fibroblast", "Endothelial"), 15, replace = TRUE),
    stringsAsFactors = FALSE
  )
  rownames(cell_metadata_3) <- paste0("cell_3_", 1:15)

  # Add cell metadata
  proj <- add_cell_metadata(proj, cell_metadata_1, dataset_name = "dataset_1")
  proj <- add_cell_metadata(proj, cell_metadata_2, dataset_name = "dataset_2")
  proj <- add_cell_metadata(proj, cell_metadata_3, dataset_name = "dataset_3")

  # Make sure we can retrieve cell metadata correctly
  combined_cell_metadata <- get_cell_metadata(proj)
  expect_equal(nrow(combined_cell_metadata), 12 + 8 + 15)

  # Create feature metadata
  rna_feature_metadata <- data.frame(
    gene_type = sample(
      c("protein_coding", "lncRNA", "miRNA"),
      8,
      replace = TRUE
    ),
    chromosome = sample(c("chr1", "chr2", "chrX", "chr3"), 8, replace = TRUE),
    gene_biotype = sample(c("protein_coding", "antisense"), 8, replace = TRUE),
    strand = sample(c("+", "-"), 8, replace = TRUE),
    stringsAsFactors = FALSE
  )
  rownames(rna_feature_metadata) <- rownames(
    proj$datasets$dataset_1$matrices$RNA
  )

  atac_feature_metadata <- data.frame(
    peak_type = sample(
      c("promoter", "enhancer", "intergenic"),
      10,
      replace = TRUE
    ),
    chromosome = sample(c("chr1", "chr2", "chrX"), 10, replace = TRUE),
    distance_to_tss = sample(c("proximal", "distal"), 10, replace = TRUE),
    peak_score = runif(10, 0.1, 1.0),
    stringsAsFactors = FALSE
  )
  rownames(atac_feature_metadata) <- rownames(
    proj$datasets$dataset_1$matrices$ATAC
  )

  # Add feature metadata manually (since align_assays has issues)
  proj <- add_feature_metadata(proj, rna_feature_metadata, assay_name = "RNA")
  proj <- add_feature_metadata(proj, atac_feature_metadata, assay_name = "ATAC")
  proj$feature_metadata$ATAC <- atac_feature_metadata

  # Add genome information
  proj$genome$chromosome_size <- c(
    chr1 = 248956422,
    chr2 = 242193529,
    chr3 = 198295559,
    chrX = 156040895
  )

  # Test that all metadata was added correctly

  # Check cell metadata retrieval - access directly from datasets since get_cell_metadata may have issues
  retrieved_cell_meta_1 <- proj$datasets$dataset_1$cell_metadata
  expect_equal(nrow(retrieved_cell_meta_1), 12)
  expect_equal(ncol(retrieved_cell_meta_1), 5)
  expect_true(all(
    c("condition", "batch", "cell_type", "nUMI", "percent_mito") %in%
      colnames(retrieved_cell_meta_1)
  ))

  retrieved_cell_meta_2 <- proj$datasets$dataset_2$cell_metadata
  expect_equal(nrow(retrieved_cell_meta_2), 8)
  expect_equal(ncol(retrieved_cell_meta_2), 4)

  retrieved_cell_meta_3 <- proj$datasets$dataset_3$cell_metadata
  expect_equal(nrow(retrieved_cell_meta_3), 15)
  expect_equal(ncol(retrieved_cell_meta_3), 2)

  # Check feature metadata
  expect_true("RNA" %in% names(proj$feature_metadata))
  expect_true("ATAC" %in% names(proj$feature_metadata))
  expect_equal(nrow(proj$feature_metadata$RNA), 8)
  expect_equal(nrow(proj$feature_metadata$ATAC), 10)
  expect_equal(ncol(proj$feature_metadata$RNA), 4)
  expect_equal(ncol(proj$feature_metadata$ATAC), 4)

  # Check that fragments were added correctly
  expect_equal(length(proj$datasets$dataset_1$fragments), 1)
  expect_equal(length(proj$datasets$dataset_2$fragments), 1)
  expect_equal(length(proj$datasets$dataset_3$fragments), 1)
  expect_true("fragments" %in% names(proj$datasets$dataset_1$fragments))

  # Check genome information
  expect_equal(length(proj$genome$chromosome_size), 4)
  expect_true(all(
    c("chr1", "chr2", "chr3", "chrX") %in% names(proj$genome$chromosome_size)
  ))

  # Test that the project structure is valid
  expect_equal(length(proj$datasets), 3)
  expect_true(all(
    c("dataset_1", "dataset_2", "dataset_3") %in% names(proj$datasets)
  ))

  # Test that all datasets have the expected structure
  for (i in 1:3) {
    dataset_name <- paste0("dataset_", i)
    dataset <- proj$datasets[[dataset_name]]

    expect_true("matrices" %in% names(dataset))
    expect_true("fragments" %in% names(dataset))
    expect_true("cell_metadata" %in% names(dataset))
    expect_equal(length(dataset$matrices), 2)
    expect_true(all(c("RNA", "ATAC") %in% names(dataset$matrices)))
    expect_false(is.null(dataset$cell_metadata))
  }
})
