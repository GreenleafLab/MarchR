test_that("add_matrix.MarchRProject prefixes cell names by default", {
  proj <- MarchRProject()
  mat <- create_small_matrix(5, 5, "range", "gene", "cell")
  proj <- add_matrix(proj, mat, mat_name = "RNA", dataset_name = "sample1")
  stored <- get_matrix(proj, assay_name = "RNA", dataset_name = "sample1")
  expect_true(all(startsWith(colnames(stored), "sample1#")))
  expect_equal(colnames(stored), paste0("sample1#", colnames(mat)))
})

test_that("add_matrix.MarchRProject skips prefix when prefix_cells = FALSE", {
  proj <- MarchRProject()
  mat <- create_small_matrix(5, 5, "range", "gene", "cell")
  proj <- add_matrix(proj, mat, mat_name = "RNA", dataset_name = "sample1",
                     prefix_cells = FALSE)
  stored <- get_matrix(proj, assay_name = "RNA", dataset_name = "sample1")
  expect_equal(colnames(stored), colnames(mat))
})

test_that("add_matrix.MarchRProject is idempotent (no double prefix)", {
  proj <- MarchRProject()
  mat <- create_small_matrix(5, 5, "range", "gene", "cell")
  colnames(mat) <- paste0("sample1#", colnames(mat))
  proj <- add_matrix(proj, mat, mat_name = "RNA", dataset_name = "sample1")
  stored <- get_matrix(proj, assay_name = "RNA", dataset_name = "sample1")
  # Should not double-prefix
  expect_equal(colnames(stored), colnames(mat))
})

test_that("add_fragments.MarchRProject prefixes cell names by default", {
  proj <- MarchRProject()
  frags_df <- tibble::tibble(
    chr = "chr1",
    start = seq(1L, 50L, 4L),
    end = start + 2L,
    cell_id = "cell_1"
  )
  frags <- as(frags_df, "IterableFragments")
  proj <- add_fragments(proj, frags, frags_name = "ATAC",
                        dataset_name = "sample1")
  stored_frags <- proj$datasets[["sample1"]]$fragments[["ATAC"]]
  expect_true(all(startsWith(cellNames(stored_frags), "sample1#")))
})

test_that("add_fragments.MarchRProject skips prefix when prefix_cells = FALSE", {
  proj <- MarchRProject()
  frags_df <- tibble::tibble(
    chr = "chr1",
    start = seq(1L, 50L, 4L),
    end = start + 2L,
    cell_id = "cell_1"
  )
  frags <- as(frags_df, "IterableFragments")
  proj <- add_fragments(proj, frags, frags_name = "ATAC",
                        dataset_name = "sample1", prefix_cells = FALSE)
  stored_frags <- proj$datasets[["sample1"]]$fragments[["ATAC"]]
  expect_equal(cellNames(stored_frags), "cell_1")
})

test_that("strip_cell_prefix removes dataset prefix", {
  prefixed <- c("sample1#cell_1", "sample1#cell_2", "sample2#cell_1")
  expect_equal(strip_cell_prefix(prefixed), c("cell_1", "cell_2", "cell_1"))
})

test_that("strip_cell_prefix handles names without prefix", {
  unprefixed <- c("cell_1", "cell_2")
  expect_equal(strip_cell_prefix(unprefixed), unprefixed)
})

test_that("multi-dataset extraction has unique cell names after prefixing", {
  proj <- MarchRProject()
  mat <- create_small_matrix(5, 3, "range", "gene", "cell")
  proj <- add_matrix(proj, mat, mat_name = "RNA", dataset_name = "sample1")
  proj <- add_matrix(proj, mat, mat_name = "RNA", dataset_name = "sample2")
  combined <- proj[["RNA"]]
  # 3 cells per dataset, all unique after prefixing
  expect_equal(length(unique(colnames(combined))), 6)
  expect_true(all(startsWith(colnames(combined)[1:3], "sample1#")))
  expect_true(all(startsWith(colnames(combined)[4:6], "sample2#")))
})
