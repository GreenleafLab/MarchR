# Copyright 2025 MarchR contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

test_that("align_cells intersect works", {
  # make two small IterableMatrix objects with partially overlapping cols
  m1 <- create_small_matrix(
    3,
    3,
    val_method = "range",
    row_name_prefix = "g",
    col_name_prefix = "c"
  )
  m2 <- create_small_matrix(
    2,
    4,
    val_method = "range",
    row_name_prefix = "p",
    col_name_prefix = "c"
  )
  colnames(m2) <- c("c_2", "c_3", "c_4", "c_1")
  ds <- MarchRDataset()
  ds <- add_matrix(ds, m1, "RNA")
  ds <- add_matrix(ds, m2, "ATAC")
  out <- align_cells(ds, how = "intersect")

  expected <- intersect(colnames(m1), colnames(m2))

  # both assays should now have exactly those three columns
  expect_equal(sort(colnames(out$matrices$RNA)), sort(expected))
  expect_equal(sort(colnames(out$matrices$ATAC)), sort(expected))
})

test_that("align_cells zero_fill adds union of cells and zeros missing entries", {
  m1 <- create_small_matrix(
    2,
    2,
    val_method = "range",
    row_name_prefix = "f",
    col_name_prefix = "c"
  )
  m2 <- create_small_matrix(
    2,
    3,
    val_method = "range",
    row_name_prefix = "p",
    col_name_prefix = "c"
  )
  ds <- MarchRDataset()
  ds <- add_matrix(ds, m1, "RNA")
  ds <- add_matrix(ds, m2, "ATAC")
  out <- align_cells(ds, how = "zero_fill")

  # union of columns = c1, c2, c3, c4
  expected <- union(colnames(m1), colnames(m2))
  # both assays should have all four columns
  expect_equal(colnames(out$matrices$RNA), expected)
  expect_equal(sort(colnames(out$matrices$ATAC)), expected)
  # any column that was missing in m1 must now be all zeros
  added_in_m1 <- setdiff(expected, colnames(m1))
  if (length(added_in_m1)) {
    expect_true(all(as(out$matrices$RNA[, added_in_m1], "dgCMatrix") == 0))
  }
  # and similarly for m2
  added_in_m2 <- setdiff(expected, colnames(m2))
  if (length(added_in_m2)) {
    expect_true(all(as(out$matrices$ATAC[, added_in_m2], "dgCMatrix") == 0))
  }
})

test_that("project alignment forwards both modes and aligns metadata", {
  ds <- MarchRDataset()
  ds$matrices <- list(
    RNA = as(matrix(c(1, 2), 1, dimnames = list("g", c("A", "B"))), "IterableMatrix"),
    ATAC = as(matrix(c(3, 4), 1, dimnames = list("p", c("B", "C"))), "IterableMatrix")
  )
  ds$cell_metadata <- data.frame(label = c("b", "a"), row.names = c("B", "A"))
  proj <- MarchRProject()
  proj$datasets <- list(sample = ds)
  for (how in c("intersect", "zero_fill")) {
    out <- align_cells(proj, how = how)
    expected <- if (how == "intersect") "B" else c("A", "B", "C")
    expect_identical(colnames(out$datasets$sample$matrices$RNA), expected)
    expect_identical(colnames(out$datasets$sample$matrices$ATAC), expected)
    expect_identical(rownames(out$datasets$sample$cell_metadata), expected)
    expect_true(validate_cell_alignment(out$datasets$sample))
    expect_true(validate_cell_alignment(out, lazy = TRUE)$sample)
    expect_equal(as.matrix(out$datasets$sample$matrices$RNA),
                 as.matrix(align_cells(ds, how = how)$matrices$RNA))
  }
  out <- align_cells(proj, how = "zero_fill")
  expect_identical(out$datasets$sample$cell_metadata$label, c("a", "b", NA_character_))
  expect_error(align_cells(proj, how = "invalid"), "arg")
  expect_error(align_cells(proj, datasets = "missing"), "existing datasets")
})

test_that("alignment validates order and exact membership", {
  ds <- create_test_dataset(cells = 3L)
  expect_true(validate_cell_alignment(ds))
  ds$matrices$ATAC <- ds$matrices$ATAC[, 3:1]
  expect_false(validate_cell_alignment(ds))
  expect_true(validate_cell_alignment(align_cells(ds)))
  ds$matrices$RNA <- ds$matrices$RNA[, 1:2]
  expect_false(validate_cell_alignment(ds))
  expect_true(validate_cell_alignment(align_cells(ds)))
  colnames(ds$matrices$RNA) <- c("duplicate", "duplicate")
  expect_false(validate_cell_alignment(ds))
  expect_error(align_cells(ds), "unique, non-missing")
})

test_that("fragments-only, empty and disjoint datasets align safely", {
  empty <- MarchRDataset()
  expect_identical(align_cells(empty), empty)
  expect_true(validate_cell_alignment(empty))
  ds <- create_test_dataset(include_fragments = TRUE, cells = 3L)
  ds$matrices <- list()
  expect_true(validate_cell_alignment(ds))
  expect_identical(cellNames(align_cells(ds)$fragments[[1]]), cellNames(ds$fragments[[1]]))
  ds$fragments$other <- select_cells(ds$fragments[[1]], rev(cellNames(ds$fragments[[1]])))
  expect_false(validate_cell_alignment(ds))
  expect_true(validate_cell_alignment(align_cells(ds)))

  ds <- MarchRDataset()
  ds$matrices <- list(
    A = as(matrix(1, 1, dimnames = list("g", "A")), "IterableMatrix"),
    B = as(matrix(2, 1, dimnames = list("g", "B")), "IterableMatrix")
  )
  out <- align_cells(ds)
  expect_equal(ncol(out$matrices$A), 0L)
  expect_true(validate_cell_alignment(out))
})

test_that("zero-fill represents empty fragment cells without inventing fragments", {
  ds <- create_test_dataset(include_fragments = TRUE, cells = 3L)
  original <- ds$fragments[[1]]
  cells <- colnames(ds$matrices$RNA)
  ds$fragments[[1]] <- select_cells(original, cells[1:2])
  out <- align_cells(ds, how = "zero_fill")
  expect_true(validate_cell_alignment(out))
  expect_identical(cellNames(out$fragments[[1]]), cells)
  persisted <- write_fragments_memory(out$fragments[[1]])
  expect_identical(cellNames(persisted), cells)
  expect_setequal(unique(as.data.frame(persisted)$cell_id), cells[1:2])
})
