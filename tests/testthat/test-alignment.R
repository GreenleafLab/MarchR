# Copyright 2025 BPCellsProjects contributors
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
  ds <- BPCellsDataset()
  ds <- add_matrix(ds, m1, "RNA", matrix_qc = NULL, align_cells = FALSE)
  ds <- add_matrix(ds, m2, "ATAC", matrix_qc = NULL, align_cells = FALSE)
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
  ds <- BPCellsDataset()
  ds <- add_matrix(ds, m1, "RNA", matrix_qc = NULL, align_cells = FALSE)
  ds <- add_matrix(ds, m2, "ATAC", matrix_qc = NULL, align_cells = FALSE)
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
