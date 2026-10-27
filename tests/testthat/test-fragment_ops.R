test_that("add_tile_matrix on a MarchRDataset stores a column-major TileMatrix", {
  ds <- .add_test_tiles(create_test_dataset(include_fragments = TRUE), frags_name = "fragments")

  expect_s4_class(ds$matrices$TileMatrix, "MatrixDir")
  expect_equal(storage_order(ds$matrices$TileMatrix), "col")
  expect_equal(dim(ds$matrices$TileMatrix), c(6L, 5L))
})

test_that("add_tile_matrix stores a column-major TileMatrix in the project directory", {
  proj <- .tile_test_project()
  lazy <- .add_test_tiles(proj, frags_name = "ATAC", return_matrix = TRUE)$d1
  proj <- .add_test_tiles(proj, frags_name = "ATAC")
  stored <- proj$datasets$d1$matrices$TileMatrix

  expect_s4_class(stored, "MatrixDir")
  expect_equal(storage_order(stored), "col")
  expect_equal(
    normalizePath(stored@dir),
    normalizePath(file.path(proj$dir, "datasets", "d1", "matrices", "TileMatrix"))
  )
  expect_equal(storage_order(lazy), "row")
  expect_identical(as(stored, "dgCMatrix"), as(lazy, "dgCMatrix"))
})

test_that("add_tile_matrix auto-selects the only fragment set", {
  ds <- .add_test_tiles(create_test_dataset(include_fragments = TRUE))
  proj <- .add_test_tiles(.tile_test_project())

  expect_true("TileMatrix" %in% names(ds$matrices))
  expect_true("TileMatrix" %in% names(proj$datasets$d1$matrices))
})

test_that("add_tile_matrix keeps the existing matrix when overwrite = FALSE", {
  proj <- .add_test_tiles(.tile_test_project(), frags_name = "ATAC")
  before <- as(proj$datasets$d1$matrices$TileMatrix, "dgCMatrix")

  expect_error(
    .add_test_tiles(proj, frags_name = "ATAC", binarize = TRUE, overwrite = FALSE),
    "already exists"
  )
  expect_identical(as(proj$datasets$d1$matrices$TileMatrix, "dgCMatrix"), before)
})

test_that("a saved TileMatrix stays column-major, in place or copied", {
  proj <- .add_test_tiles(.tile_test_project(), frags_name = "ATAC")
  stored_dir <- normalizePath(proj$datasets$d1$matrices$TileMatrix@dir)

  save_project(proj, path = proj$dir)
  in_place <- load_project(proj$dir)$datasets$d1$matrices$TileMatrix
  expect_equal(storage_order(in_place), "col")
  expect_equal(normalizePath(in_place@dir), stored_dir)

  copy_dir <- withr::local_tempdir()
  save_project(proj, path = copy_dir)
  expect_equal(storage_order(load_project(copy_dir)$datasets$d1$matrices$TileMatrix), "col")
})
