test_that(".path_relative_to returns relative path inside root and NULL outside", {
  root <- normalizePath(tempfile("proj"), mustWork = FALSE)
  dir.create(root, recursive = TRUE)
  inside <- file.path(root, "datasets", "d1", "matrices", "RNA")
  dir.create(inside, recursive = TRUE)

  expect_equal(.path_relative_to(inside, root), file.path("datasets", "d1", "matrices", "RNA"))
  expect_equal(.path_relative_to(root, root), ".")
  expect_null(.path_relative_to(normalizePath(tempdir()), root))
})

test_that("save_project writes project.rds, materializes matrices, stores relative refs", {
  proj <- create_test_project()
  path <- tempfile("saveproj")

  out <- save_project(proj, path = path)

  expect_true(file.exists(file.path(path, "project.rds")))
  expect_true(dir.exists(file.path(path, "datasets", "dataset_1", "matrices", "RNA")))
  expect_true(dir.exists(file.path(path, "datasets", "dataset_1", "matrices", "ATAC")))

  shell <- readRDS(file.path(path, "project.rds"))
  ref <- shell$datasets[["dataset_1"]]$matrices[["RNA"]]
  expect_s3_class(ref, "marchr_ondisk_ref")
  expect_true(ref$relative)
  expect_equal(ref$path, file.path("datasets", "dataset_1", "matrices", "RNA"))

  expect_s4_class(out$datasets[["dataset_1"]]$matrices[["RNA"]], "MatrixDir")
})

test_that("save_project refuses to overwrite an existing project unless overwrite = TRUE", {
  proj <- create_test_project()
  path <- tempfile("saveproj")
  save_project(proj, path = path)

  expect_error(save_project(proj, path = path), "already exists")
  expect_no_error(save_project(proj, path = path, overwrite = TRUE))
})

test_that("save_project requires an explicit path", {
  expect_error(save_project(create_test_project()), "path")
})

test_that("overwrite prunes data from datasets that were dropped", {
  big <- create_test_project()             # 3 datasets
  path <- tempfile("saveproj")
  save_project(big, path = path)
  expect_true(dir.exists(file.path(path, "datasets", "dataset_2")))

  small <- create_test_project(cells = 5)  # 1 dataset (dataset_1)
  save_project(small, path = path, overwrite = TRUE)

  expect_false(dir.exists(file.path(path, "datasets", "dataset_2")))
  expect_true(dir.exists(file.path(path, "datasets", "dataset_1", "matrices", "RNA")))
})

test_that("a first-time save does not prune pre-existing unrelated dirs", {
  path <- tempfile("saveproj")
  stray <- file.path(path, "datasets", "ghost", "matrices", "old")
  dir.create(stray, recursive = TRUE)
  writeLines("x", file.path(stray, "keep.txt"))

  save_project(create_test_project(), path = path)  # no prior project.rds here

  expect_true(file.exists(file.path(stray, "keep.txt")))
})

test_that("load_project round-trips matrices, metadata, and keeps handles lazy", {
  proj <- create_test_project()
  proj$feature_metadata$note <- "hello"
  path <- tempfile("saveproj")
  save_project(proj, path = path)

  loaded <- load_project(path)

  mat <- loaded$datasets[["dataset_1"]]$matrices[["RNA"]]
  expect_s4_class(mat, "MatrixDir")

  orig <- as.matrix(proj$datasets[["dataset_1"]]$matrices[["RNA"]])
  expect_equal(as.matrix(mat), orig)
  expect_equal(dimnames(mat), dimnames(orig))

  expect_equal(loaded$feature_metadata$note, "hello")
  expect_equal(names(loaded$datasets), names(proj$datasets))
})

test_that("load_project errors clearly when a referenced matrix dir is missing", {
  proj <- create_test_project()
  path <- tempfile("saveproj")
  save_project(proj, path = path)
  unlink(file.path(path, "datasets", "dataset_1", "matrices", "RNA"), recursive = TRUE)

  expect_error(load_project(path), "missing")
})

test_that("load_project errors on missing directory or project.rds", {
  expect_error(load_project(tempfile("nope")), "does not exist")
  empty <- tempfile("empty"); dir.create(empty)
  expect_error(load_project(empty), "project.rds")
})

test_that("a copy = TRUE project is portable: rename the dir and reload", {
  proj <- create_test_project()
  path <- tempfile("saveproj")
  save_project(proj, path = path)

  moved <- paste0(path, "-moved")
  file.rename(path, moved)

  loaded <- load_project(moved)
  expect_equal(
    as.matrix(loaded$datasets[["dataset_1"]]$matrices[["RNA"]]),
    as.matrix(proj$datasets[["dataset_1"]]$matrices[["RNA"]])
  )
})

test_that("copy = FALSE references external data with an absolute pointer and warns", {
  proj <- create_test_project()
  ext <- tempfile("ext_mat")
  proj$datasets[["dataset_1"]]$matrices[["RNA"]] <-
    write_matrix_dir(proj$datasets[["dataset_1"]]$matrices[["RNA"]], ext)

  path <- tempfile("saveproj")
  expect_message(save_project(proj, path = path, copy = FALSE), "not self-contained")

  shell <- readRDS(file.path(path, "project.rds"))
  ref <- shell$datasets[["dataset_1"]]$matrices[["RNA"]]
  expect_false(ref$relative)
  expect_equal(normalizePath(ref$path), normalizePath(ext))

  expect_no_error(load_project(path))
})

test_that("re-saving to the same path is idempotent and reloadable", {
  proj <- create_test_project()
  path <- tempfile("saveproj")
  saved <- save_project(proj, path = path)
  expect_no_error(save_project(saved, path = path, overwrite = TRUE))
  expect_no_error(load_project(path))
})

test_that("fragments and multiple datasets round-trip", {
  proj <- create_test_project(include_fragments = TRUE)
  path <- tempfile("saveproj")
  save_project(proj, path = path)
  loaded <- load_project(path)

  expect_s4_class(loaded$datasets[["dataset_1"]]$fragments[["fragments"]], "FragmentsDir")
  expect_equal(
    cellNames(loaded$datasets[["dataset_1"]]$fragments[["fragments"]]),
    cellNames(proj$datasets[["dataset_1"]]$fragments[["fragments"]])
  )
  expect_equal(length(loaded$datasets), 3L)
})

test_that("save_project persists a stray iterable in any slot and load reopens it", {
  proj <- create_test_project()
  proj$feature_metadata$stray <- proj$datasets[["dataset_1"]]$matrices[["RNA"]]
  before <- as.matrix(proj$feature_metadata$stray)

  path <- tempfile("saveproj")
  expect_no_error(save_project(proj, path = path))

  shell <- readRDS(file.path(path, "project.rds"))
  expect_s3_class(shell$feature_metadata$stray, "marchr_ondisk_ref")

  loaded <- load_project(path)
  expect_s4_class(loaded$feature_metadata$stray, "MatrixDir")
  expect_equal(as.matrix(loaded$feature_metadata$stray), before)
})

test_that("save_project persists impute_weights and load_project reopens them", {
  proj <- create_test_project()

  # Minimal on-disk weight structure mirroring add_impute_weights():
  # one replicate, one block, an on-disk IterableMatrix in a tempfile dir.
  m <- abs(Matrix::rsparsematrix(4, 4, 0.6))
  diag(m) <- 1
  blk <- write_matrix_dir(
    as(as(m, "dgCMatrix"), "IterableMatrix"),
    tempfile("iwblk"), compress = FALSE
  )
  wd <- tempfile("impute_weights_"); dir.create(wd)
  proj$impute_weights <- list(
    weights = list(list(blk)),
    weight_dir = wd,
    params = list(embedding_name = "LSI", td = 3, ka = 4, epsilon = 1)
  )
  before <- as.matrix(proj$impute_weights$weights[[1]][[1]])

  path <- tempfile("saveproj")
  expect_no_error(save_project(proj, path = path))

  # The stray iterable is copied into the project's extra/ store and the
  # serialized shell holds a relative ref, not a live iterable.
  shell <- readRDS(file.path(path, "project.rds"))
  ref <- shell$impute_weights$weights[[1]][[1]]
  expect_s3_class(ref, "marchr_ondisk_ref")
  expect_true(ref$relative)
  expect_true(dir.exists(file.path(path, ref$path)))

  # Reload reopens a functional matrix identical to the original.
  loaded <- load_project(path)
  reopened <- loaded$impute_weights$weights[[1]][[1]]
  expect_s4_class(reopened, "MatrixDir")
  expect_equal(as.matrix(reopened), before)

  # Load -> resave-in-place -> reload must not lose the weights: the reopened
  # block already points at its target dir, so save must not delete it first.
  resaved <- save_project(loaded, path = path, overwrite = TRUE)
  reloaded <- load_project(path)
  expect_equal(as.matrix(reloaded$impute_weights$weights[[1]][[1]]), before)
})

test_that("save_project persists arbitrary on-disk iterables anywhere in the project", {
  # Any BPCells iterable outside the datasets matrices/fragments should be
  # persisted automatically, e.g. a MarkerResult's cached $matrix.
  proj <- create_test_project()

  m <- matrix(as.double(1:24), nrow = 4, dimnames = list(paste0("f", 1:4), paste0("c", 1:6)))
  im <- write_matrix_dir(
    as(as(m, "dgCMatrix"), "IterableMatrix"), tempfile("mk"), compress = FALSE
  )
  proj$marker_results[["GeneScoreMatrix"]] <- list(
    results = data.frame(feature = paste0("f", 1:4)),
    matrix = im,
    params = list(assay_name = "GeneScoreMatrix")
  )
  before <- as.matrix(im)

  path <- tempfile("saveproj")
  expect_no_error(save_project(proj, path = path))

  shell <- readRDS(file.path(path, "project.rds"))
  ref <- shell$marker_results[["GeneScoreMatrix"]]$matrix
  expect_s3_class(ref, "marchr_ondisk_ref")

  loaded <- load_project(path)
  reopened <- loaded$marker_results[["GeneScoreMatrix"]]$matrix
  expect_s4_class(reopened, "MatrixDir")
  expect_equal(as.matrix(reopened), before)
  # Non-iterable fields survive untouched.
  expect_equal(loaded$marker_results[["GeneScoreMatrix"]]$params$assay_name, "GeneScoreMatrix")
})

test_that("save_project muffles BPCells write notices and keeps its own notices", {
  withr::local_options(rlib_message_verbosity = "verbose")
  proj <- create_test_project()
  expect_no_message(save_project(proj, path = tempfile("saveproj")))

  proj$datasets[["dataset_1"]]$matrices[["RNA"]] <- write_matrix_dir(
    proj$datasets[["dataset_1"]]$matrices[["RNA"]], tempfile("ext_mat"), compress = FALSE
  )
  msgs <- capture_messages(save_project(proj, path = tempfile("saveproj"), copy = FALSE))
  expect_match(
    msgs[-length(msgs)], "^Writing '.*' into the project directory: it was not already stored on disk"
  )
  expect_match(
    msgs[length(msgs)], "^Saved project references data outside its directory \\(not self-contained\\):"
  )
})
