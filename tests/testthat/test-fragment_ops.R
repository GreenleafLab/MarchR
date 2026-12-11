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

test_that("add_tile_matrix with materialize = FALSE keeps a lazy matrix and writes nothing", {
  stored <- .add_test_tiles(.tile_test_project(), frags_name = "ATAC")$datasets$d1$matrices$TileMatrix
  proj <- .add_test_tiles(.tile_test_project(), frags_name = "ATAC", materialize = FALSE)
  lazy <- proj$datasets$d1$matrices$TileMatrix

  expect_s4_class(lazy, "TileMatrix")
  expect_false(dir.exists(file.path(proj$dir, "datasets")))
  expect_null(proj$datasets$d1$feature_totals$TileMatrix)
  expect_identical(as(lazy, "dgCMatrix"), as(stored, "dgCMatrix"))
})

test_that("add_tile_matrix rejects arguments it does not use", {
  expect_error(
    .add_test_tiles(.tile_test_project(), frags_name = "ATAC", tile_width = 20), "must be empty"
  )
})

test_that("print marks a lazy TileMatrix as computed when read", {
  lazy <- .add_test_tiles(.tile_test_project(), frags_name = "ATAC", materialize = FALSE)
  stored <- .add_test_tiles(.tile_test_project(), frags_name = "ATAC")

  expect_match(
    capture.output(print(lazy)), "TileMatrix (computed when read)", fixed = TRUE, all = FALSE
  )
  expect_false(any(grepl("computed when read", capture.output(print(stored)), fixed = TRUE)))
})

# Three datasets holding different cells, so a matrix registered to the wrong dataset shows.
.multi_tile_test_project <- function(env = parent.frame()) {
  frags <- create_test_dataset(include_fragments = TRUE)$fragments$fragments
  cells <- BPCells::cellNames(frags)
  keep <- list(d1 = cells[1:3], d2 = cells[3:5], d3 = cells[c(1, 5)])
  proj <- MarchRProject(dir = withr::local_tempdir(.local_envir = env))
  for (ds in names(keep)) {
    proj <- add_fragments(proj, BPCells::select_cells(frags, keep[[ds]]), frags_name = "ATAC", dataset_name = ds)
  }
  proj
}

test_that("add_tile_matrix builds the same project in parallel workers", {
  proj <- .multi_tile_test_project()
  serial <- .add_test_tiles(proj, frags_name = "ATAC", threads = 1)
  # Both runs write to the same paths, so keep the serial values in memory.
  serial_values <- lapply(serial$datasets, function(ds) as(ds$matrices$TileMatrix, "dgCMatrix"))
  parallel <- .add_test_tiles(proj, frags_name = "ATAC", threads = 2)

  for (ds in names(proj$datasets)) {
    expect_identical(parallel$datasets[[ds]]$matrices$TileMatrix, serial$datasets[[ds]]$matrices$TileMatrix)
    expect_identical(as(parallel$datasets[[ds]]$matrices$TileMatrix, "dgCMatrix"), serial_values[[ds]])
    totals <- lapply(list(serial, parallel), function(p) p$datasets[[ds]]$feature_totals$TileMatrix)
    expect_identical(totals[[2]][c("cells", "features")], totals[[1]][c("cells", "features")])
    expect_identical(as(totals[[2]]$counts, "dgCMatrix"), as(totals[[1]]$counts, "dgCMatrix"))
  }
  expect_identical(parallel$project_attr, serial$project_attr)
  expect_true(all(startsWith(colnames(serial_values$d2), "d2#")))
})

test_that("add_tile_matrix names the dataset whose worker failed", {
  skip_on_os("windows") # no forking there, so the error comes straight from BPCells
  frags <- create_test_dataset(include_fragments = TRUE)$fragments$fragments
  frags_dir <- file.path(withr::local_tempdir(), "frags")
  proj <- MarchRProject(dir = withr::local_tempdir())
  proj <- add_fragments(proj, frags, frags_name = "ATAC", dataset_name = "d1")
  proj <- add_fragments(proj, BPCells::write_fragments_dir(frags, frags_dir), frags_name = "ATAC", dataset_name = "d2")
  unlink(frags_dir, recursive = TRUE)

  expect_error(.add_test_tiles(proj, frags_name = "ATAC", threads = 2), "Failed to build 1 of 2 datasets")
  expect_error(.add_test_tiles(proj, frags_name = "ATAC", threads = 2), "d2: ")
})

test_that("a stored TileMatrix rebuilds its tile names from its tiling, also after saving", {
  proj <- .add_test_tiles(.multi_tile_test_project(), frags_name = "ATAC")
  lazy <- .add_test_tiles(proj, frags_name = "ATAC", return_matrix = TRUE)
  row_names_bytes <- function(m) file.size(file.path(m@dir, "row_names"))

  for (ds in names(lazy)) {
    m <- proj$datasets[[ds]]$matrices$TileMatrix
    expect_equal(row_names_bytes(m), 0)
    expect_identical(rownames(m), rownames(lazy[[ds]]))
    expect_identical(unname(as(m, "dgCMatrix")), unname(as(lazy[[ds]], "dgCMatrix")))
    expect_true(MarchR:::.feature_totals_valid(proj$datasets[[ds]]$feature_totals$TileMatrix, m))
  }
  for (copy in c(TRUE, FALSE)) {
    path <- withr::local_tempdir()
    saved <- save_project(proj, path = path, copy = copy, overwrite = TRUE)
    for (ds in names(lazy)) {
      expect_identical(rownames(saved$datasets[[ds]]$matrices$TileMatrix), rownames(lazy[[ds]]))
      m <- load_project(path)$datasets[[ds]]$matrices$TileMatrix
      expect_identical(rownames(m), rownames(lazy[[ds]]))
      expect_equal(row_names_bytes(m), 0)
      expect_true(file.exists(file.path(m@dir, .TILING_FILE)))
    }
  }
  # Saving an unnamed matrix over a saved tile matrix must not give it the old tile names.
  path <- withr::local_tempdir()
  save_project(proj, path = path, overwrite = TRUE)
  unnamed <- proj$datasets$d1$matrices$TileMatrix
  rownames(unnamed) <- NULL
  proj$datasets$d1$matrices$TileMatrix <- unnamed
  save_project(proj, path = path, overwrite = TRUE)
  expect_null(rownames(load_project(path)$datasets$d1$matrices$TileMatrix))

  ds <- .add_test_tiles(create_test_dataset(include_fragments = TRUE), frags_name = "fragments")
  expect_equal(row_names_bytes(ds$matrices$TileMatrix), 0)
  expect_identical(
    rownames(ds$matrices$TileMatrix),
    rownames(.add_test_tiles(ds, frags_name = "fragments", return_matrix = TRUE))
  )
})

# Two 10x fragment files holding different cells of BPCells' demo data.
.tenx_files <- function(env = parent.frame()) {
  frags <- BPCells::get_demo_frags()
  cells <- BPCells::cellNames(frags)
  dir <- withr::local_tempdir(.local_envir = env)
  keep <- list(a = cells[1:300], b = cells[301:700])
  files <- c(a = file.path(dir, "a.tsv.gz"), b = file.path(dir, "b.tsv.gz"))
  for (ds in names(files)) BPCells::write_fragments_10x(BPCells::select_cells(frags, keep[[ds]]), files[[ds]])
  list(files = files, cells = keep)
}
.frag_md5 <- function(proj, ds) {
  unname(tools::md5sum(list.files(file.path(proj$dir, "datasets", ds, "fragments", "ATAC"), full.names = TRUE)))
}

test_that("import_fragments_10x writes the same datasets in parallel workers as the tutorial's steps", {
  tenx <- .tenx_files()
  serial <- import_fragments_10x(MarchRProject(dir = withr::local_tempdir()), tenx$files, threads = 1)
  parallel <- import_fragments_10x(MarchRProject(dir = withr::local_tempdir()), tenx$files, threads = 2)

  expect_identical(names(parallel$datasets), c("a", "b"))
  for (ds in c("a", "b")) {
    expect_identical(.frag_md5(parallel, ds), .frag_md5(serial, ds))
    # A 10x file lists cells in order of first appearance, so compare the cells, not their order.
    expect_setequal(BPCells::cellNames(get_fragments(parallel, dataset_name = ds, "ATAC")), paste0(ds, "#", tenx$cells[[ds]]))
  }
  tutorial <- BPCells::write_fragments_dir(BPCells::open_fragments_10x(tenx$files[["b"]]), file.path(withr::local_tempdir(), "b"))
  expect_identical(unname(tools::md5sum(list.files(tutorial@dir, full.names = TRUE))), .frag_md5(serial, "b"))
})

test_that("import_fragments_10x keeps the requested cells and checks its inputs", {
  tenx <- .tenx_files()
  keep <- tenx$cells$a[1:5]
  proj <- import_fragments_10x(MarchRProject(dir = withr::local_tempdir()), tenx$files, cells = list(a = keep), threads = 2)
  expect_identical(BPCells::cellNames(get_fragments(proj, dataset_name = "a", "ATAC")), paste0("a#", keep))
  expect_length(BPCells::cellNames(get_fragments(proj, dataset_name = "b", "ATAC")), 400)

  expect_error(import_fragments_10x(MarchRProject(dir = withr::local_tempdir()), unname(tenx$files)), "named by dataset")
  expect_error(import_fragments_10x(MarchRProject(dir = withr::local_tempdir()), c(x = "missing.tsv.gz")), "not found")
})

test_that("qc_fragments on a project QCs every dataset, the same in parallel workers and one at a time", {
  tenx <- .tenx_files()
  proj <- import_fragments_10x(MarchRProject(dir = withr::local_tempdir()), tenx$files, threads = 1)
  genes <- data.frame(chr = c("chr4", "chr4", "chr11"), start = c(1e6, 5e6, 2e6), end = c(1.01e6, 5.05e6, 2.02e6),
                      strand = c("+", "-", "+"), gene_name = c("A", "B", "C"))
  blacklist <- data.frame(chr = "chr11", start = 1, end = 1e5)
  # Threshold at dataset a's median fragment count, so about half its cells are filtered out.
  n_frags <- stats::median(BPCells::qc_scATAC(get_fragments(proj, dataset_name = "a", "ATAC"), genes, blacklist)$nFrags)
  qc <- function(p, threads, ...) {
    qc_fragments(p, gene_annotations = genes, blacklist = blacklist, n_frags = n_frags, tss_enrichment = -Inf,
                 threads = threads, ...)
  }
  serial <- qc(proj, 1)
  parallel <- qc(proj, 2)
  one_by_one <- proj
  for (ds in c("a", "b")) one_by_one <- qc(one_by_one, 1, dataset_name = ds)

  for (ds in c("a", "b")) {
    expect_identical(parallel$datasets[[ds]]$qc_frags$ATAC, serial$datasets[[ds]]$qc_frags$ATAC)
    expect_identical(one_by_one$datasets[[ds]]$qc_frags$ATAC, serial$datasets[[ds]]$qc_frags$ATAC)
    expect_identical(BPCells::cellNames(get_fragments(parallel, dataset_name = ds, "ATAC")),
                     BPCells::cellNames(get_fragments(serial, dataset_name = ds, "ATAC")))
  }
  expect_lt(length(BPCells::cellNames(get_fragments(serial, dataset_name = "a", "ATAC"))), 300)
})
