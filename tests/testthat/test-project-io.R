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

  expect_no_error(suppressMessages(load_project(path)))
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
    msgs[-length(msgs)],
    "^Writing '.*' into the saved project: it is not stored on disk as a matrix or a cell/feature"
  )
  expect_match(
    msgs[length(msgs)], "^Saved project references data outside its directory \\(not self-contained\\):"
  )
})

########################################################################
# copy = FALSE checkpoints
########################################################################

test_that(".fragment_leaves finds every stored input under lazy fragment operations", {
  dataset <- create_test_project(include_fragments = TRUE, cells = 6)$datasets[["dataset_1"]]
  frags <- dataset$fragments[["fragments"]]
  a <- write_fragments_dir(frags, tempfile("frags_a"))
  b <- write_fragments_dir(frags, tempfile("frags_b"))
  merged <- c(prefix_cell_names(a, "a#"), prefix_cell_names(b, "b#"))

  leaves <- .fragment_leaves(select_cells(merged, cellNames(merged)[c(1, 8)]))

  expect_equal(vapply(leaves, function(leaf) leaf@dir, character(1)), c(a@dir, b@dir))
})

# One-dataset project stored under `data_dir`, with prefixed cell names and a cell subset on top.
stored_project <- function(data_dir) {
  base <- create_test_project(include_fragments = TRUE, cells = 6)$datasets[["dataset_1"]]
  proj <- MarchRProject(dir = data_dir)
  frags <- write_fragments_dir(base$fragments[["fragments"]], file.path(data_dir, "fragments"))
  proj <- add_fragments(proj, frags, frags_name = "fragments", dataset_name = "d1")
  rna <- write_matrix_dir(
    .prefix_cell_names_matrix(base$matrices[["RNA"]], "d1"), file.path(data_dir, "RNA"),
    compress = FALSE
  )
  proj <- add_matrix(proj, rna, dataset_name = "d1", mat_name = "RNA")
  subset_cells(proj, paste0("d1#cell_1_", 2:5), by_dataset = FALSE)
}

# Like stored_project(), but the RNA matrix and fragments are bare stored directories.
bare_stored_project <- function(data_dir) {
  base <- create_test_project(include_fragments = TRUE, cells = 6)$datasets[["dataset_1"]]
  frags <- write_fragments_dir(
    prefix_cell_names(base$fragments[["fragments"]], "d1#"), file.path(data_dir, "fragments")
  )
  rna <- write_matrix_dir(
    .prefix_cell_names_matrix(base$matrices[["RNA"]], "d1"), file.path(data_dir, "RNA"),
    compress = FALSE
  )
  proj <- add_fragments(MarchRProject(dir = data_dir), frags, frags_name = "fragments",
                        dataset_name = "d1")
  add_matrix(proj, rna, dataset_name = "d1", mat_name = "RNA")
}

rna_values <- function(proj) as(proj$datasets[["d1"]]$matrices[["RNA"]], "dgCMatrix")
frag_values <- function(proj) as(proj$datasets[["d1"]]$fragments[["fragments"]], "data.frame")

test_that("copy = FALSE references stored data and its lazy cell subsets without copying them", {
  data_dir <- withr::local_tempdir("stored_")
  proj <- stored_project(data_dir)
  path <- withr::local_tempdir("checkpoint_")

  expect_message(save_project(proj, path = path, copy = FALSE), "not self-contained")

  expect_false(dir.exists(file.path(path, "datasets")))
  loaded <- suppressMessages(load_project(path))
  stored <- all_matrix_inputs(loaded$datasets[["d1"]]$matrices[["RNA"]])
  expect_equal(stored[[1]]@dir, normalizePath(file.path(data_dir, "RNA")))
  expect_identical(rna_values(loaded), rna_values(proj))
  expect_identical(frag_values(loaded), frag_values(proj))

  suppressMessages(save_project(loaded, path = path, copy = FALSE, overwrite = TRUE))
  expect_identical(rna_values(suppressMessages(load_project(path))), rna_values(proj))
})

test_that("a copy = FALSE save inside the data directory survives moving that directory", {
  data_dir <- withr::local_tempdir("stored_")
  proj <- stored_project(data_dir)
  before <- list(rna = rna_values(proj), frags = frag_values(proj))
  suppressMessages(save_project(proj, path = data_dir, copy = FALSE))
  moved <- paste0(data_dir, "-moved")
  file.rename(data_dir, moved)
  withr::defer(unlink(moved, recursive = TRUE))

  loaded <- suppressMessages(load_project(moved))

  expect_identical(rna_values(loaded), before$rna)
  expect_identical(frag_values(loaded), before$frags)
})

test_that("copy = FALSE writes data stored in R's temporary directory into the saved project", {
  data_dir <- withr::local_tempdir("stored_")
  proj <- stored_project(data_dir)
  before <- list(rna = rna_values(proj), frags = frag_values(proj))
  local_mocked_bindings(.session_temp_dir = function() normalizePath(data_dir))
  path <- withr::local_tempdir("checkpoint_")

  msgs <- capture_messages(save_project(proj, path = path, copy = FALSE))

  expect_match(msgs, "temporary directory", all = FALSE)
  unlink(data_dir, recursive = TRUE)
  loaded <- suppressMessages(load_project(path))
  expect_identical(rna_values(loaded), before$rna)
  expect_identical(frag_values(loaded), before$frags)
})

test_that("load_project rejects reordered cells in a checkpoint matrix", {
  proj <- create_test_project(cells = 5)
  rna_dir <- file.path(withr::local_tempdir("stored_"), "RNA")
  rna <- proj$datasets$dataset_1$matrices$RNA
  proj$datasets$dataset_1$matrices$RNA <- write_matrix_dir(rna, rna_dir)
  path <- withr::local_tempdir("checkpoint_")
  suppressMessages(save_project(proj, path = path, copy = FALSE))

  updated <- 2 * rna
  write_matrix_dir(updated, rna_dir, compress = FALSE, overwrite = TRUE)
  loaded <- suppressMessages(load_project(path))
  expect_equal(as.matrix(loaded$datasets$dataset_1$matrices$RNA), as.matrix(updated))

  write_matrix_dir(rna[, rev(seq_len(ncol(rna)))], rna_dir, overwrite = TRUE)
  expect_error(load_project(path), "no longer matches")

  # Older checkpoint references predate identity checks.
  shell_path <- file.path(path, "project.rds")
  shell <- readRDS(shell_path)
  shell$datasets$dataset_1$matrices$RNA$names_hash <- NULL
  saveRDS(shell, shell_path)
  expect_no_error(suppressMessages(load_project(path)))
})

test_that("load_project rejects renamed cells in a checkpoint fragment directory", {
  proj <- create_test_project(include_fragments = TRUE, cells = 5)
  frag_dir <- file.path(withr::local_tempdir("stored_"), "fragments")
  frags <- write_fragments_dir(proj$datasets$dataset_1$fragments$fragments, frag_dir)
  proj$datasets$dataset_1$fragments$fragments <- frags
  path <- withr::local_tempdir("checkpoint_")
  suppressMessages(save_project(proj, path = path, copy = FALSE))
  expect_no_error(suppressMessages(load_project(path)))

  cellNames(frags) <- paste0("new_", cellNames(frags))
  write_fragments_dir(frags, frag_dir, overwrite = TRUE)
  expect_error(load_project(path), "no longer matches")
})

test_that("load_project reports changed or missing data behind checkpoint recipes", {
  data_dir <- withr::local_tempdir("stored_")
  proj <- stored_project(data_dir)
  path <- withr::local_tempdir("checkpoint_")
  suppressMessages(save_project(proj, path = path, copy = FALSE))

  rna_dir <- file.path(data_dir, "RNA")
  rna <- open_matrix_dir(rna_dir)
  write_matrix_dir(rna[rev(seq_len(nrow(rna))), ], rna_dir, overwrite = TRUE)
  expect_error(load_project(path), "no longer matches")

  write_matrix_dir(open_matrix_dir(rna_dir)[1:2, ], rna_dir, overwrite = TRUE)
  expect_error(load_project(path), "no longer matches")

  unlink(file.path(data_dir, "fragments"), recursive = TRUE)
  expect_error(load_project(path), "missing")
})

test_that("copy = FALSE keeps the working dir and load_project restores it while it exists", {
  data_dir <- withr::local_tempdir("stored_")
  proj <- stored_project(data_dir)
  proj$dir <- withr::local_tempdir("work_")
  path <- withr::local_tempdir("checkpoint_")

  saved <- suppressMessages(save_project(proj, path = path, copy = FALSE))

  expect_equal(saved$dir, proj$dir)
  expect_equal(suppressMessages(load_project(path))$dir, normalizePath(proj$dir))
  unlink(proj$dir, recursive = TRUE)
  msgs <- capture_messages(loaded <- load_project(path))
  expect_match(msgs, "no longer exists", all = FALSE)
  expect_equal(loaded$dir, normalizePath(path))
})

test_that("saving over a copy = FALSE save never prunes directories", {
  data_dir <- withr::local_tempdir("stored_")
  proj <- stored_project(data_dir)
  path <- withr::local_tempdir("checkpoint_")
  suppressMessages(save_project(proj, path = path, copy = FALSE))
  shared <- file.path(path, "datasets", "other", "matrices", "RNA")
  dir.create(shared, recursive = TRUE)

  suppressMessages(save_project(proj, path = path, copy = FALSE, overwrite = TRUE))

  expect_true(dir.exists(shared))
})

test_that("copy = FALSE saves a lazy tile matrix as a recipe without its tile names", {
  proj <- stored_project(withr::local_tempdir("stored_")) |>
    add_tile_matrix(
      frags_name = "fragments", ranges = .tile_ranges, blacklist = FALSE, binarize = TRUE,
      materialize = FALSE
    ) |>
    subset_cells(paste0("d1#cell_1_", 3:5), by_dataset = FALSE)
  tiles <- proj$datasets$d1$matrices$TileMatrix
  path <- withr::local_tempdir("checkpoint_")

  suppressMessages(save_project(proj, path = path, copy = FALSE))

  ref <- readRDS(file.path(path, "project.rds"))$datasets$d1$matrices$TileMatrix
  expect_false(dir.exists(file.path(path, "datasets")))
  expect_null(ref$tile_recipe@dimnames[[1]])
  loaded <- suppressMessages(load_project(path))$datasets$d1$matrices$TileMatrix
  expect_identical(dimnames(loaded), dimnames(tiles))
  expect_identical(as(loaded, "dgCMatrix"), as(tiles, "dgCMatrix"))
})

test_that("load_project says when it loads a checkpoint and what it reads", {
  data_dir <- withr::local_tempdir("stored_")
  proj <- stored_project(data_dir)
  checkpoint <- withr::local_tempdir("checkpoint_")
  copy <- withr::local_tempdir("copy_")
  suppressMessages(save_project(proj, path = checkpoint, copy = FALSE))
  suppressMessages(save_project(proj, path = copy))

  msgs <- capture_messages(load_project(checkpoint))

  expect_match(msgs, "Loaded a checkpoint", all = FALSE)
  expect_match(msgs, "2 of its matrices and fragment sets are recipes", all = FALSE)
  expect_match(msgs, normalizePath(data_dir), fixed = TRUE, all = FALSE)
  expect_silent(load_project(copy))
})

test_that("copy = FALSE copies UMAP models and linkage matrices stored in R's temporary directory", {
  data_dir <- withr::local_tempdir("stored_")
  proj <- stored_project(data_dir)
  model <- file.path(data_dir, "embeddings", "UMAP", "uwot-model.tar")
  dir.create(dirname(model), recursive = TRUE)
  writeLines("model", model)
  proj$embeddings$UMAP <- list(model_path = model)
  links <- file.path(data_dir, "coaccessibility_peaks")
  dir.create(links)
  writeLines("links", file.path(links, "version"))
  proj$co_accessibility <- structure(data.frame(score = 1), agg_path = links)
  local_mocked_bindings(.session_temp_dir = function() normalizePath(data_dir))
  path <- withr::local_tempdir("checkpoint_")

  msgs <- capture_messages(save_project(proj, path = path, copy = FALSE))

  shell <- readRDS(file.path(path, "project.rds"))
  expect_match(msgs, "working directory is in R's temporary directory", all = FALSE)
  expect_equal(shell$embeddings$UMAP$model_path, file.path("embeddings", "UMAP", "uwot-model.tar"))
  expect_true(file.exists(file.path(path, shell$embeddings$UMAP$model_path)))
  expect_equal(attr(shell$co_accessibility, "agg_path"), file.path("extra", "linkage-coaccessibility"))
  expect_true(file.exists(file.path(path, "extra", "linkage-coaccessibility", "version")))
})

########################################################################
# copy = TRUE copies stored directories file by file
########################################################################

test_that("copy = TRUE copies stored matrix and fragment directories file by file", {
  data_dir <- withr::local_tempdir("stored_")
  proj <- bare_stored_project(data_dir)
  before <- list(rna = rna_values(proj), frags = frag_values(proj))
  src <- c(proj$datasets$d1$matrices$RNA@dir, proj$datasets$d1$fragments$fragments@dir)
  # Only a file-by-file copy carries over a file BPCells did not write.
  for (dir in src) writeLines("x", file.path(dir, "marker"))
  path <- withr::local_tempdir("copy_")

  saved <- save_project(proj, path = path)

  out <- c(saved$datasets$d1$matrices$RNA@dir, saved$datasets$d1$fragments$fragments@dir)
  md5 <- function(dir) unname(tools::md5sum(list.files(dir, full.names = TRUE)))
  for (i in seq_along(src)) {
    expect_true(startsWith(out[[i]], normalizePath(path)))
    expect_identical(list.files(out[[i]]), list.files(src[[i]]))
    expect_identical(md5(out[[i]]), md5(src[[i]]))
  }
  expect_identical(rna_values(saved), before$rna)
  expect_identical(frag_values(saved), before$frags)
  loaded <- load_project(path)
  expect_identical(rna_values(loaded), before$rna)
  expect_identical(frag_values(loaded), before$frags)
})

test_that("copy = TRUE over an earlier save replaces each data directory", {
  proj <- bare_stored_project(withr::local_tempdir("stored_"))
  path <- withr::local_tempdir("copy_")
  save_project(proj, path = path)
  stale <- file.path(path, "datasets", "d1", "matrices", "RNA", "stale")
  writeLines("x", stale)

  save_project(proj, path = path, overwrite = TRUE)

  expect_false(file.exists(stale))
  expect_identical(rna_values(load_project(path)), rna_values(proj))
})

test_that("copy = TRUE refuses an existing data directory without overwrite", {
  path <- withr::local_tempdir("copy_")
  dir.create(file.path(path, "datasets", "d1", "matrices", "RNA"), recursive = TRUE)
  proj <- bare_stored_project(withr::local_tempdir("stored_"))

  expect_error(save_project(proj, path = path), "already exists")
})

test_that("copy = TRUE errors when a stored directory has been deleted", {
  data_dir <- withr::local_tempdir("stored_")
  proj <- bare_stored_project(data_dir)
  unlink(file.path(data_dir, "fragments"), recursive = TRUE)

  expect_error(save_project(proj, path = withr::local_tempdir("copy_")), "No stored data")
})

test_that("copy = TRUE stores a transposed view of a stored matrix as that view", {
  data_dir <- withr::local_tempdir("stored_")
  proj <- bare_stored_project(data_dir)
  before <- rna_values(proj)
  cells_by_genes <- write_matrix_dir(t(proj$datasets$d1$matrices$RNA), file.path(data_dir, "RNA_t"))
  proj$datasets$d1$matrices$RNA <- t(cells_by_genes)
  path <- withr::local_tempdir("copy_")

  save_project(proj, path = path)

  expect_identical(rna_values(load_project(path)), before)
})

test_that("copy = TRUE writes a stored matrix that sits inside its own target", {
  path <- withr::local_tempdir("copy_")
  proj <- bare_stored_project(withr::local_tempdir("stored_"))
  before <- rna_values(proj)
  inner <- file.path(path, "datasets", "d1", "matrices", "RNA", "inner")
  proj$datasets$d1$matrices$RNA <- write_matrix_dir(proj$datasets$d1$matrices$RNA, inner)

  save_project(proj, path = path, overwrite = TRUE)

  expect_identical(rna_values(load_project(path)), before)
})

test_that("copy = TRUE writes a stored matrix whose directory holds the save", {
  proj <- bare_stored_project(withr::local_tempdir("stored_"))
  before <- rna_values(proj)
  path <- proj$datasets$d1$matrices$RNA@dir

  save_project(proj, path = path)
  save_project(proj, path = path, overwrite = TRUE)

  expect_identical(rna_values(load_project(path)), before)
})

test_that("copy = TRUE keeps another slot's data stored inside a replaced target", {
  data_dir <- withr::local_tempdir("stored_")
  proj <- bare_stored_project(data_dir)
  rna <- proj$datasets$d1$matrices$RNA
  proj <- add_matrix(proj, rna, dataset_name = "d1", mat_name = "RNA/norm")
  path <- withr::local_tempdir("copy_")
  saved <- save_project(proj, path = path)
  saved$datasets$d1$matrices$RNA <- write_matrix_dir(rna, file.path(data_dir, "RNA_new"))

  save_project(saved, path = path, overwrite = TRUE)

  norm <- load_project(path)$datasets$d1$matrices[["RNA/norm"]]
  expect_identical(as(norm, "dgCMatrix"), rna_values(proj))
})

test_that("copy = TRUE leaves copies of read-only stored files writable", {
  data_dir <- withr::local_tempdir("stored_")
  proj <- bare_stored_project(data_dir)
  src_files <- list.files(proj$datasets$d1$matrices$RNA@dir, full.names = TRUE)
  Sys.chmod(src_files, "0444")
  withr::defer(Sys.chmod(src_files, "0644"))

  saved <- save_project(proj, path = withr::local_tempdir("copy_"))

  copied <- list.files(saved$datasets$d1$matrices$RNA@dir, full.names = TRUE)
  expect_true(all((file.mode(copied) & as.octmode("200")) > 0))
})

test_that("copy = TRUE still computes and stores queued cell subsets", {
  proj <- stored_project(withr::local_tempdir("stored_"))
  path <- withr::local_tempdir("copy_")

  saved <- save_project(proj, path = path)

  kept <- paste0("d1#cell_1_", 2:5)
  expect_identical(colnames(open_matrix_dir(saved$datasets$d1$matrices$RNA@dir)), kept)
  expect_identical(cellNames(open_fragments_dir(saved$datasets$d1$fragments$fragments@dir)), kept)
})

test_that("copy = FALSE copies bare stored data from R's temporary directory file by file", {
  data_dir <- withr::local_tempdir("stored_")
  proj <- bare_stored_project(data_dir)
  before <- list(rna = rna_values(proj), frags = frag_values(proj))
  writeLines("x", file.path(proj$datasets$d1$matrices$RNA@dir, "marker"))
  local_mocked_bindings(.session_temp_dir = function() normalizePath(data_dir))
  path <- withr::local_tempdir("checkpoint_")

  suppressMessages(save_project(proj, path = path, copy = FALSE))

  expect_true(file.exists(file.path(path, "datasets", "d1", "matrices", "RNA", "marker")))
  unlink(data_dir, recursive = TRUE)
  loaded <- suppressMessages(load_project(path))
  expect_identical(rna_values(loaded), before$rna)
  expect_identical(frag_values(loaded), before$frags)
})

test_that("copy = FALSE writes a transposed view of a stored matrix into the checkpoint", {
  data_dir <- withr::local_tempdir("stored_")
  proj <- bare_stored_project(data_dir)
  before <- rna_values(proj)
  cells_by_genes <- write_matrix_dir(t(proj$datasets$d1$matrices$RNA), file.path(data_dir, "RNA_t"))
  proj$datasets$d1$matrices$RNA <- t(cells_by_genes)
  path <- withr::local_tempdir("checkpoint_")

  msgs <- capture_messages(save_project(proj, path = path, copy = FALSE))

  expect_match(msgs, "transposed view", all = FALSE)
  expect_identical(rna_values(suppressMessages(load_project(path))), before)
})
