.recount <- function(mat) unname(matrix_stats(mat, row_stats = "nonzero")$row_stats["nonzero", ])

.tile_totals <- function(x) x$feature_totals$TileMatrix

# Two datasets of one count matrix, as assay "A", sized for IterativeLSI.
.lsi_totals_project <- function(env = parent.frame()) {
  set.seed(7)
  counts <- matrix(rpois(40 * 60, lambda = 2), nrow = 40,
                   dimnames = list(paste0("f", 1:40), paste0("c", 1:60)))
  mat <- as(as(counts, "dgCMatrix"), "IterableMatrix")
  proj <- MarchRProject(dir = withr::local_tempdir(.local_envir = env))
  proj <- add_matrix(proj, mat[, 1:30], mat_name = "A", dataset_name = "d1")
  add_matrix(proj, mat[, 31:60], mat_name = "A", dataset_name = "d2")
}

.lsi_on_a <- function(x, ...) {
  IterativeLSI(
    x, assay_name = "A", n_iterations = 2, n_dimensions = 5, first_selection = "var",
    feature_selection_method = select_features_variance(num_feats = 20L),
    outlier_quantiles = NULL, drop_zero_cells = FALSE,
    cluster_method = function(x, ...) factor(rep(c("A", "B"), length.out = nrow(x))), ...
  )
}

.fitted_means <- function(x) x$dim_reductions$IterativeLSI$fitted_params$feature_means

test_that("stored feature totals round-trip and track their cells and features", {
  set.seed(1)
  mat <- create_small_matrix(nrow = 30, ncol = 8, val_method = "pois")
  entry <- .compute_feature_totals(mat, withr::local_tempdir())

  expect_equal(.read_feature_counts(entry), .recount(mat))
  expect_true(.feature_totals_valid(entry, mat))
  expect_true(.feature_totals_valid(entry, mat[, rev(colnames(mat))]))
  expect_false(.feature_totals_valid(entry, mat[, -1]))
  expect_false(.feature_totals_valid(entry, mat[-1, ]))
})

test_that("IterativeLSI.default uses supplied feature_means", {
  mat <- .lsi_totals_project()[["A", c("d1", "d2")]]
  supplied <- stats::setNames(seq_len(nrow(mat)) / 100, rownames(mat))
  computed <- matrix_stats(binarize(mat), row_stats = "mean")$row_stats["mean", ]
  run <- function(...) {
    IterativeLSI(
      mat, n_iterations = 2, n_dimensions = 5, first_selection = "var",
      feature_selection_method = select_features_variance(num_feats = 20L),
      outlier_quantiles = NULL, drop_zero_cells = FALSE,
      cluster_method = function(x, ...) factor(rep(c("A", "B"), length.out = nrow(x))), ...
    )$dim_reduction$fitted_params$feature_means
  }

  expect_identical(run(feature_means = supplied), unname(supplied))
  expect_identical(run(), unname(computed))
})

test_that("IterativeLSI stores unnamed global feature means that survive save and load", {
  proj <- .lsi_on_a(.lsi_totals_project())
  mat <- proj[["A", c("d1", "d2")]]
  dr <- proj$dim_reductions$IterativeLSI
  expect_null(names(dr$fitted_params$feature_means))
  expect_length(dr$fitted_params$feature_means, length(dr$feature_names))

  path <- withr::local_tempdir("lsi_save_")
  save_project(proj, path = path)
  loaded <- load_project(path)$dim_reductions$IterativeLSI

  expect_identical(loaded$fitted_params$feature_means, dr$fitted_params$feature_means)
  expect_identical(project(loaded, mat), project(dr, mat))
})

test_that("projection without per-iteration means uses global means, named or not", {
  proj <- .lsi_on_a(.lsi_totals_project())
  mat <- proj[["A", c("d1", "d2")]]
  unnamed <- proj$dim_reductions$IterativeLSI
  unnamed$fitted_params$iter_info$feature_means <- NULL
  unnamed$fitted_params$feature_means <- unname(unnamed$fitted_params$feature_means)
  named <- unnamed
  names(named$fitted_params$feature_means) <- named$feature_names

  expect_identical(project(unnamed, mat), project(named, mat))
  expect_equal(project(unnamed, mat), project(proj$dim_reductions$IterativeLSI, mat))
})

test_that("IterativeLSI reads stored totals instead of recounting", {
  proj <- .lsi_on_a(.lsi_totals_project())
  entry <- proj$datasets$d1$feature_totals$A
  fake <- .write_feature_totals(rep(30, nrow(proj$datasets$d1$matrices$A)), entry$cells,
                                entry$features, tempdir())
  proj$datasets$d1$feature_totals$A <- fake

  rerun <- .lsi_on_a(proj, overwrite = TRUE)
  d2_counts <- .read_feature_counts(proj$datasets$d2$feature_totals$A)
  expect_identical(unname(.fitted_means(rerun)), (30 + d2_counts) / 60)
})

test_that("IterativeLSI recounts and replaces stale totals, then reuses them", {
  proj <- .lsi_on_a(.lsi_totals_project())
  proj$datasets$d1$feature_totals$A$cells <- "stale"

  rerun <- .lsi_on_a(proj, overwrite = TRUE)
  d1 <- rerun$datasets$d1
  expect_true(.feature_totals_valid(d1$feature_totals$A, d1$matrices$A))
  expect_identical(
    unname(.fitted_means(rerun)),
    unname(matrix_stats(binarize(proj[["A", c("d1", "d2")]]), row_stats = "mean")$row_stats["mean", ])
  )

  again <- .lsi_on_a(rerun, overwrite = TRUE)
  expect_identical(again[["IterativeLSI", c("d1", "d2")]] %>% as.matrix(),
                   rerun[["IterativeLSI", c("d1", "d2")]] %>% as.matrix())
})

test_that("add_matrix drops the stored totals of the matrix it replaces", {
  proj <- .add_test_tiles(.tile_test_project(), frags_name = "ATAC")
  mat <- proj$datasets$d1$matrices$TileMatrix
  proj$datasets$d1$feature_totals$TileMatrix <- .compute_feature_totals(mat, withr::local_tempdir())
  proj <- add_matrix(proj, mat, mat_name = "TileMatrix", dataset_name = "d1", overwrite = TRUE)

  expect_null(.tile_totals(proj$datasets$d1))
})

test_that("stored totals survive save_project and load_project", {
  proj <- .add_test_tiles(.tile_test_project(), frags_name = "ATAC")
  copy_dir <- withr::local_tempdir()
  save_project(proj, path = copy_dir)
  ds <- load_project(copy_dir)$datasets$d1

  expect_true(.feature_totals_valid(.tile_totals(ds), ds$matrices$TileMatrix))
  expect_equal(.read_feature_counts(.tile_totals(ds)), .recount(ds$matrices$TileMatrix))
})

test_that("subset_cells keeps stored totals current and leaves the original valid", {
  proj <- .add_test_tiles(.tile_test_project(), frags_name = "ATAC")
  cells <- colnames(proj$datasets$d1$matrices$TileMatrix)

  for (keep in list(cells[1:4], cells[2])) {
    sub <- subset_cells(proj, cell_subset = keep, by_dataset = FALSE)
    ds <- sub$datasets$d1
    expect_true(.feature_totals_valid(.tile_totals(ds), ds$matrices$TileMatrix))
    expect_equal(.read_feature_counts(.tile_totals(ds)), .recount(ds$matrices$TileMatrix))
  }
  orig <- proj$datasets$d1
  expect_true(.feature_totals_valid(.tile_totals(orig), orig$matrices$TileMatrix))
  expect_equal(.read_feature_counts(.tile_totals(orig)), .recount(orig$matrices$TileMatrix))
})

test_that("filter_doublets keeps stored totals current", {
  ds <- .add_test_tiles(.tile_test_project(), frags_name = "ATAC")$datasets$d1
  cells <- colnames(ds$matrices$TileMatrix)
  ds$doublet_data <- list(scores = data.frame(
    doublet_score = c(5, 5, 0, 0, 0), doublet_enrichment = c(5, 5, 0, 0, 0), row.names = cells
  ))

  out <- filter_doublets(ds, filter_ratio = 1e5)
  expect_equal(ncol(out$matrices$TileMatrix), 3L)
  expect_true(.feature_totals_valid(.tile_totals(out), out$matrices$TileMatrix))
  expect_equal(.read_feature_counts(.tile_totals(out)), .recount(out$matrices$TileMatrix))
})

test_that("add_doublet_scores reads valid stored totals and matches recounting", {
  set.seed(42)
  mat <- create_small_matrix(nrow = 60, ncol = 40, val_method = "pois")
  run <- function(ds) {
    suppressWarnings(add_doublet_scores(
      ds, assay_name = "TileMatrix", n_doublets = 20L, n_trials = 1L, n_dimensions = 5L,
      lsi_params = list(
        cluster_method = function(x, ...) factor(rep(c("A", "B"), length.out = nrow(x))),
        feature_selection_method = select_features_variance(num_feats = 20L)
      ),
      umap_params = list(n_neighbors = 10), force = TRUE
    ))$doublet_data$scores
  }
  ds <- add_matrix(MarchRDataset(), mat, mat_name = "TileMatrix")
  without <- run(ds)
  ds$feature_totals$TileMatrix <- .compute_feature_totals(mat, tempdir())
  expect_equal(run(ds), without)

  received <- NULL
  local_mocked_bindings(project_doublets = function(mat, sim_doublets, ..., lsi_params = list()) {
    received <<- lsi_params$feature_means
    stop("captured")
  })
  expect_error(run(ds), "captured")
  expect_identical(received, stats::setNames(.recount(mat) / ncol(mat), rownames(mat)))
})
