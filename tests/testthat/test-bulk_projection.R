test_that(".feature_keys_to_granges converts 0-based half-open keys to 1-based GRanges", {
  skip_if_not_installed("GenomicRanges")
  skip_if_not_installed("IRanges")

  gr <- .feature_keys_to_granges(c("chr1:0-500", "chr1:500-1000", "chr2:1000-1500"))

  expect_s4_class(gr, "GRanges")
  expect_equal(length(gr), 3)
  expect_equal(as.character(GenomicRanges::seqnames(gr)), c("chr1", "chr1", "chr2"))
  # 0-based half-open [0, 500) is 1-based inclusive 1..500
  expect_equal(GenomicRanges::start(gr), c(1L, 501L, 1001L))
  expect_equal(GenomicRanges::end(gr), c(500L, 1000L, 1500L))
  # widths must be preserved exactly, with no off-by-one
  expect_equal(GenomicRanges::width(gr), c(500L, 500L, 500L))
})

test_that(".feature_keys_to_granges handles contig names containing hyphens and underscores", {
  skip_if_not_installed("GenomicRanges")

  gr <- .feature_keys_to_granges(c("chrUn_KI270742v1:0-500", "HLA-DRB1:100-200"))

  expect_equal(as.character(GenomicRanges::seqnames(gr)),
               c("chrUn_KI270742v1", "HLA-DRB1"))
  expect_equal(GenomicRanges::start(gr), c(1L, 101L))
})

test_that(".feature_keys_to_granges errors informatively on unparseable names", {
  skip_if_not_installed("GenomicRanges")

  expect_error(
    .feature_keys_to_granges(c("chr1:0-500", "GeneA", "GeneB")),
    "Cannot parse"
  )
})

# Build a small RangedSummarizedExperiment of bulk ATAC counts.
make_test_bulk_se <- function(starts, widths, counts, sample_names = NULL,
                              chr = "chr1", assay_name = "counts") {
  if (is.null(sample_names)) sample_names <- paste0("bulk", seq_len(ncol(counts)))
  colnames(counts) <- sample_names
  SummarizedExperiment::SummarizedExperiment(
    assays = S4Vectors::SimpleList(stats::setNames(list(counts), assay_name)),
    rowRanges = GenomicRanges::GRanges(
      chr, IRanges::IRanges(start = starts, width = widths)
    )
  )
}

test_that(".match_bulk_features maps bulk peaks into reduction feature order", {
  skip_if_not_installed("SummarizedExperiment")
  skip_if_not_installed("GenomicRanges")

  # Reduction features: 4 tiles of 500 bp, 0-based -> 1..500, 501..1000, ...
  fgr <- .feature_keys_to_granges(
    c("chr1:0-500", "chr1:500-1000", "chr1:1000-1500", "chr1:1500-2000")
  )
  # Bulk peaks hitting tiles 1 and 3 only; tiles 2 and 4 stay zero.
  se <- make_test_bulk_se(
    starts = c(100L, 1100L), widths = c(50L, 50L),
    counts = matrix(c(7, 3, 11, 5), nrow = 2)
  )

  res <- .match_bulk_features(se, fgr, assay_name = "counts", force = TRUE, verbose = FALSE)

  expect_s4_class(res$counts, "dgCMatrix")
  expect_equal(dim(res$counts), c(4L, 2L))
  expect_equal(colnames(res$counts), c("bulk1", "bulk2"))
  expect_equal(as.vector(as.matrix(res$counts)), c(7, 0, 3, 0, 11, 0, 5, 0))
  expect_equal(res$overlap_ratio, 0.5)
})

test_that(".match_bulk_features keeps the highest-signal peak per reduction feature", {
  skip_if_not_installed("SummarizedExperiment")

  fgr <- .feature_keys_to_granges("chr1:0-500")
  # Two bulk peaks both inside tile 1; the second has far more signal.
  se <- make_test_bulk_se(
    starts = c(100L, 200L), widths = c(50L, 50L),
    counts = matrix(c(2, 900), nrow = 2)
  )

  res <- .match_bulk_features(se, fgr, assay_name = "counts", force = TRUE, verbose = FALSE)

  expect_equal(as.vector(as.matrix(res$counts)), 900)
})

test_that(".match_bulk_features errors when nothing overlaps", {
  skip_if_not_installed("SummarizedExperiment")

  fgr <- .feature_keys_to_granges("chr1:0-500")
  se <- make_test_bulk_se(starts = 900000L, widths = 50L, counts = matrix(5, nrow = 1))

  expect_error(
    .match_bulk_features(se, fgr, assay_name = "counts", force = TRUE, verbose = FALSE),
    "No overlap"
  )
})

test_that(".match_bulk_features gates low overlap behind force", {
  skip_if_not_installed("SummarizedExperiment")

  # 10 reduction features, only 1 covered -> 10% overlap, below the 25% floor.
  fgr <- .feature_keys_to_granges(
    paste0("chr1:", seq(0L, by = 500L, length.out = 10), "-",
           seq(500L, by = 500L, length.out = 10))
  )
  se <- make_test_bulk_se(starts = 100L, widths = 50L, counts = matrix(5, nrow = 1))

  expect_error(
    .match_bulk_features(se, fgr, assay_name = "counts", force = FALSE, verbose = FALSE),
    "force = TRUE"
  )
  expect_warning(
    .match_bulk_features(se, fgr, assay_name = "counts", force = TRUE, verbose = FALSE),
    "25%"
  )
})

test_that(".match_bulk_features rejects a non-ranged SummarizedExperiment", {
  skip_if_not_installed("SummarizedExperiment")

  fgr <- .feature_keys_to_granges("chr1:0-500")
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = S4Vectors::SimpleList(counts = matrix(1, 1, 1))
  )

  expect_error(
    .match_bulk_features(se, fgr, assay_name = "counts", force = TRUE, verbose = FALSE),
    "rowRanges"
  )
})

test_that(".simulate_bulk_pseudocells produces the requested cell count and depth gradient", {
  # 10 features; all signal concentrated on features 2 and 7.
  counts <- c(0, 60, 0, 0, 0, 0, 40, 0, 0, 0)

  sim <- .simulate_bulk_pseudocells(counts, n_features = 10L, depth_n = 100L,
                                    n = 250L, seed = 1L)

  expect_s4_class(sim, "dgCMatrix")
  expect_equal(nrow(sim), 10L)
  expect_equal(ncol(sim), 250L)          # 5 ratios x ceiling(250/5) = 250
  # Only the two features carrying bulk signal may be non-zero.
  expect_equal(which(Matrix::rowSums(sim) > 0), c(2L, 7L))

  # The 5 sub-batches must span the depth ratios c(2, 1.5, 1, 0.5, 0.25).
  depths <- Matrix::colSums(sim)
  batch <- rep(1:5, each = 50)
  batch_depth <- tapply(depths, batch, mean)
  expect_equal(as.numeric(batch_depth), c(200, 150, 100, 50, 25), tolerance = 0.02)
})

test_that(".simulate_bulk_pseudocells samples features in proportion to bulk counts", {
  # Feature 1 should be drawn ~9x as often as feature 2.
  counts <- c(90, 10)

  sim <- .simulate_bulk_pseudocells(counts, n_features = 2L, depth_n = 2000L,
                                    n = 250L, seed = 1L)

  props <- Matrix::rowSums(sim) / sum(Matrix::rowSums(sim))
  expect_equal(as.numeric(props), c(0.9, 0.1), tolerance = 0.01)
})

test_that(".simulate_bulk_pseudocells is reproducible for a fixed seed", {
  counts <- c(5, 1, 20, 74)
  a <- .simulate_bulk_pseudocells(counts, 4L, depth_n = 50L, n = 25L, seed = 42L)
  b <- .simulate_bulk_pseudocells(counts, 4L, depth_n = 50L, n = 25L, seed = 42L)
  expect_identical(as.matrix(a), as.matrix(b))
})

test_that(".simulate_bulk_pseudocells handles non-integer bulk counts without truncating", {
  # An expansion-based sampler would floor 0.4 to 0 and drop feature 2 entirely.
  counts <- c(0.6, 0.4)
  sim <- .simulate_bulk_pseudocells(counts, 2L, depth_n = 2000L, n = 250L, seed = 1L)
  props <- Matrix::rowSums(sim) / sum(Matrix::rowSums(sim))
  expect_equal(as.numeric(props), c(0.6, 0.4), tolerance = 0.01)
})

test_that(".simulate_bulk_pseudocells errors on an all-zero bulk sample", {
  expect_error(
    .simulate_bulk_pseudocells(c(0, 0, 0), 3L, depth_n = 10L, n = 25L, seed = 1L),
    "no non-zero"
  )
})

test_that(".reduction_depth uses the final iteration's feature set", {
  # feature_means named over the full feature space; only 2 features used by LSI.
  dr <- structure(
    list(fitted_params = list(
      feature_means = c(f1 = 10, f2 = 20, f3 = 1000),
      iterations = 1L,
      iter_info = tibble::tibble(feature_names = list(c("f1", "f2")))
    )),
    class = c("IterativeLSI", "DimReduction")
  )
  # 10 + 20 = 30; f3 must be excluded.
  expect_equal(.reduction_depth(dr, iteration = 1L), 30)
})

test_that(".reduction_depth names unnamed global means by feature_names position", {
  dr <- structure(
    list(
      feature_names = c("f1", "f2", "f3"),
      fitted_params = list(
        feature_means = c(10, 20, 1000),
        iterations = 1L,
        iter_info = tibble::tibble(feature_names = list(c("f1", "f2")))
      )
    ),
    class = c("IterativeLSI", "DimReduction")
  )
  expect_equal(.reduction_depth(dr, iteration = 1L), 30)
})

test_that(".reduction_depth prefers exact per-iteration feature means", {
  dr <- structure(
    list(
      feature_names = c("f1", "f2", "f3"),
      fitted_params = list(
        feature_means = c(f1 = 100, f2 = 200, f3 = 300),
        iterations = 1L,
        iter_info = tibble::tibble(
          feature_names = list(c("f1", "f2")),
          feature_means = list(c(f1 = 2.2, f2 = 3.2))
        )
      )
    ),
    class = c("IterativeLSI", "DimReduction")
  )
  expect_equal(.reduction_depth(dr, iteration = 1L), 5)
})

test_that(".reduction_depth falls back to all features when there is no iter_info", {
  dr <- structure(
    list(fitted_params = list(feature_means = c(f1 = 2.4, f2 = 3.4))),
    class = c("LSI", "DimReduction")
  )
  expect_equal(.reduction_depth(dr, iteration = 1L), 6)  # round(5.8)
})

# Synthetic scATAC matrix with 3 populations, each owning a distinct tile block.
# Returns the matrix plus the tile keys so a matching bulk SE can be built.
make_test_atac_matrix <- function(n_feat = 600L, n_cell = 300L, seed = 1L) {
  set.seed(seed)
  keys <- paste0("chr1:", seq(0L, by = 500L, length.out = n_feat), "-",
                 seq(500L, by = 500L, length.out = n_feat))
  block <- n_feat %/% 3L
  pop <- sample(3, n_cell, replace = TRUE)
  lambda <- matrix(0.2, n_feat, 3)
  for (k in 1:3) lambda[((k - 1) * block + 1):(k * block), k] <- 3
  counts <- matrix(stats::rpois(n_feat * n_cell, lambda[, pop]), n_feat, n_cell)
  mat <- as(as(counts, "dgCMatrix"), "IterableMatrix")
  rownames(mat) <- keys
  colnames(mat) <- paste0("cell", seq_len(n_cell))
  list(mat = mat, keys = keys, block = block)
}

test_that("project_bulk_atac returns reduced dims when embedding_name is NULL", {
  skip_if_not_installed("RcppAnnoy")
  skip_if_not_installed("SummarizedExperiment")
  skip_if_not_installed("GenomicRanges")

  atac <- make_test_atac_matrix()
  lsi <- IterativeLSI(
    atac$mat, n_iterations = 2, n_dimensions = 10L, first_selection = "var",
    feature_selection_method = select_features_variance(num_feats = 300L),
    binarize = FALSE, outlier_quantiles = NULL,
    cluster_method = cluster_cells_graph(knn_method = knn_annoy), verbose = FALSE
  )

  set.seed(2)
  n_pk <- 400L
  bulk <- matrix(stats::rpois(n_pk * 2L, 20), n_pk, 2)
  bulk[1:120, 1] <- bulk[1:120, 1] + stats::rpois(120, 400)      # population 1 peaks
  bulk[250:380, 2] <- bulk[250:380, 2] + stats::rpois(131, 400)  # population 3 peaks
  se <- make_test_bulk_se(
    starts = seq(200L, by = 700L, length.out = n_pk),
    widths = rep(400L, n_pk), counts = bulk
  )

  res <- project_bulk_atac(
    lsi$dim_reduction, se, embedding_name = NULL, n = 50L, threads = 1L, verbose = FALSE
  )

  expect_named(res, c("simulated_reduced_dims", "overlap_ratio", "depth_n"))
  expect_equal(nrow(res$simulated_reduced_dims), 100L)  # 2 samples x 50
  expect_equal(ncol(res$simulated_reduced_dims), ncol(lsi$cell_embeddings))
  expect_false(anyNA(res$simulated_reduced_dims))
  expect_true(all(grepl("^bulk[12]#", rownames(res$simulated_reduced_dims))))
  expect_gt(res$overlap_ratio, 0.5)
  expect_gt(res$depth_n, 0)
})

test_that("project_bulk_atac projects single-threaded regardless of set_threads()", {
  skip_if_not_installed("RcppAnnoy")
  skip_if_not_installed("SummarizedExperiment")
  skip_if_not_installed("GenomicRanges")

  atac <- make_test_atac_matrix()
  lsi <- IterativeLSI(
    atac$mat, n_iterations = 2, n_dimensions = 10L, first_selection = "var",
    feature_selection_method = select_features_variance(num_feats = 300L),
    binarize = FALSE, outlier_quantiles = NULL,
    cluster_method = cluster_cells_graph(knn_method = knn_annoy), verbose = FALSE
  )
  n_pk <- 400L
  se <- make_test_bulk_se(
    starts = seq(200L, by = 700L, length.out = n_pk),
    widths = rep(400L, n_pk), counts = matrix(stats::rpois(n_pk * 2L, 20), n_pk, 2)
  )

  withr::local_options(MarchR.threads = 2L)
  expect_no_warning(
    project_bulk_atac(lsi$dim_reduction, se, embedding_name = NULL, n = 20L, verbose = FALSE)
  )
  expect_warning(
    project_bulk_atac(lsi$dim_reduction, se, embedding_name = NULL, n = 20L, threads = 2L,
                      verbose = FALSE),
    "does not benefit"
  )
})

test_that("project_bulk_atac separates bulk samples of differing composition", {
  skip_if_not_installed("RcppAnnoy")
  skip_if_not_installed("SummarizedExperiment")

  atac <- make_test_atac_matrix()
  lsi <- IterativeLSI(
    atac$mat, n_iterations = 2, n_dimensions = 10L, first_selection = "var",
    feature_selection_method = select_features_variance(num_feats = 300L),
    binarize = FALSE, outlier_quantiles = NULL,
    cluster_method = cluster_cells_graph(knn_method = knn_annoy), verbose = FALSE
  )

  # bulk1 and bulk3 share hot peaks; bulk2 is hot elsewhere.
  set.seed(3)
  n_pk <- 400L
  bulk <- matrix(stats::rpois(n_pk * 3L, 20), n_pk, 3)
  for (s in c(1L, 3L)) bulk[1:120, s] <- bulk[1:120, s] + stats::rpois(120, 400)
  bulk[250:380, 2] <- bulk[250:380, 2] + stats::rpois(131, 400)
  se <- make_test_bulk_se(
    starts = seq(200L, by = 700L, length.out = n_pk),
    widths = rep(400L, n_pk), counts = bulk
  )

  res <- project_bulk_atac(
    lsi$dim_reduction, se, embedding_name = NULL, n = 50L, threads = 1L, verbose = FALSE
  )

  rd <- res$simulated_reduced_dims
  centroids <- t(vapply(
    split(seq_len(nrow(rd)), sub("#.*", "", rownames(rd))),
    function(ix) colMeans(rd[ix, , drop = FALSE]),
    numeric(ncol(rd))
  ))
  d <- as.matrix(stats::dist(centroids))
  # Samples built from the same peaks must be far closer to each other
  # than either is to the differently-composed sample.
  expect_lt(d["bulk1", "bulk3"], d["bulk1", "bulk2"])
  expect_lt(d["bulk1", "bulk3"], d["bulk3", "bulk2"])
})

test_that(".pinned_umap_model reproduces the stored coordinates exactly", {
  skip_if_not_installed("uwot")

  set.seed(1)
  reduced <- matrix(stats::rnorm(200 * 8), 200, 8)
  rownames(reduced) <- paste0("cell", seq_len(200))
  set.seed(1)
  stored <- uwot::umap(reduced, n_neighbors = 15, min_dist = 0.4,
                       metric = "cosine", n_threads = 1, verbose = FALSE)

  model <- .pinned_umap_model(reduced, stored, umap_params = list(n_neighbors = 15),
                              threads = 1L, verbose = FALSE)

  # Bit-identical: the pinned model must not move a single cell.
  expect_equal(max(abs(model$embedding - stored)), 0)
  # And it must be usable for transforming new points.
  new_pts <- matrix(stats::rnorm(10 * 8), 10, 8)
  transformed <- uwot::umap_transform(new_pts, model, n_threads = 1, verbose = FALSE)
  expect_equal(dim(transformed), c(10L, 2L))
})

test_that(".pinned_umap_model ignores umap_params that would break the pinning", {
  skip_if_not_installed("uwot")

  set.seed(1)
  reduced <- matrix(stats::rnorm(200 * 8), 200, 8)
  set.seed(1)
  stored <- uwot::umap(reduced, n_neighbors = 15, n_threads = 1, verbose = FALSE)

  # A user passing n_epochs would otherwise un-pin the model and move every cell.
  model <- .pinned_umap_model(
    reduced, stored,
    umap_params = list(n_neighbors = 15, n_epochs = 200, ret_model = FALSE),
    threads = 1L, verbose = FALSE
  )

  expect_equal(max(abs(model$embedding - stored)), 0)
  expect_false(is.null(model$nn_index))
})

test_that("project_bulk_atac.MarchRProject overlays bulk on the stored UMAP", {
  skip_if_not_installed("RcppAnnoy")
  skip_if_not_installed("uwot")
  skip_if_not_installed("SummarizedExperiment")

  atac <- make_test_atac_matrix(n_cell = 200L)
  proj <- add_matrix(MarchRProject(), atac$mat, mat_name = "TileMatrix", dataset_name = "d1")

  proj <- IterativeLSI(
    proj, assay_name = "TileMatrix", n_iterations = 2, n_dimensions = 10L,
    first_selection = "var",
    feature_selection_method = select_features_variance(num_feats = 300L),
    binarize = FALSE, outlier_quantiles = NULL,
    cluster_method = cluster_cells_graph(knn_method = knn_annoy), verbose = FALSE
  )
  proj <- add_umap(proj, embedding_name = "IterativeLSI", n_neighbors = 15L, verbose = FALSE)

  stored <- get_cell_metadata(proj)[, c("UMAP_1", "UMAP_2")]

  set.seed(4)
  n_pk <- 400L
  bulk <- matrix(stats::rpois(n_pk * 2L, 20), n_pk, 2)
  bulk[1:120, 1] <- bulk[1:120, 1] + stats::rpois(120, 400)
  bulk[250:380, 2] <- bulk[250:380, 2] + stats::rpois(131, 400)
  se <- make_test_bulk_se(
    starts = seq(200L, by = 700L, length.out = n_pk),
    widths = rep(400L, n_pk), counts = bulk
  )

  res <- project_bulk_atac(
    proj, se, dim_reduction_name = "IterativeLSI", embedding_name = "UMAP",
    n = 50L, umap_params = list(n_neighbors = 15L), threads = 1L, verbose = FALSE
  )

  expect_named(res, c("simulated_umap", "cell_umap", "simulated_reduced_dims",
                      "projection_corr", "overlap_ratio", "depth_n"))
  expect_equal(nrow(res$simulated_umap), 100L)
  expect_equal(colnames(res$simulated_umap), c("sample", "cell", "UMAP_1", "UMAP_2"))
  expect_setequal(unique(res$simulated_umap$sample), c("bulk1", "bulk2"))

  # The single-cell coordinates returned must be the ones already in the project,
  # not a refit. This is the whole point of pinning the model.
  expect_equal(res$cell_umap$UMAP_1, stored$UMAP_1)
  expect_equal(res$cell_umap$UMAP_2, stored$UMAP_2)

  expect_true(all(res$projection_corr > 0.8))
})

test_that("project_bulk_atac.MarchRProject projection matches across thread counts", {
  skip_if_not_installed("RcppAnnoy")
  skip_if_not_installed("uwot")
  skip_if_not_installed("SummarizedExperiment")

  atac <- make_test_atac_matrix(n_cell = 200L)
  proj <- add_matrix(MarchRProject(), atac$mat, mat_name = "TileMatrix", dataset_name = "d1")
  proj <- IterativeLSI(
    proj, assay_name = "TileMatrix", n_iterations = 2, n_dimensions = 10L,
    first_selection = "var",
    feature_selection_method = select_features_variance(num_feats = 300L),
    binarize = FALSE, outlier_quantiles = NULL,
    cluster_method = cluster_cells_graph(knn_method = knn_annoy), verbose = FALSE
  )
  proj <- add_umap(proj, embedding_name = "IterativeLSI", n_neighbors = 15L, verbose = FALSE)
  proj <- add_umap(proj, embedding_name = "IterativeLSI", output_assay_name = "UMAP_nb",
                   n_neighbors = 15L, batch = FALSE, verbose = FALSE)
  # A project saved by 0.2.0 holds a plain uwot::umap() model (Annoy, no seed, not batch).
  # Add a valid record, then swap in such a model fit on the same reduced dims.
  proj <- add_umap(proj, embedding_name = "IterativeLSI", output_assay_name = "UMAP_legacy",
                   n_neighbors = 15L, verbose = FALSE)
  rec <- proj$embeddings$UMAP_legacy
  rd <- .project_embedding_matrix(proj, "IterativeLSI", rec$dataset_names,
                                  feature_names = rec$feature_names)
  set.seed(1)
  legacy <- uwot::umap(rd, n_neighbors = 15L, metric = "cosine", n_threads = 1, ret_model = TRUE)
  unlink(rec$model_path)  # save_uwot() will not overwrite
  uwot::save_uwot(legacy, rec$model_path, unload = TRUE)

  set.seed(4)
  n_pk <- 400L
  bulk <- matrix(stats::rpois(n_pk * 2L, 20), n_pk, 2)
  bulk[1:120, 1] <- bulk[1:120, 1] + stats::rpois(120, 400)
  bulk[250:380, 2] <- bulk[250:380, 2] + stats::rpois(131, 400)
  se <- make_test_bulk_se(
    starts = seq(200L, by = 700L, length.out = n_pk),
    widths = rep(400L, n_pk), counts = bulk
  )
  run <- function(threads, emb) {
    # The legacy model is a separate fit from the stored coordinates, so only its check warns.
    quiet <- if (emb == "UMAP_legacy") suppressWarnings else identity
    quiet(project_bulk_atac(
      proj, se, dim_reduction_name = "IterativeLSI", embedding_name = emb,
      n = 50L, threads = threads, verbose = FALSE
    ))$simulated_umap
  }
  for (emb in c("UMAP", "UMAP_nb", "UMAP_legacy")) {
    expect_identical(run(2L, emb), run(1L, emb), info = emb)
  }
  # Stored batch models must reload with their flag, or .umap_sgd_threads() falls back to 0.
  m <- uwot::load_uwot(proj$embeddings$UMAP$model_path)
  expect_true(isTRUE(m$batch))
  uwot::unload_uwot(m)
})

test_that("project_bulk_atac.MarchRProject warns when the projection check is poor", {
  skip_if_not_installed("RcppAnnoy")
  skip_if_not_installed("uwot")
  skip_if_not_installed("SummarizedExperiment")

  atac <- make_test_atac_matrix(n_cell = 200L)
  proj <- add_matrix(MarchRProject(), atac$mat, mat_name = "TileMatrix", dataset_name = "d1")
  proj <- IterativeLSI(
    proj, assay_name = "TileMatrix", n_iterations = 2, n_dimensions = 10L,
    first_selection = "var",
    feature_selection_method = select_features_variance(num_feats = 300L),
    binarize = FALSE, outlier_quantiles = NULL,
    cluster_method = cluster_cells_graph(knn_method = knn_annoy), verbose = FALSE
  )
  proj <- add_umap(proj, embedding_name = "IterativeLSI", n_neighbors = 15L, verbose = FALSE)

  # Overwrite the stored UMAP with noise so the reprojection check must fail.
  set.seed(5)
  cell_ids <- rownames(get_cell_metadata(proj))
  for (col in c("UMAP_1", "UMAP_2")) {
    noise <- stats::setNames(stats::rnorm(length(cell_ids)), cell_ids)
    proj <- add_cell_metadata_col(proj, values = noise, col_name = col, overwrite = TRUE)
  }

  set.seed(6)
  n_pk <- 400L
  bulk <- matrix(stats::rpois(n_pk, 20), n_pk, 1)
  bulk[1:120, 1] <- bulk[1:120, 1] + stats::rpois(120, 400)
  se <- make_test_bulk_se(
    starts = seq(200L, by = 700L, length.out = n_pk),
    widths = rep(400L, n_pk), counts = bulk
  )

  expect_warning(
    project_bulk_atac(
      proj, se, dim_reduction_name = "IterativeLSI", embedding_name = "UMAP",
      n = 50L, umap_params = list(n_neighbors = 15L), threads = 1L, verbose = FALSE
    ),
    "correlation"
  )
})

test_that(".reduction_selected_features returns the iteration's feature subset", {
  dr <- structure(
    list(
      feature_names = c("f1", "f2", "f3"),
      fitted_params = list(iter_info = tibble::tibble(feature_names = list(c("f1", "f3"))))
    ),
    class = c("IterativeLSI", "DimReduction")
  )
  expect_equal(.reduction_selected_features(dr, 1L), c("f1", "f3"))

  # Positions instead of names must resolve against the full feature space.
  dr_idx <- structure(
    list(
      feature_names = c("f1", "f2", "f3"),
      fitted_params = list(iter_info = tibble::tibble(feature_names = list(c(1L, 3L))))
    ),
    class = c("IterativeLSI", "DimReduction")
  )
  expect_equal(.reduction_selected_features(dr_idx, 1L), c("f1", "f3"))

  # A plain LSI has no iter_info and uses every feature.
  dr_lsi <- structure(
    list(feature_names = c("f1", "f2"), fitted_params = list()),
    class = c("LSI", "DimReduction")
  )
  expect_equal(.reduction_selected_features(dr_lsi, 1L), c("f1", "f2"))
})

test_that("overlap_ratio is measured against the reduction's selected features", {
  skip_if_not_installed("SummarizedExperiment")
  skip_if_not_installed("RcppAnnoy")

  atac <- make_test_atac_matrix(n_feat = 600L, n_cell = 200L)
  lsi <- IterativeLSI(
    atac$mat, n_iterations = 2, n_dimensions = 10L, first_selection = "var",
    feature_selection_method = select_features_variance(num_feats = 300L),
    binarize = FALSE, outlier_quantiles = NULL,
    cluster_method = cluster_cells_graph(knn_method = knn_annoy), verbose = FALSE
  )
  n_selected <- length(.reduction_selected_features(lsi$dim_reduction, 2L))
  expect_lt(n_selected, length(lsi$dim_reduction$feature_names))

  # Bulk peaks tiled densely over the whole feature space, so essentially every
  # SELECTED feature is covered even though they are a minority of all features.
  set.seed(11)
  se <- make_test_bulk_se(
    starts = seq(1L, by = 500L, length.out = 600L), widths = rep(500L, 600L),
    counts = matrix(stats::rpois(600L, 30), 600L, 1L)
  )
  res <- project_bulk_atac(
    lsi$dim_reduction, se, embedding_name = NULL, n = 25L, threads = 1L, verbose = FALSE
  )
  # Against all 600 features this would be capped far lower; against the
  # selected subset it must be near-complete.
  expect_gt(res$overlap_ratio, 0.9)
})

test_that("project.IterativeLSI binarizes when the reduction was fit binarized", {
  skip_if_not_installed("RcppAnnoy")

  atac <- make_test_atac_matrix(n_feat = 400L, n_cell = 150L)
  lsi <- IterativeLSI(
    atac$mat, n_iterations = 2, n_dimensions = 10L, first_selection = "var",
    feature_selection_method = select_features_variance(num_feats = 200L),
    binarize = TRUE, outlier_quantiles = NULL,
    cluster_method = cluster_cells_graph(knn_method = knn_annoy), verbose = FALSE
  )
  # The flag must be recorded so projection can reproduce the fit-time transform.
  expect_true(isTRUE(lsi$dim_reduction$fitted_params$binarize))

  # Projecting counts and pre-binarized counts must now agree, because the
  # projection binarizes internally either way.
  from_counts <- project(lsi$dim_reduction, atac$mat, threads = 1L)
  from_binary <- project(lsi$dim_reduction, binarize(atac$mat), threads = 1L)
  expect_equal(as.matrix(from_counts), as.matrix(from_binary), tolerance = 1e-8)
})

test_that("IterativeLSI stores post-outlier feature rows and means in exact order", {
  skip_if_not_installed("RcppHNSW")

  set.seed(17)
  counts <- matrix(stats::rbinom(400L * 150L, 1L, 0.18), 400L, 150L)
  # These selected rows have signal only in the high-depth outlier cell and
  # therefore must disappear from the SVD's post-outlier feature space.
  counts[1:30, ] <- 0
  counts[1:30, 150] <- 1
  counts[, 1] <- 0
  counts[100, 1] <- 1
  counts[, 150] <- 1
  rownames(counts) <- paste0("f", seq_len(nrow(counts)))
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  mat <- as(as(counts, "dgCMatrix"), "IterableMatrix")

  first_200 <- function(x, ...) {
    tibble::tibble(
      feature = rownames(x),
      score = rev(seq_len(nrow(x))),
      highly_variable = seq_len(nrow(x)) <= 200L
    )
  }
  fit <- IterativeLSI(
    mat,
    n_iterations = 1L,
    first_selection = "var",
    feature_selection_method = first_200,
    n_dimensions = 10L,
    binarize = TRUE,
    outlier_quantiles = c(0.02, 0.98),
    threads = 1L,
    verbose = FALSE
  )

  info <- fit$dim_reduction$fitted_params$iter_info[1, ]
  fitted_features <- info$feature_names[[1]]
  fitted_means <- info$feature_means[[1]]
  fitted_loadings <- info$feature_loadings[[1]]
  expect_equal(length(fitted_features), nrow(fitted_loadings))
  expect_equal(length(fitted_features), length(fitted_means))
  expect_identical(names(fitted_means), fitted_features)
  expect_identical(rownames(fitted_loadings), fitted_features)
  expect_false(any(paste0("f", 1:30) %in% fitted_features))

  # Input row order is deliberately reversed; projection must restore fitted
  # order by feature name rather than using set membership/input order.
  projected <- project(
    fit$dim_reduction, mat[rev(seq_len(nrow(mat))), ], threads = 1L
  )
  expect_equal(nrow(projected), ncol(mat))
  expect_equal(ncol(projected), ncol(fit$cell_embeddings))
  expect_false(anyNA(projected))
})

test_that("project.IterativeLSI leaves counts alone when fit without binarize", {
  skip_if_not_installed("RcppAnnoy")

  atac <- make_test_atac_matrix(n_feat = 400L, n_cell = 150L)
  lsi <- IterativeLSI(
    atac$mat, n_iterations = 2, n_dimensions = 10L, first_selection = "var",
    feature_selection_method = select_features_variance(num_feats = 200L),
    binarize = FALSE, outlier_quantiles = NULL,
    cluster_method = cluster_cells_graph(knn_method = knn_annoy), verbose = FALSE
  )
  expect_false(isTRUE(lsi$dim_reduction$fitted_params$binarize))

  # Counts carry duplicate insertions, so a binarized input must differ.
  from_counts <- project(lsi$dim_reduction, atac$mat, threads = 1L)
  from_binary <- project(lsi$dim_reduction, binarize(atac$mat), threads = 1L)
  expect_false(isTRUE(all.equal(as.matrix(from_counts), as.matrix(from_binary))))
})

########################################################################
# Verbose logging tests
########################################################################

make_test_bulk_inputs <- function() {
  atac <- make_test_atac_matrix(n_cell = 200L)
  proj <- add_matrix(MarchRProject(), atac$mat, mat_name = "TileMatrix", dataset_name = "d1")
  proj <- IterativeLSI(
    proj, assay_name = "TileMatrix", n_iterations = 2, n_dimensions = 10L,
    first_selection = "var",
    feature_selection_method = select_features_variance(num_feats = 300L),
    binarize = FALSE, outlier_quantiles = NULL,
    cluster_method = cluster_cells_graph(knn_method = knn_annoy), verbose = FALSE
  )
  set.seed(4)
  n_pk <- 400L
  bulk <- matrix(stats::rpois(n_pk * 2L, 20), n_pk, 2)
  bulk[1:120, 1] <- bulk[1:120, 1] + stats::rpois(120, 400)
  bulk[250:380, 2] <- bulk[250:380, 2] + stats::rpois(131, 400)
  se <- make_test_bulk_se(
    starts = seq(200L, by = 700L, length.out = n_pk),
    widths = rep(400L, n_pk), counts = bulk
  )
  list(atac = atac, proj = proj, se = se)
}

expected_matched_line <- function(res, n_feat) {
  sprintf(
    "Matched %s of %s reduction features to bulk peaks (%.1f%%)",
    .log_count(round(res$overlap_ratio * n_feat)), .log_count(n_feat), 100 * res$overlap_ratio
  )
}

test_that("project_bulk_atac.DimReduction reports one block with its steps", {
  skip_if_not_installed("RcppAnnoy")
  skip_if_not_installed("SummarizedExperiment")
  withr::local_options(rlib_message_verbosity = "verbose")
  inputs <- make_test_bulk_inputs()
  dr <- get_dim_reduction(inputs$proj, "IterativeLSI")
  n_feat <- length(.reduction_selected_features(dr, 2L))

  res <- NULL
  lines <- .strip_log(capture_messages(
    res <- project_bulk_atac(dr, inputs$se, n = 50L, threads = 1L, verbose = TRUE)
  ))
  expect_identical(lines, c(
    sprintf(
      "Bulk projection: 2 samples into IterativeLSI (iteration 2, %s features)", .log_count(n_feat)
    ),
    expected_matched_line(res, n_feat),
    sprintf(
      "Simulated 100 pseudo-cells from 2 samples (50 each, mean depth %s) [Xs]", .log_count(res$depth_n)
    ),
    "Projected 100 pseudo-cells into LSI [Xs]",
    sprintf("Bulk projection finished [Xs]: 100 x %d reduced dims", ncol(res$simulated_reduced_dims))
  ))
  expect_no_message(project_bulk_atac(dr, inputs$se, n = 50L, threads = 1L, verbose = FALSE))

  # A non-iterative reduction has no iteration to report.
  lsi <- LSI(
    inputs$atac$mat, n_dimensions = 10L, outlier_quantiles = NULL, threads = 1L, verbose = FALSE
  )
  lines <- .strip_log(capture_messages(
    res <- project_bulk_atac(lsi$dim_reduction, inputs$se, n = 50L, verbose = TRUE)
  ))
  expect_identical(lines, c(
    "Bulk projection: 2 samples into LSI (600 features)",
    expected_matched_line(res, 600),
    sprintf(
      "Simulated 100 pseudo-cells from 2 samples (50 each, mean depth %s) [Xs]", .log_count(res$depth_n)
    ),
    "Projected 100 pseudo-cells into LSI [Xs]",
    "Bulk projection finished [Xs]: 100 x 10 reduced dims"
  ))
})

test_that("project_bulk_atac.MarchRProject reports one block with the stored UMAP model", {
  skip_if_not_installed("RcppAnnoy")
  skip_if_not_installed("uwot")
  skip_if_not_installed("SummarizedExperiment")
  withr::local_options(rlib_message_verbosity = "verbose")
  inputs <- make_test_bulk_inputs()
  proj <- add_umap(inputs$proj, embedding_name = "IterativeLSI", n_neighbors = 15L, verbose = FALSE)
  n_feat <- length(.reduction_selected_features(get_dim_reduction(proj, "IterativeLSI"), 2L))
  setup <- sprintf(
    "Bulk projection: 2 samples into 'IterativeLSI' (iteration 2, %s features)", .log_count(n_feat)
  )

  res <- NULL
  lines <- .strip_log(capture_messages(res <- project_bulk_atac(
    proj, inputs$se, dim_reduction_name = "IterativeLSI", n = 50L, threads = 1L, verbose = TRUE
  )))
  expect_identical(lines, c(
    paste0(setup, ", 200 cells"),
    expected_matched_line(res, n_feat),
    sprintf(
      "Simulated 100 pseudo-cells from 2 samples (50 each, mean depth %s) [Xs]", .log_count(res$depth_n)
    ),
    "Projected 100 pseudo-cells into LSI [Xs]",
    "Loaded UMAP model 'UMAP' [Xs]",
    sprintf("Re-projected 200 cells to check UMAP, r = %.3f [Xs]", min(res$projection_corr)),
    "Projected 100 pseudo-cells into UMAP [Xs]",
    "Bulk projection finished [Xs]: 100 pseudo-cells from 2 samples in LSI and UMAP"
  ))
  expect_no_message(project_bulk_atac(
    proj, inputs$se, dim_reduction_name = "IterativeLSI", n = 50L, threads = 1L, verbose = FALSE
  ))

  lines <- .strip_log(capture_messages(project_bulk_atac(
    proj, inputs$se, dim_reduction_name = "IterativeLSI", embedding_name = NULL, n = 50L,
    verbose = TRUE
  )))
  expect_length(lines, 5)
  expect_identical(lines[1], setup)
  expect_identical(lines[5], "Bulk projection finished [Xs]: 100 pseudo-cells from 2 samples in LSI")
})

test_that("project_bulk_atac.MarchRProject reports a rebuilt legacy UMAP model", {
  skip_if_not_installed("RcppAnnoy")
  skip_if_not_installed("uwot")
  skip_if_not_installed("SummarizedExperiment")
  withr::local_options(rlib_message_verbosity = "verbose")
  inputs <- make_test_bulk_inputs()
  proj <- add_umap(
    inputs$proj, embedding_name = "IterativeLSI", n_neighbors = 15L, return_model = FALSE,
    verbose = FALSE
  )

  lines <- NULL
  expect_warning(
    lines <- .strip_log(capture_messages(project_bulk_atac(
      proj, inputs$se, dim_reduction_name = "IterativeLSI", n = 50L,
      umap_params = list(n_neighbors = 15L), threads = 1L, verbose = TRUE
    ))),
    "legacy pinned model"
  )
  expect_length(lines, 8)
  expect_identical(lines[5], "Rebuilt legacy UMAP model from stored coordinates [Xs]")
  expect_match(lines[6], "^Re-projected 200 cells to check UMAP, r = [0-9.-]+ \\[Xs\\]$")
})

test_that("project_bulk_atac.MarchRProject reports a reprojection check below min_corr", {
  skip_if_not_installed("RcppAnnoy")
  skip_if_not_installed("uwot")
  skip_if_not_installed("SummarizedExperiment")
  withr::local_options(rlib_message_verbosity = "verbose")
  inputs <- make_test_bulk_inputs()
  proj <- add_umap(inputs$proj, embedding_name = "IterativeLSI", n_neighbors = 15L, verbose = FALSE)
  set.seed(5)
  cell_ids <- rownames(get_cell_metadata(proj))
  for (col in c("UMAP_1", "UMAP_2")) {
    noise <- stats::setNames(stats::rnorm(length(cell_ids)), cell_ids)
    proj <- add_cell_metadata_col(proj, values = noise, col_name = col, overwrite = TRUE)
  }

  res <- NULL
  lines <- NULL
  expect_warning(
    lines <- .strip_log(capture_messages(res <- project_bulk_atac(
      proj, inputs$se, dim_reduction_name = "IterativeLSI", n = 50L, threads = 1L, verbose = TRUE
    ))),
    "correlation"
  )
  expect_length(lines, 8)
  expect_identical(
    lines[6],
    sprintf("Re-projected 200 cells to check UMAP, r = %.3f (below 0.80) [Xs]", min(res$projection_corr))
  )
})
