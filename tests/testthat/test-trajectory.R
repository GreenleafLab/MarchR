test_that(".trajectory_roll_mean matches ArchR centered edge behavior", {
  v <- as.numeric(1:10)
  expect_equal(.trajectory_roll_mean(v, 1L), v)
  out <- .trajectory_roll_mean(v, 3L)
  expect_length(out, length(v))
  expect_equal(out[5], mean(v[4:6]))
  expect_false(anyNA(out))
})

test_that(".trajectory_roll_mean clamps window larger than input length", {
  v <- as.numeric(1:4)
  out <- .trajectory_roll_mean(v, 11L)
  expect_length(out, length(v))
  expect_false(anyNA(out))
})

test_that(".restore_project_cell_metadata restores cell-name rownames", {
  proj <- create_test_trajectory_project()$proj
  meta <- .restore_project_cell_metadata(proj)
  expect_equal(rownames(meta), unlist(cell_names(proj), use.names = FALSE))
  expect_true(all(c("clusters", "UMAP_1", "UMAP_2") %in% colnames(meta)))
})

test_that(".fetch_trajectory_coords returns cells x dims ordered to coord names", {
  proj <- create_test_trajectory_project()$proj
  meta <- .restore_project_cell_metadata(proj)
  co <- .fetch_trajectory_coords(proj, meta, reduced_dims = "IterativeLSI", embedding = NULL)
  expect_equal(ncol(co), 5L)
  expect_equal(nrow(co), 120L)
  expect_false(is.null(rownames(co)))
  em <- .fetch_trajectory_coords(proj, meta, reduced_dims = "IterativeLSI", embedding = "UMAP")
  expect_equal(ncol(em), 2L)
  expect_equal(nrow(em), 120L)
})

test_that(".assert_ordered_assay_features passes for aligned assay", {
  proj <- create_test_trajectory_project()$proj
  expect_silent(.assert_ordered_assay_features(proj, "GeneScoreMatrix"))
})

test_that(".assert_ordered_assay_features aborts on mismatched feature order", {
  m1 <- matrix(1:12, nrow = 3, dimnames = list(c("g1","g2","g3"), paste0("a_", 1:4)))
  m2 <- matrix(1:12, nrow = 3, dimnames = list(c("g3","g2","g1"), paste0("b_", 1:4)))
  d1 <- add_matrix(MarchRDataset(), as(m1, "IterableMatrix"), mat_name = "GeneScoreMatrix")
  d2 <- add_matrix(MarchRDataset(), as(m2, "IterableMatrix"), mat_name = "GeneScoreMatrix")
  proj <- insert_dataset(insert_dataset(MarchRProject(), d1, "d1"), d2, "d2")
  expect_error(.assert_ordered_assay_features(proj, "GeneScoreMatrix"), "identical order")
})

test_that("add_trajectory fits 0-100 pseudotime correlated with latent order", {
  f <- create_test_trajectory_project()
  proj <- add_trajectory(
    f$proj, trajectory = c("C1", "C2", "C3"),
    reduced_dims = "IterativeLSI"
  )
  meta <- .restore_project_cell_metadata(proj)
  pt <- meta$trajectory
  names(pt) <- rownames(meta)
  on_traj <- names(pt)[!is.na(pt)]
  expect_true(all(pt[on_traj] >= 0 & pt[on_traj] <= 100))
  expect_true(all(is.na(pt[names(f$clusters)[f$clusters == "C0"]])))
  rho <- suppressWarnings(cor(pt[on_traj], f$latent[on_traj], method = "spearman"))
  expect_gt(abs(rho), 0.8)
})

test_that("add_trajectory errors on < 3 groups unless force", {
  f <- create_test_trajectory_project()
  expect_error(
    add_trajectory(f$proj, trajectory = c("C1", "C2"), reduced_dims = "IterativeLSI"),
    "at least"
  )
})

test_that("add_trajectory use_all aligns off-trajectory cells", {
  f <- create_test_trajectory_project()
  proj <- add_trajectory(f$proj, trajectory = c("C1","C2","C3"),
                         reduced_dims = "IterativeLSI", use_all = TRUE)
  meta <- .restore_project_cell_metadata(proj)
  pt <- meta$trajectory
  names(pt) <- rownames(meta)
  c0 <- names(f$clusters)[f$clusters == "C0"]
  expect_true(any(!is.na(pt[c0])))
})

test_that("add_trajectory embedding path agrees with reduced-dims ordering", {
  f <- create_test_trajectory_project()
  p_rd <- add_trajectory(f$proj, trajectory = c("C1","C2","C3"), reduced_dims = "IterativeLSI")
  p_em <- add_trajectory(f$proj, trajectory = c("C1","C2","C3"), embedding = "UMAP")
  a <- .restore_project_cell_metadata(p_rd)$trajectory
  b <- .restore_project_cell_metadata(p_em)$trajectory
  ok <- !is.na(a) & !is.na(b)
  expect_gt(abs(cor(a[ok], b[ok], method = "spearman")), 0.7)
})

test_that(".get_trajectory_group_matrix sums features per bin via streaming multiply", {
  f <- create_test_trajectory_project()
  proj <- f$proj
  mat <- proj[["GeneScoreMatrix"]]
  cells <- colnames(mat)
  group_list <- list(b1 = cells[1:20], b2 = cells[21:60])
  gm <- .get_trajectory_group_matrix(mat, group_list)
  expect_equal(dim(gm), c(nrow(mat), 2L))
  expect_equal(colnames(gm), c("b1", "b2"))
  ref <- Matrix::rowSums(as.matrix(mat[, cells[1:20]]))
  expect_equal(unname(gm[, "b1"]), unname(ref))
})

test_that(".trajectory_row_data falls back to rownames when no feature metadata", {
  f <- create_test_trajectory_project()
  rd <- .trajectory_row_data(f$proj, "GeneScoreMatrix", paste0("gene_", 1:12))
  expect_equal(rownames(rd), paste0("gene_", 1:12))
  expect_true("name" %in% colnames(rd))
})

test_that("get_trajectory returns an SE of features x bins with smoothing", {
  skip_if_not_installed("SummarizedExperiment")
  f <- create_test_trajectory_project()
  proj <- add_trajectory(f$proj, trajectory = c("C1","C2","C3"), reduced_dims = "IterativeLSI")
  se <- get_trajectory(proj, assay_name = "GeneScoreMatrix", smooth_window = 5L)
  expect_s4_class(se, "SummarizedExperiment")
  expect_true(all(c("smoothMat", "mat") %in% SummarizedExperiment::assayNames(se)))
  expect_equal(nrow(se), 12L)
  expect_true(ncol(se) <= 100L && ncol(se) >= 1L)
  expect_false(isTRUE(all.equal(
    SummarizedExperiment::assay(se, "smoothMat"),
    SummarizedExperiment::assay(se, "mat")
  )))
})

test_that("get_trajectory validates group_every divides 100", {
  skip_if_not_installed("SummarizedExperiment")
  f <- create_test_trajectory_project()
  proj <- add_trajectory(f$proj, trajectory = c("C1","C2","C3"), reduced_dims = "IterativeLSI")
  expect_error(get_trajectory(proj, group_every = 3L), "divide")
})

test_that("get_trajectory handles smooth_window larger than number of bins", {
  skip_if_not_installed("SummarizedExperiment")
  f <- create_test_trajectory_project()
  proj <- add_trajectory(f$proj, trajectory = c("C1","C2","C3"), reduced_dims = "IterativeLSI")
  se <- get_trajectory(proj, assay_name = "GeneScoreMatrix", group_every = 25L, smooth_window = 11L)
  expect_s4_class(se, "SummarizedExperiment")
  expect_true(ncol(se) <= 4L)
})

test_that("get_trajectory populates colData label via trajectory_label", {
  skip_if_not_installed("SummarizedExperiment")
  f <- create_test_trajectory_project()
  proj <- add_trajectory(f$proj, trajectory = c("C1","C2","C3"), reduced_dims = "IterativeLSI")
  se <- get_trajectory(proj, assay_name = "GeneScoreMatrix", trajectory_label = "clusters")
  expect_true("label" %in% colnames(SummarizedExperiment::colData(se)))
  expect_true(all(SummarizedExperiment::colData(se)$label %in% c("C1","C2","C3")))
})

test_that("plot_trajectory_heatmap returns a Heatmap and orders rows by peak", {
  skip_if_not_installed("SummarizedExperiment")
  skip_if_not_installed("ComplexHeatmap")
  skip_if_not_installed("circlize")
  f <- create_test_trajectory_project()
  proj <- add_trajectory(f$proj, trajectory = c("C1","C2","C3"), reduced_dims = "IterativeLSI")
  se <- get_trajectory(proj, assay_name = "GeneScoreMatrix", smooth_window = 5L)
  ht <- plot_trajectory_heatmap(se, var_cutoff = 0)
  expect_s4_class(ht, "Heatmap")
  m <- plot_trajectory_heatmap(se, var_cutoff = 0, return_matrix = TRUE)
  peaks <- apply(m, 1, which.max)
  expect_false(is.unsorted(peaks))
})

test_that("plot_trajectory_heatmap zero-SD rows do not produce NA after scaling", {
  skip_if_not_installed("SummarizedExperiment")
  f <- create_test_trajectory_project()
  proj <- add_trajectory(f$proj, trajectory = c("C1","C2","C3"), reduced_dims = "IterativeLSI")
  se <- get_trajectory(proj, assay_name = "GeneScoreMatrix", smooth_window = 5L)
  m <- plot_trajectory_heatmap(se, var_cutoff = 0, return_matrix = TRUE)
  expect_false(anyNA(m))
})

test_that("plot_trajectory_heatmap matches column_pal by name", {
  skip_if_not_installed("SummarizedExperiment")
  skip_if_not_installed("ComplexHeatmap")
  skip_if_not_installed("circlize")
  f <- create_test_trajectory_project()
  proj <- add_trajectory(f$proj, trajectory = c("C1","C2","C3"), reduced_dims = "IterativeLSI")
  se <- get_trajectory(proj, assay_name = "GeneScoreMatrix", trajectory_label = "clusters")
  pal <- c(C1 = "#111111", C2 = "#222222", C3 = "#333333")
  ht <- plot_trajectory_heatmap(se, var_cutoff = 0, color_columns = TRUE, column_pal = pal)
  expect_s4_class(ht, "Heatmap")
})

test_that("plot_trajectory_heatmap label_rows path renders", {
  skip_if_not_installed("SummarizedExperiment")
  skip_if_not_installed("ComplexHeatmap")
  skip_if_not_installed("circlize")
  f <- create_test_trajectory_project()
  proj <- add_trajectory(f$proj, trajectory = c("C1","C2","C3"), reduced_dims = "IterativeLSI")
  se <- get_trajectory(proj, assay_name = "GeneScoreMatrix", smooth_window = 5L)
  ht <- plot_trajectory_heatmap(se, var_cutoff = 0, label_rows = TRUE)
  expect_s4_class(ht, "Heatmap")
})

test_that("plot_trajectory returns a ggplot with an arrow layer", {
  f <- create_test_trajectory_project()
  proj <- add_trajectory(f$proj, trajectory = c("C1","C2","C3"), reduced_dims = "IterativeLSI")
  p <- plot_trajectory(proj, embedding = "UMAP")
  expect_s3_class(p, "ggplot")
  geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true(any(grepl("Path", geoms)))
})

test_that("plot_trajectory can color by an assay feature", {
  f <- create_test_trajectory_project()
  proj <- add_trajectory(f$proj, trajectory = c("C1","C2","C3"), reduced_dims = "IterativeLSI")
  p <- plot_trajectory(proj, embedding = "UMAP", color_by = "GeneScoreMatrix",
                       col_name = "gene_1", add_arrow = FALSE)
  expect_s3_class(p, "ggplot")
})

test_that("plot_trajectory_profile returns a ggplot of value vs pseudotime with a smooth", {
  f <- create_test_trajectory_project()
  proj <- add_trajectory(f$proj, trajectory = c("C1","C2","C3"), reduced_dims = "IterativeLSI")
  p <- plot_trajectory_profile(proj, color_by = "GeneScoreMatrix", col_name = "gene_1")
  expect_s3_class(p, "ggplot")
  expect_true(all(c("pseudotime", "value") %in% colnames(p$data)))
  expect_true(all(p$data$pseudotime >= 0 & p$data$pseudotime <= 100))
  geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true(any(grepl("Smooth", geoms)))
})

test_that("plot_trajectory_profile smooth = FALSE omits the smooth layer", {
  f <- create_test_trajectory_project()
  proj <- add_trajectory(f$proj, trajectory = c("C1","C2","C3"), reduced_dims = "IterativeLSI")
  p <- plot_trajectory_profile(proj, color_by = "GeneScoreMatrix", col_name = "gene_1",
                               smooth = FALSE)
  geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_false(any(grepl("Smooth", geoms)))
})

test_that("plot_trajectory_profile errors on missing feature", {
  f <- create_test_trajectory_project()
  proj <- add_trajectory(f$proj, trajectory = c("C1","C2","C3"), reduced_dims = "IterativeLSI")
  expect_error(
    plot_trajectory_profile(proj, color_by = "GeneScoreMatrix", col_name = "nope"),
    "not found"
  )
})
