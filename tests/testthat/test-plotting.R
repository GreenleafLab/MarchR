test_that("theme_archr returns a ggplot2 theme", {
  th <- theme_archr()
  expect_s3_class(th, "theme")
  expect_equal(th$legend.position, "bottom")
  expect_equal(th$panel.grid.major, ggplot2::element_blank())
  expect_equal(th$panel.grid.minor, ggplot2::element_blank())
  expect_s3_class(th$panel.border, "element_rect")
  expect_equal(th$panel.background$fill, "transparent")
})

test_that("theme_archr respects parameter overrides", {
  th <- theme_archr(base_size = 14, legend_position = "right")
  expect_equal(th$legend.position, "right")
  expect_equal(th$axis.text$size, 14)
})

test_that("palette_discrete returns correct length", {
  pal <- palette_discrete("stallion")
  expect_true(length(pal) >= 20)
  expect_true(all(grepl("^#", pal)))
})

test_that("palette_discrete interpolates when n > palette length", {
  pal <- palette_discrete("stallion", n = 30)
  expect_length(pal, 30)
})

test_that("palette_discrete reverse works", {
  fwd <- palette_discrete("stallion")
  rev <- palette_discrete("stallion", reverse = TRUE)
  expect_equal(fwd, base::rev(rev))
})

test_that(".natural_sort orders numeric chunks correctly", {
  x <- c("C10", "C2", "C1", "C20", "C3")
  expect_equal(MarchR:::.natural_sort(x), c("C1", "C2", "C3", "C10", "C20"))
})

test_that(".natural_sort handles mixed and plain strings", {
  expect_equal(MarchR:::.natural_sort(c("B", "A", "C")), c("A", "B", "C"))
  expect_equal(MarchR:::.natural_sort(c("10", "2", "1")), c("1", "2", "10"))
})

test_that(".prepare_color_data handles discrete factor conversion", {
  vals <- c("B", "A", "C", "A")
  result <- MarchR:::.prepare_color_data(vals)
  expect_true(result$is_discrete)
  expect_s3_class(result$values, "factor")
  expect_equal(levels(result$values), c("A", "B", "C"))
})

test_that(".prepare_color_data handles continuous quantile clipping", {
  set.seed(42)
  vals <- c(rep(0, 50), seq(0, 10, length.out = 100), rep(100, 5))
  result <- MarchR:::.prepare_color_data(vals, quant_cut = c(0.01, 0.99))
  expect_false(result$is_discrete)
  expect_true(all(result$values >= 0 & result$values <= 1))
  expect_length(result$cutoffs, 2)
})

test_that(".prepare_color_data returns raw range when quant_cut = NULL", {
  vals <- c(1, 2, 3, 4, 5)
  result <- MarchR:::.prepare_color_data(vals, quant_cut = NULL)
  expect_false(result$is_discrete)
  expect_equal(range(result$values), c(0, 1))
})

test_that(".prepare_color_data keeps data units when legend_labels = 'value'", {
  vals <- c(rep(0, 50), seq(0, 10, length.out = 100), rep(100, 5))
  cutoffs <- quantile(vals, c(0.01, 0.95), names = FALSE)
  quant <- MarchR:::.prepare_color_data(vals, quant_cut = c(0.01, 0.95))
  value <- MarchR:::.prepare_color_data(vals, quant_cut = c(0.01, 0.95), legend_labels = "value")
  expect_equal(quant$limits, c(0, 1))
  expect_equal(quant$labels, c("p1", "p95"))
  expect_equal(value$limits, cutoffs)
  expect_equal(range(value$values), cutoffs)
  expect_equal((value$values - cutoffs[1]) / diff(cutoffs), quant$values)
})

test_that(".prepare_color_data falls back to the maximum when the upper quantile is 0", {
  vals <- c(rep(0, 97), 5, 10, 20)
  result <- MarchR:::.prepare_color_data(vals, quant_cut = c(0, 0.95))
  expect_equal(result$cutoffs, c(0, 20))
  expect_equal(result$labels, c("p0", "p100"))
  expect_equal(max(result$values), 1)
})

test_that(".point_geom returns geom_point by default", {
  geom <- MarchR:::.point_geom(size = 0.5)
  expect_s3_class(geom, "LayerInstance")
})

test_that(".halo_labels adds geom_text layers to a plot", {
  df <- data.frame(x = 1:3, y = 1:3, color = factor(c("A", "B", "C")))
  p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, color = color)) +
    ggplot2::geom_point()
  df_means <- data.frame(
    x = 1:3, y = 1:3,
    color = factor(c("A", "B", "C")),
    label = c("A", "B", "C")
  )
  p2 <- MarchR:::.halo_labels(p, df_means, label_size = 3)
  # The 16 offsets are combined into one halo layer, followed by foreground.
  expect_equal(length(p2$layers), 3)
})

test_that("plot_embedding.default works with discrete vector", {
  set.seed(1)
  emb <- matrix(rnorm(200), ncol = 2, dimnames = list(NULL, c("UMAP_1", "UMAP_2")))
  clusters <- sample(c("A", "B", "C"), 100, replace = TRUE)
  p <- plot_embedding(clusters, emb)
  expect_s3_class(p, "gg")
  expect_equal(p$theme$legend.position, "bottom")
})

test_that("plot_embedding.default works with continuous vector", {
  set.seed(1)
  emb <- matrix(rnorm(200), ncol = 2, dimnames = list(NULL, c("UMAP_1", "UMAP_2")))
  values <- rnorm(100)
  p <- plot_embedding(values, emb, plot_as = "points")
  expect_s3_class(p, "gg")
})

test_that("plot_embedding.default works with matrix source and multiple features", {
  set.seed(1)
  emb <- matrix(rnorm(200), ncol = 2, dimnames = list(NULL, c("UMAP_1", "UMAP_2")))
  mat <- matrix(rnorm(300), nrow = 3, dimnames = list(c("G1", "G2", "G3"), NULL))
  plots <- plot_embedding(mat, emb, features = c("G1", "G2"), plot_as = "points")
  expect_type(plots, "list")
  expect_length(plots, 2)
  expect_named(plots, c("G1", "G2"))
})

test_that("plot_embedding.default auto-selects hexplot for continuous", {
  set.seed(1)
  emb <- matrix(rnorm(200), ncol = 2, dimnames = list(NULL, c("UMAP_1", "UMAP_2")))
  values <- rnorm(100)
  p <- plot_embedding(values, emb)
  layer_classes <- vapply(p$layers, function(l) class(l$stat)[1], character(1))
  expect_true(any(grepl("Hex", layer_classes)))
})

test_that("plot_embedding.default legend_labels = 'value' labels the color bar in data units", {
  set.seed(1)
  emb <- matrix(rnorm(400), ncol = 2, dimnames = list(NULL, c("UMAP1", "UMAP2")))
  vals <- rexp(200, 1 / 8)
  cutoffs <- quantile(vals, c(0.01, 0.99), names = FALSE)
  scale_of <- function(p, aes) ggplot2::ggplot_build(p)$plot$scales$get_scales(aes)

  pts <- plot_embedding.default(vals, emb, plot_as = "points", legend_labels = "value")
  expect_equal(scale_of(pts, "colour")$get_limits(), cutoffs)
  expect_false(any(grepl("^p", scale_of(pts, "colour")$get_labels())))
  hex <- plot_embedding.default(vals, emb, legend_labels = "value")
  expect_gt(max(scale_of(hex, "fill")$get_limits()), 1)

  default <- plot_embedding.default(vals, emb, plot_as = "points")
  expect_equal(scale_of(default, "colour")$get_labels(), c("p1", "p99"))
  expect_error(plot_embedding.default(vals, emb, legend_labels = "raw"), "should be one of")
})

test_that("plot_embedding.default hides axis ticks when keep_axis = FALSE", {
  set.seed(1)
  emb <- matrix(rnorm(200), ncol = 2, dimnames = list(NULL, c("UMAP_1", "UMAP_2")))
  p <- plot_embedding(factor(rep("A", 100)), emb, keep_axis = FALSE)
  expect_equal(p$theme$axis.text.x, ggplot2::element_blank())
})

test_that("plot_embedding.default adds halo labels for discrete data", {
  set.seed(1)
  emb <- matrix(rnorm(200), ncol = 2, dimnames = list(NULL, c("UMAP_1", "UMAP_2")))
  clusters <- sample(c("A", "B"), 100, replace = TRUE)
  p <- plot_embedding(clusters, emb, label_means = TRUE)
  # geom_point + combined halo + foreground label
  expect_equal(length(p$layers), 3)
})

test_that("plot_embedding.default label_as_factors numbers legend levels", {
  set.seed(1)
  emb <- matrix(rnorm(200), ncol = 2, dimnames = list(NULL, c("UMAP_1", "UMAP_2")))
  clusters <- sample(c("ClusterA", "ClusterB"), 100, replace = TRUE)
  p <- plot_embedding(clusters, emb, label_as_factors = TRUE, label_means = TRUE)
  expect_true(all(grepl("^\\d+-", levels(p$data$color))))
  expect_equal(
    p$layers[[length(p$layers)]]$data$label,
    as.character(seq_along(levels(p$data$color)))
  )
})

test_that("plot_embedding.default randomizes point order by default", {
  set.seed(1)
  emb <- matrix(1:200, ncol = 2, dimnames = list(NULL, c("UMAP_1", "UMAP_2")))
  values <- factor(rep("A", 100))
  p <- plot_embedding(values, emb, randomize = TRUE, seed = 1)
  expect_false(all(p$data$x == 1:100))
})

test_that("plot_embedding.MarchRProject works with cell_metadata discrete", {
  proj <- create_test_project(cells = c(10, 10))
  for (ds_name in names(proj$datasets)) {
    ds_cells <- cell_names(proj$datasets[[ds_name]])
    vals1 <- rnorm(length(ds_cells)); names(vals1) <- ds_cells
    vals2 <- rnorm(length(ds_cells)); names(vals2) <- ds_cells
    cls <- sample(c("C1", "C2"), length(ds_cells), replace = TRUE); names(cls) <- ds_cells
    proj$datasets[[ds_name]] <- add_cell_metadata_col(
      proj$datasets[[ds_name]], values = vals1, col_name = "UMAP_1", overwrite = TRUE
    )
    proj$datasets[[ds_name]] <- add_cell_metadata_col(
      proj$datasets[[ds_name]], values = vals2, col_name = "UMAP_2", overwrite = TRUE
    )
    proj$datasets[[ds_name]] <- add_cell_metadata_col(
      proj$datasets[[ds_name]], values = cls, col_name = "Clusters", overwrite = TRUE
    )
  }
  p <- plot_embedding(proj, col_name = "Clusters")
  expect_s3_class(p, "gg")
})

test_that("plot_embedding.MarchRProject works with matrix source", {
  proj <- create_test_project(cells = c(10, 10))
  for (ds_name in names(proj$datasets)) {
    ds_cells <- cell_names(proj$datasets[[ds_name]])
    vals1 <- rnorm(length(ds_cells)); names(vals1) <- ds_cells
    vals2 <- rnorm(length(ds_cells)); names(vals2) <- ds_cells
    proj$datasets[[ds_name]] <- add_cell_metadata_col(
      proj$datasets[[ds_name]], values = vals1, col_name = "UMAP_1", overwrite = TRUE
    )
    proj$datasets[[ds_name]] <- add_cell_metadata_col(
      proj$datasets[[ds_name]], values = vals2, col_name = "UMAP_2", overwrite = TRUE
    )
  }
  plots <- plot_embedding(proj, color_by = "RNA", col_name = c("gene_1", "gene_2"),
                          plot_as = "points")
  expect_type(plots, "list")
  expect_length(plots, 2)
})

test_that("plot_embedding reports each step and its result", {
  withr::local_options(rlib_message_verbosity = "verbose", MarchR.verbose = NULL)
  proj <- create_test_trajectory_project()$proj
  run <- function(...) plot_embedding(proj, plot_as = "points", ...)

  lines <- .strip_log(capture_messages(
    run(color_by = "GeneScoreMatrix", col_name = c("gene_1", "gene_2", "gene_3"), verbose = TRUE)
  ))
  expect_identical(lines, c(
    "Embedding plots: 3 features from 'GeneScoreMatrix' on 'UMAP', 120 cells",
    "Fetched 3 features for 120 cells [Xs]",
    "Embedding plots finished [Xs]: 3 plots"
  ))
  lines <- .strip_log(capture_messages(
    run(color_by = "GeneScoreMatrix", col_name = "gene_1", verbose = TRUE)
  ))
  expect_identical(lines[c(1, 3)], c(
    "Embedding plots: 1 feature from 'GeneScoreMatrix' on 'UMAP', 120 cells",
    "Embedding plots finished [Xs]: 1 plot"
  ))
  lines <- .strip_log(capture_messages(run(verbose = TRUE)))
  expect_identical(lines, c(
    "Embedding plots: 'clusters' on 'UMAP', 120 cells",
    "Embedding plots finished [Xs]: 1 plot"
  ))

  set.seed(1)
  emb <- matrix(rnorm(200), ncol = 2, dimnames = list(NULL, c("UMAP_1", "UMAP_2")))
  mat <- matrix(rnorm(300), nrow = 3, dimnames = list(c("G1", "G2", "G3"), NULL))
  lines <- .strip_log(capture_messages(
    plot_embedding(mat, emb, features = c("G1", "G2"), plot_as = "points", verbose = TRUE)
  ))
  expect_identical(lines, c(
    "Embedding plots: 2 features on 'UMAP', 100 cells",
    "Fetched 2 features for 100 cells [Xs]",
    "Embedding plots finished [Xs]: 2 plots"
  ))
  lines <- .strip_log(capture_messages(plot_embedding(rnorm(100), emb, verbose = TRUE)))
  expect_identical(lines, c(
    "Embedding plots: values on 'UMAP', 100 cells",
    "Embedding plots finished [Xs]: 1 plot"
  ))
  expect_warning(
    plot_embedding(mat, emb, features = c("G1", "nope"), plot_as = "points"),
    "Features not found in x: nope"
  )

  expect_warning(
    run(color_by = "GeneScoreMatrix", col_name = c("gene_1", "nope")),
    "Features not found in GeneScoreMatrix: nope"
  )
  expect_no_message(run(color_by = "GeneScoreMatrix", col_name = c("gene_1", "gene_2"), verbose = FALSE))
  expect_no_message(run(color_by = "GeneScoreMatrix", col_name = c("gene_1", "gene_2")))
})

test_that("plot_gene_scores produces ggplot list with ArchR theme", {
  # Single dataset project; add GeneScoreMatrix as a copy of RNA directly on the dataset
  proj <- create_test_project(cells = c(20), rna_val_method = "pois")
  ds_name <- names(proj$datasets)[[1]]
  ds_cells <- cell_names(proj$datasets[[ds_name]])
  vals1 <- rnorm(length(ds_cells)); names(vals1) <- ds_cells
  vals2 <- rnorm(length(ds_cells)); names(vals2) <- ds_cells
  proj$datasets[[ds_name]] <- add_cell_metadata_col(
    proj$datasets[[ds_name]], values = vals1, col_name = "UMAP_1", overwrite = TRUE
  )
  proj$datasets[[ds_name]] <- add_cell_metadata_col(
    proj$datasets[[ds_name]], values = vals2, col_name = "UMAP_2", overwrite = TRUE
  )
  # Add GeneScoreMatrix at the dataset level to keep cell names consistent
  rna_mat <- get_matrix(proj$datasets[[ds_name]], assay_name = "RNA")
  proj$datasets[[ds_name]] <- add_matrix(
    proj$datasets[[ds_name]], rna_mat, mat_name = "GeneScoreMatrix", overwrite = TRUE
  )

  plots <- plot_gene_scores(proj, genes = c("gene_1", "gene_2"), impute = FALSE,
                            plot_as = "points")
  expect_type(plots, "list")
  expect_length(plots, 2)
  expect_s3_class(plots[[1]], "gg")
  expect_equal(plots[[1]]$theme$legend.position, "bottom")
})

test_that("plot_gene_scores patchwork = TRUE yields one shared bottom legend", {
  skip_if_not_installed("patchwork")
  proj <- create_test_project(cells = c(40), rna_val_method = "pois")
  ds_name <- names(proj$datasets)[[1]]
  ds_cells <- cell_names(proj$datasets[[ds_name]])
  vals1 <- rnorm(length(ds_cells)); names(vals1) <- ds_cells
  vals2 <- rnorm(length(ds_cells)); names(vals2) <- ds_cells
  proj$datasets[[ds_name]] <- add_cell_metadata_col(
    proj$datasets[[ds_name]], values = vals1, col_name = "UMAP_1", overwrite = TRUE
  )
  proj$datasets[[ds_name]] <- add_cell_metadata_col(
    proj$datasets[[ds_name]], values = vals2, col_name = "UMAP_2", overwrite = TRUE
  )
  rna_mat <- get_matrix(proj$datasets[[ds_name]], assay_name = "RNA")
  proj$datasets[[ds_name]] <- add_matrix(
    proj$datasets[[ds_name]], rna_mat, mat_name = "GeneScoreMatrix", overwrite = TRUE
  )

  genes <- c("gene_1", "gene_2", "gene_3")

  # Default is still the list of plots (non-breaking).
  lst <- plot_gene_scores(proj, genes = genes, impute = FALSE)
  expect_type(lst, "list")
  expect_length(lst, 3)

  # Combined figure: single patchwork with a bottom legend.
  pw <- plot_gene_scores(proj, genes = genes, impute = FALSE, patchwork = TRUE)
  expect_s3_class(pw, "patchwork")
  expect_equal(pw$theme$legend.position, "bottom")

  # The single-legend guarantee: every panel shares the identical [0, 1] fill
  # scale, so guides = "collect" renders exactly one legend.
  panels <- c(pw$patches$plots, list(pw))
  fill_limits <- lapply(panels, function(p) {
    ggplot2::ggplot_build(p)$plot$scales$get_scales("fill")$get_limits()
  })
  for (lim in fill_limits) expect_equal(lim, c(0, 1))
})

test_that("plot_gene_scores patchwork keeps per-panel limits with legend_labels = 'value'", {
  skip_if_not_installed("patchwork")
  proj <- create_test_project(cells = c(40), rna_val_method = "pois")
  ds_name <- names(proj$datasets)[[1]]
  ds_cells <- cell_names(proj$datasets[[ds_name]])
  vals1 <- rnorm(length(ds_cells)); names(vals1) <- ds_cells
  vals2 <- rnorm(length(ds_cells)); names(vals2) <- ds_cells
  proj$datasets[[ds_name]] <- add_cell_metadata_col(
    proj$datasets[[ds_name]], values = vals1, col_name = "UMAP_1", overwrite = TRUE
  )
  proj$datasets[[ds_name]] <- add_cell_metadata_col(
    proj$datasets[[ds_name]], values = vals2, col_name = "UMAP_2", overwrite = TRUE
  )
  rna_mat <- get_matrix(proj$datasets[[ds_name]], assay_name = "RNA")
  proj$datasets[[ds_name]] <- add_matrix(
    proj$datasets[[ds_name]], rna_mat, mat_name = "GeneScoreMatrix", overwrite = TRUE
  )
  genes <- c("gene_1", "gene_2", "gene_3")
  fill_limits <- function(p) ggplot2::ggplot_build(p)$plot$scales$get_scales("fill")$get_limits()

  lst <- plot_gene_scores(proj, genes = genes, impute = FALSE, legend_labels = "value")
  pw <- plot_gene_scores(
    proj, genes = genes, impute = FALSE, patchwork = TRUE, legend_labels = "value"
  )
  panels <- c(pw$patches$plots, list(pw))
  expect_equal(lapply(panels, fill_limits), unname(lapply(lst, fill_limits)))
})

test_that("plot_gene_scores reports each step and its result", {
  withr::local_options(rlib_message_verbosity = "verbose", MarchR.verbose = NULL)
  proj <- create_test_trajectory_project()$proj
  run <- function(genes = c("gene_1", "gene_2", "gene_3"), ...) {
    plot_gene_scores(proj, genes = genes, plot_as = "points", ...)
  }

  lines <- .strip_log(capture_messages(run(impute = FALSE, verbose = TRUE)))
  expect_identical(lines, c(
    "Gene score plots: 3 genes on 'UMAP', 120 cells, raw scores",
    "Fetched 3 genes for 120 cells [Xs]",
    "Gene score plots finished [Xs]: 3 plots"
  ))
  expect_warning(
    lines <- .strip_log(capture_messages(run(verbose = TRUE))),
    "Impute weights not found"
  )
  expect_identical(lines[1], "Gene score plots: 3 genes on 'UMAP', 120 cells, raw scores")
  expect_no_message(run(impute = FALSE))

  cells <- colnames(proj[["GeneScoreMatrix"]])
  w <- Matrix::Diagonal(length(cells))
  dimnames(w) <- list(cells, cells)
  proj$impute_weights <- list(weights = list(list(w)))
  lines <- .strip_log(capture_messages(run(verbose = TRUE)))
  expect_identical(lines, c(
    "Gene score plots: 3 genes on 'UMAP', 120 cells, imputed",
    "Imputed 3 genes over 120 cells [Xs]",
    "Gene score plots finished [Xs]: 3 plots"
  ))
  lines <- .strip_log(capture_messages(run(genes = "gene_1", verbose = TRUE)))
  expect_identical(lines[3], "Gene score plots finished [Xs]: 1 plot")

  expect_warning(run(genes = c("gene_1", "nope")), "Genes not found in GeneScoreMatrix: nope")
  expect_no_message(run(verbose = FALSE))
  expect_no_message(run())
})

test_that("plot_doublet_scores uses plot_embedding for enrichment/score panels", {
  n <- 50
  scores <- data.frame(
    doublet_enrichment = rnorm(n),
    doublet_score = runif(n, 0, 5)
  )
  cell_umap <- data.frame(UMAP1 = rnorm(n), UMAP2 = rnorm(n))
  ds <- MarchRDataset()
  ds$doublet_data <- list(scores = scores, cell_umap = cell_umap)

  p <- plot_doublet_scores(ds, plot = "enrichment")
  expect_s3_class(p, "gg")
  expect_equal(p$theme$legend.position, "bottom")
})

test_that("plot_doublet_scores legend_labels = 'value' labels the color bar in cutoff units", {
  set.seed(3)
  n <- 200
  scores <- data.frame(
    doublet_enrichment = rexp(n),
    doublet_score = c(rep(0, n - 5), 3, 8, 15, 30, 60)
  )
  ds <- MarchRDataset()
  ds$doublet_data <- list(
    scores = scores, cell_umap = data.frame(UMAP1 = rnorm(n), UMAP2 = rnorm(n))
  )
  colour_scale <- function(p) ggplot2::ggplot_build(p)$plot$scales$get_scales("colour")

  enrich <- colour_scale(plot_doublet_scores(ds, plot = "enrichment", legend_labels = "value"))
  expect_equal(enrich$get_limits(), quantile(scores$doublet_enrichment, c(0, 0.95), names = FALSE))
  expect_equal(enrich$name, "Enrichment")
  expect_equal(colour_scale(plot_doublet_scores(ds, plot = "score"))$name, "Score (Quantile)")

  # Over 95% of scores are 0, so the upper cutoff falls back to the maximum
  score <- colour_scale(plot_doublet_scores(ds, plot = "score", legend_labels = "value"))
  expect_equal(score$get_limits(), c(0, 60))

  unclipped <- colour_scale(plot_doublet_scores(ds, plot = "enrichment", quant_cut = NULL))
  expect_equal(unclipped$get_labels(), round(range(scores$doublet_enrichment), 2))
})

test_that("plot_doublet_scores reports its setup and result", {
  withr::local_options(rlib_message_verbosity = "verbose", MarchR.verbose = NULL)
  n <- 50
  doublet_data <- list(
    scores = data.frame(doublet_enrichment = rnorm(n), doublet_score = runif(n, 0, 5)),
    cell_umap = data.frame(UMAP1 = rnorm(n), UMAP2 = rnorm(n))
  )
  ds <- MarchRDataset()
  ds$doublet_data <- doublet_data
  panels <- c("enrichment", "score")

  lines <- .strip_log(capture_messages(plot_doublet_scores(ds, plot = panels, verbose = TRUE)))
  expect_identical(lines, c(
    "Doublet score plots: 50 cells",
    "Doublet score plots finished [Xs]: 2 plots"
  ))
  expect_warning(
    lines <- .strip_log(capture_messages(plot_doublet_scores(ds, verbose = TRUE))),
    "'density' panel skipped: sim_umap not found."
  )
  expect_identical(lines[2], "Doublet score plots finished [Xs]: 2 plots")

  proj <- create_test_project(cells = n)
  proj$datasets$dataset_1$doublet_data <- doublet_data
  lines <- .strip_log(capture_messages(plot_doublet_scores(proj, plot = "score", verbose = TRUE)))
  expect_identical(lines, c(
    "Doublet score plots: 'dataset_1'",
    "Doublet score plots finished [Xs]: 1 plot"
  ))
  lines <- .strip_log(capture_messages(plot_doublet_scores(proj, plot = panels, verbose = TRUE)))
  expect_identical(lines[2], "Doublet score plots finished [Xs]: 2 plots")
  for (src in list(ds, proj)) {
    expect_warning(
      lines <- .strip_log(capture_messages(plot_doublet_scores(src, plot = "density", verbose = TRUE))),
      "'density' panel skipped: sim_umap not found."
    )
    expect_identical(lines[2], "Doublet score plots finished [Xs]: 0 plots")
  }

  expect_no_message(plot_doublet_scores(ds, plot = panels, verbose = FALSE))
  expect_no_message(plot_doublet_scores(proj, plot = panels))
})

test_that(".fetch_embedding auto-detects UMAP columns", {
  meta <- data.frame(
    cell_name = paste0("c", 1:5),
    UMAP_1 = rnorm(5), UMAP_2 = rnorm(5)
  )
  emb <- MarchR:::.fetch_embedding(meta)
  expect_equal(ncol(emb), 2)
  expect_equal(colnames(emb), c("UMAP_1", "UMAP_2"))
})

test_that(".fetch_embedding selects TSNE when specified", {
  meta <- data.frame(
    cell_name = paste0("c", 1:5),
    UMAP_1 = rnorm(5), UMAP_2 = rnorm(5),
    TSNE_1 = rnorm(5), TSNE_2 = rnorm(5)
  )
  emb <- MarchR:::.fetch_embedding(meta, "TSNE")
  expect_equal(colnames(emb), c("TSNE_1", "TSNE_2"))
})

test_that(".fetch_embedding errors when multiple embeddings and none specified", {
  meta <- data.frame(
    cell_name = paste0("c", 1:5),
    UMAP_1 = rnorm(5), UMAP_2 = rnorm(5),
    TSNE_1 = rnorm(5), TSNE_2 = rnorm(5)
  )
  expect_error(MarchR:::.fetch_embedding(meta), "Multiple embeddings")
})

test_that(".fetch_embedding errors when no embeddings found", {
  meta <- data.frame(cell_name = paste0("c", 1:5), nFrags = 1:5)
  expect_error(MarchR:::.fetch_embedding(meta), "No embedding columns found")
})

test_that("plot_embedding highlight_cells greys out non-highlighted (discrete)", {
  set.seed(1)
  emb <- matrix(rnorm(200), ncol = 2, dimnames = list(NULL, c("UMAP_1", "UMAP_2")))
  clusters <- sample(c("A", "B"), 100, replace = TRUE)
  p <- plot_embedding(clusters, emb, highlight_cells = 1:10,
                      label_means = FALSE, label_as_factors = FALSE)
  expect_s3_class(p, "gg")
  # Non.Highlighted should be in the factor levels
  expect_true("Non.Highlighted" %in% levels(p$data$color))
})

test_that("plot_embedding highlight_cells sets NA for continuous", {
  set.seed(1)
  emb <- matrix(rnorm(200), ncol = 2, dimnames = list(NULL, c("UMAP_1", "UMAP_2")))
  values <- rnorm(100)
  p <- plot_embedding(values, emb, highlight_cells = 1:10, plot_as = "points")
  expect_s3_class(p, "gg")
  # Non-highlighted cells should be NA in the plot data
  expect_true(any(is.na(p$data$color)))
})

test_that("plot_embedding sample_cells reduces point count", {
  set.seed(1)
  emb <- matrix(rnorm(200), ncol = 2, dimnames = list(NULL, c("UMAP_1", "UMAP_2")))
  clusters <- factor(rep("A", 100))
  p <- plot_embedding(clusters, emb, sample_cells = 20)
  expect_equal(nrow(p$data), 20)
})

test_that("plot_tss_scatter returns ggplot for BPCells style", {
  qc_df <- data.frame(
    nFrags = c(500, 1500, 3000, 5000, 10000),
    TSSEnrichment = c(2, 8, 12, 15, 20)
  )
  p <- plot_tss_scatter(qc_df, min_frags = 1000, min_tss = 10, style = "BPCells")
  expect_s3_class(p, "gg")
})

test_that("plot_tss_scatter returns ggplot for ArchR style", {
  skip_if_not_installed("MASS")
  qc_df <- data.frame(
    nFrags = sample(500:20000, 200),
    TSSEnrichment = runif(200, 1, 30)
  )
  p <- plot_tss_scatter(qc_df, min_frags = 1000, min_tss = 10, style = "ArchR")
  expect_s3_class(p, "gg")
  expect_equal(p$labels$x, "Log 10 (Unique Fragments)")
  expect_equal(p$labels$y, "TSS Enrichment")
})

test_that("plot_tss_scatter validates input columns", {
  bad_df <- data.frame(a = 1, b = 2)
  expect_error(plot_tss_scatter(bad_df), "nFrags")
})

########################################################################
# plot_markers tests
########################################################################

test_that("plot_markers title uses ArchR's exact wording without a group prefix", {
  res <- tibble::tibble(
    foreground = "A", background = NA_character_, feature = paste0("p", 1:4),
    p_val_raw = c(1e-30, 1e-3, 0.5, 0.9),
    foreground_mean = c(10, 0.001, 1, 5), background_mean = c(0.001, 10, 1, 0.2),
    p_val_adj = c(1e-28, 5e-3, 0.6, 1e-6), log2_fc = c(4, -4, 0, 3)
  )
  mr <- MarkerResult(results = res, matrix = NULL, groups = NULL,
                     params = list(assay_name = "PeakMatrix"))
  p <- plot_markers(mr, group = "A", plot_as = "volcano",
                    fdr_cutoff = 0.1, log2_fc_cutoff = 1)
  expect_s3_class(p, "gg")
  expect_equal(
    p$labels$title,
    paste0(
      "Number of features = 4\n",
      "Number Up-Regulated = 2 (50 Percent)\n",
      "Number Down-Regulated = 1 (25 Percent)"
    )
  )
})
