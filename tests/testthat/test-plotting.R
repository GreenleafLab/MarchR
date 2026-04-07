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
  result <- MarchR:::.prepare_color_data(vals, quantile_range = c(0.01, 0.99))
  expect_false(result$is_discrete)
  expect_true(all(result$values >= 0 & result$values <= 1))
  expect_length(result$cutoffs, 2)
})

test_that(".prepare_color_data returns raw range when quantile_range is NULL", {
  vals <- c(1, 2, 3, 4, 5)
  result <- MarchR:::.prepare_color_data(vals, quantile_range = NULL)
  expect_false(result$is_discrete)
  expect_equal(range(result$values), c(0, 1))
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
  # 16 halo layers + 1 foreground = 17 new layers on top of original 1
  expect_equal(length(p2$layers), 1 + 17)
})
