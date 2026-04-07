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
