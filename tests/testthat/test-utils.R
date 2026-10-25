test_that(".get_quantiles matches trunc(rank(v))/length(v) and handles ties", {
  v <- c(0.5, 0.1, 0.9, 0.1)
  expect_equal(.get_quantiles(v), trunc(rank(v)) / length(v))
  # Ties get average ranks (1.5, 1.5, 3), then trunc floors them (1, 1, 3)
  # before dividing by length, giving c(1/3, 1/3, 1) rather than c(0.5, 0.5, 1)
  expect_equal(.get_quantiles(c(1, 1, 2)), c(1 / 3, 1 / 3, 1))
  expect_equal(.get_quantiles(numeric(0)), numeric(0))
})

test_that("partial_apply keeps new arguments when re-wrapping its own partial", {
  f <- function(a, b = 1, c = 2) c(a = a, b = b, c = c)
  p1 <- partial_apply(f, b = 10)
  p2 <- partial_apply(p1, c = 20)
  expect_identical(p2(a = 1), c(a = 1, b = 10, c = 20))
  p3 <- partial_apply(p2, b = 5)
  expect_identical(p3(a = 1), c(a = 1, b = 5, c = 20))

  s3 <- partial_apply(LSI(n_dimensions = 5L), threads = 2L, .missing_args_error = FALSE)
  expect_identical(attr(s3, "fn"), LSI)
  expect_identical(attr(s3, "args")$n_dimensions, 5L)
})
