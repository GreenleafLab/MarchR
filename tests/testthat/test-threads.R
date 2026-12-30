test_that("get_threads() defaults to 1 when unset", {
  withr::local_options(MarchR.threads = NULL)
  expect_identical(get_threads(), 1L)
})

test_that("set_threads() sets the global option and get_threads() reads it back", {
  withr::local_options(MarchR.threads = NULL)
  suppressMessages(set_threads(2, force = TRUE))
  expect_identical(get_threads(), 2L)
  expect_identical(getOption("MarchR.threads"), 2L)
})

test_that("set_threads() returns NULL invisibly", {
  withr::local_options(MarchR.threads = NULL)
  suppressMessages(res <- set_threads(2))
  expect_null(res)
  expect_type(get_threads(), "integer")
})

test_that("get_threads() falls back to 1 for invalid option values", {
  withr::local_options(MarchR.threads = 0)
  expect_identical(get_threads(), 1L)
  withr::local_options(MarchR.threads = "many")
  expect_identical(get_threads(), 1L)
})

test_that("set_threads() never exceeds the machine's cores", {
  withr::local_options(MarchR.threads = NULL)
  suppressMessages(set_threads(1e4))
  expect_lte(get_threads(), parallel::detectCores())
})

test_that("set_threads() defaults to 1", {
  withr::local_options(MarchR.threads = 4L)
  suppressMessages(set_threads())
  expect_identical(get_threads(), 1L)
})

test_that("set_threads() caps at all of a job allocation's cores", {
  skip_on_os("windows")
  skip_if(parallel::detectCores() <= 4)
  withr::local_options(MarchR.threads = NULL)
  local_mocked_bindings(mcaffinity = function(...) 1:4, .package = "parallel")
  suppressMessages(expect_message(set_threads(8), "capping to 4 of the 4 available cores"))
  expect_identical(get_threads(), 4L)
})

test_that("set_threads() leaves two of a whole machine's cores free unless force = TRUE", {
  skip_on_os("windows")
  skip_if(parallel::detectCores() < 4)
  withr::local_options(MarchR.threads = NULL)
  n_cores <- parallel::detectCores()
  local_mocked_bindings(mcaffinity = function(...) NULL, .package = "parallel") # no affinity: whole machine
  suppressMessages(set_threads(n_cores + 10))
  expect_identical(get_threads(), as.integer(n_cores - 2))
  suppressMessages(set_threads(n_cores + 10, force = TRUE))
  expect_identical(get_threads(), as.integer(n_cores + 10))
})

test_that("set_threads() leaves the RNG kind unchanged", {
  old_kind <- RNGkind()
  withr::defer(do.call(RNGkind, as.list(old_kind)))
  withr::local_options(MarchR.threads = NULL)
  suppressMessages(set_threads(2, force = TRUE))
  expect_identical(RNGkind(), old_kind)
})
