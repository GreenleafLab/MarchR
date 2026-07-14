# Copyright 2025 MarchR contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

test_that("get_threads() defaults to 1 when unset", {
  withr::local_options(MarchR.threads = NULL)
  expect_identical(get_threads(), 1L)
})

test_that("set_threads() sets the global option and get_threads() reads it back", {
  withr::local_options(MarchR.threads = NULL)
  suppressMessages(set_threads(2))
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

test_that("set_threads() caps at detectCores() - 2 unless force = TRUE", {
  skip_if(parallel::detectCores() < 4)
  withr::local_options(MarchR.threads = NULL)
  n_cores <- parallel::detectCores()
  suppressMessages(set_threads(n_cores + 10))
  expect_identical(get_threads(), as.integer(n_cores - 2))
  suppressMessages(set_threads(n_cores + 10, force = TRUE))
  expect_identical(get_threads(), as.integer(n_cores + 10))
})

test_that("set_threads() > 1 switches to parallel-safe RNG", {
  skip_if(parallel::detectCores() < 4)
  old_kind <- RNGkind()
  withr::defer(do.call(RNGkind, as.list(old_kind)))
  withr::local_options(MarchR.threads = NULL)
  suppressMessages(set_threads(2))
  expect_identical(RNGkind()[1], "L'Ecuyer-CMRG")
})
