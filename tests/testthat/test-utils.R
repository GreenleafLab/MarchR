# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

test_that(".get_quantiles matches trunc(rank(v))/length(v) and handles ties", {
  v <- c(0.5, 0.1, 0.9, 0.1)
  expect_equal(.get_quantiles(v), trunc(rank(v)) / length(v))
  # Ties get average ranks (1.5, 1.5, 3), then trunc floors them (1, 1, 3)
  # before dividing by length, giving c(1/3, 1/3, 1) rather than c(0.5, 0.5, 1)
  expect_equal(.get_quantiles(c(1, 1, 2)), c(1 / 3, 1 / 3, 1))
  expect_equal(.get_quantiles(numeric(0)), numeric(0))
})
