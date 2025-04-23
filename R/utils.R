# Copyright 2025 BPCellsProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

#' Allow for type checking of either single objects, or a list of objects
#' whether they are of a certain type.  If x is a list, every item is checked to be that certain type.
assert_for <- function(x, type) {
  if (is(x, "list")) {
    for (y in x) assertthat::assert_that(is(y, "type"))
  } else assertthat::assert_that(is(x, "type"))
}
