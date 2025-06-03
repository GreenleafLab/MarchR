# Copyright 2025 BPCellsProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

#' Allow for type checking of either single objects, or a list of objects
#' whether they are of a certain type.  If x is a list, every item is checked to be that certain type.
#' @param x (any) object to check the type of.  If `x` is a vector or list, will check every element inside to compare against
#' `type`.
#' @param type (character) Either a single type, or a vector of types that x can be.
#' @keywords internal
assert_for <- function(x, type) {
  if (inherits(x, "list")) {
    for (y in x) {
      assertthat::assert_that(
        any(purrr::map_vec(type, ~ is(y, .x))),
        msg = sprintf(
          "values must be one of: %s",
          paste0(type, collapse = ', ')
        )
      )
    }
  } else
    assertthat::assert_that(
      any(purrr::map_vec(type, ~ is(x, .x))),
      msg = sprintf("values must be one of: %s", paste0(type, collapse = ', '))
    )
}

#' @export
pretty_print_vector <- function(
  x,
  max_len = 3,
  sep = ", ",
  prefix = "",
  empty = ""
) {
  # Print whole vector if possible, or else
  # print first few, ellipsis, then the last one
  # if x is length 0, just return the empty value
  if (length(x) == 0) {
    return(empty)
  }

  if (length(x) <= max_len) {
    res <- paste0(x, collapse = sep)
  } else {
    res <- paste0(x[seq_len(max_len - 1)], collapse = sep)
    res <- paste0(res, " ... ", x[length(x)], collapse = sep)
  }

  res <- paste0(prefix, res)
  res
}


# Helper function to convert logical/character indexing into numeric indexing
# From BPCells core
selection_index <- function(selection, dim_len, dimnames) {
  if (!rlang::is_missing(selection)) {
    indices <- seq_len(dim_len)
    names(indices) <- dimnames
    if (!is.logical(selection)) assert_distinct(selection, n = 2)
    res <- vctrs::vec_slice(indices, selection)
    names(res) <- NULL
    return(res)
  } else {
    return(rlang::missing_arg())
  }
}
