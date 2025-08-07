# Copyright 2025 MarchRProjects contributors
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
  } else {
    assertthat::assert_that(
      any(purrr::map_vec(type, ~ is(x, .x))),
      msg = sprintf("values must be one of: %s", paste0(type, collapse = ', '))
    )
  }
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
    if (!is.logical(selection)) {
      assert_distinct(selection, n = 2)
    }
    res <- vctrs::vec_slice(indices, selection)
    names(res) <- NULL
    return(res)
  } else {
    return(rlang::missing_arg())
  }
}

#################
# Assertion helpers from BPCells
#################

argument_name <- function(arg, n) {
  arg_name <- substitute(arg)
  for (f in seq_len(n)) {
    arg_name <- do.call(substitute, list(arg_name, parent.frame(f)))
  }
  arg_name <- deparse(arg_name)
  return(arg_name)
}

pretty_error <- function(arg, msg, n) {
  arg_name <- argument_name(arg, n + 1)

  fn_name <- rlang::call_name(sys.call(-(1 + n)))

  trace <- paste0(
    format(rlang::trace_back(bottom = parent.frame(n))),
    collapse = "\n"
  )

  message <- sprintf(
    "In function %s: \"%s\" %s\n%s",
    fn_name,
    arg_name,
    msg,
    trace
  )

  stop(message, call. = FALSE)
}

assert_distinct <- function(vector, n = 1) {
  if (anyDuplicated(vector)) {
    pretty_error(vector, "must not have duplicated values", n)
  }
}

assert_greater_than_zero <- function(vector, n = 1) {
  assert_is_numeric(vector, n + 1)
  if (any(vector <= 0)) pretty_error(vector, "must be greater than zero", n)
}
assert_is_numeric <- function(x, n = 1) {
  if (!is.numeric(x)) pretty_error(x, "must be numeric", n)
}

assert_is_character <- function(x, n = 1) {
  if (!is.character(x)) pretty_error(x, "must be a character vector", n)
}

assert_len <- function(x, len, n = 1) {
  if (length(x) != len) pretty_error(x, sprintf("must have length %s", len), n)
}

assert_is_wholenumber <- function(x, n = 1) {
  assert_is_numeric(x, n + 1)
  # Taken from documentation for is.integer
  if (any(abs(x - round(x)) >= .Machine$double.eps^0.5)) {
    pretty_error(x, "must be a whole number", n)
  }
}
assert_is_mat <- function(object, n = 1) {
  # matrices have length set to row*col instead of being 1, so we need to check dim as well
  if (!canCoerce(object, "IterableMatrix")) {
    pretty_error(
      object,
      "must either be an IterableMatrix or coercible to an IterableMatrix",
      n
    )
  }
}
assert_true <- function(expr, n = 1) {
  if (!expr) pretty_error(expr, "is not true", n)
}

assert_has_names <- function(x, names, n = 1) {
  if (!all(names %in% names(x))) {
    pretty_error(
      x,
      sprintf("is missing names: %s", toString(setdiff(names, names(x)))),
      n
    )
  }
}

assert_not_na <- function(x, n = 1) {
  if (anyNA(x)) pretty_error(x, "has NA entries", n)
}

assert_not_null <- function(x, n = 1) {
  if (is.null(x)) pretty_error(x, "is NULL", n)
}

normalize_length <- function(x, len, n = 1) {
  if (length(x) == 1) {
    return(rep(x, len))
  }
  assert_len(x, len, n + 1)
  return(x)
}

assert_has_package <- function(packages, n = 1) {
  missing <- c()
  for (p in packages) {
    if (!requireNamespace(p, quietly = TRUE)) {
      missing <- c(missing, p)
    }
  }
  if (length(missing) > 0) {
    stop(
      sprintf("Missing required package(s): %s", toString(missing)),
      .call = FALSE
    )
  }
}


#' @keywords internal
make_s3_partial <- function(generic_name = NULL, ...) {
  # Detect generic name if not passed
  if (is.null(generic_name)) {
    generic_name <- as.character(rlang::caller_call()[[1]])
  }

  # Capture args from caller if not explicitly passed to make_s3_partial
  if (missing(...) || !length(list(...))) {
    env <- rlang::caller_env()
    fn <- rlang::caller_fn()

    # Get everything from caller formals except x and ...
    formal_names <- setdiff(names(formals(fn)), c("x", "..."))
    args <- list()
    for (nm in formal_names) {
      if (!rlang::is_missing(env[[nm]])) {
        args[[nm]] <- env[[nm]]
      }
    }

    # Capture any extra arguments passed in the call
    call_args <- as.list(rlang::caller_call())[-1] # remove function name
    call_args <- call_args[!names(call_args) %in% c("x", "...", "")]
    for (nm in names(call_args)) {
      if (!nm %in% names(args)) {
        args[[nm]] <- eval(call_args[[nm]], env)
      }
    }
  } else {
    args <- list(...)
  }

  # Build the pretty call
  fn_call <- as.call(c(
    list(as.name(generic_name)),
    args,
    quote(...)
  ))

  # Create the function with pretty body
  pretty_fn <- eval(call("function", as.pairlist(alist(... = )), fn_call))

  structure(
    pretty_fn,
    class = c(
      "bpcells_s3_partial",
      "bpcells_partial",
      "purrr_function_partial",
      "function"
    ),
    args = args,
    generic_name = generic_name
  )
}
#' @keywords internal
#' @export
print.bpcells_partial <- function(x, ...) {
  # Keep a copy of attributes in case you want them restored after printing
  saved_attrs <- attributes(x)

  # Strip all attributes (including class)
  attributes(x) <- NULL

  # Now it's a plain function with no extra attrs
  print(x, ...)
  # Restore attributes invisibly
  attributes(x) <- saved_attrs
  invisible(x)
}
