#' Allow for type checking of either single objects, or a list of objects
#' whether they are of a certain type.  If x is a list, every item is checked to be that certain type.
assert_for <- function(x, type) {
  if (is(x, "list")) {
    for (y in x) assertthat::assert_that(is(y, "type"))
  } else assertthat::assert_that(is(x, "type"))
}
