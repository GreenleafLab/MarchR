#' Create a test matrix with parameterization for vals, dimensions, and row/colnames.
#' @param nrow (numeric) Number of cols
#' @param ncol (numeric) Number of rows
#' @param vals (factor) "range" if wanting 1:(nrow*ncol) as vals.  "pois", if wanting poisson with mean of 1.
#' "norm" if wanting unit norm.
create_small_matrix <- function(
  nrow = 5,
  ncol = 5,
  val_method = c('range', 'pois', 'norm'),
  row_name_prefix = 'feat',
  col_name_prefix = 'cell'
) {
  val_method <- match.arg(val_method)
  if (val_method == 'range') vals <- 1:(nrow * ncol)
  if (val_method == 'pois') vals <- rpois(nrow * ncol, 1)
  if (val_method == 'norm') vals <- rnorm(nrow * ncol)

  mat <- matrix(vals, nrow = nrow, ncol = ncol, dimnames = )
  rownames(mat) <- paste0(row_name_prefix, '_', 1:nrow)
  colnames(mat) <- paste0(col_name_prefix, '_', 1:ncol)
  return(mat %>% as("IterableMatrix"))
}

# Drops timestamps and trailing newlines from captured log lines and masks durations as [Xs].
.strip_log <- function(msgs) {
  msgs <- sub("^[0-9]{4}-[0-9]{2}-[0-9]{2} [0-9:]{8} ", "", sub("\n$", "", msgs))
  gsub("\\[[0-9]+\\.[0-9]s\\]", "[Xs]", msgs)
}
