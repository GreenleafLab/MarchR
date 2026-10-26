.lsi_tail_fixture <- function() {
  set.seed(4242)
  counts <- matrix(rpois(120 * 300, lambda = 2), nrow = 120)
  rownames(counts) <- paste0("f", seq_len(120))
  colnames(counts) <- paste0("c", seq_len(300))
  methods::as(methods::as(counts, "dgCMatrix"), "IterableMatrix")
}

test_that("LSI holds out and re-projects depth outliers on this fixture", {
  mat <- .lsi_tail_fixture()
  expect_match(
    capture_messages(
      LSI(mat, n_dimensions = 10, outlier_quantiles = c(0.05, 0.95),
          drop_zero_cells = FALSE, verbose = TRUE)
    ),
    "projected [0-9]+ depth outliers?", all = FALSE
  )
})
