identity_impute_block <- function(cells) {
  w <- Matrix::Diagonal(length(cells))
  dimnames(w) <- list(cells, cells)
  w
}

test_that("imputation averages by cell identity, not replicate position", {
  mat <- matrix(c(1, 10, 100, 1000), 1,
                dimnames = list("gene", c("A", "B", "C", "D")))
  weights <- list(weights = list(
    list(identity_impute_block(c("A", "B")), identity_impute_block(c("C", "D"))),
    list(identity_impute_block(c("D", "A")), identity_impute_block(c("B", "C")))
  ))
  expect_equal(impute_matrix(mat, weights), mat)
  reordered <- mat[, c("D", "B", "A", "C"), drop = FALSE]
  expect_equal(impute_matrix(reordered, weights), reordered)
  expect_equal(impute_matrix(as(mat, "IterableMatrix"), weights), mat)
})

test_that("imputation respects distinct weight input and output orders", {
  mat <- matrix(c(1, 10), 1, dimnames = list("gene", c("A", "B")))
  w <- matrix(c(0.25, 0.75, 0.75, 0.25), 2,
              dimnames = list(c("B", "A"), c("A", "B")))
  expected <- as.matrix(t(w %*% t(mat))[, colnames(mat), drop = FALSE])
  expect_equal(impute_matrix(mat, list(weights = list(list(w)))), expected)
})

test_that("generated disk-backed imputation weights preserve cell identities", {
  proj <- create_test_linkage_project(n_cells = 24L)
  proj <- add_impute_weights(
    proj, embedding_name = "IterativeLSI", sample_cells = 8L, n_rep = 2L,
    knn_method = BPCells::knn_hnsw(k = 3L), ka = 0L, td = 1L,
    verbose = FALSE
  )
  weights <- get_impute_weights(proj)
  expect_length(weights$weights, 2L)
  expect_s4_class(weights$weights[[1]][[1]], "IterableMatrix")
  mat <- as.matrix(proj$datasets[[1]]$matrices$PeakMatrix)[, 24:1, drop = FALSE]

  # Accumulate independently into named output positions, never by block order.
  expected <- matrix(0, nrow(mat), ncol(mat), dimnames = dimnames(mat))
  for (replicate in weights$weights) {
    for (block in replicate) {
      w <- as.matrix(block)
      for (cell in rownames(w)) {
        expected[, cell] <- expected[, cell] +
          as.vector(mat[, colnames(w), drop = FALSE] %*% w[cell, ]) / 2
      }
    }
  }
  expect_equal(impute_matrix(as(mat, "IterableMatrix"), weights), expected,
               tolerance = 1e-7)
})

test_that("imputation rejects incomplete or ambiguous cell mappings", {
  mat <- matrix(c(1, 10), 1, dimnames = list("gene", c("A", "B")))
  expect_error(impute_matrix(mat, list(weights = list())), "at least one replicate")
  expect_error(impute_matrix(mat, list(weights = list(list()))), "at least one block")
  expect_error(impute_matrix(mat, list(weights = list(list(identity_impute_block("A"))))),
               "every matrix cell exactly once")
  expect_error(impute_matrix(mat, list(weights = list(list(
    identity_impute_block(c("A", "B")), identity_impute_block("A")
  )))), "every matrix cell exactly once")
  expect_error(impute_matrix(mat, list(weights = list(list(identity_impute_block(c("A", "C")))))),
               "not found in matrix")
  w <- identity_impute_block(c("A", "B"))
  rownames(w) <- c("A", "C")
  expect_error(impute_matrix(mat, list(weights = list(list(w)))), "matching, unique")
  colnames(mat) <- c("A", "A")
  expect_error(impute_matrix(mat, list(weights = list(list(w)))), "unique, non-missing")
})
