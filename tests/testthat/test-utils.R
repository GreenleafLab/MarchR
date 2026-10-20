test_that(".get_quantiles matches trunc(rank(v))/length(v) and handles ties", {
  v <- c(0.5, 0.1, 0.9, 0.1)
  expect_equal(.get_quantiles(v), trunc(rank(v)) / length(v))
  # Ties get average ranks (1.5, 1.5, 3), then trunc floors them (1, 1, 3)
  # before dividing by length, giving c(1/3, 1/3, 1) rather than c(0.5, 0.5, 1)
  expect_equal(.get_quantiles(c(1, 1, 2)), c(1 / 3, 1 / 3, 1))
  expect_equal(.get_quantiles(numeric(0)), numeric(0))
})

test_that("log_progress prints a timestamp and the message", {
  expect_null(.log_clock$start)
  msgs <- capture_messages(log_progress("Computing LSI"))
  expect_match(msgs, "^[0-9]{4}-[0-9]{2}-[0-9]{2} [0-9:]{8} Computing LSI\n$", perl = TRUE)
})

test_that("messages inside a run carry only a timestamp", {
  run <- function() {
    .start_log_clock()
    log_progress("Calling peaks...")
  }
  msgs <- capture_messages(run())
  expect_match(msgs, "^[0-9]{4}-[0-9]{2}-[0-9]{2} [0-9:]{8} Calling peaks\\.\\.\\.\n$", perl = TRUE)
})

test_that("a verbose run that printed something reports its total time on a normal return", {
  run <- function(verbose, say = TRUE, fail = FALSE) {
    .start_log_clock()
    if (say) log_progress("Working")
    if (fail) rlang::abort("boom")
    invisible(NULL)
  }
  outer <- function(verbose) {
    .start_log_clock()
    run(verbose = TRUE)
  }

  msgs <- capture_messages(run(verbose = TRUE))
  expect_length(msgs, 2)
  expect_match(
    msgs[2], "^[0-9]{4}-[0-9]{2}-[0-9]{2} [0-9:]{8} Finished \\([0-9]+\\.[0-9]s\\)\n$", perl = TRUE
  )
  expect_length(capture_messages(run(verbose = FALSE)), 1)
  expect_length(capture_messages(run(verbose = TRUE, say = FALSE)), 0)
  expect_length(capture_messages(try(run(verbose = TRUE, fail = TRUE), silent = TRUE)), 1)
  expect_length(capture_messages(outer(verbose = TRUE)), 2)
  expect_length(capture_messages(outer(verbose = FALSE)), 1)
  expect_null(.log_clock$start)
})

test_that("nested calls share one run clock that is cleared on return and on error", {
  inner <- function() {
    .start_log_clock()
    .log_clock$start
  }
  outer <- function() {
    .start_log_clock()
    list(start = .log_clock$start, inner_start = inner(), after_inner = .log_clock$start)
  }
  res <- outer()
  expect_s3_class(res$start, "POSIXct")
  expect_identical(res$inner_start, res$start)
  expect_identical(res$after_inner, res$start)
  expect_null(.log_clock$start)

  failing <- function() {
    .start_log_clock()
    stopifnot(!is.null(.log_clock$start))
    rlang::abort("boom")
  }
  expect_error(failing(), "boom")
  expect_null(.log_clock$start)
})

test_that("log_progress header = TRUE frames a message", {
  msgs <- capture_messages(log_progress("Running LSI (1 of 2)", header = TRUE))
  expect_match(msgs, "^###########\n[^\n]+ Running LSI \\(1 of 2\\)\n###########\n$", perl = TRUE)
})

test_that("the MarchR.verbose option overrides function defaults in both directions", {
  set.seed(1)
  counts <- matrix(rpois(100 * 200, lambda = 2), nrow = 100,
                   dimnames = list(paste0("f", 1:100), paste0("c", 1:200)))
  mat <- methods::as(methods::as(counts, "dgCMatrix"), "IterableMatrix")
  emb <- matrix(rnorm(200 * 5), nrow = 200, dimnames = list(paste0("cell_", 1:200), NULL))

  withr::local_options(MarchR.verbose = TRUE)
  expect_match(capture_messages(LSI(mat, n_dimensions = 5)), "Starting LSI", all = FALSE)
  withr::local_options(MarchR.verbose = FALSE)
  expect_no_message(make_knn_pseudobulks(emb, knn_iteration = 50L, k = 20L))
  expect_match(capture_messages(LSI(mat, n_dimensions = 5, verbose = TRUE)), "Starting LSI", all = FALSE)
})

test_that("an invalid MarchR.verbose option is rejected when a run starts", {
  starts_run <- function() .start_log_clock()
  withr::local_options(MarchR.verbose = 1)
  expect_error(starts_run(), "MarchR.verbose")
  expect_error(make_knn_pseudobulks(matrix(0, 2, 2)), "MarchR.verbose")
  expect_null(.log_clock$start)
  withr::local_options(MarchR.verbose = TRUE)
  expect_no_error(starts_run())
  withr::local_options(MarchR.verbose = NULL)
  expect_no_error(starts_run())
  expect_null(.log_clock$start)
})
