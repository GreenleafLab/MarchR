test_that(".get_quantiles matches trunc(rank(v))/length(v) and handles ties", {
  v <- c(0.5, 0.1, 0.9, 0.1)
  expect_equal(.get_quantiles(v), trunc(rank(v)) / length(v))
  # Ties get average ranks (1.5, 1.5, 3), then trunc floors them (1, 1, 3)
  # before dividing by length, giving c(1/3, 1/3, 1) rather than c(0.5, 0.5, 1)
  expect_equal(.get_quantiles(c(1, 1, 2)), c(1 / 3, 1 / 3, 1))
  expect_equal(.get_quantiles(numeric(0)), numeric(0))
})

test_that("partial_apply keeps new arguments when re-wrapping its own partial", {
  f <- function(a, b = 1, c = 2) c(a = a, b = b, c = c)
  p1 <- partial_apply(f, b = 10)
  p2 <- partial_apply(p1, c = 20)
  expect_identical(p2(a = 1), c(a = 1, b = 10, c = 20))
  p3 <- partial_apply(p2, b = 5)
  expect_identical(p3(a = 1), c(a = 1, b = 5, c = 20))

  s3 <- partial_apply(LSI(n_dimensions = 5L), threads = 2L, .missing_args_error = FALSE)
  expect_identical(attr(s3, "fn"), LSI)
  expect_identical(attr(s3, "args")$n_dimensions, 5L)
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
    msgs[2], "^[0-9]{4}-[0-9]{2}-[0-9]{2} [0-9:]{8} Finished \\[[0-9]+\\.[0-9]s\\]\n$", perl = TRUE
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
  expect_type(res$start, "double")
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
  expect_match(capture_messages(LSI(mat, n_dimensions = 5)), "LSI: 200 cells", all = FALSE)
  withr::local_options(MarchR.verbose = FALSE)
  expect_no_message(make_knn_pseudobulks(emb, knn_iteration = 50L, k = 20L))
  expect_match(
    capture_messages(LSI(mat, n_dimensions = 5, verbose = TRUE)), "LSI: 200 cells", all = FALSE
  )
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

test_that("an owner run prints a timestamped setup line, plain steps, and a timestamped finish", {
  widget <- function(verbose = TRUE) {
    .start_log_clock()
    run <- .log_start("Widget", "3 cells")
    .log_step("Counted 3 cells", since = run$start)
    .log_finish(run, "added nothing")
    invisible(NULL)
  }
  msgs <- capture_messages(widget())
  stamp <- "^[0-9]{4}-[0-9]{2}-[0-9]{2} [0-9:]{8} "
  expect_length(msgs, 3)
  expect_match(msgs[c(1, 3)], stamp, perl = TRUE)
  expect_no_match(msgs[2], stamp, perl = TRUE)
  expect_identical(.strip_log(msgs), c(
    "Widget: 3 cells",
    "Counted 3 cells [Xs]",
    "Widget finished [Xs]: added nothing"
  ))
})

test_that("nested runs indent without timestamps; compact and same-title runs log only steps", {
  child <- function(title, compact = FALSE) {
    .start_log_clock()
    run <- .log_start(title, "child setup", compact = compact)
    .log_step("Child step")
    .log_finish(run, "child done")
  }
  parent <- function(title, compact = FALSE, verbose = TRUE) {
    .start_log_clock()
    run <- .log_start("Parent", "parent setup")
    pass <- .log_pass("Iteration 1/1", "Iteration")
    child(title, compact)
    .log_pass_end(pass)
    .log_finish(run, "parent done")
    invisible(NULL)
  }

  msgs <- capture_messages(parent("Child"))
  expect_no_match(msgs[2:6], "^[0-9]{4}-", perl = TRUE)
  expect_identical(.strip_log(msgs), c(
    "Parent: parent setup",
    "[Iteration 1/1]",
    "  Child: child setup",
    "    Child step",
    "  Child finished [Xs]: child done",
    "  Iteration finished [Xs]",
    "Parent finished [Xs]: parent done"
  ))
  steps_only <- c(
    "Parent: parent setup",
    "[Iteration 1/1]",
    "  Child step",
    "  Iteration finished [Xs]",
    "Parent finished [Xs]: parent done"
  )
  expect_identical(.strip_log(capture_messages(parent("Child", compact = TRUE))), steps_only)
  expect_identical(.strip_log(capture_messages(parent("Parent"))), steps_only)
})

test_that("an error inside a nested run restores the indentation", {
  failing <- function() {
    .start_log_clock()
    .log_start("Child", "child setup")
    rlang::abort("boom")
  }
  parent <- function(verbose = TRUE) {
    .start_log_clock()
    run <- .log_start("Parent", "parent setup")
    pass <- .log_pass("Iteration 1/1", "Iteration")
    try(failing(), silent = TRUE)
    open_after <- .log_clock$open
    .log_pass_end(pass)
    .log_step("After the child")
    .log_finish(run, "parent done")
    open_after
  }
  msgs <- capture_messages(open_after <- parent())
  expect_identical(open_after, "Parent")
  expect_identical(.strip_log(msgs), c(
    "Parent: parent setup",
    "[Iteration 1/1]",
    "  Child: child setup",
    "  Iteration finished [Xs]",
    "After the child",
    "Parent finished [Xs]: parent done"
  ))
  expect_null(.log_clock$start)
  expect_identical(.log_clock$depth, 0L)
})

test_that("log durations come from a monotonic clock in seconds", {
  t0 <- steady_clock_seconds_rcpp()
  expect_type(t0, "double")
  expect_gte(steady_clock_seconds_rcpp(), t0)
  expect_match(.log_secs(t0 - 2), "^\\[2\\.[0-9]s\\]$", perl = TRUE)
})

test_that(".log_names shows the first five names and counts the rest", {
  ids <- paste0("C", 1:8)
  expect_identical(.log_names(character(0)), "")
  expect_identical(.log_names(ids[1]), "C1")
  expect_identical(.log_names(ids[1:5]), "C1, C2, C3, C4, C5")
  expect_identical(.log_names(ids[1:6]), "C1, C2, C3, C4, C5, and 1 more")
  expect_identical(.log_names(ids), "C1, C2, C3, C4, C5, and 3 more")
})
