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

.resolve_one_name <- function(selected, available, argument, singular, plural,
                              location = "project or dataset") {
  if (length(selected) > 1L) {
    rlang::abort(sprintf("Can only select one %s at a time.", singular))
  }
  if (!length(available)) {
    rlang::abort(sprintf("No %s found in %s. Please insert %s first.",
                         plural, location, singular))
  }
  if (!length(selected)) {
    if (length(available) > 1L) {
      rlang::abort(sprintf("Multiple %s found in %s. Please specify `%s`.",
                           plural, location, argument))
    }
    return(available[[1]])
  }
  if (!selected %in% available) {
    rlang::abort(sprintf("%s %s not found in %s.",
                         tools::toTitleCase(singular), selected, location))
  }
  selected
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

.log_clock <- list2env(list(depth = 0L, open = character(0)), parent = emptyenv())

# Starts the verbose=True run clock enclosing MarchR function calls.
.start_log_clock <- function(envir = parent.frame()) {
  opt <- getOption("MarchR.verbose")
  if (!is.null(opt) && !rlang::is_bool(opt)) {
    rlang::abort(
      c("`options(MarchR.verbose)` must be TRUE, FALSE, or NULL.", x = paste("Got:", deparse1(opt))),
      call = envir
    )
  }
  if (!is.null(.log_clock$start)) {
    return(invisible())
  }
  exit_expr <- quote(.end_log_run(returnValue(.log_clock), environment()))
  do.call(on.exit, list(exit_expr, add = TRUE), envir = envir)
  .log_clock$start <- steady_clock_seconds_rcpp()
  .log_clock$printed <- FALSE
  .log_clock$owner <- envir
  .log_clock$depth <- 0L
  .log_clock$open <- character(0)
  .log_clock$reported <- FALSE
}

# Clears the run clock. returnValue() gives back .log_clock itself when the run ended in an error.
.end_log_run <- function(returned, envir) {
  start <- .log_clock$start
  .log_clock$start <- NULL
  .log_clock$owner <- NULL
  .log_clock$depth <- 0L
  .log_clock$open <- character(0)
  if (!identical(returned, .log_clock) && isTRUE(.log_clock$printed) &&
      !isTRUE(.log_clock$reported) && isTRUE(get0("verbose", envir = envir, inherits = FALSE))) {
    log_progress(paste("Finished", .log_secs(start)))
  }
}

.log_secs <- function(since) {
  sprintf("[%.1fs]", steady_clock_seconds_rcpp() - since)
}

.log_count <- function(n) formatC(n, format = "f", digits = 0, big.mark = ",")

.log_plural <- function(n, word) paste(.log_count(n), if (isTRUE(n == 1)) word else paste0(word, "s"))

.log_names <- function(x, max = 5L) {
  if (length(x) > max) x <- c(x[seq_len(max)], sprintf("and %s more", .log_count(length(x) - max)))
  paste(x, collapse = ", ")
}

# Only the setup and finished lines of the outermost call carry a timestamp.
.log_line <- function(msg, timestamp = FALSE) {
  if (timestamp) return(log_progress(msg))
  .log_clock$printed <- TRUE
  message(paste0(strrep("  ", .log_clock$depth), msg))
}

# Opens a run's block. A nested run prints untimestamped and indents its contents; a compact run, or
# one nested directly in an open run with the same title, prints nothing and logs only its steps.
.log_start <- function(title, details, compact = FALSE, envir = parent.frame()) {
  owner <- identical(envir, .log_clock$owner) && !length(.log_clock$open)
  merged <- identical(.log_clock$open[length(.log_clock$open)], title)
  shown <- owner || !(compact || merged)
  run <- list(
    title = title, start = steady_clock_seconds_rcpp(), owner = owner, shown = shown,
    depth = .log_clock$depth, open = .log_clock$open
  )
  if (shown) {
    .log_line(paste0(title, ": ", details), timestamp = owner)
    .log_clock$open <- c(.log_clock$open, title)
    if (!owner) .log_clock$depth <- .log_clock$depth + 1L
  }
  restore <- bquote({
    .log_clock$depth <- .(run$depth)
    .log_clock$open <- .(run$open)
  })
  do.call(on.exit, list(restore, add = TRUE, after = FALSE), envir = envir)
  invisible(run)
}

.log_step <- function(msg, since = NULL) {
  .log_line(if (is.null(since)) msg else paste(msg, .log_secs(since)))
}

.log_pass <- function(label, kind) {
  .log_line(paste0("[", label, "]"))
  pass <- list(kind = kind, start = steady_clock_seconds_rcpp(), depth = .log_clock$depth)
  .log_clock$depth <- .log_clock$depth + 1L
  invisible(pass)
}

.log_pass_end <- function(pass) {
  .log_line(paste(pass$kind, "finished", .log_secs(pass$start)))
  .log_clock$depth <- pass$depth
}

.log_finish <- function(run, summary = NULL) {
  if (!run$shown) {
    return(invisible())
  }
  .log_clock$depth <- run$depth
  .log_clock$open <- run$open
  msg <- paste(run$title, "finished", .log_secs(run$start))
  if (!is.null(summary)) msg <- paste0(msg, ": ", summary)
  .log_line(msg, timestamp = run$owner)
  if (run$owner) .log_clock$reported <- TRUE
}

# Messages with header = TRUE is framed by hashmarks.
log_progress <- function(msg, header = FALSE) {
  .log_clock$printed <- TRUE
  msg <- add_timestamp(msg)
  if (header) {
    msg <- paste("###########", msg, "###########", sep = "\n")
  }
  message(msg)
}

########################################################################
# Embedding helpers
########################################################################

#' Row-wise z-score scaling of an embedding matrix
#'
#' For each cell (row), subtracts the mean across dimensions and divides
#' by the standard deviation. This equalizes the contribution of each PC
#' to distance-based operations (KNN, clustering, UMAP).
#' Matches ArchR's \code{.scaleDims()} behavior.
#'
#' @param mat (matrix) Cells x dimensions embedding matrix.
#' @return A matrix of the same dimensions with row-wise z-scores.
#' @keywords internal
#' @noRd
.scale_dims <- function(mat) {
  row_means <- rowMeans(mat)
  row_sds <- apply(mat, 1, stats::sd)
  row_sds[row_sds == 0] <- 1
  (mat - row_means) / row_sds
}

# Rank-based quantile normalization to (0, 1]. Ties are floored (trunc) rather
# than mid-ranked so the mapping is order-stable and reproducible.
# @details Ports ArchR's `.getQuantiles` for the no-padding case (the only case
#   used by the trajectory functions).
# @noRd
.get_quantiles <- function(v) {
  trunc(rank(v)) / length(v)
}

########################################################################
# Assertion helpers from BPCells
########################################################################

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
      call. = FALSE
    )
  }
}


#' @keywords internal
create_s3_partial <- function(generic_name = NULL, ...) {
  # Helper: recursively search for UseMethod("name") in a function body
  find_usemethod_name <- function(expr) {
    if (is.call(expr) && identical(expr[[1]], as.name("UseMethod"))) {
      arg <- expr[[2]]
      if (is.character(arg)) {
        return(arg)
      }
      if (is.symbol(arg)) {
        return(as.character(arg))
      }
      return(NULL)
    }
    if (is.call(expr) || is.pairlist(expr)) {
      for (i in seq_along(expr)) {
        res <- tryCatch(find_usemethod_name(expr[[i]]), error = function(e) {
          NULL
        })
        if (!is.null(res)) return(res)
      }
    }
    NULL
  }

  caller_env <- rlang::caller_env()
  caller_fn <- rlang::caller_fn()
  # Determine the generic name robustly
  if (is.null(generic_name)) {
    generic_name <- tryCatch(
      find_usemethod_name(body(caller_fn)),
      error = function(e) NULL
    )
    # Fallback: caller_call()[[1]] if UseMethod not found, but avoid known traps
    if (is.null(generic_name)) {
      head_sym <- tryCatch(
        as.character(rlang::caller_call()[[1]]),
        error = function(e) NULL
      )
      if (!is.null(head_sym) && !head_sym %in% c("get", "do.call", "(")) {
        generic_name <- head_sym
      }
    }
    if (is.null(generic_name)) generic_name <- ".generic_fn"
  }

  # Capture args from caller if not explicitly supplied to create_s3_partial()
  if (missing(...) || !length(list(...))) {
    fn <- caller_fn
    formal_names <- setdiff(names(formals(fn)), c("x", "..."))
    args <- list()
    for (nm in formal_names) {
      if (!rlang::is_missing(caller_env[[nm]])) {
        args[[nm]] <- caller_env[[nm]]
      }
    }
    # Also capture explicit call args (e.g., normalize_tfidf(scale_factor=...))
    call_args <- as.list(rlang::caller_call())[-1] # drop function name
    call_args <- call_args[!names(call_args) %in% c("x", "...", "")]
    for (nm in names(call_args)) {
      if (!nm %in% names(args)) {
        args[[nm]] <- eval(call_args[[nm]], caller_env)
      }
    }
  } else {
    args <- list(...)
  }

  # Bind the actual function object to the detected name in a child env
  #  This makes printing pretty and avoids global lookup like `get(...)`.
  exec_env <- rlang::env(caller_env)
  exec_env[[generic_name]] <- caller_fn

  # Build the function body to call that binding by name
  fn_call <- as.call(c(
    list(as.name(generic_name)),
    args,
    quote(...)
  ))

  pretty_fn <- eval(
    call("function", as.pairlist(alist(... = )), fn_call),
    exec_env
  )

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

# Pretty string for bpcells_s3_partial; trims defaults; supports nesting of S3 partials
.format_s3_partial_call <- function(f, nested = FALSE) {
  if (!inherits(f, "bpcells_s3_partial")) {
    return(paste(deparse(f, width.cutoff = 60), collapse = ""))
  }

  name <- attr(f, "generic_name", exact = TRUE) %||% "<fn>"
  env <- environment(f)
  base <- if (
    !is.null(env) &&
      !is.null(name) &&
      exists(name, envir = env, inherits = FALSE)
  ) {
    get(name, envir = env, inherits = FALSE)
  } else {
    f
  }
  args <- attr(f, "args")

  # Drop args equal to formals (best-effort)
  fm <- tryCatch(formals(base), error = function(e) NULL)
  if (!is.null(fm) && length(args)) {
    keep <- vapply(
      names(args),
      function(nm) {
        if (!(nm %in% names(fm))) {
          return(TRUE)
        }
        same <- tryCatch(
          {
            dv <- eval(fm[[nm]], envir = baseenv())
            identical(dv, args[[nm]])
          },
          error = function(e) identical(deparse(fm[[nm]]), deparse(args[[nm]]))
        )
        !same
      },
      logical(1)
    )
    args <- args[keep]
  }

  val_str <- function(v) {
    if (inherits(v, "bpcells_s3_partial")) {
      return(.format_s3_partial_call(v, nested = TRUE))
    }
    paste(deparse(v, width.cutoff = 60), collapse = "")
  }
  arg_str <- if (length(args)) {
    paste(
      sprintf("%s = %s", names(args), vapply(args, val_str, "")),
      collapse = ", "
    )
  } else {
    ""
  }
  tail <- if (nested) {
    ""
  } else if (nzchar(arg_str)) {
    ", ..."
  } else {
    "..."
  }
  sprintf("%s(%s%s)", name, arg_str, tail)
}

#' @keywords internal
#' @export
print.bpcells_s3_partial <- function(x, ...) {
  cat(.format_s3_partial_call(x, nested = FALSE), "\n", sep = "")
  invisible(x)
}

# Tiny null-coalescer
`%||%` <- function(a, b) if (!is.null(a)) a else b

#' Create partial function calls (compact)
#' @keywords internal
partial_apply <- function(
  f,
  ...,
  .overwrite = TRUE,
  .missing_args_error = TRUE
) {
  args <- list(...)
  prev_args <- list()
  base_fn <- f
  function_name <- NULL

  if (inherits(f, "bpcells_s3_partial") && !is.null(attr(f, "generic_name", exact = TRUE))) {
    prev_args <- attr(f, "args")
    gen <- attr(f, "generic_name", exact = TRUE)
    env <- environment(f)
    if (!is.null(env) && exists(gen, envir = env, inherits = FALSE)) {
      base_fn <- get(gen, envir = env, inherits = FALSE)
    }
    function_name <- gen
  } else if (inherits(f, "bpcells_partial")) {
    prev_args <- attr(f, "args")
    base_fn <- attr(f, "fn") %||% f
    function_name <- attr(f, "function_name", exact = TRUE)
  } else {
    # plain function: best-effort name
    function_name <- tryCatch(as.character(substitute(f)), error = function(e) {
      NULL
    })
  }

  # merge previous args
  if (length(prev_args)) {
    for (nm in names(prev_args)) {
      if (!(.overwrite && nm %in% names(args))) args[[nm]] <- prev_args[[nm]]
    }
  }

  # validate against formals (if available)
  fm <- tryCatch(formals(base_fn), error = function(e) NULL)
  if (!is.null(fm)) {
    bad <- setdiff(names(args), c(names(fm), "..."))
    if (length(bad)) {
      if (.missing_args_error) {
        stop(
          sprintf(
            "Arguments %s are not in the function signature",
            paste(bad, collapse = ", ")
          ),
          call. = FALSE
        )
      } else {
        args[bad] <- NULL
      }
    }
  }

  pf <- do.call(purrr::partial, c(list(base_fn), args))
  structure(
    pf,
    class = c(
      "bpcells_s3_partial",
      "bpcells_partial",
      "purrr_function_partial",
      "function"
    ),
    args = args,
    fn = base_fn,
    function_name = function_name %||% "<fn>"
  )
}

# Minimal pretty-printer (optional but nice)
#' @keywords internal
#' @export
print.bpcells_partial <- function(x, ...) {
  nm <- attr(x, "function_name") %||% "<fn>"
  args <- attr(x, "args")
  fmt <- function(v) paste(deparse(v, width.cutoff = 60), collapse = "")
  argstr <- if (length(args)) {
    paste(
      sprintf("%s = %s", names(args), vapply(args, fmt, "")),
      collapse = ", "
    )
  } else {
    ""
  }
  cat(sprintf("%s(%s%s)\n", nm, argstr, if (nzchar(argstr)) ", ..." else "..."))
  invisible(x)
}

# Add current timestamp to a character string.
add_timestamp <- function(msg) {
  return(paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S "), msg))
}

#' Create a comprehensive example MarchR project with cell and feature metadata
#'
#' This function creates a complete MarchRProject with multiple datasets,
#' both cell and feature metadata, and genome information. It replicates the
#' structure used in the "Complete project with both cell and feature metadata works" test.
#'
#' @param dir Character string specifying the project directory. Defaults to a temporary directory.
#' @return A MarchRProject object with 3 datasets, cell metadata, feature metadata, and genome information
#' @export
#' @examples
#' # Create an example project
#' proj <- create_example_project()
#' print(proj)
create_example_project <- function(dir = tempdir()) {
  # Create the base project structure using test helper functions
  proj <- .example_project(
    rna_features = 8,
    atac_features = 10,
    include_fragments = TRUE,
    cells = c(12, 8, 15),
    dir = dir
  )

  # Create and add cell metadata for each dataset
  cell_metadata_1 <- data.frame(
    condition = rep(c("control", "treatment"), length.out = 12),
    batch = sample(c("batch1", "batch2", "batch3"), 12, replace = TRUE),
    cell_type = sample(c("T_cell", "B_cell", "NK_cell"), 12, replace = TRUE),
    nUMI = rnorm(12, 5000, 1000),
    percent_mito = runif(12, 0.05, 0.15),
    stringsAsFactors = FALSE
  )
  rownames(cell_metadata_1) <- paste0("cell_1_", 1:12)

  cell_metadata_2 <- data.frame(
    condition = rep(c("control", "treatment"), length.out = 8),
    batch = sample(c("batch1", "batch2"), 8, replace = TRUE),
    cell_type = sample(c("Monocyte", "Dendritic"), 8, replace = TRUE),
    nUMI = rnorm(8, 4500, 800),
    stringsAsFactors = FALSE
  )
  rownames(cell_metadata_2) <- paste0("cell_2_", 1:8)

  cell_metadata_3 <- data.frame(
    condition = rep(c("control", "treatment"), length.out = 15),
    cell_type = sample(c("Fibroblast", "Endothelial"), 15, replace = TRUE),
    stringsAsFactors = FALSE
  )
  rownames(cell_metadata_3) <- paste0("cell_3_", 1:15)

  # Add cell metadata
  proj <- add_cell_metadata(proj, cell_metadata_1, dataset_name = "dataset_1")
  proj <- add_cell_metadata(proj, cell_metadata_2, dataset_name = "dataset_2")
  proj <- add_cell_metadata(proj, cell_metadata_3, dataset_name = "dataset_3")

  # Create feature metadata
  rna_feature_metadata <- data.frame(
    gene_type = sample(
      c("protein_coding", "lncRNA", "miRNA"),
      8,
      replace = TRUE
    ),
    chromosome = sample(c("chr1", "chr2", "chrX", "chr3"), 8, replace = TRUE),
    gene_biotype = sample(c("protein_coding", "antisense"), 8, replace = TRUE),
    strand = sample(c("+", "-"), 8, replace = TRUE),
    stringsAsFactors = FALSE
  )
  rownames(rna_feature_metadata) <- rownames(
    proj$datasets$dataset_1$matrices$RNA
  )

  atac_feature_metadata <- data.frame(
    peak_type = sample(
      c("promoter", "enhancer", "intergenic"),
      10,
      replace = TRUE
    ),
    chromosome = sample(c("chr1", "chr2", "chrX"), 10, replace = TRUE),
    distance_to_tss = sample(c("proximal", "distal"), 10, replace = TRUE),
    peak_score = runif(10, 0.1, 1.0),
    stringsAsFactors = FALSE
  )
  rownames(atac_feature_metadata) <- rownames(
    proj$datasets$dataset_1$matrices$ATAC
  )

  # Add feature metadata
  proj <- add_feature_metadata(proj, rna_feature_metadata, assay_name = "RNA")
  proj <- add_feature_metadata(proj, atac_feature_metadata, assay_name = "ATAC")

  # Add genome information. Match the BPCells `read_ucsc_chrom_sizes()` shape
  # (chr/start/end tibble) so test fixtures and production data share a type.
  proj$genome$chromosome_size <- tibble::tibble(
    chr   = c("chr1", "chr2", "chr3", "chrX"),
    start = 0L,
    end   = c(248956422L, 242193529L, 198295559L, 156040895L)
  )

  return(proj)
}

# Helper function to create the base project structure
.example_project <- function(
  rna_features = 5,
  atac_features = 6,
  include_fragments = FALSE,
  cells = c(5, 6, 5),
  cell_prefix = "cell",
  rna_val_method = "range",
  atac_val_method = "range",
  dir = tempdir()
) {
  project <- MarchRProject(dir = dir)

  for (i in seq_along(cells)) {
    dataset <- .example_dataset(
      rna_features = rna_features,
      atac_features = atac_features,
      include_fragments = include_fragments,
      cells = cells[i],
      cell_prefix = paste0("cell", "_", i),
      rna_val_method = rna_val_method,
      atac_val_method = atac_val_method
    )
    project <- insert_dataset(
      project,
      dataset,
      dataset_name = paste0("dataset_", i)
    )
  }
  return(project)
}

# Helper function to create individual datasets
.example_dataset <- function(
  rna_features = 5,
  atac_features = 6,
  include_fragments = FALSE,
  cells = 5,
  cell_prefix = "cell",
  rna_val_method = "range",
  atac_val_method = "range"
) {
  # Create test matrices
  mat_1 <- .example_matrix(
    rna_features,
    cells,
    row_name_prefix = "gene",
    col_name_prefix = cell_prefix,
    val_method = rna_val_method
  )
  mat_2 <- .example_matrix(
    atac_features,
    cells,
    row_name_prefix = "peak",
    col_name_prefix = cell_prefix,
    val_method = atac_val_method
  )

  # Create a dataset
  dataset <- MarchRDataset()
  dataset <- add_matrix(dataset, mat_1, mat_name = "RNA")
  dataset <- add_matrix(dataset, mat_2, mat_name = "ATAC")

  # Add fragments if requested
  if (include_fragments) {
    cell_acc <- list()
    for (cell_id in seq(cells)) {
      frags <- tibble::tibble(
        chr = "chr1",
        start = seq(1, 50, 4),
        end = start + 2,
        cell_id = paste0(cell_prefix, "_", cell_id)
      )
      cell_acc <- append(cell_acc, list(frags))
    }
    frags <- dplyr::bind_rows(cell_acc) %>% as("IterableFragments")
    dataset <- add_fragments(dataset, frags, "fragments")
    dataset <- align_cells(dataset)
  }
  return(dataset)
}

# Helper function to create matrices
.example_matrix <- function(
  nrow = 5,
  ncol = 5,
  val_method = c("range", "pois", "norm"),
  row_name_prefix = "feat",
  col_name_prefix = "cell"
) {
  val_method <- match.arg(val_method)
  if (val_method == "range") {
    vals <- 1:(nrow * ncol)
  }
  if (val_method == "pois") {
    vals <- rpois(nrow * ncol, 1)
  }
  if (val_method == "norm") {
    vals <- rnorm(nrow * ncol)
  }

  mat <- matrix(vals, nrow = nrow, ncol = ncol)
  rownames(mat) <- paste0(row_name_prefix, "_", 1:nrow)
  colnames(mat) <- paste0(col_name_prefix, "_", 1:ncol)
  return(mat %>% as("IterableMatrix"))
}

# Backward-compatible aliases for the formerly duplicated fixture helpers.
create_test_project_base <- .example_project
create_test_dataset_base <- .example_dataset
create_small_matrix_base <- .example_matrix

########################################################################
# Global thread configuration
########################################################################

#' Set the default number of threads for MarchR functions
#'
#' Stores a session-global thread count that MarchR functions read by default via
#' \code{get_threads()}. Is only applied by default to functions that gain from multi-threading (e.g. svd() in LSI()).
#' Overridden by a function's own \code{threads} argument.
#'
#' @param threads (integer) Thread count. Default 1.
#' @param force (logical) Exceed the cap (a Slurm job's cores, or a machine's minus two). Default FALSE.
#' @return \code{NULL}
#' @export
set_threads <- function(threads = 1L, force = FALSE) {
  assert_for(threads, "numeric")
  assert_for(force, "logical")
  n_machine <- parallel::detectCores()
  n_cores <- if (.Platform$OS.type == "unix") length(parallel::mcaffinity()) else 0L
  if (n_cores == 0L) n_cores <- n_machine
  limit <- max(1L, if (n_cores < n_machine) n_cores else n_cores - 2L)

  if (threads > limit && !force) {
    rlang::inform(sprintf(
      "Requested %d threads; capping to %d of the %d available cores. Set force = TRUE to override.",
      as.integer(threads), limit, n_cores
    ))
    threads <- limit
  }

  threads <- max(1L, as.integer(round(threads)))
  options(MarchR.threads = threads)
  rlang::inform(sprintf("Set default MarchR threads to %d.", threads))
}

#' Get the default number of threads for MarchR functions
#'
#' @return (integer) The session-global thread count, or 1 if unset.
#' @details Reads the \code{MarchR.threads} option set by \code{set_threads()}.
#'   Returns \code{1L} when unset.
#' @export
get_threads <- function() {
  t <- getOption("MarchR.threads")
  if (is.null(t) || !is.numeric(t) || t < 1) 1L else as.integer(t)
}

# Resolve a per-call `threads` override, where NULL means "no override".
# `warn_as` names a function that do not gain from multi-threading (sends warning message)
.resolve_threads <- function(threads, default = get_threads(), warn_as = NULL) {
  if (is.null(threads)) {
    return(as.integer(default))
  }
  assert_is_wholenumber(threads)
  threads <- as.integer(threads)
  if (!is.null(warn_as) && threads > 1L) {
    rlang::warn(sprintf(
      "%s does not benefit from multiple threads; running with threads = %d as requested.",
      warn_as, threads
    ))
  }
  threads
}
