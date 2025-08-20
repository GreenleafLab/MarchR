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
print.bpcells_s3_partial <- function(x, ...) {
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
  proj <- create_test_project_base(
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
  rownames(rna_feature_metadata) <- rownames(proj$datasets$dataset_1$matrices$RNA)
  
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
  rownames(atac_feature_metadata) <- rownames(proj$datasets$dataset_1$matrices$ATAC)
  
  # Add feature metadata
  proj <- add_feature_metadata(proj, rna_feature_metadata, assay_name = "RNA")
  proj <- add_feature_metadata(proj, atac_feature_metadata, assay_name = "ATAC")
  
  # Add genome information
  proj$genome$chromosome_size <- c(
    chr1 = 248956422,
    chr2 = 242193529,
    chr3 = 198295559,
    chrX = 156040895
  )
  
  return(proj)
}

# Helper function to create the base project structure
create_test_project_base <- function(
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
    dataset <- create_test_dataset_base(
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
create_test_dataset_base <- function(
  rna_features = 5,
  atac_features = 6,
  include_fragments = FALSE,
  cells = 5,
  cell_prefix = "cell",
  rna_val_method = "range",
  atac_val_method = "range"
) {
  # Create test matrices
  mat_1 <- create_small_matrix_base(
    rna_features,
    cells,
    row_name_prefix = "gene",
    col_name_prefix = cell_prefix,
    val_method = rna_val_method
  )
  mat_2 <- create_small_matrix_base(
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
  }
  return(dataset)
}

# Helper function to create matrices
create_small_matrix_base <- function(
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
