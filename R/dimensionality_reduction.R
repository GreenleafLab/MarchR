########################################################################
# DimReduction Class Definition
########################################################################

#' Barebones definition of a DimReduction class.
#'
#' Represents a latent space output of a matrix after a transformation function, with any required information to reproject other inputs using this object.
#' Child classes should implement a `project` method to allow for the projection of other matrices using
#' the fitted transformation object.
#' @rdname DimReduction
#' @field fitted_params (list) A list of parameters used for the transformation of a matrix.  This should include all necessary information to project new data with the same features.
#' @field feature_names (character) The names of the features that this DimReduction object was fit on.  Matrices to be projected should have the same feature names.
#' @return - `DimReduction()`: DimReduction object.
#' @export
DimReduction <- function(
  fitted_params = list(),
  feature_names = character(0),
  ...
) {
  assertthat::assert_that(class(fitted_params) == "list")
  assert_for(feature_names, "character")
  structure(
    list(
      fitted_params = fitted_params,
      feature_names = feature_names,
      ...
    ),
    class = "DimReduction"
  )
}

#' @export
print.DimReduction <- function(x, ...) {
  cat(sprintf("Fitted <%s> dimensionality reduction\n\n", class(x)[1]))

  # Print feature info
  cat("Number of features:", length(x$feature_names), "\n")
  cat("Input feature names:", pretty_print_vector(x$feature_names), "\n")

  n_dims <- x$fitted_params$n_dimensions %||% NA_integer_
  if (!is.na(n_dims)) {
    cat(sprintf(
      "Number of recorded embedding dimensions: %s\n",
      n_dims
    ))
  }

  # Print param info
  cat(
    "fitted_params: ",
    stringr::str_wrap(
      paste(names(x$fitted_params), collapse = ", "),
      exdent = 2,
      width = 60
    ),
    "\n"
  )
}


#' @rdname DimReduction
#' @param (IterableMatrix) Input matrix of shape `(features x cells)`.
#' @param x DimReduction object.
#' @return - `project()`: IterableMatrix object of the projected data.
#' @details
#' `project()`: Perform a dimensionality reduction on a matrix using a pre-fit DimReduction object.
#'
#' DimReduction subclasses should use the `project` method on new data with the same features, to project into the same latent space.
#' All required information to run a projection should be held in `x$fitted_params`, including pertinent parameters when constructing the DimReduction subclass object.
#'
#' If there are no rownames, assume that the matrix is in the same order as the original matrix, assuming that they have the same number of features.
#' If there are rownames, reorder the matrix to match the order of the original matrix
#' @inheritParams DimReduction
#' @export
project <- function(x, mat, ...) {
  UseMethod("project")
}
#' @export
project.default <- function(x, mat, ...) {
  rlang::abort(
    "project method not implemented for objects that are not a fitted DimReduction"
  )
}

########################################################################
# Shared DimReduction helpers
########################################################################

########################################################################
# Helper function for adding DimReduction results as assays
########################################################################

#' Add DimReduction embeddings as assays to datasets
#'
#' @param x (MarchRProject) MarchRProject object
#' @param cell_embeddings (IterableMatrix, dgCMatrix, matrix) Matrix of embeddings of shape `(cells x n_dimensions)`
#' @param dataset_names (character) Names of datasets to add assays to
#' @param assay_name (character) Name of the original assay used for dimensionality reduction
#' @param output_assay_name (character) Name for the new assay containing embeddings
#' @param overwrite (logical) Whether to overwrite existing assays
#' @return Modified MarchRProject object
#' @keywords internal
add_dimred_embeddings_as_assays <- function(
  x,
  cell_embeddings,
  dataset_names,
  assay_name,
  output_assay_name,
  overwrite = FALSE
) {
  assert_is_mat(cell_embeddings)
  cell_embeddings <- as.matrix(cell_embeddings)
  # Get number of columns per dataset
  ncol_per_dataset <- purrr::map(
    x$datasets[dataset_names],
    ~ ncol(.x[[assay_name, ]])
  )

  # Split embeddings back to individual datasets and add as assays
  for (i in seq_along(dataset_names)) {
    dataset_name <- dataset_names[i]
    ncols <- ncol_per_dataset[[i]]
    start_col <- if (i == 1) 1 else sum(unlist(ncol_per_dataset[1:(i - 1)])) + 1
    end_col <- start_col + ncols - 1

    # Extract embeddings for this dataset and transpose to (features x cells) format
    res_mat <- t(cell_embeddings[
      start_col:end_col,
      ,
      drop = FALSE
    ]) %>%
      as("IterableMatrix")

    # Set row names as dimension names
    rownames(res_mat) <- paste0("dim_", seq_len(nrow(res_mat)))

    # Add to project
    x <- add_matrix(
      x,
      res_mat,
      mat_name = output_assay_name,
      dataset_name = dataset_name,
      overwrite = overwrite
    )
  }

  return(x)
}


########################################################################
# DimReduction Project Methods
########################################################################

#' MarchRProject DimReduction methods
#'
#' Functions for managing DimReduction objects within a MarchRProject.
#' These methods allow you to add, retrieve, remove, and project DimReductions.
#'
#' @param x (MarchRProject) MarchRProject object
#' @param dim_reduction (DimReduction) DimReduction object to add
#' @param dim_reduction_name (character) Name of the DimReduction
#' @param overwrite (logical) If `TRUE`, overwrites existing DimReduction/assay with the same name
#' @param assay_name (character) Name of the assay to project
#' @param dataset_names (character) Names of the datasets to project
#' @param output_assay_name (character) Name to store the projected results as a new assay
#' @param ... Additional arguments passed to the project method
#'
#' @name marchRproject-dimreduction-methods
NULL

#' @keywords internal
#' @export
dim_reduction_names <- function(x) {
  UseMethod("dim_reduction_names")
}

#' @describeIn marchRproject-dimreduction-methods Get DimReduction names from a MarchRProject
#' @export
dim_reduction_names.MarchRProject <- function(x) {
  names(x$dim_reductions)
}

#' @keywords internal
#' @export
get_dim_reduction <- function(x, dim_reduction_name) {
  UseMethod("get_dim_reduction")
}

#' @describeIn marchRproject-dimreduction-methods Get a DimReduction from a MarchRProject
#' @export
get_dim_reduction.MarchRProject <- function(x, dim_reduction_name) {
  if (!dim_reduction_name %in% names(x$dim_reductions)) {
    rlang::abort(sprintf(
      "DimReduction '%s' not found. Available: %s",
      dim_reduction_name,
      paste(names(x$dim_reductions), collapse = ", ")
    ))
  }
  x$dim_reductions[[dim_reduction_name]]
}

#' @keywords internal
#' @export
add_dim_reduction <- function(
  x,
  dim_reduction,
  dim_reduction_name,
  overwrite = FALSE
) {
  UseMethod("add_dim_reduction")
}

#' @describeIn marchRproject-dimreduction-methods Add a DimReduction to a MarchRProject
#' @export
add_dim_reduction.MarchRProject <- function(
  x,
  dim_reduction,
  dim_reduction_name,
  overwrite = FALSE
) {
  assert_for(dim_reduction, "DimReduction")

  if (!overwrite && dim_reduction_name %in% names(x$dim_reductions)) {
    rlang::abort(sprintf(
      "DimReduction '%s' already exists. Use overwrite = TRUE to replace it.",
      dim_reduction_name
    ))
  }

  x$dim_reductions[[dim_reduction_name]] <- dim_reduction
  return(x)
}

#' @keywords internal
#' @export
remove_dim_reduction <- function(x, dim_reduction_name) {
  UseMethod("remove_dim_reduction")
}

#' @describeIn marchRproject-dimreduction-methods Remove a DimReduction from a MarchRProject
#' @export
remove_dim_reduction.MarchRProject <- function(x, dim_reduction_name) {
  if (!dim_reduction_name %in% names(x$dim_reductions)) {
    rlang::abort(sprintf(
      "DimReduction '%s' not found. Available: %s",
      dim_reduction_name,
      paste(names(x$dim_reductions), collapse = ", ")
    ))
  }

  x$dim_reductions[[dim_reduction_name]] <- NULL
  return(x)
}

#' @keywords internal
#' @export
project_dim_reduction <- function(
  x,
  dim_reduction_name,
  assay_name = character(0),
  dataset_names = character(0),
  output_assay_name,
  overwrite = FALSE,
  ...
) {
  UseMethod("project_dim_reduction")
}

#' @describeIn marchRproject-dimreduction-methods Project data using a stored DimReduction
#' @export
project_dim_reduction.MarchRProject <- function(
  x,
  dim_reduction_name,
  assay_name = character(0),
  dataset_names = character(0),
  output_assay_name = dim_reduction_name,
  overwrite = FALSE,
  ...
) {
  # Get the DimReduction object
  dim_reduction <- get_dim_reduction(x, dim_reduction_name)

  # Set defaults for assay and dataset names
  dataset_names <- select_dataset_names(x, dataset_names)
  assay_name <- select_assay_name(x, assay_name)

  # Get matrices from specified datasets
  input_matrices <- x[[assay_name, dataset_names]]

  # Project each matrix and store results
  res_dim_reduction <- project(dim_reduction, input_matrices)

  ncol_per_dataset <- purrr::map(
    x$datasets[dataset_names],
    ~ ncol(.x[[assay_name, ]])
  )
  end_col <- 0
  for (i in seq_along(dataset_names)) {
    dataset_name <- dataset_names[i]
    ncols <- ncol_per_dataset[[i]]
    start_col <- if (i == 1) 1 else end_col + 1
    end_col <- start_col + ncols - 1
    res_mat <- t(res_dim_reduction[
      start_col:end_col,
      ,
      drop = FALSE
    ]) %>%
      as("IterableMatrix")
    rownames(res_mat) <- paste0(
      "dim",
      "_",
      seq_len(nrow(res_mat))
    )
    x <- add_matrix(
      x,
      res_mat,
      mat_name = output_assay_name,
      dataset_name = dataset_name,
      overwrite = overwrite
    )
  }
  return(x)
}


########################################################################
# Harmony Integration
########################################################################

#' Run Harmony on dimensionality reductions
#'
#' Provides a wrapper around `harmony::RunHarmony()` that harmonizes
#' existing embedding matrices using either a metadata column or an explicit
#' vector of group assignments.
#'
#' @param x (matrix; IterableMatrix; dgCMatrix; MarchRDataset; MarchRProject)
#'   Object containing embeddings to harmonize.
#' @param group_by (character) Name of the metadata column describing group
#'   assignments. Provide only one of `group_by` or `group_values`.
#' @param group_values (vector) Group assignments for each cell. When unnamed,
#'   values are matched to the order of the embeddings.
#' @param ... Additional arguments forwarded to `harmony::RunHarmony()`.
#'
#' @return For matrix-like inputs, a harmonized matrix. For dataset and project
#'   inputs, the updated object with a harmonized assay.
#'
#' @export
run_harmony <- function(x, ...) {
  UseMethod("run_harmony")
}

#' @rdname run_harmony
#' @export
run_harmony.matrix <- function(
  x,
  group_values,
  #vars_use = "harmony_group",
  ...
) {
  assert_has_package("harmony")
  assert_not_null(group_values)

  embeddings <- as.matrix(x)
  cell_names <- colnames(embeddings)
  if (is.null(cell_names)) {
    stop("Embeddings must have colnames corresponding to cell identifiers.")
  }
  n_cells <- length(cell_names)
  if (!is.null(names(group_values))) {
    group_values <- group_values[cell_names]
  }
  assert_len(group_values, n_cells)
  if (anyNA(group_values)) {
    stop("Group assignments contain NA values after alignment.")
  }

  cell_matrix <- t(embeddings)
  meta_data <- data.frame(
    group_values,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  colnames(meta_data) <- "harmony_group"
  rownames(meta_data) <- cell_names

  harmony_res <- harmony::RunHarmony(
    data_mat = cell_matrix,
    meta_data = meta_data,
    vars_use = colnames(meta_data),
    return_object = FALSE,
    ...
  )

  if (!inherits(harmony_res, "matrix")) {
    stop("Expected Harmony to return a matrix of harmonized embeddings.")
  }
  rownames(harmony_res) <- cell_names
  harmonized <- t(harmony_res)
  if (!is.null(rownames(embeddings))) {
    rownames(harmonized) <- rownames(embeddings)
  }
  colnames(harmonized) <- cell_names
  harmonized
}

#' @rdname run_harmony
#' @export
run_harmony.dgCMatrix <- function(x, ...) {
  run_harmony.matrix(as.matrix(x), ...)
}

#' @rdname run_harmony
#' @export
run_harmony.IterableMatrix <- function(x, ...) {
  run_harmony.matrix(as.matrix(x), ...)
}

#' @rdname run_harmony
#' @param assay_name (character) Name of the assay containing the embeddings to
#'   harmonize. When omitted, defaults to the first assay on the dataset.
#' @param output_assay_name (character) Name for the harmonized assay to create
#'   or overwrite inside the dataset.
#' @export
run_harmony.MarchRDataset <- function(
  x,
  group_by = character(0),
  group_values = NULL,
  assay_name = character(0),
  output_assay_name = "Harmony",
  ...
) {
  assay_name <- select_assay_name(x, assay_name)
  embeddings <- as.matrix(x[[assay_name, ]])
  groups <- resolve_harmony_groups(
    x,
    colnames(embeddings),
    group_by = group_by,
    group_values = group_values
  )
  harmonized <- run_harmony.matrix(
    embeddings,
    group_values = groups,
    ...
  )
  harmonized_assay <- as(harmonized, "IterableMatrix")
  rownames(harmonized_assay) <- rownames(embeddings)
  colnames(harmonized_assay) <- colnames(embeddings)
  x <- add_matrix(
    x,
    harmonized_assay,
    mat_name = output_assay_name,
    overwrite = TRUE
  )
  return(x)
}

#' @rdname run_harmony
#' @param dataset_names (character) Subset of project datasets to harmonize. When
#'   empty, all datasets in the project are used.
#' @param assay_name (character) Name of the assay containing the embeddings to
#'   harmonize. Defaults to the first assay shared across the selected datasets.
#' @param output_assay_name (character) Name for the harmonized assay to create
#'   or overwrite within each selected dataset.
#' @export
run_harmony.MarchRProject <- function(
  x,
  group_by = character(0),
  group_values = NULL,
  dataset_names = character(0),
  assay_name = character(0),
  output_assay_name = "Harmony",
  ...
) {
  assert_is_character(dataset_names)
  dataset_names <- select_dataset_names(x, dataset_names)
  assay_name <- select_assay_name(x, assay_name)
  embeddings <- as.matrix(x[[assay_name, dataset_names]])
  groups <- resolve_harmony_groups(
    x,
    colnames(embeddings),
    group_by = group_by,
    group_values = group_values
  )
  harmonized <- run_harmony.matrix(
    embeddings,
    group_values = groups,
    ...
  )
  x <- add_dimred_embeddings_as_assays(
    x,
    t(harmonized),
    dataset_names = dataset_names,
    assay_name = assay_name,
    output_assay_name = output_assay_name,
    overwrite = TRUE
  )
  x
}

resolve_dim_reduction_input <- function(...) {
  stop(
    "DimReduction inputs are no longer supported for run_harmony().",
    call. = FALSE
  )
}

#' Resolve Harmony grouping inputs
#'
#' Aligns group annotations with the embedding matrix by either pulling values
#' from project metadata or validating a user-supplied vector.
#'
#' @param x (MarchRDataset or MarchRProject) Object containing the metadata used
#'   to assign Harmony groups.
#' @param cell_ids (character) Cell identifiers taken from the embeddings that
#'   must receive group assignments.
#' @param group_by (character) Optional metadata column name (length 1) to map
#'   onto Harmony groups.
#' @param group_values (vector) Optional named or unnamed vector of group
#'   assignments supplied directly by the caller.
#' @return (vector) Named group assignments ordered to match `cell_ids`.
#' @keywords internal
resolve_harmony_groups <- function(
  x,
  cell_ids,
  group_by,
  group_values
) {
  if (is.null(cell_ids)) {
    stop("Embeddings must have rownames corresponding to cell identifiers.")
  }
  using_column <- length(group_by) > 0
  using_vector <- !is.null(group_values)
  if (using_column && using_vector) {
    stop("Provide only one of group_by or group_values.")
  }
  if (!using_column && !using_vector) {
    stop("Provide either group_by or group_values.")
  }

  if (using_column) {
    assert_len(group_by, 1)
    column <- group_by[1]
    values <- extract_metadata_column(x, column)
  } else {
    values <- group_values
  }

  if (!is.null(names(values))) {
    missing <- setdiff(cell_ids, names(values))
    if (length(missing) > 0) {
      stop(
        sprintf(
          "Group assignments missing for cells: %s",
          pretty_print_vector(missing)
        )
      )
    }
    values <- values[cell_ids]
  } else {
    assert_len(values, length(cell_ids))
    names(values) <- cell_ids
  }
  values
}

#' Extract a metadata column across datasets
#'
#' Retrieves a metadata column from a dataset or project, coercing factor values
#' to character and ensuring the result is named by cell identifiers.
#'
#' @param x (MarchRDataset or MarchRProject) Object providing cell metadata.
#' @param column (character) Metadata column name to extract.
#' @return (vector) Named column values concatenated across all relevant cells.
#' @keywords internal
extract_metadata_column <- function(x, column) {
  if (inherits(x, "MarchRDataset")) {
    metadata <- get_cell_metadata(x)
    if (is.null(metadata)) {
      stop("Dataset does not contain cell metadata.")
    }
    if (!column %in% colnames(metadata)) {
      stop(sprintf("Metadata column '%s' not found in dataset.", column))
    }
    values <- metadata[[column]]
    if (is.factor(values)) {
      values <- as.character(values)
    }
    names(values) <- rownames(metadata)
    if (is.null(names(values))) {
      names(values) <- cell_names(x)
    }
    return(values)
  }
  if (inherits(x, "MarchRProject")) {
    values <- vector("list", length(x$datasets))
    for (i in seq_along(x$datasets)) {
      dataset <- x$datasets[[i]]
      metadata <- get_cell_metadata(dataset)
      if (is.null(metadata)) {
        stop("One or more datasets do not contain cell metadata.")
      }
      if (!column %in% colnames(metadata)) {
        stop(sprintf(
          "Metadata column '%s' not found across all datasets.",
          column
        ))
      }
      column_values <- metadata[[column]]
      if (is.factor(column_values)) {
        column_values <- as.character(column_values)
      }
      names(column_values) <- rownames(metadata)
      if (is.null(names(column_values))) {
        names(column_values) <- cell_names(dataset)
      }
      values[[i]] <- column_values
    }
    return(do.call(c, values))
  }
  stop("Unsupported object type for metadata extraction.")
}

########################################################################
# LSI Implementation
########################################################################

# Resolve the bundle of preset-controlled defaults. Explicit args passed to
# IterativeLSI take precedence over these (see .default resolution).
.resolve_lsi_preset <- function(preset) {
  switch(
    preset,
    marchr = list(total_features = Inf, sample_cells_pre = Inf),
    archr = list(total_features = 500000, sample_cells_pre = 10000),
    rlang::abort(sprintf("Unknown LSI preset '%s'.", preset))
  )
}

# Draw a reproducible subsample of cell names for pre-iteration LSI.
.draw_lsi_subsample <- function(cell_names, n, sample_group = NULL, seed) {
  if (!is.finite(n) || n >= length(cell_names)) {
    return(cell_names)
  }
  old_seed <- if (exists(".Random.seed", globalenv(), inherits = FALSE)) {
    get(".Random.seed", globalenv(), inherits = FALSE)
  } else {
    NULL
  }
  on.exit({
    if (is.null(old_seed)) {
      suppressWarnings(rm(".Random.seed", envir = globalenv(), inherits = FALSE))
    } else {
      assign(".Random.seed", old_seed, envir = globalenv(), inherits = FALSE)
    }
  }, add = TRUE)
  set.seed(seed)

  if (is.null(sample_group)) {
    return(sort(sample(cell_names, n)))
  }

  # Allocate ceiling(n * group_fraction) per group.
  idx_by_group <- split(seq_along(cell_names), sample_group)
  total <- length(cell_names)
  picked <- integer(0)
  for (g in names(idx_by_group)) {
    gi <- idx_by_group[[g]]
    take <- min(length(gi), ceiling(n * length(gi) / total))
    picked <- c(picked, if (take >= length(gi)) gi else sample(gi, take))
  }
  if (length(picked) > n) picked <- sample(picked, n)
  sort(cell_names[picked])
}

#' Perform latent semantic indexing (LSI) on a matrix.
#'
#' Given a `(features x cells)` counts matrix, perform LSI, which sequentially executes TF-IDF normalization and SVD to create a latent-space representation
#' of shape `(cells, retained dimensions)`.
#' Returns both the fitted-cell embeddings and a reusable `DimReduction` object for projecting new matrices with the same features.
#' @rdname LSI
#' @param x (IterableMatrix; `MarchR::MarchRDataset`, or `MarchR::MarchRProject`) Input to apply LSI to.
#'
#' If Matrix-like, counts matrix with dimensions `(features x cells)`.
#'
#' If `MarchRDataset` or `MarchRProject`, objects with a matrix assay.
#' @param n_dimensions (integer) Number of dimensions to keep during PCA.
#' @param corr_cutoff (numeric) Numeric filter for the correlation of a PC to the sequencing depth.  If the PC has a correlation that is greater or equal to
#' the corr_cutoff, it will be excluded from the final PCA matrix.
#' @param scale_factor (numeric) Scaling factor to multiply matrix by during tf-idf normalization.
#' @param lsi_method (integer or character) TF-IDF normalization method:
#'   - `1` or `"tf-logidf"`: Term frequency multiplied by log(inverse document frequency) - (Adapted from Cusanovich et al. 2018)
#'   - `2` or `"log(tf-idf)"`: Log of (term frequency x inverse document frequency) - Default (Stuart et al. 2019)
#'   - `3` or `"logtf-logidf"`: Log(term frequency) multiplied by log(inverse document frequency)
#'   - `4` or `"logtf-idf"`: Log(term frequency) multiplied by inverse document frequency
#' @param binarize (logical) If TRUE, binarize the input matrix before running LSI. Default is FALSE.
#' @param depth (numeric vector or NULL) Per-cell fragment counts for depth correlation filtering.
#'   The MarchRProject method extracts \code{nFrags} from fragment QC. Default NULL uses raw column sums.
#' @param outlier_quantiles (numeric vector or NULL) Quantile bounds for filtering extreme cells
#'   before SVD. Default \code{c(0.02, 0.98)}. NULL to disable.
#' @param drop_zero_cells (logical) Drop cells with 0 counts in the selected features (warns)
#'   before LSI; FALSE retains them with depth floored to 1. Default TRUE.
#' @param threads (integer) Number of threads to use.
#' @returns
#' A list with the following items:
#' - `cell_embeddings`: The projected data as a matrix of shape `(cells, n_dimensions)`
#' - `dim_reduction`: An object of class `c("LSI", "DimReduction")` with the following attributes:
#'   - `fitted_params`: A named list of the parameters used for LSI, including the following:
#'     - `scale_factor`: The scale factor used for tf-idf normalization
#'     - `feature_means`: The means of the features used for normalization
#'     - `pcs_to_keep`: The PCs that were kept after filtering by correlation to sequencing depth
#'     - `feature_loadings`: SVD component with dimension `(n_variable_features, n_dimensions)` used to linearly transform input data into cell embeddings
#'     - `n_dimensions`: The number of dimensions in the cell embeddings
#'   - `feature_names`: The names of the features in the matrix
#' @details Compute LSI through first doing a specified tf-idf transform, z-score normalization, then PCA.
#'
#' Running on a 2600 cell dataset with 50000 peaks and 4 threads, as an example:
#' - 17.1 MB memory usage, 25.1 seconds runtime
#' @examples
## Prep data
#' nrows <- 50
#' ncols <- 1000
#' mat <- matrix(1:(nrows*ncols), nrow = nrows) %>% as("IterableMatrix")
#' rownames(mat) <- paste0("feat", seq(nrows))
#' colnames(mat) <- paste0("cell", seq(ncols))
#'
#'
#' ######################################################################
#' ## LSI() example
#' ######################################################################
#' lsi_result <- LSI(mat, n_dimensions = 10)
#' lsi_result
#'
#'
#' @seealso `project()` `DimReduction()` `normalize_tfidf()` `normalize_log()` `svds()`
#' @name LSI
NULL


#' @export
#' @noRd
LSI <- function(
  x,
  n_dimensions = 50L,
  corr_cutoff = 1,
  scale_factor = 1e4,
  lsi_method = 2,
  binarize = FALSE,
  depth = NULL,
  outlier_quantiles = c(0.02, 0.98),
  drop_zero_cells = TRUE,
  threads = get_threads(),
  verbose = FALSE,
  ...
) {
  if (rlang::is_missing(x)) {
    return(create_s3_partial())
  }
  UseMethod("LSI")
}

#' @rdname LSI
#' @export
LSI.default <- function(
  x,
  n_dimensions = 50L,
  corr_cutoff = 1,
  scale_factor = 1e4,
  lsi_method = 2,
  binarize = FALSE,
  depth = NULL,
  outlier_quantiles = c(0.02, 0.98),
  drop_zero_cells = TRUE,
  threads = get_threads(),
  verbose = FALSE
) {
  assert_is_mat(x)
  assert_is_wholenumber(n_dimensions)
  assert_len(n_dimensions, 1)
  assert_greater_than_zero(n_dimensions)

  assert_true(n_dimensions < min(ncol(x), nrow(x)))
  assert_true((corr_cutoff >= 0) && (corr_cutoff <= 1))
  assert_is_wholenumber(threads)

  if (binarize) {
    x <- binarize(x)
  }

  if (verbose) {
    log_progress("Starting LSI")
  }
  original_x <- if (!is.null(outlier_quantiles)) x else NULL

  mat_stats <- matrix_stats(x, row_stats = "mean", col_stats = "mean", threads = threads)
  read_depth <- mat_stats$col_stats["mean", ] * nrow(x)

  # Filter outlier cells before SVD
  zero_cells <- which(read_depth == 0)
  if (length(zero_cells) > 0) {
    if (drop_zero_cells) {
      rlang::warn(sprintf(
        "Dropping %d of %d cells with 0 counts in the selected features before LSI.",
        length(zero_cells), ncol(x)
      ))
      x <- x[, -zero_cells]
      if (!is.null(original_x)) original_x <- x
      mat_stats <- matrix_stats(x, row_stats = "mean", col_stats = "mean",
                                threads = threads)
      read_depth <- mat_stats$col_stats["mean", ] * nrow(x)
    } else {
      read_depth[zero_cells] <- 1
    }
  }

  # Outlier cells: held out of the SVD and reprojected afterward.
  outlier_cells <- character(0)
  if (!is.null(outlier_quantiles)) {
    q_bounds <- quantile(read_depth, probs = outlier_quantiles)
    outlier_idx <- which(read_depth <= q_bounds[1] | read_depth >= q_bounds[2])
    if (length(outlier_idx) > 0) {
      if (verbose) {
        log_progress(sprintf(
          "Filtering %d outlier cells (colSum quantiles %.2f-%.2f) before SVD",
          length(outlier_idx), outlier_quantiles[1], outlier_quantiles[2]
        ))
      }
      outlier_cells <- colnames(x)[outlier_idx]
      x <- x[, -outlier_idx]
      mat_stats <- matrix_stats(x, row_stats = "mean", col_stats = "mean",
                                threads = threads)
      read_depth <- mat_stats$col_stats["mean", ] * nrow(x)
    }
  }

  zero_feats <- mat_stats$row_stats["mean", ] == 0
  if (any(zero_feats)) {
    x <- x[!zero_feats, ]
    mat_stats$row_stats <- mat_stats$row_stats[, !zero_feats, drop = FALSE]
  }

  # Normalization
  if (verbose) {
    log_progress("Normalizing matrix")
  }
  mat <- normalize_tfidf(
    x = x,
    feature_means = mat_stats$row_stats["mean", ],
    scale_factor = scale_factor,
    lsi_method = lsi_method,
    threads = threads
  )
  # Save to prevent repeating queued calculations during SVD

  temp_mat_dir <- tempfile("mat")
  mat <- write_matrix_dir(
    convert_matrix_type(mat, type = "float"),
    temp_mat_dir,
    compress = TRUE
  )
  on.exit(unlink(temp_mat_dir, recursive = TRUE, expand = FALSE))
  # Run pca
  if (verbose) {
    log_progress("Calculating SVD")
  }
  svd_attr <- svds(mat, k = n_dimensions, threads = threads)
  pca_res <- svd_attr$v %*% diag(svd_attr$d)
  rownames(pca_res) <- colnames(mat)

  # Filter out PCs that are highly correlated with sequencing depth
  if (!is.null(depth)) {
    depth_signal <- log10(depth[colnames(mat)] + 1)
  } else {
    depth_signal <- read_depth
  }
  pca_corrs <- abs(cor(depth_signal, pca_res))
  pca_feats_to_keep <- which(pca_corrs < corr_cutoff)
  if (length(pca_feats_to_keep) != n_dimensions) {
    if (verbose) {
      log_progress(sprintf(
        "Dropping PCs %s due to high correlation with sequencing depth",
        paste(setdiff(1:n_dimensions, pca_feats_to_keep), collapse = ", ")
      ))
    }
    pca_res <- pca_res[, pca_feats_to_keep, drop = FALSE]
  }
  fitted_params <- list(
    scale_factor = scale_factor,
    lsi_method = lsi_method,
    feature_means = mat_stats$row_stats["mean", ],
    pcs_to_keep = pca_feats_to_keep,
    feature_loadings = svd_attr$u,
    n_dimensions = ncol(pca_res),
    depth_correlations = as.numeric(pca_corrs[pca_feats_to_keep])
  )
  dim_reduction <- DimReduction(
    fitted_params = fitted_params,
    feature_names = rownames(x)
  )
  class(dim_reduction) <- c("LSI", class(dim_reduction))

  # Re-project outlier cells that were excluded from SVD
  if (length(outlier_cells) > 0) {
    if (verbose) log_progress("Re-projecting outlier cells into LSI space")
    outlier_proj <- project.LSI(dim_reduction, original_x[, outlier_cells],
                                threads = threads,
                                drop_zero_cells = drop_zero_cells)
    pca_res <- rbind(pca_res, outlier_proj)
    # Restore original cell order
    all_cells <- colnames(original_x)
    cell_order <- match(all_cells, rownames(pca_res))
    assertthat::assert_that(
      !anyNA(cell_order),
      msg = "Outlier re-projection lost cells - all original cells must be present"
    )
    pca_res <- pca_res[cell_order, , drop = FALSE]
  }

  return(list(
    cell_embeddings = pca_res,
    dim_reduction = dim_reduction
  ))
}


#' @inheritParams apply_to_assay.MarchRProject
#' @param dim_reduction_name (character) Name to store the DimReduction result. Defaults to "LSI".
#' @param overwrite (logical) If `TRUE`, overwrites existing DimReduction with the same name.
#' @rdname LSI
#' @export
LSI.MarchRProject <- function(
  x,
  assay_name = character(0),
  dataset_names = character(0),
  output_assay_name = "LSI",
  dim_reduction_name = "LSI",
  n_dimensions = 50L,
  corr_cutoff = 1,
  scale_factor = 1e4,
  lsi_method = 2,
  depth = NULL,
  outlier_quantiles = c(0.02, 0.98),
  drop_zero_cells = TRUE,
  overwrite = FALSE,
  threads = get_threads(),
  verbose = FALSE
) {
  assert_is_character(dataset_names)
  dataset_names <- select_dataset_names(x, dataset_names)
  assay_name <- select_assay_name(x, assay_name)

  # Extract nFrags from fragment QC for depth correlation filtering
  if (is.null(depth)) {
    qc_list <- lapply(dataset_names, function(dname) {
      qc <- tryCatch(
        get_fragment_qc(x, dataset_name = dname),
        error = function(e) NULL
      )
      if (!is.null(qc) && "nFrags" %in% colnames(qc)) qc else NULL
    })
    qc_list <- Filter(Negate(is.null), qc_list)
    if (length(qc_list) > 0) {
      qc_all <- do.call(rbind, qc_list)
      depth <- stats::setNames(qc_all$nFrags, qc_all$cellName)
    }
  }

  # Get matrices from all specified datasets
  input_mat <- x[[assay_name, dataset_names]]
  lsi_results <- LSI.default(
    input_mat,
    n_dimensions = n_dimensions,
    corr_cutoff = corr_cutoff,
    scale_factor = scale_factor,
    lsi_method = lsi_method,
    depth = depth,
    outlier_quantiles = outlier_quantiles,
    drop_zero_cells = drop_zero_cells,
    threads = threads,
    verbose = verbose
  )

  # Store DimReduction in project
  x <- add_dim_reduction(
    x,
    lsi_results$dim_reduction,
    dim_reduction_name = dim_reduction_name,
    overwrite = overwrite
  )

  # Add embeddings as assays to datasets
  x <- add_dimred_embeddings_as_assays(
    x,
    lsi_results$cell_embeddings,
    dataset_names,
    assay_name,
    output_assay_name,
    overwrite = overwrite
  )
  return(x)
}

#' @rdname LSI
#' @return
#' `project()` A matrix of projected data with shape
#' `(ncol(mat), n_dimensions)`.
#' @inheritParams project
#' @examples
#' #######################################################################
#' ## project(<LSI>) example
#' #######################################################################
#' dim(project(lsi_result$dim_reduction, mat))
#'
#' @export
project.LSI <- function(x, mat, threads = get_threads(), drop_zero_cells = TRUE, ...) {
  assert_is_mat(mat)

  fitted_params <- x$fitted_params
  if (!is.null(rownames(mat)) && !is.null(x$feature_names)) {
    assert_true(all(x$feature_names %in% rownames(mat)))
    mat <- mat[x$feature_names, ]
  }
  assert_true(nrow(mat) == nrow(fitted_params$feature_loadings))
  # Filter zero-count cells before tf-idf normalization (matches ArchR keep0lsi=FALSE default).
  # Simulated doublets can have zero column sums after feature subsetting, causing division by
  # zero (0 * Inf = NaN) in tf-idf, which propagates as NA through the projection.
  if (drop_zero_cells) {
    col_sums <- matrix_stats(mat, col_stats = "mean", threads = threads)$col_stats["mean", ] * nrow(mat)
    zero_cols <- which(col_sums == 0)
    if (length(zero_cols) > 0) {
      warning(sprintf(
        "Filtering %d of %d cells used for LSI projection since 0 reads were found in the selected features.",
        length(zero_cols), ncol(mat)
      ))
      mat <- mat[, -zero_cols]
    }
  }
  mat <- normalize_tfidf(
    mat,
    feature_means = fitted_params$feature_means,
    scale_factor = fitted_params$scale_factor,
    lsi_method = fitted_params$lsi_method,
    threads = threads
  )

  # Flush to disk to avoid re-evaluating the lazy TF-IDF chain per column during %*%
  temp_mat_dir <- tempfile("mat")
  mat <- write_matrix_dir(
    convert_matrix_type(mat, type = "float"),
    temp_mat_dir,
    compress = TRUE
  )
  on.exit(unlink(temp_mat_dir, recursive = TRUE, expand = FALSE), add = TRUE)

  feature_loadings <- fitted_params$feature_loadings
  res <- t(mat) %*% feature_loadings
  if (length(fitted_params$pcs_to_keep) != ncol(res)) {
    res <- res[, fitted_params$pcs_to_keep, drop = FALSE]
  }

  return(res)
}

#' @export
project_test <- function(mat, ...) {
  t(mat)
}


#' Run Iterative LSI on a matrix.
#'
#' Given a `(features x cells)` counts matrix, perform IterativeLSI to create cell embeddings with shape `(cells, retained dimensions)`.
#' This uses the method described in [ArchR](https://doi.org/10.1038/s41588-021-00790-6) (Granja et al. 2021).
#' The returned fitted `dim_reduction` component can project matrices with the same features into the fitted latent space.
#' @rdname IterativeLSI
#' @param mat (IterableMatrix) Counts matrix of shape `(features x cells)`.
#' @param preset (character) "marchr" (default, current behavior) or "archr" (addIterativeLSI
#'   parity). Sets defaults for `total_features`; explicit args override. Default "marchr".
#' @param n_iterations (int) The number of LSI iterations to perform.
#' @param first_selection (character) Feature selection strategy for the first iteration:
#'   `"top"` (default) selects the top `num_feats` features by total accessibility, removing
#'   the top 0.5\% universal-open outliers. Recommended for ATAC data (TileMatrix/PeakMatrix).
#'   `"var"` uses `feature_selection_method` for iteration 1 as well, which may be preferable
#'   for RNA data.
#' @param feature_selection_method (function) Method to use for selecting features in iterations 2+.
#'   In iteration 1, this is only used when `first_selection = "var"`.
#'   Current builtin options are `select_features_variance`, `select_features_dispersion`, `select_features_mean`, `select_features_binned_dispersion`
#' @param total_features (numeric or NULL) Cap on the feature pool used for the iterations 2+
#'   pseudobulk re-selection, keeping the `total_features` most accessible features by
#'   `feature_means` before pseudobulking. Default `NULL` resolves from `preset` (`Inf` for
#'   "marchr", uses every feature; `500000` for "archr").
#' @param binarize (logical) If `TRUE` (the default), binarize the input
#'   accessibility matrix before running each LSI iteration.
#' @param scale_dims (logical) Whether to apply row-wise z-score scaling to
#'   the LSI embedding. When \code{TRUE} (default, matching ArchR), each cell's
#'   coordinates are z-scored across dimensions so no single PC dominates
#'   distance-based operations. Applied both during intermediate clustering
#'   (affecting feature selection) and to the final stored embeddings.
#' @param cluster_method (function) Method to use for clustering the post-SVD matrix.
#'   Default uses \code{cluster_cells_graph(knn_method = knn_hnsw(k = 20L),
#'   knn_to_graph_method = knn_to_snn_graph, cluster_graph_method =
#'   cluster_graph_leiden(resolution = 2))}, matching ArchR's internal clustering
#'   (SNN graph, k=20 from Seurat's FindNeighbors default, resolution=2 from
#'   ArchR's \code{clusterParams}). Users can override with partial application,
#'   e.g. \code{cluster_cells_graph(cluster_graph_method =
#'   cluster_graph_louvain(resolution = 0.5))}.
#' @param n_dimensions (integer) Number of SVD dimensions to compute per
#'   iteration. Default 30.
#' @param max_clusters (integer) Maximum clusters per iteration. If exceeded,
#'   clusters are merged via hierarchical clustering on centroids. Default is
#'   \code{6L}, matching ArchR's \code{clusterParams$maxClusters}. Set to
#'   \code{NULL} to disable.
#' @param depth (numeric vector or NULL) Per-cell fragment counts used for
#'   depth-correlation filtering after transformation with
#'   `log10(depth + 1)`. The MarchRProject method uses `nFrags` from fragment
#'   QC when available. If `NULL`, matrix column sums are used.
#' @param outlier_quantiles (numeric vector or NULL) Lower and upper
#'   column-sum quantiles used to exclude extreme cells while fitting each SVD.
#'   Excluded cells are projected back into the fitted space. Default
#'   `c(0.02, 0.98)`; set to `NULL` to disable.
#' @param sample_cells_pre (numeric) Pre-iteration subsample size; Inf disables (full cells).
#'   NULL resolves from the preset ("marchr" is Inf, "archr" is 10000). Default NULL.
#' @param sample_group (vector or NULL) Optional per-cell grouping for subsampling,
#'   in matrix-column order; the project method fills it from per-cell dataset membership. NULL
#'   uses uniform sampling. Default NULL.
#' @param seed (numeric) Seed for the subsample draw (only for this subsample). Default 1.
#' @param drop_zero_cells (logical) Passed to `LSI()`; drop 0-count cells before LSI. Default TRUE.
#' @param threads (integer) Number of threads to use.  Also gets passed down into `feature_selection_method` and `cluster_method`
#' @param verbose (logical) Print progress messages.
#' @param ... Additional arguments passed to methods.
#' @return
#' For a matrix input, `IterativeLSI()` returns a named list with two elements:
#' - `cell_embeddings`: Matrix `(cells, retained dimensions)` containing the final iteration embeddings.
#' - `dim_reduction`: DimReduction object of class `c("IterativeLSI", "DimReduction")` whose `fitted_params` include:
#'    - `lsi_method`: The method used for LSI
#'    - `feature_selection_method`: The method used for selecting features
#'    - `cluster_method`: The method used for clustering
#'    - `feature_means`: The means of the features used for tf-idf normalization
#'    - `iterations`: The number of LSI iterations ran
#'    - `iter_info`: A tibble of iteration info with rows as iterations. Columns include the following:
#'        - `iteration`: The iteration number
#'        - `feature_names`: The names of the features used for the iteration
#'        - `feature_loadings`: SVD component `u` with dimension `(n_dimensions, n_variable_features)`
#'        - `pcs_to_keep`: The PCs that were kept after filtering by correlation to sequencing depth
#'        - `clusters`: The clusters for the iteration.  This is blank for the first iteration
#'
#' For a MarchRProject input, the modified project is returned with the fitted
#' reduction in `dim_reductions` and cell embeddings stored as assays.
#' @details
#' The Iterative LSI method is as follows:
#' - First iteration:
#'    - Select features using `first_selection` strategy: `"top"` uses
#'      \code{\link{select_features_top}} (accessibility-based), `"var"` uses
#'      `feature_selection_method`
#'    - Perform LSI on the selected features
#'    - If `n_iterations` is 1, return the projected data from the first LSI fit
#'    - Else, cluster the LSI results using `cluster_method`
#' - For each subsequent iteration:
#'    - Pseudobulk the clusters from the previous iteration, log-normalize the
#'      pseudo-bulk matrix, then select features using `feature_selection_method`
#'    - Perform LSI on the selected features
#'    - If this is the final iteration, return the projected data from this LSI fit
#'    - Else, cluster the LSI results using `cluster_method`
#'
#' Remaining differences compared to the ArchR implementation:
#' - ArchR calculates LSI during non-terminal iterations using a default
#'   subset of 10000 cells to prevent a memory bottleneck, which BPCells does
#'   not encounter even with a non-subsetted matrix. When `sample_cells_pre`
#'   is finite, non-terminal iterations fit LSI on a subsample of that many
#'   cells (drawn per iteration) and the final iteration fits on all cells;
#'   when `sample_cells_pre = Inf` (the MarchR default) every iteration uses
#'   all cells.
#' - ArchR defaults to using Seurat clustering, which utilizes the Louvain
#'   algorithm (See \code{Seurat::FindClusters()}). In contrast,
#'   \code{IterativeLSI()} utilizes Leiden, which should provide similar
#'   clustering results while being faster.
#' - ArchR also plots and calculates a UMAP of every iteration's
#'   dimensionality reduction. While this is not implemented in
#'   \code{IterativeLSI()}, one can use the \code{project()} method with the
#'   \code{iteration} argument set to the desired iteration to get projected
#'   data. This can then be fed into \code{uwot::umap()}.
#' - ArchR filters out PCs with a correlation to sequencing depth greater
#'   than 0.75. \code{corr_cutoff} defaults to 0.75 in
#'   \code{IterativeLSI()}.
#' - MarchR excludes cells at the requested `outlier_quantiles` while fitting
#'   each SVD, then projects those cells back into the fitted latent space.
#' - For MarchRProject inputs with fragment QC, depth correlation uses
#'   `log10(nFrags + 1)`, matching ArchR. For direct matrix inputs without a
#'   supplied `depth`, MarchR instead uses raw matrix column sums.
#' - `preset = "archr"` reproduces ArchR's \code{addIterativeLSI} first-iteration removal
#'   basis and the \code{totalFeatures} pseudobulk pool cap by resolving `total_features`
#'   to `500000` (any explicit `total_features` argument still overrides the preset).
#'
#' @seealso `LSI()` `DimReduction()` `BPCells::svds()`
#' `BPCells::cluster_cells_graph()` `select_features_top()` `select_features_variance()`
#' `select_features_dispersion()` `select_features_mean()` `select_features_binned_dispersion()`
#' @inheritParams LSI
#' @examples
#' \dontrun{
#' ## Prep data
#' nrows <- 500
#' ncols <- 10000
#' mat <- matrix(1:(nrows*ncols), nrow = nrows) %>% as("IterableMatrix")
#' rownames(mat) <- paste0("feat", seq(nrows))
#' colnames(mat) <- paste0("cell", seq(ncols))
#'
#' ########################################################################
#' ## IterativeLSI() example
#' ########################################################################
#' lsi_result <- IterativeLSI(mat, n_dimensions = 5)
#' lsi_result$cell_embeddings
#' lsi_result$dim_reduction
#'
#' ## Can customize parameters using partialization
#' lsi_result <- IterativeLSI(
#'   mat,
#'   n_dimensions = 10,
#'   feature_selection_method = select_features_variance(
#'     num_feats = 0.5,
#'     normalize_method = normalize_tfidf(scale_factor = 5000)
#'   ),
#'   cluster_method = cluster_cells_graph(
#'     cluster_graph_method = cluster_graph_louvain(resolution = 0.5),
#'     knn_to_graph_method = knn_to_snn_graph
#'   )
#' )
#' }
#'
#' @name IterativeLSI
NULL

#' Fused pseudobulk + variance feature selection for IterativeLSI
#'
#' Reproduces the output of
#' `select_features_variance(pseudobulk_matrix(x, clustering_res), normalize_method = normalize_log(scale_factor))`
#' without ever holding the full `(features x clusters)` pseudobulk as one dense matrix.
#' Per-cluster sequencing depth is computed from a single direct pass over `x`, then the
#' pseudobulk is built and log-normalized one row block at a time so only one block is
#' dense in memory at once; each block's per-feature variance is folded into the running
#' score vector before the block is discarded.
#' @param x (IterableMatrix) Counts matrix with dimensions `(features x cells)`.
#' @param clustering_res (factor/character) Cluster assignment per cell, length `ncol(x)`.
#' @param num_feats (numeric) Number of features to mark as highly_variable. Default `25000L`.
#' @param scale_factor (numeric) Scale factor applied during log-normalization. Default `1e4`.
#' @param threads (integer) Number of threads to use for the direct-pass matrix stats.
#' @param block_size (integer) Number of feature rows processed per block. Default `2e5`.
#' @return Tibble with columns `feature`, `score`, `highly_variable`, matching
#'   `select_features_variance()`'s output shape.
#' @keywords internal
#' @noRd
.fused_pseudobulk_var_features <- function(
  x,
  clustering_res,
  num_feats = 25000L,
  scale_factor = 1e4,
  threads = get_threads(),
  block_size = 2e5
) {
  cell_groups <- droplevels(as.factor(clustering_res))
  n_clusters <- nlevels(cell_groups)
  n_feats <- nrow(x)
  if (num_feats < 1 && num_feats > 0) {
    num_feats <- floor(n_feats * num_feats)
  }
  num_feats <- min(max(num_feats, 0), n_feats)

  membership <- Matrix::sparseMatrix(
    i = seq_along(cell_groups),
    j = as.integer(cell_groups),
    x = 1,
    dims = c(ncol(x), n_clusters)
  )

  # Per-cluster sequencing depth from one direct pass over x: this is the sum of
  # per-cell total counts within each cluster, equal to what normalize_log would
  # compute from the full pseudobulk's column means, without building it.
  cell_depth <- matrix_stats(x, col_stats = "mean", threads = threads)$col_stats["mean", ] *
    n_feats
  cluster_depth <- as.numeric(tapply(cell_depth, cell_groups, sum))

  score <- numeric(n_feats)
  block_starts <- seq(1, n_feats, by = block_size)
  for (block_start in block_starts) {
    block_end <- min(block_start + block_size - 1, n_feats)
    idx <- block_start:block_end
    pseudobulk_block <- as.matrix(x[idx, ] %*% membership)
    normalized_block <- log1p(sweep(pseudobulk_block, 2, cluster_depth, "/") * scale_factor)
    block_means <- rowMeans(normalized_block)
    score[idx] <- rowSums((normalized_block - block_means)^2) / (n_clusters - 1)
  }

  features_df <- tibble::tibble(
    feature = rownames(x),
    score = score
  ) %>%
    dplyr::mutate(
      highly_variable = dplyr::row_number(dplyr::desc(score)) <= num_feats
    )
  return(features_df)
}

#' Persist a streamed IterativeLSI pseudobulk matrix
#'
#' Uses BPCells' native pseudobulk kernel on chunks aligned with the input storage
#' order. Column-major inputs are split by cluster and row-major inputs by feature
#' rows, so each source storage unit is consumed once while the dense working
#' result remains bounded. Persisted chunks are combined lazily for downstream
#' feature selection.
#' @param x (`IterableMatrix`) Counts matrix with dimensions `(features x cells)`.
#' @param groups Cluster assignment per cell.
#' @param feature_indices Optional rows of `x` to include.
#' @param integer_sums Whether sums are provably safe to store as `uint32_t`.
#' @param temp_parent Parent directory for temporary BPCells storage.
#' @param threads Number of threads for the native pseudobulk kernel.
#' @param row_block_size Maximum feature rows per row-major chunk.
#' @return A list containing the disk-backed chunked `matrix` and its owning
#'   `path` vector.
#' @keywords internal
#' @noRd
.write_streamed_pseudobulk <- function(
  x,
  groups,
  feature_indices = NULL,
  integer_sums = FALSE,
  temp_parent = tempdir(),
  threads = get_threads(),
  row_block_size = 2e5
) {
  if (!methods::is(x, "IterableMatrix")) {
    rlang::abort("`x` must be a BPCells IterableMatrix.")
  }
  if (length(groups) != ncol(x)) {
    rlang::abort("`groups` must have one cluster assignment per column of `x`.")
  }
  if (anyNA(groups)) {
    rlang::abort("`groups` cannot contain missing cluster assignments.")
  }
  if (!is.logical(integer_sums) || length(integer_sums) != 1L || is.na(integer_sums)) {
    rlang::abort("`integer_sums` must be TRUE or FALSE.")
  }
  if (!is.character(temp_parent) || length(temp_parent) != 1L || is.na(temp_parent) ||
    !dir.exists(temp_parent)) {
    rlang::abort("`temp_parent` must be an existing directory.")
  }
  if (!is.numeric(threads) || length(threads) != 1L || is.na(threads) ||
    threads < 0 || threads != floor(threads)) {
    rlang::abort("`threads` must be a non-negative whole number.")
  }
  if (!is.numeric(row_block_size) || length(row_block_size) != 1L ||
    is.na(row_block_size) || !is.finite(row_block_size) ||
    row_block_size < 1 || row_block_size != floor(row_block_size)) {
    rlang::abort("`row_block_size` must be a positive whole number.")
  }

  groups <- droplevels(as.factor(groups))
  if (nlevels(groups) == 0L) {
    rlang::abort("`groups` must contain at least one cluster.")
  }
  if (integer_sums && ncol(x) > 2^32 - 1) {
    rlang::abort("Binarized pseudobulk sums exceed BPCells' uint32 range.")
  }

  if (!is.null(feature_indices)) {
    if (!is.numeric(feature_indices) || anyNA(feature_indices) ||
      any(feature_indices < 1) || any(feature_indices > nrow(x)) ||
      any(feature_indices != floor(feature_indices)) || anyDuplicated(feature_indices)) {
      rlang::abort("`feature_indices` must contain unique valid row indices of `x`.")
    }
    x <- x[as.integer(feature_indices), ]
  }

  product_type <- if (integer_sums) "uint32_t" else "double"
  group_ids <- as.integer(groups)
  pseudobulk_dirs <- character()
  write_succeeded <- FALSE
  on.exit({
    if (!write_succeeded) {
      unlink(pseudobulk_dirs, recursive = TRUE, expand = FALSE)
    }
  }, add = TRUE)

  persist_chunk <- function(chunk, label) {
    chunk_dir <- tempfile(
      sprintf("marchr-iterative-lsi-pseudobulk-%s-", label),
      tmpdir = temp_parent
    )
    # Register ownership before writing so a partial directory is removed if the
    # writer or a later chunk fails.
    pseudobulk_dirs <<- c(pseudobulk_dirs, chunk_dir)
    chunk <- methods::as(chunk, "IterableMatrix")
    chunk <- convert_matrix_type(chunk, product_type)
    persisted <- write_matrix_dir(
      chunk,
      chunk_dir,
      compress = integer_sums
    )
    if (!identical(matrix_type(persisted), product_type)) {
      rlang::abort("Persisted pseudobulk chunk has an unexpected numeric storage type.")
    }
    persisted
  }

  if (storage_order(x) == "col") {
    chunks <- lapply(seq_len(nlevels(groups)), function(group_index) {
      cell_indices <- which(group_ids == group_index)
      group_name <- levels(groups)[group_index]
      chunk <- pseudobulk_matrix(
        x[, cell_indices],
        factor(rep.int(group_name, length(cell_indices)), levels = group_name),
        method = "sum",
        threads = as.integer(threads)
      )
      dimnames(chunk) <- list(rownames(x), group_name)
      persist_chunk(chunk, sprintf("cluster-%d", group_index))
    })
    pseudobulk <- Reduce(cbind, chunks)
  } else {
    block_starts <- seq.int(1L, nrow(x), by = as.integer(row_block_size))
    chunks <- lapply(seq_along(block_starts), function(block_index) {
      block_start <- block_starts[block_index]
      block_end <- min(block_start + row_block_size - 1, nrow(x))
      feature_indices <- seq.int(block_start, block_end)
      chunk <- pseudobulk_matrix(
        x[feature_indices, ],
        groups,
        method = "sum",
        threads = as.integer(threads)
      )
      dimnames(chunk) <- list(rownames(x)[feature_indices], levels(groups))
      persist_chunk(chunk, sprintf("rows-%d", block_index))
    })
    pseudobulk <- Reduce(rbind, chunks)
  }

  if (!methods::is(pseudobulk, "IterableMatrix")) {
    rlang::abort("Streamed pseudobulk did not produce an IterableMatrix.")
  }
  if (!identical(dim(pseudobulk), c(nrow(x), nlevels(groups)))) {
    rlang::abort("Streamed pseudobulk produced unexpected dimensions.")
  }
  if (!identical(matrix_type(pseudobulk), product_type)) {
    rlang::abort("Persisted pseudobulk has an unexpected numeric storage type.")
  }
  if (!identical(dimnames(pseudobulk), list(rownames(x), levels(groups)))) {
    rlang::abort("Streamed pseudobulk did not preserve feature and cluster names.")
  }
  write_succeeded <- TRUE

  list(matrix = pseudobulk, path = pseudobulk_dirs)
}

#' @export
#' @noRd
IterativeLSI <- function(
  x,
  preset = c("marchr", "archr"),
  n_iterations = 2,
  first_selection = c("top", "var"),
  feature_selection_method = select_features_variance,
  total_features = NULL,
  scale_factor = 1e4,
  lsi_method = 2,
  binarize = TRUE,
  n_dimensions = 30L,
  corr_cutoff = 0.75,
  scale_dims = TRUE,
  cluster_method = cluster_cells_graph(
    knn_method = knn_hnsw(k = 20L),
    knn_to_graph_method = knn_to_snn_graph,
    cluster_graph_method = cluster_graph_leiden(resolution = 2)
  ),
  max_clusters = 6L,
  depth = NULL,
  outlier_quantiles = c(0.02, 0.98),
  sample_cells_pre = NULL,
  sample_group = NULL,
  seed = 1,
  drop_zero_cells = TRUE,
  threads = get_threads(),
  verbose = FALSE,
  ...
) {
  UseMethod("IterativeLSI")
}

#' @rdname IterativeLSI
#' @export
IterativeLSI.default <- function(
  x,
  preset = c("marchr", "archr"),
  n_iterations = 2,
  first_selection = c("top", "var"),
  feature_selection_method = select_features_variance,
  total_features = NULL,
  scale_factor = 1e4,
  lsi_method = 2,
  binarize = TRUE,
  n_dimensions = 30L,
  corr_cutoff = 0.75,
  scale_dims = TRUE,
  cluster_method = cluster_cells_graph(
    knn_method = knn_hnsw(k = 20L),
    knn_to_graph_method = knn_to_snn_graph,
    cluster_graph_method = cluster_graph_leiden(resolution = 2)
  ),
  max_clusters = 6L,
  depth = NULL,
  outlier_quantiles = c(0.02, 0.98),
  sample_cells_pre = NULL,
  sample_group = NULL,
  seed = 1,
  drop_zero_cells = TRUE,
  threads = get_threads(),
  verbose = FALSE
) {
  assert_has_package("RcppHNSW")
  assert_is_mat(x)
  assert_greater_than_zero(n_iterations)
  assert_is_wholenumber(n_iterations)
  assert_is_wholenumber(threads)
  assert_for(verbose, "logical")
  assert_for(scale_dims, "logical")
  first_selection <- match.arg(first_selection)
  preset <- match.arg(preset)
  resolved <- .resolve_lsi_preset(preset)
  if (is.null(total_features)) total_features <- resolved$total_features
  if (is.null(sample_cells_pre)) sample_cells_pre <- resolved$sample_cells_pre
  if (!is.numeric(sample_cells_pre) || length(sample_cells_pre) != 1L ||
        is.na(sample_cells_pre) || sample_cells_pre <= 0) {
    rlang::abort("`sample_cells_pre` must be a single positive number (Inf to disable).")
  }
  if (!is.numeric(seed) || length(seed) != 1L || is.na(seed)) {
    rlang::abort("`seed` must be a single number.")
  }
  if (!is.null(sample_group) && length(sample_group) != ncol(x)) {
    rlang::abort(sprintf(
      "`sample_group` length (%d) must equal the number of cells (%d).",
      length(sample_group), ncol(x)
    ))
  }
  assert_greater_than_zero(total_features)

  pseudobulk_mode_option <- getOption("marchr.iterative_lsi_pseudobulk", NULL)
  legacy_fused_option <- isTRUE(getOption("marchr.fused_pseudobulk", FALSE))
  if (is.null(pseudobulk_mode_option)) {
    pseudobulk_mode <- if (
      legacy_fused_option && identical(feature_selection_method, select_features_variance)
    ) {
      "row_fused"
    } else {
      "dense"
    }
  } else {
    if (!is.character(pseudobulk_mode_option) || length(pseudobulk_mode_option) != 1L) {
      rlang::abort("Option `marchr.iterative_lsi_pseudobulk` must be a single string.")
    }
    pseudobulk_mode <- match.arg(
      pseudobulk_mode_option,
      c("streamed", "dense", "row_fused")
    )
    if (
      pseudobulk_mode == "row_fused" &&
        !identical(feature_selection_method, select_features_variance)
    ) {
      rlang::abort(
        "The `row_fused` pseudobulk mode only supports `select_features_variance`."
      )
    }
  }
  pseudobulk_temp_dirs <- character()
  on.exit({
    if (length(pseudobulk_temp_dirs) > 0L) {
      unlink(unique(pseudobulk_temp_dirs), recursive = TRUE, expand = FALSE)
    }
  }, add = TRUE)

  # Binarize for both LSI and feature selection
  if (binarize) {
    x <- binarize(x)
  }

  fitted_params <- list(
    lsi_method = LSI(
      n_dimensions = n_dimensions,
      corr_cutoff = corr_cutoff,
      scale_factor = scale_factor,
      lsi_method = lsi_method,
      depth = depth,
      outlier_quantiles = outlier_quantiles,
      drop_zero_cells = drop_zero_cells,
      threads = threads
    ),
    cluster_method = cluster_method,
    feature_selection_method = feature_selection_method,
    binarize = binarize,
    feature_means = matrix_stats(
      x,
      row_stats = "mean",
      threads = threads
    )$row_stats["mean", ],
    iterations = n_iterations,
    iter_info = tibble::tibble(
      iteration = integer(),
      feature_names = list(),
      feature_means = list(),
      feature_loadings = list(),
      pcs_to_keep = list(),
      clusters = list()
    )
  )
  feature_selection_method <- partial_apply(
    feature_selection_method,
    threads = threads,
    .missing_args_error = FALSE
  )

  # Cap the feature pool used for pseudobulk re-selection in iterations 2+ to the
  # top total_features most accessible features, keeping original row indices so
  # variable_features still map back to rows of x.
  cap_pool <- is.finite(total_features) && total_features < nrow(x)
  if (cap_pool) {
    feature_pool <- sort(
      order(fitted_params$feature_means, decreasing = TRUE)[seq_len(total_features)]
    )
  }
  if (verbose) {
    log_progress("Starting Iterative LSI")
  }
  for (i in seq_len(n_iterations)) {
    if (verbose) {
      log_progress(sprintf(
        "Starting Iterative LSI iteration %s of %s",
        i,
        n_iterations
      ))
    }
    # run variable feature selection
    if (verbose) {
      log_progress("Selecting features")
    }
    if (i == 1 && first_selection == "top") {
      var_feature_table <- select_features_top(
        x,
        n_total = if (is.finite(total_features)) total_features else NULL
      )
    } else if (i == 1) {
      var_feature_table <- feature_selection_method(x)
    } else if (pseudobulk_mode == "row_fused") {
      fused_input <- if (cap_pool) iter_x[feature_pool, ] else iter_x
      var_feature_table <- .fused_pseudobulk_var_features(
        fused_input, clustering_res,
        scale_factor = scale_factor,
        threads = threads
      )
    } else {
      # Subsequent iterations: log-normalize pseudo-bulk before feature selection
      var_feature_table <- feature_selection_method(
        pseudobulk_res,
        normalize_method = normalize_log(
          scale_factor = scale_factor
        )
      )
    }
    if (i > 1L && pseudobulk_mode == "streamed") {
      previous_pseudobulk_dir <- pseudobulk_dir
      pseudobulk_res <- NULL
      pseudobulk_info <- NULL
      unlink(previous_pseudobulk_dir, recursive = TRUE, expand = FALSE)
      if (!any(dir.exists(previous_pseudobulk_dir))) {
        pseudobulk_temp_dirs <- setdiff(
          pseudobulk_temp_dirs,
          previous_pseudobulk_dir
        )
      }
    }
    variable_features <- var_feature_table %>%
      dplyr::filter(highly_variable) %>%
      dplyr::pull(feature)
    if (is.character(variable_features)) {
      mat_indices <- which(rownames(x) %in% variable_features)
    } else {
      mat_indices <- variable_features
    }
    if (length(mat_indices) < n_dimensions) {
      rlang::abort(
        sprintf(
          paste0(
            "Number of variable features selected (%s) is smaller than number of dimensions requested (%s). \n",
            "Try setting the num_feats arg in feature_selection_method as a larger value."
          ),
          length(mat_indices),
          n_dimensions
        )
      )
    }
    # run LSI
    if (verbose) {
      log_progress("Running LSI")
    }

    iter_cells <- if (i < n_iterations) {
      .draw_lsi_subsample(colnames(x), sample_cells_pre, sample_group, seed + i)
    } else {
      colnames(x)
    }
    lsi_res_obj <- LSI(
      x = x[mat_indices, iter_cells],
      n_dimensions = n_dimensions,
      corr_cutoff = corr_cutoff,
      scale_factor = scale_factor,
      lsi_method = lsi_method,
      depth = depth,
      outlier_quantiles = outlier_quantiles,
      drop_zero_cells = drop_zero_cells,
      threads = threads,
      verbose = verbose
    )
    lsi_dimred <- lsi_res_obj$dim_reduction
    lsi_embeddings <- lsi_res_obj$cell_embeddings
    # Record the iteration feature state
    iteration_features <- lsi_dimred$feature_names
    iteration_means <- lsi_dimred$fitted_params$feature_means
    names(iteration_means) <- iteration_features
    iteration_loadings <- lsi_dimred$fitted_params$feature_loadings
    rownames(iteration_loadings) <- iteration_features
    
    embedding_cells <- rownames(lsi_embeddings)
    iter_x <- x[, embedding_cells]
    fitted_params$iter_info <- tibble::add_row(
      fitted_params$iter_info,
      iteration = i,
      feature_names = list(iteration_features),
      feature_means = list(iteration_means),
      feature_loadings = list(iteration_loadings),
      pcs_to_keep = list(lsi_dimred$fitted_params$pcs_to_keep)
    )
    # only cluster + pseudobulk if this isn't the last iteration
    if (i == n_iterations) {
      break
    }

    # cluster the LSI results
    if (verbose) {
      log_progress("Clustering LSI results")
    }
    # Scale dimensions before clustering to equalize PC contributions
    cluster_input <- if (scale_dims) .scale_dims(lsi_embeddings) else lsi_embeddings
    clustering_res <- cluster_input %>%
      partial_apply(
        cluster_method,
        threads = threads,
        .missing_args_error = FALSE
      )()
    clustering_res <- .merge_clusters(
      cluster_input, clustering_res, max_clusters, verbose = verbose
    )
    fitted_params$iter_info$clusters[[i]] <- clustering_res
    # Pseudobulk and pass onto the next iteration.
    if (pseudobulk_mode == "streamed") {
      if (verbose) {
        log_progress("Streaming pseudobulk matrix to temporary storage")
      }
      pseudobulk_info <- .write_streamed_pseudobulk(
        iter_x,
        clustering_res,
        feature_indices = if (cap_pool) feature_pool else NULL,
        integer_sums = binarize,
        temp_parent = getOption("marchr.iterative_lsi_tempdir", tempdir()),
        threads = threads
      )
      pseudobulk_temp_dirs <- c(pseudobulk_temp_dirs, pseudobulk_info$path)
      pseudobulk_res <- pseudobulk_info$matrix
      pseudobulk_dir <- pseudobulk_info$path
    } else if (pseudobulk_mode == "dense") {
      if (verbose) {
        log_progress("Pseudobulking matrix")
      }
      pseudobulk_input <- if (cap_pool) iter_x[feature_pool, ] else iter_x
      pseudobulk_res <- pseudobulk_matrix(pseudobulk_input, clustering_res, threads = threads) %>%
        as("IterableMatrix")
      rownames(pseudobulk_res)
    }
  }
  if (verbose) {
    log_progress("Finished running Iterative LSI")
  }

  # Apply scale_dims to final embeddings so the stored result is ready for
  # direct use by downstream functions (clustering, UMAP, imputation)
  # without needing retrieval-time scaling
  if (scale_dims) {
    lsi_embeddings <- .scale_dims(lsi_embeddings)
  }

  fitted_params$scale_dims <- scale_dims
  fitted_params$n_dimensions <- ncol(lsi_embeddings)
  fitted_params$depth_correlations <- lsi_dimred$fitted_params$depth_correlations
  dim_reduction <- DimReduction(
    fitted_params = fitted_params,
    feature_names = rownames(x)
  )
  class(dim_reduction) <- c("IterativeLSI", class(dim_reduction))
  return(list(
    cell_embeddings = lsi_embeddings,
    dim_reduction = dim_reduction
  ))
}
#' @rdname IterativeLSI
#' @param iteration (integer) Which iteration of `IterativeLSI`'s features and loadings to use for projection.
#' @return
#' `project()` Matrix of the projected data of shape `(cells, n_dimensions)`.
#' @inheritParams project
#' @examples
#' \dontrun{
#' #######################################################################
#' ## project(<IterativeLSI>) example
#' #######################################################################
#' dim(project(dim_reduction, mat))
#' }
#' @export
project.IterativeLSI <- function(
  x,
  mat,
  iteration = x$fitted_params$iterations,
  threads = get_threads(),
  ...
) {
  assert_is_mat(mat)
  assert_is_wholenumber(threads)
  assert_is_wholenumber(iteration)
  fitted_params <- x$fitted_params
  # Get the desired iteration row of iter_info tibble
  assert_true(iteration <= x$fitted_params$iterations)
  iter_info <- fitted_params$iter_info[iteration, ]

  # Match the exact post-filter feature rows used by this iteration's SVD.
  selected_features <- iter_info$feature_names[[1]]
  if (!is.character(selected_features)) {
    selected_features <- x$feature_names[selected_features]
  }
  if (is.null(rownames(mat))) {
    rlang::abort(
      "`mat` must have feature row names so projection can preserve fitted feature order."
    )
  }
  mat_indices <- match(selected_features, rownames(mat))
  if (anyNA(mat_indices)) {
    missing_features <- selected_features[is.na(mat_indices)]
    rlang::abort(sprintf(
      "Projection matrix is missing %d fitted feature(s): %s",
      length(missing_features), pretty_print_vector(missing_features)
    ))
  }
  mat <- mat[mat_indices, ]

  if (isTRUE(fitted_params$binarize)) {
    mat <- binarize(mat)
  }
  # Filter zero-count cells before tf-idf normalization (matches ArchR keep0lsi=FALSE default).
  col_sums <- matrix_stats(mat, col_stats = "mean", threads = threads)$col_stats["mean", ] * nrow(mat)
  zero_cols <- which(col_sums == 0)
  if (length(zero_cols) > 0) {
    warning(sprintf(
      "Filtering %d of %d cells used for LSI projection since 0 reads were found in the selected features.",
      length(zero_cols), ncol(mat)
    ))
    mat <- mat[, -zero_cols]
  }
  # Run LSI
  # since we don't hold the LSI object, copy the internal logic from `project.LSI()`
  lsi_attr <- attr(x$fitted_params$lsi_method, "args")

  feature_loadings <- iter_info$feature_loadings[[1]]
  if (nrow(feature_loadings) != length(selected_features)) {
    rlang::abort(sprintf(
      paste0(
        "The fitted iteration records %d features but has %d loading rows. ",
        "This reduction predates exact post-filter feature tracking and cannot be ",
        "projected reliably; refit IterativeLSI()."
      ),
      length(selected_features), nrow(feature_loadings)
    ))
  }
  if (!is.null(rownames(feature_loadings)) &&
      !identical(rownames(feature_loadings), selected_features)) {
    loading_indices <- match(selected_features, rownames(feature_loadings))
    if (anyNA(loading_indices)) {
      rlang::abort(
        "The fitted loading rows are not aligned to the iteration's feature names."
      )
    }
    feature_loadings <- feature_loadings[loading_indices, , drop = FALSE]
  }

  # New reductions store the exact means used by normalize_tfidf() at each iteration.
  feature_means <- NULL
  if ("feature_means" %in% colnames(fitted_params$iter_info)) {
    feature_means <- iter_info$feature_means[[1]]
  }
  if (is.null(feature_means)) {
    global_means <- fitted_params$feature_means
    if (is.null(names(global_means)) && length(global_means) == length(x$feature_names)) {
      names(global_means) <- x$feature_names
    }
    feature_means <- global_means[match(selected_features, names(global_means))]
  }
  if (!is.null(names(feature_means)) && !identical(names(feature_means), selected_features)) {
    feature_means <- feature_means[match(selected_features, names(feature_means))]
  }
  if (length(feature_means) != length(selected_features) || anyNA(feature_means)) {
    rlang::abort(
      paste0(
        "The fitted reduction does not contain feature means aligned to this ",
        "iteration. Refit IterativeLSI() before projecting new data."
      )
    )
  }

  mat <- normalize_tfidf(
    x = mat,
    feature_means = unname(feature_means),
    scale_factor = lsi_attr$scale_factor,
    lsi_method = lsi_attr$lsi_method,
    threads = threads
  )

  # Flush to disk to avoid re-evaluating the lazy TF-IDF chain per column during %*%
  temp_mat_dir <- tempfile("mat")
  mat <- write_matrix_dir(
    convert_matrix_type(mat, type = "float"),
    temp_mat_dir,
    compress = TRUE
  )
  on.exit(unlink(temp_mat_dir, recursive = TRUE, expand = FALSE), add = TRUE)

  res <- t(mat) %*% feature_loadings
  if (length(iter_info$pcs_to_keep[[1]]) != ncol(res)) {
    res <- res[, iter_info$pcs_to_keep[[1]], drop = FALSE]
  }

  # Apply scale_dims to match the stored embedding
  if (isTRUE(fitted_params$scale_dims)) {
    res <- .scale_dims(res)
  }

  return(res)
}

#' @inheritParams apply_to_assay.MarchRProject
#' @param output_assay_name (character) Name to store the embeddings as a new assay. Defaults to "IterativeLSI".
#' @param dim_reduction_name (character) Name to store the DimReduction result. Defaults to "IterativeLSI".
#' @param overwrite (logical) If `TRUE`, overwrites existing DimReduction with the same name.
#' @rdname IterativeLSI
#' @export
IterativeLSI.MarchRProject <- function(
  x,
  assay_name = character(0),
  dataset_names = character(0),
  output_assay_name = "IterativeLSI",
  dim_reduction_name = "IterativeLSI",
  preset = c("marchr", "archr"),
  n_iterations = 2,
  first_selection = c("top", "var"),
  feature_selection_method = select_features_variance,
  total_features = NULL,
  scale_factor = 1e4,
  lsi_method = 2,
  binarize = TRUE,
  n_dimensions = 30L,
  corr_cutoff = 0.75,
  scale_dims = TRUE,
  cluster_method = cluster_cells_graph(
    knn_method = knn_hnsw(k = 20L),
    knn_to_graph_method = knn_to_snn_graph,
    cluster_graph_method = cluster_graph_leiden(resolution = 2)
  ),
  max_clusters = 6L,
  depth = NULL,
  outlier_quantiles = c(0.02, 0.98),
  sample_cells_pre = NULL,
  sample_group = NULL,
  seed = 1,
  drop_zero_cells = TRUE,
  overwrite = FALSE,
  threads = get_threads(),
  verbose = FALSE
) {
  assert_is_character(dataset_names)
  dataset_names <- select_dataset_names(x, dataset_names)
  assay_name <- select_assay_name(x, assay_name)

  # Extract nFrags from fragment QC for depth correlation filtering
  if (is.null(depth)) {
    qc_list <- lapply(dataset_names, function(dname) {
      qc <- tryCatch(
        get_fragment_qc(x, dataset_name = dname),
        error = function(e) NULL
      )
      if (!is.null(qc) && "nFrags" %in% colnames(qc)) qc else NULL
    })
    qc_list <- Filter(Negate(is.null), qc_list)
    if (length(qc_list) > 0) {
      qc_all <- do.call(rbind, qc_list)
      depth <- stats::setNames(qc_all$nFrags, qc_all$cellName)
    }
  }

  # Get matrices from all specified datasets
  input_mat <- x[[assay_name, dataset_names]]

  # Stratify pre-iteration subsampling by dataset of origin when not supplied
  if (is.null(sample_group)) {
    cell_dataset <- unlist(lapply(dataset_names, function(dname) {
      cells <- colnames(x[[assay_name, dname]])
      stats::setNames(rep(dname, length(cells)), cells)
    }))
    sample_group <- unname(cell_dataset[colnames(input_mat)])
    if (anyNA(sample_group) || length(sample_group) != ncol(input_mat)) {
      sample_group <- NULL
    }
  }

  iterative_results <- IterativeLSI.default(
    input_mat,
    preset = preset,
    n_iterations = n_iterations,
    first_selection = first_selection,
    feature_selection_method = feature_selection_method,
    total_features = total_features,
    scale_factor = scale_factor,
    lsi_method = lsi_method,
    binarize = binarize,
    n_dimensions = n_dimensions,
    corr_cutoff = corr_cutoff,
    scale_dims = scale_dims,
    cluster_method = cluster_method,
    max_clusters = max_clusters,
    depth = depth,
    outlier_quantiles = outlier_quantiles,
    sample_cells_pre = sample_cells_pre,
    sample_group = sample_group,
    seed = seed,
    drop_zero_cells = drop_zero_cells,
    threads = threads,
    verbose = verbose
  )

  # Store DimReduction in project
  x <- add_dim_reduction(
    x,
    iterative_results$dim_reduction,
    dim_reduction_name = dim_reduction_name,
    overwrite = overwrite
  )

  # Add embeddings as assays to datasets
  x <- add_dimred_embeddings_as_assays(
    x,
    iterative_results$cell_embeddings,
    dataset_names,
    assay_name,
    output_assay_name,
    overwrite = overwrite
  )

  return(x)
}

########################################################################
# PCA Implementation
########################################################################

#' Principal Component Analysis (PCA) with log normalization and variable gene selection
#'
#' Performs PCA on single-cell RNA-seq data with Seurat-style log normalization,
#' variable gene selection, and z-score normalization. This function implements
#' the complete workflow: normalization, feature selection, and dimensionality reduction.
#'
#' @param x (IterableMatrix, MarchRDataset, or MarchRProject) Input matrix or MarchR object.
#' @param assay_name (character) For MarchRProject/MarchRDataset: name of the matrix to use.
#' @param dataset_names (character) For MarchRProject: names of datasets to include.
#' @param output_assay_name (character) Name for the output PCA embeddings matrix.
#' @param dim_reduction_name (character) Name for the stored DimReduction object.
#' @param feature_selection_method (function) Function for selecting variable features.
#'   Default is \code{select_features_variance}.
#' @param scale_factor (numeric) Scaling factor for log normalization (equivalent to
#'   target.sum in Seurat). Default is 10000.
#' @param n_features (integer) Number of variable features to select. Default is 2000.
#'   Will be automatically limited to the number of available features in the matrix.
#' @param n_dimensions (integer) Number of principal components to compute. Default is 50.
#'   Will be automatically limited based on matrix dimensions after feature selection.
#' @param overwrite (logical) Whether to overwrite existing results. Default is FALSE.
#' @param threads (integer) Number of threads for parallel computation. Default is 1.
#' @param verbose (logical) Whether to print progress messages. Default is FALSE.
#' @param mat (IterableMatrix) For \code{project.PCA}: New matrix to project into PCA space.
#' @param ... Additional arguments passed to methods.
#'
#' @return
#' For IterableMatrix: A list with \code{cell_embeddings} (matrix of PC embeddings) and
#' \code{dim_reduction} (PCA DimReduction object).
#' For MarchRDataset/MarchRProject: The input object with PCA embeddings added
#' as a new assay and DimReduction object stored.
#' For \code{project.PCA}: Matrix of PC embeddings for the new data.
#'
#' @details
#' The PCA workflow includes:
#' \enumerate{
#'   \item Log normalization: counts per cell normalization followed by log1p transformation
#'   \item Variable gene selection using the specified method
#'   \item Z-score normalization of selected features
#'   \item SVD computation to obtain principal components
#'   \item Return PC embeddings scaled by singular values
#' }
#'
#'
#' @seealso
#' \code{\link{LSI}} for Latent Semantic Indexing
#' \code{\link{IterativeLSI}} for iterative LSI
#' \code{\link{select_features_variance}} for variable feature selection
#'
#' @examples
#' # Basic PCA on a matrix
#' project <- create_example_project()
#' mat <- project$datasets$dataset_1$matrices$RNA
#' pca_result <- PCA(mat, n_features = 500, n_dimensions = 20)
#'
#' # PCA on MarchR project
#' project_pca <- PCA(project,
#'                    dataset_names = "dataset_1",
#'                    assay_name = "RNA",
#'                    output_assay_name = "PCA",
#'                    n_features = 1000,
#'                    n_dimensions = 50)
#'
#' # Project new data using fitted PCA model
#' new_mat <- project$datasets$dataset_1$matrices$RNA[, 1:10]  # subset of cells
#' projected_embeddings <- project(pca_result$dim_reduction, new_mat)
#'
#' @name PCA
NULL

#' @export
#' @noRd
PCA <- function(
  x,
  feature_selection_method = select_features_variance,
  scale_factor = 1e4,
  n_features = 1000L,
  n_dimensions = 50L,
  threads = get_threads(),
  verbose = FALSE,
  ...
) {
  if (rlang::is_missing(x)) {
    return(create_s3_partial())
  }
  UseMethod("PCA")
}

#' @rdname PCA
#' @export
PCA.default <- function(
  x,
  feature_selection_method = select_features_variance,
  scale_factor = 1e4,
  n_features = 1000L,
  n_dimensions = 50L,
  threads = get_threads(),
  verbose = FALSE
) {
  assert_is_mat(x)
  assert_is_wholenumber(n_features)
  assert_is_wholenumber(n_dimensions)
  assert_len(n_dimensions, 1)
  assert_greater_than_zero(n_dimensions)
  assert_is_wholenumber(threads)
  assert_for(verbose, "logical")

  # Adjust n_features to not exceed the number of available features
  n_features <- min(nrow(x), n_features)

  # Preliminary check for minimum matrix size for PCA
  if (min(ncol(x), nrow(x)) < 2) {
    rlang::abort(
      "Matrix too small for PCA: need at least 2 features and 2 cells"
    )
  }

  if (verbose) {
    cat("Starting PCA workflow...\n")
  }
  if (verbose) {
    cat(
      "Using",
      n_features,
      "variable features (limited by matrix dimensions)\n"
    )
  }

  # Log normalization
  if (verbose) {
    cat("Performing log normalization...\n")
  }

  # Use MarchR's normalize_log function which implements Seurat-style normalization

  x_norm <- normalize_log(x, scale_factor = scale_factor, threads = threads)

  # Variable gene selection
  if (verbose) {
    cat("Selecting variable features...\n")
  }

  # Calculate statistics for normalization
  stats <- BPCells::matrix_stats(x_norm, row_stats = "variance")
  mean_stats <- stats$row_stats['mean', ]
  var_stats <- stats$row_stats['variance', ]

  # Select variable features using the provided method
  if (is.function(feature_selection_method)) {
    # Use the feature selection method (it expects the matrix as input)
    feature_selection_result <- feature_selection_method(
      x_norm,
      num_feats = n_features,
      threads = threads
    )
    variable_features <- which(feature_selection_result$highly_variable)
  } else {
    # Simple variance-based selection as fallback
    variable_features <- order(
      var_stats,
      decreasing = TRUE
    ) %>%
      head(n_features) %>%
      sort()
  }

  # Subset to variable features
  x_norm <- x_norm[variable_features, ]
  feature_means <- mean_stats[variable_features]
  feature_vars <- var_stats[variable_features]

  # Save normalized matrix for efficiency
  if (verbose) {
    cat("Saving normalized matrix...\n")
  }
  x_norm <- BPCells::write_matrix_memory(x_norm, compress = FALSE)

  # Z-score normalization
  if (verbose) {
    cat("Applying z-score normalization...\n")
  }
  feature_sds <- sqrt(feature_vars)
  feature_sds[feature_sds == 0] <- 1
  x_norm <- (x_norm - feature_means) / feature_sds

  # Adjust n_dimensions to be valid for SVD
  # BPCells requires at least 3 rows and cols, so max dims is min(nrow, ncol) - 1
  # but we also need at least 3x3 matrix
  if (min(nrow(x_norm), ncol(x_norm)) < 3) {
    rlang::abort(
      "Cannot perform PCA: matrix too small after feature selection (need at least 3 features and 3 cells)"
    )
  }

  max_dimensions <- min(nrow(x_norm), ncol(x_norm)) - 1
  n_dimensions <- min(n_dimensions, max_dimensions)

  # Ensure we have at least 1 dimension
  if (n_dimensions < 1) {
    rlang::abort(
      "Cannot perform PCA: matrix too small for any meaningful dimensionality reduction"
    )
  }

  if (verbose) {
    cat("Computing SVD with", n_dimensions, "dimensions...\n")
  }
  svd_result <- BPCells::svds(x_norm, k = n_dimensions)

  # Create PC embeddings (cells x PCs)
  pc_embeddings <- multiply_cols(svd_result$v, svd_result$d)
  rownames(pc_embeddings) <- colnames(x)
  colnames(pc_embeddings) <- paste0("PC_", 1:n_dimensions)

  if (verbose) {
    cat("PCA complete!\n")
  }

  # Get the actual variable feature names after selection
  variable_feature_names <- if (!is.null(rownames(x))) {
    rownames(x)[variable_features]
  } else {
    as.character(variable_features)
  }

  # Create DimReduction object
  fitted_params <- list(
    n_dimensions = n_dimensions,
    feature_means = feature_means,
    feature_vars = feature_vars,
    scale_factor = scale_factor,
    variable_features = variable_features, # Indices in original matrix
    variable_feature_names = variable_feature_names, # Actual feature names selected
    feature_loadings = svd_result$u,
    singular_values = svd_result$d
  )

  # Store all original feature names for compatibility checking
  feature_names <- if (!is.null(rownames(x))) {
    rownames(x)
  } else {
    as.character(seq_len(nrow(x)))
  }

  dim_reduction <- structure(
    list(
      fitted_params = fitted_params,
      feature_names = feature_names
    ),
    class = c("PCA", "DimReduction")
  )

  return(list(
    cell_embeddings = pc_embeddings,
    dim_reduction = dim_reduction
  ))
}

#' @rdname PCA
#' @export
PCA.MarchRProject <- function(
  x,
  assay_name = character(0),
  dataset_names = character(0),
  output_assay_name = "PCA",
  dim_reduction_name = "PCA",
  feature_selection_method = select_features_variance,
  scale_factor = 1e4,
  n_features = 1000L,
  n_dimensions = 50L,
  overwrite = FALSE,
  threads = get_threads(),
  verbose = FALSE
) {
  assert_is_character(dataset_names)
  dataset_names <- select_dataset_names(x, dataset_names)
  assay_name <- select_assay_name(x, assay_name)

  # Get matrices from all specified datasets
  matrices <- x[[assay_name, dataset_names]]

  # Perform PCA
  pca_result <- PCA(
    matrices,
    feature_selection_method = feature_selection_method,
    scale_factor = scale_factor,
    n_features = n_features,
    n_dimensions = n_dimensions,
    threads = threads,
    verbose = verbose
  )

  # Store DimReduction in project
  x <- add_dim_reduction(
    x,
    pca_result$dim_reduction,
    dim_reduction_name = dim_reduction_name,
    overwrite = overwrite
  )

  # Add embeddings as assays to datasets
  x <- add_dimred_embeddings_as_assays(
    x,
    pca_result$cell_embeddings,
    dataset_names,
    assay_name,
    output_assay_name,
    overwrite = overwrite
  )

  return(x)
}

#' @rdname PCA
#' @export
project.PCA <- function(x, mat, threads = get_threads(), ...) {
  assert_is_mat(mat)
  fitted_params <- x$fitted_params

  # Check feature compatibility and subset to training features
  if (!is.null(rownames(mat)) && !is.null(x$feature_names)) {
    assert_true(all(x$feature_names %in% rownames(mat)))
    mat <- mat[x$feature_names, ]
  } else if (!is.null(x$feature_names)) {
    # If we have feature names but matrix doesn't, this is an error
    rlang::abort(
      "Cannot project: matrix lacks row names but PCA was fitted with named features"
    )
  }

  # Apply same normalization as training
  mat_norm <- normalize_log(
    mat,
    scale_factor = fitted_params$scale_factor,
    threads = threads
  )

  # Subset to variable features using stored variable feature names
  if (
    !is.null(fitted_params$variable_feature_names) &&
      !is.null(rownames(mat_norm))
  ) {
    # Use the actual variable feature names that were selected during training
    mat_norm <- mat_norm[fitted_params$variable_feature_names, ]
  } else {
    # Fall back to using indices (requires same feature ordering as training)
    mat_norm <- mat_norm[fitted_params$variable_features, ]
  }

  # Z-score normalize using the same guarded standard deviations as training.
  feature_sds <- sqrt(fitted_params$feature_vars)
  feature_sds[feature_sds == 0] <- 1
  mat_norm <- (mat_norm - fitted_params$feature_means) / feature_sds

  # Project using fitted loadings
  pc_embeddings <- t(as.matrix(mat_norm)) %*% fitted_params$feature_loadings

  rownames(pc_embeddings) <- colnames(mat)
  colnames(pc_embeddings) <- paste0("PC_", 1:fitted_params$n_dimensions)

  return(pc_embeddings)
}
