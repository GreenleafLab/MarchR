#' Run quality control on matrices based on read depth per cell and feature prevalence.
#' Returns both the filtered matrix and the qc metrics.
#'
#' @param mat (IterableMatrix) Input matrix to perform QC on.
#' @param read_depth (numeric) Minimum read depth threshold for cell filtering. Default is 1000.
#' @param min_cells_per_feature (numeric) Minimum number of cells that must express each feature
#'   for the feature to be retained. Default is 3.
#'
#' @return List containing filtered matrix and QC metrics.
#' @export
run_matrix_qc <- function(
  mat,
  read_depth = 1000,
  min_cells_per_feature = 3
) {
  assert_is_mat(mat)

  # Cell QC: Filter by read depth
  mat_qc <- tibble::tibble(
    cellName = colnames(mat),
    readDepth = Matrix::colSums(mat)
  )
  pass_qc_cells <- mat_qc %>%
    dplyr::filter(readDepth > read_depth) %>%
    dplyr::pull(cellName)

  if (identical(pass_qc_cells, character(0))) {
    rlang::abort(
      "All cells filtered during qc.  Consider setting read depth lower."
    )
  }

  # Feature QC: Filter by number of cells expressing each feature
  # Count non-zero values per row (feature)
  feature_cell_counts <- Matrix::rowSums(mat > 0)
  keeper_features <- feature_cell_counts > min_cells_per_feature

  if (sum(keeper_features) == 0) {
    rlang::abort(
      "All features filtered during qc. Consider setting min_cells_per_feature lower."
    )
  }

  # Apply both filters
  mat <- mat[keeper_features, pass_qc_cells]

  res <- list(mat = mat, qc = mat_qc)
  return(res)
}

#' Perform quality control on matrices based on read depth per cell and feature prevalence
#'
#' This function applies quality control filtering to matrices in a MarchR project or dataset.
#' It filters out cells with low read depth and features expressed in too few cells,
#' then stores the QC metrics for later use. The function is a wrapper around
#' \code{\link{run_matrix_qc}} that integrates with MarchR objects and maintains cell alignment.
#'
#' @param proj (MarchRProject or MarchRDataset) The project or dataset containing the matrix to QC.
#' @param assay_name (character) The name of the matrix/assay to perform QC on. If not provided,
#'   will use smart selection when only one assay is present.
#' @param dataset_name (character) For MarchRProject only. The name of the dataset containing
#'   the matrix. If not provided, will use smart selection when only one dataset is present.
#' @param read_depth (numeric) Minimum read depth threshold for cell filtering. Cells with
#'   fewer reads than this threshold will be removed. Default is 1000.
#' @param min_cells_per_feature (numeric) Minimum number of cells that must express each feature
#'   for the feature to be retained. Features expressed in fewer cells will be removed. Default is 3.
#' @param ... Additional arguments passed to methods.
#'
#' @return The input object with the specified matrix filtered and QC metrics stored.
#'   For MarchRDataset: Returns the dataset with filtered matrix in \code{matrices} slot
#'   and QC metrics in \code{qc_matrices} slot.
#'   For MarchRProject: Returns the project with the specified dataset updated.
#'
#' @details
#' The function performs the following steps:
#' \enumerate{
#'   \item Calculates read depth (total counts) per cell
#'   \item Filters out cells below the \code{read_depth} threshold
#'   \item Counts the number of cells expressing each feature (non-zero values)
#'   \item Filters out features expressed in fewer than \code{min_cells_per_feature} cells
#'   \item Updates the matrix with only passing cells and features
#'   \item Stores QC metrics for later retrieval with \code{\link{get_matrix_qc}}
#'   \item Validates cell alignment across matrices and fragments
#' }
#'
#' The QC metrics include per-cell statistics (such as read depth) and per-feature statistics
#' (such as number of cells expressing each feature), which can be visualized using
#' \code{\link{plot_knee}} to assess the filtering thresholds.
#'
#' @seealso
#' \code{\link{run_matrix_qc}} for the underlying QC function
#' \code{\link{get_matrix_qc}} for retrieving stored QC metrics
#' \code{\link{plot_knee}} for visualizing read depth distributions
#'
#' @examples
#' # Create a demo project with unfiltered data
#' project <- MarchRProject()
#' demo_mat <- BPCells::get_demo_mat(subset = FALSE, filter_qc = FALSE)
#' project <- add_matrix(project, demo_mat, dataset_name = "demo", mat_name = "RNA")
#'
#' # Perform quality control with different thresholds
#' project_qc <- qc_matrix(project,
#'                         dataset_name = "demo",
#'                         assay_name = "RNA",
#'                         read_depth = 1000,
#'                         min_cells_per_feature = 3)
#'
#' # Retrieve QC metrics
#' qc_metrics <- get_matrix_qc(project_qc, dataset_name = "demo", assay_name = "RNA")
#' head(qc_metrics)
#'
#' # Plot knee curve to visualize filtering threshold
#' plot_knee(qc_metrics)
#'
#' @name qc_matrix
NULL

#' @export
#' @noRd
qc_matrix <- function(proj, read_depth = 1000, min_cells_per_feature = 3, ...) {
  UseMethod("qc_matrix")
}
#' @rdname qc_matrix
#' @export
qc_matrix.MarchRDataset <- function(
  proj,
  assay_name = character(0),
  read_depth = 1000,
  min_cells_per_feature = 3
) {
  assert_for(assay_name, "character")
  # Choose which dataset to use
  assay_name <- select_assay_name(proj, assay_name)
  qc_res <- run_matrix_qc(
    proj$matrices[[assay_name]],
    read_depth = read_depth,
    min_cells_per_feature = min_cells_per_feature
  )

  proj$matrices[[assay_name]] <- qc_res$mat
  proj$qc_matrices[[assay_name]] <- qc_res$qc
  if (!validate_cell_alignment(proj)) {
    proj$cells_matching <- FALSE
  }
  return(proj)
}
#' @rdname qc_matrix
#' @export
qc_matrix.MarchRProject <- function(
  proj,
  assay_name = character(0),
  dataset_name = character(0),
  read_depth = 1000,
  min_cells_per_feature = 3
) {
  assert_for(assay_name, "character")
  assert_for(dataset_name, "character")
  # Choose which dataset to use
  dataset_name <- select_dataset_name(proj, dataset_name)
  assay_name <- select_assay_name(proj$datasets[[dataset_name]], assay_name)
  proj$datasets[[dataset_name]] <- qc_matrix(
    proj$datasets[[dataset_name]],
    assay_name = assay_name,
    read_depth = read_depth,
    min_cells_per_feature = min_cells_per_feature
  )
  return(proj)
}
#' Get matrix qc metrics
#' @param proj (MarchRProject; MarchRDataset) The project/dataset to get the qc metrics from.
#' @param assay_name (character) The name of the matrix to get the qc metrics from.
#' @return (data.frame) A data frame with the qc metrics for the matrix.
#' @name get_matrix_qc
NULL

#' @export
#' @noRd
get_matrix_qc <- function(proj, ...) {
  UseMethod("get_matrix_qc")
}
#' @rdname get_matrix_qc
#' @export
get_matrix_qc.MarchRDataset <- function(
  proj,
  assay_name = character(0)
) {
  assert_for(assay_name, "character")
  assay_name <- select_assay_name(proj, assay_name)
  if (!(assay_name %in% names(proj$qc_matrices))) {
    rlang::abort(sprintf(
      "matrix %s not found in dataset",
      assay_name
    ))
  }
  return(proj$qc_matrices[[assay_name]])
}
#' @rdname get_matrix_qc
#' @param dataset_name (character) The dataset that the matrix is in.
#' @export
get_matrix_qc.MarchRProject <- function(
  proj,
  dataset_name = character(0),
  assay_name = character(0)
) {
  assert_for(proj, "MarchRProject")
  assert_for(dataset_name, "character")
  assert_for(assay_name, "character")

  dataset_name <- select_dataset_name(proj, dataset_name)
  return(get_matrix_qc(
    proj$datasets[[dataset_name]],
    assay_name = assay_name
  ))
}

#' Zero fill a matrix to have all cells in `all_cells`, including ordering.
#'
#' @param mat (IterableMatrix) The matrix to zero fill.
#' @param all_feats (character vector) A vector of all features that should be in the output matrix.
#' If there are features in `all_feats` that are not in `mat`, they will be added with zero values.
#' @param all_cells (character vector) A vector of all cells that should be in the output matrix.
#' If there are cells in `all_cells` that are not in `mat`, they will be added with zero values.
#' @return (IterableMatrix) The zero filled matrix.
#' @keywords internal
#' @export
.zero_iterable <- function(nrow, ncol, type) {
  Matrix::sparseMatrix(
    i = integer(0), j = integer(0), x = numeric(0), dims = c(nrow, ncol)
  ) %>%
    as("IterableMatrix") %>%
    convert_matrix_type(type)
}

# BPCells cannot cbind or rbind matrices with different storage orders.
.zero_iterable_like <- function(mat, nrow, ncol) {
  if (storage_order(mat) == "row") {
    return(t(.zero_iterable(ncol, nrow, matrix_type(mat))))
  }
  .zero_iterable(nrow, ncol, matrix_type(mat))
}

zero_fill_matrix <- function(mat, all_feats, all_cells) {
  assert_for(mat, "IterableMatrix")
  if (!rlang::is_missing(all_cells)) {
    assert_for(all_cells, "character")
    # Ensure all cells are in the matrix
    missing_cells <- setdiff(all_cells, colnames(mat))
    if (length(missing_cells) > 0) {
      zeros <- .zero_iterable_like(mat, nrow(mat), length(missing_cells))
      colnames(zeros) <- missing_cells
      mat <- cbind(mat, zeros)
    }
    # reorder cols
    mat <- mat[, all_cells, drop = FALSE]
  }

  if (!rlang::is_missing(all_feats)) {
    assert_for(all_feats, "character")
    # Ensure all features are in the matrix
    missing_feats <- setdiff(all_feats, rownames(mat))
    if (length(missing_feats) > 0) {
      zeros <- .zero_iterable_like(mat, length(missing_feats), ncol(mat))
      rownames(zeros) <- missing_feats
      mat <- rbind(mat, zeros)
    }
    # reorder rows
    mat <- mat[all_feats, drop = FALSE]
  }
  return(mat)
}

#' Create a knee plot for single-cell QC visualization
#'
#' Creates a knee plot (also called a barcode rank plot) that displays the relationship between
#' cell rank and read depth on a log-log scale. This visualization is essential for single-cell
#' RNA-seq quality control as it helps identify the transition between high-quality cells and
#' background droplets, allowing users to determine appropriate filtering thresholds.
#'
#' @param values (data.frame; numeric vector; MarchRDataset; MarchRProject) Input data containing
#'   read counts. Can be:
#'   \itemize{
#'     \item A data frame with read counts in column `readDepth` (obtained from `get_matrix_qc()`)
#'     \item A numeric vector of read counts per cell
#'     \item A MarchRDataset object (will extract QC metrics automatically)
#'     \item A MarchRProject object (will extract QC metrics from specified dataset/assay)
#'   }
#' @param return_data (logical) If `TRUE`, return the processed data used for plotting instead
#'   of the actual plot. Useful for custom visualizations or further analysis. Default is `FALSE`.
#' @param apply_styling (logical) If `FALSE`, return a basic ggplot without MarchR styling
#'   applied. Set to `TRUE` (default) for publication-ready plots with consistent theming.
#' @param assay_name (character) For MarchRDataset/MarchRProject: Name of the matrix/assay
#'   to use for generating the knee plot. Uses smart selection if not specified.
#' @param dataset_name (character) For MarchRProject only: Name of the dataset containing
#'   the matrix. Uses smart selection if not specified.
#' @param ... Additional arguments passed to `BPCells::plot_read_count_knee()`.
#'
#' @return A ggplot2 object showing the knee plot, or a data frame if `return_data = TRUE`.
#'   The plot shows:
#'   \itemize{
#'     \item X-axis: Cell rank (log scale) - cells ordered by decreasing read count
#'     \item Y-axis: Read depth per cell (log scale) - total UMI/read counts
#'     \item The "knee" point where the curve transitions from steep to shallow slope
#'   }
#'
#' @details
#' The knee plot is a fundamental QC visualization in single-cell analysis that helps distinguish
#' between:
#' \enumerate{
#'   \item High-quality cells: Show high read counts and form the steep part of the curve
#'   \item Low-quality cells/doublets: May have intermediate read counts
#'   \item Empty droplets/background: Have low read counts and form the shallow tail
#' }
#'
#' The "knee" represents the inflection point where the slope changes dramatically, typically
#' indicating the transition from cells to empty droplets. Cells to the left of the knee
#' are usually considered high-quality, while those to the right may be filtered out.
#'
#' This function wraps `BPCells::plot_read_count_knee()` and integrates seamlessly with
#' the MarchR QC workflow. It can be used directly after running `qc_matrix()` to
#' visualize the effect of filtering thresholds.
#'
#' @seealso
#' \code{\link{qc_matrix}} for running matrix quality control
#' \code{\link{get_matrix_qc}} for extracting QC metrics
#' \code{\link{run_matrix_qc}} for the underlying QC function
#'
#' @examples
#' # Create a demo project with unfiltered data
#' project <- MarchRProject()
#' demo_mat <- BPCells::get_demo_mat(subset = FALSE, filter_qc = FALSE)
#' project <- add_matrix(project, demo_mat, dataset_name = "demo", mat_name = "RNA")
#'
#' # Run QC to generate metrics
#' project_qc <- qc_matrix(project,
#'                         dataset_name = "demo",
#'                         assay_name = "RNA",
#'                         read_depth = 1000)
#'
#' # Plot knee curve directly from project
#' plot_knee(project_qc, dataset_name = "demo", assay_name = "RNA")
#'
#' # Extract QC metrics first, then plot
#' qc_metrics <- get_matrix_qc(project_qc, dataset_name = "demo", assay_name = "RNA")
#' plot_knee(qc_metrics)
#'
#' # Plot with custom styling disabled
#' plot_knee(qc_metrics, apply_styling = FALSE)
#'
#' # Return data for custom analysis
#' knee_data <- plot_knee(qc_metrics, return_data = TRUE)
#' head(knee_data)
#'
#' # Use with numeric vector directly
#' read_counts <- qc_metrics$readDepth
#' plot_knee(read_counts)
#'
#' @name plot_knee
NULL

#' @export
#' @noRd
plot_knee <- function(
  values,
  return_data = FALSE,
  apply_styling = TRUE,
  ...
) {
  UseMethod("plot_knee")
}
#' @export
plot_knee.numeric <- function(
  values,
  return_data = FALSE,
  apply_styling = TRUE,
  ...
) {
  res <- BPCells::plot_read_count_knee(
    values,
    return_data = return_data,
    apply_styling = apply_styling,
    ...
  )
  return(res)
}
#' @export
plot_knee.data.frame <- function(
  x,
  return_data = FALSE,
  apply_styling = TRUE,
  ...
) {
  assertthat::assert_that(
    "readDepth" %in% colnames(x),
    msg = "values must contain a column named 'readDepth'"
  )
  x <- x$readDepth
  res <- plot_knee(
    x,
    return_data = return_data,
    apply_styling = apply_styling,
    ...
  )
  return(res)
}
#' @export
plot_knee.MarchRDataset <- function(
  x,
  assay_name = character(0),
  return_data = FALSE,
  apply_styling = TRUE,
  ...
) {
  assert_for(assay_name, "character")
  # Choose which dataset to use
  assay_name <- select_assay_name(x, assay_name)
  x <- get_matrix_qc(x, assay_name = assay_name)
  res <- plot_knee(
    x,
    return_data = return_data,
    apply_styling = apply_styling,
    ...
  )
  return(res)
}
#' @export
plot_knee.MarchRProject <- function(
  x,
  assay_name = character(0),
  dataset_name = character(0),
  return_data = FALSE,
  apply_styling = TRUE,
  ...
) {
  assert_for(assay_name, "character")
  assert_for(dataset_name, "character")
  dataset_name <- select_dataset_name(x, dataset_name)
  res <- plot_knee(
    x$datasets[[dataset_name]],
    assay_name = assay_name,
    return_data = return_data,
    apply_styling = apply_styling,
    ...
  )
  return(res)
}


########################################################################
# add_matrix() method definition
########################################################################

#' Add a matrix.
#' @param proj (MarchRProject or MarchRDataset) The project or dataset to add the matrix to.
#' @param mat (IterableMatrix) The matrix to add.
#' @param mat_name (character) The name of the matrix to add.
#' @param overwrite (logical) If `TRUE`, overwrite the matrix if it already exists.
#' If `FALSE`, an error will be raised if the matrix already exists.
#' @name add_matrix
NULL

#' @export
#' @noRd
add_matrix <- function(proj, mat, mat_name, overwrite = FALSE, ...) {
  UseMethod("add_matrix")
}
#' @export
#' @rdname add_matrix
add_matrix.MarchRDataset <- function(
  proj,
  mat,
  mat_name = character(0),
  overwrite = FALSE
) {
  assert_for(mat, "IterableMatrix")
  assert_for(mat_name, "character")
  assertthat::assert_that(length(mat_name) == 1)

  if ((mat_name %in% names(proj$matrices)) && (!overwrite)) {
    rlang::abort(sprintf(
      "matrix with name %s already exists in dataset",
      mat_name
    ))
  }
  proj$matrices[[mat_name]] <- mat
  proj$feature_totals[[mat_name]] <- NULL
  # Check to see all matrices have the same cells, then set cells_matching
  if (!validate_cell_alignment(proj)) {
    proj$cells_matching <- FALSE
  }
  return(proj)
}
#' @rdname add_matrix
#' @param prefix_cells (logical) If `TRUE` (default), prefix `dataset_name#` to cell names to ensure uniqueness across datasets.
#' @export
add_matrix.MarchRProject <- function(
  proj,
  mat,
  mat_name = character(0),
  dataset_name = character(0),
  overwrite = FALSE,
  prefix_cells = TRUE
) {
  # Validate data
  assert_for(proj, "MarchRProject")
  assert_for(mat, "IterableMatrix")
  assert_for(mat_name, "character")
  assert_for(dataset_name, "character")

  # Determine which dataset to use
  if (identical(dataset_name, character(0))) {
    assertthat::assert_that(
      length(proj$datasets) < 2,
      msg = "`dataset_name` must be defined if there is more than one dataset in `proj`"
    )
    if (length(proj$datasets) == 1) {
      dataset_name <- names(proj$datasets)[1]
    } else {
      dataset_name <- "dataset_1"
      proj <- insert_dataset(proj, dataset_name = dataset_name)
    }
  }
  if (!(dataset_name %in% names(proj$datasets))) {
    dataset_name <- dataset_name
    proj <- insert_dataset(proj, dataset_name = dataset_name)
  }
  # One storage order per assay
  other_orders <- unlist(lapply(
    proj$datasets[setdiff(names(proj$datasets), dataset_name)],
    function(ds) if (mat_name %in% names(ds$matrices)) storage_order(ds$matrices[[mat_name]])
  ))
  if (any(other_orders != storage_order(mat))) {
    rlang::abort(c(
      sprintf("Assay '%s' must use one storage order across datasets.", mat_name),
      x = sprintf(
        "The matrix for dataset '%s' is %s-major; dataset(s) %s hold it %s-major.",
        dataset_name, storage_order(mat), paste(names(other_orders), collapse = ", "),
        other_orders[[1]]
      ),
      i = "Convert it with BPCells::transpose_storage_order() before adding it."
    ))
  }
  if (prefix_cells) {
    mat <- .prefix_cell_names_matrix(mat, dataset_name)
  }
  proj$datasets[[dataset_name]] <- add_matrix(
    proj$datasets[[dataset_name]],
    mat,
    mat_name,
    overwrite = overwrite
  )
  # Check alignment status of cells and assays (once per loaded dataset)
  cells_matching <- validate_cell_alignment(proj, datasets = dataset_name)[[dataset_name]]
  proj$datasets[[dataset_name]]$cells_matching <- cells_matching
  proj$project_attr$cells_matching[[dataset_name]] <- cells_matching
  assays_aligned <- validate_assay_alignment(proj, assays = mat_name)[[
    mat_name
  ]]
  proj$project_attr$feats_matching[[mat_name]] <- assays_aligned
  validate_MarchRProject(proj)
  return(proj)
}

########################################################################
# get_values() method definition
########################################################################

#' Retrieve one assay's matrix from a project or dataset.
#' @param proj (MarchRProject or MarchRDataset) The project or dataset to retrieve values from.
#' Each dataset must hold a single assay.
#' @param ... Additional arguments passed to specific methods.
#' @return (IterableMatrix) The dataset's matrix or, for a project, the datasets' matrices for that assay
#' @name get_values
NULL

#' @export
#' @noRd
get_values <- function(proj, ...) {
  UseMethod("get_values")
}
#' @export
get_values.MarchRDataset <- function(proj) {
  if (length(proj$matrices) == 0) {
    rlang::abort("No matrices found in dataset.")
  }
  if (length(proj$matrices) > 1) {
    rlang::abort(c(
      "Select a single assay: matrices of different assays cannot be combined.",
      i = sprintf("This dataset holds: %s.", paste(names(proj$matrices), collapse = ", "))
    ))
  }
  if (!validate_cell_alignment(proj)) {
    rlang::abort(
      "Matrices in dataset are not aligned. Please run `align_cells()` first."
    )
  }
  proj$matrices[[1]]
}
#' @export
get_values.MarchRProject <- function(proj) {
  # Concatenate all matrices in the project
  if (length(proj$datasets) == 0) {
    rlang::abort("No datasets found in project.")
  }
  if (!all(unlist(validate_assay_alignment(proj)))) {
    rlang::abort(
      "Assays in project are not aligned. Please run align_assays() first."
    )
  }
  values <- purrr::map(proj$datasets, get_values)
  values <- do.call(cbind, values)
  return(values)
}

########################################################################
# get_matrix() method definition
########################################################################

#' Get a matrix object from a MarchRDataset or MarchRProject
#' @param proj (MarchRDataset; MarchRProject) The project or dataset to get the matrix from.
#' @param assay_name (character) The name of the matrix/assay to get.
#' @param dataset_name (character) For MarchRProject: The name of the dataset to get the matrix from.
#' @return (IterableMatrix) The matrix object.
#' @name get_matrix
NULL

#' @rdname get_matrix
#' @export
get_matrix <- function(proj, assay_name = character(0), ...) {
  UseMethod("get_matrix")
}

#' @rdname get_matrix
#' @export
get_matrix.MarchRDataset <- function(
  proj,
  assay_name = character(0)
) {
  assert_for(assay_name, "character")
  assay_name <- select_assay_name(proj, assay_name)
  return(proj$matrices[[assay_name]])
}

#' @rdname get_matrix
#' @export
get_matrix.MarchRProject <- function(
  proj,
  dataset_name = character(0),
  assay_name = character(0)
) {
  assert_for(proj, "MarchRProject")
  assert_for(dataset_name, "character")
  assert_for(assay_name, "character")

  dataset_name <- select_dataset_name(proj, dataset_name)
  assay_name <- select_assay_name(proj$datasets[[dataset_name]], assay_name)
  return(proj$datasets[[dataset_name]]$matrices[[assay_name]])
}
