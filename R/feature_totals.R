########################################################################
# Stored per-feature totals
########################################################################

# A dataset's `feature_totals[[assay]]` holds the number of cells with a nonzero
# value in each feature, written to disk as a features x 1 matrix, plus fingerprints of the cells
# and features it was counted on. IterativeLSI and doublet scoring read it in place of a full pass
# over the matrix, but only while both fingerprints match the matrix they are about to use.

.cells_key <- function(mat) rlang::hash(sort(colnames(mat), method = "radix"))

.features_key <- function(mat) rlang::hash(rownames(mat))

# Dimnames are dropped so the pass does not load the stored feature names.
.count_nonzero_cells <- function(mat) {
  dimnames(mat) <- list(NULL, NULL)
  matrix_stats(mat, row_stats = "nonzero")$row_stats["nonzero", ]
}

# Always writes a new directory under `parent_dir`: other objects may still point at the old one.
.write_feature_totals <- function(counts, cells_key, features_key, parent_dir) {
  dir.create(parent_dir, recursive = TRUE, showWarnings = FALSE)
  counts_mat <- as(Matrix::Matrix(counts, ncol = 1, sparse = TRUE), "IterableMatrix") %>%
    convert_matrix_type("uint32_t")
  list(
    counts = write_matrix_dir(counts_mat, tempfile("feature_totals_", tmpdir = parent_dir)),
    cells = cells_key,
    features = features_key
  )
}

.compute_feature_totals <- function(mat, parent_dir) {
  .write_feature_totals(.count_nonzero_cells(mat), .cells_key(mat), .features_key(mat), parent_dir)
}

.read_feature_counts <- function(entry) as.numeric(as(entry$counts, "dgCMatrix")[, 1])

.feature_totals_valid <- function(entry, mat, features_key = .features_key(mat)) {
  !is.null(entry) && nrow(entry$counts) == nrow(mat) &&
    identical(entry$cells, .cells_key(mat)) && identical(entry$features, features_key)
}

# After cells were removed from `old_ds` to give `new_ds`, rewrites each still-valid entry for the
# remaining cells, subtracting the removed cells or recounting the kept ones, whichever is fewer.
.update_feature_totals <- function(new_ds, old_ds) {
  for (assay in names(old_ds$feature_totals)) {
    entry <- old_ds$feature_totals[[assay]]
    old_mat <- old_ds$matrices[[assay]]
    new_mat <- new_ds$matrices[[assay]]
    if (is.null(new_mat) || !.feature_totals_valid(entry, old_mat)) next
    removed <- setdiff(colnames(old_mat), colnames(new_mat))
    if (length(removed) == 0 || !all(colnames(new_mat) %in% colnames(old_mat))) next
    counts <- if (length(removed) <= ncol(new_mat)) {
      .read_feature_counts(entry) - .count_nonzero_cells(old_mat[, removed, drop = FALSE])
    } else {
      .count_nonzero_cells(new_mat)
    }
    new_ds$feature_totals[[assay]] <- .write_feature_totals(
      counts, .cells_key(new_mat), entry$features, dirname(entry$counts@dir)
    )
  }
  new_ds
}

# Feature means of `assay_name` across `dataset_names`, as IterativeLSI computes them after
# binarization. Datasets without valid stored totals are counted now, and their totals stored.
.stored_feature_means <- function(proj, assay_name, dataset_names) {
  features_key <- NULL
  counts <- 0
  n_cells <- 0
  for (ds in dataset_names) {
    mat <- proj$datasets[[ds]]$matrices[[assay_name]]
    features_key <- features_key %||% .features_key(mat)
    entry <- proj$datasets[[ds]]$feature_totals[[assay_name]]
    if (!.feature_totals_valid(entry, mat, features_key)) {
      entry <- .write_feature_totals(
        .count_nonzero_cells(mat), .cells_key(mat), features_key,
        file.path(proj$dir, "datasets", ds, "feature_totals", assay_name)
      )
      proj$datasets[[ds]]$feature_totals[[assay_name]] <- entry
    }
    counts <- counts + .read_feature_counts(entry)
    n_cells <- n_cells + ncol(mat)
  }
  list(proj = proj, means = counts / n_cells)
}
