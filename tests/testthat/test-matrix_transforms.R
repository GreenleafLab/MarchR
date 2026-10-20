generate_sparse_matrix <- function(
  nrow,
  ncol,
  fraction_nonzero = 0.5,
  max_val = 10
) {
  withr::local_seed(123)
  m <- matrix(
    rbinom(nrow * ncol, 1, fraction_nonzero) *
      sample.int(max_val, nrow * ncol, replace = TRUE),
    nrow = nrow
  )
  as(m, "dgCMatrix")
}

test_that("tf-idf normalization works", {
  m <- generate_sparse_matrix(5, 5)
  rownames(m) <- paste0("row", seq_len(nrow(m)))
  rev_rownames <- rev(rownames(m))
  # Create tf-idf normalization for dgCMatrix
  res_dgc <- log1p(
    (diag(1 / Matrix::rowMeans(m)) %*%
      (m %*% diag(1 / Matrix::colSums(m))) %>%
      as("dgCMatrix")) *
      1e4
  )

  rownames(res_dgc) <- rownames(m)
  m2 <- as(m, "IterableMatrix")
  # Check that we can pass in row means as a (named) vector
  row_means <- matrix_stats(m2, row_stats = c("mean"))$row_stats["mean", ]
  # Test that row means ordering does not matter as long as names exist
  row_means_shuffled <- row_means[sample(1:length(row_means))]
  # Test that row means can have an extra element as long as all rownames are in the vector
  row_means_plus_one <- c(row_means, row6 = 1)
  # Check when row means has no row names
  row_means_no_names <- unname(row_means)
  res <- normalize_tfidf(m2)
  expect_equal(res %>% as("dgCMatrix"), res_dgc, tolerance = 1e-6)
  res_with_row_means <- normalize_tfidf(m2, feature_means = row_means)
  res_with_row_means_partial <- normalize_tfidf(feature_means = row_means)(m2)
  expect_equal(res_with_row_means, res_with_row_means_partial)
  expect_identical(res, res_with_row_means)

  res_with_shuffled_row_means <- normalize_tfidf(
    m2,
    feature_means = row_means_shuffled
  )
  expect_identical(res_with_row_means, res_with_shuffled_row_means, res)

  res_with_row_means_with_extra_element <- normalize_tfidf(
    m2,
    feature_means = row_means_plus_one
  )
  expect_identical(res, res_with_row_means_with_extra_element)

  # Check cases where names exists in either row means xor rownames(mat)
  # check where both don't have names
  res_with_unnamed_row_means <- normalize_tfidf(
    m2,
    feature_means = row_means_no_names
  )
  expect_identical(res_with_unnamed_row_means, res)
  rownames(m2) <- NULL
  res_with_unnamed_row_names <- normalize_tfidf(m2, feature_means = row_means)
  res_with_unnamed_row_names_row_means <- normalize_tfidf(
    m2,
    feature_means = row_means_no_names
  )
  rownames(res) <- NULL
  expect_identical(
    as(res_with_unnamed_row_names, "dgCMatrix"),
    as(res, "dgCMatrix")
  )
  expect_identical(
    as(res_with_unnamed_row_names_row_means, "dgCMatrix"),
    as(res, "dgCMatrix")
  )
})

test_that("normalize_log works", {
  m <- generate_sparse_matrix(5, 5)
  res_dgc <- m %*% Matrix::diag(1 / Matrix::colSums(m)) %>% as("dgCMatrix")
  m2 <- as(m, "IterableMatrix")
  # Test that default params yield the same as log1p on dgCMatrix
  res_1 <- as(normalize_log(m2), "dgCMatrix")
  expect_equal(res_1, log1p(res_dgc * 1e4), tolerance = 1e-6)

  # Test that changing scale factor works
  res_2 <- as(normalize_log(m2, scale_factor = 1e5), "dgCMatrix")
  res_2_partial <- as(normalize_log(scale_factor = 1e5)(m2), "dgCMatrix")
  expect_equal(res_2, log1p(res_dgc * 1e5), tolerance = 1e-6)
})

test_that("normalize_log works on datasets", {
  dataset1 <- create_test_dataset(
    rna_features = 5,
    atac_features = 6,
    cells = 5,
    cell_prefix = "cellA",
    rna_val_method = "pois",
    atac_val_method = "pois"
  )
  expected_res <- normalize_log(dataset1[["RNA", ]])
  res_with_new_dataset <- normalize_log(
    dataset1,
    assay_name = "RNA",
    output_assay_name = "RNA_log"
  )
  expect_true("RNA_log" %in% get_assay_names(res_with_new_dataset))
  expect_equal(
    as(res_with_new_dataset[["RNA_log", ]], "dgCMatrix"),
    as(expected_res, "dgCMatrix"),
    tolerance = 1e-6
  )
  res_with_overwrite <- normalize_log(
    dataset1,
    assay_name = "RNA"
  )
  expect_true("RNA" %in% get_assay_names(res_with_overwrite))
  expect_equal(
    as(res_with_overwrite[["RNA", ]], "dgCMatrix"),
    as(expected_res, "dgCMatrix"),
    tolerance = 1e-6
  )
})

test_that('normalize_log works on projects', {
  proj <- test_project
  # For case where we're taking the entire assay
  res_matrix <- normalize_log(proj[["RNA", ]])
  res_project_new_assay <- normalize_log(
    proj,
    assay_name = "RNA",
    output_assay_name = "RNA_log"
  )
  expect_true("RNA_log" %in% get_assay_names(res_project_new_assay))
  expect_equal(
    as(res_project_new_assay[["RNA_log", ]], "dgCMatrix"),
    as(res_matrix, "dgCMatrix"),
    tolerance = 1e-6
  )
  res_project_overwrite <- normalize_log(
    proj,
    assay_name = "RNA"
  )
  expect_true("RNA" %in% get_assay_names(res_project_overwrite))
  expect_equal(
    as(res_project_overwrite[["RNA", ]], "dgCMatrix"),
    as(res_matrix, "dgCMatrix"),
    tolerance = 1e-6
  )
  # single dataset
  res_matrix_single_dataset <- normalize_log(proj[["RNA", 'dataset_1']])
  res_matrix_multiple_datasets <- normalize_log(proj[[
    "RNA",
    c('dataset_1', 'dataset_3')
  ]])
  res_project_single_dataset <- normalize_log(
    proj,
    assay_name = "RNA",
    dataset_names = "dataset_1",
    output_assay_name = "RNA_log"
  )
  expect_true(
    "RNA_log" %in%
      get_assay_names(
        select_dataset(
          res_project_single_dataset,
          "dataset_1"
        )
      )
  )
  expect_false(
    "RNA_log" %in%
      get_assay_names(
        select_dataset(
          res_project_single_dataset,
          "dataset_2"
        )
      )
  )
  expect_equal(
    as(res_project_single_dataset[["RNA_log", 'dataset_1']], "dgCMatrix"),
    as(res_matrix_single_dataset, "dgCMatrix")
  )
  res_project_multiple_datasets <- normalize_log(
    proj,
    assay_name = "RNA",
    dataset_names = c('dataset_1', 'dataset_3'),
    output_assay_name = "RNA_log"
  )
  expect_true(
    "RNA_log" %in%
      get_assay_names(
        select_dataset(
          res_project_multiple_datasets,
          "dataset_3"
        )
      )
  )
  expect_false(
    "RNA_log" %in%
      get_assay_names(
        select_dataset(
          res_project_multiple_datasets,
          "dataset_2"
        )
      )
  )
})


test_that("normalize_tfidf works on MarchRDataset (new assay, overwrite, return_matrix)", {
  dataset1 <- create_test_dataset(
    rna_features = 5,
    atac_features = 6,
    cells = 7,
    cell_prefix = "cellA",
    rna_val_method = "pois",
    atac_val_method = "pois"
  )

  # Matrix-level ground truth (RNA assay)
  expected <- normalize_tfidf(dataset1[["RNA", ]])

  # New assay path
  ds_new <- normalize_tfidf(
    dataset1,
    assay_name = "RNA",
    output_assay_name = "RNA_tfidf"
  )
  expect_true("RNA_tfidf" %in% get_assay_names(ds_new))
  expect_equal(
    as(ds_new[["RNA_tfidf", ]], "dgCMatrix"),
    as(expected, "dgCMatrix"),
    tolerance = 1e-6
  )

  # Overwrite in place
  ds_over <- normalize_tfidf(dataset1, assay_name = "RNA")
  expect_true("RNA" %in% get_assay_names(ds_over))
  expect_equal(
    as(ds_over[["RNA", ]], "dgCMatrix"),
    as(expected, "dgCMatrix"),
    tolerance = 1e-6
  )

  # return_matrix = TRUE yields matrix-like and equals expected
  ds_mat_only <- normalize_tfidf(
    dataset1,
    assay_name = "RNA",
    return_matrix = TRUE
  )
  expect_s4_class(ds_mat_only, "IterableMatrix")
  expect_equal(
    as(ds_mat_only, "dgCMatrix"),
    as(expected, "dgCMatrix"),
    tolerance = 1e-6
  )
})

test_that("normalize_tfidf on MarchRDataset respects feature_means (named/unnamed/shuffled)", {
  dataset1 <- create_test_dataset(
    rna_features = 6,
    atac_features = 5,
    cells = 8,
    rna_val_method = "pois",
    atac_val_method = "pois"
  )

  # Compute feature means on the dataset RNA matrix
  rna_mat <- dataset1[["RNA", ]]
  fm <- matrix_stats(rna_mat, row_stats = "mean")$row_stats["mean", ]
  names(fm) <- rownames(rna_mat) # ensure named

  # Default vs passing named fm
  ds_default <- normalize_tfidf(
    dataset1,
    assay_name = "RNA",
    return_matrix = TRUE
  )
  ds_with_fm <- normalize_tfidf(
    dataset1,
    assay_name = "RNA",
    return_matrix = TRUE,
    feature_means = fm
  )
  expect_equal(
    as(ds_default, "dgCMatrix"),
    as(ds_with_fm, "dgCMatrix"),
    tolerance = 1e-6
  )

  # Shuffled names should still match
  fm_shuffled <- fm[sample(seq_along(fm))]
  ds_with_fm_shuf <- normalize_tfidf(
    dataset1,
    assay_name = "RNA",
    return_matrix = TRUE,
    feature_means = fm_shuffled
  )
  expect_equal(
    as(ds_default, "dgCMatrix"),
    as(ds_with_fm_shuf, "dgCMatrix"),
    tolerance = 1e-6
  )

  # Extra element in fm (as long as all rownames present) should be ignored
  fm_plus <- c(fm, extra_row = 1)
  ds_with_fm_plus <- normalize_tfidf(
    dataset1,
    assay_name = "RNA",
    return_matrix = TRUE,
    feature_means = fm_plus
  )
  expect_equal(
    as(ds_default, "dgCMatrix"),
    as(ds_with_fm_plus, "dgCMatrix"),
    tolerance = 1e-6
  )

  # Wrong length without names should error
  fm_bad <- unname(fm)[-1]
  expect_error(
    normalize_tfidf(
      dataset1,
      assay_name = "RNA",
      return_matrix = TRUE,
      feature_means = fm_bad
    )
  )
})

test_that("normalize_tfidf works on MarchRProject across all datasets (combined behavior)", {
  proj <- test_project

  # Ground truth: normalize after concatenating the whole RNA assay across datasets
  combined_truth <- normalize_tfidf(proj[["RNA", ]])

  # New assay across project
  proj_new <- normalize_tfidf(
    proj,
    assay_name = "RNA",
    output_assay_name = "RNA_tfidf"
  )
  expect_true("RNA_tfidf" %in% get_assay_names(proj_new))
  expect_equal(
    as(proj_new[["RNA_tfidf", ]], "dgCMatrix"),
    as(combined_truth, "dgCMatrix"),
    tolerance = 1e-6
  )

  # Overwrite in place
  proj_over <- normalize_tfidf(proj, assay_name = "RNA")
  expect_true("RNA" %in% get_assay_names(proj_over))
  expect_equal(
    as(proj_over[["RNA", ]], "dgCMatrix"),
    as(combined_truth, "dgCMatrix"),
    tolerance = 1e-6
  )

  # return_matrix = TRUE returns per-dataset list whose cbind equals combined truth
  res_list <- normalize_tfidf(proj, assay_name = "RNA", return_matrix = TRUE)
  expect_true(is.list(res_list))
  expect_setequal(names(res_list), names(proj$datasets))
  recombined <- do.call(cbind, res_list)
  expect_equal(
    as(recombined, "dgCMatrix"),
    as(combined_truth, "dgCMatrix"),
    tolerance = 1e-6
  )
})

test_that("normalize_tfidf on MarchRProject respects dataset_names subset", {
  proj <- test_project
  subset_names <- c("dataset_1", "dataset_3")

  # Ground truth for subset only (concatenate only those datasets)
  subset_truth <- normalize_tfidf(proj[["RNA", subset_names]])

  proj_sub <- normalize_tfidf(
    proj,
    assay_name = "RNA",
    dataset_names = subset_names,
    output_assay_name = "RNA_tfidf"
  )

  # Only selected datasets should have the new assay
  expect_true(
    "RNA_tfidf" %in%
      get_assay_names(select_dataset(proj_sub, "dataset_1"))
  )
  expect_true(
    "RNA_tfidf" %in%
      get_assay_names(select_dataset(proj_sub, "dataset_3"))
  )
  expect_false(
    "RNA_tfidf" %in%
      get_assay_names(select_dataset(proj_sub, "dataset_2"))
  )

  # Combined across just the subset should equal subset_truth
  expect_equal(
    as(proj_sub[["RNA_tfidf", subset_names]], "dgCMatrix"),
    as(subset_truth, "dgCMatrix"),
    tolerance = 1e-6
  )
})

test_that("normalize_tfidf on MarchRProject with feature_means matches default when fm computed on combined matrix", {
  proj <- test_project
  # Compute feature means on the concatenated RNA matrix
  comb_mat <- proj[["RNA", ]]
  fm <- matrix_stats(comb_mat, row_stats = "mean")$row_stats["mean", ]
  names(fm) <- rownames(comb_mat)

  proj_default <- normalize_tfidf(
    proj,
    assay_name = "RNA",
    output_assay_name = "RNA_tfidf_default"
  )
  proj_with_fm <- normalize_tfidf(
    proj,
    assay_name = "RNA",
    output_assay_name = "RNA_tfidf_fm",
    feature_means = fm
  )

  expect_equal(
    as(proj_default[["RNA_tfidf_default", ]], "dgCMatrix"),
    as(proj_with_fm[["RNA_tfidf_fm", ]], "dgCMatrix"),
    tolerance = 1e-6
  )

  # Shuffled names still identical
  fm_shuf <- fm[sample(seq_along(fm))]
  proj_with_fm_shuf <- normalize_tfidf(
    proj,
    assay_name = "RNA",
    output_assay_name = "RNA_tfidf_fm_shuf",
    feature_means = fm_shuf
  )
  expect_equal(
    as(proj_default[["RNA_tfidf_default", ]], "dgCMatrix"),
    as(proj_with_fm_shuf[["RNA_tfidf_fm_shuf", ]], "dgCMatrix"),
    tolerance = 1e-6
  )
})

test_that("normalize_tfidf on MarchRProject with single dataset in dataset_names matches dataset-level call", {
  proj <- test_project
  ds_name <- "dataset_1"

  # Ground truth: dataset-level normalization for that dataset

  ds_truth <- normalize_tfidf(proj[["RNA", ds_name]])

  proj_one <- normalize_tfidf(
    proj,
    assay_name = "RNA",
    dataset_names = ds_name,
    output_assay_name = "RNA_tfidf"
  )

  expect_true(
    "RNA_tfidf" %in%
      get_assay_names(select_dataset(proj_one, ds_name))
  )
  expect_equal(
    as(proj_one[["RNA_tfidf", ds_name]], "dgCMatrix"),
    as(ds_truth, "dgCMatrix"),
    tolerance = 1e-6
  )
})

test_that("normalize_tfidf uses a supplied read_depth", {
  set.seed(3)
  mat <- create_small_matrix(nrow = 20, ncol = 6, val_method = "pois")
  stats <- matrix_stats(mat, row_stats = "mean", col_stats = "mean")
  depth <- stats$col_stats["mean", ] * nrow(mat)
  plain <- as.matrix(normalize_tfidf(mat))

  expect_identical(
    as.matrix(normalize_tfidf(mat, feature_means = stats$row_stats["mean", ], read_depth = depth)), plain
  )
  expect_false(identical(as.matrix(normalize_tfidf(mat, read_depth = 2 * depth)), plain))
  expect_error(normalize_tfidf(mat, read_depth = depth[-1]))
})
