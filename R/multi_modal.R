########################################################################
# add_combined_dims
########################################################################

#' Combine per-modality embeddings into a joint embedding
#'
#' Combines two or more per-modality dimensionality-reduction embeddings (e.g.
#' ATAC LSI and RNA LSI) into a single joint embedding for multi-omic analysis.
#'
#' @param x (MarchRProject) Project holding the per-modality embedding assays.
#' @param embedding_names (character) Two or more existing embedding assay names to combine.
#' @param output_name (character) Name of the stored combined embedding assay. Default `"CombinedDims"`.
#' @param dim_weights (numeric; optional) Per-modality weight, one per embedding. Default equal weights.
#' @param dataset_names (character) Datasets to operate on. Default all datasets.
#' @param overwrite (logical) Overwrite an existing assay named `output_name`. Default FALSE.
#' @param ... Passed to methods.
#'
#' @return The MarchRProject with the combined embedding stored as an assay named
#'   `output_name` in each selected dataset.
#'
#' @details
#' Each modality is variance-normalized by `1 / sqrt(sum of per-dimension variances)`,
#' where the variances are computed globally across the selected datasets, then scaled
#' by its weight and concatenated. The result is stored as an assay only (no
#' `DimReduction` object), so it must be passed explicitly as `embedding_name` to
#' \code{\link{add_umap}} or \code{\link{add_clusters}}.
#'
#' @section ArchR correspondence:
#' Analogous to ArchR's \code{addCombinedDims()}. MarchR omits ArchR's per-modality
#' \code{dimsToUse}, \code{scaleDims}, and \code{corCutOff} because those are applied
#' at fit time by \code{\link{IterativeLSI}}.
#'
#' @seealso \code{\link{add_umap}} \code{\link{add_clusters}} \code{\link{IterativeLSI}}
#' @export
add_combined_dims <- function(x, ...) {
  UseMethod("add_combined_dims")
}

#' @rdname add_combined_dims
#' @export
add_combined_dims.MarchRProject <- function(
  x,
  embedding_names,
  output_name = "CombinedDims",
  dim_weights = NULL,
  dataset_names = character(0),
  overwrite = FALSE,
  ...
) {
  assert_for(x, "MarchRProject")
  assert_is_character(embedding_names)
  assertthat::assert_that(
    length(embedding_names) >= 2,
    msg = "Provide at least two embedding names to combine."
  )
  assert_is_character(output_name)
  assert_len(output_name, 1)

  if (is.null(dim_weights)) {
    dim_weights <- rep(1, length(embedding_names))
  }
  assert_is_numeric(dim_weights)
  assertthat::assert_that(
    length(dim_weights) == length(embedding_names),
    msg = "dim_weights must have one weight per embedding."
  )

  dataset_names <- select_dataset_names(x, dataset_names)

  for (dset in dataset_names) {
    for (emb in embedding_names) {
      if (!emb %in% names(x$datasets[[dset]]$matrices)) {
        rlang::abort(sprintf(
          "Embedding assay '%s' not found in dataset '%s'. Available assays: %s",
          emb, dset, paste(names(x$datasets[[dset]]$matrices), collapse = ", ")
        ))
      }
    }
  }

  # Extract each modality (cells x dims), variance-normalize globally, weight.
  blocks <- lapply(seq_along(embedding_names), function(i) {
    reduced_dims <- as.matrix(t(x[[embedding_names[i], dataset_names]]))
    norm_factor <- 1 / sqrt(sum(apply(reduced_dims, 2, stats::var)))
    reduced_dims * norm_factor * dim_weights[i]
  })

  combined <- do.call(cbind, blocks)

  add_dimred_embeddings_as_assays(
    x,
    combined,
    dataset_names = dataset_names,
    assay_name = embedding_names[1],
    output_assay_name = output_name,
    overwrite = overwrite
  )
}

########################################################################
# import_feature_matrix_10x()
########################################################################

#' Import a 10x multiome RNA feature matrix into an ATAC dataset
#'
#' Imports the RNA (feature) modality of a 10x multiome HDF5 file into an
#' existing ATAC dataset, aligned by cell barcode.
#'
#' @param x (MarchRProject) Project holding the target ATAC dataset.
#' @param input (character) Path to a 10x feature-barcode HDF5 file.
#' @param dataset_name (character) Target ATAC dataset to import into. Auto-selected if unambiguous.
#' @param matrix_name (character) Output assay name. Default `"GeneExpressionMatrix"`.
#' @param feature_type (character) 10x feature type to keep. Default `"Gene Expression"`.
#' @param genes_to_exclude (character; optional) Features to drop after import, matched by ID or symbol.
#' @param overwrite (logical) Overwrite an existing assay named `matrix_name`. Default FALSE.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", TRUE)}.
#' @param ... Passed to methods.
#'
#' @return The MarchRProject with the RNA assay added to `dataset_name`, both
#'   modalities aligned to shared barcodes.
#'
#' @details
#' Barcodes are intersected between the RNA matrix and the target dataset, dropping
#' non-shared cells from both sides with a message. The RNA assay is added into the
#' existing dataset rather than creating a new one.
#'
#' Feature IDs (the 10x `features/id` field, typically Ensembl IDs) are used as the
#' assay row names, and gene symbols (`features/name`) are stored in the assay's
#' feature metadata under `gene_symbol`. Accordingly, `genes_to_exclude` drops a
#' feature when it matches either the ID or the symbol. When symbols cannot be read
#' from the file, exclusion falls back to ID matching only.
#'
#' @section ArchR correspondence:
#' Analogous to ArchR's \code{import10xFeatureMatrix()}, scoped to a single file.
#'
#' @seealso \code{\link{add_combined_dims}}
#' @export
import_feature_matrix_10x <- function(x, ...) {
  UseMethod("import_feature_matrix_10x")
}

#' @rdname import_feature_matrix_10x
#' @export
import_feature_matrix_10x.MarchRProject <- function(
  x,
  input,
  dataset_name = character(0),
  matrix_name = "GeneExpressionMatrix",
  feature_type = "Gene Expression",
  genes_to_exclude = NULL,
  overwrite = FALSE,
  verbose = getOption("MarchR.verbose", TRUE),
  ...
) {
  .start_log_clock()
  assert_for(x, "MarchRProject")
  assert_is_character(input)
  assert_len(input, 1)
  assert_len(matrix_name, 1)
  assert_len(feature_type, 1)
  assertthat::assert_that(
    file.exists(input),
    msg = sprintf("Input file does not exist: %s", input)
  )

  dataset_name <- select_dataset_names(x, dataset_name)
  assertthat::assert_that(
    length(dataset_name) == 1,
    msg = "Specify a single dataset_name to import RNA into."
  )

  rna <- open_matrix_10x_hdf5(input, feature_type = feature_type)

  # BPCells exposes only Ensembl IDs as rownames; gene symbols are read here from
  # the 10x features/name field via a BPCells internal reader.
  id2sym <- tryCatch({
    ids  <- BPCells:::read_hdf5_string_cpp(input, "matrix/features/id", 16384L)
    syms <- BPCells:::read_hdf5_string_cpp(input, "matrix/features/name", 16384L)
    if (length(ids) == length(syms)) stats::setNames(syms, ids) else NULL
  }, error = function(e) NULL)

  if (is.null(id2sym) && verbose) {
    log_progress(
      "Gene symbols unavailable; genes_to_exclude matched IDs only, no symbol metadata added."
    )
  }

  if (!is.null(genes_to_exclude)) {
    assert_is_character(genes_to_exclude)
    ids_now  <- rownames(rna)
    syms_now <- if (!is.null(id2sym)) unname(id2sym[ids_now]) else rep(NA_character_, length(ids_now))
    drop <- ids_now %in% genes_to_exclude | (!is.na(syms_now) & syms_now %in% genes_to_exclude)
    rna <- rna[!drop, ]
  }

  atac_cells <- cell_names(x$datasets[[dataset_name]])
  atac_bc <- strip_cell_prefix(atac_cells)
  shared <- intersect(atac_bc, colnames(rna))
  assertthat::assert_that(
    length(shared) > 0,
    msg = "No shared barcodes between the RNA matrix and the target dataset."
  )

  if (verbose) {
    log_progress(sprintf(
      "Barcode intersection: %d shared, %d ATAC-only dropped, %d RNA-only dropped.",
      length(shared),
      length(setdiff(atac_bc, shared)),
      length(setdiff(colnames(rna), shared))
    ))
  }

  # Drop ATAC-only cells from the dataset, subset RNA to shared barcodes.
  if (length(setdiff(atac_bc, shared)) > 0) {
    keep_prefixed <- atac_cells[atac_bc %in% shared]
    x$datasets[[dataset_name]] <- subset_cells(
      x$datasets[[dataset_name]], cell_subset = keep_prefixed
    )
  }
  rna <- rna[, shared]

  x <- add_matrix(
    x, rna,
    mat_name = matrix_name,
    dataset_name = dataset_name,
    overwrite = overwrite,
    prefix_cells = TRUE
  )

  if (!is.null(id2sym)) {
    ids_final <- rownames(rna)
    sym_df <- data.frame(
      gene_symbol = unname(id2sym[ids_final]),
      row.names = ids_final,
      stringsAsFactors = FALSE
    )
    x <- add_feature_metadata(x, sym_df, assay_name = matrix_name, overwrite = overwrite)
  }
  x
}
