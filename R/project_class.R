########################################################################
# Genome Definition
########################################################################
new_Genome <- function(
  chromosome_size = list(),
  annotations = list(),
  sequence = character(0)
) {
  genome_object <- list(
    chromosome_size = chromosome_size,
    annotations = annotations,
    sequence = sequence
  )
  return(structure(genome_object, class = c("Genome")))
}

validate_Genome <- function(x) {
  # Check chromosome_size
  cs <- x$chromosome_size
  if (length(cs) > 0) {
    assertthat::assert_that(
      is.data.frame(cs),
      all(c("chr", "start", "end") %in% colnames(cs)),
      is.character(cs$chr),
      is.numeric(cs$start),
      is.numeric(cs$end),
      all(cs$end > cs$start)
    )
  }
  return(x)
}

#' Create a MarchR genome reference
#'
#' `Genome()` creates the reference-genome component stored in a
#' [MarchRProject()]. In most workflows, start with an empty genome and populate
#' it with [set_chrom_sizes()], [set_gene_annotations()], [set_blacklist()], and
#' [set_genome_sequence()].
#'
#' @param chromosome_size A data frame with `chr`, `start`, and `end` columns,
#'   or an empty list for an unconfigured genome.
#' @param annotations A named list of genome annotation tables, typically
#'   populated with [set_gene_annotations()].
#' @param sequence A character vector naming the configured `BSgenome` package,
#'   or `character(0)` when no sequence reference is configured.
#'
#' @return A validated object of class `Genome`.
#' @family core classes
#' @export
#'
#' @examples
#' genome <- Genome(
#'   chromosome_size = data.frame(
#'     chr = "chr1",
#'     start = 0,
#'     end = 248956422
#'   )
#' )
#' genome
Genome <- function(
  chromosome_size = list(),
  annotations = list(),
  sequence = character(0)
) {
  genome_object <- new_Genome(chromosome_size, annotations, sequence)
  return(validate_Genome(genome_object))
}

#' @export
print.Genome <- function(x, ...) {
  if (
    length(x$chromosome_size) == 0 &&
      length(x$annotations) == 0 &&
      length(x$sequence) == 0
  ) {
    cat("Empty genome object\n")
    return()
  }
  cat("Genome object: \n")
  if (length(x$chromosome_size) > 0) {
    cat("  Chromosomes: \n")
    cat(pretty_print_vector(
      x$chromosome_size$chr,
      prefix = "    "
    ))
    cat("\n")
  }
  if (length(x$annotations) > 0) {
    cat("  Annotation names: \n")
    cat(pretty_print_vector(
      names(x$annotations),
      prefix = "    "
    ))
    cat("\n")
  }
  if (length(x$sequence) > 0) {
    cat("  Sequence: \n")
    cat(paste0("    ", x$sequence))
    cat("\n")
  }
}

########################################################################
# MarchRDataset Definition
########################################################################
new_MarchRDataset <- function(
  matrices = list(),
  fragments = list(),
  cell_metadata = NULL,
  qc_frags = list(),
  qc_matrices = list(),
  doublet_data = NULL
) {
  dataset_object <- list(
    matrices = matrices,
    fragments = fragments,
    cell_metadata = cell_metadata,
    qc_frags = qc_frags,
    qc_matrices = qc_matrices,
    doublet_data = doublet_data,
    feature_totals = list(),
    cells_matching = TRUE
  )
  return(structure(dataset_object, class = c("MarchRDataset")))
}

validate_MarchRDataset <- function(x) {
  x
}

#' Create a MarchR dataset
#'
#' `MarchRDataset()` represents one biological dataset within a
#' [MarchRProject()]. It stores aligned assay matrices, fragment objects,
#' per-cell metadata, and quality-control results. Most users create an empty
#' dataset through [insert_dataset()] and then add matrices or fragments with
#' [add_matrix()] and [add_fragments()].
#'
#' @param matrices A named list of feature-by-cell matrix assays.
#' @param fragments A named list of BPCells fragment objects.
#' @param cell_metadata A data frame of per-cell metadata whose row names are
#'   cell identifiers, or `NULL`.
#' @param qc_frags A named list of fragment quality-control results.
#' @param qc_matrices A named list of matrix quality-control results.
#' @param doublet_data Doublet-scoring results created by
#'   [add_doublet_scores()], or `NULL`.
#'
#' @return A validated object of class `MarchRDataset`.
#' @family core classes
#' @export
#'
#' @examples
#' dataset <- MarchRDataset()
#' dataset
MarchRDataset <- function(
  matrices = list(),
  fragments = list(),
  cell_metadata = NULL,
  qc_frags = list(),
  qc_matrices = list(),
  doublet_data = NULL
) {
  bpcells_dataset_object <- new_MarchRDataset(
    matrices = matrices,
    fragments = fragments,
    cell_metadata = cell_metadata,
    qc_frags = qc_frags,
    qc_matrices = qc_matrices,
    doublet_data = doublet_data
  )
  return(validate_MarchRDataset(bpcells_dataset_object))
}

#' @export
print.MarchRDataset <- function(x) {
  cat("MarchRDataset Object\n")
  # Return the number of cells in the dataset
  cell_alignment_status <- validate_cell_alignment(x)
  if (!cell_alignment_status) {
    cat("Cells unaligned, consider using `align_matrix()` \n")
  } else {
    cat(paste0(length(cell_names(x)), " cells:\n"))
    cat(paste0("  ", pretty_print_vector(cell_names(x), max_len = 5), "\n"))
  }
  cat(paste0(
    length(x$matrices),
    " Assays",
    ifelse(length(x$matrices) > 0, ":", ""),
    "\n"
  ))
  # If assays is defined
  if (length(x$matrices) > 0) {
    for (mat_name in names(x$matrices)) {
      cat(sprintf(
        "  %s: %s features %s\n",
        mat_name,
        nrow(x$matrices[[mat_name]]),
        ifelse(
          cell_alignment_status,
          "",
          paste0("with ", ncol(x$matrices[[mat_name]]), " cells")
        )
      ))
    }
  }
  cat(paste0(
    length(x$fragments),
    ifelse(length(x$fragments) == 1, " Fragment object", " Fragment objects"),
    ifelse(length(x$fragments) > 0, ":", ""),
    "\n"
  ))
  if (length(x$fragments) > 0) {
    for (frags_name in names(x$fragments)) {
      cat(sprintf(
        "  %s: %s chromosome%s %s\n",
        frags_name,
        length(chrNames(x$fragments[[frags_name]])),
        ifelse(length(chrNames(x$fragments[[frags_name]])) == 1, "", "s"),
        ifelse(
          cell_alignment_status,
          "",
          paste0(
            "with ",
            length(cellNames(x$fragments[[frags_name]])),
            " cells"
          )
        )
      ))
    }
  }
  if (!is.null(x$cell_metadata)) {
    cat(paste0("Metadata with ", ncol(x$cell_metadata), " features\n"))
    cat(paste0("\t", pretty_print_vector(colnames(x$cell_metadata)), "\n"))
  }
}

########################################################################
# MarchRProject Definition
########################################################################
new_MarchRProject <- function(
  dir,
  genome = Genome(),
  datasets = list(),
  feature_metadata = list(),
  dim_reductions = list(),
  embeddings = list(),
  marker_results = list(),
  group_coverages = list(),
  peak_set = NULL,
  peak_annotations = list(),
  background_peaks = NULL,
  kmer_bias = list(),
  impute_weights = NULL,
  co_accessibility = NULL,
  peak2gene_links = NULL,
  threads = numeric(0)
) {
  project_object <- list(
    dir = dir,
    genome = genome,
    datasets = datasets,
    feature_metadata = feature_metadata,
    dim_reductions = dim_reductions,
    embeddings = embeddings,
    marker_results = marker_results,
    group_coverages = group_coverages,
    peak_set = peak_set,
    peak_annotations = peak_annotations,
    background_peaks = background_peaks,
    kmer_bias = kmer_bias,
    impute_weights = impute_weights,
    co_accessibility = co_accessibility,
    peak2gene_links = peak2gene_links,
    project_attr = list(
      threads = threads,
      cells_matching = list(),
      feats_matching = list()
    )
  )
  return(structure(project_object, class = c("MarchRProject")))
}

validate_MarchRProject <- function(x) {
  # Check genomes
  assert_for(x$genome, c("Genome", "NULL"))

  # Check datasets
  assert_for(x$datasets, "MarchRDataset")
  assertthat::assert_that(inherits(x$feature_metadata, "list"))

  # Initialize dim_reductions if it doesn't exist (for backward compatibility)
  if ("dim_reductions" %in% names(x)) {
    assertthat::assert_that(inherits(x$dim_reductions, "list"))
  }

  if ("embeddings" %in% names(x)) {
    assertthat::assert_that(
      inherits(x$embeddings, "list"),
      msg = "embeddings must be a list"
    )
  }

  # Check group_coverages
  if ("group_coverages" %in% names(x)) {
    assertthat::assert_that(inherits(x$group_coverages, "list"))
  }

  # Check peak_set
  if (!is.null(x$peak_set)) {
    assertthat::assert_that(
      inherits(x$peak_set, "data.frame"),
      msg = "peak_set must be a data.frame or NULL"
    )
  }

  # Check peak_annotations
  if ("peak_annotations" %in% names(x)) {
    assertthat::assert_that(
      inherits(x$peak_annotations, "list"),
      msg = "peak_annotations must be a list"
    )
  }

  # Check background_peaks
  if ("background_peaks" %in% names(x) && !is.null(x$background_peaks)) {
    assertthat::assert_that(
      is.matrix(x$background_peaks) ||
        inherits(x$background_peaks, "MarchRBinBackground"),
      msg = "background_peaks must be a matrix, a MarchRBinBackground, or NULL"
    )
  }

  if ("kmer_bias" %in% names(x)) {
    assertthat::assert_that(
      inherits(x$kmer_bias, "list"),
      msg = "kmer_bias must be a list"
    )
  }

  if (!is.null(x$impute_weights)) {
    assertthat::assert_that(
      inherits(x$impute_weights, "list"),
      msg = "impute_weights must be a list or NULL"
    )
  }

  # Check co_accessibility
  if ("co_accessibility" %in% names(x) && !is.null(x$co_accessibility)) {
    assertthat::assert_that(
      inherits(x$co_accessibility, "data.frame"),
      msg = "co_accessibility must be a data.frame or NULL"
    )
  }

  # Check peak2gene_links
  if ("peak2gene_links" %in% names(x) && !is.null(x$peak2gene_links)) {
    assertthat::assert_that(
      inherits(x$peak2gene_links, "data.frame"),
      msg = "peak2gene_links must be a data.frame or NULL"
    )
  }

  return(x)
}

#' Create a MarchR project
#'
#' `MarchRProject()` is the top-level container for one or more
#' [MarchRDataset()] objects plus their shared genome, dimensional reductions,
#' metadata, and analysis results.
#'
#' Supply a durable `dir` for real analyses. The default `tempdir()` is useful
#' for examples and tests, but its contents can disappear when the R session
#' ends. Use [save_project()] to create a self-contained saved project.
#'
#' @param dir Directory used for disk-backed project artifacts. Defaults to
#'   `tempdir()` for temporary/example projects.
#' @param genome A [Genome()] object shared by the project.
#' @param datasets A named list of [MarchRDataset()] objects.
#' @param feature_metadata A named list of per-assay feature metadata.
#' @param dim_reductions A named list of fitted dimensional-reduction objects.
#' @param embeddings A named project-level registry of fitted embedding models.
#' @param marker_results A named list of marker-analysis results.
#' @param group_coverages A named list of pseudobulk group coverages.
#' @param peak_set A peak-set data frame or `NULL`.
#' @param peak_annotations A named list of peak annotations.
#' @param background_peaks A background-peak matrix, a `MarchRBinBackground`
#'   bins list, or `NULL`.
#' @param kmer_bias A named list of k-mer bias results.
#' @param impute_weights Imputation weights or `NULL`.
#' @param co_accessibility A co-accessibility result data frame or `NULL`.
#' @param peak2gene_links A peak-to-gene result data frame or `NULL`.
#' @param threads Optional project-level thread setting. Use [set_threads()] for
#'   the session-global default.
#'
#' @return A validated object of class `MarchRProject`.
#' @family core classes
#' @seealso [insert_dataset()], [save_project()], [load_project()]
#' @export
#'
#' @examples
#' project_dir <- tempfile("marchr-project-")
#' dir.create(project_dir)
#' project <- MarchRProject(dir = project_dir)
#' project <- insert_dataset(project, dataset_name = "sample1")
#' project
MarchRProject <- function(
  dir = tempdir(),
  genome = Genome(),
  datasets = list(),
  feature_metadata = list(),
  dim_reductions = list(),
  embeddings = list(),
  marker_results = list(),
  group_coverages = list(),
  peak_set = NULL,
  peak_annotations = list(),
  background_peaks = NULL,
  kmer_bias = list(),
  impute_weights = NULL,
  co_accessibility = NULL,
  peak2gene_links = NULL,
  threads = numeric(0)
) {
  project_object <- new_MarchRProject(
    dir = dir,
    genome = genome,
    datasets = datasets,
    feature_metadata = feature_metadata,
    dim_reductions = dim_reductions,
    embeddings = embeddings,
    marker_results = marker_results,
    group_coverages = group_coverages,
    peak_set = peak_set,
    peak_annotations = peak_annotations,
    background_peaks = background_peaks,
    kmer_bias = kmer_bias,
    impute_weights = impute_weights,
    co_accessibility = co_accessibility,
    peak2gene_links = peak2gene_links,
    threads = threads
  )
  return(validate_MarchRProject(project_object))
}

# Helper function to print dataset information
print_dataset_info <- function(x, dataset_name, cell_alignment) {
  dataset <- x$datasets[[dataset_name]]
  cell_alignment_status <- cell_alignment[[dataset_name]]

  if (cell_alignment_status) {
    cell_count <- length(cell_names(dataset))
    cells <- cell_names(dataset)
    cell_info <- sprintf(
      "%d cells: %s",
      cell_count,
      pretty_print_vector(cells, max_len = 5)
    )
  } else {
    cell_info <- "cells unaligned"
  }

  cat(sprintf("  %s:\n", dataset_name))
  cat(sprintf("    %s\n", cell_info))

  # Print assay information
  if (length(dataset$matrices) > 0) {
    cat(sprintf(
      "    Assays: %s\n",
      pretty_print_vector(names(dataset$matrices))
    ))
  }

  # Print fragment info
  if (length(dataset$fragments) > 0) {
    cat(sprintf(
      "    Fragments: %s\n",
      pretty_print_vector(names(dataset$fragments))
    ))
  }

  # Print cell metadata information
  if (!is.null(dataset$cell_metadata)) {
    n_meta_features <- ncol(dataset$cell_metadata)
    meta_names <- colnames(dataset$cell_metadata)
    cat(sprintf(
      "    Cell metadata: %d features (%s)\n",
      n_meta_features,
      pretty_print_vector(meta_names, max_len = 3)
    ))
  }
}

# Helper function to print datasets section
print_datasets_section <- function(x) {
  cat(sprintf(
    "%d Dataset%s%s\n",
    length(x$datasets),
    ifelse(length(x$datasets) == 1, "", "s"),
    ifelse(length(x$datasets) > 0, ":", "")
  ))

  if (length(x$datasets) > 0) {
    cell_alignment <- validate_cell_alignment(x)
    for (dataset_name in names(x$datasets)) {
      print_dataset_info(x, dataset_name, cell_alignment)
    }
    if (all(unlist(cell_alignment))) {
      cat("All datasets aligned.\n")
    }
  }
}

# Helper function to get assay feature information
get_assay_feature_info <- function(x, assay_name) {
  feature_counts <- c()
  missing_datasets <- c()

  for (dataset_name in names(x$datasets)) {
    if (assay_name %in% names(x$datasets[[dataset_name]]$matrices)) {
      n_features <- nrow(x$datasets[[dataset_name]]$matrices[[assay_name]])
      feature_counts <- c(feature_counts, n_features)
    } else {
      missing_datasets <- c(missing_datasets, dataset_name)
    }
  }

  # Determine if feature counts are consistent
  unique_counts <- unique(feature_counts)
  if (length(unique_counts) == 1) {
    feature_info <- sprintf("%d features", unique_counts[1])
  } else {
    feature_info <- "number of features vary"
  }

  return(list(
    feature_info = feature_info,
    missing_datasets = missing_datasets
  ))
}

# TRUE if reading `mat` computes values; subsets and renames of stored data count as stored.
.computed_on_read <- function(mat) {
  while (is(mat, "MatrixSubset") || is(mat, "RenameDims")) mat <- mat@matrix
  leaves <- all_matrix_inputs(mat)
  is(mat, "TileMatrix") || is(mat, "PeakMatrix") ||
    length(leaves) != 1L || !identical(leaves[[1]], mat)
}

# Helper function to print a single assay
print_assay_info <- function(x, assay_name) {
  assay_info <- get_assay_feature_info(x, assay_name)

  # Build missing datasets string
  missing_dataset_str <- ""
  if (length(assay_info$missing_datasets) > 0) {
    missing_dataset_str <- paste0(
      sprintf(
        " (missing in datasets: %s)",
        pretty_print_vector(assay_info$missing_datasets, max_len = 3)
      )
    )
  }

  mats <- Filter(Negate(is.null), lapply(x$datasets, function(ds) ds$matrices[[assay_name]]))
  read_tag <- if (length(mats) > 0 && .computed_on_read(mats[[1]])) " (computed when read)" else ""
  assay_line <- sprintf(
    "  %s%s: %s\n    %s\n",
    assay_name,
    read_tag,
    missing_dataset_str,
    assay_info$feature_info
  )
  cat(assay_line)

  # Add feature metadata info if available for this assay
  if (assay_name %in% names(x$feature_metadata)) {
    feature_meta <- x$feature_metadata[[assay_name]]
    if (!is.null(feature_meta) && ncol(feature_meta) > 0) {
      meta_names <- colnames(feature_meta)
      cat(paste0(
        sprintf(
          "    Feature metadata: %d columns (%s)\n",
          ncol(feature_meta),
          pretty_print_vector(meta_names, max_len = 3)
        )
      ))
    }
  }
}

# Helper function to print assays section
print_assays_section <- function(x) {
  all_assays <- get_assay_names(x)
  if (length(all_assays) > 0) {
    cat("Assays:\n")
    for (assay_name in all_assays) {
      print_assay_info(x, assay_name)
    }
  }

  # Check assay alignment
  unaligned_assays <- character(0)
  assay_alignment <- validate_assay_alignment(x)
  for (assay_name in names(assay_alignment)) {
    if (!assay_alignment[[assay_name]]) {
      unaligned_assays <- c(unaligned_assays, assay_name)
    }
  }
  if (length(unaligned_assays) > 0) {
    cat(sprintf(
      "Unaligned assays: %s\n",
      pretty_print_vector(unaligned_assays, max_len = 5)
    ))
  }
}

# Helper function to print genome information
print_genome_section <- function(x) {
  if (!is.null(x$genome)) {
    print(x$genome)
  }
}

# Helper function to print DimReductions information
print_dimreductions_section <- function(x) {
  if (length(x$dim_reductions) > 0) {
    cat(
      sprintf(
        "DimReductions: %s\n",
        pretty_print_vector(names(x$dim_reductions))
      )
    )
  }
}

# Helper function to print marker results information
print_marker_results_section <- function(x) {
  if (length(x$marker_results) > 0) {
    cat(sprintf(
      "Marker Results: %s\n",
      pretty_print_vector(names(x$marker_results))
    ))
  }
}

# Helper function to print peak set information
print_peak_set_section <- function(x) {
  if (!is.null(x$peak_set) && nrow(x$peak_set) > 0) {
    cat(sprintf("Peak Set: %d peaks\n", nrow(x$peak_set)))
  }
}

# Helper function to print group coverages information
print_group_coverages_section <- function(x) {
  if (length(x$group_coverages) > 0) {
    cat(sprintf(
      "Group Coverages: %s\n",
      pretty_print_vector(names(x$group_coverages))
    ))
  }
}

# Helper function to print peak annotations information.
print_peak_annotations_section <- function(x) {
  if (length(x$peak_annotations) > 0) {
    entries <- vapply(
      x$peak_annotations,
      function(a) sprintf("%s (%s)", a$name, a$type),
      character(1)
    )
    cat("Peak Annotations:\n")
    cat(sprintf("  %s\n", pretty_print_vector(entries, max_len = 5)))
  }
}

# Helper function to print background peaks information.
print_background_peaks_section <- function(x) {
  if (!is.null(x$background_peaks)) {
    bgd    <- x$background_peaks
    method <- attr(bgd, "method") %||% "?"
    if (inherits(bgd, "MarchRBinBackground")) {
      cat(sprintf(
        "Background Peaks: %d peaks in %d bias bins (method = %s)\n",
        length(bgd$peak2bin), length(bgd$bin_density), method
      ))
    } else {
      n_iter <- attr(bgd, "n_iter") %||% ncol(bgd)
      cat(sprintf(
        "Background Peaks: %d peaks x %d iter (method = %s)\n",
        nrow(bgd), n_iter, method
      ))
    }
  }
}

# Helper function to print imputation weights information.
print_impute_weights_section <- function(x) {
  if (!is.null(x$impute_weights)) {
    embedding <- x$impute_weights$params$embedding_name %||% "?"
    n_blocks <- length(x$impute_weights$weights)
    cat(sprintf(
      "Impute Weights: %d block%s (embedding = %s)\n",
      n_blocks, ifelse(n_blocks == 1, "", "s"), embedding
    ))
  }
}

# Helper function to print co-accessibility information.
print_co_accessibility_section <- function(x) {
  if (!is.null(x$co_accessibility)) {
    cat(sprintf("Co-Accessibility: %d links\n", nrow(x$co_accessibility)))
  }
}

# Helper function to print peak-to-gene linkage information.
print_peak2gene_links_section <- function(x) {
  if (!is.null(x$peak2gene_links)) {
    cat(sprintf("Peak2Gene Links: %d links\n", nrow(x$peak2gene_links)))
  }
}

#' @export
print.MarchRProject <- function(x, ...) {
  cat("MarchRProject Object\n")
  cat(sprintf("Directory: %s\n", x$dir))

  print_datasets_section(x)
  print_assays_section(x)
  print_genome_section(x)
  print_dimreductions_section(x)
  print_marker_results_section(x)
  print_group_coverages_section(x)
  print_peak_set_section(x)
  print_peak_annotations_section(x)
  print_background_peaks_section(x)
  print_impute_weights_section(x)
  print_co_accessibility_section(x)
  print_peak2gene_links_section(x)
}
