########################################################################
# Internal helpers
########################################################################

#' Resolve blacklist regions from a source object
#'
#' @param source (Genome, MarchRProject, or NULL) Source to retrieve blacklist
#'   from when \code{blacklist = TRUE}.
#' @param blacklist (logical, data.frame, or GRanges) If \code{TRUE}, retrieves
#'   blacklist from \code{source}. If \code{FALSE} or \code{NULL}, returns
#'   \code{NULL}. If data.frame/GRanges, passes through.
#' @param keep_chr (character; optional) Chromosomes to keep in the blacklist.
#' @return A data.frame/GRanges of blacklist regions, or \code{NULL}.
#' @keywords internal
#' @noRd
resolve_blacklist <- function(source, blacklist, keep_chr = NULL) {
  if (isTRUE(blacklist)) {
    bl <- tryCatch(get_blacklist(source), error = function(e) NULL)
  } else if (isFALSE(blacklist) || is.null(blacklist)) {
    return(NULL)
  } else {
    # Pass through data.frame or GRanges as-is
    bl <- blacklist
  }

  if (!is.null(keep_chr) && !is.null(bl)) {
    if (!is.data.frame(bl)) {
      bl <- as.data.frame(bl)
    }

    chr_col <- if ("chr" %in% colnames(bl)) "chr" else "seqnames"
    bl <- bl[bl[[chr_col]] %in% keep_chr, , drop = FALSE]

    if (nrow(bl) > 0 && all(c("start", "end") %in% colnames(bl))) {
      ord <- order(bl[[chr_col]], bl$end, bl$start)
      bl <- bl[ord, , drop = FALSE]
    }
  }

  bl
}

#' Concatenate and filter a project's fragments
#'
#' Merges fragments across datasets, then drops blacklist regions and unwanted
#' chromosomes. Shared by peak calling and pseudobulk export so both operate on an
#' identical cell and region universe.
#'
#' @param proj (MarchRProject) Project to pull fragments from.
#' @param dataset_names (character) Datasets to include; must already be resolved.
#' @param frags_name (character) Fragment slot name; must already be resolved.
#' @param blacklist (logical, data.frame, or GRanges) Passed to
#'   \code{resolve_blacklist()}. \code{TRUE} pulls the project genome's blacklist.
#' @param exclude_chr (character) Chromosome names to drop.
#' @param verbose (logical) Print progress.
#' @return A lazy \code{IterableFragments} spanning all requested datasets.
#' @keywords internal
#' @noRd
.resolve_project_fragments <- function(
  proj,
  dataset_names,
  frags_name,
  blacklist = TRUE,
  exclude_chr = character(0),
  verbose
) {
  all_frags <- lapply(dataset_names, function(ds) {
    if (frags_name %in% get_fragment_names(proj, ds)) {
      get_fragments(proj, dataset_name = ds, frags_name)
    }
  })
  all_frags <- Filter(Negate(is.null), all_frags)
  if (length(all_frags) == 0) {
    rlang::abort("No fragments found in any dataset.")
  }
  merged_frags <- if (length(all_frags) == 1) {
    all_frags[[1]]
  } else {
    do.call(c, all_frags)
  }

  bl <- resolve_blacklist(proj, blacklist)
  if (!is.null(bl)) {
    merged_frags <- select_regions(merged_frags, bl, invert_selection = TRUE)
  } else if (isTRUE(blacklist) && verbose) {
    .log_step("Skipped blacklist filtering (no blacklist in project genome)")
  }

  if (length(exclude_chr) > 0) {
    keep_chr <- setdiff(chrNames(merged_frags), exclude_chr)
    merged_frags <- select_chromosomes(merged_frags, keep_chr)
  }

  merged_frags
}

#' Resolve chromosome sizes from a source object
#'
#' @param source (Genome, MarchRProject, or NULL) Source to retrieve chrom
#'   sizes from when \code{chrom_sizes} is \code{NULL}.
#' @param chrom_sizes (data.frame or NULL) Explicit chromosome sizes, or
#'   \code{NULL} to retrieve from \code{source}.
#' @param exclude_chr (character) Chromosome names to exclude.
#' @return A data.frame of chromosome sizes.
#' @keywords internal
#' @noRd
resolve_chrom_sizes <- function(source, chrom_sizes, exclude_chr = character(0)) {
  if (is.null(chrom_sizes)) {
    chrom_sizes <- get_chrom_sizes(source)
  }
  assertthat::assert_that(
    is.data.frame(chrom_sizes),
    msg = "chrom_sizes must be a data.frame or resolvable from genome/project."
  )
  if (length(exclude_chr) > 0) {
    # Handle both 'chr' and 'seqnames' column conventions
    chr_col <- if ("chr" %in% colnames(chrom_sizes)) "chr" else "seqnames"
    chrom_sizes <- chrom_sizes[!chrom_sizes[[chr_col]] %in% exclude_chr, ]
  }
  chrom_sizes
}

########################################################################
# add_tile_matrix() method definition
########################################################################

#' Add a tile matrix from fragment data
#'
#' @param proj (MarchRProject or MarchRDataset) Object containing fragments.
#' @param ranges (data.frame; optional) Genomic ranges for tiling. If provided,
#'   \code{tile_size}, \code{blacklist}, \code{exclude_chr}, and
#'   \code{chrom_sizes} are ignored.
#' @param blacklist (logical, data.frame, or GRanges) Blacklist regions to
#'   exclude. \code{TRUE} retrieves from genome/project; \code{FALSE} skips.
#' @param chrom_sizes (data.frame; optional) Chromosome sizes. If not provided,
#'   uses genome/project chromosome sizes.
#' @param exclude_chr (character) Chromosomes to exclude. Default:
#'   \code{c("chrM", "chrY")}.
#' @param tile_size (numeric) Tile width in base pairs. Default: 500.
#' @param mode (character) One of \code{"insertions"} or \code{"fragments"}.
#' @param materialize (logical) If \code{TRUE}, compute the tile matrix once and store it on disk;
#'   if \code{FALSE}, keep it lazy and recompute it from fragments on every read. Default: \code{TRUE}.
#' @param return_matrix (logical) If \code{TRUE}, returns the lazy
#'   \code{IterableMatrix} computed from fragments, without adding it to the object.
#' @param ... Must be empty; other arguments are an error.
#' @return Modified object with the tile matrix assay, or the lazy \code{IterableMatrix} if
#'   \code{return_matrix = TRUE}.
#' @details Wraps \code{BPCells::tile_matrix()} to produce a tiles x cells
#'   count matrix from fragment data. The matrix is written column-major (each
#'   cell stored contiguously) with \code{BPCells::transpose_storage_order()}.
#'   Writing needs temporary disk space next to the output, about the size of the matrix.
#'   The stored matrix leaves out its tile names; they are rebuilt from the tiling when it is opened.
#'   With \code{materialize = FALSE}, IterativeLSI runs slower and its results can differ
#'   from those on a stored matrix.
#' @name add_tile_matrix
NULL

#' @export
#' @noRd
add_tile_matrix <- function(
  proj,
  ranges = NULL,
  blacklist = TRUE,
  chrom_sizes = NULL,
  exclude_chr = c("chrM", "chrY"),
  tile_size = 500,
  mode = c("insertions", "fragments"),
  binarize = FALSE,
  materialize = TRUE,
  return_matrix = FALSE,
  ...
) {
  UseMethod("add_tile_matrix")
}

#' @rdname add_tile_matrix
#' @param genome (Genome; optional) Genome object for chromosome sizes and
#'   blacklist. Required for MarchRDataset when \code{chrom_sizes} or
#'   \code{blacklist = TRUE} are not provided explicitly.
#' @param frags_name (character) Fragment assay name. Auto-selected if only one
#'   exists.
#' @param output_assay_name (character) Assay name for the tile matrix. Default:
#'   \code{"TileMatrix"}.
#' @param overwrite (logical) If \code{TRUE}, overwrite an existing assay with
#'   the same name. Default: \code{TRUE}.
#' @param binarize (logical) If \code{TRUE}, binarize the tile matrix to 0/1.
#'   Default: \code{FALSE}.
#' @export
add_tile_matrix.MarchRDataset <- function(
  proj,
  frags_name = character(0),
  output_assay_name = "TileMatrix",
  genome = NULL,
  ranges = NULL,
  blacklist = TRUE,
  chrom_sizes = NULL,
  exclude_chr = c("chrM", "chrY"),
  tile_size = 500,
  mode = c("insertions", "fragments"),
  overwrite = TRUE,
  binarize = FALSE,
  materialize = TRUE,
  return_matrix = FALSE,
  ...
) {
  rlang::check_dots_empty()
  assert_for(materialize, "logical")
  if (length(frags_name) == 0) {
    frags_name <- select_fragment_name(proj, frags_name = frags_name)
  }
  mode <- match.arg(mode)

  # Build tiling ranges from chrom_sizes if not provided explicitly
  if (is.null(ranges)) {
    assertthat::assert_that(
      !is.null(chrom_sizes) || is(genome, "Genome"),
      msg = "chrom_sizes or genome must be provided when ranges is NULL."
    )
    source <- if (is(genome, "Genome")) genome else proj
    chrom_sizes <- resolve_chrom_sizes(source, chrom_sizes, exclude_chr)
    ranges <- BPCells::normalize_ranges(chrom_sizes)
    ranges$tile_width <- tile_size
  }

  blacklist <- resolve_blacklist(
    if (is(genome, "Genome")) genome else proj, blacklist
  )

  frags <- get_fragments(proj, frags_name) %>%
    BPCells::select_chromosomes(as.character(ranges$chr))
  if (!is.null(blacklist)) {
    frags <- select_regions(frags, blacklist, invert_selection = TRUE)
  }

  tile_matrix <- BPCells::tile_matrix(
    frags,
    ranges = ranges,
    mode = mode,
    explicit_tile_names = return_matrix || !materialize # stored ones are named on open
  )
  if (binarize) {
    tile_matrix <- BPCells::binarize(tile_matrix)
  }
  if (return_matrix) {
    return(tile_matrix)
  }
  if (!overwrite && output_assay_name %in% names(proj$matrices)) {
    rlang::abort(sprintf("matrix with name %s already exists in dataset", output_assay_name))
  }
  if (materialize) {
    tile_matrix <- .write_tile_matrix(tile_matrix, tempfile(paste0(output_assay_name, "_")), ranges)
  }
  proj <- add_matrix(
    proj,
    tile_matrix,
    mat_name = output_assay_name,
    overwrite = overwrite
  )
  # NULL for a lazy matrix drops stale totals; IterativeLSI counts them on first use.
  proj$feature_totals[[output_assay_name]] <- if (materialize) {
    .compute_feature_totals(tile_matrix, tempdir())
  }
  return(proj)
}

#' @rdname add_tile_matrix
#' @param dataset_names (character) Datasets to process.
#'   Defaults to all datasets with fragments.
#' @param threads (integer) Number of threads to fork dataset materialization.
#'   Default \code{1}. Memory grows with \code{threads}
#' @export
add_tile_matrix.MarchRProject <- function(
  proj,
  frags_name = character(0),
  dataset_names = character(0),
  output_assay_name = "TileMatrix",
  ranges = NULL,
  blacklist = TRUE,
  chrom_sizes = NULL,
  exclude_chr = c("chrM", "chrY"),
  tile_size = 500,
  mode = c("insertions", "fragments"),
  overwrite = TRUE,
  binarize = FALSE,
  materialize = TRUE,
  return_matrix = FALSE,
  threads = 1L,
  ...
) {
  rlang::check_dots_empty()
  assert_for(materialize, "logical")
  assert_is_wholenumber(threads)
  if (length(frags_name) == 0) {
    frags_name <- select_fragment_name(proj, frags_name = frags_name)
  }
  dataset_names <- select_dataset_names(proj, dataset_names = dataset_names)
  dataset_names <- Filter(function(ds) frags_name %in% get_fragment_names(proj, ds), dataset_names)
  mode <- match.arg(mode)

  # Build tiling ranges from chrom_sizes if not provided explicitly
  if (is.null(ranges)) {
    chrom_sizes <- resolve_chrom_sizes(proj, chrom_sizes, exclude_chr)
    ranges <- BPCells::normalize_ranges(chrom_sizes)
    ranges$tile_width <- tile_size
  }

  blacklist <- resolve_blacklist(proj, blacklist)

  lazy_tiles <- function(dataset_name, named = TRUE) {
    frags <- get_fragments(proj, dataset_name = dataset_name, frags_name) %>%
      BPCells::select_chromosomes(as.character(ranges$chr))
    if (!is.null(blacklist)) {
      frags <- select_regions(frags, blacklist, invert_selection = TRUE)
    }
    tile_matrix <- BPCells::tile_matrix(
      frags,
      ranges = ranges,
      mode = mode,
      explicit_tile_names = named
    )
    if (binarize) BPCells::binarize(tile_matrix) else tile_matrix
  }
  if (return_matrix) return(stats::setNames(lapply(dataset_names, lazy_tiles), dataset_names))
  clash <- vapply(dataset_names, function(ds) output_assay_name %in% names(proj$datasets[[ds]]$matrices), logical(1))
  if (!overwrite && any(clash)) rlang::abort(sprintf("matrix with name %s already exists in dataset", output_assay_name))

  # Tile names are built once, before forking, so all datasets share one copy.
  names_cache <- new.env(parent = emptyenv())
  built <- if (materialize) {
    .tile_names_for(ranges, names_cache)
    .map_datasets(dataset_names, threads, function(dataset_name) {
      ds_dir <- file.path(proj$dir, "datasets", dataset_name)
      tile_matrix <- .write_tile_matrix(
        .prefix_cell_names_matrix(lazy_tiles(dataset_name, named = FALSE), dataset_name),
        file.path(ds_dir, "matrices", output_assay_name),
        ranges, names_cache
      )
      list(
        dir = tile_matrix@dir,
        feature_totals = .compute_feature_totals(tile_matrix, file.path(ds_dir, "feature_totals", output_assay_name))
      )
    })
  }
  for (dataset_name in dataset_names) {
    tile_matrix <- if (materialize) {
      .open_matrix_dir(built[[dataset_name]]$dir, names_cache)
    } else {
      .prefix_cell_names_matrix(lazy_tiles(dataset_name), dataset_name)
    }
    proj <- add_matrix(
      proj,
      tile_matrix,
      dataset_name = dataset_name,
      mat_name = output_assay_name,
      overwrite = overwrite
    )
    # NULL for a lazy matrix drops stale totals; IterativeLSI counts them on first use.
    proj$datasets[[dataset_name]]$feature_totals[[output_assay_name]] <- built[[dataset_name]]$feature_totals
  }
  return(proj)
}

# Runs build(dataset_name) for each dataset in up to `threads` forked workers.
.map_datasets <- function(dataset_names, threads, build) {
  workers <- min(threads, length(dataset_names))
  if (workers <= 1L || .Platform$OS.type == "windows") {
    return(stats::setNames(lapply(dataset_names, build), dataset_names))
  }
  # mclapply's own warnings only restate the failures reported below.
  res <- suppressWarnings(parallel::mclapply(dataset_names, build, mc.cores = workers, mc.preschedule = FALSE))
  failed <- vapply(res, function(r) is.null(r) || inherits(r, "try-error"), logical(1))
  if (any(failed)) {
    why <- vapply(res[failed], function(r) {
      if (is.null(r)) "the worker exited without a result (out of memory?)" else conditionMessage(attr(r, "condition"))
    }, character(1))
    rlang::abort(c(
      sprintf("Failed to build %d of %d datasets.", sum(failed), length(res)),
      stats::setNames(paste0(dataset_names[failed], ": ", why), rep("x", sum(failed)))
    ))
  }
  stats::setNames(res, dataset_names)
}

# Writes column-major and stores the tiling in place of the row names
.TILING_FILE <- "marchr_tiling.rds"
.write_tile_matrix <- function(tile_matrix, out_dir, ranges, cache = NULL) {
  unlink(out_dir, recursive = TRUE, expand = FALSE)
  BPCells::transpose_storage_order(tile_matrix, outdir = out_dir, tmpdir = dirname(out_dir))
  .store_tiling(out_dir, BPCells::normalize_ranges(ranges, metadata_cols = "tile_width"))
  .open_matrix_dir(out_dir, cache)
}

# BPCells writes tile names even with explicit_tile_names = FALSE; an empty row_names file means none.
.store_tiling <- function(dir, ranges) {
  file.create(file.path(dir, "row_names"))
  saveRDS(ranges, file.path(dir, .TILING_FILE))
}

# BPCells' tile names for `ranges`, from a placeholder fragment.
.tile_names_for <- function(ranges, cache = NULL) {
  ranges <- BPCells::normalize_ranges(ranges, metadata_cols = "tile_width")
  key <- paste0("tile_names_", rlang::hash(ranges))
  if (!is.null(cache[[key]])) return(cache[[key]])
  chrs <- unique(as.character(ranges$chr))
  placeholder <- BPCells::convert_to_fragments(
    data.frame(chr = factor(chrs[1], chrs), start = 0L, end = 1L, cell_id = "placeholder"),
    zero_based_coords = TRUE
  )
  tile_names <- rownames(BPCells::tile_matrix(placeholder, ranges, explicit_tile_names = TRUE))
  if (!is.null(cache)) cache[[key]] <- tile_names
  tile_names
}

# Opens a matrix dir, naming tile rows from the stored tiling
.open_matrix_dir <- function(dir, cache = NULL) {
  mat <- BPCells::open_matrix_dir(dir)
  tiling <- file.path(dir, .TILING_FILE)
  if (is.null(rownames(mat)) && file.exists(tiling)) {
    tile_names <- .tile_names_for(readRDS(tiling), cache)
    if (length(tile_names) != nrow(mat)) {
      rlang::abort(sprintf("%s does not match the %d rows of the tile matrix in '%s'.", .TILING_FILE, nrow(mat), dir))
    }
    mat@dimnames[[1]] <- tile_names
  }
  mat
}

########################################################################
# add_gene_score_matrix() method definition
########################################################################

#' Add a gene score matrix from fragment data
#'
#' Computes gene activity scores using ArchR's distance-weighted model.
#' Reimplements \code{BPCells::gene_score_archr()}, but builds the gene weights once per call
#' and shares them across datasets instead of rebuilding them for each one.
#' See that function for algorithmic details.
#'
#' @param proj (MarchRProject or MarchRDataset) Object containing fragments.
#' @param frags_name (character) Fragment assay name. Auto-selected if only one
#'   exists.
#' @param genes (data.frame; optional) Gene coordinates with columns \code{chr},
#'   \code{start}, \code{end}, \code{strand}, and a gene name column. If not
#'   provided, uses the stored \code{"genes"} annotations from genome/project.
#' @param gene_name_column (character) Column in \code{genes} for gene names.
#'   Default: \code{"gene_name"}.
#' @param chrom_sizes (data.frame; optional) Chromosome sizes. If not provided,
#'   uses genome/project chromosome sizes.
#' @param blacklist (logical, data.frame, or GRanges) Blacklist regions.
#'   \code{TRUE} retrieves from genome/project; \code{FALSE} skips.
#' @param exclude_chr (character) Chromosomes to exclude. Default:
#'   \code{c("chrY", "chrM")}.
#' @param tile_width (numeric) Tile width for binning insertions. Default: 500.
#' @param tile_max_count (numeric) Per-tile count ceiling. Default: 4.
#' @param scale_factor (numeric) Depth normalization factor. Default: 10000.
#' @param addArchRBug (logical) Replicate ArchR's nested gene handling.
#'   Default: \code{FALSE}. See \code{BPCells::gene_score_weights_archr()}.
#' @param output_assay_name (character) Assay name for gene scores. Default:
#'   \code{"GeneScoreMatrix"}.
#' @param overwrite (logical) Overwrite existing assay. Default: \code{FALSE}.
#' @param return_matrix (logical) If \code{TRUE}, returns the matrix directly.
#'
#' @return Modified object with gene score assay, or a lazy \code{IterableMatrix}
#'   (or named list for MarchRProject) if \code{return_matrix = TRUE}.
#'   Stored gene scores are 32-bit floats.
#'
#' @seealso \code{\link{add_tile_matrix}} \code{\link{set_gene_annotations}}
#'   \code{BPCells::gene_score_archr}
#' @name add_gene_score_matrix
NULL

#' @export
#' @noRd
add_gene_score_matrix <- function(
  proj,
  genes = NULL,
  gene_name_column = "gene_name",
  blacklist = TRUE,
  chrom_sizes = NULL,
  exclude_chr = c("chrY", "chrM"),
  tile_width = 500,
  tile_max_count = 4,
  scale_factor = 10000,
  addArchRBug = FALSE,
  return_matrix = FALSE,
  ...
) {
  UseMethod("add_gene_score_matrix")
}

#' @rdname add_gene_score_matrix
#' @param genome (Genome; optional) Genome object for gene annotations,
#'   chromosome sizes, and blacklist. Required for MarchRDataset when these
#'   are not provided explicitly.
#' @export
add_gene_score_matrix.MarchRDataset <- function(
  proj,
  frags_name = NULL,
  output_assay_name = "GeneScoreMatrix",
  genome = NULL,
  genes = NULL,
  gene_name_column = "gene_name",
  blacklist = TRUE,
  chrom_sizes = NULL,
  exclude_chr = c("chrY", "chrM"),
  tile_width = 500,
  tile_max_count = 4,
  scale_factor = 10000,
  addArchRBug = FALSE,
  overwrite = FALSE,
  return_matrix = FALSE
) {
  if (is.null(frags_name) || length(frags_name) == 0) {
    frags_name <- select_fragment_name(proj, frags_name = character(0))
  }
  frags <- get_fragments(proj, frags_name)

  # Resolve genome-derived annotations
  assertthat::assert_that(
    !is.null(genes) || is(genome, "Genome"),
    msg = "genes or genome must be provided to compute gene scores."
  )
  if (is.null(genes)) {
    genes <- tryCatch(
      get_gene_annotations(genome, name = "genes"),
      error = function(e) NULL
    )
    assertthat::assert_that(
      !is.null(genes),
      msg = paste(
        "Stored gene annotations named 'genes' are required for add_gene_score_matrix().",
        "Run set_gene_annotations(annotation_type = \"genes\", name = \"genes\")",
        "or provide the `genes` argument directly."
      )
    )
  }
  source <- if (is(genome, "Genome")) genome else proj
  chrom_sizes <- resolve_chrom_sizes(source, chrom_sizes, exclude_chr)
  blacklist <- resolve_blacklist(source, blacklist, keep_chr = as.character(chrom_sizes$chr))
  # Keep fragments on the same chromosomes used to define gene regions.
  frags <- select_chromosomes(frags, as.character(chrom_sizes$chr))

  gene_score_mat <- .compute_gene_scores(
    frags, genes, chrom_sizes, blacklist,
    gene_name_column = gene_name_column,
    tile_width = tile_width,
    tile_max_count = tile_max_count,
    scale_factor = scale_factor,
    addArchRBug = addArchRBug,
    out_dir = if (!return_matrix) tempfile(paste0(output_assay_name, "_"))
  )

  if (return_matrix) {
    return(gene_score_mat)
  }
  proj <- add_matrix(
    proj,
    gene_score_mat,
    mat_name = output_assay_name,
    overwrite = overwrite
  )
  return(proj)
}

#' @rdname add_gene_score_matrix
#' @param dataset_names (character) Datasets to compute gene scores for.
#'   Defaults to all datasets with fragments.
#' @param threads (integer) Number of threads to fork dataset materialization.
#'   Default \code{1}. Memory grows with \code{threads}
#' @export
add_gene_score_matrix.MarchRProject <- function(
  proj,
  frags_name = NULL,
  dataset_names = character(0),
  output_assay_name = "GeneScoreMatrix",
  genes = NULL,
  gene_name_column = "gene_name",
  blacklist = TRUE,
  chrom_sizes = NULL,
  exclude_chr = c("chrY", "chrM"),
  tile_width = 500,
  tile_max_count = 4,
  scale_factor = 10000,
  addArchRBug = FALSE,
  overwrite = FALSE,
  return_matrix = FALSE,
  threads = 1L
) {
  assert_is_wholenumber(threads)
  if (is.null(frags_name) || length(frags_name) == 0) {
    frags_name <- select_fragment_name(proj, frags_name = character(0))
  }
  dataset_names <- select_dataset_names(proj, dataset_names = dataset_names)
  dataset_names <- Filter(function(ds) frags_name %in% get_fragment_names(proj, ds), dataset_names)

  # Resolve genome-derived annotations from project
  if (is.null(genes)) {
    assertthat::assert_that(
      !is.null(proj$genome),
      msg = "genes must be provided or project must have gene annotations set via set_gene_annotations()."
    )
    genes <- tryCatch(
      get_gene_annotations(proj, name = "genes"),
      error = function(e) NULL
    )
    assertthat::assert_that(
      !is.null(genes),
      msg = paste(
        "Project genome must contain gene annotations named 'genes' for add_gene_score_matrix().",
        "Run set_gene_annotations(annotation_type = \"genes\", name = \"genes\")",
        "or provide the `genes` argument directly."
      )
    )
  }
  chrom_sizes <- resolve_chrom_sizes(proj, chrom_sizes, exclude_chr)
  blacklist <- resolve_blacklist(proj, blacklist, keep_chr = as.character(chrom_sizes$chr))

  dataset_frags <- function(dataset_name) {
    # Prefixed before writing, so the stored directory already holds the final cell names.
    frags <- get_fragments(proj, dataset_name = dataset_name, frags_name) %>%
      .prefix_cell_names_fragments(dataset_name)
    # Keep fragments on the same chromosomes used to define gene regions.
    select_chromosomes(frags, as.character(chrom_sizes$chr))
  }
  clash <- vapply(dataset_names, function(ds) output_assay_name %in% names(proj$datasets[[ds]]$matrices), logical(1))
  if (!return_matrix && !overwrite && any(clash)) {
        rlang::abort(sprintf("matrix with name %s already exists in dataset", output_assay_name))
  }
  weights <- if (length(dataset_names)) {
    .gene_score_weights(
      chrNames(dataset_frags(dataset_names[1])), genes, chrom_sizes, blacklist,
      gene_name_column, tile_width, addArchRBug
    )
  }
  gene_scores <- function(dataset_name, out_dir = NULL) {
    .compute_gene_scores(
      dataset_frags(dataset_name), genes, chrom_sizes, blacklist,
      gene_name_column = gene_name_column,
      tile_width = tile_width,
      tile_max_count = tile_max_count,
      scale_factor = scale_factor,
      addArchRBug = addArchRBug,
      out_dir = out_dir,
      weights = weights
    )
  }
  if (return_matrix) return(stats::setNames(lapply(dataset_names, gene_scores), dataset_names))

  # Each dataset is computed and written by its own worker.
  dirs <- .map_datasets(dataset_names, threads, function(dataset_name) {
    gene_scores(dataset_name, file.path(proj$dir, "datasets", dataset_name, "matrices", output_assay_name))@dir
  })
  for (dataset_name in dataset_names) {
    proj <- add_matrix(
      proj,
      BPCells::open_matrix_dir(dirs[[dataset_name]]),
      dataset_name = dataset_name,
      mat_name = output_assay_name,
      overwrite = overwrite
    )
  }
  return(proj)
}

#' Shared gene score computation logic
#'
#' @param frags Fragment object.
#' @param genes Gene annotation data.frame.
#' @param chrom_sizes Chromosome sizes data.frame.
#' @param blacklist Blacklist regions or NULL.
#' @param gene_name_column Column name for gene names.
#' @param tile_width Tile width.
#' @param tile_max_count Per-tile count ceiling.
#' @param scale_factor Depth normalization factor.
#' @param addArchRBug Replicate ArchR nested gene bug.
#' @param out_dir Directory to write the scores into, or NULL to return them lazily.
#' @param weights Output of `.gene_score_weights()` to reuse
#' @return An IterableMatrix of gene scores: a MatrixDir at `out_dir`, or a lazy matrix that
#'   reads an intermediate tile matrix under tempdir() when `out_dir` is NULL.
#' @details Reimplements `BPCells::gene_score_archr()`, but takes gene weights input instead of rebuild.
#' @noRd
.compute_gene_scores <- function(
  frags, genes, chrom_sizes, blacklist,
  gene_name_column = "gene_name",
  tile_width = 500,
  tile_max_count = 4,
  scale_factor = 10000,
  addArchRBug = FALSE,
  out_dir = NULL,
  weights = NULL
) {
  if (!is.null(tile_max_count)) assert_is_wholenumber(tile_max_count)
  if (is.null(weights) || !identical(weights$chr_names, chrNames(frags))) {
    weights <- .gene_score_weights(
      chrNames(frags), genes, chrom_sizes, blacklist, gene_name_column, tile_width, addArchRBug
    )
  }
  if (is.null(out_dir)) {
    tile_dir <- tempfile("gene_score_tile_mat")
  } else {
    dir.create(dirname(out_dir), recursive = TRUE, showWarnings = FALSE)
    tile_dir <- tempfile("gene_score_tiles_", tmpdir = dirname(out_dir))
    on.exit(unlink(tile_dir, recursive = TRUE), add = TRUE)
  }
  tile_mat <- tile_matrix(frags, weights$tiles) %>% write_matrix_dir(tile_dir)
  if (!is.null(tile_max_count)) {
    tile_mat <- min_scalar(tile_mat, tile_max_count)
  }
  scores <- weights$weights %*% tile_mat
  if (!is.null(scale_factor)) {
    scores <- multiply_cols(scores, scale_factor / colSums(scores))
  }
  if (is.null(out_dir)) {
    return(scores)
  }
  unlink(out_dir, recursive = TRUE, expand = FALSE)
  # float32 halves disk and read I/O, within 6e-8 relative.
  rlang::with_options(write_matrix_dir(convert_matrix_type(scores, "float"), out_dir), rlib_message_verbosity = "quiet")
}

# ArchR gene-score weights (genes x tiles) and tiles for fragments on chromosomes `chr_names`.
.gene_score_weights <- function(chr_names, genes, chrom_sizes, blacklist, gene_name_column = "gene_name",
                                tile_width = 500, addArchRBug = FALSE) {
  # Deduplicate genes by name (e.g., PAR genes on chrX/chrY)
  if (!is.null(gene_name_column) && gene_name_column %in% colnames(genes)) {
    genes <- genes[!duplicated(genes[[gene_name_column]]), ]
  }
  # Restrict to chromosomes present in both reference and fragment data
  genes <- genes[genes$chr %in% intersect(unique(chrom_sizes$chr), chr_names), ]
  # Chromosomes in fragment order, then by end, as BPCells' order_ranges() sorts them
  chrom_sizes <- normalize_ranges(chrom_sizes)
  chrom_sizes <- chrom_sizes[order(match(as.character(chrom_sizes$chr), chr_names), chrom_sizes$end, chrom_sizes$start), ]
  list(
    chr_names = chr_names,
    weights = gene_score_weights_archr(
      genes = genes, chromosome_sizes = chrom_sizes, blacklist = blacklist, tile_width = tile_width,
      gene_name_column = gene_name_column, addArchRBug = addArchRBug
    ),
    tiles = dplyr::mutate(normalize_ranges(chrom_sizes), tile_width = tile_width)
  )
}
