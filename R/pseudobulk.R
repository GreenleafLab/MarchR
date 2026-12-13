########################################################################
# Internal: shared aggregation core
########################################################################

#' Aggregate a feature x cell matrix by group
#'
#' Dispatches on group shape: a factor or character vector is a partition and goes
#' to BPCells' aggregation kernel, while a list of cell-name vectors permits a cell
#' to belong to several groups and is aggregated by sparse membership multiply.
#'
#' @param mat (IterableMatrix) Counts with dimensions `(features x cells)`.
#' @param groups (factor, character, or list) Group assignment, one label per column
#'   or a list of cell-name vectors.
#' @param method (character) Aggregation method. Only `"sum"` for list groups.
#' @param threads (integer) Threads for the BPCells kernel. Default `1L`.
#' @return A `(features x groups)` matrix, lazy for the list path.
#' @keywords internal
#' @noRd
.aggregate_by_groups <- function(mat, groups, method = "sum", threads = 1L) {
  if (!is.list(groups)) {
    if (!is.null(names(groups))) {
      groups <- groups[colnames(mat)]
    }
    # Unlabelled cells are dropped rather than folded into an arbitrary level,
    # which is what a bare factor coercion would silently do.
    assigned <- !is.na(groups)
    if (!all(assigned)) {
      mat <- mat[, colnames(mat)[assigned], drop = FALSE]
      groups <- groups[assigned]
    }
    return(pseudobulk_matrix(mat, groups, method = method, threads = threads))
  }

  if (!identical(method, "sum")) {
    rlang::abort(paste0(
      "Overlapping groups support `method = \"sum\"` only. A cell belonging to ",
      "several groups has no well-defined mean, variance, or nonzero count."
    ))
  }

  cells <- colnames(mat)
  cell_idx <- match(unlist(groups, use.names = FALSE), cells)
  if (anyNA(cell_idx)) {
    rlang::abort("Group membership references cells absent from the matrix.")
  }

  membership <- Matrix::sparseMatrix(
    i = cell_idx,
    j = rep(seq_along(groups), lengths(groups)),
    x = 1,
    dims = c(length(cells), length(groups)),
    dimnames = list(cells, names(groups))
  )

  mat %*% membership
}


########################################################################
# pseudobulk_fragments()
########################################################################

#' Group cells into pseudobulk fragment sets
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Resolves cells into groups and returns one lazy \code{IterableFragments} per
#' group, filtered to the same region universe peak calling uses. Nothing is read
#' from disk until a \code{write_pseudobulk_*()} function runs.
#'
#' @param proj (MarchRProject) Project holding fragments, or for the default method a
#'   named character vector of group labels (names = cell names).
#' @param ... Passed to methods.
#'
#' @return A \code{MarchRPseudobulk} object: a list with \code{fragments} (named list of
#'   \code{IterableFragments}), \code{manifest} (tibble, one row per group), and
#'   \code{params} (the resolution parameters).
#'
#' @details **Which pseudobulk do you want?** If the downstream tool needs to know where
#' *within* a feature a read fell, use this function. If it only needs a count per
#' feature per group, use \code{BPCells::pseudobulk_matrix()} on the assay directly.
#'
#' **Prerequisites.** Only fragments and a cell-to-group labelling are required. A
#' grouping can come from any categorical metadata column, a named vector, or `NULL`
#' for a single whole-dataset bulk, so this does not depend on having run
#' \code{\link{add_clusters}} or any dimensionality reduction. Exporting peaks with
#' \code{\link{write_pseudobulk_peaks}} is the one step that additionally needs
#' \code{\link{add_reproducible_peak_set}}.
#'
#' Fragments are concatenated across datasets, then blacklist- and chromosome-filtered
#' through the same helper peak calling uses, so an export and its peak set describe the
#' same region universe.
#'
#' Depth and TSS enrichment in the manifest are read from stored fragment QC when
#' \code{\link{run_fragment_qc}} has run. Otherwise depth is measured with a single
#' streaming pass, so the `min_fragments` gate is usable either way.
#'
#' @family pseudobulk
#' @seealso \code{\link{write_pseudobulk_fragments}} and
#'   \code{\link{write_pseudobulk_coverage}} for writing artifacts.
#'
#' @examples
#' \dontrun{
#' # Grouped by any categorical column, or a named vector, or NULL for one bulk
#' pb <- pseudobulk_fragments(proj, group_by = "cell_type")
#' pb <- pb %>%
#'   write_pseudobulk_fragments(out_dir) %>%
#'   write_pseudobulk_coverage(out_dir) %>%
#'   write_pseudobulk_peaks(out_dir) %>%
#'   write_pseudobulk_manifest(out_dir)
#' }
#'
#' @name pseudobulk_fragments
NULL

#' @export
#' @noRd
pseudobulk_fragments <- function(proj, ...) {
  UseMethod("pseudobulk_fragments")
}

#' @describeIn pseudobulk_fragments Resolve pseudobulk fragments for a MarchRProject.
#' @param group_by (character or NULL) Metadata column name, named vector of group labels
#'   (names = cell names), or `NULL` to collapse all cells into a single `"all"` group.
#'   Default `"clusters"`.
#' @param dataset_names (character) Datasets to include. Defaults to all.
#' @param frags_name (character) Fragment slot to use. Auto-selected when unambiguous.
#' @param blacklist (logical, data.frame, or GRanges) `TRUE` uses the project genome's
#'   blacklist. Default `TRUE`.
#' @param exclude_chr (character) Chromosomes to drop. Default `c("chrM")`.
#' @param min_fragments (numeric) Depth floor per group. `NULL` reports depths without
#'   gating. Default `NULL`.
#' @param on_low_depth (character) Response when a group falls below `min_fragments`.
#'   One of `"warn"`, `"abort"`, `"drop"`. Default `"warn"`.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @export
pseudobulk_fragments.MarchRProject <- function(
  proj,
  group_by = "clusters",
  dataset_names = character(0),
  frags_name = character(0),
  blacklist = TRUE,
  exclude_chr = c("chrM"),
  min_fragments = NULL,
  on_low_depth = c("warn", "abort", "drop"),
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(proj, "MarchRProject")
  on_low_depth <- match.arg(on_low_depth)
  dataset_names <- select_dataset_names(proj, dataset_names)
  frags_name <- select_fragment_name(proj, frags_name)

  resolved <- .resolve_pseudobulk_groups(proj, group_by, dataset_names)
  groups <- resolved$groups

  if (verbose) {
    by <- if (is.null(group_by)) "" else {
      sprintf(" by '%s'", if (is.null(names(group_by))) group_by else "custom_groups")
    }
    run <- .log_start("Pseudobulk", sprintf(
      "%s in %s%s, %s", .log_plural(length(groups), "cell"),
      .log_plural(length(unique(groups)), "group"), by, .log_plural(length(dataset_names), "dataset")
    ))
    if (resolved$n_na > 0) {
      .log_step(sprintf("Dropped %s with NA group labels", .log_plural(resolved$n_na, "cell")))
    }
  }

  merged_frags <- .resolve_project_fragments(
    proj = proj,
    dataset_names = dataset_names,
    frags_name = frags_name,
    blacklist = blacklist,
    exclude_chr = exclude_chr,
    verbose = verbose
  )

  # Restrict to cells carrying a group label so `cell_groups` covers every column
  # of `fragments_all`, which is what lets the coverage writer emit all groups in
  # a single pass over the fragments.
  merged_frags <- select_cells(merged_frags, names(groups))

  group_levels <- unique(groups)
  fragments <- lapply(purrr::set_names(group_levels), function(grp) {
    select_cells(merged_frags, names(groups)[groups == grp])
  })

  manifest <- .pseudobulk_manifest(
    proj = proj,
    groups = groups,
    group_levels = group_levels,
    merged_frags = merged_frags,
    dataset_names = dataset_names,
    frags_name = frags_name,
    min_fragments = min_fragments,
    verbose = verbose
  )

  # Gate before any writer runs so shallow groups never reach downstream training.
  if (!is.null(min_fragments)) {
    failing <- manifest$group[!manifest$passed_depth_gate]
    if (length(failing) > 0) {
      msg <- sprintf(
        "%d group(s) below the min_fragments depth floor of %s: %s",
        length(failing), format(min_fragments, big.mark = ","),
        paste(failing, collapse = ", ")
      )
      switch(on_low_depth,
        abort = rlang::abort(msg),
        warn = rlang::warn(msg),
        drop = {
          if (verbose) {
            .log_step(sprintf(
              "Dropped %s below %s fragments: %s", .log_plural(length(failing), "group"),
              .log_count(min_fragments), .log_names(failing)
            ))
          }
          fragments <- fragments[setdiff(names(fragments), failing)]
        }
      )
    }
  }

  if (verbose) {
    .log_finish(run, sprintf(
      "%s (%s)", .log_plural(length(fragments), "fragment set"),
      .log_plural(sum(manifest$n_fragments[manifest$group %in% names(fragments)]), "fragment")
    ))
  }
  structure(
    list(
      fragments = fragments,
      fragments_all = merged_frags,
      cell_groups = groups,
      peak_set = proj$peak_set,
      group_peak_sets = proj$group_peak_sets,
      manifest = manifest,
      params = list(
        group_by = if (is.null(names(group_by))) group_by else "custom_groups",
        dataset_names = dataset_names,
        frags_name = frags_name,
        blacklist = !isFALSE(blacklist) && !is.null(blacklist),
        exclude_chr = exclude_chr,
        min_fragments = min_fragments,
        on_low_depth = on_low_depth,
        marchr_version = as.character(utils::packageVersion("MarchR")),
        bpcells_version = as.character(utils::packageVersion("BPCells"))
      )
    ),
    class = "MarchRPseudobulk"
  )
}

#' @export
#' @noRd
print.MarchRPseudobulk <- function(x, ...) {
  cat(sprintf(
    "MarchRPseudobulk: %d groups (by %s)\n", nrow(x$manifest), x$params$group_by
  ))
  print(x$manifest)
  invisible(x)
}


########################################################################
# Internal: manifest construction
########################################################################

#' Build the per-group manifest
#'
#' Depth and TSS enrichment come from stored QC when \code{run_fragment_qc()} has
#' run. Otherwise depth is measured with a single streaming pass so the depth gate
#' stays usable on projects that skipped QC.
#'
#' @keywords internal
#' @noRd
.pseudobulk_manifest <- function(
  proj,
  groups,
  group_levels,
  merged_frags,
  dataset_names,
  frags_name,
  min_fragments,
  verbose
) {
  qc <- .pseudobulk_cell_qc(proj, dataset_names, frags_name)

  depth <- qc$n_frags
  if (is.null(depth) || !all(names(groups) %in% names(depth))) {
    t0 <- steady_clock_seconds_rcpp()
    depth <- stats::setNames(
      as.numeric(nucleosome_counts(merged_frags)$nFrags), cellNames(merged_frags)
    )
    if (verbose) {
      .log_step(sprintf("Measured depth of %s", .log_plural(length(depth), "cell")), since = t0)
    }
  }

  cells <- split(names(groups), groups)[group_levels]
  n_fragments <- unname(vapply(cells, function(cl) sum(depth[cl], na.rm = TRUE), numeric(1)))

  tibble::tibble(
    group = group_levels,
    n_cells = unname(lengths(cells)),
    n_fragments = n_fragments,
    median_tss_enrichment = if (is.null(qc$tss)) {
      NA_real_
    } else {
      unname(vapply(cells, function(cl) stats::median(qc$tss[cl], na.rm = TRUE), numeric(1)))
    },
    passed_depth_gate = if (is.null(min_fragments)) NA else n_fragments >= min_fragments
  )
}


#' Pull per-cell nFrags and TSSEnrichment out of stored fragment QC
#' @keywords internal
#' @noRd
.pseudobulk_cell_qc <- function(proj, dataset_names, frags_name) {
  tables <- lapply(dataset_names, function(ds) {
    tryCatch(
      get_fragment_qc(proj, dataset_name = ds, frags_name = frags_name),
      error = function(e) NULL
    )
  })
  tables <- Filter(Negate(is.null), tables)
  if (length(tables) == 0) {
    return(list(n_frags = NULL, tss = NULL))
  }

  qc <- do.call(rbind, tables)
  pull <- function(col) {
    if (col %in% names(qc)) stats::setNames(as.numeric(qc[[col]]), qc$cellName) else NULL
  }
  list(n_frags = pull("nFrags"), tss = pull("TSSEnrichment"))
}

########################################################################
# write_pseudobulk_fragments()
########################################################################

#' Write one fragment file per pseudobulk group
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Emits a 10x-style `chr/start/end/barcode` TSV per group, the format
#' sequence-to-signal models consume as their reads input.
#'
#' @param pb (MarchRPseudobulk) Output of \code{pseudobulk_fragments()}.
#' @param dir (character) Output directory. Files land in `<dir>/fragments/`.
#' @param append_5th_column (logical) Write a 5th column. BPCells fills it with a
#'   literal `0`, not a duplicate count. Default `FALSE`.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#'
#' @return `pb` with a `fragments_path` column added to its manifest.
#'
#' @details Fragment coordinates are written in their native convention. Tn5 shift
#'   correction is deliberately not applied here: downstream model tooling generally
#'   detects and normalizes the input's existing shift itself, and pre-shifting would
#'   put two independent corrections on the same coordinate.
#'
#' @family pseudobulk
#' @export
write_pseudobulk_fragments <- function(
  pb,
  dir,
  append_5th_column = FALSE,
  verbose = getOption("MarchR.verbose", FALSE)
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(pb, "MarchRPseudobulk")
  out_dir <- .pseudobulk_subdir(dir, "fragments")
  if (verbose) {
    run <- .log_start(
      "Fragment export", sprintf("%s to '%s'", .log_plural(length(pb$fragments), "group"), dir),
      compact = TRUE
    )
  }

  paths <- vapply(names(pb$fragments), function(grp) {
    path <- file.path(out_dir, paste0(.sanitize_group_name(grp), ".tsv.gz"))
    t0 <- steady_clock_seconds_rcpp()
    write_fragments_10x(
      pb$fragments[[grp]],
      path,
      append_5th_column = append_5th_column
    )
    if (verbose) {
      .log_step(sprintf(
        "%s: wrote fragments for %s", grp, .log_plural(length(cellNames(pb$fragments[[grp]])), "cell")
      ), since = t0)
    }
    path
  }, character(1))

  if (verbose) {
    .log_finish(run, sprintf(
      "added manifest column 'fragments_path' (%s)", .log_plural(length(paths), "file")
    ))
  }
  .pseudobulk_record(pb, "fragments_path", paths)
}


########################################################################
# write_pseudobulk_coverage()
########################################################################

#' Write per-group base-resolution insertion coverage
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Emits one bedGraph per group giving the insertion count at each base. Used for
#' visualization, QC, and comparing observed signal against model predictions.
#'
#' @param pb (MarchRPseudobulk) Output of \code{pseudobulk_fragments()}.
#' @param dir (character) Output directory. Files land in `<dir>/coverage/`.
#' @param insertion_mode (character) Fragment ends to count. One of `"both"`,
#'   `"start_only"`, `"end_only"`. Default `"both"`.
#' @param normalization (character) One of `"none"`, `"cpm"`, `"n_cells"`. Default
#'   `"none"`.
#' @param tile_width (integer) Bin width for summing insertions. Requires
#'   `chrom_sizes` when above 1. Default `1L`.
#' @param shift_start (integer) Basepairs to shift fragment starts. Default `0L`.
#' @param shift_end (integer) Basepairs to shift fragment ends. Default `0L`.
#' @param chrom_sizes (data.frame or NULL) Chromosome sizes for clipping tiles.
#'   Default `NULL`.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#'
#' @return `pb` with a `coverage_path` column added to its manifest.
#'
#' @details `normalization = "none"` is the default because count-based models expect
#'   raw integer insertion counts; scaling produces non-integer values they cannot
#'   consume.
#'
#'   All groups are written in a single pass over the fragments. The grouping factor
#'   is handed to the writer rather than iterating `pb$fragments`, which would rescan
#'   the fragments once per group.
#'
#' @family pseudobulk
#' @export
write_pseudobulk_coverage <- function(
  pb,
  dir,
  insertion_mode = c("both", "start_only", "end_only"),
  normalization = c("none", "cpm", "n_cells"),
  tile_width = 1L,
  shift_start = 0L,
  shift_end = 0L,
  chrom_sizes = NULL,
  verbose = getOption("MarchR.verbose", FALSE)
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(pb, "MarchRPseudobulk")
  insertion_mode <- match.arg(insertion_mode)
  normalization <- match.arg(normalization)
  out_dir <- .pseudobulk_subdir(dir, "coverage")

  frags <- pb$fragments_all
  if (shift_start != 0L || shift_end != 0L) {
    frags <- shift_fragments(frags, shift_start = shift_start, shift_end = shift_end)
  }

  cell_groups <- factor(pb$cell_groups[cellNames(frags)])
  paths <- stats::setNames(
    file.path(out_dir, paste0(.sanitize_group_name(levels(cell_groups)), ".bedGraph")),
    levels(cell_groups)
  )

  if (verbose) {
    run <- .log_start("Coverage export", sprintf(
      "%s (%s, %s normalization, %s bp tiles)", .log_plural(nlevels(cell_groups), "group"),
      c(both = "both ends", start_only = "starts only", end_only = "ends only")[[insertion_mode]],
      if (normalization == "none") "no" else normalization, .log_count(tile_width)
    ))
  }

  t0 <- steady_clock_seconds_rcpp()
  write_insertion_bedgraph(
    frags,
    path = paths,
    cell_groups = cell_groups,
    insertion_mode = insertion_mode,
    tile_width = tile_width,
    normalization_method = normalization,
    chrom_sizes = chrom_sizes
  )

  if (verbose) {
    .log_step(sprintf("Wrote %s in one pass", .log_plural(length(paths), "bedGraph")), since = t0)
    .log_finish(run, sprintf(
      "added manifest column 'coverage_path' (%s)", .log_plural(length(paths), "bedGraph")
    ))
  }
  .pseudobulk_record(pb, "coverage_path", paths)
}


########################################################################
# write_pseudobulk_chrom_sizes()
########################################################################

#' Write a chrom.sizes file for the pseudobulk export
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Serializes chromosome sizes as the 2-column, headerless TSV that genome tools and
#' sequence-to-signal models expect.
#'
#' @param pb (MarchRPseudobulk) Output of \code{pseudobulk_fragments()}.
#' @param dir (character) Output directory. The file lands at `<dir>/chrom.sizes`.
#' @param chrom_sizes (data.frame or GRanges) Chromosome sizes with `chr` and `end`,
#'   e.g. \code{get_chrom_sizes(proj)}.
#'
#' @return `pb` with `params$chrom_sizes_path` set.
#'
#' @details Warns when the exported fragments carry a chromosome absent from
#'   `chrom_sizes`. Tools that take both files together fail on that mismatch, and the
#'   failure surfaces far from its cause.
#'
#' @family pseudobulk
#' @export
write_pseudobulk_chrom_sizes <- function(pb, dir, chrom_sizes) {
  assert_for(pb, "MarchRPseudobulk")
  path <- file.path(.pseudobulk_subdir(dir), "chrom.sizes")
  sizes <- normalize_ranges(chrom_sizes)

  missing <- setdiff(chrNames(pb$fragments_all), sizes$chr)
  if (length(missing) > 0) {
    rlang::warn(sprintf(
      "Exported fragments use %d chromosome(s) absent from chrom_sizes: %s",
      length(missing), pretty_print_vector(missing)
    ))
  }

  utils::write.table(
    data.frame(chr = sizes$chr, size = sizes$end), path,
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )

  pb$params$chrom_sizes_path <- path
  pb
}


########################################################################
# write_pseudobulk_bigwig()
########################################################################

#' Convert pseudobulk coverage bedGraphs to bigWig
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Wraps the UCSC \code{bedGraphToBigWig} utility, writing the chrom.sizes file it
#' needs so the chromosome names match the coverage tracks.
#'
#' @param pb (MarchRPseudobulk) Must already have run \code{write_pseudobulk_coverage()}.
#' @param dir (character) Output directory. Files land in `<dir>/coverage/`.
#' @param chrom_sizes (data.frame or GRanges) Chromosome sizes with `chr` and `end`.
#' @param executable (character) Path or name of the converter. Default
#'   `"bedGraphToBigWig"`.
#' @param keep_bedgraph (logical) Retain the source bedGraphs. Default `TRUE`.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#'
#' @return `pb` with a `bigwig_path` column added to its manifest, `NA` for any group
#'   whose conversion was skipped or failed.
#'
#' @details Conversion is a soft dependency, kept out of
#'   \code{write_pseudobulk_coverage()} so an absent binary cannot make coverage
#'   writing look like it failed. When the executable is missing this warns, leaves
#'   the bedGraphs in place, and returns, so the rest of the export still completes.
#'
#' @family pseudobulk
#' @export
write_pseudobulk_bigwig <- function(
  pb,
  dir,
  chrom_sizes,
  executable = "bedGraphToBigWig",
  keep_bedgraph = TRUE,
  verbose = getOption("MarchR.verbose", FALSE)
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(pb, "MarchRPseudobulk")
  if (!"coverage_path" %in% names(pb$manifest)) {
    rlang::abort(
      "No coverage tracks found. Run write_pseudobulk_coverage() first."
    )
  }

  if (!nzchar(Sys.which(executable)) && !file.exists(executable)) {
    rlang::warn(sprintf(
      paste0(
        "'%s' not found on PATH; keeping bedGraphs and skipping bigWig conversion. ",
        "Install the UCSC utility or pass `executable`."
      ),
      executable
    ))
    return(.pseudobulk_record(pb, "bigwig_path", stats::setNames(
      rep(NA_character_, nrow(pb$manifest)), pb$manifest$group
    )))
  }

  pb <- write_pseudobulk_chrom_sizes(pb, dir, chrom_sizes)
  sizes_path <- pb$params$chrom_sizes_path
  n_bedgraphs <- sum(!is.na(pb$manifest$coverage_path))
  if (verbose) {
    run <- .log_start("bigWig export", sprintf(
      "%s with '%s'", .log_plural(n_bedgraphs, "bedGraph"), executable
    ))
  }

  paths <- stats::setNames(
    vapply(seq_len(nrow(pb$manifest)), function(i) {
      bedgraph <- pb$manifest$coverage_path[[i]]
      if (is.na(bedgraph)) return(NA_character_)
      bigwig <- sub("\\.bedGraph$", ".bw", bedgraph)
      t0 <- steady_clock_seconds_rcpp()
      status <- system2(
        executable, shQuote(c(bedgraph, sizes_path, bigwig)), stdout = FALSE, stderr = FALSE
      )
      if (!identical(as.integer(status), 0L)) {
        if (verbose) {
          .log_step(
            sprintf("%s: conversion failed (exit %s)", pb$manifest$group[[i]], status), since = t0
          )
        }
        rlang::warn(sprintf(
          "bedGraphToBigWig failed for group '%s' (exit %s).",
          pb$manifest$group[[i]], status
        ))
        return(NA_character_)
      }
      if (!keep_bedgraph) unlink(bedgraph)
      if (verbose) .log_step(paste0(pb$manifest$group[[i]], ": converted to bigWig"), since = t0)
      bigwig
    }, character(1)),
    pb$manifest$group
  )

  if (verbose) {
    n_ok <- sum(!is.na(paths))
    counts <- .log_plural(n_bedgraphs, "bigWig")
    if (n_ok < n_bedgraphs) counts <- paste(.log_count(n_ok), "of", counts)
    .log_finish(run, sprintf("added manifest column 'bigwig_path' (%s)", counts))
  }
  .pseudobulk_record(pb, "bigwig_path", paths)
}


########################################################################
# write_pseudobulk_peaks()
########################################################################

#' Write pseudobulk peaks in narrowPeak format
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' @param pb (MarchRPseudobulk) Output of \code{pseudobulk_fragments()}.
#' @param dir (character) Output directory. Files land in `<dir>/peaks/`.
#' @param scope (character) Which peak sets to write. One of `"both"`, `"group"`,
#'   `"union"`. Default `"both"`.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#'
#' @return `pb` with a `peaks_path` column added to its manifest.
#'
#' @details Column 10 of narrowPeak is the summit offset from `start`. It is taken
#'   from the stored `summit_pos` rather than assumed to be half the peak width,
#'   because peaks clamped at a chromosome start are not centered on their summit.
#'
#' @family pseudobulk
#' @export
write_pseudobulk_peaks <- function(
  pb,
  dir,
  scope = c("both", "group", "union"),
  verbose = getOption("MarchR.verbose", FALSE)
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(pb, "MarchRPseudobulk")
  scope <- match.arg(scope)
  with_union <- scope %in% c("both", "union")

  if (with_union && (is.null(pb$peak_set) || nrow(pb$peak_set) == 0)) {
    rlang::abort(
      "No union peak set found. Run add_reproducible_peak_set() before exporting peaks."
    )
  }
  if (scope != "union" && (is.null(pb$group_peak_sets) || length(pb$group_peak_sets) == 0)) {
    rlang::abort(paste0(
      "No per-group peak sets found. Run add_reproducible_peak_set() to populate ",
      "`proj$group_peak_sets`, or use scope = \"union\"."
    ))
  }
  out_dir <- .pseudobulk_subdir(dir, "peaks")

  if (verbose) {
    targets <- c(if (with_union) "union", if (scope != "union") .log_plural(nrow(pb$manifest), "group"))
    run <- .log_start("Peak export", sprintf("%s to '%s'", paste(targets, collapse = " and "), dir))
    union_msg <- if (with_union) sprintf("union (%s)", .log_plural(nrow(pb$peak_set), "peak"))
  }

  t0 <- steady_clock_seconds_rcpp()
  if (with_union) {
    .write_narrowpeak(pb$peak_set, file.path(out_dir, "union.narrowPeak"), "union")
  }

  if (scope == "union") {
    if (verbose) {
      .log_step(paste("Wrote", union_msg), since = t0)
      .log_finish(run, "wrote union peak file")
    }
    return(pb)
  }

  paths <- vapply(pb$manifest$group, function(grp) {
    peaks <- pb$group_peak_sets[[grp]]
    if (is.null(peaks) || nrow(peaks) == 0) return(NA_character_)
    path <- file.path(out_dir, paste0(.sanitize_group_name(grp), ".narrowPeak"))
    .write_narrowpeak(peaks, path, grp)
    path
  }, character(1))

  if (verbose) {
    sizes <- vapply(pb$group_peak_sets[pb$manifest$group[!is.na(paths)]], nrow, integer(1))
    files <- .log_plural(length(sizes), "group peak file")
    if (length(sizes) > 0) {
      rng <- unique(range(sizes))
      span <- .log_plural(rng[length(rng)], "peak")
      if (length(rng) == 2) span <- paste0(.log_count(rng[1]), "-", span)
      files <- sprintf("%s (%s)", files, span)
    }
    .log_step(paste("Wrote", paste(c(union_msg, files), collapse = " and ")), since = t0)
    .log_finish(run, sprintf(
      "added manifest column 'peaks_path' (%s)", .log_plural(length(sizes), "file")
    ))
  }
  .pseudobulk_record(pb, "peaks_path", paths)
}

#' Serialize a peak tibble as 10-column narrowPeak
#'
#' Score is the MACS-style log10 p-value rescaled into narrowPeak's 0-1000 integer
#' range. qValue is reported as -1 because the reproducibility pipeline does not
#' retain a per-peak FDR.
#'
#' @keywords internal
#' @noRd
.write_narrowpeak <- function(peaks, path, name_prefix) {
  score <- if ("peak_score" %in% names(peaks)) peaks$peak_score else rep(0, nrow(peaks))
  summit <- if ("summit_pos" %in% names(peaks)) {
    as.integer(peaks$summit_pos - peaks$start)
  } else {
    as.integer((peaks$end - peaks$start) %/% 2L)
  }

  bed <- data.frame(
    chrom = peaks$chr,
    chromStart = as.integer(peaks$start),
    chromEnd = as.integer(peaks$end),
    name = paste0(name_prefix, "_", seq_len(nrow(peaks))),
    score = pmin(1000L, as.integer(round(score * 10))),
    strand = ".",
    signalValue = score,
    pValue = score,
    qValue = -1,
    peak = summit,
    stringsAsFactors = FALSE
  )

  utils::write.table(
    bed, path,
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )
  invisible(path)
}


########################################################################
# write_pseudobulk_manifest()
########################################################################

#' Write the pseudobulk manifest as TSV and JSON
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' The TSV doubles as a workflow samplesheet; the JSON additionally carries the full
#' parameter set so a run can be audited later.
#'
#' @param pb (MarchRPseudobulk) Output of \code{pseudobulk_fragments()}.
#' @param dir (character) Output directory.
#'
#' @return `pb`, invisibly unchanged.
#'
#' @details JSON output requires the optional `jsonlite` package. Without it the TSV
#'   is still written and a message names the install needed for JSON.
#'
#' @family pseudobulk
#' @export
write_pseudobulk_manifest <- function(pb, dir) {
  assert_for(pb, "MarchRPseudobulk")
  dir <- .pseudobulk_subdir(dir)

  utils::write.table(
    pb$manifest, file.path(dir, "manifest.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE, na = "NA"
  )

  if (requireNamespace("jsonlite", quietly = TRUE)) {
    jsonlite::write_json(
      list(manifest = pb$manifest, params = pb$params),
      file.path(dir, "manifest.json"),
      auto_unbox = TRUE, pretty = TRUE, na = "null"
    )
  } else {
    message(
      "Package 'jsonlite' not installed; wrote manifest.tsv only. ",
      "Install with install.packages(\"jsonlite\") for JSON output."
    )
  }

  invisible(pb)
}


########################################################################
# write_sce2g_inputs()
########################################################################

#' Write pseudobulk inputs for the scE2G enhancer-gene pipeline
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Writes the per-cluster fragment files, optional RNA matrices, and cluster table that
#' the scE2G Snakemake pipeline (\url{https://github.com/EngreitzLab/scE2G}) takes as
#' input. Each group in `pb` becomes one scE2G cell cluster.
#'
#' @param pb (MarchRPseudobulk) Output of \code{pseudobulk_fragments()}, built with
#'   `blacklist = FALSE` (see Details).
#' @param dir (character) Output directory. Files land in `<dir>/fragments/`, `<dir>/rna/`,
#'   and `<dir>/config_cell_clusters.tsv`.
#' @param rna (IterableMatrix or NULL) Raw-count gene x cell matrix for multiome data, e.g.
#'   \code{proj[["RNA", by_dataset = FALSE]]}. `NULL` for ATAC-only. Default `NULL`.
#' @param model (character) scE2G model folder names under its `models/` directory. Default
#'   `"multiome_powerlaw_v3"` when `rna` is given, else `"scATAC_powerlaw_v3"`.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#'
#' @return `pb` with `fragments_path` (and `rna_path` when `rna` is given) added to its
#'   manifest, and `params$sce2g_config_path` set to the cluster table.
#'
#' @details Requires the optional `Rsamtools` package.
#'
#'   Build `pb` with `blacklist = FALSE`; this warns otherwise. scE2G removes blocklisted
#'   candidate regions itself and then adds gene promoters back, so fragments already
#'   filtered by MarchR leave any promoter inside a blocklisted region with no signal.
#'
#'   scE2G's models are trained on human data. Its default references are hg38; hg19 data
#'   runs by pointing its config at the hg19 reference files in its ABC submodule.
#'
#' @references Sheth MU, Qiu W-L, Ma XR, et al. (2026). Mapping enhancer-gene regulatory
#'   interactions from single-cell data. \emph{Nature Genetics} 58(8), 1941-1952.
#'   \doi{10.1038/s41588-026-02695-8}
#'
#' @family pseudobulk
#' @seealso \code{\link{pseudobulk_fragments}}
#'
#' @examples
#' \dontrun{
#' pb <- pseudobulk_fragments(proj, group_by = "clusters", blacklist = FALSE)
#' pb <- write_sce2g_inputs(pb, "sce2g_inputs")
#'
#' # Multiome
#' pb <- write_sce2g_inputs(pb, "sce2g_inputs", rna = proj[["RNA", by_dataset = FALSE]])
#' }
#'
#' @export
write_sce2g_inputs <- function(pb, dir, rna = NULL, model = NULL,
                               verbose = getOption("MarchR.verbose", FALSE)) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_for(pb, "MarchRPseudobulk")
  if (!requireNamespace("Rsamtools", quietly = TRUE)) {
    rlang::abort(
      "Rsamtools is required to index fragments for scE2G. Install: BiocManager::install('Rsamtools')"
    )
  }
  model <- model %||% if (is.null(rna)) "scATAC_powerlaw_v3" else "multiome_powerlaw_v3"
  assert_is_character(model)
  if (is.null(rna) && any(startsWith(model, "multiome"))) {
    rlang::abort(
      "Multiome scE2G models need an RNA matrix. Pass `rna`, or use model = \"scATAC_powerlaw_v3\"."
    )
  }

  if (pb$params$blacklist) {
    rlang::warn(paste0(
      "Fragments were blacklist-filtered. scE2G applies its own blocklist and then restores ",
      "promoters, so rebuild with pseudobulk_fragments(..., blacklist = FALSE)."
    ))
  }

  groups <- names(pb$fragments)
  chrs <- chrNames(pb$fragments_all)
  if (!any(startsWith(chrs, "chr"))) {
    rlang::abort(sprintf(
      "scE2G references use UCSC chromosome names (chr1, chr2, ...), but these fragments use %s.",
      pretty_print_vector(chrs)
    ))
  }

  if (!is.null(rna)) {
    assert_for(rna, "IterableMatrix")
    if (anyDuplicated(rownames(rna)) > 0) {
      rlang::abort("scE2G requires unique gene names, but `rna` has duplicated rownames.")
    }
    missing <- setdiff(names(pb$cell_groups)[pb$cell_groups %in% groups], colnames(rna))
    if (length(missing) > 0) {
      rlang::abort(sprintf(
        "%d exported cell(s) are missing from the columns of `rna`, e.g. %s",
        length(missing), pretty_print_vector(missing)
      ))
    }
    large <- with(pb$manifest, group[group %in% groups & n_cells > 20000])
    if (length(large) > 0) {
      rlang::warn(sprintf(
        "scE2G computes RNA-ATAC correlation on a random 20,000-cell subsample of: %s",
        pretty_print_vector(large)
      ))
    }
  }

  if (verbose) {
    run <- .log_start("scE2G inputs", sprintf(
      "%s, model %s", .log_plural(length(groups), "cluster"), paste(model, collapse = ", ")
    ))
  }

  pb <- write_pseudobulk_fragments(pb, dir, append_5th_column = TRUE, verbose = verbose)
  frag_paths <- stats::setNames(pb$manifest$fragments_path, pb$manifest$group)[groups]

  # BPCells writes plain gzip, and tabix can only index BGZF-compressed files.
  t0 <- steady_clock_seconds_rcpp()
  purrr::walk(frag_paths, function(path) {
    tmp <- paste0(path, ".bgz")
    Rsamtools::bgzip(path, dest = tmp, overwrite = TRUE)
    file.rename(tmp, path)
    Rsamtools::indexTabix(path, format = "bed")
  })
  if (verbose) {
    .log_step(
      sprintf("Compressed and indexed %s", .log_plural(length(frag_paths), "fragment file")), since = t0
    )
  }

  if (!is.null(rna)) {
    rna_dir <- .pseudobulk_subdir(dir, "rna")
    rna_paths <- stats::setNames(
      file.path(rna_dir, paste0(.sanitize_group_name(groups), ".h5ad")), groups
    )
    t0 <- steady_clock_seconds_rcpp()
    purrr::iwalk(rna_paths, function(path, grp) {
      unlink(path)
      write_matrix_anndata_hdf5(rna[, names(pb$cell_groups)[pb$cell_groups == grp]], path)
    })
    if (verbose) {
      .log_step(
        sprintf("Wrote RNA counts for %s", .log_plural(length(rna_paths), "cluster")), since = t0
      )
    }
    pb <- .pseudobulk_record(pb, "rna_path", rna_paths)
  }

  # scE2G resolves relative paths against its own repository, not this directory.
  config <- data.frame(
    cluster = .sanitize_group_name(groups),
    rna_matrix_file = if (is.null(rna)) "" else normalizePath(rna_paths),
    atac_frag_file = normalizePath(frag_paths),
    HiC_file = "",
    HiC_type = "",
    HiC_resolution = "",
    alt_TSS = "",
    alt_genes = "",
    model_dir = paste0("models/", model, collapse = ",")
  )
  config_path <- file.path(.pseudobulk_subdir(dir), "config_cell_clusters.tsv")
  utils::write.table(config, config_path, sep = "\t", quote = FALSE, row.names = FALSE)
  config_path <- normalizePath(config_path)

  if (verbose) .log_finish(run, paste0("run scE2G with --config cell_clusters=", config_path))
  pb$params$sce2g_config_path <- config_path
  pb
}


########################################################################
# Internal: writer helpers
########################################################################

#' Create and return an output subdirectory
#' @keywords internal
#' @noRd
.pseudobulk_subdir <- function(dir, name = NULL) {
  assert_is_character(dir)
  assert_len(dir, 1)
  path <- if (is.null(name)) dir else file.path(dir, name)
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE)
  }
  if (file.access(path, mode = 2L) != 0L) {
    rlang::abort(sprintf("Output directory '%s' is not writable.", path))
  }
  path
}

#' Make a group label safe to use as a filename
#'
#' Cluster labels routinely contain characters that cannot appear in a path
#' (`/`, spaces, colons), so they are collapsed to underscores.
#'
#' @keywords internal
#' @noRd
.sanitize_group_name <- function(x) {
  cleaned <- gsub("[^A-Za-z0-9._-]+", "_", x)
  if (any(duplicated(cleaned))) {
    rlang::abort(paste0(
      "Group names collide after sanitizing for use as filenames: ",
      pretty_print_vector(unique(cleaned[duplicated(cleaned)]))
    ))
  }
  cleaned
}

#' Record artifact paths against the manifest, aligned by group
#' @keywords internal
#' @noRd
.pseudobulk_record <- function(pb, column, values) {
  pb$manifest[[column]] <- unname(values[pb$manifest$group])
  pb
}


########################################################################
# Internal: group resolution
########################################################################

#' Resolve a group_by input into a named cell -> group vector
#'
#' Accepts a metadata column name or a named vector, mirroring
#' \code{add_group_coverages.MarchRProject()}. Cells with NA labels are dropped.
#'
#' @return A list with `groups` (named cell -> group vector) and `n_na` (cells dropped for NA labels).
#' @keywords internal
#' @noRd
.resolve_pseudobulk_groups <- function(proj, group_by, dataset_names) {
  all_cell_names <- unlist(
    lapply(dataset_names, function(ds) cell_names(proj$datasets[[ds]])),
    use.names = FALSE
  )

  # NULL collapses every cell into one bulk, matching the `cell_groups` default of
  # BPCells' insertion writers.
  if (is.null(group_by)) {
    return(list(groups = stats::setNames(rep("all", length(all_cell_names)), all_cell_names), n_na = 0L))
  }

  if (is.character(group_by) && length(group_by) == 1 && is.null(names(group_by))) {
    groups <- tryCatch(
      extract_metadata_column(proj, group_by),
      error = function(e) {
        rlang::abort(sprintf(
          paste0(
            "Column '%s' not found in cell metadata. ",
            "Run add_clusters() first, or pass a named vector of group labels."
          ),
          group_by
        ))
      }
    )
  } else {
    assertthat::assert_that(
      !is.null(names(group_by)),
      msg = paste0(
        "group_by must be a metadata column name or a named vector ",
        "(names = cell names, values = group labels)."
      )
    )
    groups <- group_by
  }

  groups <- groups[intersect(names(groups), all_cell_names)]

  na_idx <- is.na(groups)
  groups <- groups[!na_idx]

  if (length(groups) == 0) {
    rlang::abort("No cells remain after resolving group assignments.")
  }

  list(groups = groups, n_na = sum(na_idx))
}
