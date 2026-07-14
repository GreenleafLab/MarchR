########################################################################
# Project save / load: save_project() / load_project()
########################################################################

# Placeholder in .rds for BPCells IterableMatrix/IterableFragments
new_ondisk_ref <- function(kind, path, relative) {
  structure(
    list(kind = kind, path = path, relative = relative),
    class = "marchr_ondisk_ref"
  )
}

# Path of `path` relative to `root` if it lives under root, else NULL.
.path_relative_to <- function(path, root) {
  path <- normalizePath(path, mustWork = FALSE)
  root <- normalizePath(root, mustWork = FALSE)
  if (identical(path, root)) return(".")
  prefix <- paste0(root, .Platform$file.sep)
  if (startsWith(path, prefix)) substring(path, nchar(prefix) + 1L) else NULL
}

# Detect any BPCells iterable left in the shell
.has_iterable <- function(x) {
  if (is(x, "IterableMatrix") || is(x, "IterableFragments")) return(TRUE)
  if (is.list(x)) return(any(vapply(unclass(x), .has_iterable, logical(1))))
  FALSE
}

# Persist one iterable to `target_dir`. Returns list(ref, handle): a
# marchr_ondisk_ref for the shell and a live BPCells handle for the project.
.persist_iterable <- function(obj, kind, target_dir, root, copy, overwrite) {
  leaf_class <- if (kind == "matrix") "MatrixDir" else "FragmentsDir"
  writer     <- if (kind == "matrix") write_matrix_dir else write_fragments_dir

  already_leaf <- is(obj, leaf_class)
  target_norm  <- normalizePath(target_dir, mustWork = FALSE)
  current_dir  <- if (already_leaf) normalizePath(obj@dir, mustWork = FALSE) else NA_character_

  if (already_leaf && identical(current_dir, target_norm)) {
    handle <- obj
    ref_path <- target_norm
  } else if (already_leaf && !copy) {
    handle <- obj
    ref_path <- current_dir
  } else {
    if (!copy && !already_leaf) {
      rlang::inform(sprintf(
        "Writing '%s' into the project directory: it was not already stored on disk.",
        target_dir
      ))
    }
    handle <- writer(obj, target_dir, overwrite = overwrite)
    ref_path <- target_norm
  }

  rel <- .path_relative_to(ref_path, root)
  ref <- if (is.null(rel)) new_ondisk_ref(kind, ref_path, FALSE)
         else new_ondisk_ref(kind, rel, TRUE)
  list(ref = ref, handle = handle)
}

# Remove matrix/fragment directories under <root>/datasets that the current
# project no longer references, plus any dirs left empty as a result.
.prune_orphans <- function(root, kept) {
  ds_root <- file.path(root, "datasets")
  if (!dir.exists(ds_root)) return(invisible(NULL))
  kept <- normalizePath(kept, mustWork = FALSE)
  for (d in list.dirs(ds_root, recursive = TRUE, full.names = TRUE)) {
    if (basename(dirname(d)) %in% c("matrices", "fragments") &&
        !(normalizePath(d, mustWork = FALSE) %in% kept)) {
      unlink(d, recursive = TRUE)
    }
  }
  # Remove now-empty matrices/fragments/dataset dirs
  for (d in rev(list.dirs(ds_root, recursive = TRUE, full.names = TRUE))) {
    if (d != ds_root && dir.exists(d) &&
        length(list.files(d, all.files = TRUE, no.. = TRUE)) == 0) {
      unlink(d, recursive = TRUE)
    }
  }
  invisible(NULL)
}

# Remove block directories under <root>/impute_weights that the current save
# did not write, plus any replicate dirs left empty as a result.
.prune_impute_weights <- function(iw_root, kept) {
  if (!dir.exists(iw_root)) return(invisible(NULL))
  kept <- normalizePath(kept, mustWork = FALSE)
  for (rep_dir in list.dirs(iw_root, recursive = FALSE, full.names = TRUE)) {
    for (blk in list.dirs(rep_dir, recursive = FALSE, full.names = TRUE)) {
      if (!(normalizePath(blk, mustWork = FALSE) %in% kept)) {
        unlink(blk, recursive = TRUE)
      }
    }
    if (length(list.files(rep_dir, all.files = TRUE, no.. = TRUE)) == 0) {
      unlink(rep_dir, recursive = TRUE)
    }
  }
  invisible(NULL)
}

#' Save a MarchRProject to a self-contained directory
#'
#' @param project (MarchRProject) Project to save.
#' @param path (character) Destination directory to write the project into.
#' @param copy (logical) Copy matrices/fragments that live outside \code{path} into it
#'   so the directory is self-contained; otherwise reference them in place. Default: \code{TRUE}.
#' @param overwrite (logical) Allow overwriting into a directory that already holds a saved project. Default: \code{FALSE}.
#' @param ...
#' @return
#' @export
save_project <- function(project, ...) UseMethod("save_project")

#' @rdname save_project
#' @export
save_project.MarchRProject <- function(project, path, copy = TRUE,
                                        overwrite = FALSE, ...) {
  if (missing(path)) {
    rlang::abort("`path` is required: choose a directory to save the project into.")
  }
  assert_for(project, "MarchRProject")
  assert_for(path, "character")
  assert_for(copy, "logical")
  assert_for(overwrite, "logical")

  had_prior_save <- file.exists(file.path(path, "project.rds"))
  if (had_prior_save && !overwrite) {
    rlang::abort(sprintf(
      "A saved project already exists at '%s'. Use overwrite = TRUE to replace it.", path
    ))
  }
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  root <- normalizePath(path, mustWork = FALSE)

  shell <- project
  external <- character(0)
  kept <- character(0)

  for (ds_name in names(project$datasets)) {
    for (mat_name in names(project$datasets[[ds_name]]$matrices)) {
      target <- file.path(root, "datasets", ds_name, "matrices", mat_name)
      dir.create(dirname(target), showWarnings = FALSE, recursive = TRUE)
      res <- .persist_iterable(project$datasets[[ds_name]]$matrices[[mat_name]],
                               "matrix", target, root, copy, overwrite)
      project$datasets[[ds_name]]$matrices[[mat_name]] <- res$handle
      shell$datasets[[ds_name]]$matrices[[mat_name]] <- res$ref
      if (!res$ref$relative) external <- c(external, res$ref$path)
      if (res$ref$relative) {
        kept <- c(kept, normalizePath(file.path(root, res$ref$path), mustWork = FALSE))
      }
    }
    for (frag_name in names(project$datasets[[ds_name]]$fragments)) {
      target <- file.path(root, "datasets", ds_name, "fragments", frag_name)
      dir.create(dirname(target), showWarnings = FALSE, recursive = TRUE)
      res <- .persist_iterable(project$datasets[[ds_name]]$fragments[[frag_name]],
                               "fragments", target, root, copy, overwrite)
      project$datasets[[ds_name]]$fragments[[frag_name]] <- res$handle
      shell$datasets[[ds_name]]$fragments[[frag_name]] <- res$ref
      if (!res$ref$relative) external <- c(external, res$ref$path)
      if (res$ref$relative) {
        kept <- c(kept, normalizePath(file.path(root, res$ref$path), mustWork = FALSE))
      }
    }
  }

  # Persist impute weights
  if (!is.null(project$impute_weights) &&
      length(project$impute_weights$weights) > 0) {
    iw_root <- file.path(root, "impute_weights")
    iw_kept <- character(0)
    for (rep_i in seq_along(project$impute_weights$weights)) {
      for (block_i in seq_along(project$impute_weights$weights[[rep_i]])) {
        target <- file.path(iw_root, paste0("rep", rep_i), paste0("block", block_i))
        dir.create(dirname(target), showWarnings = FALSE, recursive = TRUE)
        res <- .persist_iterable(project$impute_weights$weights[[rep_i]][[block_i]],
                                 "matrix", target, root, copy, overwrite)
        project$impute_weights$weights[[rep_i]][[block_i]] <- res$handle
        shell$impute_weights$weights[[rep_i]][[block_i]] <- res$ref
        iw_kept <- c(iw_kept, normalizePath(target, mustWork = FALSE))
      }
    }
    if (had_prior_save) .prune_impute_weights(iw_root, iw_kept)
    shell$impute_weights$weight_dir <- "impute_weights"
    project$impute_weights$weight_dir <- iw_root
  }

  if (.has_iterable(shell)) {
    rlang::abort(paste(
      "The project holds a BPCells matrix/fragment outside the datasets'",
      "matrices/fragments lists; save_project cannot persist it safely."
    ))
  }

  if (length(external) > 0) {
    rlang::inform(c(
      "Saved project references data outside its directory (not self-contained):",
      external,
      "Re-run with copy = TRUE to make the saved project portable."
    ))
  }

  if (had_prior_save) .prune_orphans(root, kept)

  shell$dir <- root
  saveRDS(shell, file.path(root, "project.rds"))

  project$dir <- root
  invisible(project)
}

#' Load a MarchRProject saved by save_project()
#'
#' @param path (character) A project directory previously written by \code{\link{save_project}}.
#' @return The reconstructed \code{MarchRProject} with lazy, disk-backed matrices
#'   and fragments re-opened from \code{path}.
#' @export
load_project <- function(path) {
  assert_for(path, "character")
  if (!dir.exists(path)) {
    rlang::abort(sprintf("Project directory does not exist: '%s'", path))
  }
  rds_path <- file.path(path, "project.rds")
  if (!file.exists(rds_path)) {
    rlang::abort(sprintf("No project.rds found in '%s'.", path))
  }

  shell <- readRDS(rds_path)

  root <- normalizePath(path, mustWork = FALSE)
  missing <- character(0)

  resolve <- function(ref) if (isTRUE(ref$relative)) file.path(root, ref$path) else ref$path

  for (ds_name in names(shell$datasets)) {
    for (mat_name in names(shell$datasets[[ds_name]]$matrices)) {
      dir <- resolve(shell$datasets[[ds_name]]$matrices[[mat_name]])
      if (!dir.exists(dir)) { missing <- c(missing, dir); next }
      shell$datasets[[ds_name]]$matrices[[mat_name]] <- open_matrix_dir(dir)
    }
    for (frag_name in names(shell$datasets[[ds_name]]$fragments)) {
      dir <- resolve(shell$datasets[[ds_name]]$fragments[[frag_name]])
      if (!dir.exists(dir)) { missing <- c(missing, dir); next }
      shell$datasets[[ds_name]]$fragments[[frag_name]] <- open_fragments_dir(dir)
    }
  }

  if (!is.null(shell$impute_weights) &&
      length(shell$impute_weights$weights) > 0) {
    for (rep_i in seq_along(shell$impute_weights$weights)) {
      for (block_i in seq_along(shell$impute_weights$weights[[rep_i]])) {
        dir <- resolve(shell$impute_weights$weights[[rep_i]][[block_i]])
        if (!dir.exists(dir)) { missing <- c(missing, dir); next }
        shell$impute_weights$weights[[rep_i]][[block_i]] <- open_matrix_dir(dir)
      }
    }
    shell$impute_weights$weight_dir <- file.path(root, "impute_weights")
  }

  if (length(missing) > 0) {
    rlang::abort(c("Cannot load project; referenced data directories are missing:", missing))
  }

  shell$dir <- root
  shell
}
