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

# Recursively persist every BPCells iterable that lives outside the datasets
# matrices/fragments (impute weights, marker-result caches, motif matches, ...)
.persist_extra_iterables <- function(x, name, root, copy, overwrite, acc) {
  if (is(x, "marchr_ondisk_ref")) return(x)
  if (is(x, "IterableMatrix") || is(x, "IterableFragments")) {
    kind <- if (is(x, "IterableMatrix")) "matrix" else "fragments"
    target <- file.path(root, "extra", name)
    dir.create(dirname(target), showWarnings = FALSE, recursive = TRUE)
    res <- .persist_iterable(x, kind, target, root, copy, overwrite)
    acc$kept <- c(acc$kept, normalizePath(target, mustWork = FALSE))
    return(res$ref)
  }
  if (is.list(x)) {
    attrs <- attributes(x)
    y <- unclass(x)
    nms <- names(y)
    for (i in seq_along(y)) {
      key <- if (!is.null(nms) && nzchar(nms[i])) nms[i] else as.character(i)
      y[i] <- list(.persist_extra_iterables(
        y[[i]], paste0(name, "-", key), root, copy, overwrite, acc
      ))
    }
    attributes(y) <- attrs
    return(y)
  }
  x
}

# Recursively reopen every marchr_ondisk_ref in `x` into a live BPCells handle,
# collecting any missing directories in `acc$missing`.
.reopen_refs <- function(x, root, acc) {
  if (is(x, "marchr_ondisk_ref")) {
    dir <- if (isTRUE(x$relative)) file.path(root, x$path) else x$path
    if (!dir.exists(dir)) { acc$missing <- c(acc$missing, dir); return(x) }
    return(if (identical(x$kind, "matrix")) open_matrix_dir(dir) else open_fragments_dir(dir))
  }
  if (is.list(x)) {
    attrs <- attributes(x)
    y <- unclass(x)
    for (i in seq_along(y)) y[i] <- list(.reopen_refs(y[[i]], root, acc))
    attributes(y) <- attrs
    return(y)
  }
  x
}

# TRUE if `p` looks like an absolute filesystem path (POSIX "/..." or a
# Windows drive/UNC prefix). Copied-in aggregate paths are stored relative to
# the save root and rebased at load; external (copy = FALSE) ones stay absolute,
# so load_project uses this to tell the two apart.
.is_absolute_path <- function(p) {
  grepl("^(/|~|[A-Za-z]:[\\\\/]|\\\\\\\\)", p)
}

# Persist project-level embedding model archives.
.persist_embedding_models <- function(project, shell, root, copy, overwrite) {
  if (is.null(project$embeddings)) project$embeddings <- list()
  if (is.null(shell$embeddings)) shell$embeddings <- list()
  kept <- character()
  external <- character()

  for (embedding_name in names(project$embeddings)) {
    if (grepl("[/\\\\]", embedding_name)) {
      rlang::abort("Embedding registry names cannot contain path separators.")
    }
    record <- project$embeddings[[embedding_name]]
    src <- record$model_path
    if (is.null(src) || length(src) != 1L || !nzchar(src)) {
      rlang::abort(sprintf(
        "Embedding model '%s' does not contain a valid model_path.", embedding_name
      ))
    }
    if (!.is_absolute_path(src)) src <- file.path(project$dir, src)
    if (!file.exists(src)) {
      rlang::abort(sprintf(
        "Embedding model archive is missing for '%s': %s", embedding_name, src
      ))
    }

    src <- normalizePath(src, mustWork = TRUE)
    rel_target <- file.path("embeddings", embedding_name, "uwot-model.tar")
    target <- normalizePath(file.path(root, rel_target), mustWork = FALSE)
    if (copy) {
      if (!identical(src, target)) {
        dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
        if (file.exists(target)) {
          if (!overwrite) {
            rlang::abort(sprintf(
              "Embedding model destination already exists: %s", target
            ))
          }
          unlink(target)
        }
        copied <- file.copy(src, target, overwrite = overwrite)
        if (!isTRUE(copied)) {
          rlang::abort(sprintf("Failed to copy embedding model to '%s'.", target))
        }
      }
      project$embeddings[[embedding_name]]$model_path <- target
      shell$embeddings[[embedding_name]]$model_path <- rel_target
      kept <- c(kept, dirname(target))
    } else {
      rel <- .path_relative_to(src, root)
      if (is.null(rel)) {
        shell$embeddings[[embedding_name]]$model_path <- src
        external <- c(external, src)
      } else {
        shell$embeddings[[embedding_name]]$model_path <- rel
        kept <- c(kept, dirname(src))
      }
      project$embeddings[[embedding_name]]$model_path <- src
    }
  }

  list(project = project, shell = shell, kept = kept, external = external)
}

.rebase_embedding_models <- function(shell, root) {
  if (is.null(shell$embeddings)) shell$embeddings <- list()
  missing <- character()
  for (embedding_name in names(shell$embeddings)) {
    p <- shell$embeddings[[embedding_name]]$model_path
    if (is.null(p) || !nzchar(p)) next
    if (!.is_absolute_path(p)) p <- file.path(root, p)
    p <- normalizePath(p, mustWork = FALSE)
    shell$embeddings[[embedding_name]]$model_path <- p
    if (!file.exists(p)) missing <- c(missing, p)
  }
  list(shell = shell, missing = missing)
}

.prune_embedding_models <- function(root, kept) {
  embedding_root <- file.path(root, "embeddings")
  if (!dir.exists(embedding_root)) return(invisible(NULL))
  kept <- normalizePath(kept, mustWork = FALSE)
  for (d in list.dirs(embedding_root, recursive = FALSE, full.names = TRUE)) {
    if (!(normalizePath(d, mustWork = FALSE) %in% kept)) unlink(d, recursive = TRUE)
  }
  invisible(NULL)
}

# Copy an on-disk aggregate matrix directory (referenced by a plain path
# attribute on co_accessibility/peak2gene_links, not a live BPCells handle)
# into `<root>/<rel_subdir>` and return what the attr should hold afterwards:
#   path     - relative-to-root subdir (copied-in case) or absolute (external),
#              or NULL when `src` no longer exists so no dangling ref survives
#   kept     - absolute dir written this save (for prune protection), else NULL
#   external - absolute path referenced outside root (copy = FALSE), else NULL
.persist_linkage_aggregate <- function(src, rel_subdir, root, copy) {
  if (is.null(src) || !nzchar(src) || !dir.exists(src)) {
    return(list(path = NULL, kept = NULL, external = NULL))
  }
  src_norm <- normalizePath(src, mustWork = FALSE)
  target_norm <- normalizePath(file.path(root, rel_subdir), mustWork = FALSE)
  if (!copy) {
    rel <- .path_relative_to(src_norm, root)
    if (is.null(rel)) return(list(path = src_norm, kept = NULL, external = src_norm))
    return(list(path = rel, kept = src_norm, external = NULL))
  }
  if (!identical(src_norm, target_norm)) {
    dir.create(dirname(target_norm), showWarnings = FALSE, recursive = TRUE)
    if (dir.exists(target_norm)) unlink(target_norm, recursive = TRUE)
    dir.create(target_norm, showWarnings = FALSE, recursive = TRUE)
    file.copy(list.files(src_norm, full.names = TRUE), target_norm, recursive = TRUE)
  }
  list(path = rel_subdir, kept = target_norm, external = NULL)
}

# Rewrite the agg_path/atac_path/rna_path attrs on co_accessibility and
# peak2gene_links so the aggregate metacell matrices they point to survive
# save_project() (and a subsequent directory rename), storing them relative to
# the save root for load_project to rebase. Each copied-in dir is a direct
# child of extra/ (matching .prune_extra's immediate-child scan) so dropping a
# result and resaving reclaims its orphaned aggregate. Returns only the dirs
# actually written this save in `kept`, and must run before .prune_extra().
.persist_linkage_aggregates <- function(shell, root, copy, external) {
  kept <- character(0)
  if (!is.null(shell$co_accessibility)) {
    res <- .persist_linkage_aggregate(
      attr(shell$co_accessibility, "agg_path"),
      file.path("extra", "linkage-coaccessibility"), root, copy
    )
    attr(shell$co_accessibility, "agg_path") <- res$path
    if (!is.null(res$external)) external <- c(external, res$external)
    if (!is.null(res$kept)) kept <- c(kept, res$kept)
  }
  if (!is.null(shell$peak2gene_links)) {
    res_atac <- .persist_linkage_aggregate(
      attr(shell$peak2gene_links, "atac_path"),
      file.path("extra", "linkage-peak2gene-atac"), root, copy
    )
    attr(shell$peak2gene_links, "atac_path") <- res_atac$path
    if (!is.null(res_atac$external)) external <- c(external, res_atac$external)
    if (!is.null(res_atac$kept)) kept <- c(kept, res_atac$kept)

    res_rna <- .persist_linkage_aggregate(
      attr(shell$peak2gene_links, "rna_path"),
      file.path("extra", "linkage-peak2gene-rna"), root, copy
    )
    attr(shell$peak2gene_links, "rna_path") <- res_rna$path
    if (!is.null(res_rna$external)) external <- c(external, res_rna$external)
    if (!is.null(res_rna$kept)) kept <- c(kept, res_rna$kept)
  }
  list(shell = shell, external = external, kept = kept)
}

# Rebase one relative aggregate-path attr against the load root; absolute
# (external) paths are left as saved.
.rebase_linkage_path <- function(x, attr_name, root) {
  p <- attr(x, attr_name)
  if (is.null(p) || !nzchar(p) || .is_absolute_path(p)) return(x)
  attr(x, attr_name) <- normalizePath(file.path(root, p), mustWork = FALSE)
  x
}

# Rebase all aggregate-path attrs on the loaded co_accessibility/peak2gene_links
# results so they point into the (possibly relocated) load root.
.rebase_linkage_aggregates <- function(shell, root) {
  if (!is.null(shell$co_accessibility)) {
    shell$co_accessibility <- .rebase_linkage_path(shell$co_accessibility, "agg_path", root)
  }
  if (!is.null(shell$peak2gene_links)) {
    shell$peak2gene_links <- .rebase_linkage_path(shell$peak2gene_links, "atac_path", root)
    shell$peak2gene_links <- .rebase_linkage_path(shell$peak2gene_links, "rna_path", root)
  }
  shell
}

# Remove subdirectories under <root>/extra not written by the current save.
.prune_extra <- function(extra_root, kept) {
  if (!dir.exists(extra_root)) return(invisible(NULL))
  kept <- normalizePath(kept, mustWork = FALSE)
  for (d in list.dirs(extra_root, recursive = FALSE, full.names = TRUE)) {
    if (!(normalizePath(d, mustWork = FALSE) %in% kept)) unlink(d, recursive = TRUE)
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
#' @param ... Additional arguments passed to methods.
#' @return (invisibly) The input \code{MarchRProject} with its \code{dir} field set to \code{path}.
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

  embedding_res <- .persist_embedding_models(
    project, shell, root, copy = copy, overwrite = overwrite
  )
  project <- embedding_res$project
  shell <- embedding_res$shell
  external <- c(external, embedding_res$external)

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

  extra_acc <- new.env(parent = emptyenv())
  extra_acc$kept <- character(0)
  shell <- .persist_extra_iterables(shell, "x", root, copy, overwrite, extra_acc)

  agg_res <- .persist_linkage_aggregates(shell, root, copy, external)
  shell <- agg_res$shell
  external <- agg_res$external
  extra_acc$kept <- c(extra_acc$kept, agg_res$kept)

  if (had_prior_save) .prune_extra(file.path(root, "extra"), extra_acc$kept)
  if (had_prior_save) .prune_embedding_models(root, embedding_res$kept)

  if (.has_iterable(shell)) {
    rlang::abort(paste(
      "The project holds a BPCells matrix/fragment that could not be persisted",
      "safely; save_project cannot persist it."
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

  # Backward-compatible initialization for projects saved before these
  # project-level registries existed.
  if (is.null(shell$dim_reductions)) shell$dim_reductions <- list()
  if (is.null(shell$embeddings)) shell$embeddings <- list()

  root <- normalizePath(path, mustWork = FALSE)

  # Reopen every persisted iterable (datasets matrices/fragments plus any extra
  # iterables under <root>/extra)
  reopen_acc <- new.env(parent = emptyenv())
  reopen_acc$missing <- character(0)
  shell <- .reopen_refs(shell, root, reopen_acc)

  if (length(reopen_acc$missing) > 0) {
    rlang::abort(c(
      "Cannot load project; referenced data directories are missing:",
      reopen_acc$missing
    ))
  }

  # Linkage aggregate matrices are referenced by plain path attrs (not
  # marchr_ondisk_refs), so .reopen_refs skips them; rebase their relative
  # paths against the load root so they survive a directory rename.
  shell <- .rebase_linkage_aggregates(shell, root)

  embedding_res <- .rebase_embedding_models(shell, root)
  shell <- embedding_res$shell
  if (length(embedding_res$missing) > 0) {
    rlang::abort(c(
      "Cannot load project; referenced embedding model archives are missing:",
      embedding_res$missing
    ))
  }

  shell$dir <- root
  validate_MarchRProject(shell)
}
