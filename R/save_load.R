########################################################################
# Project save / load: save_project() / load_project()
########################################################################

# Placeholder for a BPCells object in project.rds. A plain ref points at one stored directory;
# composite refs (path = NA) hold `subset_of` plus `rows`/`cols`, a fragments `recipe`, or a
# `tile_recipe` whose tile names are rebuilt at load (`named` marks those layers).
new_ondisk_ref <- function(kind, path, relative, ...) {
  structure(
    list(kind = kind, path = path, relative = relative, ...),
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

.saved_path <- function(path, root) {
  .path_relative_to(path, root) %||% normalizePath(path, mustWork = FALSE)
}

.ref_names_hash <- function(obj, kind) {
  keys <- if (kind == "matrix") dimnames(obj) else list(cellNames(obj), chrNames(obj))
  digest::digest(keys, algo = "xxhash64", serializeVersion = 2L)
}

.ref_to <- function(kind, dir, root, obj, check_names = TRUE) {
  rel <- .path_relative_to(dir, root)
  new_ondisk_ref(
    kind, rel %||% normalizePath(dir, mustWork = FALSE), !is.null(rel),
    dim = if (kind == "matrix") dim(obj),
    names_hash = if (check_names) .ref_names_hash(obj, kind)
  )
}

.session_temp_dir <- function() normalizePath(tempdir(), mustWork = FALSE)

.in_session_temp <- function(paths) {
  paths <- normalizePath(paths, mustWork = FALSE)
  temp <- .session_temp_dir()
  paths == temp | startsWith(paths, paste0(temp, .Platform$file.sep))
}

# R deletes its session temp dir on exit, so a save outside it must copy data stored there.
.needs_own_copy <- function(paths, root) !.in_session_temp(root) & .in_session_temp(paths)

# Apply `f` to each leaf fragments object under `frags`, keeping the layers above it.
.map_fragment_leaves <- function(frags, f) {
  if (methods::.hasSlot(frags, "fragments")) {
    frags@fragments <- .map_fragment_leaves(frags@fragments, f)
  } else if (methods::.hasSlot(frags, "fragments_list")) {
    frags@fragments_list <- lapply(frags@fragments_list, .map_fragment_leaves, f = f)
  } else {
    frags <- f(frags)
  }
  frags
}

.fragment_leaves <- function(frags) {
  leaves <- list()
  .map_fragment_leaves(frags, function(leaf) {
    leaves[[length(leaves) + 1L]] <<- leaf
    leaf
  })
  leaves
}

# Names selecting `obj` from `leaf`, per subset axis; NULL if that axis lacks unique names.
.subset_selection <- function(obj, leaf) {
  sel <- list()
  for (axis in 1:2) {
    leaf_names <- dimnames(leaf)[[axis]]
    if (!is.null(leaf_names) && identical(dimnames(obj)[[axis]], leaf_names)) next
    if (is.null(leaf_names) || anyDuplicated(leaf_names) > 0) return(NULL)
    sel[[c("rows", "cols")[axis]]] <- dimnames(obj)[[axis]]
  }
  sel
}

# Layers from `obj` down to its TileMatrix if each has one matrix input; else NULL.
.tile_layers <- function(obj) {
  layers <- list(obj)
  while (!is(obj, "TileMatrix") && methods::.hasSlot(obj, "matrix")) {
    obj <- obj@matrix
    layers[[length(layers) + 1L]] <- obj
  }
  if (is(obj, "TileMatrix")) layers
}

# Rebuild `obj` with `f(layer, depth)` applied to each layer, TileMatrix first.
.map_tile_layers <- function(obj, f, depth = 1L) {
  if (!is(obj, "TileMatrix")) obj@matrix <- .map_tile_layers(obj@matrix, f, depth + 1L)
  f(obj, depth)
}

# Tile names, cached in `acc` so datasets sharing a tiling build them once.
.tile_names <- function(tiles, acc) {
  .tile_names_for(data.frame(
    chr = tiles@chr_levels[tiles@chr_id + 1L], start = tiles@start, end = tiles@end,
    tile_width = tiles@tile_width
  ), acc)
}

# For copy = FALSE: a ref to `obj`'s stored data, or a string saying why it must be written.
.reference_in_place <- function(obj, kind, root) {
  tiles <- if (kind == "matrix") .tile_layers(obj)
  if (!is.null(tiles)) {
    tile_names <- tiles[[length(tiles)]]@dimnames[[1]]
    named <- !vapply(tiles, function(layer) is.null(layer@dimnames[[1]]), logical(1))
    if (!all(vapply(tiles[named], function(layer) identical(layer@dimnames[[1]], tile_names),
                    logical(1)))) {
      return("its row names differ from the tiles it is computed from")
    }
    leaves <- .fragment_leaves(tiles[[length(tiles)]]@fragments)
  } else if (kind == "matrix") {
    subset <- is(obj, "MatrixSubset")
    leaf <- if (subset) obj@matrix else obj
    if (is(leaf, "MatrixDir") && !.stored_as_viewed(leaf)) {
      return("it is a transposed view (t()) of a stored matrix")
    }
    sel <- if (is(leaf, "MatrixDir")) {
      if (subset) .subset_selection(obj, leaf) else list()
    }
    if (is.null(sel)) return("it is not stored on disk as a matrix or a cell/feature subset of one")
    leaves <- list(leaf)
  } else {
    leaves <- .fragment_leaves(obj)
  }
  if ((kind == "fragments" || !is.null(tiles)) &&
      !all(vapply(leaves, is, logical(1), class2 = "FragmentsDir"))) {
    return("its fragments are not stored in BPCells fragment directories")
  }
  dirs <- vapply(leaves, function(leaf) leaf@dir, character(1))
  if (any(.needs_own_copy(dirs, root))) {
    return("it is stored in R's temporary directory, which is deleted when R exits")
  }

  saved_leaf <- function(leaf) {
    leaf@dir <- .saved_path(leaf@dir, root)
    leaf
  }
  # path = NA makes older loaders fail on a missing directory instead of opening the full matrix.
  ref <- if (!is.null(tiles)) {
    # Tile names are rebuilt at load, so the save stays small.
    recipe <- .map_tile_layers(obj, function(layer, depth) {
      if (is(layer, "TileMatrix")) {
        layer@fragments <- .map_fragment_leaves(layer@fragments, saved_leaf)
      }
      if (named[[depth]]) layer@dimnames[1] <- list(NULL)
      layer
    })
    new_ondisk_ref("matrix", NA_character_, NA, tile_recipe = recipe, named = named)
  } else if (kind == "fragments" && !is(obj, "FragmentsDir")) {
    new_ondisk_ref("fragments", NA_character_, NA, recipe = .map_fragment_leaves(obj, saved_leaf))
  } else if (kind == "matrix" && length(sel) > 0) {
    new_ondisk_ref(
      "matrix", NA_character_, NA,
      subset_of = .ref_to("matrix", dirs, root, leaf),
      rows = sel$rows, cols = sel$cols
    )
  } else {
    .ref_to(kind, dirs, root, obj)
  }
  dirs <- normalizePath(dirs, mustWork = FALSE)
  inside <- !vapply(lapply(dirs, .path_relative_to, root = root), is.null, logical(1))
  list(ref = ref, kept = dirs[inside], external = dirs[!inside])
}

# Detect any BPCells iterable left in the shell
.has_iterable <- function(x) {
  if (is(x, "marchr_ondisk_ref")) return(FALSE)
  if (is(x, "IterableMatrix") || is(x, "IterableFragments")) return(TRUE)
  if (is.list(x)) return(any(vapply(unclass(x), .has_iterable, logical(1))))
  FALSE
}

# Byte-copy a stored BPCells directory.
.copy_stored_dir <- function(src, target, overwrite) {
  # List first: the target may sit inside src.
  files <- list.files(src, full.names = TRUE, all.files = TRUE, no.. = TRUE)
  if (length(files) == 0) rlang::abort(sprintf("No stored data found in '%s'.", src))
  if (dir.exists(target)) {
    if (!overwrite) rlang::abort(sprintf("Path already exists: '%s'.", target))
    unlink(target, recursive = TRUE)
  }
  dir.create(target, recursive = TRUE, showWarnings = FALSE)
  if (!all(file.copy(files, target, recursive = TRUE, copy.mode = FALSE))) {
    rlang::abort(sprintf("Failed to copy '%s' to '%s'.", src, target))
  }
}

# FALSE for a t() view (flips the layout flag, not the files); a missing directory passes.
.stored_as_viewed <- function(mat) {
  order_file <- file.path(mat@dir, "storage_order")
  !file.exists(order_file) || identical(mat@transpose, readLines(order_file, warn = FALSE) == "row")
}

# BPCells directories are flat; a subdirectory means nested paths or another slot's data.
.copyable_leaf <- function(obj, leaf_class, target) {
  flat <- function(dir) length(list.dirs(dir, recursive = FALSE)) == 0
  is(obj, leaf_class) && (!is(obj, "MatrixDir") || .stored_as_viewed(obj)) &&
    flat(obj@dir) && flat(target)
}

# Persist one iterable. Returns list(ref, handle, kept, external): ref for the shell, live handle,
# and the directories under / outside `root` that the ref reads.
.persist_iterable <- function(obj, kind, target_dir, root, copy, overwrite) {
  if (!copy) {
    placed <- .reference_in_place(obj, kind, root)
    if (!is.character(placed)) return(c(placed, list(handle = obj)))
    rlang::inform(sprintf("Writing '%s' into the saved project: %s.", target_dir, placed))
  }
  leaf_class <- if (kind == "matrix") "MatrixDir" else "FragmentsDir"
  target_norm <- normalizePath(target_dir, mustWork = FALSE)

  if (is(obj, leaf_class) && identical(normalizePath(obj@dir, mustWork = FALSE), target_norm)) {
    handle <- obj
  } else if (.copyable_leaf(obj, leaf_class, target_norm)) {
    .copy_stored_dir(obj@dir, target_norm, overwrite)
    # Same files; reopening would re-read or rebuild the row names.
    handle <- obj
    handle@dir <- target_norm
  } else {
    writer <- if (kind == "matrix") write_matrix_dir else write_fragments_dir
    dir.create(dirname(target_dir), showWarnings = FALSE, recursive = TRUE)
    # Remove stale tiling
    unlink(file.path(target_dir, .TILING_FILE))
    handle <- rlang::with_options(
      writer(obj, target_dir, overwrite = overwrite),
      rlib_message_verbosity = "quiet"
    )
    tiling <- if (is(obj, "MatrixDir")) file.path(obj@dir, .TILING_FILE)
    if (length(tiling) && file.exists(tiling)) {
      .store_tiling(target_dir, readRDS(tiling))
      handle <- BPCells::open_matrix_dir(target_dir)
      handle@dimnames[[1]] <- rownames(obj)
    }
  }
  ref <- .ref_to(kind, target_norm, root, handle, check_names = !copy)
  list(ref = ref, handle = handle, kept = target_norm, external = character(0))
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
    res <- .persist_iterable(x, kind, file.path(root, "extra", name), root, copy, overwrite)
    acc$kept <- c(acc$kept, res$kept)
    acc$external <- c(acc$external, res$external)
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

.reopen_fragment_leaf <- function(leaf, root, acc) {
  dir <- if (.is_absolute_path(leaf@dir)) leaf@dir else file.path(root, leaf@dir)
  if (.is_absolute_path(leaf@dir)) acc$external <- c(acc$external, dir)
  if (!dir.exists(dir)) {
    acc$missing <- c(acc$missing, dir)
    return(leaf)
  }
  reopened <- open_fragments_dir(dir)
  if (!identical(cellNames(reopened), cellNames(leaf)) ||
      !identical(chrNames(reopened), chrNames(leaf))) {
    acc$changed <- c(acc$changed, dir)
  }
  reopened
}

.reopen_tile_recipe <- function(ref, root, acc) {
  tile_names <- NULL
  .map_tile_layers(ref$tile_recipe, function(layer, depth) {
    if (is(layer, "TileMatrix")) {
      layer@fragments <- .map_fragment_leaves(
        layer@fragments, function(leaf) .reopen_fragment_leaf(leaf, root, acc)
      )
      if (any(ref$named)) tile_names <<- .tile_names(layer, acc)
    }
    if (ref$named[[depth]]) layer@dimnames[[1]] <- tile_names
    layer
  })
}

.reopen_ref <- function(ref, root, acc) {
  if (!is.null(ref$tile_recipe) || !is.null(ref$recipe) || !is.null(ref$subset_of)) {
    acc$recipes <- acc$recipes + 1L
  }
  if (!is.null(ref$tile_recipe)) return(.reopen_tile_recipe(ref, root, acc))
  if (!is.null(ref$recipe)) {
    return(.map_fragment_leaves(ref$recipe, function(leaf) .reopen_fragment_leaf(leaf, root, acc)))
  }
  if (!is.null(ref$subset_of)) {
    mat <- .reopen_ref(ref$subset_of, root, acc)
    if (!is(mat, "IterableMatrix")) return(ref)
    if (!all(ref$rows %in% rownames(mat)) || !all(ref$cols %in% colnames(mat))) {
      acc$changed <- c(acc$changed, mat@dir)
      return(ref)
    }
    if (!is.null(ref$rows)) mat <- mat[ref$rows, ]
    if (!is.null(ref$cols)) mat <- mat[, ref$cols]
    return(mat)
  }
  dir <- if (isTRUE(ref$relative)) file.path(root, ref$path) else ref$path
  if (!isTRUE(ref$relative)) acc$external <- c(acc$external, dir)
  if (!dir.exists(dir)) {
    acc$missing <- c(acc$missing, dir)
    return(ref)
  }
  obj <- if (ref$kind == "fragments") open_fragments_dir(dir) else .open_matrix_dir(dir, acc)
  if ((!is.null(ref$dim) && !all(dim(obj) == ref$dim)) ||
      (!is.null(ref$names_hash) && !identical(.ref_names_hash(obj, ref$kind), ref$names_hash))) {
    acc$changed <- c(acc$changed, dir)
    return(ref)
  }
  obj
}

# Reopen every ref in `x`; record missing dirs in `acc$missing` and mismatches in `acc$changed`.
.reopen_refs <- function(x, root, acc) {
  if (is(x, "marchr_ondisk_ref")) return(.reopen_ref(x, root, acc))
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
    if (copy || .needs_own_copy(src, root)) {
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
      if (copy) project$embeddings[[embedding_name]]$model_path <- target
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

.prune_children <- function(root, kept) {
  if (!dir.exists(root)) return(invisible(NULL))
  kept <- normalizePath(kept, mustWork = FALSE)
  for (d in list.dirs(root, recursive = FALSE, full.names = TRUE)) {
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
  if (!copy && !.needs_own_copy(src_norm, root)) {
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

.LINKAGE_AGGREGATES <- list(
  c("co_accessibility", "agg_path", file.path("extra", "linkage-coaccessibility")),
  c("peak2gene_links", "atac_path", file.path("extra", "linkage-peak2gene-atac")),
  c("peak2gene_links", "rna_path", file.path("extra", "linkage-peak2gene-rna"))
)

# Persist linkage aggregate matrices referenced by path attributes.
.persist_linkage_aggregates <- function(shell, root, copy, external) {
  shell_class <- class(shell)
  shell <- unclass(shell)
  kept <- character(0)
  for (spec in .LINKAGE_AGGREGATES) {
    slot <- spec[[1]]
    if (is.null(shell[[slot]])) next
    res <- .persist_linkage_aggregate(
      attr(shell[[slot]], spec[[2]]), spec[[3]], root, copy
    )
    attr(shell[[slot]], spec[[2]]) <- res$path
    if (!is.null(res$external)) external <- c(external, res$external)
    if (!is.null(res$kept)) kept <- c(kept, res$kept)
  }
  list(shell = structure(shell, class = shell_class), external = external, kept = kept)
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
  shell_class <- class(shell)
  shell <- unclass(shell)
  for (spec in .LINKAGE_AGGREGATES) {
    slot <- spec[[1]]
    if (!is.null(shell[[slot]])) {
      shell[[slot]] <- .rebase_linkage_path(shell[[slot]], spec[[2]], root)
    }
  }
  structure(shell, class = shell_class)
}

#' Save a MarchRProject to a directory
#'
#' @param project (MarchRProject) Project to save.
#' @param path (character) Destination directory to write the project into.
#' @param copy (logical) If \code{TRUE}, write a self-contained copy: stored data is copied and
#'   queued operations (cell subsets, cell name prefixes, lazy matrices) are computed and stored.
#'   If \code{FALSE}, write a checkpoint that points at stored data and keeps queued operations as
#'   recipes. Default: \code{TRUE}.
#' @param overwrite (logical) Allow overwriting into a directory that already holds a saved project. Default: \code{FALSE}.
#' @param ... Additional arguments passed to methods.
#' @return (invisibly) The input \code{MarchRProject}. With \code{copy = TRUE}, its \code{dir} is
#'   set to \code{path} and its matrices and fragments read from the copies.
#' @details
#' A checkpoint (\code{copy = FALSE}) reads stored data where it lives. For newly saved
#' checkpoints, \code{load_project()} checks matrix dimensions and the names and order of
#' matrix rows and columns, fragment cells, and chromosomes. Rewrites that preserve these
#' can still change the data the checkpoint reads. Data it cannot reference, such as data in
#' R's temporary directory, is written into \code{path}.
#'
#' An interrupted or failed save with \code{overwrite = TRUE} can leave the previous
#' save partially updated. Save to a new directory to preserve the previous save.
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
  if (!copy && !is.null(project$dir) && .needs_own_copy(project$dir, root)) {
    rlang::inform(paste(
      "The project's working directory is in R's temporary directory, which R deletes when it",
      "exits, so this checkpoint keeps its own copy of the data stored there. Create the project",
      "with a durable `dir` to keep checkpoints small."
    ))
  }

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
    project_dataset <- unclass(project$datasets[[ds_name]])
    shell_dataset <- unclass(shell$datasets[[ds_name]])
    for (slot in c("matrices", "fragments")) {
      kind <- if (slot == "matrices") "matrix" else "fragments"
      for (name in names(project_dataset[[slot]])) {
        target <- file.path(root, "datasets", ds_name, slot, name)
        res <- .persist_iterable(project_dataset[[slot]][[name]],
                                 kind, target, root, copy, overwrite)
        project_dataset[[slot]][[name]] <- res$handle
        shell_dataset[[slot]][[name]] <- res$ref
        kept <- c(kept, res$kept)
        external <- c(external, res$external)
      }
    }
    project$datasets[[ds_name]] <- structure(project_dataset, class = "MarchRDataset")
    shell$datasets[[ds_name]] <- structure(shell_dataset, class = "MarchRDataset")
  }

  extra_acc <- new.env(parent = emptyenv())
  extra_acc$kept <- character(0)
  extra_acc$external <- character(0)
  shell <- .persist_extra_iterables(shell, "x", root, copy, overwrite, extra_acc)
  external <- c(external, extra_acc$external)

  agg_res <- .persist_linkage_aggregates(shell, root, copy, external)
  shell <- agg_res$shell
  external <- unique(agg_res$external)
  extra_acc$kept <- c(extra_acc$kept, agg_res$kept)

  # Data under a copy = FALSE save may be read by other saves, so only copy = TRUE prunes.
  prune <- had_prior_save && copy
  if (prune) .prune_children(file.path(root, "extra"), extra_acc$kept)
  if (prune) .prune_children(file.path(root, "embeddings"), embedding_res$kept)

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

  if (prune) .prune_orphans(root, kept)

  shell$dir <- root
  if (!copy && !is.null(project$dir)) {
    attr(shell, "working_dir") <- normalizePath(project$dir, mustWork = FALSE)
  }
  attr(shell, "copy") <- copy
  saveRDS(shell, file.path(root, "project.rds"))

  if (copy) project$dir <- root
  invisible(project)
}

#' Load a MarchRProject saved by save_project()
#'
#' @param path (character) A project directory previously written by \code{\link{save_project}}.
#' @return The reconstructed \code{MarchRProject} with lazy, disk-backed matrices and fragments
#'   re-opened from where they were saved. A project saved with \code{copy = FALSE} gets back the
#'   working \code{dir} it had when saved, if that directory still exists; otherwise \code{dir}
#'   is \code{path}.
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
  reopen_acc$changed <- character(0)
  reopen_acc$external <- character(0)
  reopen_acc$recipes <- 0L
  reopen_acc$tile_names <- list()
  shell <- .reopen_refs(shell, root, reopen_acc)

  if (length(reopen_acc$missing) > 0) {
    rlang::abort(c(
      "Cannot load project; referenced data directories are missing:",
      unique(reopen_acc$missing)
    ))
  }
  if (length(reopen_acc$changed) > 0) {
    rlang::abort(c(
      "Cannot load project; referenced data no longer matches what was saved:",
      unique(reopen_acc$changed),
      i = "A step that rewrites this data ran after the project was saved with copy = FALSE."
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

  working_dir <- attr(shell, "working_dir")
  saved_copy <- attr(shell, "copy")
  attr(shell, "working_dir") <- NULL
  attr(shell, "copy") <- NULL
  shell$dir <- root
  if (!is.null(working_dir)) {
    if (dir.exists(working_dir)) {
      shell$dir <- working_dir
    } else {
      rlang::inform(sprintf(
        "The project's working directory '%s' no longer exists; new on-disk results go to '%s'.",
        working_dir, root
      ))
    }
  }
  if (isFALSE(saved_copy)) .inform_checkpoint(reopen_acc, working_dir)
  validate_MarchRProject(shell)
}

# Load notice for a copy = FALSE save: how many objects are recipes and where its data lives.
.inform_checkpoint <- function(acc, working_dir) {
  sources <- unique(acc$external)
  if (!is.null(working_dir)) {
    inside <- startsWith(sources, paste0(working_dir, .Platform$file.sep))
    sources <- c(if (any(inside)) working_dir, sources[!inside])
  }
  rlang::inform(c(
    "Loaded a checkpoint (saved with copy = FALSE).",
    i = if (acc$recipes > 0) sprintf(
      "%d of its matrices and fragment sets are recipes, recomputed each time they are read.",
      acc$recipes
    ),
    i = if (length(sources) > 0) {
      sprintf("It reads stored data from: %s", pretty_print_vector(sources, max_len = 3))
    }
  ))
}
