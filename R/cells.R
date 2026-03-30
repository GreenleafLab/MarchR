# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

#################
# cell_names() definition
#################

#' Get all cell names in an aligned dataset/project.
#' @param proj (MarchRDataset, MarchRProject) The project/dataset of interest.
#' @param include_matrices (logical) Whether to include matrices in cell name search.
#' @param include_fragments (logical) Whether to include fragments in cell names search.
#' @returns if proj is a `MarchRDataset`, return a character vector with all cell names in the project.
#' If proj is a `MarchRProject`, return a named list with names corresponding to datasets, and values as a character vector with all
#' cell names in a project.
#' @details Requires cell alignment in proj
#' @export
cell_names <- function(
  proj,
  include_matrices = TRUE,
  include_fragments = TRUE,
  ...
) {
  UseMethod("cell_names")
}
#' @inheritParams subset_cells
#' @export
cell_names.MarchRDataset <- function(
  proj,
  include_matrices = TRUE,
  include_fragments = TRUE
) {
  res <- character(0)
  if (!validate_cell_alignment(proj)) {
    rlang::abort(
      "Matrices in dataset are not aligned.  Please run align_cells() first."
    )
  }
  if (include_matrices) {
    matrix_cell_names <- purrr::map(
      proj$matrices,
      ~ tryCatch(colnames(.x), error = function(e) character(0))
    ) %>%
      purrr::flatten_chr() %>%
      unique()
    res <- c(res, matrix_cell_names)
  }
  if (include_fragments) {
    fragment_cell_names <- purrr::map(
      proj$fragments,
      ~ tryCatch(cellNames(.x), error = function(e) character(0))
    ) %>%
      purrr::flatten_chr() %>%
      unique()
    res <- unique(c(res, fragment_cell_names))
  }
  return(res)
}
#' @inheritParams cell_names
#' @export
cell_names.MarchRProject <- function(
  proj,
  include_matrices = TRUE,
  include_fragments = TRUE
) {
  if (!all(unlist(validate_cell_alignment(proj), use.names = FALSE))) {
    rlang::abort(
      "Matrices in dataset are not aligned.  Please run align_cells() first."
    )
  }
  return(
    purrr::map(
      proj$datasets,
      ~ cell_names(
        .x,
        include_matrices = include_matrices,
        include_fragments = include_fragments
      )
    )
  )
}

#################
# Cell name prefixing
#################

#' Strip dataset prefix from cell names added when inserting into \code{MarchRProject}
#'
#' @param cell_names (character) Cell names, potentially prefixed with `dataset_name<sep>`.
#' @param sep (character) Separator between dataset name and barcode. Default `#`
#' @return Character vector with prefixes removed. Names without the separator are returned unchanged.
#'
#' @export
strip_cell_prefix <- function(cell_names, sep = "#") {
  sub(paste0("^[^", sep, "]+", sep), "", cell_names)
}

.prefix_cell_names_matrix <- function(mat, dataset_name, sep = "#") {
  prefix <- paste0(dataset_name, sep)
  cn <- colnames(mat)
  if (length(cn) > 0 && all(startsWith(cn, prefix))) return(mat)
  colnames(mat) <- paste0(prefix, cn)
  mat
}

.prefix_cell_names_fragments <- function(frags, dataset_name, sep = "#") {
  prefix <- paste0(dataset_name, sep)
  cn <- cellNames(frags)
  if (length(cn) > 0 && all(startsWith(cn, prefix))) return(frags)
  prefix_cell_names(frags, prefix)
}
