# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

########################################################################
# set_gene_annotations() method definition
########################################################################

#' Add gene annotations to an object
#'
#' These functions add gene annotations from GENCODE to Genome or MarchRProject objects.
#' The annotations can be either genes or transcripts.
#'
#' @param x (Genome or MarchRProject) Object that the gene annotations will be inserted into
#' @param annotation_type (character) One of "transcripts" or "genes". If genes, read gene annotations from
#' GENCODE. If "transcripts", read transcript models from gencode
#' @param name (character) The given name of the gene annotation within `x`. If not given, will default
#' to `annotation_type` value
#' @param dir_name (character) Location to store gene annotations
#' @param ... Additional arguments to be passed into `BPCells::read_gencode_genes()` or
#' `BPCells::read_gencode_transcripts`
#'
#' @seealso BPCells::read_gencode_transcripts BPCells::read_gencode_genes
#' @name set_gene_annotations
NULL

#' @keywords internal
#' @export
#' @noRd
set_gene_annotations <- function(x, ...) {
  UseMethod("set_gene_annotations")
}

#' @describeIn set_gene_annotations Add gene annotations to a Genome object
#' @export
set_gene_annotations.Genome <- function(
  x,
  annotation_type = c("transcripts", "genes"),
  name = character(0),
  dir_name = NULL,
  ...
) {
  # Validate inputs
  annotation_type <- match.arg(annotation_type)
  assert_for(name, "character")
  if (length(name) == 0) {
    name <- annotation_type
  }
  if (is.null(dir_name)) {
    dir_name <- tempdir()
  }

  # Get gene annotations
  # Capture user-supplied args to detect default annotation_set
  dots <- list(...)
  user_set <- dots[["annotation_set"]]

  if (annotation_type == "transcripts") {
    gene_annotation <- tryCatch(
      BPCells::read_gencode_transcripts(
        dir = dir_name,
        features = 'transcript',
        ...
      ),
      error = function(e) {
        if (is.null(user_set) && grepl("basic", conditionMessage(e), fixed = TRUE)) {
          rlang::abort(c(
            sprintf(
              "GENCODE release '%s' does not have a 'basic' annotation set.",
              dots[["release"]] %||% "latest"
            ),
            i = "Releases before 23 do not provide 'basic' annotations.",
            i = "Use: annotation_set = \"comprehensive\""
          ))
        }
        stop(e)
      }
    )
  } else {
    gene_annotation <- tryCatch(
      BPCells::read_gencode_genes(dir = dir_name, ...),
      error = function(e) {
        if (is.null(user_set) && grepl("basic", conditionMessage(e), fixed = TRUE)) {
          rlang::abort(c(
            sprintf(
              "GENCODE release '%s' does not have a 'basic' annotation set.",
              dots[["release"]] %||% "latest"
            ),
            i = "Releases before 23 do not provide 'basic' annotations.",
            i = "Use: annotation_set = \"comprehensive\""
          ))
        }
        stop(e)
      }
    )
  }

  # Warn if no annotations were returned (common with older GENCODE releases)
  if (nrow(gene_annotation) == 0) {
    user_choice <- dots[["transcript_choice"]]
    release_str <- dots[["release"]] %||% "latest"
    rlang::abort(c(
      sprintf(
        "GENCODE release '%s' returned 0 %s.",
        release_str, annotation_type
      ),
      if (annotation_type == "transcripts" && (is.null(user_choice) || user_choice != "all"))
        c(
          i = sprintf(
            "Release '%s' may not support transcript_choice = '%s' (MANE_Select requires release >= 38, Ensembl_Canonical >= 28).",
            release_str, user_choice %||% "MANE_Select"
          ),
          i = "Use: transcript_choice = \"all\""
        )
    ))
  }

  # Add `gene_annotation` to `annotations`
  if (is(x, "Genome")) {
    x$annotations[[name]] <- gene_annotation
  } else {
    x$genome$annotations[[name]] <- gene_annotation
  }
  return(x)
}

#' @describeIn set_gene_annotations Add gene annotations to a MarchRProject
#' @export
set_gene_annotations.MarchRProject <- function(
  x,
  annotation_type = c("transcripts", "genes"),
  name = character(0),
  dir_name = character(0),
  ...
) {
  # Validate inputs
  assert_for(name, "character")
  annotation_type <- match.arg(annotation_type)
  if (length(name) == 0) {
    name <- annotation_type
  }
  dir_name <- ifelse(identical(dir_name, character(0)), x$dir, dir_name)

  # Add gene annotations to project
  x$genome <- set_gene_annotations(
    x$genome,
    annotation_type,
    name,
    dir_name,
    ...
  )
  return(x)
}

########################################################################
# get_gene_annotations() method definition
########################################################################

#' Get gene annotations from a Genome or MarchRProject object.
#' @param x (Genome or MarchRProject) The object to get gene annotations from.
#' @param name (character) The name of the gene annotations to retrieve.
#' If not given, will first check for "transcripts" and then "genes".
#' @name get_gene_annotations
NULL

#' @export
#' @noRd
get_gene_annotations <- function(x, name = character(0), ...) {
  UseMethod("get_gene_annotations")
}
#' @rdname get_gene_annotations
#' @export
get_gene_annotations.Genome <- function(x, name = character(0), ...) {
  # Validate inputs
  assert_for(name, "character")
  if (length(name) == 0) {
    if ("transcripts" %in% names(x$annotations)) {
      name <- "transcripts"
    } else if ("genes" %in% names(x$annotations)) {
      name <- "genes"
    } else {
      stop("No gene annotations found in the Genome object.")
    }
  }
  if (!name %in% names(x$annotations)) {
    stop(paste("No gene annotations found with name:", name))
  }
  return(x$annotations[[name]])
}
#' @rdname get_gene_annotations
#' @export
get_gene_annotations.MarchRProject <- function(x, name = character(0), ...) {
  # Validate inputs
  return(get_gene_annotations(x$genome, name = name, ...))
}

########################################################################
# set_blacklist() method definition
########################################################################

#' Add a blacklist to an object
#' @param x (Genome or MarchRProject) The object to add the blacklist to.
#' @param genome (character) The genome assembly to use. Default is "hg38".
#' @param name (character) The name of the blacklist. Default is "blacklist".
#' @param dir_name (character) The directory where the blacklist file is stored.
#' If not provided, defaults to a temporary directory.
#' @param ... Additional arguments for future extensibility.
#' @name set_blacklist
NULL

#' @export
#' @noRd
set_blacklist <- function(
  x,
  genome = 'hg38',
  name = 'blacklist',
  dir_name = character(0),
  ...
) {
  UseMethod("set_blacklist")
}
#' @export
#' @rdname set_blacklist
set_blacklist.Genome <- function(
  x,
  genome = "hg38",
  name = "blacklist",
  dir_name = character(0)
) {
  # Validate inputs
  assert_for(genome, "character")
  assert_for(dir_name, "character")
  assert_for(name, "character")
  dir_name <- ifelse(identical(dir_name, character(0)), tempdir(), dir_name)
  x$annotations[[name]] <- BPCells::read_encode_blacklist(dir_name, genome)
  return(x)
}
#' @export
#' @rdname set_blacklist
set_blacklist.MarchRProject <- function(
  x,
  genome = "hg38",
  name = "blacklist",
  dir_name = character(0)
) {
  assert_for(genome, "character")
  assert_for(name, "character")
  assert_for(dir_name, "character")
  dir_name <- ifelse(identical(dir_name, character(0)), x$dir, dir_name)
  x$genome <- set_blacklist(
    x$genome,
    genome = genome,
    name = name,
    dir_name = x$dir
  )
  return(x)
}

########################################################################
# get_blacklist() method definition
########################################################################

#' Get the blacklist from a Genome or MarchRProject object.
#' @param x (Genome or MarchRProject) The object to get the blacklist from.
#' @param name (character) The name of the blacklist to retrieve.
#' @name get_blacklist
NULL

#' @export
#' @noRd
get_blacklist <- function(x, name = "blacklist", ...) {
  UseMethod("get_blacklist")
}
#' @export
#' @rdname get_blacklist
get_blacklist.Genome <- function(x, name = "blacklist", ...) {
  # Validate inputs
  assert_for(name, "character")
  if (!name %in% names(x$annotations)) {
    stop(paste("No blacklist found with name:", name))
  }
  return(x$annotations[[name]])
}
#' @export
#' @rdname get_blacklist
get_blacklist.MarchRProject <- function(x, name = "blacklist", ...) {
  # Validate inputs
  assert_for(name, "character")
  if (!name %in% names(x$genome$annotations)) {
    stop(paste("No blacklist found with name:", name))
  }
  return(x$genome$annotations[[name]])
}

########################################################################
# set_chrom_sizes() method definition
########################################################################
#' Set chromosome sizes for a Genome or MarchRProject object
#' @param x (Genome or MarchRProject) The object to set chromosome sizes for.
#' @param genome (character) The genome assembly to use. Default is "hg38".
#' @param dir_name (character) The directory where the chromosome sizes file is stored.
#' If not provided, defaults to a temporary directory.
#' @details Wraps `BPCells::read_ucsc_chrom_sizes()`.
#' @name set_chrom_sizes
NULL

#' @export
#' @noRd
set_chrom_sizes <- function(x, genome = 'hg38', dir_name = character(0), ...) {
  UseMethod("set_chrom_sizes")
}

#' @rdname set_chrom_sizes
#' @export
set_chrom_sizes.Genome <- function(
  x,
  genome = "hg38",
  dir_name = character(0)
) {
  # Validate inputs
  assert_for(genome, "character")
  assert_for(dir_name, "character")
  dir_name <- ifelse(identical(dir_name, character(0)), tempdir(), dir_name)
  x$chromosome_size <- BPCells::read_ucsc_chrom_sizes(dir_name, genome)
  return(x)
}
#' @rdname set_chrom_sizes
#' @export
set_chrom_sizes.MarchRProject <- function(
  x,
  genome = "hg38",
  dir_name = character(0)
) {
  # Validate  inputs
  assert_for(genome, "character")
  assert_for(dir_name, "character")
  dir_name <- ifelse(identical(dir_name, character(0)), x$dir, dir_name)
  x$genome <- set_chrom_sizes(x$genome, genome = genome, dir_name = x$dir)
  return(x)
}

########################################################################
# get_chrom_sizes() method definition
########################################################################

#' Get chromosome sizes from a Genome or MarchRProject object
#' @param x (Genome or MarchRProject) The object to get chromosome sizes from.
#' @name get_chrom_sizes
NULL

#' @export
#' @noRd
get_chrom_sizes <- function(x, ...) {
  UseMethod("get_chrom_sizes")
}
#' @rdname get_chrom_sizes
#' @export
get_chrom_sizes.Genome <- function(x, ...) {
  if (is.null(x$chromosome_size)) {
    stop("No chromosome sizes found in the Genome object.")
  }
  return(x$chromosome_size)
}
#' @rdname get_chrom_sizes
#' @export
get_chrom_sizes.MarchRProject <- function(x, ...) {
  if (is.null(x$genome$chromosome_size)) {
    stop("No chromosome sizes found in the MarchRProject object.")
  }
  return(x$genome$chromosome_size)
}
