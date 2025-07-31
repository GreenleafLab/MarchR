# Copyright 2025 BPCellsProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

########################################################################
# set_gene_annotations() method definition
########################################################################
#' @export
set_gene_annotations <- function(x, ...) {
  UseMethod("set_gene_annotations")
}
#' Add gene annotations to a Genome object
#' @param x (Genome) Object that the gene annotations will be inserted into.
#' @param annotation_type (character) One of "transcripts" or "genes".  If genes, read ""gene"" annotations from
#' GENCODE.  If "transcripts", read transcript models from gencode.
#' @param name (character) The given name of the gene annotation within `x`.  If not given, will default
#' to `annotation_type` value. Ignored if x is `NULL`.
#' #' @param dir_name (character) Location to store gene annotations.
#' @param ... Additional arguments to be passed into `BPCells::read_gencode_genes()` or
#' `BPCells::read_gencode_transcripts`.
#' @export
#' @seealso BPCells::read_gencode_transcripts BPCells::read_gencode_genes
#' @method set_gene_annotations Genome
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
  if (annotation_type == "transcripts") {
    gene_annotation <- BPCells::read_gencode_transcripts(
      dir = dir_name,
      features = 'transcript',
      ...
    )
  } else {
    gene_annotation <- BPCells::read_gencode_genes(dir = dir_name, ...)
  }

  # Add `gene_annotation` to `annotations`
  if (is(x, "Genome")) {
    x$annotations[[name]] <- gene_annotation
  } else {
    x$genome$annotations[[name]] <- gene_annotation
  }
  return(x)
}

#' Add gene annotations to a BPCellsProject.
#' @param x (Genome) Object that the gene annotations will be inserted into.
#' @param annotation_type (character) One of "transcripts" or "genes".  If "genes", read gene annotations from
#' GENCODE.  If "transcripts", read transcript models from GENCODE.
#' @param dir_name (character) Location to store gene annotations. Will be stored in project directory if not given.
#' @param name (character) The given name of the gene annotation within `x`.  If not given, will default
#' to `annotation_type` value.
#' @param ... Additional arguments to be passed into `BPCells::read_gencode_genes()` or
#' `BPCells::read_gencode_transcripts`
#' @export
#' @seealso BPCells::read_gencode_transcripts BPCells::read_gencode_genes
set_gene_annotations.BPCellsProject <- function(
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
# set_blacklist() method definition
########################################################################

#' Add a blacklist to an object
#' @param x (Genome or BPCellsProject) The object to add the blacklist to.
#' @param genome (character) The genome assembly to use. Default is "hg38".
#' @param name (character) The name of the blacklist. Default is "blacklist".
#' @param dir_name (character) The directory where the blacklist file is stored.
#' If not provided, defaults to a temporary directory.
#' @param ... Additional arguments for future extensibility.
#' @export
#' @rdname set_blacklist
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
set_blacklist.BPCellsProject <- function(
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
# set_chrom_sizes() method definition
########################################################################
#' Set chromosome sizes for a Genome or BPCellsProject object
#' @param x (Genome or BPCellsProject) The object to set chromosome sizes for.
#' @param genome (character) The genome assembly to use. Default is "hg38".
#' @param dir_name (character) The directory where the chromosome sizes file is stored.
#' If not provided, defaults to a temporary directory.
#' @param ... Additional arguments for future extensibility.
#' @details Wraps `BPCells::read_ucsc_chrom_sizes()`.
#' @rdname set_chrom_sizes
#' @export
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
set_chrom_sizes.BPCellsProject <- function(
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
