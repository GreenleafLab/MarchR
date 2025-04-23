# Copyright 2025 BPCellsProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

#' Add gene annotations to either a BPCellsProject or a Genome object
#' @param proj (BPCellsProject, Genome) Object that the gene annotations will be inserted into
#' if `NULL`, return the gene annotation itself.
#' @param annotation_type (character) One of "transcripts" or "genes".  If genes, read gene annotations from
#' GENCODE.  If transcripts, read transcript models from gencode.
#' @param name (character) The given name of the gene annotation within `proj`.  If not given, will default
#' to `annotation_type` value. Ignored if proj is `NULL`
#' @param ... Additional arguments to be passed into `BPCells::read_gencode_genes()` or
#' `BPCells::read_gencode_transcripts`
#' @export
add_gene_annotations <- function(
  proj = NULL,
  annotation_type = c("transcripts", "genes"),
  name = character(0),
  ...
) {
  assertthat::assert_that(
    class(proj) %in% c("NULL", "Genome", "BPCellsProject")
  )
  # Validate inputs
  assertthat::assert_that(is.character(name))
  annotation_type <- match.arg(annotation_type)
  if (length(name) == 0) name <- annotation_type
  if (is(proj, "BPCellsProject")) dir_name = BPCellsProject$dir else
    dir_name = tempdir()

  # Get gene annotations
  if (annotation_type == "transcripts") {
    gene_annotation <- BPCells::read_gencode_transcripts(dir = dir_name, ...)
  } else gene_annotation <- BPCells::read_gencode_genes(dir = dir_name, ...)

  # Return gene annotations if `proj` is `NULL`
  if (is.null(proj)) return(gene_annotation)

  # If `proj` is a `Genome` add `gene_annotation` to `annotations`
  # If `proj` is a `BPCellsProject` add `gene_annotation` to the `genomes` list
  if (is(proj, "Genome")) proj$annotations[[name]] <- gene_annotation else
    proj$genome$annotations[[name]] <- gene_annotation

  return(proj)
}
