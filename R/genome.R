########################################################################
# set_gene_annotations() method definition
########################################################################

#' Add gene annotations to an object
#'
#' These functions add gene annotations from GENCODE to Genome or MarchRProject objects.
#' The annotations can be either genes or transcripts.
#'
#' @param x (Genome or MarchRProject) Object that the gene annotations will be inserted into
#' @param annotation_type (character) One of "transcripts", "genes", or "exons". \code{"transcripts"}
#' loads transcript-level rows (used for TSS QC). \code{"genes"} loads gene-level rows.
#' \code{"exons"} loads exon-level rows (consumed by the gene track for exon ticks).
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
  annotation_type = c("transcripts", "genes", "exons"),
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

  basic_handler <- function(e) {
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

  if (annotation_type == "transcripts") {
    gene_annotation <- tryCatch(
      BPCells::read_gencode_transcripts(
        dir = dir_name,
        features = 'transcript',
        ...
      ),
      error = basic_handler
    )
  } else if (annotation_type == "exons") {
    gene_annotation <- tryCatch(
      BPCells::read_gencode_transcripts(
        dir = dir_name,
        features = 'exon',
        ...
      ),
      error = basic_handler
    )
  } else {
    gene_annotation <- tryCatch(
      BPCells::read_gencode_genes(dir = dir_name, ...),
      error = basic_handler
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
  annotation_type = c("transcripts", "genes", "exons"),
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
    dir_name = dir_name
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
  x$genome <- set_chrom_sizes(x$genome, genome = genome, dir_name = dir_name)
  return(x)
}

########################################################################
# set_genome_sequence() method definition
########################################################################

# Map a genome shortcut (hg19/hg38/mm9/mm10/mm39) to a BSgenome package name.
.genome_to_bsgenome_package <- function(genome) {
  switch(
    genome,
    "hg19" = "BSgenome.Hsapiens.UCSC.hg19",
    "hg38" = "BSgenome.Hsapiens.UCSC.hg38",
    "mm9"  = "BSgenome.Mmusculus.UCSC.mm9",
    "mm10" = "BSgenome.Mmusculus.UCSC.mm10",
    "mm39" = "BSgenome.Mmusculus.UCSC.mm39",
    rlang::abort(sprintf(
      "Unknown genome '%s'. Known shortcuts: hg19, hg38, mm9, mm10, mm39. For other genomes pass `package = 'BSgenome.Foo.Bar.baz'` directly.",
      genome
    ))
  )
}

#' Set the BSgenome reference for a Genome or MarchRProject object
#' @param x (Genome or MarchRProject) The object to set the sequence reference for.
#' @param genome (character or NULL) Shortcut for common assemblies (`"hg19"`,
#'   `"hg38"`, `"mm9"`, `"mm10"`, `"mm39"`). Resolved to the matching
#'   `BSgenome.*` package name.
#' @param package (character or NULL) Direct BSgenome package name (e.g.
#'   `"BSgenome.Hsapiens.UCSC.hg38"`). Use this for assemblies not covered by
#'   `genome`. Mutually exclusive with `genome`.
#' @details Stores the BSgenome package name as a string in
#'   `proj$genome$sequence`. The actual BSgenome object is loaded on demand by
#'   downstream callers (`add_peak_gc()`, `add_motif_annotations()`).
#' @name set_genome_sequence
NULL

#' @export
#' @noRd
set_genome_sequence <- function(x, genome = NULL, package = NULL, ...) {
  UseMethod("set_genome_sequence")
}

#' @rdname set_genome_sequence
#' @export
set_genome_sequence.Genome <- function(x, genome = NULL, package = NULL, ...) {
  if (is.null(genome) && is.null(package)) {
    rlang::abort("Provide either `genome` (e.g. 'hg38') or `package` (e.g. 'BSgenome.Hsapiens.UCSC.hg38').")
  }
  if (!is.null(genome) && !is.null(package)) {
    rlang::abort("Provide only one of `genome` or `package`, not both.")
  }
  pkg <- if (!is.null(package)) {
    assert_for(package, "character")
    package
  } else {
    assert_for(genome, "character")
    .genome_to_bsgenome_package(genome)
  }
  if (!grepl("^BSgenome\\.", pkg)) {
    rlang::abort(sprintf(
      "Expected a BSgenome package name (starting with 'BSgenome.'), got '%s'.", pkg
    ))
  }
  x$sequence <- pkg
  return(x)
}

#' @rdname set_genome_sequence
#' @export
set_genome_sequence.MarchRProject <- function(x, genome = NULL, package = NULL, ...) {
  x$genome <- set_genome_sequence(x$genome, genome = genome, package = package)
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
