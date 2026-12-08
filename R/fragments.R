########################################################################
# get_fragment_names() method definition
########################################################################

#' Get all fragment names
#' @param proj (MarchRDataset; MarchRProject) Object with fragments to enumerate.
#' @name get_fragment_names
NULL

#' @export
#' @noRd
get_fragment_names <- function(proj, ...) {
  UseMethod("get_fragment_names")
}

#' @return
#'  **get_fragment_names<MarchRDataset>**: A character vector of fragment names in the dataset.
#' @export
#' @rdname get_fragment_names
get_fragment_names.MarchRDataset <- function(
  proj
) {
  return(names(proj$fragments))
}
#' @param datasets (character) A vector of dataset names to get fragment names from
#' @param as_list (logical) If `TRUE`, return a list of fragment names for each dataset.  If `FALSE`, return a single vector of fragment names.
#' @return
#' **get_fragment_names<MarchRProject>**: If `as_list = FALSE`, a character vector of all fragment names in the project.
#' If `as_list = TRUE`, a named list with dataset names as keys and character vectors of fragment names as values.
#' @rdname get_fragment_names
#' @export
get_fragment_names.MarchRProject <- function(
  proj,
  datasets = character(0),
  as_list = FALSE
) {
  assert_for(datasets, "character")
  frags_names <- character(0)
  if (length(datasets) == 0) {
    datasets <- names(proj$datasets)
  } else {
    assertthat::assert_that(
      all(datasets %in% names(proj$datasets)),
      msg = sprintf(
        "datasets %s not found in project",
        pretty_print_vector(datasets, max_len = 5)
      )
    )
  }
  frags_names <- purrr::map(
    datasets,
    ~ get_fragment_names(proj$datasets[[.x]])
  )
  if (as_list) {
    return(frags_names)
  }
  frags_names <- frags_names %>%
    unlist(use.names = FALSE) %>%
    unique()
  return(frags_names)
}


#' Smart selection for an fragment name in a BPCells{Project, Dataset} object.
#' @param proj (MarchRDataset | MarchRProject) The project or dataset to select the assay from.
#' @param frags_name (character) The name of the fragments to select.
#' @details
#' Will error out in the following cases:
#' - If there are multiple fragments in the project or dataset and no fragment name is provided.
#' - If the provided fragment name does not match any fragment in the project or dataset
#' - If there are no fragments in the project or dataset
#' @return (character) The name of the selected fragments.
#' @keywords internal
#' @export
select_fragment_name <- function(
  proj,
  frags_name = character(0)
) {
  assert_for(proj, c("MarchRDataset", "MarchRProject"))
  assert_for(frags_name, "character")
  all_frags <- get_fragment_names(proj)
  if (is(proj, "MarchRProject")) {
    all_frags <- unique(unlist(all_frags))
  }
  .resolve_one_name(frags_name, all_frags, "frags_name",
                    "fragment", "fragments")
}


########################################################################
# QC
########################################################################

#' Run pre-defined quality controls on frags that filters based on the number of frags and
#' tss enrichment on each cell.  Returns both the filtered fragments and the qc metrics.
#' @param frags (IterableFragments) Fragments to be filtered.
#' @param gene_annotations (data.frame-like) Table with at least chr, source, feature, start, end, score,
#' strand, frame, gene_id, and gene_type (See `BPCells::read_gencode_transcripts`)
#' @param blacklist (data.frame-like) Table with at least chr, start, end, and reason.  (See `BPCells::read_encode_blacklist`).
#' @param n_frags (numeric) Minimum threshold number of fragments in each cell for filtering `frags`.
#' @param tss_enrichment (numeric) Minimum threshold tss enrichment in each cell for filtering `frags`.
#' @export
run_fragment_qc <- function(
  frags,
  gene_annotations,
  blacklist,
  n_frags = 1000,
  tss_enrichment = 10
) {
  # Validate data
  assert_for(frags, "IterableFragments")
  assert_for(gene_annotations, "data.frame")
  assert_for(blacklist, "data.frame")
  assert_for(n_frags, "numeric")
  assert_for(tss_enrichment, "numeric")
  # Perform QC on fragments
  atac_qc <- BPCells::qc_scATAC(frags, gene_annotations, blacklist)
  pass_atac <- atac_qc %>%
    dplyr::filter(nFrags >= n_frags, TSSEnrichment >= tss_enrichment) %>%
    dplyr::pull(cellName)
  if (identical(pass_atac, character(0))) {
    rlang::abort(
      "All cells filtered during qc.  Consider setting read depth lower."
    )
  }

  frags <- frags %>% select_cells(pass_atac)
  res <- list(
    frags = frags,
    qc = atac_qc
  )
  return(res)
}

#' Perform quality control on fragments based on fragment count and TSS enrichment
#'
#' This function applies quality control filtering to fragments in a MarchR project or dataset.
#' It filters out cells with low fragment counts and low TSS enrichment scores, and stores 
#' the QC metrics for later use. The function is a wrapper around \code{\link{run_fragment_qc}} 
#' that integrates with MarchR objects and maintains cell alignment.
#'
#' @param proj (MarchRProject or MarchRDataset) The project or dataset containing the fragments to QC.
#' @param frags_name (character) The name of the fragments to perform QC on. If not provided,
#'   will use smart selection when only one fragment set is present.
#' @param dataset_name (character) For MarchRProject only. The dataset(s) to QC.
#'   Defaults to every dataset with fragments.
#' @param gene_annotations (data.frame) Gene annotation data frame with transcript information.
#'   For MarchRProject, if NULL, will use annotations from the project genome. Required columns
#'   depend on the underlying BPCells requirements.
#' @param blacklist (data.frame) Blacklisted genomic regions data frame. For MarchRProject, 
#'   if NULL, will use blacklist from the project genome. Required columns depend on the 
#'   underlying BPCells requirements.
#' @param n_frags (numeric) Minimum fragment count threshold for cell filtering. Cells with
#'   fewer than this many fragments will be removed. Default is 1000.
#' @param tss_enrichment (numeric) Minimum TSS enrichment threshold for cell filtering. Cells
#'   with TSS enrichment below this threshold will be removed. Default is 10.
#'   \strong{Note:} TSS enrichment is computed by \code{BPCells::qc_scATAC}, which uses a
#'   narrower flanking window than ArchR's \code{TSSEnrichment}. Scores from the two tools
#'   may not be directly comparable.
#' @param threads (integer) For MarchRProject only. Number of threads to fork dataset QC.
#'   Default \code{get_threads()}. Memory grows with \code{threads}; set \code{threads = 1} to
#'   run serially and save memory.
#' @param ... Additional arguments passed to methods.
#'
#' @return The input object with the specified fragments filtered and QC metrics stored.
#'   For MarchRDataset: Returns the dataset with filtered fragments in \code{fragments} slot
#'   and QC metrics in \code{qc_frags} slot.
#'   For MarchRProject: Returns the project with the specified datasets updated.
#'
#' @details
#' The function performs the following steps:
#' \enumerate{
#'   \item Calculates fragment count per cell
#'   \item Calculates TSS enrichment scores per cell using gene annotations
#'   \item Filters out cells below the \code{n_frags} and \code{tss_enrichment} thresholds
#'   \item Updates the fragments with only passing cells
#'   \item Stores QC metrics for later retrieval with \code{\link{get_fragment_qc}}
#'   \item Validates cell alignment across matrices and fragments
#' }
#'
#' For MarchRProject objects, gene annotations and blacklist can be automatically retrieved
#' from the project genome if they have been previously set using \code{\link{set_gene_annotations}}
#' and \code{\link{set_blacklist}}.
#'
#' The QC metrics include per-cell statistics such as fragment counts and TSS enrichment,
#' which can be visualized using \code{\link{plot_tss_scatter}} to assess the filtering thresholds.
#'
#' @seealso
#' \code{\link{run_fragment_qc}} for the underlying QC function
#' \code{\link{get_fragment_qc}} for retrieving stored QC metrics
#' \code{\link{plot_tss_scatter}} for visualizing fragment QC distributions
#' \code{\link{set_gene_annotations}} for setting project gene annotations
#' \code{\link{set_blacklist}} for setting project blacklist
#'
#' @examples
#' \dontrun{
#' # Create a demo project with fragments
#' project <- create_example_project()
#' 
#' # Create gene annotations and blacklist (format depends on BPCells requirements)
#' gene_annot <- data.frame(
#'   chr = "chr1",
#'   start = seq(1000, 10000, 1000),
#'   end = seq(1500, 10500, 1000),
#'   strand = rep(c("+", "-"), length.out = 10),
#'   gene_id = paste0("gene_", 1:10),
#'   gene_name = paste0("GENE", 1:10)
#' )
#' 
#' blacklist <- data.frame(
#'   chr = "chr2",
#'   start = 1000,
#'   end = 2000
#' )
#'
#' # Perform quality control with annotations
#' project_qc <- qc_fragments(project, 
#'                            dataset_name = "dataset_1", 
#'                            frags_name = "fragments",
#'                            gene_annotations = gene_annot,
#'                            blacklist = blacklist,
#'                            n_frags = 500,
#'                            tss_enrichment = 5)
#'
#' # Retrieve QC metrics
#' qc_metrics <- get_fragment_qc(project_qc, dataset_name = "dataset_1", frags_name = "fragments")
#' head(qc_metrics)
#'
#' # Plot TSS enrichment vs fragment count
#' plot_tss_scatter(qc_metrics)
#' }
#'
#' @name qc_fragments
NULL

#' @export
#' @noRd
qc_fragments <- function(proj, frags_name, ...) {
  UseMethod("qc_fragments")
}
#' @rdname qc_fragments
#' @export
qc_fragments.MarchRDataset <- function(
  proj,
  frags_name = character(0),
  gene_annotations,
  blacklist,
  n_frags = 1000,
  tss_enrichment = 10
) {
  assert_for(frags_name, "character")
  assert_for(gene_annotations, "data.frame")
  assert_for(blacklist, "data.frame")
  assert_for(n_frags, "numeric")
  assert_for(tss_enrichment, "numeric")

  frags_name <- select_fragment_name(proj, frags_name)
  assertthat::assert_that(
    frags_name %in% names(proj$fragments),
    msg = sprintf(
      "Fragments %s not found in dataset",
      frags_name
    )
  )
  qc_res <- run_fragment_qc(
    proj$fragments[[frags_name]],
    gene_annotations,
    blacklist,
    n_frags,
    tss_enrichment
  )

  proj$fragments[[frags_name]] <- qc_res$frags
  proj$qc_frags[[frags_name]] <- qc_res$qc
  if (!validate_cell_alignment(proj)) {
    proj$cells_matching <- FALSE
  }
  return(proj)
}
#' @rdname qc_fragments
#' @export
qc_fragments.MarchRProject <- function(
  proj,
  dataset_name = character(0),
  frags_name = character(0),
  gene_annotations = NULL,
  blacklist = NULL,
  n_frags = 1000,
  tss_enrichment = 10,
  threads = get_threads()
) {
  assert_for(dataset_name, "character")
  assert_for(frags_name, "character")
  assert_for(n_frags, "numeric")
  assert_for(tss_enrichment, "numeric")
  assert_is_wholenumber(threads)

  dataset_names <- select_dataset_names(proj, dataset_name)
  if (!length(dataset_name)) {
    dataset_names <- Filter(function(ds) length(get_fragment_names(proj, ds)) > 0, dataset_names)
  }
  frags_names <- vapply(dataset_names, function(ds) select_fragment_name(proj$datasets[[ds]], frags_name), character(1))
  if (is.null(gene_annotations)) {
    assertthat::assert_that(
      "transcripts" %in% names(proj$genome$annotations),
      msg = paste(
        "Project genome requires transcript annotations for TSS enrichment QC.",
        'Please run `set_gene_annotations(proj, annotation_type = "transcripts")` first.'
      )
    )
    gene_annotations <- proj$genome$annotations$transcripts
  }
  if (is.null(blacklist)) {
    assertthat::assert_that(
      "blacklist" %in% names(proj$genome$annotations),
      msg = paste(
        "Project genome requires a blacklist for fragment QC.",
        "Please run `set_blacklist(proj)` first."
      )
    )
    blacklist <- proj$genome$annotations$blacklist
  }
  # qc_scATAC() is a full pass over each dataset's fragments, so it runs in workers (see .map_datasets()).
  qc <- .map_datasets(dataset_names, threads, function(ds) {
    run_fragment_qc(proj$datasets[[ds]]$fragments[[frags_names[[ds]]]], gene_annotations, blacklist, n_frags, tss_enrichment)
  })
  for (ds in dataset_names) {
    proj$datasets[[ds]]$fragments[[frags_names[[ds]]]] <- qc[[ds]]$frags
    proj$datasets[[ds]]$qc_frags[[frags_names[[ds]]]] <- qc[[ds]]$qc
    if (!validate_cell_alignment(proj$datasets[[ds]])) proj$datasets[[ds]]$cells_matching <- FALSE
  }
  return(proj)
}

#' Get fragment qc metrics
#' @param proj (MarchRProject; MarchRDataset) The project to get the qc metrics from.
#' @param frags_name (character) The name of the fragments to get the qc metrics from.
#' @return (data.frame) A data frame with the qc metrics for the fragments.
#' @name get_fragment_qc
NULL

#' @export
#' @noRd
get_fragment_qc <- function(
  proj,
  frags_name = character(0),
  ...
) {
  UseMethod("get_fragment_qc")
}
#' @export
#' @rdname get_fragment_qc
#' @method get_fragment_qc MarchRDataset
get_fragment_qc.MarchRDataset <- function(
  proj,
  frags_name = character(0)
) {
  assert_for(frags_name, "character")

  frags_name <- select_fragment_name(proj, frags_name)
  assertthat::assert_that(
    frags_name %in% names(proj$qc_frags),
    msg = sprintf(
      "QC information for fragments %s not found in dataset",
      frags_name
    )
  )
  return(proj$qc_frags[[frags_name]])
}
#' @param dataset_name (character) The dataset that the fragments are in.
#' @rdname get_fragment_qc
#' @method get_fragment_qc MarchRProject
#' @export
get_fragment_qc.MarchRProject <- function(
  proj,
  dataset_name = character(0),
  frags_name = character(0)
) {
  assert_for(proj, "MarchRProject")
  assert_for(dataset_name, "character")
  assert_for(frags_name, "character")

  dataset_name <- select_dataset_name(proj, dataset_name)
  frags_name <- select_fragment_name(proj, frags_name)
  assertthat::assert_that(
    frags_name %in% names(proj$datasets[[dataset_name]]$qc_frags),
    msg = sprintf(
      "QC information for fragments %s not found in dataset %s",
      frags_name,
      dataset_name
    )
  )
  return(proj$datasets[[dataset_name]]$qc_frags[[frags_name]])
}


########################################################################
# add_fragments() method definition
########################################################################

#' Add fragments to a MarchRDataset or a MarchRProject
#' @param proj (MarchRDataset; MarchRProject) Object that frags will be added to.
#' @param frags (IterableFragments) Pre-read fragments object that will be added to the object.
#' @param frags_name (character) What `frags` will be named in `proj`.
#' @name add_fragments
NULL

#' @noRd
#' @export
add_fragments <- function(proj, ...) {
  UseMethod("add_fragments")
}
#' @rdname add_fragments
#' @export
add_fragments.MarchRDataset <- function(
  proj,
  frags,
  frags_name,
  ...
) {
  # Validate data
  assert_for(frags, "IterableFragments")
  assertthat::assert_that(
    (is(frags_name, "character")) && length(frags_name) == 1
  )
  # Add fragments to the dataset
  proj$fragments[[frags_name]] <- frags
  if (!validate_cell_alignment(proj)) {
    proj$cells_matching <- FALSE
  }
  return(proj)
}
#' @rdname add_fragments
#' @param dataset_name (character) Which dataset in a MarchRProject that the fragments will be added to.
#' @param prefix_cells (logical) If `TRUE` (default), prefix `dataset_name#` to cell names to ensure uniqueness across datasets.
#' @details
#' ** Fragment dataset placement **
#' `add_fragments()` attempts to route to the dataset with the same name as `dataset_name`.  In the case
#' that this dataset doesn't exist, this function will add in an empty dataset with name `dataset_name` for the frags
#' to be added to.  However, if dataset_name is `character(0)`, a new dataset will be created with a default name instead.
#' @export
add_fragments.MarchRProject <- function(
  proj,
  frags,
  frags_name,
  dataset_name = character(0),
  prefix_cells = TRUE,
  ...
) {
  # Validate data
  assert_for(proj, "MarchRProject")
  assert_for(frags, "IterableFragments")
  assert_for(frags_name, "character")
  assert_for(dataset_name, "character")
  # Determine which dataset to use
  if (identical(dataset_name, character(0))) {
    assertthat::assert_that(
      length(proj$datasets) < 2,
      msg = "`dataset_name` must be defined if there is more than one dataset in `proj`"
    )
    if (length(proj$datasets) == 1) {
      dataset_name = names(proj$datasets)[1]
    } else {
      dataset_name <- "dataset_1"
      proj$datasets[[dataset_name]] <- MarchRDataset()
    }
  }
  if (!(dataset_name %in% names(proj$datasets))) {
    dataset_name <- dataset_name
    proj$datasets[[dataset_name]] <- MarchRDataset()
  }
  if (prefix_cells) {
    frags <- .prefix_cell_names_fragments(frags, dataset_name)
  }
  proj$datasets[[dataset_name]] <- add_fragments(
    proj$datasets[[dataset_name]],
    frags,
    frags_name,
    proj$genome
  )
  validate_MarchRProject(proj)
  return(proj)
}

########################################################################
# import_fragments_10x()
########################################################################

#' Import 10x fragment files as datasets
#'
#' Writes each 10x Genomics fragment file (`fragments.tsv.gz`) to BPCells' on-disk format inside the
#' project and adds it as its own dataset: the same `open_fragments_10x()`, `write_fragments_dir()` and
#' [add_fragments()] steps as the tutorials, for many files at once.
#'
#' @param proj (MarchRProject) Project to add the datasets to.
#' @param files (character) Fragment files, named by the dataset each one becomes.
#' @param frags_name (character) Name of the fragment assay in each dataset. Default `"ATAC"`.
#' @param cells (list; optional) Cell barcodes to keep, one character vector per dataset, named like
#'   `files`. Datasets it leaves out keep all their cells.
#' @param threads (integer) Number of threads to fork file imports. Default \code{get_threads()}.
#'   Each worker needs about 2 GB of memory, so memory grows with \code{threads}; set
#'   \code{threads = 1} to run serially and save memory.
#' @return The project with one new dataset per file.
#' @details Each file is written to `<proj$dir>/datasets/<dataset>/fragments/<frags_name>`, replacing
#'   anything already there. Cell names get the usual `dataset#` prefix when added.
#' @seealso [add_fragments()], [qc_fragments()]
#' @export
import_fragments_10x <- function(proj, files, frags_name = "ATAC", cells = NULL, threads = get_threads()) {
  assert_for(proj, "MarchRProject")
  assert_for(frags_name, "character")
  assert_is_wholenumber(threads)
  assertthat::assert_that(
    is.character(files), length(files) > 0, !is.null(names(files)), all(nzchar(names(files))),
    !anyDuplicated(names(files)),
    msg = "`files` must be a character vector named by dataset, with unique names."
  )
  missing <- files[!file.exists(files)]
  if (length(missing)) {
    rlang::abort(c("Fragment files not found:", stats::setNames(paste0(names(missing), ": ", missing), rep("x", length(missing)))))
  }
  assertthat::assert_that(
    is.null(cells) || (is.list(cells) && all(names(cells) %in% names(files))),
    msg = "`cells` must be a list named by dataset, with names from `files`."
  )

  # Each file is decompressed and written by its own worker (see .map_datasets()); datasets are then
  # added in file order.
  dirs <- .map_datasets(names(files), threads, function(ds) {
    frags <- open_fragments_10x(files[[ds]])
    if (!is.null(cells[[ds]])) frags <- select_cells(frags, cells[[ds]])
    write_fragments_dir(frags, file.path(proj$dir, "datasets", ds, "fragments", frags_name), overwrite = TRUE)@dir
  })
  for (ds in names(files)) {
    proj <- add_fragments(proj, open_fragments_dir(dirs[[ds]]), frags_name = frags_name, dataset_name = ds)
  }
  return(proj)
}

########################################################################
# get_tutorial_data()
########################################################################

#' Download tutorial fragment files
#'
#' Downloads the fragment files used by ArchR's tutorial, skipping files already present in `dir`.
#'
#' @param tutorial (character) Tutorial dataset. Only `"hematopoiesis"` is currently available.
#' @param dir (character) Directory to download into. Default `"HemeFragments"`.
#' @param timeout (numeric) Download timeout in seconds per file. Default 300.
#' @return (character) Named vector of fragment file paths, named by sample.
#' @details
#'   Equivalent to ArchR's \code{getTutorialData("Hematopoiesis")}.
#' @seealso \code{add_fragments()}
#' @export
get_tutorial_data <- function(tutorial = "hematopoiesis", dir = "HemeFragments", timeout = 300) {
  match.arg(tolower(tutorial), "hematopoiesis")
  samples <- c("scATAC_BMMC_R1", "scATAC_CD34_BMMC_R1", "scATAC_PBMC_R1")
  files <- stats::setNames(file.path(dir, paste0(samples, ".fragments.tsv.gz")), samples)
  for (f in files) {
    BPCells:::ensure_downloaded(
      f, paste0("https://jeffgranja.s3.amazonaws.com/ArchR/TestData/HemeFragments/", basename(f)), timeout
    )
  }
  files
}

########################################################################
# get_fragments() method definition
########################################################################

#' Get a fragment object from a MarchRDataset or MarchRProject
#' @param proj (MarchRDataset; MarchRProject) The project or dataset to get the fragments from.
#' @param frags_name (character) The name of the fragments to get.
#' @return (IterableFragments) The fragments object.
#' @name get_fragments
NULL

#' @rdname get_fragments
#' @export
#' @noRd
get_fragments <- function(proj, frags_name = character(0), ...) {
  UseMethod("get_fragments")
}
#' @rdname get_fragments
#' @export
get_fragments.MarchRDataset <- function(
  proj,
  frags_name = character(0)
) {
  assert_for(frags_name, "character")
  frags_name <- select_fragment_name(proj, frags_name)
  return(proj$fragments[[frags_name]])
}
#' @rdname get_fragments
#' @param dataset_name (character) The name of the dataset to get the fragments from.
#' @export
get_fragments.MarchRProject <- function(
  proj,
  dataset_name = character(0),
  frags_name = character(0)
) {
  assert_for(proj, "MarchRProject")
  assert_for(dataset_name, "character")
  assert_for(frags_name, "character")

  dataset_name <- select_dataset_name(proj, dataset_name)
  frags_name <- select_fragment_name(proj$datasets[[dataset_name]], frags_name)
  return(proj$datasets[[dataset_name]]$fragments[[frags_name]])
}


########################################################################
# remove_fragments() method definition
########################################################################

#' Remove fragments from a MarchRDataset or MarchRProject
#' @param proj (MarchRDataset; MarchRProject) The project or dataset to remove the fragments from.
#' @param frags_name (character) The name of the fragments to remove.
#' @name remove_fragments
NULL

#' @rdname remove_fragments
#' @export
#' @noRd
remove_fragments <- function(proj, frags_name = character(0), ...) {
  UseMethod("remove_fragments")
}
#' @rdname remove_fragments
#' @export
remove_fragments.MarchRDataset <- function(
  proj,
  frags_name = character(0)
) {
  assert_for(frags_name, "character")
  frags_name <- select_fragment_name(proj, frags_name)
  proj$fragments[[frags_name]] <- NULL
  proj$qc_frags[[frags_name]] <- NULL
  if (!validate_cell_alignment(proj)) {
    proj$cells_matching <- FALSE
  }
  return(proj)
}
#' @rdname remove_fragments
#' @param dataset_name (character) The name of the dataset to remove the fragments from.
#' @export
remove_fragments.MarchRProject <- function(
  proj,
  dataset_name = character(0),
  frags_name = character(0)
) {
  assert_for(proj, "MarchRProject")
  assert_for(dataset_name, "character")
  assert_for(frags_name, "character")

  dataset_name <- select_dataset_name(proj, dataset_name)
  frags_name <- select_fragment_name(proj$datasets[[dataset_name]], frags_name)
  proj$datasets[[dataset_name]] <- remove_fragments(
    proj$datasets[[dataset_name]],
    frags_name
  )
  proj$project_attr$cells_matching[[dataset_name]] <- proj$datasets[[
    dataset_name
  ]]$cells_matching
  return(proj)
}
