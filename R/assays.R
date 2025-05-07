########################################################################
# get_assay_names() method definition
########################################################################

#' @export
get_assay_names <- function(proj, ...) {
  UseMethod("get_assay_names")
}
#' Get all assay names
get_assay_names.BPCellsDataset <- function(
    proj) {
  return(names(proj$matrices))
}

#' Get all assay names
#' @param dataset (character) Which datasets to retrieve assay names from.  If NULL return assay names within all datasets.
get_assay_names.BPCellsProject <- function(
    proj,
    datasets = NULL) {
  assert_for(datasets, c("NULL", "character"))
  assay_names <- character(0)
  if (is(datasets, NULL)) {
    datasets <- names(proj$datasets)
  }
  assay_names <- purrr::map(
    datasets,
    ~ get_assay_names(proj$datasets[[.x]])
  ) %>%
    unlist(use.names = FALSE)
  assay_names <- unique(assay_names)
  return(assay_names)
}


########################################################################
# align_assays() method definition
########################################################################

#' @export
align_assays <- function(proj, assays = NULL) {
  assert_for(assays, c("NULL", "character"))
  all_assays <- get_assay_names(proj)
  if (is(assays, NULL)) {
    assays <- get_assay_names(proj)
  } else {
    assert_that(all(assays %in% all_assays), msg = "Assay names not found in project.")
  }

  # Apply intersect to all matrices with the same assay name
  for (assay_name in assays) {
    feature_names <- list()
    for (dataset_name in names(proj$datasets)) {
      # Ignore missing matrices
      if (!(assay_name %in% names(proj$datasets[[dataset_name]]$matrices))) next
      feature_names[[dataset_name]] <- rownames(proj$datasets[[dataset_name]]$matrices[[assay_name]])
    }
    feature_names <- purrr::reduce(feature_names, intersect)
    for (dataset_name in names(proj$datasets)) {
      # Ignore missing matrices
      if (!(assay_name %in% names(proj$datasets[[dataset_name]]$matrices))) next
      proj$datasets[[dataset_name]]$matrices[[assay_name]] <- proj$datasets[[dataset_name]]$matrices[[assay_name]][feature_names, ]
    }
  }
  # Note in project object assays that have been aligned
  for (assay_name in assays) proj$project_attr$feats_matching[[assay_name]] <- TRUE

  return(proj)
}
