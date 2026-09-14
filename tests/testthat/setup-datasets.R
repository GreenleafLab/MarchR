# Copyright 2025 MarchR contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

#' Create a test matrix with parameterization for vals, dimensions, and row/colnames.
#' @param nrow (numeric) Number of cols
#' @param ncol (numeric) Number of rows
#' @param vals (factor) "range" if wanting 1:(nrow*ncol) as vals.  "pois", if wanting poisson with mean of 1.
#' "norm" if wanting unit norm.
create_small_matrix <- function(
  nrow = 5,
  ncol = 5,
  val_method = c("range", "pois", "norm"),
  row_name_prefix = "feat",
  col_name_prefix = "cell"
) {
  val_method <- match.arg(val_method)
  if (val_method == "range") {
    vals <- 1:(nrow * ncol)
  }
  if (val_method == "pois") {
    vals <- rpois(nrow * ncol, 1)
  }
  if (val_method == "norm") {
    vals <- rnorm(nrow * ncol)
  }

  mat <- matrix(vals, nrow = nrow, ncol = ncol, dimnames = )
  rownames(mat) <- paste0(row_name_prefix, "_", 1:nrow)
  colnames(mat) <- paste0(col_name_prefix, "_", 1:ncol)
  return(mat %>% as("IterableMatrix"))
}

#' Create a test dataset with RNA and ATAC matrices
#' @param rna_features (numeric) Number of RNA features
#' @param atac_features (numeric) Number of ATAC features
#' @param cells (numeric) Number of cells
#' @param include_fragments (logical) Whether to include fragments in the dataset
#' @param cell_prefix (character) Prefix for cell names
#'
create_test_dataset <- function(
  rna_features = 5,
  atac_features = 6,
  include_fragments = FALSE,
  cells = 5,
  cell_prefix = "cell",
  rna_val_method = "range",
  atac_val_method = "range"
) {
  # Create test matrices
  mat_1 <- create_small_matrix(
    rna_features,
    cells,
    row_name_prefix = "gene",
    col_name_prefix = cell_prefix,
    val_method = rna_val_method
  )
  mat_2 <- create_small_matrix(
    atac_features,
    cells,
    row_name_prefix = "peak",
    col_name_prefix = cell_prefix,
    val_method = atac_val_method
  )

  # Create a dataset
  dataset <- MarchRDataset()
  dataset <- add_matrix(
    dataset,
    mat_1,
    mat_name = "RNA"
  )
  dataset <- add_matrix(
    dataset,
    mat_2,
    mat_name = "ATAC"
  )

  # add fragments
  if (include_fragments) {
    cell_acc <- list()
    for (cell_id in seq(cells)) {
      frags <- tibble::tibble(
        chr = "chr1",
        start = seq(1, 50, 4),
        end = start + 2,
        cell_id = paste0(cell_prefix, "_", cell_id)
      )
      cell_acc <- append(cell_acc, list(frags))
    }
    frags <- dplyr::bind_rows(cell_acc) %>% as("IterableFragments")
    dataset <- add_fragments(dataset, frags, "fragments")
    # Fragment construction sorts cell IDs lexically (e.g. cell_10 < cell_2).
    dataset <- align_cells(dataset)
  }
  return(dataset)
}

#' Create a test project with assays RNA and ATAC.
#' @param rna_features (numeric) Number of RNA features
#' @param atac_features (numeric) Number of ATAC features
#' @param cells (numeric) Number of cells for each dataset.  Numeric vector of n length.
#' @details cells are named cell_<dataset_number>_<cell_number>
create_test_project <- function(
  rna_features = 5,
  atac_features = 6,
  include_fragments = FALSE,
  cells = c(5, 6, 5),
  cell_prefix = "cell",
  rna_val_method = "range",
  atac_val_method = "range"
) {
  project <- MarchRProject()

  for (i in seq_along(cells)) {
    dataset <- create_test_dataset(
      rna_features = rna_features,
      atac_features = atac_features,
      include_fragments = include_fragments,
      cells = cells[i],
      cell_prefix = paste0("cell", "_", i),
      rna_val_method = rna_val_method,
      atac_val_method = atac_val_method
    )
    project <- insert_dataset(
      project,
      dataset,
      dataset_name = paste0("dataset_", i)
    )
  }
  return(project)
}

test_dataset <- create_test_dataset()
test_dataset_with_frags <- create_test_dataset(include_fragments = TRUE)
test_project <- create_test_project()

#' Test fixture: project with a small synthetic peak_set on chr1+chr2.
#' Coordinates are valid hg38 positions (~1 Mb in) so add_peak_gc() against
#' BSgenome.Hsapiens.UCSC.hg38 returns meaningful GC fractions.
create_test_project_with_peaks <- function(...) {
  proj <- create_test_project(...)
  proj$peak_set <- tibble::tibble(
    chr   = c(rep("chr1", 5), rep("chr2", 5)),
    start = as.integer(c(seq(1000000L, 1004000L, by = 1000L),
                         seq(2000000L, 2004000L, by = 1000L))),
    end   = as.integer(c(seq(1000500L, 1004500L, by = 1000L),
                         seq(2000500L, 2004500L, by = 1000L)))
  )
  proj
}

#' Test fixture: peak_set in score order with a PeakMatrix in genomic order.
#' add_reproducible_peak_set() returns peaks ranked by groupScoreQuantile while
#' add_peak_matrix() sorts rows into the fragment file's chromosome order, so the
#' two are permutations of each other. Per-peak depth is deliberately bimodal
#' (chr1 shallow, chr2 deep) so that pairing the two by position rather than by
#' peak key changes the numbers.
create_test_project_shuffled_peaks <- function(n_cells = 6L, seed = 7L) {
  proj <- create_test_project(cells = n_cells)

  genomic <- tibble::tibble(
    chr   = c(rep("chr1", 5), rep("chr2", 5)),
    start = as.integer(c(seq(1000000L, 1004000L, by = 1000L),
                         seq(2000000L, 2004000L, by = 1000L))),
    end   = as.integer(c(seq(1000500L, 1004500L, by = 1000L),
                         seq(2000500L, 2004500L, by = 1000L)))
  )
  score_order <- c(7L, 2L, 9L, 4L, 1L, 10L, 3L, 6L, 8L, 5L)
  proj$peak_set <- genomic[score_order, ]

  counts <- withr::with_seed(seed, {
    matrix(rpois(nrow(genomic) * n_cells, lambda = rep(c(2, 40), each = 5)),
           nrow = nrow(genomic), ncol = n_cells)
  })
  rownames(counts) <- MarchR:::.peak_set_keys(genomic)
  colnames(counts) <- paste0("cell_1_", seq_len(n_cells))
  proj$datasets[["dataset_1"]]$matrices[["PeakMatrix"]] <-
    BPCells::write_matrix_memory(as(counts, "IterableMatrix"), compress = FALSE)

  proj
}

#' Test fixture: a project with a supervised trajectory structure.
#' ~120 cells across 3 ordered clusters (C1<C2<C3) plus an off-trajectory
#' cluster (C0). Reduced dims and UMAP follow a 1-D latent t; GeneScoreMatrix
#' has ramping/peaking/flat features. Returns list(proj=, latent=, clusters=).
create_test_trajectory_project <- function(seed = 1L, n_per = 30L) {
  set.seed(seed)
  clusters <- c("C1", "C2", "C3", "C0")
  centers  <- c(0.15, 0.5, 0.85, 0.5)  # C0 sits mid-space, off the path
  n_cells  <- length(clusters) * n_per

  cell_ids <- paste0("cell_1_", seq_len(n_cells))
  cl <- rep(clusters, each = n_per)
  latent <- pmin(pmax(rep(centers, each = n_per) + rnorm(n_cells, 0, 0.05), 0), 1)

  # Reduced dims: 5 dims, first two carry the latent signal, rest noise.
  n_dims <- 5L
  lsi <- rbind(
    latent * 4,
    (latent - 0.5)^2 * 4,
    matrix(rnorm(n_cells * (n_dims - 2), 0, 0.1), nrow = n_dims - 2)
  )
  rownames(lsi) <- paste0("dim_", seq_len(n_dims))
  colnames(lsi) <- cell_ids
  lsi <- lsi %>% as("IterableMatrix")

  # GeneScoreMatrix: 12 features (ramp up, ramp down, peak, flat + noise).
  n_feat <- 12L
  gsm <- rbind(
    latent * 10,                        # gene_1 ramps up
    (1 - latent) * 10,                  # gene_2 ramps down
    exp(-((latent - 0.5)^2) / 0.02) * 8,# gene_3 peaks mid
    matrix(rpois(n_cells * (n_feat - 3), 1), nrow = n_feat - 3)
  )
  gsm[gsm < 0] <- 0
  gsm <- round(gsm)
  rownames(gsm) <- paste0("gene_", seq_len(n_feat))
  colnames(gsm) <- cell_ids
  gsm <- gsm %>% as("IterableMatrix")

  dataset <- MarchRDataset()
  dataset <- add_matrix(dataset, lsi, mat_name = "IterativeLSI")
  dataset <- add_matrix(dataset, gsm, mat_name = "GeneScoreMatrix")

  proj <- MarchRProject()
  proj <- insert_dataset(proj, dataset, dataset_name = "dataset_1")

  proj <- add_cell_metadata_col(proj, setNames(cl, cell_ids), "clusters")
  proj <- add_cell_metadata_col(proj, setNames(latent * 4, cell_ids), "UMAP_1")
  proj <- add_cell_metadata_col(proj, setNames((latent - 0.5)^2 * 4, cell_ids), "UMAP_2")

  list(proj = proj, latent = setNames(latent, cell_ids), clusters = setNames(cl, cell_ids))
}

#' Test fixture: a project with an IterativeLSI embedding, a PeakMatrix on
#' chr1 (peaks within co-accessibility distance) plus two constant-count peaks
#' on chr2 (for empirical-pval trans-chromosome sampling), a peak_set, gene
#' annotations, a GeneIntegrationMatrix, and a predictedScore column. Built for
#' linkage tests.
create_test_linkage_project <- function(seed = 1L, n_cells = 120L) {
  set.seed(seed)
  cell_ids <- paste0("cell_1_", seq_len(n_cells))
  latent   <- runif(n_cells)

  n_dims <- 5L
  lsi <- rbind(latent * 4, (latent - 0.5)^2 * 4,
               matrix(rnorm(n_cells * (n_dims - 2), 0, 0.1), nrow = n_dims - 2))
  rownames(lsi) <- paste0("dim_", seq_len(n_dims)); colnames(lsi) <- cell_ids
  lsi <- lsi %>% as("IterableMatrix")

  n_peaks <- 8L
  peak_start <- as.integer(seq(1000000L, 1070000L, length.out = n_peaks))
  pk <- rbind(latent * 20, latent * 20,
              matrix(rpois(n_cells * (n_peaks - 2), 2), nrow = n_peaks - 2))
  pk <- round(pmax(pk, 0))
  peak_names <- paste0("chr1:", peak_start, "-", peak_start + 500L)

  # Peaks on a second chromosome exist only to give empirical-pval's
  # trans-chromosome null sampling something to draw from. They are never
  # candidate pairs (findOverlaps finds no gene near them because no gene lives
  # on chr2), so they cannot appear in the observed links or outrank the
  # injected chr1 signal in tests that assert on the strongest link.
  chr2_start <- c(2000000L, 2010000L)
  pk_chr2 <- matrix(5, nrow = 2, ncol = n_cells)
  chr2_names <- paste0("chr2:", chr2_start, "-", chr2_start + 500L)

  pk <- rbind(pk, pk_chr2)
  rownames(pk) <- c(peak_names, chr2_names); colnames(pk) <- cell_ids
  pk <- pk %>% as("dgCMatrix") %>% as("IterableMatrix")

  gim <- rbind(latent * 15,
               matrix(rpois(n_cells * 2, 3), nrow = 2))
  gim <- round(pmax(gim, 0))
  rownames(gim) <- paste0("gene_", 1:3); colnames(gim) <- cell_ids
  gim <- gim %>% as("dgCMatrix") %>% as("IterableMatrix")

  dataset <- MarchRDataset()
  dataset <- add_matrix(dataset, lsi, mat_name = "IterativeLSI")
  dataset <- add_matrix(dataset, pk,  mat_name = "PeakMatrix")
  dataset <- add_matrix(dataset, gim, mat_name = "GeneIntegrationMatrix")

  proj <- MarchRProject()
  proj <- insert_dataset(proj, dataset, dataset_name = "dataset_1")
  proj$peak_set <- tibble::tibble(
    chr = c(rep("chr1", n_peaks), rep("chr2", 2)),
    start = c(peak_start, chr2_start), end = c(peak_start + 500L, chr2_start + 500L),
    idx = seq_len(n_peaks + 2L)
  )
  proj$genome$annotations$genes <- data.frame(
    chr = rep("chr1", 3),
    start = c(1005000L, 1035000L, 1065000L),
    end   = c(1006000L, 1036000L, 1066000L),
    strand = c("+", "+", "-"),
    gene_name = paste0("gene_", 1:3),
    stringsAsFactors = FALSE
  )
  proj <- add_cell_metadata_col(proj, setNames(runif(n_cells, 0.5, 1), cell_ids),
                                "predictedScore")
  proj
}
