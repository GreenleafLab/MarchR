create_small_matrix <- .example_matrix
create_test_dataset <- .example_dataset
create_test_project <- .example_project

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

# Tiny fragment-backed project for add_tile_matrix(): 5 cells, 6 tiles of 10 bp on chr1.
.tile_ranges <- data.frame(chr = "chr1", start = 0, end = 60, tile_width = 10)

.tile_test_project <- function(env = parent.frame()) {
  frags <- create_test_dataset(include_fragments = TRUE)$fragments$fragments
  proj <- MarchRProject(dir = withr::local_tempdir(.local_envir = env))
  add_fragments(proj, frags, frags_name = "ATAC", dataset_name = "d1")
}

.add_test_tiles <- function(x, ...) {
  add_tile_matrix(x, ranges = .tile_ranges, blacklist = FALSE, ...)
}
