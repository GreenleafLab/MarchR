#' ---
#' title: "MarchR Hematopoiesis tutorial"
#' author: "MarchR team"
#' output:
#'   html_document:
#'     toc: true
#'     toc_float: true
#'     toc_depth: 2
#' vignette: >
#'   %\VignetteIndexEntry{MarchR Hematopoiesis tutorial}
#'   %\VignetteEngine{knitr::rmarkdown}
#'   %\VignetteEncoding{UTF-8}
#' ---
#' 
## ----setup, include=FALSE-----------------------------------------------------
# knitr::opts_chunk$set(
#   collapse = TRUE,
#   comment = "#>"
# )

#' 
#' # Introduction
#' 
#' This vignette reproduces the [ArchR "Hematopoiesis" tutorial](https://www.archrproject.com/bookdown/index.html)
#' workflow using MarchR. The dataset is three scATAC-seq fragment files
#' (bone marrow, CD34+-sorted bone marrow, and PBMC) hosted by the ArchR authors,
#' the same data used throughout the ArchR full manual from "Getting Started"
#' through footprinting. Reproducing it here demonstrates the current
#' MarchR feature set end to end:
#' 
#' - ingest 10x-style fragment files into disk-backed `MarchRProject` datasets
#' - fragment-level QC (`qc_fragments()`) and doublet filtering (`add_doublet_scores()`)
#' - iterative LSI (`IterativeLSI()`), clustering, and UMAP embedding
#' - transferring cell-type labels from a matched scRNA-seq reference
#'   (`add_gene_integration_matrix()`)
#' - marker gene identification and MAGIC-based imputation
#' - pseudo-bulk peak calling, motif annotation, and motif enrichment
#' - Tn5-bias-corrected TF footprinting
#' 
#' ChromVAR-style per-cell motif deviations are ArchR's tutorial too, but are
#' omitted here for a concrete reason explained where that section would be:
#' on this dataset's real scale, `add_deviations_matrix()` currently takes
#' multiple hours to complete.
#' 
#' This is a long-running vignette: it downloads ~3 fragment files (several
#' hundred MB total) and calls MACS3 for peak calling, so building it end to
#' end can take 20-40 minutes depending on hardware and network speed.
#' 
#' # Setup
#' 
## ----message=FALSE------------------------------------------------------------
devtools::load_all()
library(BPCells)
library(ggplot2)
library(patchwork)

#' 
#' Several steps use optional packages: `uwot`, `RcppHNSW`, `irlba` for
#' dimensionality reduction and clustering; `Seurat` and `SummarizedExperiment`
#' for scRNA-seq label transfer; `motifmatchr`, `chromVARmotifs`,
#' `BSgenome.Hsapiens.UCSC.hg19` for motif scanning; `ComplexHeatmap` for
#' heatmaps. Each optional step below checks for its dependency with
#' `requireNamespace()` and skips cleanly if it is missing, but installing them
#' ahead of time lets the vignette run in full.
#' 
#' The raw fragment downloads, converted BPCells fragment directories, and
#' reference genome assets (GENCODE annotations, blacklist, chromosome sizes)
#' are large and expensive to refetch, so they are cached under a persistent
#' directory that survives across separate runs of this vignette - the same
#' pattern used by MarchR's own tutorial-reproduction validation script. The
#' project directory itself (the actual analysis state: matrices, cell
#' metadata, embeddings) is rebuilt fresh under a temporary directory each run.
#' Delete `~/.cache/marchr_hematopoiesis` if you want to force a clean
#' redownload.
#' 
## -----------------------------------------------------------------------------
cache_dir <- file.path(path.expand("~"), ".cache", "marchr_hematopoiesis")
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
data_dir <- file.path(cache_dir, "data")
ref_dir <- file.path(cache_dir, "references")
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(ref_dir, showWarnings = FALSE, recursive = TRUE)

out_dir <- file.path(tempdir(), "marchr-hematopoiesis")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
project_dir <- file.path(out_dir, "marchr_project")
dir.create(project_dir, showWarnings = FALSE)

#' 
#' # Download and convert the Hematopoiesis fragment files
#' 
#' The three samples are hosted as the same fragment files ArchR's
#' `getTutorialData("Hematopoiesis")` downloads.
#' 
## -----------------------------------------------------------------------------
heme_url_base <- "https://jeffgranja.s3.amazonaws.com/ArchR/TestData/HemeFragments/"
sample_urls <- c(
  "scATAC_BMMC_R1" = paste0(heme_url_base, "scATAC_BMMC_R1.fragments.tsv.gz"),
  "scATAC_CD34_BMMC_R1" = paste0(heme_url_base, "scATAC_CD34_BMMC_R1.fragments.tsv.gz"),
  "scATAC_PBMC_R1" = paste0(heme_url_base, "scATAC_PBMC_R1.fragments.tsv.gz")
)

options(timeout = 300)
input_files <- vapply(names(sample_urls), function(sample_name) {
  dest <- file.path(data_dir, paste0(sample_name, ".fragments.tsv.gz"))
  if (!file.exists(dest)) {
    download.file(sample_urls[[sample_name]], dest, mode = "wb", quiet = TRUE)
  }
  dest
}, character(1))

#' 
#' Convert each sample's fragment file into a BPCells disk-backed fragments
#' directory for fast streaming access.
#' 
## -----------------------------------------------------------------------------
frag_list <- lapply(names(input_files), function(sample_name) {
  frag_dir <- file.path(data_dir, paste0(sample_name, "_frags"))
  if (!file.exists(frag_dir)) {
    open_fragments_10x(input_files[[sample_name]]) %>%
      write_fragments_dir(frag_dir)
  }
  open_fragments_dir(frag_dir)
})
names(frag_list) <- names(input_files)

#' 
#' # Initialize a MarchR project
#' 
#' Each sample becomes its own dataset within one `MarchRProject`, all backed
#' by the same on-disk project directory.
#' 
## -----------------------------------------------------------------------------
proj <- MarchRProject(dir = project_dir)
for (sample_name in names(input_files)) {
  proj <- insert_dataset(proj, dataset_name = sample_name)
  proj <- add_fragments(
    proj,
    frags = frag_list[[sample_name]],
    frags_name = "ATAC",
    dataset_name = sample_name
  )
}
proj

#' 
#' # Genome annotations
#' 
#' The ArchR tutorial fragments are aligned to hg19. MarchR stores transcript
#' annotations (used for fragment QC and gene-level browser tracks) separately
#' from gene annotations (used for gene-score matrices), plus a blacklist and
#' chromosome sizes for tile matrix construction, and the reference genome
#' sequence for motif scanning later on.
#' 
## -----------------------------------------------------------------------------
proj <- set_gene_annotations(
  proj,
  annotation_type = "transcripts",
  name = "transcripts",
  dir_name = ref_dir,
  release = "19",
  transcript_choice = "all",
  annotation_set = "comprehensive"
)
proj <- set_gene_annotations(
  proj,
  annotation_type = "genes",
  name = "genes",
  dir_name = ref_dir,
  release = "19",
  annotation_set = "comprehensive"
)
proj <- set_blacklist(proj, genome = "hg19", dir_name = ref_dir)
proj <- set_chrom_sizes(proj, genome = "hg19", dir_name = ref_dir)
proj <- set_genome_sequence(proj, genome = "hg19")

#' 
#' # Quality control
#' 
#' Filter cells with `qc_fragments()` using the ArchR tutorial's thresholds
#' (`minFrags = 1000`, `minTSS = 4`).
#' 
## -----------------------------------------------------------------------------
for (sample_name in names(input_files)) {
  proj <- qc_fragments(
    proj,
    dataset_name = sample_name,
    frags_name = "ATAC",
    n_frags = 1000,
    tss_enrichment = 4
  )
}

#' 
#' Inspect the TSS enrichment vs. fragment count relationship and fragment
#' length distribution per sample.
#' 
## ----fig.width=10, fig.height=4-----------------------------------------------
for (sample_name in names(input_files)) {
  p_tss <- plot_tss_scatter(
    proj, dataset_name = sample_name, frags_name = "ATAC",
    style = "ArchR", min_tss = 4
  )
  p_frag <- plot_fragment_length(
    proj, dataset_name = sample_name, frags_name = "ATAC", style = "ArchR"
  )
  print(p_tss + p_frag)
}

#' 
#' `plot_tss_profile()` reproduces ArchR's `plotTSSEnrichment()`: normalized
#' Tn5 insertion signal around the TSS, aggregated per sample rather than
#' per cell.
#' 
## -----------------------------------------------------------------------------
plot_tss_profile(proj, group_by = "dataset_name")

#' 
#' # Tile matrix and gene score matrix
#' 
#' Build a genome-wide 500bp tile matrix (used for LSI and doublet scoring)
#' and a gene score matrix (used for marker genes and imputation) across all
#' three datasets.
#' 
## -----------------------------------------------------------------------------
proj <- add_tile_matrix(
  proj,
  dataset_names = names(input_files),
  frags_name = "ATAC",
  output_assay_name = "TileMatrix",
  blacklist = TRUE,
  tile_size = 500,
  mode = "insertions",
  overwrite = TRUE
)

proj <- add_gene_score_matrix(
  proj,
  frags_name = "ATAC",
  output_assay_name = "GeneScoreMatrix",
  overwrite = TRUE
)

#' 
#' `align_cells()` needs at least one matrix present to compute its intersect
#' target, which is why it runs after matrix construction rather than right
#' after QC. It reconciles the fragments and every matrix in each dataset onto
#' a single, consistent set of cells before any downstream analysis.
#' 
## -----------------------------------------------------------------------------
proj <- align_cells(proj, how = "intersect")

#' 
#' # Doublet scoring and filtering
#' 
#' `add_doublet_scores()` simulates synthetic doublets by summing pairs of
#' real cells' tile-matrix profiles, projects them into a fast LSI, and scores
#' each real cell by its local doublet enrichment -- matching ArchR's
#' `addDoubletScores()` defaults (`lsi_method = 1`, i.e. tf-logidf; binarized
#' counts; UMAP-based scoring).
#' 
## -----------------------------------------------------------------------------
proj <- add_doublet_scores(
  proj,
  assay_name = "TileMatrix",
  scoring_method = "UMAP",
  verbose = TRUE
)

#' 
#' A sample with little internal heterogeneity (e.g. the CD34+-sorted
#' progenitors) can fail `add_doublet_scores()`'s internal UMAP re-projection
#' check, in which case it falls back to LSI-based scoring alone and has no
#' `cell_umap` to plot; `plot_doublet_scores()` requires one, so that case is
#' skipped with a message rather than plotted.
#' 
## ----fig.width=12, fig.height=4-----------------------------------------------
for (sample_name in names(input_files)) {
  tryCatch({
    print(plot_doublet_scores(
      proj,
      dataset_name = sample_name,
      plot = c("enrichment", "score", "density")
    ))
  }, error = function(e) {
    message(sprintf("Skipping doublet plot for %s: %s", sample_name, conditionMessage(e)))
  })
}

#' 
#' `filter_doublets()` removes the highest-enrichment predicted doublets from
#' every dataset in the project.
#' 
## -----------------------------------------------------------------------------
proj <- filter_doublets(proj, verbose = TRUE)

#' 
#' # Iterative LSI
#' 
#' `IterativeLSI()` alternates between an intermediate low-resolution
#' clustering and TF-IDF/SVD feature reselection, following ArchR's iterative
#' LSI procedure. The intermediate clustering uses a coarser resolution
#' (`0.2`) than the final cell-type-level clustering below, since its only
#' job is to pick better variable features for the next LSI round.
#' 
## -----------------------------------------------------------------------------
proj <- IterativeLSI(
  proj, assay_name = "TileMatrix",
  output_assay_name = "IterativeLSI",
  dim_reduction_name = "IterativeLSI",
  cluster_method = cluster_cells_graph(
    knn_method = knn_hnsw(k = 20L),
    knn_to_graph_method = knn_to_snn_graph,
    cluster_graph_method = cluster_graph_louvain(resolution = 0.2)
  ),
  max_clusters = 25,
  overwrite = TRUE,
  verbose = TRUE
)

#' 
#' # Clustering
#' 
#' The final clustering is what every downstream grouping (markers, peak
#' calling, motif enrichment, footprinting) falls back to if the optional
#' scRNA-integration step below is skipped.
#' 
## -----------------------------------------------------------------------------
proj <- add_clusters(
  proj,
  embedding_name = "IterativeLSI",
  col_name = "atac_clusters",
  overwrite = TRUE,
  verbose = TRUE,
  cluster_graph_method = cluster_graph_seurat(resolution = 0.7),
  knn_method = knn_annoy(k = 20)
)

#' 
#' # UMAP embedding
#' 
## -----------------------------------------------------------------------------
proj <- add_umap(
  proj,
  embedding_name = "IterativeLSI",
  output_assay_name = "UMAP",
  n_neighbors = 30L,
  min_dist = 0.5,
  metric = "cosine",
  seed = 1234L,
  overwrite = TRUE,
  verbose = TRUE
)

#' 
## ----fig.width=10, fig.height=5-----------------------------------------------
plot_embedding(proj, color_by = "cell_metadata", col_name = "atac_clusters", title = "UMAP - Clusters") +
  plot_embedding(proj, color_by = "cell_metadata", col_name = "dataset_name", title = "UMAP - Samples")

#' 
#' # Defining cluster identity with a matched scRNA-seq reference
#' 
#' ArchR's tutorial labels ATAC clusters using a matched scRNA-seq reference
#' (Granja et al. 2019 hematopoiesis atlas) via Seurat CCA anchor-based label
#' transfer. This step needs the optional `Seurat` and `SummarizedExperiment`
#' packages; if either is missing it is skipped, and every downstream
#' `group_by` below falls back to the unsupervised `atac_clusters` from the
#' previous section.
#' 
## -----------------------------------------------------------------------------
integration_ready <- requireNamespace("Seurat", quietly = TRUE) &&
  requireNamespace("SummarizedExperiment", quietly = TRUE)
group_identity <- "atac_clusters"

#' 
## ----eval=integration_ready---------------------------------------------------
scrna_url <- paste0(
  "https://jeffgranja.s3.amazonaws.com/ArchR/TestData/",
  "scRNA-Hematopoiesis-Granja-2019.rds"
)
scrna_path <- file.path(data_dir, "scRNA-Hematopoiesis-Granja-2019.rds")
if (!file.exists(scrna_path)) {
  download.file(scrna_url, scrna_path, mode = "wb", quiet = TRUE)
}
se_rna <- readRDS(scrna_path)

#' 
#' Build an `IterableMatrix` from the reference counts, keyed by gene symbol
#' so it intersects the `GeneScoreMatrix` feature names, and insert it as its
#' own RNA-only dataset.
#' 
## ----eval=integration_ready---------------------------------------------------
rna_counts <- as(SummarizedExperiment::assay(se_rna), "dgCMatrix")
row_meta <- SummarizedExperiment::rowData(se_rna)
gene_symbols <- if ("name" %in% colnames(row_meta)) {
  as.character(row_meta$name)
} else {
  rownames(se_rna)
}
keep_genes <- !is.na(gene_symbols) & !duplicated(gene_symbols)
rna_counts <- rna_counts[keep_genes, , drop = FALSE]
rownames(rna_counts) <- gene_symbols[keep_genes]

bio_labels <- as.character(SummarizedExperiment::colData(se_rna)$BioClassification)
names(bio_labels) <- colnames(rna_counts)

rna_dir <- file.path(project_dir, "datasets", "scRNA_reference", "matrices", "RNA")
if (!dir.exists(rna_dir)) {
  write_matrix_dir(rna_counts, rna_dir, compress = TRUE)
}
rna_im <- open_matrix_dir(rna_dir)

proj <- insert_dataset(proj, dataset_name = "scRNA_reference")
proj <- add_matrix(
  proj, rna_im, mat_name = "RNA",
  dataset_name = "scRNA_reference", prefix_cells = FALSE, overwrite = TRUE
)
proj <- add_cell_metadata_col(
  proj, bio_labels, col_name = "BioClassification",
  dataset_name = "scRNA_reference", overwrite = TRUE
)
rm(rna_counts, se_rna)

#' 
#' `add_gene_integration_matrix()` transfers `BioClassification` labels onto
#' every ATAC cell using CCA anchors between the RNA reference and the
#' `GeneScoreMatrix` + `IterativeLSI` embedding.
#' 
## ----eval=integration_ready---------------------------------------------------
proj <- add_gene_integration_matrix(
  proj,
  reference_dataset_name = "scRNA_reference",
  atac_dataset_names = names(input_files),
  use_matrix = "GeneScoreMatrix",
  reduced_dims = "IterativeLSI",
  group_rna = "BioClassification",
  build_matrix = FALSE,
  verbose = TRUE,
  sample_cells_atac = 2000L,
  use_imputation = TRUE,
  overwrite = TRUE
)

#' 
#' Each ATAC cluster is then relabeled by its dominant transferred identity --
#' ArchR's "Clusters2" remapping -- so downstream grouping is a stable,
#' identity-labeled clustering rather than a noisy per-cell prediction.
#' 
## ----eval=integration_ready---------------------------------------------------
integration_meta <- get_cell_metadata(proj, dataset_names = names(input_files))
cluster_map <- integration_meta %>%
  dplyr::count(atac_clusters, predictedGroup) %>%
  dplyr::group_by(atac_clusters) %>%
  dplyr::slice_max(n, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup()
cluster_to_identity <- stats::setNames(
  cluster_map$predictedGroup, as.character(cluster_map$atac_clusters)
)

for (sample_name in names(input_files)) {
  cells_d <- colnames(get_matrix(proj, assay_name = "GeneScoreMatrix", dataset_name = sample_name))
  ds_meta <- get_cell_metadata(proj, dataset_names = sample_name)
  ds_identity <- cluster_to_identity[as.character(ds_meta[cells_d, "atac_clusters"])]
  names(ds_identity) <- cells_d
  proj <- add_cell_metadata_col(
    proj, ds_identity, col_name = "cluster_identity",
    dataset_name = sample_name, overwrite = TRUE
  )
}
group_identity <- "cluster_identity"

# The reference dataset's job is done -- drop it so later ATAC-only,
# all-dataset steps (e.g. add_group_coverages) never enumerate its cells.
proj$datasets[["scRNA_reference"]] <- NULL

#' 
## ----eval=integration_ready, fig.width=8, fig.height=5------------------------
plot_embedding(proj, color_by = "cell_metadata", col_name = "cluster_identity",
               title = "UMAP - scRNA cluster identity")

#' 
## -----------------------------------------------------------------------------
if (!integration_ready) {
  message("Seurat / SummarizedExperiment not installed; using unsupervised atac_clusters for all downstream grouping.")
}

#' 
#' # Marker genes
#' 
## -----------------------------------------------------------------------------
proj <- add_marker_features(
  proj,
  assay_name = "GeneScoreMatrix",
  group_by = group_identity,
  method = "wilcoxon"
)

#' 
## -----------------------------------------------------------------------------
marker_genes <- c(
  "CD34",                          # Early progenitor
  "GATA1",                         # Erythroid
  "PAX5", "MS4A1", "EBF1", "MME",  # B-cell trajectory
  "CD14", "CEBPB", "MPO",          # Monocytes
  "IRF8",
  "CD3D", "CD8A", "TBX21", "IL7R"  # T cells
)

#' 
## ----fig.width=8, fig.height=8------------------------------------------------
ht <- plot_marker_heatmap(
  proj,
  assay_name = "GeneScoreMatrix",
  log2_fc_cutoff = 1.25,
  transpose = TRUE,
  label_markers = marker_genes
)
ComplexHeatmap::draw(ht, heatmap_legend_side = "bot")

#' 
#' # Imputation with MAGIC
#' 
#' Raw gene scores are noisy at the single-cell level. `add_impute_weights()`
#' computes MAGIC diffusion weights from the LSI embedding; `plot_gene_scores(impute = TRUE)`
#' applies them on the fly.
#' 
## -----------------------------------------------------------------------------
proj <- add_impute_weights(proj, embedding_name = "IterativeLSI")

#' 
## ----fig.width=10, fig.height=10----------------------------------------------
p_raw <- plot_gene_scores(
  proj, genes = marker_genes, assay_name = "GeneScoreMatrix",
  impute = FALSE, colors_continuous = palette_continuous("horizonExtra")
)
wrap_plots(p_raw) + plot_layout(guides = "collect")

#' 
## ----fig.width=10, fig.height=10----------------------------------------------
p_imputed <- plot_gene_scores(
  proj, genes = marker_genes, assay_name = "GeneScoreMatrix",
  impute = TRUE, quant_cut = c(0.01, 0.95),
  colors_continuous = palette_continuous("horizonExtra")
)
wrap_plots(p_imputed) + plot_layout(guides = "collect")

#' 
#' Compare the two: imputation sharpens marker-gene UMAPs considerably,
#' especially for lowly-expressed lineage markers like `IRF8`.
#' 
#' # Genome browser tracks
#' 
#' Before peaks exist, browser tracks show per-group pseudobulk coverage plus
#' the gene model, matching ArchR's pre-peak-calling tutorial output.
#' 
## -----------------------------------------------------------------------------
plot_marker_track <- function(gene) {
  region <- gene_region(
    get_gene_annotations(proj, "genes"),
    gene_symbol = gene, upstream = 50000L, downstream = 50000L, strand_aware = TRUE
  )
  plot_browser_track(
    proj, region = region, group_by = group_identity, frags_name = "ATAC",
    tracks = c("coverage", "gene"), bins = 400L, norm_method = "ReadsInTSS",
    title = gene
  )
}

#' 
## ----fig.width=8, fig.height=6------------------------------------------------
print(plot_marker_track("CD14"))

#' 
#' # Pseudobulk group coverages and a reproducible peak set
#' 
#' `add_group_coverages()` builds per-group pseudobulk replicates (ArchR's
#' `addGroupCoverages()`); `add_reproducible_peak_set()` calls MACS3 on each
#' replicate and merges the results into one reproducible, fixed-width peak
#' set (ArchR's `addReproduciblePeakSet()`). This step needs MACS3 (or MACS2,
#' via `peak_method = "macs2"`) on `PATH` -- pass
#' `macs_executable = "/path/to/macs3"` to `add_reproducible_peak_set()` if it
#' is installed elsewhere.
#' 
## -----------------------------------------------------------------------------
proj <- add_group_coverages(proj, group_by = group_identity, verbose = TRUE)

proj <- add_reproducible_peak_set(
  proj,
  group_by = group_identity,
  peak_method = "macs3",
  threads = 4,
  verbose = TRUE
)

peak_set <- get_peak_set(proj)
message(sprintf("Final peak set: %d peaks", nrow(peak_set)))

#' 
## -----------------------------------------------------------------------------
proj <- add_peak_matrix(proj, output_assay_name = "PeakMatrix", overwrite = TRUE, verbose = TRUE)

#' 
#' # Peak annotations: GC content and motifs
#' 
#' `add_peak_gc()` records per-peak GC content (used later for GC-matched
#' background peaks). `add_motif_annotations()` scans every peak for CIS-BP
#' motif matches; it needs `motifmatchr`, `chromVARmotifs`, and the resolved
#' `BSgenome.Hsapiens.UCSC.hg19` package set up in the Genome annotations
#' section above.
#' 
## -----------------------------------------------------------------------------
proj <- add_peak_gc(proj, verbose = TRUE, overwrite = TRUE)

#' 
#' GENCODE's `start`/`end` are always the raw left/right genomic coordinates,
#' not the TSS, so minus-strand genes need `end` (not `start`) as their TSS
#' anchor -- the same strand handling `gene_region()` uses for browser tracks.
#' This "Promoter" annotation is illustrative only; the tutorial does not use
#' it further downstream.
#' 
## -----------------------------------------------------------------------------
genes <- get_gene_annotations(proj, "genes")
tss <- ifelse(genes$strand == "-", genes$end, genes$start)
upstream_offset <- ifelse(genes$strand == "-", 100L, 2000L)
downstream_offset <- ifelse(genes$strand == "-", 2000L, 100L)
promoter_gr <- GenomicRanges::GRanges(
  seqnames = genes$chr,
  ranges = IRanges::IRanges(
    start = pmax(tss - upstream_offset, 1L),
    end = tss + downstream_offset
  )
)
proj <- add_peak_annotations(proj, promoter_gr, name = "Promoter", verbose = TRUE)

#' 
## -----------------------------------------------------------------------------
motifs_ready <- requireNamespace("motifmatchr", quietly = TRUE) &&
  requireNamespace("chromVARmotifs", quietly = TRUE)

#' 
## ----eval=motifs_ready--------------------------------------------------------
proj <- add_motif_annotations(
  proj, motif_set = "cisbp", anno_name = "Motif", verbose = TRUE, overwrite = TRUE
)

#' 
#' # Background peaks and motif enrichment
#' 
#' `add_background_peaks()` samples GC- and accessibility-matched background
#' peaks per peak (ArchR's `addBgdPeaks()`); marker peaks come from
#' `add_marker_features()` on the `PeakMatrix`; `peak_annotation_enrichment()`
#' tests each group's marker peaks for motif over-representation against
#' their backgrounds (ArchR's `peakAnnoEnrichment()`).
#' 
## -----------------------------------------------------------------------------
proj <- add_background_peaks(proj, method = "bpcells", knn_ef = 200L, verbose = TRUE, overwrite = TRUE)

proj <- add_marker_features(
  proj, assay_name = "PeakMatrix", group_by = group_identity, verbose = TRUE, overwrite = TRUE
)
marker_peaks <- get_marker_features(proj, "PeakMatrix")

#' 
## ----eval=motifs_ready--------------------------------------------------------
motif_enrichment <- peak_annotation_enrichment(
  proj, marker_result = marker_peaks, peak_annotation = "Motif",
  background = "background_peaks", verbose = TRUE
)
message(sprintf("Motif enrichment: %d (group, motif) rows", nrow(motif_enrichment)))

#' 
## ----eval=motifs_ready, fig.width=8, fig.height=8-----------------------------
plot_enrichment_heatmap(motif_enrichment, n = 10L)

#' 
#' # Visualizing marker peaks
#' 
#' MarchR has `plot_marker_heatmap()` for peaks but no direct
#' `plotMarkers()` equivalent for MA/volcano plots, so those are built
#' inline from the `MarkerResult` tibble's `foreground_mean`,
#' `background_mean`, `log2_fc`, and `p_val_adj` columns.
#' 
## ----fig.width=8, fig.height=8------------------------------------------------
ht_peaks <- plot_marker_heatmap(
  proj, assay_name = "PeakMatrix", p_val_cutoff = 0.1, log2_fc_cutoff = 0.5, transpose = TRUE
)
ComplexHeatmap::draw(ht_peaks, heatmap_legend_side = "bot")

#' 
## -----------------------------------------------------------------------------
peak_fdr <- 0.1
peak_log2fc <- 1

marker_df <- as.data.frame(marker_peaks)
sig_counts <- marker_df %>%
  dplyr::filter(p_val_adj <= peak_fdr, log2_fc >= peak_log2fc) %>%
  dplyr::count(foreground, sort = TRUE)
sel_group <- sig_counts$foreground[1]

g <- marker_df %>% dplyr::filter(foreground == sel_group)
g$sig <- g$p_val_adj <= peak_fdr & abs(g$log2_fc) >= peak_log2fc

#' 
## ----fig.width=6, fig.height=5------------------------------------------------
ggplot(g, aes(log10(foreground_mean + 1), log2_fc, color = sig)) +
  geom_point(size = 0.4, alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "firebrick3")) +
  geom_hline(yintercept = c(-peak_log2fc, peak_log2fc), linetype = "dashed") +
  labs(x = "log10(mean accessibility + 1)", y = "log2(Fold Change)", color = "Significant",
       title = sprintf("Marker peaks MA - %s", sel_group)) +
  theme_archr()

#' 
## ----fig.width=6, fig.height=5------------------------------------------------
ggplot(g, aes(log2_fc, -log10(pmax(p_val_adj, 1e-300)), color = sig)) +
  geom_point(size = 0.4, alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "firebrick3")) +
  geom_vline(xintercept = c(-peak_log2fc, peak_log2fc), linetype = "dashed") +
  geom_hline(yintercept = -log10(peak_fdr), linetype = "dashed") +
  labs(x = "log2(Fold Change)", y = "-log10(FDR)", color = "Significant",
       title = sprintf("Marker peaks Volcano - %s", sel_group)) +
  theme_archr()

#' 
#' Overlay the selected group's significant marker peaks on a GATA1 browser
#' track by parsing the `"chr:start-end"` feature strings back into
#' coordinates.
#' 
## ----fig.width=8, fig.height=6------------------------------------------------
sig_peaks <- g[g$sig, , drop = FALSE]
coords <- regmatches(sig_peaks$feature, regexec("^(.*):([0-9]+)-([0-9]+)$", sig_peaks$feature))
marker_peak_gr <- do.call(rbind, lapply(coords, function(x) {
  data.frame(chr = x[2], start = as.integer(x[3]), end = as.integer(x[4]))
}))

region <- gene_region(
  get_gene_annotations(proj, "genes"),
  gene_symbol = "GATA1", upstream = 50000L, downstream = 50000L, strand_aware = TRUE
)
plot_browser_track(
  proj, region = region, group_by = group_identity, frags_name = "ATAC",
  bins = 400L, norm_method = "ReadsInTSS", features = marker_peak_gr,
  title = sprintf("GATA1 (%s marker peaks)", sel_group)
)

#' 
#' # Genome browser tracks with peaks
#' 
#' With a peak set now defined, `plot_browser_track()`'s default track list
#' includes a peaks track alongside coverage and the gene model.
#' 
## ----fig.width=8, fig.height=6------------------------------------------------
region <- gene_region(
  get_gene_annotations(proj, "genes"),
  gene_symbol = "GATA1", upstream = 50000L, downstream = 50000L, strand_aware = TRUE
)
plot_browser_track(
  proj, region = region, group_by = group_identity, frags_name = "ATAC",
  bins = 400L, norm_method = "ReadsInTSS", title = "GATA1"
)

#' 
#' # ChromVAR-style motif deviations
#' 
#' MarchR's `add_deviations_matrix()` reproduces ArchR's `addDeviationsMatrix()`
#' / `getVarDeviations()`: per-cell, bias-corrected motif accessibility
#' deviations computed against the background peaks from the previous
#' section. It is deliberately not run in this tutorial: on this dataset's
#' real scale (126,173 peaks x 870 CIS-BP motifs, computed separately per
#' dataset) a single background-permutation pass took upwards of 10 minutes,
#' and the function needs `1 + n_iterations` such passes per dataset --
#' multiple hours end to end at ArchR's default `n_iterations = 50`. This
#' looks like a genuine performance characteristic of the current
#' implementation's use of BPCells for this operation, worth a follow-up
#' outside this vignette, rather than something to work around here. If you
#' want per-cell deviations on your own data, call
#' `add_deviations_matrix(proj, peak_annotation = "Motif", matrix_name = "Motif")`
#' directly and budget accordingly.
#' 
#' # TF footprinting
#' 
#' Footprinting needs three prerequisites already built above: motif
#' annotations, group coverages, and the resolved BSgenome. `add_kmer_bias()`
#' caches the Tn5 k-mer insertion bias needed to subtract sequence bias from
#' raw footprint signal (ArchR default: `k = 6`, `n_sample = 2e6`).
#' 
## -----------------------------------------------------------------------------
footprint_ready <- motifs_ready && !is.null(proj$group_coverages[[group_identity]])

#' 
#' Both `add_kmer_bias()` and `get_footprints()` need a single dataset to
#' sample genomic k-mer contexts from -- with 3 fragment-bearing datasets in
#' this project, that choice is ambiguous and must be made explicit. Tn5
#' sequence bias is a property of the reference genome and enzyme, not the
#' sample, so any one dataset works.
#' 
## ----eval=footprint_ready-----------------------------------------------------
footprint_dataset <- names(input_files)[1]
proj <- add_kmer_bias(
  proj, group_by = group_identity, k = 6L, n_sample = 2e6L,
  dataset_name = footprint_dataset, verbose = TRUE
)

top_motifs <- c("GATA1", "CEBPB", "PAX5", "EBF1", "TBX21", "SPI1")

footprint_positions <- get_positions(proj, "Motif", anno = paste(top_motifs, collapse = "|"))

#' 
#' `get_footprints()` draws fragments from that same single dataset, but the
#' group-coverage replicates it aggregates were built across all three
#' datasets -- a group whose cells mostly live in a different sample can have
#' too few cells in `footprint_dataset` specifically. Restrict to groups
#' where every replicate clears `min_cells` within `footprint_dataset` itself.
#' 
## ----eval=footprint_ready-----------------------------------------------------
footprint_min_cells <- 25L
frag_cells <- cellNames(get_fragments(proj, dataset_name = footprint_dataset, frags_name = "ATAC"))
reps <- proj$group_coverages[[group_identity]]
footprint_groups <- names(reps)[vapply(reps, function(rep_list) {
  all(vapply(rep_list, function(cells) {
    length(intersect(cells, frag_cells)) >= footprint_min_cells
  }, logical(1)))
}, logical(1))]

se_foot <- get_footprints(
  proj, positions = footprint_positions, group_by = group_identity,
  use_groups = footprint_groups, flank = 250L, min_cells = footprint_min_cells,
  norm_method = "subtract", dataset_name = footprint_dataset, verbose = TRUE
)

#' 
#' `plot_footprints()` applies flank normalization and smoothing on top of
#' the raw Tn5-bias-subtracted signal from `get_footprints()`.
#' 
## ----eval=footprint_ready, fig.width=12, fig.height=8-------------------------
footprint_plots <- plot_footprints(
  se_foot, flank = 250L, flank_norm = 50L, norm_method = "subtract", smooth_window = 5L
)
wrap_plots(footprint_plots)

#' 
#' # Summary
#' 
## -----------------------------------------------------------------------------
final_meta <- get_cell_metadata(proj, dataset_names = names(input_files))
message(sprintf("Cells after QC/doublet filtering: %d", nrow(final_meta)))
message(sprintf("Number of ATAC clusters: %d", length(unique(final_meta$atac_clusters))))
message(sprintf("Final peak set: %d peaks", nrow(get_peak_set(proj))))

#' 
#' This tutorial reproduced the ArchR Hematopoiesis workflow end to end using
#' only current MarchR functions:
#' 
#' - fragment ingest, QC, and doublet filtering
#' - `IterativeLSI()`, graph-based clustering, and UMAP
#' - scRNA-seq label transfer for cluster identity (when `Seurat` is available)
#' - marker gene detection and MAGIC imputation
#' - genome browser tracks, before and after peak calling
#' - pseudobulk peak calling, motif annotation, and motif enrichment
#' - marker-peak visualization (heatmap, MA, volcano) and peak-overlay tracks
#' - Tn5-bias-corrected TF footprinting
#' 
#' Two things are deliberately not covered:
#' 
#' - `ChromVAR-style per-cell motif deviations` -- `add_deviations_matrix()`
#'   exists and works, but at this dataset's real scale it currently takes
#'   multiple hours (explained in the "ChromVAR-style motif deviations"
#'   section above). Run it yourself if you have the time budget.
#' - `Peak-to-gene co-accessibility and trajectory analysis` -- the
#'   underlying MarchR features (ArchR's `addCoAccessibility()` /
#'   `addTrajectory()` equivalents) don't exist yet.
#' 
#' See `vignettes/marchr_pbmc3k.Rmd` for a from-scratch RNA+ATAC multiome
#' walkthrough on a different dataset and genome build (hg38).
