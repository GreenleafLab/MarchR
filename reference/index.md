# Package index

## All Functions

### Package Overview

- [`MarchR-package`](https://greenleaflab.github.io/MarchR/reference/MarchR.md)
  [`MarchR`](https://greenleaflab.github.io/MarchR/reference/MarchR.md)
  : MarchR: Multi-Assay Multi-Dataset Disk-Backed Analysis.
- [`MarchRProject()`](https://greenleaflab.github.io/MarchR/reference/MarchRProject.md)
  : Create a MarchR project
- [`MarchRDataset()`](https://greenleaflab.github.io/MarchR/reference/MarchRDataset.md)
  : Create a MarchR dataset
- [`Genome()`](https://greenleaflab.github.io/MarchR/reference/Genome.md)
  : Create a MarchR genome reference

### Project & Dataset Management

- [`create_example_project()`](https://greenleaflab.github.io/MarchR/reference/create_example_project.md)
  : Create a comprehensive example MarchR project with cell and feature
  metadata
- [`get_tutorial_data()`](https://greenleaflab.github.io/MarchR/reference/get_tutorial_data.md)
  : Download tutorial fragment files
- [`insert_dataset()`](https://greenleaflab.github.io/MarchR/reference/insert_dataset.md)
  : Insert a dataset to a MarchRProject object.
- [`select_dataset()`](https://greenleaflab.github.io/MarchR/reference/select_dataset.md)
  : Select a dataset from a MarchRProject.
- [`load_project()`](https://greenleaflab.github.io/MarchR/reference/load_project.md)
  : Load a MarchRProject saved by save_project()
- [`save_project()`](https://greenleaflab.github.io/MarchR/reference/save_project.md)
  : Save a MarchRProject to a directory

### Matrix Operations

- [`add_matrix(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_matrix.md)
  [`add_matrix(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_matrix.md)
  : Add a matrix.
- [`get_matrix()`](https://greenleaflab.github.io/MarchR/reference/get_matrix.md)
  : Get a matrix object from a MarchRDataset or MarchRProject
- [`get_assay_names(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_assay_names.md)
  [`get_assay_names(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_assay_names.md)
  : Get assay names from a MarchRProject or MarchRDataset.
- [`get_feature_names(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_feature_names.md)
  [`get_feature_names(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_feature_names.md)
  : Get all feature names
- [`get_values`](https://greenleaflab.github.io/MarchR/reference/get_values.md)
  : Retrieve one assay's matrix from a project or dataset.
- [`import_feature_matrix_10x()`](https://greenleaflab.github.io/MarchR/reference/import_feature_matrix_10x.md)
  : Import a 10x multiome RNA feature matrix into an ATAC dataset

### Fragment Operations

- [`import_fragments_10x()`](https://greenleaflab.github.io/MarchR/reference/import_fragments_10x.md)
  : Import 10x fragment files as datasets
- [`add_fragments(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_fragments.md)
  [`add_fragments(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_fragments.md)
  : Add fragments to a MarchRDataset or a MarchRProject
- [`get_fragments(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_fragments.md)
  [`get_fragments(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_fragments.md)
  : Get a fragment object from a MarchRDataset or MarchRProject
- [`get_fragment_names(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_fragment_names.md)
  [`get_fragment_names(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_fragment_names.md)
  : Get all fragment names
- [`remove_fragments(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/remove_fragments.md)
  [`remove_fragments(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/remove_fragments.md)
  : Remove fragments from a MarchRDataset or MarchRProject
- [`add_tile_matrix(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_tile_matrix.md)
  [`add_tile_matrix(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_tile_matrix.md)
  : Add a tile matrix from fragment data

### Quality Control

- [`qc_matrix(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/qc_matrix.md)
  [`qc_matrix(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/qc_matrix.md)
  : Perform quality control on matrices based on read depth per cell and
  feature prevalence
- [`qc_fragments(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/qc_fragments.md)
  [`qc_fragments(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/qc_fragments.md)
  : Perform quality control on fragments based on fragment count and TSS
  enrichment
- [`get_matrix_qc(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_matrix_qc.md)
  [`get_matrix_qc(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_matrix_qc.md)
  : Get matrix qc metrics
- [`get_fragment_qc(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_fragment_qc.md)
  [`get_fragment_qc(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_fragment_qc.md)
  : Get fragment qc metrics
- [`run_matrix_qc()`](https://greenleaflab.github.io/MarchR/reference/run_matrix_qc.md)
  : Run quality control on matrices based on read depth per cell and
  feature prevalence. Returns both the filtered matrix and the qc
  metrics.
- [`run_fragment_qc()`](https://greenleaflab.github.io/MarchR/reference/run_fragment_qc.md)
  : Run pre-defined quality controls on frags that filters based on the
  number of frags and tss enrichment on each cell. Returns both the
  filtered fragments and the qc metrics.

### Normalizations

- [`normalize_log(`*`<Matrix>`*`)`](https://greenleaflab.github.io/MarchR/reference/normalize.md)
  [`normalize_log(`*`<matrix>`*`)`](https://greenleaflab.github.io/MarchR/reference/normalize.md)
  [`normalize_log(`*`<IterableMatrix>`*`)`](https://greenleaflab.github.io/MarchR/reference/normalize.md)
  [`normalize_log(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/normalize.md)
  [`normalize_log(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/normalize.md)
  [`normalize_tfidf(`*`<Matrix>`*`)`](https://greenleaflab.github.io/MarchR/reference/normalize.md)
  [`normalize_tfidf(`*`<matrix>`*`)`](https://greenleaflab.github.io/MarchR/reference/normalize.md)
  [`normalize_tfidf(`*`<IterableMatrix>`*`)`](https://greenleaflab.github.io/MarchR/reference/normalize.md)
  [`normalize_tfidf(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/normalize.md)
  [`normalize_tfidf(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/normalize.md)
  : Normalization helper functions

### Feature Selection

- [`select_features_variance(`*`<default>`*`)`](https://greenleaflab.github.io/MarchR/reference/feature_selection.md)
  [`select_features_dispersion(`*`<default>`*`)`](https://greenleaflab.github.io/MarchR/reference/feature_selection.md)
  [`select_features_mean(`*`<default>`*`)`](https://greenleaflab.github.io/MarchR/reference/feature_selection.md)
  [`select_features_binned_dispersion(`*`<default>`*`)`](https://greenleaflab.github.io/MarchR/reference/feature_selection.md)
  [`select_features_top()`](https://greenleaflab.github.io/MarchR/reference/feature_selection.md)
  : Feature selection functions

### Dimensionality Reduction

- [`DimReduction()`](https://greenleaflab.github.io/MarchR/reference/DimReduction.md)
  [`project()`](https://greenleaflab.github.io/MarchR/reference/DimReduction.md)
  : Barebones definition of a DimReduction class.
- [`project_bulk_atac()`](https://greenleaflab.github.io/MarchR/reference/project_bulk_atac.md)
  : Project bulk ATAC-seq samples into a single-cell latent space
- [`PCA(`*`<default>`*`)`](https://greenleaflab.github.io/MarchR/reference/PCA.md)
  [`PCA(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/PCA.md)
  [`project(`*`<PCA>`*`)`](https://greenleaflab.github.io/MarchR/reference/PCA.md)
  : Principal Component Analysis (PCA) with log normalization and
  variable gene selection
- [`LSI(`*`<default>`*`)`](https://greenleaflab.github.io/MarchR/reference/LSI.md)
  [`LSI(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/LSI.md)
  [`project(`*`<LSI>`*`)`](https://greenleaflab.github.io/MarchR/reference/LSI.md)
  : Perform latent semantic indexing (LSI) on a matrix.
- [`IterativeLSI(`*`<default>`*`)`](https://greenleaflab.github.io/MarchR/reference/IterativeLSI.md)
  [`project(`*`<IterativeLSI>`*`)`](https://greenleaflab.github.io/MarchR/reference/IterativeLSI.md)
  [`IterativeLSI(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/IterativeLSI.md)
  : Run Iterative LSI on a matrix.
- [`dim_reduction_names(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/marchRproject-dimreduction-methods.md)
  [`get_dim_reduction(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/marchRproject-dimreduction-methods.md)
  [`add_dim_reduction(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/marchRproject-dimreduction-methods.md)
  [`remove_dim_reduction(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/marchRproject-dimreduction-methods.md)
  [`project_dim_reduction(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/marchRproject-dimreduction-methods.md)
  : MarchRProject DimReduction methods
- [`add_combined_dims()`](https://greenleaflab.github.io/MarchR/reference/add_combined_dims.md)
  : Combine per-modality embeddings into a joint embedding

### Integration

- [`run_harmony()`](https://greenleaflab.github.io/MarchR/reference/run_harmony.md)
  : Run Harmony on dimensionality reductions
- [`add_gene_integration_matrix()`](https://greenleaflab.github.io/MarchR/reference/add_gene_integration_matrix.md)
  : Integrate scATAC gene scores with an scRNA reference

### Genome & Annotations

- [`set_gene_annotations(`*`<Genome>`*`)`](https://greenleaflab.github.io/MarchR/reference/set_gene_annotations.md)
  [`set_gene_annotations(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/set_gene_annotations.md)
  : Add gene annotations to an object
- [`set_blacklist(`*`<Genome>`*`)`](https://greenleaflab.github.io/MarchR/reference/set_blacklist.md)
  [`set_blacklist(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/set_blacklist.md)
  : Add a blacklist to an object
- [`set_chrom_sizes(`*`<Genome>`*`)`](https://greenleaflab.github.io/MarchR/reference/set_chrom_sizes.md)
  [`set_chrom_sizes(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/set_chrom_sizes.md)
  : Set chromosome sizes for a Genome or MarchRProject object
- [`get_gene_annotations(`*`<Genome>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_gene_annotations.md)
  [`get_gene_annotations(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_gene_annotations.md)
  : Get gene annotations from a Genome or MarchRProject object.
- [`get_blacklist(`*`<Genome>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_blacklist.md)
  [`get_blacklist(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_blacklist.md)
  : Get the blacklist from a Genome or MarchRProject object.
- [`get_chrom_sizes(`*`<Genome>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_chrom_sizes.md)
  [`get_chrom_sizes(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_chrom_sizes.md)
  : Get chromosome sizes from a Genome or MarchRProject object
- [`set_genome_sequence(`*`<Genome>`*`)`](https://greenleaflab.github.io/MarchR/reference/set_genome_sequence.md)
  [`set_genome_sequence(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/set_genome_sequence.md)
  : Set the BSgenome reference for a Genome or MarchRProject object

### Cell & Feature Metadata

- [`add_cell_metadata(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_cell_metadata.md)
  [`add_cell_metadata(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_cell_metadata.md)
  [`add_cell_metadata_col(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_cell_metadata.md)
  [`add_cell_metadata_col(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_cell_metadata.md)
  : Add cell metadata
- [`get_cell_metadata(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_cell_metadata.md)
  [`get_cell_metadata(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_cell_metadata.md)
  : Get cell metadata
- [`remove_cell_metadata()`](https://greenleaflab.github.io/MarchR/reference/remove_cell_metadata.md)
  : Remove cell metadata
- [`add_feature_metadata(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_feature_metadata.md)
  : Add feature metadata to a project.
- [`get_feature_metadata(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_feature_metadata.md)
  : Get feature metadata
- [`cell_names()`](https://greenleaflab.github.io/MarchR/reference/cell_names.md)
  : Get all cell names in an aligned dataset/project.

### Subsetting & Alignment

- [`subset_cells()`](https://greenleaflab.github.io/MarchR/reference/subset_cells.md)
  : Subset cells in a MarchRDataset/MarchRProject object.
- [`subset_assays(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/subset_assays.md)
  [`subset_assays(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/subset_assays.md)
  : Subset assays in a MarchRDataset/MarchRProject object.
- [`subset_project(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/subset_project.MarchRDataset.md)
  : Subset matrices in a MarchRDataset object.
- [`subset_project(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/subset_project.MarchRProject.md)
  : Subset matrices in a MarchRProject object.
- [`align_cells(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/align_cells.md)
  [`align_cells(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/align_cells.md)
  : Coerce all matrices in datasets to use the same cells
- [`align_assays()`](https://greenleaflab.github.io/MarchR/reference/align_assays.md)
  : Align assays in a MarchRProject.
- [`validate_cell_alignment(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/validate_cell_alignment.md)
  [`validate_cell_alignment(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/validate_cell_alignment.md)
  : Check matrices and fragments to see if they all have the same cells.
- [`validate_assay_alignment()`](https://greenleaflab.github.io/MarchR/reference/validate_assay_alignment.md)
  : Check whether assays in a MarchRProject have the same features

### Visualization

- [`plot_knee`](https://greenleaflab.github.io/MarchR/reference/plot_knee.md)
  : Create a knee plot for single-cell QC visualization
- [`plot_tss_scatter()`](https://greenleaflab.github.io/MarchR/reference/plot_tss_scatter.md)
  : Plot TSS enrichment vs. fragment count
- [`plot_tss_profile()`](https://greenleaflab.github.io/MarchR/reference/plot_tss_profile.md)
  : Plot TSS insertion profile
- [`plot_fragment_length()`](https://greenleaflab.github.io/MarchR/reference/plot_fragment_length.md)
  : Plot fragment size distribution

### Clustering

- [`add_clusters(`*`<default>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_clusters.md)
  [`add_clusters(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_clusters.md)
  : Perform clustering and add labels to cell metadata

### Embeddings

- [`add_umap(`*`<default>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_umap.md)
  [`add_umap(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_umap.md)
  [`add_umap(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_umap.md)
  : Add UMAP embedding to a MarchR object
- [`add_tsne(`*`<default>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_tsne.md)
  [`add_tsne(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_tsne.md)
  [`add_tsne(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_tsne.md)
  : Add t-SNE embedding to a MarchR object
- [`plot_embedding()`](https://greenleaflab.github.io/MarchR/reference/plot_embedding.md)
  : Plot embedding with ArchR-compatible aesthetics

### Gene Scores & Modules

- [`add_gene_score_matrix(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_gene_score_matrix.md)
  [`add_gene_score_matrix(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_gene_score_matrix.md)
  : Add a gene score matrix from fragment data
- [`plot_gene_scores()`](https://greenleaflab.github.io/MarchR/reference/plot_gene_scores.md)
  : Plot gene scores on a UMAP embedding
- [`add_module_score(`*`<MarchRDataset>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_module_score.md)
  [`add_module_score(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_module_score.md)
  : Add module scores to a MarchR object

### Peak Calling & Coverage

- [`add_group_coverages(`*`<default>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_group_coverages.md)
  [`add_group_coverages(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_group_coverages.md)
  : Create pseudobulk replicate groups for coverage-based analyses
- [`get_group_coverages()`](https://greenleaflab.github.io/MarchR/reference/get_group_coverages.md)
  : Retrieve stored pseudobulk replicate groups
- [`add_reproducible_peak_set(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_reproducible_peak_set.md)
  : Call peaks and build a reproducible peak set
- [`add_peak_matrix(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_peak_matrix.md)
  : Create a peaks x cells insertion count matrix
- [`add_peak_gc(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_peak_gc.md)
  : Add GC content to the peak set
- [`get_peak_set()`](https://greenleaflab.github.io/MarchR/reference/get_peak_set.md)
  : Retrieve the stored peak set

### Peak & Motif Annotations

- [`add_peak_annotations(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_peak_annotations.md)
  : Add a generic peak annotation to a MarchRProject
- [`get_peak_annotation(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_peak_annotation.md)
  : Retrieve a stored peak annotation
- [`add_motif_annotations(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_motif_annotations.md)
  : Annotate peaks with TF motif matches
- [`get_motifs(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_motifs.md)
  : Retrieve per-annotation motif profiles
- [`plot_motif_logo(`*`<matrix>`*`)`](https://greenleaflab.github.io/MarchR/reference/plot_motif_logo.md)
  [`plot_motif_logo(`*`<PWMatrix>`*`)`](https://greenleaflab.github.io/MarchR/reference/plot_motif_logo.md)
  [`plot_motif_logo(`*`<PFMatrix>`*`)`](https://greenleaflab.github.io/MarchR/reference/plot_motif_logo.md)
  [`plot_motif_logo(`*`<ICMatrix>`*`)`](https://greenleaflab.github.io/MarchR/reference/plot_motif_logo.md)
  [`plot_motif_logo(`*`<list>`*`)`](https://greenleaflab.github.io/MarchR/reference/plot_motif_logo.md)
  [`plot_motif_logo(`*`<PWMatrixList>`*`)`](https://greenleaflab.github.io/MarchR/reference/plot_motif_logo.md)
  [`plot_motif_logo(`*`<PFMatrixList>`*`)`](https://greenleaflab.github.io/MarchR/reference/plot_motif_logo.md)
  [`plot_motif_logo(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/plot_motif_logo.md)
  : Plot a motif as a sequence logo
- [`peak_annotation_enrichment(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/peak_annotation_enrichment.md)
  : Hypergeometric enrichment of marker peaks against a peak annotation
- [`custom_enrichment(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/custom_enrichment.md)
  : Hypergeometric enrichment of arbitrary foreground GRanges
- [`get_matches(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_matches.md)
  : Retrieve the peak x annotation match matrix
- [`get_positions(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_positions.md)
  : Retrieve per-annotation positions

### Motif Deviations

- [`add_deviations_matrix(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_deviations_matrix.md)
  : Compute per-cell ChromVAR-style motif deviations
- [`add_background_peaks(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_background_peaks.md)
  : Compute bias-matched background peaks
- [`get_background_peaks(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_background_peaks.md)
  : Retrieve the stored background peaks
- [`get_var_deviations(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_var_deviations.md)
  : Rank motifs by cross-cell variance of z-scores
- [`plot_var_deviations()`](https://greenleaflab.github.io/MarchR/reference/plot_var_deviations.md)
  : Variance scatter plot of motif deviations
- [`add_kmer_bias(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_kmer_bias.md)
  : Compute Tn5 k-mer bias tables per pseudobulk replicate
- [`get_kmer_bias(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_kmer_bias.md)
  : Retrieve cached k-mer bias tables

### Peak-to-Gene & Co-accessibility

- [`add_co_accessibility()`](https://greenleaflab.github.io/MarchR/reference/add_co_accessibility.md)
  : Compute peak-peak co-accessibility
- [`get_co_accessibility()`](https://greenleaflab.github.io/MarchR/reference/get_co_accessibility.md)
  : Retrieve co-accessibility links
- [`add_peak2gene_links()`](https://greenleaflab.github.io/MarchR/reference/add_peak2gene_links.md)
  : Compute peak-to-gene links
- [`get_peak2gene_links()`](https://greenleaflab.github.io/MarchR/reference/get_peak2gene_links.md)
  : Retrieve peak-to-gene links
- [`make_knn_pseudobulks()`](https://greenleaflab.github.io/MarchR/reference/make_knn_pseudobulks.md)
  : Build low-overlap KNN metacell groups from an embedding

### Pseudobulk Export

- [`pseudobulk_fragments(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/pseudobulk_fragments.md)
  : Group cells into pseudobulk fragment sets
- [`write_pseudobulk_fragments()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_fragments.md)
  : Write one fragment file per pseudobulk group
- [`write_pseudobulk_coverage()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_coverage.md)
  : Write per-group base-resolution insertion coverage
- [`write_pseudobulk_bigwig()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_bigwig.md)
  : Convert pseudobulk coverage bedGraphs to bigWig
- [`write_pseudobulk_chrom_sizes()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_chrom_sizes.md)
  : Write a chrom.sizes file for the pseudobulk export
- [`write_pseudobulk_peaks()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_peaks.md)
  : Write pseudobulk peaks in narrowPeak format
- [`write_pseudobulk_manifest()`](https://greenleaflab.github.io/MarchR/reference/write_pseudobulk_manifest.md)
  : Write the pseudobulk manifest as TSV and JSON
- [`write_sce2g_inputs()`](https://greenleaflab.github.io/MarchR/reference/write_sce2g_inputs.md)
  : Write pseudobulk inputs for the scE2G enhancer-gene pipeline

### Doublet Detection

- [`add_doublet_scores()`](https://greenleaflab.github.io/MarchR/reference/add_doublet_scores.md)
  : Add doublet scores to a MarchR object
- [`score_doublets()`](https://greenleaflab.github.io/MarchR/reference/score_doublets.md)
  : Score cells based on their proximity to simulated doublets using
  k-nearest neighbors algorithms
- [`simulate_doublets()`](https://greenleaflab.github.io/MarchR/reference/simulate_doublets.md)
  : Generate matrix of simulated doublets
- [`project_doublets()`](https://greenleaflab.github.io/MarchR/reference/project_doublets.md)
  : Compute models and embeddings of cells and simulated doublets onto a
  shared lower-dimensional space (LSI and UMAP)
- [`filter_doublets()`](https://greenleaflab.github.io/MarchR/reference/filter_doublets.md)
  : Filter doublets from MarchRProject
- [`plot_doublet_scores()`](https://greenleaflab.github.io/MarchR/reference/plot_doublet_scores.md)
  : Plot doublet scores on UMAP embedding
- [`add_doublet_umap()`](https://greenleaflab.github.io/MarchR/reference/add_doublet_umap.md)
  : Store a simulated doublet UMAP coordinates on a dataset
- [`get_doublet_umap()`](https://greenleaflab.github.io/MarchR/reference/get_doublet_umap.md)
  : Retrieve simulated doublet UMAP from a dataset
- [`remove_doublet_umap()`](https://greenleaflab.github.io/MarchR/reference/remove_doublet_umap.md)
  : Remove doublet_umap matrix from a dataset

### Marker Features

- [`get_marker_features()`](https://greenleaflab.github.io/MarchR/reference/get_marker_features.md)
  : Retrieve stored marker feature results
- [`add_marker_features(`*`<default>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_marker_features.md)
  [`add_marker_features(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/add_marker_features.md)
  : Compute and store marker features
- [`MarkerResult()`](https://greenleaflab.github.io/MarchR/reference/MarkerResult.md)
  : MarkerResult S3 class
- [`plot_marker_heatmap()`](https://greenleaflab.github.io/MarchR/reference/plot_marker_heatmap.md)
  : Marker gene heatmap
- [`plot_markers()`](https://greenleaflab.github.io/MarchR/reference/plot_markers.md)
  : Marker MA / Volcano plots

### Imputation

- [`add_impute_weights()`](https://greenleaflab.github.io/MarchR/reference/add_impute_weights.md)
  : Add MAGIC imputation weights to a MarchRProject
- [`get_impute_weights()`](https://greenleaflab.github.io/MarchR/reference/get_impute_weights.md)
  : Get imputation weights from a MarchRProject
- [`impute_matrix()`](https://greenleaflab.github.io/MarchR/reference/impute_matrix.md)
  : Impute a matrix using MAGIC weights

### Footprinting

- [`get_footprints(`*`<MarchRProject>`*`)`](https://greenleaflab.github.io/MarchR/reference/get_footprints.md)
  : Compute TF footprints around motif positions
- [`plot_footprints`](https://greenleaflab.github.io/MarchR/reference/plot_footprints.md)
  : Plot TF footprints from a get_footprints() SummarizedExperiment

### Genome Browser

- [`plot_browser_track()`](https://greenleaflab.github.io/MarchR/reference/plot_browser_track.md)
  : Plot browser tracks for a genomic region

### Enrichment Visualization

- [`plot_enrichment_heatmap()`](https://greenleaflab.github.io/MarchR/reference/plot_enrichment_heatmap.md)
  : Heatmap of group x motif enrichment

### Palettes & Themes

- [`palette_continuous()`](https://greenleaflab.github.io/MarchR/reference/palette_continuous.md)
  : ArchR-compatible continuous color palettes
- [`palette_discrete()`](https://greenleaflab.github.io/MarchR/reference/palette_discrete.md)
  : ArchR-compatible discrete color palettes
- [`theme_archr()`](https://greenleaflab.github.io/MarchR/reference/theme_archr.md)
  : ArchR-compatible ggplot2 theme

### Parallelization

- [`get_threads()`](https://greenleaflab.github.io/MarchR/reference/get_threads.md)
  : Get the default number of threads for MarchR functions
- [`set_threads()`](https://greenleaflab.github.io/MarchR/reference/set_threads.md)
  : Set the default number of threads for MarchR functions

### Trajectory Analysis

- [`add_trajectory()`](https://greenleaflab.github.io/MarchR/reference/add_trajectory.md)
  : Fit a supervised pseudotime trajectory
- [`get_trajectory()`](https://greenleaflab.github.io/MarchR/reference/get_trajectory.md)
  : Summarize feature dynamics along a trajectory
- [`plot_trajectory()`](https://greenleaflab.github.io/MarchR/reference/plot_trajectory.md)
  : Plot a trajectory on an embedding
- [`plot_trajectory_heatmap()`](https://greenleaflab.github.io/MarchR/reference/plot_trajectory_heatmap.md)
  : Heatmap of feature dynamics across a trajectory
- [`plot_trajectory_profile()`](https://greenleaflab.github.io/MarchR/reference/plot_trajectory_profile.md)
  : Plot a feature's dynamics across pseudotime

### Utilities

- [`strip_cell_prefix()`](https://greenleaflab.github.io/MarchR/reference/strip_cell_prefix.md)
  :

  Strip dataset prefix from cell names added when inserting into
  `MarchRProject`

- [`gene_region()`](https://greenleaflab.github.io/MarchR/reference/gene_region.md)
  : Get genomic region for a gene symbol
