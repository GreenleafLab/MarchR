# Plot TF footprints from a get_footprints() SummarizedExperiment

Plot TF footprints from a get_footprints() SummarizedExperiment

## Arguments

- se_foot:

  (SummarizedExperiment) From get_footprints().

- names:

  (character or NULL) Subset of motifs (assay names). Default all.

- pal:

  (named character or NULL) Color palette for groups.

- flank:

  (integer) Must match get_footprints() flank. Default 250L.

- flank_norm:

  (integer) bp at flank edge for normalization. Default 50L.

- norm_method:

  (character) "subtract" (default), "divide", or "none".

- smooth_window:

  (integer or NULL) Centered rolling-mean window (bp).

- base_size:

  (numeric) ggplot base font size. Default 6.

- ...:

  Unused.

## Value

patchwork composition (single motif) or named list of compositions.

## Details

Multi-panel TF footprint plot. Top panel shows mean +/- SD ribbons per
group from the bias-corrected footprint signal; bottom panel shows the
Tn5 k-mer bias track in the same per-group aggregation.
