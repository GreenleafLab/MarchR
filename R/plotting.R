########################################################################
# ArchR-compatible ggplot2 theme
########################################################################

#' ArchR-compatible ggplot2 theme
#'
#' Reproduces ArchR's \code{theme_ArchR()} for consistent plot aesthetics.
#'
#' @param base_size (numeric) Base font size. Default 14.
#' @param base_line_size (numeric) Base line width. Default 0.5.
#' @param base_rect_size (numeric) Base rect border width. Default 0.5.
#' @param plot_margin_cm (numeric) Plot margin in cm. Default 1.
#' @param legend_position (character) Legend position. Default \code{"bottom"}.
#' @param legend_text_size (numeric) Legend text size. Default 8.
#' @param axis_tick_cm (numeric) Axis tick length in cm. Default 0.1.
#' @param aspect_ratio (numeric) Aspect ratio. Default NULL (unconstrained).
#' @param color (character) Text and border color. Default \code{"black"}.
#' @param text_family (character) Font family. Default \code{"sans"}.
#' @return A ggplot2 \code{theme} object.
#' @export
theme_archr <- function(
  base_size = 14,
  base_line_size = 0.5,
  base_rect_size = 0.5,
  plot_margin_cm = 1,
  legend_position = "bottom",
  legend_text_size = 8,
  axis_tick_cm = 0.1,
  aspect_ratio = NULL,
  color = "black",
  text_family = "sans"
) {
  # ArchR uses (4/3) * size * pt-to-mm conversion for border/tick widths
  pt_to_mm <- as.numeric(grid::convertX(grid::unit(1, "points"), "mm"))
  line_mm <- (4 / 3) * base_line_size * pt_to_mm
  rect_mm <- (4 / 3) * base_rect_size * pt_to_mm

  ggplot2::theme_bw(base_size = base_size, base_family = text_family) +
    ggplot2::theme(
      text = ggplot2::element_text(family = text_family),
      axis.text = ggplot2::element_text(color = color, size = base_size),
      axis.title = ggplot2::element_text(color = color, size = base_size),
      title = ggplot2::element_text(color = color, size = base_size),
      plot.margin = ggplot2::margin(plot_margin_cm, plot_margin_cm,
                                    plot_margin_cm, plot_margin_cm, "cm"),
      panel.background = ggplot2::element_rect(fill = "transparent", colour = NA),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(fill = NA, color = color, linewidth = rect_mm),
      axis.ticks.length = ggplot2::unit(axis_tick_cm, "cm"),
      axis.ticks = ggplot2::element_line(color = color, linewidth = line_mm),
      legend.key = ggplot2::element_rect(fill = "transparent", colour = NA),
      legend.text = ggplot2::element_text(color = color, size = legend_text_size),
      legend.box.background = ggplot2::element_rect(color = NA),
      legend.position = legend_position,
      aspect.ratio = aspect_ratio,
      strip.text = ggplot2::element_text(size = base_size, color = "black")
    )
}


########################################################################
# Discrete color palettes (ArchR-compatible)
########################################################################

#' ArchR-compatible discrete color palettes
#'
#' Wrapper around \code{BPCells::discrete_palette()} for naming consistency
#' with \code{palette_continuous()}.
#'
#' @param set (character) Palette name. Default \code{"stallion"}.
#' @param n (integer) Number of colors. NULL returns full palette.
#'   If \code{n} exceeds palette length, interpolates via \code{colorRampPalette}.
#' @param reverse (logical) Reverse palette order. Default FALSE.
#' @return A character vector of hex color codes.
#' @export
palette_discrete <- function(set = "stallion", n = NULL, reverse = FALSE) {
  pal <- discrete_palette(set)
  if (!is.null(n) && n > length(pal)) {
    pal <- grDevices::colorRampPalette(pal)(n)
  } else if (!is.null(n)) {
    pal <- pal[seq_len(n)]
  }
  if (reverse) pal <- rev(pal)
  pal
}


########################################################################
# Internal plotting helpers
########################################################################

# Resolve embedding coordinates from cell_metadata.
# @param cell_meta (data.frame) Combined cell metadata from get_cell_metadata().
# @param embedding_name (character) Column prefix (e.g. "UMAP", "TSNE").
#   If character(0), auto-detects from available embedding columns.
# @return N x 2 matrix with column names (e.g. "UMAP_1", "UMAP_2").
# @noRd
.fetch_embedding <- function(cell_meta, embedding_name = character(0)) {
  known_prefixes <- c("UMAP", "TSNE")

  if (length(embedding_name) == 0 || identical(embedding_name, "")) {
    # Auto-detect: find which embedding prefixes have columns
    found <- vapply(known_prefixes, function(pfx) {
      length(grep(paste0("^", pfx, "_"), colnames(cell_meta))) >= 2
    }, logical(1))
    available <- known_prefixes[found]

    if (length(available) == 0) {
      rlang::abort("No embedding columns found in cell metadata. Run add_umap() or add_tsne() first.")
    }
    if (length(available) > 1) {
      rlang::abort(sprintf(
        "Multiple embeddings found: %s. Specify embedding explicitly.",
        paste(available, collapse = ", ")
      ))
    }
    embedding_name <- available
  }

  emb_cols <- grep(paste0("^", embedding_name, "_"), colnames(cell_meta), value = TRUE)
  if (length(emb_cols) < 2) {
    rlang::abort(sprintf(
      "Embedding '%s' not found in cell metadata (need >= 2 columns matching '%s_*').",
      embedding_name, embedding_name
    ))
  }

  embedding <- as.matrix(cell_meta[, emb_cols[1:2]])
  rownames(embedding) <- NULL
  embedding
}

# Natural sort: "C1","C2","C10" not "C1","C10","C2"
# @noRd
.natural_sort <- function(x) {
  # Pad numeric chunks with leading zeros for lexicographic comparison
  nums <- regmatches(x, gregexpr("\\d+", x))
  max_width <- max(c(1L, nchar(unlist(nums))))
  padded <- gsub("(\\d+)", sprintf("%%0%dd", max_width), x)
  # Replace format placeholders with actual padded numbers
  for (i in seq_along(x)) {
    for (m in nums[[i]]) {
      padded[i] <- sub(sprintf("%%0%dd", max_width),
                       formatC(as.integer(m), width = max_width, flag = "0"),
                       padded[i], fixed = TRUE)
    }
  }
  x[order(padded)]
}

# Format embedding column name into a readable axis label.
# Inserts "Dimension" between a text prefix and trailing number when not
# already present (e.g., "UMAP1" -> "UMAP Dimension 1",
# "LSI_2" -> "LSI Dimension 2"). Leaves labels that already contain
# "Dimension" or "Dim" unchanged.
# @noRd
.format_axis_label <- function(x) {
  label <- gsub("_", " ", x)
  if (grepl("Dimension|\\bDim\\b", label, ignore.case = TRUE)) return(label)
  # "UMAP1" / "UMAP 1" / "tSNE2" -> insert "Dimension" before the number
  label <- sub("^([A-Za-z]+)\\s*(\\d+)$", "\\1 Dimension \\2", label)
  label
}

# Prepare color data: detect discrete/continuous, clip to quant_cut, and return the color
# scale's limits/breaks/labels. "quantile" rescales to [0, 1] and labels the clip ends by
# quantile; "value" keeps data units and leaves breaks and labels to ggplot.
# @noRd
.prepare_color_data <- function(values, quant_cut = c(0.01, 0.99), legend_labels = "quantile") {
  is_discrete <- is.character(values) || is.factor(values) || is.logical(values)

  if (is_discrete) {
    lvls <- .natural_sort(unique(as.character(values)))
    return(list(
      values = factor(as.character(values), levels = lvls),
      cutoffs = NULL, is_discrete = TRUE
    ))
  }

  if (!is.null(quant_cut)) {
    cutoffs <- quantile(values, quant_cut, na.rm = TRUE, names = FALSE)
    # Mostly-zero data: an upper cutoff of 0 would clip away every nonzero value
    if (cutoffs[2] == 0) {
      cutoffs[2] <- max(values, na.rm = TRUE)
      quant_cut[2] <- 1
    }
    values <- pmax(pmin(values, cutoffs[2]), cutoffs[1])
    labels <- sprintf("p%g", 100 * quant_cut)
  } else {
    cutoffs <- range(values, na.rm = TRUE)
    labels <- round(cutoffs, 2)
  }

  if (legend_labels == "value") {
    return(list(
      values = values, cutoffs = cutoffs, is_discrete = FALSE,
      limits = cutoffs, breaks = ggplot2::waiver(), labels = ggplot2::waiver()
    ))
  }
  denom <- cutoffs[2] - cutoffs[1]
  rescaled <- if (denom > 0) (values - cutoffs[1]) / denom else rep(0, length(values))
  list(
    values = rescaled, cutoffs = cutoffs, is_discrete = FALSE,
    limits = c(0, 1), breaks = c(0, 1), labels = labels
  )
}

# Build point geom: geom_point or scattermore
# @noRd
.point_geom <- function(size = 0.1, alpha = 1, rastr = FALSE, raster_px = 512) {
  if (rastr) {
    if (!requireNamespace("scattermore", quietly = TRUE)) {
      rlang::abort(paste(
        "Package 'scattermore' required for rastr = TRUE.",
        "Install with install.packages('scattermore')."
      ))
    }
    pixels <- rep_len(as.integer(raster_px), 2L)
    return(scattermore::geom_scattermore(pointsize = size, alpha = alpha, pixels = pixels))
  }
  ggplot2::geom_point(size = size, alpha = alpha)
}

# 16-angle halo text labels at cluster centers (ArchR style)
# @noRd
.halo_labels <- function(gg, df_means, label_size, fg_color = "black",
                         bg_color = "white", bg_width = 1) {
  x_range <- diff(range(gg$data$x, na.rm = TRUE))
  y_range <- diff(range(gg$data$y, na.rm = TRUE))
  xo <- bg_width * x_range / 300
  yo <- bg_width * y_range / 300

  # Build all 16 halo offsets in a single data frame for one geom_text layer
  angles <- seq(pi / 8, 2 * pi, length.out = 16)
  halo_df <- do.call(rbind, lapply(angles, function(a) {
    df_offset <- df_means
    df_offset$x <- df_means$x + cos(a) * xo
    df_offset$y <- df_means$y + sin(a) * yo
    df_offset
  }))

  gg <- gg +
    ggplot2::geom_text(
      data = halo_df,
      ggplot2::aes(x = x, y = y, label = label),
      size = label_size, color = bg_color, show.legend = FALSE
    ) +
    ggplot2::geom_text(
      data = df_means,
      ggplot2::aes(x = x, y = y, label = label),
      size = label_size, color = fg_color, fontface = "bold", show.legend = FALSE
    )
  gg
}


########################################################################
# Continuous color palettes (ArchR-compatible)
########################################################################

#' ArchR-compatible continuous color palettes
#'
#' Returns a vector of colors for continuous data, matching ArchR's
#' `paletteContinuous()` palette definitions. These can be passed to
#' `BPCells::plot_embedding()` via `colors_continuous`, or interpolated
#' for heatmaps via `grDevices::colorRampPalette()`.
#'
#' @param set (character) Palette name. One of: `"blueYellow"` (default for
#'   GeneScoreMatrix), `"solarExtra"` (default for other matrices),
#'   `"horizon"`, `"horizonExtra"`, `"sambaNight"`, `"whitePurple"`,
#'   `"whiteBlue"`, `"greenBlue"`, `"greyMagma"`, `"comet"`, `"fireworks"`,
#'   `"beach"`, `"coolwarm"`, `"purpleOrange"`.
#' @param n (integer) Number of colors to interpolate. Default is 256.
#'
#' @return A character vector of hex color codes of length `n`.
#'
#' @details
#' Palette definitions are taken from ArchR's `ColorPalettes.R`.
#' BPCells provides `discrete_palette()` with the same discrete palettes
#' as ArchR (stallion, calm, kelly, etc.), but has limited continuous
#' palettes. This function fills that gap.
#'
#' **ArchR correspondence**: `paletteContinuous(set = "solarExtra", n = 256)`
#'
#' @seealso
#' \code{\link{palette_discrete}} for discrete palettes
#' \code{\link{plot_embedding}} for using palettes in embedding plots
#'
#' @export
palette_continuous <- function(set = "solarExtra", n = 256L) {
  assert_that(is.character(set), length(set) == 1)
  assert_that(is.numeric(n), n >= 1)

  pal <- .archr_continuous_palettes[[set]]
  if (is.null(pal)) {
    rlang::abort(sprintf(
      "Unknown palette '%s'. Available: %s",
      set, paste(names(.archr_continuous_palettes), collapse = ", ")
    ))
  }

  grDevices::colorRampPalette(pal)(as.integer(n))
}


# Internal: ArchR continuous palette definitions
# Hex values from ArchR/R/ColorPalettes.R
.archr_continuous_palettes <- list(
  blueYellow = c(
    "#352A86", "#343DAE", "#0262E0", "#1389D2",
    "#2DB7A3", "#A5BE6A", "#F8BA43", "#F6DA23", "#F8FA0D"
  ),
  solarExtra = c(
    "#3361A5", "#248AF3", "#14B3FF", "#88CEEF",
    "#C1D5DC", "#EAD397", "#FDB31A", "#E42A2A", "#A31D1D"
  ),
  horizon = c(
    "#000075", "#2E00FF", "#9408F7", "#C729D6", "#FA4AB5",
    "#FF6A95", "#FF8B74", "#FFAC53", "#FFCD32", "#FFFF60"
  ),
  horizonExtra = c(
    "#000436", "#021EA9", "#1632FB", "#6E34FC", "#C732D5",
    "#FD619D", "#FF9965", "#FFD32B", "#FFFC5A"
  ),
  sambaNight = c(
    "#1873CC", "#1798E5", "#00BFFF", "#4AC596",
    "#00CC00", "#A2E700", "#FFFF00", "#FFD200", "#FFA500"
  ),
  whitePurple = c(
    "#F7FCFD", "#E0ECF4", "#BFD3E6", "#9EBCDA",
    "#8C96C6", "#8C6BB1", "#88419D", "#810F7C", "#4D004B"
  ),
  whiteBlue = c(
    "#FFF7FB", "#ECE7F2", "#D0D1E6", "#A6BDDB",
    "#74A9CF", "#3690C0", "#0570B0", "#045A8D", "#023858"
  ),
  greenBlue = c(
    "#E0F3DB", "#CCEBC5", "#A8DDB5", "#4EB3D3",
    "#2B8CBE", "#0868AC", "#084081"
  ),
  greyMagma = c(
    "grey", "#FB8861FF", "#B63679FF", "#51127CFF", "#000004FF"
  ),
  comet = c(
    "#E6E7E8", "#3A97FF", "#8816A7", "black"
  ),
  fireworks = c(
    "white", "#2488F0", "#7F3F98", "#E22929", "#FCB31A"
  ),
  beach = c(
    "#87D2DB", "#5BB1CB", "#4F66AF", "#F15F30", "#F7962E", "#FCEE2B"
  ),
  coolwarm = c(
    "#4858A7", "#788FC8", "#D6DAE1", "#F49B7C", "#B51F29"
  ),
  purpleOrange = c(
    "#581845", "#900C3F", "#C70039", "#FF5744", "#FFC30F"
  )
)


########################################################################
# plot_embedding
########################################################################

#' Plot embedding with ArchR-compatible aesthetics
#'
#' General-purpose embedding plotter (UMAP/TSNE) supporting discrete (clusters) and
#' continuous (scores) coloring.
#'
#' @param x (vector, factor, or matrix) Color source. Numeric vector for continuous,
#'   character/factor for discrete, or features-by-cells matrix (with \code{features}).
#' @param embedding (matrix) N x 2 coordinate matrix.
#' @param features (character) Row names to plot if \code{x} is a matrix.
#' @param colors_discrete (character) Discrete palette. Default \code{palette_discrete("stallion")}.
#' @param colors_continuous (character) Continuous palette.
#'   Default \code{palette_continuous("solarExtra")}.
#' @param plot_as (character) \code{"points"}, \code{"hexplot"}, or NULL for auto-detection.
#' @param hex_bins (integer) Hex bin count (hexplot only). Default 200.
#' @param hex_fun (character) Hex aggregation function (hexplot only). Default \code{"median"}.
#' @param hex_cut (numeric) Hex fill quantile thresholds (hexplot only).
#'   Default \code{c(0.02, 0.98)}.
#' @param quant_cut (numeric) Quantile thresholds for continuous color clipping.
#'   Default \code{c(0.01, 0.99)}.
#' @param size (numeric) Point size. Default 0.1.
#' @param alpha (numeric) Point alpha. Default 1.
#' @param randomize (logical) Shuffle point draw order. Default TRUE.
#' @param seed (integer) Random seed for shuffling. Default 1.
#' @param rastr (logical) Rasterize points via scattermore. Default FALSE.
#' @param raster_px (numeric) Raster resolution in pixels. Default 512.
#' @param highlight_cells (integer or character) Cell indices or names to highlight.
#'   Non-highlighted cells are rendered in grey. Default NULL (no highlighting).
#' @param sample_cells (integer) Number of cells to randomly subsample for
#'   plotting. NULL plots all cells. Default NULL.
#' @param label_means (logical) Show cluster center labels (discrete only). Default TRUE.
#' @param label_size (numeric) Label text size. Default 3.
#' @param label_as_factors (logical) Prefix labels with numbers ("1-A"). Default TRUE.
#' @param bg_color (character) Halo background color. Default \code{"white"}.
#' @param bg_width (numeric) Halo offset. Default 1.
#' @param keep_axis (logical) Show axis tick text/marks. Default FALSE.
#' @param base_size (numeric) Theme base font size. Default 10.
#' @param title (character) Plot title. NULL for auto.
#' @param xlabel (character) X-axis label. NULL for auto from column names.
#' @param ylabel (character) Y-axis label. NULL for auto from column names.
#' @param extend (numeric) Axis range extension factor. Default 0.05.
#' @param legend_position (character) Legend position. Default \code{"bottom"}.
#' @param legend_text_size (numeric) Legend text size. Default 5.
#' @param legend_title (character) Legend title. NULL for auto.
#' @param legend_labels (character) Continuous color bar labels: \code{"quantile"} marks the
#'   \code{quant_cut} ends (e.g. "p1", "p99"); \code{"value"} shows data units.
#'   Default \code{"quantile"}.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @param ... Additional arguments (unused).
#' @return A ggplot object, or named list of ggplot objects for multiple features.
#'
#' @details
#' **ArchR correspondence**: \code{plotEmbedding(ArchRProj, embedding, colorBy, name)}
#'
#' This function masks \code{BPCells::plot_embedding}. Users who need the BPCells version
#' should call it as \code{BPCells::plot_embedding()} explicitly.
#'
#' @seealso \code{\link{theme_archr}}, \code{\link{palette_continuous}},
#'   \code{\link{palette_discrete}}
#' @export
plot_embedding <- function(x, ...) {
  UseMethod("plot_embedding")
}

#' @rdname plot_embedding
#' @export
plot_embedding.default <- function(
  x,
  embedding,
  features = NULL,
  colors_discrete = palette_discrete("stallion"),
  colors_continuous = palette_continuous("solarExtra"),
  plot_as = NULL,
  hex_bins = 200L,
  hex_fun = "median",
  hex_cut = c(0.02, 0.98),
  quant_cut = c(0.01, 0.99),
  size = 0.1,
  alpha = 1,
  randomize = TRUE,
  seed = 1L,
  rastr = FALSE,
  raster_px = 512L,
  highlight_cells = NULL,
  sample_cells = NULL,
  label_means = TRUE,
  label_size = 4,
  label_as_factors = TRUE,
  bg_color = "white",
  bg_width = 1,
  keep_axis = FALSE,
  base_size = 10,
  title = NULL,
  xlabel = NULL,
  ylabel = NULL,
  extend = 0.05,
  legend_position = "bottom",
  legend_text_size = 5,
  legend_title = NULL,
  legend_labels = c("quantile", "value"),
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_that(is.matrix(embedding), ncol(embedding) == 2)
  legend_labels <- match.arg(legend_labels)
  is_mat <- is.matrix(x) || inherits(x, "IterableMatrix")
  if (is_mat) {
    assert_that(!is.null(features), msg = "features required when x is a matrix")
    missing_features <- setdiff(features, rownames(x))
    if (length(missing_features) > 0) {
      rlang::warn(sprintf("Features not found in x: %s", paste(missing_features, collapse = ", ")))
    }
    features <- intersect(features, rownames(x))
    if (length(features) == 0) rlang::abort("None of the requested features found in x.")
  }

  # Auto-derive axis labels from embedding column names
  # Insert "Dimension" between prefix and number (e.g., "UMAP1" -> "UMAP Dimension 1")
  col_nms <- colnames(embedding) %||% c("Dim_1", "Dim_2")
  if (is.null(xlabel)) xlabel <- .format_axis_label(col_nms[1])
  if (is.null(ylabel)) ylabel <- .format_axis_label(col_nms[2])

  if (verbose) {
    run <- .log_start("Embedding plots", sprintf(
      "%s on '%s', %s", if (is_mat) .log_plural(length(features), "feature") else "values",
      sub("_?[0-9]+$", "", col_nms[1]), .log_plural(nrow(embedding), "cell")
    ))
  }

  # Subsample cells for performance on large datasets
  if (!is.null(sample_cells) && sample_cells < nrow(embedding)) {
    keep <- sort(sample.int(nrow(embedding), sample_cells))
    embedding <- embedding[keep, , drop = FALSE]
    if (is_mat) {
      x <- x[, keep, drop = FALSE]
    } else {
      x <- x[keep]
    }
    # Remap highlight_cells indices after subsampling
    if (!is.null(highlight_cells) && is.numeric(highlight_cells)) {
      highlight_cells <- match(highlight_cells, keep, nomatch = 0L)
      highlight_cells <- highlight_cells[highlight_cells > 0L]
    }
  }

  # Matrix source: produce one plot per feature
  if (is_mat) {
    t0 <- steady_clock_seconds_rcpp()
    mat <- rlang::with_options(as.matrix(x[features, , drop = FALSE]), rlib_message_verbosity = "quiet")
    if (verbose) {
      .log_step(sprintf(
        "Fetched %s for %s", .log_plural(length(features), "feature"), .log_plural(ncol(mat), "cell")
      ), since = t0)
    }
    plots <- lapply(features, function(feat) {
      plot_embedding.default(
        x = mat[feat, ], embedding = embedding, features = NULL,
        colors_discrete = colors_discrete, colors_continuous = colors_continuous,
        plot_as = plot_as, hex_bins = hex_bins, hex_fun = hex_fun,
        hex_cut = hex_cut, quant_cut = quant_cut,
        size = size, alpha = alpha, randomize = randomize, seed = seed,
        rastr = rastr, raster_px = raster_px,
        highlight_cells = highlight_cells, sample_cells = NULL,
        label_means = label_means, label_size = label_size,
        label_as_factors = label_as_factors,
        bg_color = bg_color, bg_width = bg_width,
        keep_axis = keep_axis, base_size = base_size,
        title = feat, xlabel = xlabel, ylabel = ylabel,
        extend = extend, legend_position = legend_position,
        legend_text_size = legend_text_size, legend_title = legend_title,
        legend_labels = legend_labels, verbose = FALSE, ...
      )
    })
    names(plots) <- features
    if (verbose) .log_finish(run, .log_plural(length(plots), "plot"))
    if (length(plots) == 1) return(plots[[1]])
    return(plots)
  }

  # Single vector source
  color_data <- .prepare_color_data(x, quant_cut = quant_cut, legend_labels = legend_labels)
  is_discrete <- color_data$is_discrete

  # Highlight: grey out non-highlighted cells, reorder so highlighted draw on top
  if (!is.null(highlight_cells)) {
    n <- nrow(embedding)
    if (is.character(highlight_cells)) {
      highlight_cells <- match(highlight_cells, rownames(embedding), nomatch = 0L)
      highlight_cells <- highlight_cells[highlight_cells > 0L]
    }
    if (length(highlight_cells) > 0 && length(highlight_cells) < n) {
      non_hl <- setdiff(seq_len(n), highlight_cells)
      if (is_discrete) {
        vals <- as.character(color_data$values)
        vals[non_hl] <- "Non.Highlighted"
        lvls <- c(levels(color_data$values), "Non.Highlighted")
        color_data$values <- factor(vals, levels = lvls)
      } else {
        color_data$values[non_hl] <- NA
      }
    }
  }

  # Auto plot_as: points for discrete, hexplot for continuous
  if (is.null(plot_as)) plot_as <- if (is_discrete) "points" else "hexplot"
  assert_that(plot_as %in% c("points", "hexplot"))

  if (randomize) {
    set.seed(seed)
    idx <- sample.int(nrow(embedding))
  } else {
    idx <- seq_len(nrow(embedding))
  }

  # Reorder so highlighted cells draw on top
  if (!is.null(highlight_cells) && length(highlight_cells) > 0) {
    is_hl <- idx %in% highlight_cells
    idx <- c(idx[!is_hl], idx[is_hl])
  }

  df <- data.frame(
    x = embedding[idx, 1], y = embedding[idx, 2], color = color_data$values[idx]
  )

  # Axis limits with extension
  xlim <- extendrange(range(df$x, na.rm = TRUE), f = extend)
  ylim <- extendrange(range(df$y, na.rm = TRUE), f = extend)
  ratio_xy <- diff(xlim) / diff(ylim)

  if (is.null(title)) title <- ""

  # Build ggplot
  if (is_discrete) {
    pal <- colors_discrete
    lvls <- levels(df$color)
    # Exclude Non.Highlighted from palette sizing
    real_lvls <- setdiff(lvls, "Non.Highlighted")
    if (length(real_lvls) > length(pal)) {
      pal <- grDevices::colorRampPalette(pal)(length(real_lvls))
    } else {
      pal <- pal[seq_along(real_lvls)]
    }
    names(pal) <- real_lvls
    if ("Non.Highlighted" %in% lvls) pal[["Non.Highlighted"]] <- "lightgrey"

    if (is.null(legend_title)) legend_title <- ""

    # ArchR-style numbered factor labels ("1-A", "2-B")
    if (label_as_factors) {
      label_map <- paste0(seq_along(lvls), "-", lvls)
      names(label_map) <- lvls
      df$color <- factor(label_map[as.character(df$color)], levels = label_map)
      names(pal) <- label_map
      lvls <- label_map
    }

    gg <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, color = color)) +
      .point_geom(size = size, alpha = alpha, rastr = rastr,
                  raster_px = raster_px) +
      ggplot2::scale_color_manual(
        values = pal,
        guide = ggplot2::guide_legend(
          override.aes = list(size = 3, shape = 15)
        )
      ) +
      ggplot2::labs(color = legend_title)

    if (label_means) {
      df_means <- do.call(rbind, lapply(seq_along(lvls), function(i) {
        sub <- df[df$color == lvls[i], , drop = FALSE]
        data.frame(
          x = median(sub$x, na.rm = TRUE), y = median(sub$y, na.rm = TRUE),
          label = as.character(i), stringsAsFactors = FALSE
        )
      }))
      gg <- .halo_labels(gg, df_means, label_size = label_size,
                         bg_color = bg_color, bg_width = bg_width)
    }

  } else if (plot_as == "hexplot") {
    if (is.null(legend_title)) legend_title <- "value"
    hex_limits <- quantile(color_data$values, hex_cut, na.rm = TRUE, names = FALSE)

    gg <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, z = color)) +
      ggplot2::stat_summary_hex(fun = hex_fun, bins = hex_bins, color = NA) +
      ggplot2::scale_fill_gradientn(
        colors = colors_continuous, limits = hex_limits,
        oob = scales::squish, name = legend_title
      )

  } else {
    if (is.null(legend_title)) legend_title <- "value"
    gg <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, color = color)) +
      .point_geom(size = size, alpha = alpha, rastr = rastr,
                  raster_px = raster_px) +
      ggplot2::scale_color_gradientn(
        colors = colors_continuous, limits = color_data$limits,
        breaks = color_data$breaks, labels = color_data$labels,
        na.value = "lightgrey", name = legend_title
      )
  }

  gg <- gg +
    ggplot2::coord_equal(
      ratio = ratio_xy, xlim = xlim, ylim = ylim, expand = FALSE
    ) +
    ggplot2::xlab(xlabel) + ggplot2::ylab(ylabel) +
    ggplot2::ggtitle(title) +
    theme_archr(base_size = base_size, legend_position = legend_position,
                legend_text_size = legend_text_size)

  if (!keep_axis) {
    gg <- gg + ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank()
    )
  }

  if (verbose) .log_finish(run, "1 plot")
  gg
}


########################################################################
# plot_embedding.MarchRProject
########################################################################

#' @rdname plot_embedding
#' @param embedding (character) Embedding prefix (e.g. \code{"UMAP"}, \code{"tSNE"}).
#'   Default \code{"UMAP"}.
#' @param color_by (character) \code{"cell_metadata"} or matrix assay name.
#' @param col_name (character) Column or feature name(s) to color by. Default \code{"clusters"}.
#' @export
plot_embedding.MarchRProject <- function(
  x,
  embedding = "UMAP",
  color_by = "cell_metadata",
  col_name = "clusters",
  colors_discrete = palette_discrete("stallion"),
  colors_continuous = palette_continuous("solarExtra"),
  plot_as = NULL,
  hex_bins = 200L,
  hex_fun = "median",
  hex_cut = c(0.02, 0.98),
  quant_cut = c(0.01, 0.99),
  size = 0.1,
  alpha = 1,
  randomize = TRUE,
  seed = 1L,
  rastr = FALSE,
  raster_px = 512L,
  highlight_cells = NULL,
  sample_cells = NULL,
  label_means = TRUE,
  label_size = 4,
  label_as_factors = TRUE,
  bg_color = "white",
  bg_width = 1,
  keep_axis = FALSE,
  base_size = 10,
  title = NULL,
  xlabel = NULL,
  ylabel = NULL,
  extend = 0.05,
  legend_position = "bottom",
  legend_text_size = 5,
  legend_title = NULL,
  legend_labels = c("quantile", "value"),
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_that(inherits(x, "MarchRProject"))

  cell_meta <- get_cell_metadata(x)
  emb_mat <- .fetch_embedding(cell_meta, embedding)
  emb_prefix <- gsub("_\\d+$", "", colnames(emb_mat)[1])

  # Resolve color source
  if (color_by == "cell_metadata") {
    if (!col_name[1] %in% colnames(cell_meta)) {
      rlang::abort(sprintf("Column '%s' not found in cell metadata.", col_name[1]))
    }
    source_data <- cell_meta[[col_name[1]]]
    if (is.null(title)) title <- paste0(emb_prefix, " of ", col_name[1])
    n_plots <- 1L
    source_label <- sprintf("'%s'", col_name[1])
  } else {
    # Matrix assay source: retrieve concatenated features-by-cells matrix
    mat <- x[[color_by]]
    if (is.null(mat)) rlang::abort(sprintf("Assay '%s' not found.", color_by))
    available <- intersect(col_name, rownames(mat))
    missing_features <- setdiff(col_name, available)
    if (length(missing_features) > 0) {
      rlang::warn(sprintf(
        "Features not found in %s: %s", color_by, paste(missing_features, collapse = ", ")
      ))
    }
    if (length(available) == 0) rlang::abort("None of the requested features found.")
    source_data <- mat[available, , drop = FALSE]
    if (is.null(title) && length(available) == 1) {
      title <- paste0(emb_prefix, " of ", available[1])
    }
    n_plots <- length(available)
    source_label <- sprintf("%s from '%s'", .log_plural(n_plots, "feature"), color_by)
  }

  if (verbose) {
    run <- .log_start("Embedding plots", sprintf(
      "%s on '%s', %s", source_label, emb_prefix, .log_plural(nrow(emb_mat), "cell")
    ))
  }
  plots <- plot_embedding.default(
    x = source_data, embedding = emb_mat,
    features = if (color_by != "cell_metadata") available else NULL,
    colors_discrete = colors_discrete, colors_continuous = colors_continuous,
    plot_as = plot_as, hex_bins = hex_bins, hex_fun = hex_fun,
    hex_cut = hex_cut, quant_cut = quant_cut,
    size = size, alpha = alpha, randomize = randomize, seed = seed,
    rastr = rastr, raster_px = raster_px,
    highlight_cells = highlight_cells, sample_cells = sample_cells,
    label_means = label_means, label_size = label_size,
    label_as_factors = label_as_factors,
    bg_color = bg_color, bg_width = bg_width,
    keep_axis = keep_axis, base_size = base_size,
    title = title, xlabel = xlabel, ylabel = ylabel,
    extend = extend, legend_position = legend_position,
    legend_text_size = legend_text_size, legend_title = legend_title,
    legend_labels = legend_labels, verbose = verbose, ...
  )
  if (verbose) .log_finish(run, .log_plural(n_plots, "plot"))
  plots
}


########################################################################
# plot_gene_scores
########################################################################

#' Plot gene scores on a UMAP embedding
#'
#' Extracts gene scores, optionally applies MAGIC imputation and log2
#' transformation, then delegates rendering to \code{\link{plot_embedding}}.
#'
#' @param x (MarchRProject) Project with embeddings and gene scores.
#' @param genes (character) Gene names to plot.
#' @param embedding (character) Embedding prefix. Default \code{"UMAP"}.
#' @param assay_name (character) Gene score assay. Default \code{"GeneScoreMatrix"}.
#' @param impute (logical) Apply MAGIC imputation if weights available. Default TRUE.
#' @param log_transform (logical) Apply \code{log2(x + 1)}. Default TRUE.
#' @param limits Absolute value clipping: \code{c(min, max)} or \code{"range"}.
#' @param patchwork (logical) Returns multi-gene output as patchwork object if TRUE. Default FALSE.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @param ... Passed to \code{\link{plot_embedding}} (e.g. \code{plot_as},
#'   \code{colors_continuous}, \code{size}, \code{rastr}, \code{quant_cut}).
#' @return A named list of ggplot objects, keyed by gene name.
#'
#' @details
#' Default \code{colors_continuous} is \code{palette_continuous("blueYellow")}.
#' Override via \code{...}.
#'
#' **ArchR correspondence**: \code{plotEmbedding(colorBy = "GeneScoreMatrix",
#' imputeWeights = getImputeWeights(proj))}
#'
#' @seealso \code{\link{plot_embedding}}, \code{\link{add_gene_score_matrix}},
#'   \code{\link{impute_matrix}}
#' @export
plot_gene_scores <- function(x, ...) {
  UseMethod("plot_gene_scores")
}

#' @rdname plot_gene_scores
#' @export
plot_gene_scores.MarchRProject <- function(
  x,
  genes,
  embedding = "UMAP",
  assay_name = "GeneScoreMatrix",
  impute = TRUE,
  log_transform = TRUE,
  limits = NULL,
  patchwork = FALSE,
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  assert_that(inherits(x, "MarchRProject"))
  assert_that(is.character(genes), length(genes) >= 1)
  assert_that(is.logical(patchwork), length(patchwork) == 1, !is.na(patchwork))
  if (!is.null(limits) && !identical(limits, "range")) {
    assert_that(is.numeric(limits), length(limits) == 2, limits[1] < limits[2])
  }

  cell_meta <- get_cell_metadata(x)
  emb_mat <- .fetch_embedding(cell_meta, embedding)

  gene_score_mat <- x[[assay_name]]
  available_genes <- intersect(genes, rownames(gene_score_mat))
  missing_genes <- setdiff(genes, available_genes)
  if (length(missing_genes) > 0) {
    rlang::warn(sprintf("Genes not found in %s: %s", assay_name,
                        paste(missing_genes, collapse = ", ")))
  }
  if (length(available_genes) == 0) rlang::abort("None of the requested genes were found.")

  imputed <- impute && !is.null(x$impute_weights)
  genes_label <- .log_plural(length(available_genes), "gene")
  if (verbose) {
    run <- .log_start("Gene score plots", sprintf(
      "%s on '%s', %s, %s", genes_label, gsub("_\\d+$", "", colnames(emb_mat)[1]),
      .log_plural(nrow(emb_mat), "cell"), if (imputed) "imputed" else "raw scores"
    ))
  }

  t0 <- steady_clock_seconds_rcpp()
  if (imputed) {
    mat <- impute_matrix(
      gene_score_mat[available_genes, , drop = FALSE], x$impute_weights, verbose = FALSE
    )
  } else {
    if (impute) {
      rlang::warn("Impute weights not found, plotting raw scores. Run add_impute_weights() first.")
    }
    mat <- rlang::with_options(
      as.matrix(gene_score_mat[available_genes, , drop = FALSE]),
      rlib_message_verbosity = "quiet"
    )
  }
  if (verbose) {
    .log_step(sprintf(
      if (imputed) "Imputed %s over %s" else "Fetched %s for %s", genes_label,
      .log_plural(ncol(mat), "cell")
    ), since = t0)
  }

  if (log_transform) mat <- log2(mat + 1)

  if (!is.null(limits)) {
    for (i in seq_len(nrow(mat))) {
      use_lim <- if (identical(limits, "range")) range(mat[i, ], na.rm = TRUE) else limits
      mat[i, ] <- pmax(pmin(mat[i, ], use_lim[2]), use_lim[1])
    }
  }

  dot_args <- list(...)
  defaults <- list(
    colors_continuous = palette_continuous("blueYellow"),
    legend_title = if (log_transform) "log2(score + 1)" else "Score"
  )
  for (nm in names(defaults)) {
    if (is.null(dot_args[[nm]])) dot_args[[nm]] <- defaults[[nm]]
  }

  plots <- lapply(available_genes, function(gene) {
    do.call(plot_embedding.default, c(
      list(x = mat[gene, ], embedding = emb_mat, title = gene, verbose = FALSE),
      dot_args
    ))
  })
  names(plots) <- available_genes

  res <- if (length(plots) == 1) {
    plots[[1]]
  } else if (patchwork) {
    legend_labels <- match.arg(dot_args$legend_labels %||% "quantile", c("quantile", "value"))
    .combine_gene_score_plots(
      plots,
      colors_continuous = dot_args$colors_continuous,
      legend_title = dot_args$legend_title,
      shared_scale = legend_labels == "quantile"
    )
  } else {
    plots
  }
  if (verbose) .log_finish(run, .log_plural(length(plots), "plot"))
  res
}

#' Assemble per-gene score plots into one figure
#'
#' With \code{shared_scale = TRUE} every panel gets the same \code{c(0, 1)} fill scale, so
#' \code{guides = "collect"} renders a single legend; otherwise each panel keeps its own.
#'
#' @keywords internal
#' @noRd
.combine_gene_score_plots <- function(plots, colors_continuous, legend_title, shared_scale = TRUE) {
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    rlang::abort(c(
      'Package "patchwork" is required for patchwork = TRUE.',
      i = 'Install: install.packages("patchwork")',
      i = 'Or use patchwork = FALSE (default) to get a list of plots.'
    ))
  }
  if (!shared_scale) {
    return(patchwork::wrap_plots(plots) & ggplot2::theme(legend.position = "bottom"))
  }
  suppressMessages(
    patchwork::wrap_plots(plots) +
      patchwork::plot_layout(guides = "collect") &
      ggplot2::scale_fill_gradientn(
        colours = colors_continuous, limits = c(0, 1), name = legend_title
      ) &
      ggplot2::theme(legend.position = "bottom")
  )
}

########################################################################
# plot_marker_heatmap
########################################################################

#' Marker gene heatmap
#'
#' Builds a ComplexHeatmap of per-cluster mean expression for marker features.
#' Default orientation: features as rows, groups as columns (matching ArchR).
#' Set \code{transpose = TRUE} for groups as rows, features as columns.
#'
#' @param x (matrix | MarchRProject) Normalized features-by-groups matrix, or a
#'   MarchRProject with stored marker results.
#' @param results (data.frame|NULL) Marker results table for auto-selecting
#'   \code{label_markers}. Required when \code{x} is a matrix and
#'   \code{label_markers} is NULL.
#' @param transpose (logical) Swap rows/columns. Default FALSE (features = rows).
#' @param pal (character) Continuous palette name. Default "solarExtra".
#' @param scale_rows (logical) Whether rows were z-scored (affects legend title).
#'   Default TRUE.
#' @param cluster_cols (logical) Cluster the column axis. Default TRUE.
#' @param label_markers (character|NULL) Feature names to annotate. NULL = auto
#'   top 15 per group. \code{character(0)} = no labels.
#' @param p_val_cutoff (numeric) Adjusted p-value threshold for auto labels. Default 0.01.
#' @param log2_fc_cutoff (numeric) Log2 fold-change threshold for auto labels. Default 0.5.
#' @param show_dend (logical) Show dendrogram. Default TRUE.
#' @param ... Additional arguments passed to methods.
#' @return A \code{ComplexHeatmap::Heatmap} object. Call
#'   \code{ComplexHeatmap::draw()} to render.
#'
#' @details
#' \strong{ArchR correspondence}: Corresponds to ArchR's
#' \code{plotMarkerHeatmap()}. Requires \code{add_marker_features()} first.
#'
#' @seealso \code{\link{add_marker_features}}, \code{\link{get_marker_features}},
#'   \code{\link{palette_continuous}}
#' @export
plot_marker_heatmap <- function(x, ...) {
  UseMethod("plot_marker_heatmap")
}

#' @rdname plot_marker_heatmap
#' @export
plot_marker_heatmap.default <- function(
  x,
  results = NULL,
  transpose = FALSE,
  pal = "solarExtra",
  scale_rows = TRUE,
  cluster_cols = TRUE,
  label_markers = NULL,
  p_val_cutoff = 0.01,
  log2_fc_cutoff = 0.5,
  show_dend = TRUE,
  ...
) {
  if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) {
    rlang::abort(
      'Package "ComplexHeatmap" required. Install: BiocManager::install("ComplexHeatmap")'
    )
  }
  if (!requireNamespace("circlize", quietly = TRUE)) {
    rlang::abort('Package "circlize" required. Install: install.packages("circlize")')
  }

  assert_that(is.matrix(x), nrow(x) > 0, ncol(x) > 0)

  # Default: features = rows, groups = cols (ArchR default)
  plot_mat <- if (transpose) t(x) else x

  # Build color function (rescale 0-1, map to palette)
  colors <- palette_continuous(pal, n = 100)
  mat_range <- range(plot_mat)
  if (diff(mat_range) == 0) mat_range[2] <- mat_range[1] + 1
  scaled_mat <- (plot_mat - mat_range[1]) / diff(mat_range)
  breaks <- seq(0, 1, length.out = length(colors))
  col_fun <- circlize::colorRamp2(breaks, colors)

  # Auto-select top 15 per group for annotation (ArchR nLabel default)
  if (is.null(label_markers) && !is.null(results)) {
    sig <- results %>%
      dplyr::filter(p_val_adj < p_val_cutoff, log2_fc > log2_fc_cutoff) %>%
      dplyr::group_by(foreground) %>%
      dplyr::arrange(p_val_adj) %>%
      dplyr::slice_head(n = 15L) %>%
      dplyr::ungroup()
    label_markers <- unique(sig$feature)
  }

  # Features are rows when !transpose, columns when transpose
  feature_names <- if (transpose) colnames(scaled_mat) else rownames(scaled_mat)
  label_markers <- label_markers[label_markers %in% feature_names]
  label_idx <- which(feature_names %in% label_markers)

  row_anno <- NULL
  col_anno <- NULL
  if (length(label_idx) > 0) {
    if (transpose) {
      anno <- ComplexHeatmap::anno_mark(
        at = label_idx, labels = feature_names[label_idx],
        labels_gp = grid::gpar(fontsize = 8), which = "column"
      )
      col_anno <- ComplexHeatmap::HeatmapAnnotation(link = anno, which = "column")
    } else {
      anno <- ComplexHeatmap::anno_mark(
        at = label_idx, labels = feature_names[label_idx],
        labels_gp = grid::gpar(fontsize = 8), which = "row"
      )
      row_anno <- ComplexHeatmap::rowAnnotation(link = anno)
    }
  }

  n_features <- length(feature_names)
  heatmap_name <- if (scale_rows) {
    sprintf("Column Z-Scores\n%d features", n_features)
  } else {
    sprintf("Expression\n%d features", n_features)
  }

  ComplexHeatmap::Heatmap(
    matrix = as.matrix(scaled_mat),
    name = heatmap_name,
    col = col_fun,
    heatmap_legend_param = list(
      at = c(0, 1),
      labels = c(round(mat_range[1], 2), round(mat_range[2], 2)),
      color_bar = "continuous",
      legend_direction = "horizontal",
      legend_width = grid::unit(3, "cm")
    ),
    rect_gp = grid::gpar(col = NA),
    top_annotation = col_anno,
    right_annotation = row_anno,
    show_column_names = !transpose,
    show_column_dend = if (transpose) FALSE else show_dend,
    cluster_columns = cluster_cols,
    clustering_method_columns = "ward.D2",
    show_row_names = transpose,
    row_names_side = "right",
    row_names_gp = grid::gpar(fontsize = 10),
    cluster_rows = if (transpose) cluster_cols else TRUE,
    show_row_dend = if (transpose) show_dend else FALSE,
    clustering_method_rows = "ward.D2",
    use_raster = FALSE
  )
}

#' @rdname plot_marker_heatmap
#' @param assay_name (character) Assay name. Auto-selected if one exists.
#' @param features (character|NULL) Specific features. NULL = all passing cutoffs.
#' @param log2_norm (logical) Column-normalize and log2-transform. Default TRUE.
#' @param scale_to (numeric) Normalization scale factor. Default 1e4.
#' @param limits (numeric) Value clipping range. Default c(-2, 2).
#' @param return_matrix (logical) Return matrix instead of Heatmap. Default FALSE.
#' @export
plot_marker_heatmap.MarchRProject <- function(
  x,
  assay_name = character(0),
  features = NULL,
  p_val_cutoff = 0.01,
  log2_fc_cutoff = 0.5,
  log2_norm = TRUE,
  scale_to = 1e4,
  scale_rows = TRUE,
  limits = c(-2, 2),
  transpose = FALSE,
  pal = "solarExtra",
  cluster_cols = TRUE,
  label_markers = NULL,
  return_matrix = FALSE,
  show_dend = TRUE,
  ...
) {
  prep <- .prepare_marker_matrix(
    x, assay_name = assay_name, features = features,
    p_val_cutoff = p_val_cutoff, log2_fc_cutoff = log2_fc_cutoff,
    log2_norm = log2_norm, scale_to = scale_to,
    scale_rows = scale_rows, limits = limits
  )

  if (return_matrix) return(prep$matrix)

  plot_marker_heatmap.default(
    x = prep$matrix, results = prep$results,
    transpose = transpose, pal = pal, scale_rows = scale_rows,
    cluster_cols = cluster_cols, label_markers = label_markers,
    p_val_cutoff = p_val_cutoff, log2_fc_cutoff = log2_fc_cutoff,
    show_dend = show_dend, ...
  )
}


########################################################################
# plot_markers
########################################################################

#' Marker MA / Volcano plots
#'
#' Visualizes differential accessibility/expression results for a single
#' cell group as an MA plot, a Volcano plot, or a mean-difference Volcano.
#'
#' @param x (MarkerResult | MarchRProject) Marker results, or a project holding
#'   stored results.
#' @param group (character|NULL) Foreground group to plot. NULL uses the first
#'   group in the results. Default NULL.
#' @param plot_as (character) One of \code{"volcano"}, \code{"ma"},
#'   \code{"volcano_diff"}. Default \code{"volcano"}.
#' @param fdr_cutoff (numeric) Adjusted p-value threshold for significance.
#'   Default 0.01.
#' @param log2_fc_cutoff (numeric) Absolute log2 fold-change threshold for
#'   significance. Default 0.5.
#' @param size (numeric) Point size. Default 1.
#' @param ... Additional arguments passed to methods.
#' @return A \code{ggplot2} object.
#'
#' @details
#' Corresponds to ArchR's \code{plotMarkers()}.
#' The MA x-axis is \code{log2((foreground_mean + background_mean)/2 + 1)} and
#' both the MA y-axis and the Volcano x-axis are clipped to a symmetric,
#' outlier-robust range \code{+/- max(quantile(abs(log2_fc), 0.999), 4) * 1.05}.
#' Points are colored Up-Regulated / Down-Regulated / Not-Differential.
#'
#' @seealso \code{\link{add_marker_features}}, \code{\link{get_marker_features}},
#'   \code{\link{plot_marker_heatmap}}
#' @export
plot_markers <- function(x, ...) {
  UseMethod("plot_markers")
}

#' @rdname plot_markers
#' @export
plot_markers.MarkerResult <- function(
  x,
  group = NULL,
  plot_as = c("volcano", "ma", "volcano_diff"),
  fdr_cutoff = 0.01,
  log2_fc_cutoff = 0.5,
  size = 1,
  ...
) {
  plot_as <- match.arg(plot_as)
  results <- x$results
  if (is.null(group)) group <- sort(unique(results$foreground))[1]

  d <- .build_marker_plot_data(
    results, group = group, plot_as = plot_as,
    fdr_cutoff = fdr_cutoff, log2_fc_cutoff = log2_fc_cutoff
  )

  pal <- c("Up-Regulated" = "firebrick3",
           "Not-Differential" = "lightgrey",
           "Down-Regulated" = "dodgerblue3")

  # Plot non-differential points first so differential points sit on top
  ord <- order(factor(d$color, levels = c("Not-Differential", "Down-Regulated", "Up-Regulated")))
  df <- data.frame(x = d$x[ord], y = d$y[ord], color = d$color[ord])

  p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, color = color)) +
    ggplot2::geom_point(size = size) +
    ggplot2::scale_color_manual(values = pal, name = NULL) +
    ggplot2::labs(x = d$xlab, y = d$ylab, title = d$title) +
    theme_archr(aspect_ratio = 1)

  if (plot_as == "ma") {
    p <- p + ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
      ggplot2::coord_cartesian(ylim = d$ylim)
  } else {
    p <- p + ggplot2::geom_vline(xintercept = 0, linetype = "dashed") +
      ggplot2::coord_cartesian(xlim = d$xlim)
  }
  p
}

#' @rdname plot_markers
#' @param assay_name (character) Name of the stored marker result to plot. Uses
#'   smart selection when only one result exists. (MarchRProject method only.)
#' @export
plot_markers.MarchRProject <- function(
  x,
  assay_name = character(0),
  group = NULL,
  plot_as = c("volcano", "ma", "volcano_diff"),
  fdr_cutoff = 0.01,
  log2_fc_cutoff = 0.5,
  size = 1,
  ...
) {
  plot_as <- match.arg(plot_as)
  marker_result <- get_marker_features(x, assay_name)
  plot_markers.MarkerResult(
    marker_result, group = group, plot_as = plot_as,
    fdr_cutoff = fdr_cutoff, log2_fc_cutoff = log2_fc_cutoff, size = size
  )
}


########################################################################
# plot_enrichment_heatmap
########################################################################

#' Heatmap of group x motif enrichment
#'
#' Renders a `ComplexHeatmap::Heatmap` showing `-log10(adj p)` per
#' (group, annotation). Top `n` motifs per group by `mlog10_padj` are kept
#' (default 10). Values are clipped at `cutoff` for visual stability.
#'
#' @param enrichment (tibble) Long-format enrichment table. Must have columns
#'   `group`, `annotation`, `mlog10_padj`.
#' @param n (integer) Top motifs per group to include. Default 10.
#' @param cutoff (numeric) Maximum `mlog10_padj` for color scale. Default 20.
#' @param ... Additional arguments passed to `ComplexHeatmap::Heatmap()`.
#'
#' @return A `ComplexHeatmap::Heatmap` object.
#'
#' @details
#' ArchR correspondence: `plotEnrichHeatmap()`. Color scale uses MarchR's
#' "solarExtra" palette via `palette_continuous()`.
#'
#' @seealso \code{\link{palette_continuous}}
#' @export
plot_enrichment_heatmap <- function(enrichment, n = 10L, cutoff = 20, ...) {
  if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) {
    rlang::abort(
      'Package "ComplexHeatmap" required for plot_enrichment_heatmap(). Install: BiocManager::install("ComplexHeatmap")'
    )
  }
  if (!requireNamespace("tidyr", quietly = TRUE)) {
    rlang::abort(
      'Package "tidyr" required for plot_enrichment_heatmap(). Install: install.packages("tidyr")'
    )
  }
  assert_for(enrichment, "data.frame")
  needed <- c("group", "annotation", "mlog10_padj")
  if (!all(needed %in% colnames(enrichment))) {
    rlang::abort(sprintf(
      "enrichment must have columns: %s", paste(needed, collapse = ", ")
    ))
  }

  # Top n motifs per group by mlog10_padj, union'd across groups so every
  # group's top hits remain visible in the heatmap rows.
  top <- enrichment %>%
    dplyr::group_by(.data$group) %>%
    dplyr::slice_max(.data$mlog10_padj, n = n, with_ties = FALSE) %>%
    dplyr::ungroup()
  keep_motifs <- unique(top$annotation)

  mat <- enrichment %>%
    dplyr::filter(.data$annotation %in% keep_motifs) %>%
    dplyr::select("group", "annotation", "mlog10_padj") %>%
    tidyr::pivot_wider(names_from = "group",
                       values_from = "mlog10_padj",
                       values_fill = 0) %>%
    tibble::column_to_rownames("annotation") %>%
    as.matrix()
  # Clip extreme values so a single tiny p-value doesn't flatten the color scale.
  mat[mat > cutoff] <- cutoff

  ComplexHeatmap::Heatmap(
    mat,
    name              = "-log10(padj)",
    col               = palette_continuous("solarExtra", n = 100),
    cluster_columns   = TRUE,
    cluster_rows      = TRUE,
    show_row_names    = TRUE,
    show_column_names = TRUE,
    ...
  )
}


########################################################################
# plot_doublet_scores
########################################################################

# 2D kernel density via MASS::kde2d with nearest-grid-cell lookup
# @noRd
.kde2d_point_density <- function(x, y, n = 100L, density_max = 0.95) {
  dens <- MASS::kde2d(x, y, n = n)
  ix   <- pmin(pmax(findInterval(x, dens$x), 1L), length(dens$x) - 1L)
  iy   <- pmin(pmax(findInterval(y, dens$y), 1L), length(dens$y) - 1L)
  d    <- dens$z[cbind(ix, iy)]
  cap  <- quantile(unique(d), density_max)
  pmin(d, cap)
}

#' Plot doublet scores on UMAP embedding
#'
#' Plots doublet enrichment, score, or simulated-doublet density.
#' Must be run after \code{add_doublet_scores()} and before \code{filter_doublets()}.
#'
#' @param x (MarchRDataset or MarchRProject)
#' @param dataset_name (character) For MarchRProject only.
#' @param plot (character) One or more of \code{"enrichment"}, \code{"score"},
#'   \code{"density"}. Default plots all.
#' @param legend_labels (character) \code{"quantile"} or \code{"value"}. \code{"value"} labels the
#'   color bar in the units of the \code{filter_doublets()} cutoffs. Default \code{"quantile"}.
#' @param verbose (logical) Print progress messages. Default \code{getOption("MarchR.verbose", FALSE)}.
#' @param ... Passed to \code{\link{plot_embedding}} for enrichment/score panels.
#' @return ggplot object or patchwork composition.
#' @details
#' **ArchR correspondence**: the doublet summary plots of \code{addDoubletScores()}, which clip
#' enrichment and score at the 95th percentile and label the color bar in data units
#' (\code{legend_labels = "value"}).
#' @export
plot_doublet_scores <- function(x, ...) {
  UseMethod("plot_doublet_scores")
}

#' @export
#' @rdname plot_doublet_scores
plot_doublet_scores.MarchRDataset <- function(
  x,
  plot = c("enrichment", "score", "density"),
  legend_labels = c("quantile", "value"),
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  plot <- match.arg(plot, several.ok = TRUE)
  legend_labels <- match.arg(legend_labels)

  if (is.null(x$doublet_data) || is.null(x$doublet_data$scores)) {
    rlang::abort("Doublet data not found. Run add_doublet_scores() first.")
  }

  scores    <- x$doublet_data$scores
  cell_umap <- x$doublet_data$cell_umap
  if (is.null(cell_umap)) {
    rlang::abort("Cell UMAP not found in doublet_data. Cannot plot.")
  }
  umap_cells <- as.matrix(cell_umap[, c("UMAP1", "UMAP2")])
  rownames(umap_cells) <- NULL
  if (verbose) run <- .log_start("Doublet score plots", .log_plural(nrow(umap_cells), "cell"))

  # Default doublet plot style
  dot_args <- list(...)
  defaults <- list(
    quant_cut = c(0.00, 0.95),
    colors_continuous = palette_continuous("greyMagma"),
    plot_as = "points"
  )
  dot_args <- c(dot_args, defaults[setdiff(names(defaults), names(dot_args))])
  title_suffix <- if (legend_labels == "quantile") " (Quantile)" else ""

  panels <- list()
  if ("enrichment" %in% plot) {
    panels$enrichment <- do.call(plot_embedding.default, c(
      list(x = scores$doublet_enrichment, embedding = umap_cells,
           title = "Simulated Doublet Enrichment",
           legend_title = paste0("Enrichment", title_suffix), legend_labels = legend_labels,
           verbose = FALSE),
      dot_args
    ))
  }
  if ("score" %in% plot) {
    panels$score <- do.call(plot_embedding.default, c(
      list(x = scores$doublet_score, embedding = umap_cells,
           title = "Doublet Score [-log10(P-adj)]",
           legend_title = paste0("Score", title_suffix), legend_labels = legend_labels,
           verbose = FALSE),
      dot_args
    ))
  }
  if ("density" %in% plot) {
    sim_umap <- x$doublet_data$sim_umap
    if (is.null(sim_umap)) {
      rlang::warn("'density' panel skipped: sim_umap not found.")
    } else if (!requireNamespace("MASS", quietly = TRUE)) {
      rlang::warn("'density' panel skipped: package 'MASS' required.")
    } else {
      sim_mat <- as.matrix(sim_umap[, c("UMAP1", "UMAP2")])
      sim_density <- .kde2d_point_density(sim_mat[, 1L], sim_mat[, 2L])
      sim_df <- data.frame(
        UMAP1 = sim_mat[, 1L], UMAP2 = sim_mat[, 2L], density = sim_density
      )
      sim_df <- sim_df[order(sim_df$density), ]

      # Density panel: custom overlay (grey background + colored doublets)
      cell_df <- as.data.frame(umap_cells)
      colnames(cell_df) <- c("x", "y")
      # Match the square panel geometry of plot_embedding() so all panels align
      dens_xlim <- extendrange(range(cell_df$x, na.rm = TRUE), f = 0.05)
      dens_ylim <- extendrange(range(cell_df$y, na.rm = TRUE), f = 0.05)
      panels$density <- ggplot2::ggplot() +
        ggplot2::geom_point(
          data = cell_df, ggplot2::aes(x = x, y = y),
          colour = "grey85", size = 0.3, alpha = 0.6
        ) +
        ggplot2::geom_point(
          data = sim_df,
          ggplot2::aes(x = UMAP1, y = UMAP2, colour = density),
          size = 0.5, alpha = 0.8
        ) +
        ggplot2::scale_colour_gradientn(
          colours = palette_continuous("greyMagma"), name = "Density"
        ) +
        ggplot2::xlab(.format_axis_label(colnames(umap_cells)[1])) +
        ggplot2::ylab(.format_axis_label(colnames(umap_cells)[2])) +
        ggplot2::ggtitle("Doublet Density Overlayed") +
        ggplot2::coord_equal(
          ratio = diff(dens_xlim) / diff(dens_ylim),
          xlim = dens_xlim, ylim = dens_ylim, expand = FALSE
        ) +
        theme_archr(base_size = dot_args$base_size %||% 10,
                    legend_text_size = dot_args$legend_text_size %||% 5) +
        ggplot2::theme(
          axis.text.x = ggplot2::element_blank(),
          axis.ticks.x = ggplot2::element_blank(),
          axis.text.y = ggplot2::element_blank(),
          axis.ticks.y = ggplot2::element_blank()
        )
    }
  }

  if (verbose) .log_finish(run, .log_plural(length(panels), "plot"))
  if (length(panels) == 1) return(panels[[1]])
  if (!requireNamespace("patchwork", quietly = TRUE)) return(panels)
  patchwork::wrap_plots(panels, ncol = length(panels))
}

#' @export
#' @rdname plot_doublet_scores
plot_doublet_scores.MarchRProject <- function(
  x,
  dataset_name = character(0),
  plot = c("enrichment", "score", "density"),
  legend_labels = c("quantile", "value"),
  verbose = getOption("MarchR.verbose", FALSE),
  ...
) {
  .start_log_clock()
  assert_for(verbose, "logical")
  dataset_name <- select_dataset_name(x, dataset_name)
  if (verbose) run <- .log_start("Doublet score plots", sprintf("'%s'", dataset_name))
  p <- plot_doublet_scores(
    x$datasets[[dataset_name]],
    plot = plot, legend_labels = legend_labels, verbose = FALSE, ...
  )
  if (verbose) {
    n_plots <- if (inherits(p, "ggplot") && !inherits(p, "patchwork")) 1L else length(p)
    .log_finish(run, .log_plural(n_plots, "plot"))
  }
  p
}

########################################################################
# plot_fragment_length
########################################################################

#' Plot fragment size distribution
#'
#' Line plot of fragment lengths. Wraps \code{BPCells::plot_fragment_length()}.
#'
#' @param x (IterableFragments | MarchRDataset | MarchRProject) Fragment source.
#' @param max_length (integer) Maximum fragment length to display. Default 500.
#' @param style (character) \code{"ArchR"} for ArchR-style aesthetics or
#'   \code{"BPCells"} for BPCells defaults. Default \code{"ArchR"}.
#' @param title (character) Plot title. NULL auto-derives from dataset name.
#'   Only used when \code{style = "ArchR"}.
#' @param line_color (character) Line color when \code{style = "ArchR"}.
#'   Default \code{"#1D3557"} (dark blue).
#' @param dataset_name (character) Dataset name (MarchRProject only). Auto-selected if one.
#' @param frags_name (character) Fragment name. Auto-selected if one.
#' @param ... Additional arguments passed to \code{BPCells::plot_fragment_length()}.
#' @return A ggplot2 object.
#' @name plot_fragment_length
#' @export
plot_fragment_length <- function(
  x,
  max_length = 700L,
  style = c("ArchR", "BPCells"),
  title = NULL,
  line_color = "#1D3557",
  ...
) {
  UseMethod("plot_fragment_length")
}

#' @rdname plot_fragment_length
#' @export
plot_fragment_length.IterableFragments <- function(
  x,
  max_length = 700L,
  style = c("ArchR", "BPCells"),
  title = NULL,
  line_color = "#1D3557",
  ...
) {
  style <- match.arg(style)
  if (style == "BPCells") {
    return(BPCells::plot_fragment_length(x, max_length = max_length, ...))
  }
  if (is.null(title)) title <- ""

  frag_data <- BPCells::plot_fragment_length(
    x, max_length = max_length, return_data = TRUE, ...
  )
  total_frags <- sum(frag_data$count)
  n_frags_m <- round(total_frags / 1e6, 2)
  subtitle <- paste0(
    "nFrags = ", n_frags_m, "M\n",
    "Fragment Size Distribution"
  )

  frag_data %>%
    dplyr::filter(length <= max_length) %>%
    ggplot2::ggplot(ggplot2::aes(length, proportion)) +
    ggplot2::geom_line(color = line_color, linewidth = 1) +
    ggplot2::scale_x_continuous(expand = c(0, 0), limits = c(0, max_length)) +
    ggplot2::scale_y_continuous(labels = scales::label_percent(suffix = ""),
                                expand = ggplot2::expansion(mult = c(0, 0.1))) +
    ggplot2::labs(
      x = "Size of Fragments (bp)", y = "Fragments (%)",
      title = title, subtitle = subtitle
    ) +
    theme_archr(legend_position = "bottom", aspect_ratio = 1)
}

#' @rdname plot_fragment_length
#' @export
plot_fragment_length.MarchRDataset <- function(
  x,
  frags_name = character(0),
  max_length = 700L,
  style = c("ArchR", "BPCells"),
  title = NULL,
  line_color = "#1D3557",
  ...
) {
  assert_for(x, "MarchRDataset")
  frags_name <- select_fragment_name(x, frags_name)
  if (is.null(title)) title <- frags_name
  frags <- get_fragments(x, frags_name)
  plot_fragment_length.IterableFragments(
    frags, max_length = max_length, style = style,
    title = title, line_color = line_color, ...
  )
}

#' @rdname plot_fragment_length
#' @export
plot_fragment_length.MarchRProject <- function(
  x,
  dataset_name = character(0),
  frags_name = character(0),
  max_length = 700L,
  style = c("ArchR", "BPCells"),
  title = NULL,
  line_color = "#1D3557",
  ...
) {
  assert_for(x, "MarchRProject")
  dataset_name <- select_dataset_name(x, dataset_name)
  if (is.null(title)) title <- dataset_name
  plot_fragment_length.MarchRDataset(
    x$datasets[[dataset_name]], frags_name = frags_name,
    max_length = max_length, style = style,
    title = title, line_color = line_color, ...
  )
}

########################################################################
# plot_tss_profile
########################################################################

#' Plot TSS insertion profile
#'
#' Line plot of normalized Tn5 insertion enrichment around transcription start
#' sites, grouped by dataset or cell group. Wraps
#' \code{BPCells::footprint()} for computation and applies ArchR-style
#' aesthetics by default.
#'
#' @details
#' ArchR equivalent: \code{plotTSSEnrichment()}. Computes per-position insertion
#' counts in a flanking window around all TSS sites, normalizes by the mean
#' signal at the window edges, and optionally smooths with a centered rolling
#' mean. Groups are typically datasets but can be any cell grouping (clusters,
#' conditions, etc.).
#'
#' Absolute enrichment values will differ from ArchR due to differences in
#' how \code{BPCells::footprint()} counts insertions internally. The relative
#' signal shape and between-sample comparisons are equivalent for QC purposes.
#'
#' @param x (IterableFragments | MarchRDataset | MarchRProject) Fragment source.
#' @param genes Gene annotations with strand (data.frame or GRanges). Default
#'   extracted from project genome when NULL.
#' @param group_by (character) Column name in cell metadata for grouping cells.
#'   Default \code{"dataset_name"}. When set to \code{"dataset_name"}, groups
#'   are derived from the project structure without requiring cell metadata.
#'   Ignored for IterableFragments method. (MarchRProject only.)
#' @param cell_groups (character | factor) Direct cell-group assignment vector,
#'   overrides \code{group_by}. Length must match number of cells in x.
#' @param flank (integer) Basepairs flanking TSS center. Default 2000.
#' @param norm_width (integer) Basepairs at each flank edge used for
#'   normalization. Default 100 (matching ArchR).
#' @param smooth (integer) Rolling mean window size in bp. Default 11.
#'   Set to 0 for no smoothing.
#' @param style (character) \code{"ArchR"} or \code{"BPCells"}. Default \code{"ArchR"}.
#' @param colors (character) Color vector for groups. Default uses
#'   \code{palette_discrete()}.
#' @param title (character) Plot title. NULL omits title.
#' @param return_data (logical) If TRUE, return the data tibble instead of a plot.
#'   Default FALSE.
#' @param dataset_names (character) Dataset names to include (MarchRProject only).
#'   Default uses all datasets.
#' @param frags_name (character) Fragment name. Auto-selected if one per dataset.
#' @param ... Additional arguments passed to \code{BPCells::footprint()}.
#' @return A ggplot2 object, or a tibble if \code{return_data = TRUE}.
#' @name plot_tss_profile
#' @export
plot_tss_profile <- function(
  x,
  genes = NULL,
  group_by = "dataset_name",
  cell_groups = NULL,
  flank = 2000L,
  norm_width = 100L,
  smooth = 11L,
  style = c("ArchR", "BPCells"),
  colors = NULL,
  title = NULL,
  return_data = FALSE,
  ...
) {
  UseMethod("plot_tss_profile")
}

#' @rdname plot_tss_profile
#' @export
plot_tss_profile.IterableFragments <- function(
  x,
  genes,
  cell_groups = rlang::rep_along(cellNames(x), "all"),
  flank = 2000L,
  norm_width = 100L,
  smooth = 11L,
  style = c("ArchR", "BPCells"),
  colors = NULL,
  title = NULL,
  return_data = FALSE,
  ...
) {
  style <- match.arg(style)
  assert_for(genes, "data.frame")

  if (style == "BPCells") {
    return(BPCells::plot_tss_profile(
      x, genes, cell_groups = cell_groups,
      flank = flank, smooth = smooth, return_data = return_data, ...
    ))
  }

  # Compute footprint at exact flank (matching ArchR's window = 2*flank+1)
  data <- BPCells::footprint(
    x, genes, cell_groups = cell_groups,
    flank = flank, normalization_width = norm_width
  )

  # ArchR-style centered rolling mean: right-aligned then shifted, edge-padded
  .center_roll_mean <- function(v, k) {
    if (k <= 1) return(v)
    n <- length(v)
    # Right-aligned rolling mean via cumsum
    cs <- cumsum(v)
    rm <- c(rep(NA, k - 1), (cs[k:n] - c(0, cs[1:(n - k)])) / k)
    # Re-center: shift left by floor(k/2), pad edges with nearest valid value
    half <- floor(k / 2)
    if (k %% 2 == 1) {
      out <- c(rep(rm[k], half), rm[-(1:(k - 1))], rep(rm[n], half))
    } else {
      out <- c(rep(rm[k], half - 1), rm[-(1:(k - 1))], rep(rm[n], half))
    }
    out[seq_len(n)]
  }

  data <- data %>%
    dplyr::group_by(group) %>%
    dplyr::arrange(position) %>%
    dplyr::mutate(
      smoothed_enrichment = .center_roll_mean(enrichment, smooth)
    ) %>%
    dplyr::ungroup()

  if (return_data) return(data)

  # Subsample to every smooth-th point for efficient rendering
  plot_data <- data %>%
    dplyr::group_by(group) %>%
    dplyr::filter(
      dplyr::row_number() == 1 |
        dplyr::row_number() == dplyr::n() |
        dplyr::row_number() %% max(smooth, 1L) == 0
    ) %>%
    dplyr::ungroup()

  groups <- unique(plot_data$group)
  if (is.null(colors)) {
    colors <- stats::setNames(palette_discrete(n = length(groups)), groups)
  }

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(position, smoothed_enrichment, color = group)) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::scale_color_manual(values = colors) +
    ggplot2::scale_x_continuous(limits = c(-flank, flank), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(
      limits = c(0, max(plot_data$smoothed_enrichment, na.rm = TRUE) * 1.05),
      expand = c(0, 0)
    ) +
    ggplot2::labs(
      x = "Distance From Center (bp)",
      y = "Normalized Insertion Profile",
      title = title
    ) +
    theme_archr(legend_position = "bottom", aspect_ratio = 1)

  if (length(groups) == 1) {
    p <- p + ggplot2::guides(color = "none")
  }
  p
}

#' @rdname plot_tss_profile
#' @export
plot_tss_profile.MarchRDataset <- function(
  x,
  genes = NULL,
  cell_groups = NULL,
  frags_name = character(0),
  flank = 2000L,
  norm_width = 100L,
  smooth = 11L,
  style = c("ArchR", "BPCells"),
  colors = NULL,
  title = NULL,
  return_data = FALSE,
  ...
) {
  assert_for(x, "MarchRDataset")
  frags_name <- select_fragment_name(x, frags_name)
  frags <- get_fragments(x, frags_name)

  if (is.null(cell_groups)) {
    cell_groups <- rlang::rep_along(cellNames(frags), frags_name)
  }

  plot_tss_profile.IterableFragments(
    frags, genes = genes, cell_groups = cell_groups,
    flank = flank, norm_width = norm_width, smooth = smooth,
    style = style, colors = colors, title = title,
    return_data = return_data, ...
  )
}

#' @rdname plot_tss_profile
#' @export
plot_tss_profile.MarchRProject <- function(
  x,
  genes = NULL,
  group_by = "dataset_name",
  cell_groups = NULL,
  dataset_names = character(0),
  frags_name = character(0),
  flank = 2000L,
  norm_width = 100L,
  smooth = 11L,
  style = c("ArchR", "BPCells"),
  colors = NULL,
  title = NULL,
  return_data = FALSE,
  ...
) {
  assert_for(x, "MarchRProject")

  # Resolve dataset names
  if (length(dataset_names) == 0) {
    dataset_names <- names(x$datasets)
  }

  # Auto-extract gene annotations from project genome
  if (is.null(genes)) {
    genes <- get_gene_annotations(x)
  }

  # Concatenate fragments across selected datasets (lazy merge via c())
  frag_list <- purrr::map(dataset_names, function(dname) {
    fname <- select_fragment_name(x$datasets[[dname]], frags_name)
    get_fragments(x$datasets[[dname]], fname)
  })
  merged_frags <- do.call(c, frag_list)

  # Build cell_groups: from dataset structure for default, or cell metadata
  if (is.null(cell_groups)) {
    if (group_by == "dataset_name") {
      # Reuse frag_list from above to avoid re-resolving fragments
      cell_groups <- unlist(purrr::imap(frag_list, function(frags, i) {
        dname <- dataset_names[i]
        stats::setNames(rep(dname, length(cellNames(frags))), cellNames(frags))
      }))
    } else {
      meta <- get_cell_metadata(x, dataset_names = dataset_names)
      assert_that(
        group_by %in% colnames(meta),
        msg = sprintf("Column '%s' not found in cell metadata.", group_by)
      )
      cell_order <- cellNames(merged_frags)
      meta <- meta[match(cell_order, rownames(meta)), , drop = FALSE]
      cell_groups <- meta[[group_by]]
    }
  }

  plot_tss_profile.IterableFragments(
    merged_frags, genes = genes, cell_groups = cell_groups,
    flank = flank, norm_width = norm_width, smooth = smooth,
    style = style, colors = colors, title = title,
    return_data = return_data, ...
  )
}

########################################################################
# plot_tss_scatter
########################################################################

#' Plot TSS enrichment vs. fragment count
#'
#' Density scatter plot with log10(fragment count) on the x-axis and TSS
#' enrichment on the y-axis. Useful for selecting high-quality cell barcodes.
#'
#' @param x (data.frame | MarchRDataset | MarchRProject) If a data frame,
#'   must have columns \code{nFrags} and \code{TSSEnrichment}.
#' @param min_frags (numeric) Minimum fragment count threshold line. Default 1000.
#' @param min_tss (numeric) Minimum TSS enrichment threshold line. Default 10.
#' @param style (character) \code{"ArchR"} for KDE density scatter with ArchR aesthetics
#'   or \code{"BPCells"} for hex-binned scatter (BPCells default). Default \code{"ArchR"}.
#' @param bins (integer) Number of hex bins when \code{style = "BPCells"}. Default 100.
#' @param ... Additional arguments passed to \code{BPCells::plot_tss_scatter()} when
#'   \code{style = "BPCells"}.
#' @return A ggplot2 object.
#' @name plot_tss_scatter
#' @export
plot_tss_scatter <- function(
  x,
  min_frags = 1000,
  min_tss = 10,
  style = c("ArchR", "BPCells"),
  bins = 100L,
  title = NULL,
  ...
) {
  UseMethod("plot_tss_scatter")
}

#' @rdname plot_tss_scatter
#' @export
plot_tss_scatter.default <- function(
  x,
  min_frags = 1000,
  min_tss = 10,
  style = c("ArchR", "BPCells"),
  bins = 100L,
  xlim = c(2.5, 5.0),
  ylim = NULL,
  title = NULL,
  ...
) {
  style <- match.arg(style)
  assert_for(min_frags, "numeric")
  assert_for(min_tss, "numeric")
  assert_that(
    all(c("nFrags", "TSSEnrichment") %in% colnames(x)),
    msg = "x must have columns nFrags and TSSEnrichment"
  )
  if (is.null(title)) title <- ""

  n_pass <- sum(x$nFrags >= min_frags & x$TSSEnrichment >= min_tss)
  subtitle <- paste0(
    "nCells Pass Filter = ", scales::comma(n_pass), "\n",
    "Median Frags = ", scales::comma(stats::median(x$nFrags)), "\n",
    "Median TSS Enrichment = ", round(stats::median(x$TSSEnrichment), 2)
  )

  if (style == "BPCells") {
    p <- BPCells::plot_tss_scatter(
      x, min_frags = min_frags, min_tss = min_tss, bins = bins, ...
    )
    return(p + ggplot2::labs(title = title, subtitle = subtitle))
  }

  # ArchR-style KDE density scatter
  if (!requireNamespace("MASS", quietly = TRUE)) {
    rlang::abort(
      'style = "ArchR" requires the MASS package. Install with install.packages("MASS").'
    )
  }

  log_frags <- log10(x$nFrags)
  tss <- x$TSSEnrichment
  dens <- .kde2d_point_density(log_frags, tss)

  df <- data.frame(log_frags = log_frags, tss = tss, density = dens)
  df <- df[order(df$density), ]

  p <- ggplot2::ggplot(df, ggplot2::aes(x = log_frags, y = tss, color = density)) +
    ggplot2::geom_point(size = 1, alpha = 0.8) +
    ggplot2::scale_color_gradientn(
      colors = palette_continuous("sambaNight"), name = "Density",
      labels = function(x) sprintf("%.2f", x)
    )

  if (!is.null(min_frags)) {
    p <- p + ggplot2::geom_vline(xintercept = log10(min_frags), linetype = "dashed")
  }
  if (!is.null(min_tss)) {
    p <- p + ggplot2::geom_hline(yintercept = min_tss, linetype = "dashed")
  }

  if (is.null(ylim)) ylim <- c(0, max(tss, na.rm = TRUE) * 1.05)

  p + ggplot2::scale_x_continuous(
    breaks = seq(xlim[1], xlim[2], by = 0.5),
    labels = function(x) sprintf("%.1f", x), expand = c(0, 0)
  ) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::coord_cartesian(xlim = xlim, ylim = ylim) +
    ggplot2::labs(
      x = "Log 10 (Unique Fragments)", y = "TSS Enrichment",
      title = title, subtitle = subtitle
    ) +
    theme_archr(legend_position = "bottom", aspect_ratio = 1)
}

#' @rdname plot_tss_scatter
#' @param frags_name (character) Name of fragments to plot. Auto-selected if only one.
#' @export
plot_tss_scatter.MarchRDataset <- function(
  x,
  frags_name = character(0),
  min_frags = 1000,
  min_tss = 10,
  style = c("ArchR", "BPCells"),
  bins = 100L,
  xlim = c(2.5, 5.0),
  ylim = NULL,
  title = NULL,
  ...
) {
  assert_for(x, "MarchRDataset")
  frags_name <- select_fragment_name(x, frags_name)
  if (is.null(title)) title <- frags_name
  qc_frags <- get_fragment_qc(x, frags_name)
  plot_tss_scatter.default(
    qc_frags, min_frags = min_frags, min_tss = min_tss,
    style = style, bins = bins, xlim = xlim, ylim = ylim,
    title = title, ...
  )
}

#' @rdname plot_tss_scatter
#' @param dataset_name (character) Name of dataset. Auto-selected if only one.
#' @export
plot_tss_scatter.MarchRProject <- function(
  x,
  dataset_name = character(0),
  frags_name = character(0),
  min_frags = 1000,
  min_tss = 10,
  style = c("ArchR", "BPCells"),
  bins = 100L,
  xlim = c(2.5, 5.0),
  ylim = NULL,
  title = NULL,
  ...
) {
  assert_for(x, "MarchRProject")
  dataset_name <- select_dataset_name(x, dataset_name)
  if (is.null(title)) title <- dataset_name
  plot_tss_scatter.MarchRDataset(
    x$datasets[[dataset_name]], frags_name = frags_name,
    min_frags = min_frags, min_tss = min_tss,
    style = style, bins = bins, xlim = xlim, ylim = ylim,
    title = title, ...
  )
}

########################################################################
# plot_var_deviations()
########################################################################

#' Variance scatter plot of motif deviations
#'
#' Plots rank vs. variance for the ranked output of `get_var_deviations()`.
#' Top `n` motifs are highlighted.
#'
#' @param var_deviations (tibble) Output of `get_var_deviations()` with
#'   columns `name`, `variance`, `rank`.
#' @param n (integer) Number of top motifs to highlight. Default 25.
#' @return A `ggplot` object.
#' @details Equivalent to ArchR's `plotVarDeviations()`.
#' @export
plot_var_deviations <- function(var_deviations, n = 25L) {
  assert_for(var_deviations, "data.frame")
  needed <- c("name", "variance", "rank")
  if (!all(needed %in% colnames(var_deviations))) {
    rlang::abort(sprintf(
      "var_deviations must have columns: %s", paste(needed, collapse = ", ")
    ))
  }
  top <- head(var_deviations, n)
  ggplot2::ggplot(
    var_deviations,
    ggplot2::aes(x = .data$rank, y = .data$variance)
  ) +
    ggplot2::geom_point(color = "lightgray") +
    ggplot2::geom_point(data = top, color = "firebrick", size = 2) +
    ggplot2::labs(
      x     = "Rank",
      y     = "Variance",
      title = sprintf("Top %d motifs by deviation variance", nrow(top))
    ) +
    theme_archr()
}

########################################################################
# Internal: motif profile coercion
########################################################################

#' Validate the shape and alphabet of a motif profile matrix
#'
#' @param m (matrix) Candidate profile matrix.
#' @return The matrix with rows reordered to A, C, G, T.
#' @keywords internal
#' @noRd
.validate_motif_matrix <- function(m) {
  if (!is.matrix(m) || !is.numeric(m)) {
    rlang::abort("Motif profile must be a numeric matrix.")
  }
  if (nrow(m) != 4L) {
    rlang::abort(sprintf("Motif matrix must have 4 rows, got %d.", nrow(m)))
  }
  if (ncol(m) == 0L) {
    rlang::abort("Motif matrix must have at least one column.")
  }
  if (is.null(rownames(m))) {
    rlang::abort("Motif matrix must have rownames giving the DNA alphabet.")
  }
  if (!setequal(rownames(m), c("A", "C", "G", "T"))) {
    rlang::abort(sprintf(
      "Motif matrix rownames must be A, C, G, T; got %s.",
      paste(rownames(m), collapse = ", ")
    ))
  }
  m[c("A", "C", "G", "T"), , drop = FALSE]
}

#' Scale motif matrix columns to sum to 1
#'
#' @param m (matrix) Non-negative 4 x N matrix.
#' @return The matrix with every column summing to 1.
#' @keywords internal
#' @noRd
.normalize_ppm_columns <- function(m) {
  sums <- colSums(m)
  if (any(!is.finite(sums)) || any(sums <= 0)) {
    rlang::abort("Motif matrix has a zero or non-finite column sum.")
  }
  sweep(m, 2, sums, "/")
}

#' Coerce a motif profile to a position probability matrix
#'
#' Profiles arrive in three different scales and each needs its own conversion:
#' `PFMatrix` holds counts, `ICMatrix` holds information content, and
#' `PWMatrix` holds log2 odds relative to a background.
#'
#' @param x (matrix, PFMatrix, PWMatrix, or ICMatrix) Motif profile.
#' @return A 4 x N numeric matrix with rownames A, C, G, T whose columns sum
#'   to 1.
#' @keywords internal
#' @noRd
.pwm_to_ppm <- function(x) {
  # PWMatrix extends PFMatrix, so it must be tested first.
  if (methods::is(x, "PWMatrix")) {
    return(.log_odds_to_ppm(x))
  }
  # A PFMatrix holds counts and an ICMatrix holds information content. An ICM
  # column is its PPM column scaled by that position's information content, so
  # a column renormalize recovers the PPM in both cases.
  if (methods::is(x, "PFMatrix") || methods::is(x, "ICMatrix")) {
    return(.counts_to_ppm(x@profileMatrix))
  }
  if (is.matrix(x)) {
    return(.counts_to_ppm(x))
  }
  rlang::abort(sprintf(
    "Cannot convert an object of class '%s' to a motif probability matrix.",
    paste(class(x), collapse = "/")
  ))
}

#' Normalize a non-negative motif matrix to a PPM
#'
#' @param x (matrix) Counts, probabilities, or information content.
#' @return A 4 x N PPM.
#' @keywords internal
#' @noRd
.counts_to_ppm <- function(x) {
  m <- .validate_motif_matrix(x)
  if (any(m < 0, na.rm = TRUE)) {
    rlang::abort(c(
      "Motif matrix contains negative values.",
      i = paste(
        "Supply counts or probabilities. Log-odds cannot be inverted without",
        "background frequencies; pass a PWMatrix instead."
      )
    ))
  }
  .normalize_ppm_columns(m)
}

#' Convert a PWMatrix of log2 odds to a PPM
#'
#' @param x (PWMatrix) Profile holding `log2(p / bg)`.
#' @return A 4 x N PPM.
#' @keywords internal
#' @noRd
.log_odds_to_ppm <- function(x) {
  m <- .validate_motif_matrix(x@profileMatrix)
  bg <- x@bg
  if (is.null(names(bg)) || !setequal(names(bg), c("A", "C", "G", "T"))) {
    rlang::abort("PWMatrix `bg` must be named with A, C, G, T.")
  }
  # Leave log space before normalizing: dividing log-odds by a column sum
  # flips signs wherever that sum is negative.
  ppm <- 2^m * bg[rownames(m)]
  .normalize_ppm_columns(ppm)
}

#' Reverse complement a position probability matrix
#'
#' @param ppm (matrix) 4 x N PPM with rownames A, C, G, T.
#' @return The reverse-complemented PPM, same shape and rownames.
#' @keywords internal
#' @noRd
.reverse_complement_ppm <- function(ppm) {
  # Complementing swaps A/T and C/G; the reverse flips position order.
  rc <- ppm[c("T", "G", "C", "A"), rev(seq_len(ncol(ppm))), drop = FALSE]
  rownames(rc) <- c("A", "C", "G", "T")
  rc
}

########################################################################
# Internal: motif name resolution
########################################################################

#' Build a named list of position probability matrices
#'
#' @param x (list) Motif profiles: matrices, `PFMatrix`, `PWMatrix`, or
#'   `ICMatrix` objects.
#' @param motifs (character or NULL) Case-insensitive partial-match subset.
#' @param reverse_complement (logical) Reverse complement every entry.
#' @return A named list of 4 x N PPMs.
#' @keywords internal
#' @noRd
.motif_ppm_list <- function(x, motifs = NULL, reverse_complement = FALSE) {
  x <- as.list(x)
  if (length(x) == 0L) {
    rlang::abort("No motif profiles to plot.")
  }

  names(x) <- .resolve_motif_names(x)

  if (!is.null(motifs)) {
    assert_is_character(motifs)
    idx <- unique(unlist(lapply(motifs, function(pattern) {
      hit <- grep(pattern, names(x), ignore.case = TRUE)
      if (length(hit) == 0L) {
        rlang::abort(sprintf(
          "Motif '%s' not found. Available: %s",
          pattern, paste(names(x), collapse = ", ")
        ))
      }
      hit
    })))
    x <- x[idx]
  }

  out <- lapply(x, .pwm_to_ppm)
  if (isTRUE(reverse_complement)) {
    out <- lapply(out, .reverse_complement_ppm)
  }
  out
}

#' Resolve display names for a list of motif profiles
#'
#' Unnamed entries fall back to the profile object's own `name` slot
#'
#' @param x (list) Motif profiles.
#' @return (character) Unique names, one per element.
#' @keywords internal
#' @noRd
.resolve_motif_names <- function(x) {
  nms <- names(x)
  if (is.null(nms)) nms <- rep(NA_character_, length(x))

  needs_name <- is.na(nms) | !nzchar(nms)
  if (any(needs_name)) {
    fallback <- vapply(which(needs_name), function(i) {
      slot_name <- tryCatch(x[[i]]@name, error = function(e) NULL)
      if (!is.null(slot_name) && length(slot_name) == 1L && nzchar(slot_name)) {
        as.character(slot_name)
      } else {
        as.character(i)
      }
    }, character(1))
    nms[needs_name] <- fallback
  }

  dups <- nms %in% nms[duplicated(nms)]
  if (any(dups)) {
    nms[dups] <- paste0(
      nms[dups], "_", stats::ave(nms[dups], nms[dups], FUN = seq_along)
    )
  }
  nms
}

########################################################################
# plot_motif_logo() method definition
########################################################################

#' Plot a motif as a sequence logo
#'
#' @param x (MarchRProject, PWMatrixList, PFMatrixList, list, PWMatrix,
#'   PFMatrix, ICMatrix, or matrix) Motif source.
#' @param motifs (character or NULL) Case-insensitive partial-match motif names
#'   to plot. `NULL` (default) plots all. Must be `NULL` for single-motif and
#'   plain-matrix input.
#' @param name (character) Peak annotation name. `MarchRProject` method only;
#'   auto-selected when exactly one annotation carries motif profiles.
#' @param method (character) Letter height scale. `"bits"` (information
#'   content, default) or `"probability"`.
#' @param reverse_complement (logical) Plot the reverse complement. Default
#'   `FALSE`.
#' @param ncol (integer or NULL) Facet columns for multi-motif plots. `NULL`
#'   (default) lets the facet engine choose.
#' @param base_size (numeric) Base font size. Default 10.
#' @param ... Currently unused.
#'
#' @return A `ggplot` object.
#'
#' @details
#' Renders the motif profiles retained by `add_motif_annotations()`, which
#' correspond to ArchR's `peakAnnotation[[name]]$motifs`. ArchR stores those
#' profiles but ships no logo plotting function.
#'
#' Profiles reach this function in three scales and each is converted
#' differently: counts (`PFMatrix`) and information content (`ICMatrix`) are
#' column-normalized directly, while log2 odds (`PWMatrix`, the scale used by
#' the `"cisbp"`, `"encode"`, and `"homer"` motif sets) are first mapped back to
#' probabilities with `2^x * bg`. A plain numeric matrix must already be
#' non-negative; log-odds supplied as a bare matrix are rejected rather than
#' guessed at, because inverting them requires background frequencies.
#'
#' Requires the optional `ggseqlogo` package.
#'
#' @seealso `get_motifs()`, `add_motif_annotations()`
#'
#' @name plot_motif_logo
NULL

#' @export
#' @noRd
plot_motif_logo <- function(x, ...) {
  UseMethod("plot_motif_logo")
}

#' Render a named list of PPMs as a sequence logo
#'
#' @param ppms (list) Named list of 4 x N PPMs.
#' @param method (character) `"bits"` or `"probability"`.
#' @param ncol (integer or NULL) Facet columns.
#' @param base_size (numeric) Base font size.
#' @param faceted (logical) When FALSE, render the single entry without a facet
#'   strip.
#' @return A `ggplot` object.
#' @keywords internal
#' @noRd
.render_motif_logo <- function(ppms, method, ncol, base_size, faceted) {
  if (!requireNamespace("ggseqlogo", quietly = TRUE)) {
    rlang::abort(c(
      "Package 'ggseqlogo' is required for plot_motif_logo().",
      i = 'Install: install.packages("ggseqlogo")'
    ))
  }
  # ggseqlogo only facets list input, so a bare matrix yields a strip-free
  # panel while a named list yields one facet per name.
  data <- if (faceted) ppms else ppms[[1]]
  gg <- ggseqlogo::ggseqlogo(
    data, method = method, facet = "wrap", ncol = ncol
  )
  # ggseqlogo() applies theme_logo() internally at a fixed base_size of 12.
  gg + ggseqlogo::theme_logo(base_size = base_size)
}

#' @rdname plot_motif_logo
#' @export
plot_motif_logo.matrix <- function(x, motifs = NULL,
                                   method = c("bits", "probability"),
                                   reverse_complement = FALSE,
                                   ncol = NULL, base_size = 10, ...) {
  method <- match.arg(method)
  if (!is.null(motifs)) {
    rlang::abort("`motifs` must be NULL when plotting a single motif.")
  }
  ppm <- .pwm_to_ppm(x)
  if (isTRUE(reverse_complement)) ppm <- .reverse_complement_ppm(ppm)
  .render_motif_logo(list(ppm), method, ncol, base_size, faceted = FALSE)
}

#' @rdname plot_motif_logo
#' @export
plot_motif_logo.PWMatrix <- plot_motif_logo.matrix

#' @rdname plot_motif_logo
#' @export
plot_motif_logo.PFMatrix <- plot_motif_logo.matrix

#' @rdname plot_motif_logo
#' @export
plot_motif_logo.ICMatrix <- plot_motif_logo.matrix

#' @rdname plot_motif_logo
#' @export
plot_motif_logo.list <- function(x, motifs = NULL,
                                 method = c("bits", "probability"),
                                 reverse_complement = FALSE,
                                 ncol = NULL, base_size = 10, ...) {
  method <- match.arg(method)
  ppms <- .motif_ppm_list(
    x, motifs = motifs, reverse_complement = reverse_complement
  )
  .render_motif_logo(ppms, method, ncol, base_size, faceted = TRUE)
}

#' @rdname plot_motif_logo
#' @export
plot_motif_logo.PWMatrixList <- plot_motif_logo.list

#' @rdname plot_motif_logo
#' @export
plot_motif_logo.PFMatrixList <- plot_motif_logo.list

#' @rdname plot_motif_logo
#' @export
plot_motif_logo.MarchRProject <- function(x, motifs = NULL,
                                          name = character(0),
                                          method = c("bits", "probability"),
                                          reverse_complement = FALSE,
                                          ncol = NULL, base_size = 10, ...) {
  assert_for(x, "MarchRProject")
  method <- match.arg(method)
  anno_name <- select_motif_annotation_name(x, name)
  ppms <- .motif_ppm_list(
    get_motifs(x, anno_name),
    motifs = motifs,
    reverse_complement = reverse_complement
  )
  .render_motif_logo(ppms, method, ncol, base_size, faceted = TRUE)
}
