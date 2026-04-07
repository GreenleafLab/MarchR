########################################################################
# ArchR-compatible ggplot2 theme
########################################################################

#' ArchR-compatible ggplot2 theme
#'
#' Reproduces ArchR's \code{theme_ArchR()} for consistent plot aesthetics.
#'
#' @param base_size (numeric) Base font size. Default 10.
#' @param base_line_size (numeric) Base line width. Default 0.5.
#' @param base_rect_size (numeric) Base rect border width. Default 0.5.
#' @param plot_margin_cm (numeric) Plot margin in cm. Default 1.
#' @param legend_position (character) Legend position. Default \code{"bottom"}.
#' @param legend_text_size (numeric) Legend text size. Default 5.
#' @param axis_tick_cm (numeric) Axis tick length in cm. Default 0.1.
#' @param color (character) Text and border color. Default \code{"black"}.
#' @param text_family (character) Font family. Default \code{"sans"}.
#' @return A ggplot2 \code{theme} object.
#' @export
theme_archr <- function(
  base_size = 10,
  base_line_size = 0.5,
  base_rect_size = 0.5,
  plot_margin_cm = 1,
  legend_position = "bottom",
  legend_text_size = 5,
  axis_tick_cm = 0.1,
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

# Prepare color data: detect discrete/continuous, clip, rescale
# @noRd
.prepare_color_data <- function(values, quantile_range = c(0.01, 0.99)) {
  is_discrete <- is.character(values) || is.factor(values) || is.logical(values)

  if (is_discrete) {
    lvls <- .natural_sort(unique(as.character(values)))
    return(list(
      values = factor(as.character(values), levels = lvls),
      cutoffs = NULL, is_discrete = TRUE, scale_labels = NULL
    ))
  }

  if (!is.null(quantile_range)) {
    cutoffs <- quantile(values, quantile_range, na.rm = TRUE, names = FALSE)
    clipped <- pmax(pmin(values, cutoffs[2]), cutoffs[1])
    denom <- cutoffs[2] - cutoffs[1]
    rescaled <- if (denom > 0) (clipped - cutoffs[1]) / denom else rep(0, length(clipped))
    scale_labels <- sprintf("p%g", 100 * quantile_range)
  } else {
    cutoffs <- range(values, na.rm = TRUE)
    denom <- cutoffs[2] - cutoffs[1]
    rescaled <- if (denom > 0) (values - cutoffs[1]) / denom else rep(0, length(values))
    scale_labels <- round(cutoffs, 2)
  }

  list(values = rescaled, cutoffs = cutoffs, is_discrete = FALSE, scale_labels = scale_labels)
}

# Build point geom: geom_point or scattermore
# @noRd
.point_geom <- function(size = 0.1, alpha = 1, rasterize = FALSE, raster_pixels = 512) {
  if (rasterize) {
    if (!requireNamespace("scattermore", quietly = TRUE)) {
      rlang::abort("Package 'scattermore' required for rasterize = TRUE.")
    }
    pixels <- rep_len(as.integer(raster_pixels), 2L)
    return(scattermore::geom_scattermore(pointsize = size, alpha = alpha, pixels = pixels))
  }
  ggplot2::geom_point(size = size, alpha = alpha)
}

# 16-angle halo text labels at cluster centers (ArchR style)
# @noRd
.halo_labels <- function(gg, df_means, label_size = 3, bg_color = "white", bg_width = 1) {
  x_range <- diff(range(gg$data$x, na.rm = TRUE))
  y_range <- diff(range(gg$data$y, na.rm = TRUE))
  xo <- bg_width * x_range / 300
  yo <- bg_width * y_range / 300

  angles <- seq(pi / 8, 2 * pi, length.out = 16)
  for (a in angles) {
    df_offset <- df_means
    df_offset$x <- df_means$x + cos(a) * xo
    df_offset$y <- df_means$y + sin(a) * yo
    gg <- gg + ggplot2::geom_text(
      data = df_offset,
      ggplot2::aes(x = x, y = y, label = label),
      size = label_size, color = bg_color, show.legend = FALSE
    )
  }

  gg <- gg + ggplot2::geom_text(
    data = df_means,
    ggplot2::aes(x = x, y = y, color = color, label = label),
    size = label_size, show.legend = FALSE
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
#' \code{discrete_palette} for discrete palettes
#' \code{BPCells::plot_embedding} for using palettes in embedding plots
#'
#' @export
palette_continuous <- function(set = "solarExtra", n = 256L) {
  assert_that(is.character(set), length(set) == 1)
  assert_that(is.numeric(n), n >= 1)

  pal <- .archr_continuous_palettes[[set]]
  if (is.null(pal)) {
    stop(sprintf(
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
#' General-purpose UMAP/tSNE scatter plot supporting discrete (clusters) and
#' continuous (scores) coloring. Reproduces ArchR's \code{plotEmbedding()} style.
#'
#' @param x (vector, factor, or matrix) Color source. Numeric vector for continuous,
#'   character/factor for discrete, or features-by-cells matrix (with \code{features}).
#' @param embedding (matrix) N x 2 coordinate matrix.
#' @param features (character) Row names to plot if \code{x} is a matrix.
#' @param colors_discrete (character) Discrete palette. Default \code{palette_discrete("stallion")}.
#' @param colors_continuous (character) Continuous palette. Default \code{palette_continuous("solarExtra")}.
#' @param plot_as (character) \code{"points"}, \code{"hexplot"}, or NULL for auto-detection.
#' @param hex_bins (integer) Hex bin count. Default 200.
#' @param hex_fun (character) Hex aggregation function. Default \code{"median"}.
#' @param hex_cut (numeric) Hex fill quantile thresholds. Default \code{c(0.02, 0.98)}.
#' @param quantile_range (numeric) Continuous value clipping. Default \code{c(0.01, 0.99)}.
#' @param size (numeric) Point size. Default 0.1.
#' @param alpha (numeric) Point alpha. Default 1.
#' @param randomize (logical) Shuffle point draw order. Default TRUE.
#' @param seed (integer) Random seed for shuffling. Default 1.
#' @param rasterize (logical) Use scattermore for points. Default FALSE.
#' @param raster_pixels (numeric) Raster resolution. Default 512.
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
#' @param color_title (character) Legend title. NULL for auto.
#' @param verbose (logical) Print progress. Default TRUE.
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
  quantile_range = c(0.01, 0.99),
  size = 0.1,
  alpha = 1,
  randomize = TRUE,
  seed = 1L,
  rasterize = FALSE,
  raster_pixels = 512L,
  label_means = TRUE,
  label_size = 3,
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
  color_title = NULL,
  verbose = TRUE,
  ...
) {
  assert_that(is.matrix(embedding), ncol(embedding) == 2)

  # Auto-derive axis labels from embedding column names
  col_nms <- colnames(embedding) %||% c("Dim_1", "Dim_2")
  if (is.null(xlabel)) xlabel <- gsub("_", " ", col_nms[1])
  if (is.null(ylabel)) ylabel <- gsub("_", " ", col_nms[2])

  # Matrix source: produce one plot per feature
  if (is.matrix(x) || inherits(x, "IterableMatrix")) {
    assert_that(!is.null(features), msg = "features required when x is a matrix")
    features <- intersect(features, rownames(x))
    if (length(features) == 0) rlang::abort("None of the requested features found in x.")
    mat <- as.matrix(x[features, , drop = FALSE])
    plots <- lapply(features, function(feat) {
      plot_embedding.default(
        x = mat[feat, ], embedding = embedding, features = NULL,
        colors_discrete = colors_discrete, colors_continuous = colors_continuous,
        plot_as = plot_as, hex_bins = hex_bins, hex_fun = hex_fun,
        hex_cut = hex_cut, quantile_range = quantile_range,
        size = size, alpha = alpha, randomize = randomize, seed = seed,
        rasterize = rasterize, raster_pixels = raster_pixels,
        label_means = label_means, label_size = label_size,
        label_as_factors = label_as_factors,
        bg_color = bg_color, bg_width = bg_width,
        keep_axis = keep_axis, base_size = base_size,
        title = feat, xlabel = xlabel, ylabel = ylabel,
        extend = extend, legend_position = legend_position,
        legend_text_size = legend_text_size, color_title = color_title,
        verbose = verbose, ...
      )
    })
    names(plots) <- features
    if (length(plots) == 1) return(plots[[1]])
    return(plots)
  }

  # Single vector source
  color_data <- .prepare_color_data(x, quantile_range = quantile_range)
  is_discrete <- color_data$is_discrete

  # Auto plot_as: points for discrete, hexplot for continuous
  if (is.null(plot_as)) plot_as <- if (is_discrete) "points" else "hexplot"
  assert_that(plot_as %in% c("points", "hexplot"))

  # Build data frame with optional randomization
  if (randomize) {
    set.seed(seed)
    idx <- sample.int(nrow(embedding))
  } else {
    idx <- seq_len(nrow(embedding))
  }
  df <- data.frame(
    x = embedding[idx, 1], y = embedding[idx, 2], color = color_data$values[idx]
  )

  # Axis limits with extension
  xlim <- extendrange(range(df$x, na.rm = TRUE), f = extend)
  ylim <- extendrange(range(df$y, na.rm = TRUE), f = extend)
  ratio_xy <- diff(xlim) / diff(ylim)

  if (is.null(title)) title <- ""

  # --- Build ggplot ---
  if (is_discrete) {
    pal <- colors_discrete
    lvls <- levels(df$color)
    if (length(lvls) > length(pal)) {
      pal <- grDevices::colorRampPalette(pal)(length(lvls))
    } else {
      pal <- pal[seq_along(lvls)]
    }
    names(pal) <- lvls

    if (is.null(color_title)) color_title <- ""

    # ArchR-style numbered factor labels ("1-A", "2-B")
    if (label_as_factors) {
      label_map <- paste0(seq_along(lvls), "-", lvls)
      names(label_map) <- lvls
      df$color <- factor(label_map[as.character(df$color)], levels = label_map)
      names(pal) <- label_map
      lvls <- label_map
    }

    gg <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, color = color)) +
      .point_geom(size = size, alpha = alpha, rasterize = rasterize,
                  raster_pixels = raster_pixels) +
      ggplot2::scale_color_manual(
        values = pal,
        guide = ggplot2::guide_legend(
          override.aes = list(size = 3, shape = 15)
        )
      ) +
      ggplot2::labs(color = color_title)

    if (label_means) {
      df_means <- do.call(rbind, lapply(lvls, function(lv) {
        sub <- df[df$color == lv, , drop = FALSE]
        data.frame(
          x = median(sub$x, na.rm = TRUE), y = median(sub$y, na.rm = TRUE),
          color = factor(lv, levels = lvls), label = lv,
          stringsAsFactors = FALSE
        )
      }))
      gg <- .halo_labels(gg, df_means, label_size = label_size,
                         bg_color = bg_color, bg_width = bg_width)
    }

  } else if (plot_as == "hexplot") {
    if (is.null(color_title)) color_title <- "value"
    hex_limits <- quantile(color_data$values, hex_cut, na.rm = TRUE, names = FALSE)

    gg <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, z = color)) +
      ggplot2::stat_summary_hex(fun = hex_fun, bins = hex_bins, color = NA) +
      ggplot2::scale_fill_gradientn(
        colors = colors_continuous, limits = hex_limits,
        oob = scales::squish, name = color_title
      )

  } else {
    # Continuous points
    if (is.null(color_title)) color_title <- "value"
    gg <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, color = color)) +
      .point_geom(size = size, alpha = alpha, rasterize = rasterize,
                  raster_pixels = raster_pixels) +
      ggplot2::scale_color_gradientn(
        colors = colors_continuous, limits = c(0, 1),
        breaks = c(0, 1), labels = color_data$scale_labels,
        name = color_title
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

  gg
}


########################################################################
# plot_embedding.MarchRProject
########################################################################

#' @rdname plot_embedding
#' @param embedding_name (character) Embedding name. Auto-selected if one exists.
#' @param color_by (character) \code{"cell_metadata"} or matrix assay name.
#' @param name (character) Column or feature name(s) to color by.
#' @export
plot_embedding.MarchRProject <- function(
  x,
  embedding_name = character(0),
  color_by = "cell_metadata",
  name = "Clusters",
  colors_discrete = palette_discrete("stallion"),
  colors_continuous = palette_continuous("solarExtra"),
  plot_as = NULL,
  hex_bins = 200L,
  hex_fun = "median",
  hex_cut = c(0.02, 0.98),
  quantile_range = c(0.01, 0.99),
  size = 0.1,
  alpha = 1,
  randomize = TRUE,
  seed = 1L,
  rasterize = FALSE,
  raster_pixels = 512L,
  label_means = TRUE,
  label_size = 3,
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
  color_title = NULL,
  verbose = TRUE,
  ...
) {
  proj <- x
  assert_that(inherits(proj, "MarchRProject"))

  # Resolve embedding coordinates from cell metadata
  cell_meta <- get_cell_metadata(proj)
  umap_cols <- grep("^UMAP", colnames(cell_meta), value = TRUE)
  if (length(umap_cols) < 2) rlang::abort("UMAP columns not found. Run add_umap() first.")
  embedding <- as.matrix(cell_meta[, umap_cols[1:2]])
  rownames(embedding) <- NULL

  # Resolve color source
  if (color_by == "cell_metadata") {
    if (!name[1] %in% colnames(cell_meta)) {
      rlang::abort(sprintf("Column '%s' not found in cell metadata.", name[1]))
    }
    source_data <- cell_meta[[name[1]]]
    if (is.null(title)) title <- paste0(gsub("_", " ", umap_cols[1]), " of ", name[1])
  } else {
    # Matrix assay source: retrieve concatenated features-by-cells matrix
    mat <- proj[[color_by]]
    if (is.null(mat)) rlang::abort(sprintf("Assay '%s' not found.", color_by))
    available <- intersect(name, rownames(mat))
    missing_features <- setdiff(name, available)
    if (length(missing_features) > 0) {
      rlang::warn(sprintf(
        "Features not found in %s: %s", color_by, paste(missing_features, collapse = ", ")
      ))
    }
    if (length(available) == 0) rlang::abort("None of the requested features found.")
    source_data <- mat[available, , drop = FALSE]
    if (is.null(title) && length(available) == 1) {
      title <- paste0(gsub("_", " ", umap_cols[1]), " of ", available[1])
    }
  }

  plot_embedding.default(
    x = source_data, embedding = embedding,
    features = if (color_by != "cell_metadata") available else NULL,
    colors_discrete = colors_discrete, colors_continuous = colors_continuous,
    plot_as = plot_as, hex_bins = hex_bins, hex_fun = hex_fun,
    hex_cut = hex_cut, quantile_range = quantile_range,
    size = size, alpha = alpha, randomize = randomize, seed = seed,
    rasterize = rasterize, raster_pixels = raster_pixels,
    label_means = label_means, label_size = label_size,
    label_as_factors = label_as_factors,
    bg_color = bg_color, bg_width = bg_width,
    keep_axis = keep_axis, base_size = base_size,
    title = title, xlabel = xlabel, ylabel = ylabel,
    extend = extend, legend_position = legend_position,
    legend_text_size = legend_text_size, color_title = color_title,
    verbose = verbose, ...
  )
}


########################################################################
# plot_gene_scores
########################################################################

#' Plot gene scores on a UMAP embedding
#'
#' Extracts gene scores, optionally applies MAGIC imputation and log2
#' transformation, and plots each gene as a colored UMAP embedding with
#' per-gene quantile rescaling.
#'
#' @param proj (MarchRProject) Project with embeddings and gene scores.
#' @param genes (character) Gene names to plot.
#' @param embedding_name (character) Embedding name. Auto-selected if one exists.
#' @param assay_name (character) Gene score assay. Default \code{"GeneScoreMatrix"}.
#' @param impute (logical) Apply MAGIC imputation if weights available. Default TRUE.
#' @param quantile_range (numeric) Quantile clipping range. NULL to disable. Ignored when \code{limits} is set.
#' @param limits Absolute value clipping: \code{c(min, max)} or \code{"range"}
#'   for per-gene auto range. Overrides \code{quantile_range}.
#' @param colors_continuous (character) Color palette. Default \code{palette_continuous("blueYellow")}.
#' @param log_transform (logical) Apply \code{log2(x + 1)}. Default TRUE.
#' @param size (numeric) Point size.
#' @param rasterize (logical) Use scattermore. Default FALSE.
#' @param raster_pixels (numeric) Raster resolution. Default 512.
#' @param verbose (logical) Print progress. Default TRUE.
#' @param ... Additional arguments (unused).
#'
#' @return A named list of ggplot objects, keyed by gene name.
#'
#' @details
#' **ArchR correspondence**: \code{plotEmbedding(colorBy = "GeneScoreMatrix",
#' imputeWeights = getImputeWeights(proj))}
#'
#' @seealso \code{\link{add_gene_score_matrix}}, \code{\link{impute_matrix}},
#'   \code{\link{palette_continuous}}
#' @export
plot_gene_scores <- function(proj, ...) {
  UseMethod("plot_gene_scores")
}

#' @rdname plot_gene_scores
#' @export
plot_gene_scores.MarchRProject <- function(
  proj,
  genes,
  embedding_name = character(0),
  assay_name = "GeneScoreMatrix",
  impute = TRUE,
  quantile_range = c(0.01, 0.99),
  limits = NULL,
  colors_continuous = palette_continuous("blueYellow"),
  log_transform = TRUE,
  size = NULL,
  rasterize = FALSE,
  raster_pixels = 512,
  verbose = TRUE,
  ...
) {
  assert_that(inherits(proj, "MarchRProject"))
  assert_that(is.character(genes), length(genes) >= 1)
  if (!is.null(limits) && !identical(limits, "range")) {
    assert_that(is.numeric(limits), length(limits) == 2, limits[1] < limits[2])
  }
  if (!is.null(quantile_range)) assert_that(is.numeric(quantile_range), length(quantile_range) == 2)

  # Resolve UMAP coordinates
  cell_meta <- get_cell_metadata(proj)
  umap_cols <- grep("^UMAP", colnames(cell_meta), value = TRUE)
  if (length(umap_cols) < 2) rlang::abort("UMAP columns not found. Run add_umap() first.")
  embedding <- as.matrix(cell_meta[, umap_cols[1:2]])
  rownames(embedding) <- NULL

  # Validate genes against matrix
  gene_score_mat <- proj[[assay_name]]
  available_genes <- intersect(genes, rownames(gene_score_mat))
  missing_genes <- setdiff(genes, available_genes)
  if (length(missing_genes) > 0) {
    rlang::warn(sprintf("Genes not found in %s: %s", assay_name, paste(missing_genes, collapse = ", ")))
  }
  if (length(available_genes) == 0) rlang::abort("None of the requested genes were found.")

  # Impute or materialize
  if (impute && !is.null(proj$impute_weights)) {
    if (verbose) message("Imputing gene scores with MAGIC weights")
    mat <- impute_matrix(gene_score_mat[available_genes, , drop = FALSE], proj$impute_weights)
  } else {
    if (impute && is.null(proj$impute_weights)) {
      rlang::warn("Impute weights not found, plotting raw scores. Run add_impute_weights() first.")
    }
    mat <- as.matrix(gene_score_mat[available_genes, , drop = FALSE])
  }

  if (log_transform) {
    mat <- log2(mat + 1)
    legend_label <- "log2(score + 1)"
  } else {
    legend_label <- "Score"
  }

  # Point geometry
  if (is.null(size)) size <- ifelse(rasterize, 1.01, 0.1)
  if (!rasterize) {
    point_geom <- ggplot2::geom_point(size = size)
  } else {
    if (!requireNamespace("scattermore", quietly = TRUE)) {
      rlang::abort("Package 'scattermore' required for rasterize = TRUE.")
    }
    pixels <- if (length(raster_pixels) == 1) c(raster_pixels, raster_pixels) else raster_pixels
    point_geom <- scattermore::geom_scattermore(pointsize = size, pixels = pixels)
  }

  aspect_ratio <- diff(range(embedding[, 1])) / diff(range(embedding[, 2]))

  # Build one plot per gene with per-gene rescaling
  plots <- lapply(available_genes, function(gene) {
    values <- mat[gene, ]

    use_limits <- limits
    if (identical(use_limits, "range")) use_limits <- range(values, na.rm = TRUE)

    if (!is.null(use_limits)) {
      clipped <- pmax(pmin(values, use_limits[2]), use_limits[1])
      rescaled <- (clipped - use_limits[1]) / (use_limits[2] - use_limits[1])
      subtitle <- sprintf("(%.2g\u2013%.2g)", use_limits[1], use_limits[2])
      scale_labels <- round(use_limits, 2)
    } else if (!is.null(quantile_range)) {
      cutoffs <- quantile(values, quantile_range, names = FALSE)
      clipped <- pmax(pmin(values, cutoffs[2]), cutoffs[1])
      rescaled <- (clipped - cutoffs[1]) / (cutoffs[2] - cutoffs[1])
      subtitle <- sprintf("(%.2g\u2013%.2g)", cutoffs[1], cutoffs[2])
      scale_labels <- sprintf("p%g", 100 * quantile_range)
    } else {
      rng <- range(values, na.rm = TRUE)
      rescaled <- if (rng[2] > rng[1]) (values - rng[1]) / (rng[2] - rng[1]) else rep(0, length(values))
      subtitle <- NULL
      scale_labels <- round(rng, 2)
    }

    # Randomize draw order to avoid overplotting bias
    ord <- sample.int(length(rescaled))
    df <- data.frame(x = embedding[ord, 1], y = embedding[ord, 2], value = rescaled[ord])

    ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, color = value)) +
      point_geom +
      ggplot2::scale_color_gradientn(
        colors = colors_continuous,
        limits = c(0, 1),
        breaks = c(0, 1),
        labels = scale_labels,
        name = legend_label
      ) +
      ggplot2::labs(
        title = gene,
        subtitle = subtitle,
        x = colnames(embedding)[1] %||% "UMAP_1",
        y = colnames(embedding)[2] %||% "UMAP_2"
      ) +
      ggplot2::coord_fixed(aspect_ratio) +
      ggplot2::theme_classic()
  })
  names(plots) <- available_genes

  plots
}
