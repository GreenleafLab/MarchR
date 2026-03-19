# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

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
