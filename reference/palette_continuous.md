# ArchR-compatible continuous color palettes

Returns a vector of colors for continuous data, matching ArchR's
`paletteContinuous()` palette definitions. These can be passed to
[`BPCells::plot_embedding()`](https://bnprks.github.io/BPCells/reference/plot_embedding.html)
via `colors_continuous`, or interpolated for heatmaps via
[`grDevices::colorRampPalette()`](https://rdrr.io/r/grDevices/colorRamp.html).

## Usage

``` r
palette_continuous(set = "solarExtra", n = 256L)
```

## Arguments

- set:

  (character) Palette name. One of: `"blueYellow"` (default for
  GeneScoreMatrix), `"solarExtra"` (default for other matrices),
  `"horizon"`, `"horizonExtra"`, `"sambaNight"`, `"whitePurple"`,
  `"whiteBlue"`, `"greenBlue"`, `"greyMagma"`, `"comet"`, `"fireworks"`,
  `"beach"`, `"coolwarm"`, `"purpleOrange"`.

- n:

  (integer) Number of colors to interpolate. Default is 256.

## Value

A character vector of hex color codes of length `n`.

## Details

Palette definitions are taken from ArchR's `ColorPalettes.R`. BPCells
provides
[`discrete_palette()`](https://bnprks.github.io/BPCells/reference/palettes.html)
with the same discrete palettes as ArchR (stallion, calm, kelly, etc.),
but has limited continuous palettes. This function fills that gap.

**ArchR correspondence**:
`paletteContinuous(set = "solarExtra", n = 256)`

## See also

[`palette_discrete`](https://greenleaflab.github.io/MarchR/reference/palette_discrete.md)
for discrete palettes
[`plot_embedding`](https://greenleaflab.github.io/MarchR/reference/plot_embedding.md)
for using palettes in embedding plots
