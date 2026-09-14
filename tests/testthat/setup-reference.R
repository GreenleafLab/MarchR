# Fixtures share the setup environment with setup-datasets.R.
background_reference_fixture <- function() {
  proj <- create_test_project_with_peaks(cells = c(4L, 6L))
  proj$dir <- tempfile("background_project_")
  keys <- MarchR:::.peak_set_keys(proj$peak_set)
  proj$peak_set$gc <- seq(0.3, 0.7, length.out = length(keys))
  for (i in seq_along(proj$datasets)) {
    counts <- outer(seq_along(keys)^i, seq_len(c(4L, 6L)[i]), "+")
    dimnames(counts) <- list(keys, paste0("ds", i, "#", seq_len(ncol(counts))))
    proj$datasets[[i]]$matrices <- list(PeakMatrix = as(counts, "IterableMatrix"))
  }
  proj
}

# Independent small-data oracle: sum the selected BACKGROUND COUNTS directly,
# rather than constructing the implementation's remapped annotation matrix.
reference_deviations <- function(counts, matches, bgd, peak_sums) {
  expectation <- peak_sums / sum(peak_sums)
  depth <- colSums(counts)
  deviation <- function(keys, weights) {
    observed <- colSums(counts[keys, , drop = FALSE] * weights)
    expected <- sum(expectation[keys] * weights) * depth
    (observed - expected) / expected
  }
  dev <- z <- matrix(NA_real_, ncol(matches), ncol(counts),
                     dimnames = list(colnames(matches), colnames(counts)))
  for (m in seq_len(ncol(matches))) {
    foreground <- which(matches[, m] != 0)
    weights <- matches[foreground, m]
    observed <- deviation(rownames(matches)[foreground], weights)
    background <- vapply(seq_len(ncol(bgd)), function(k) {
      deviation(rownames(matches)[bgd[foreground, k]], weights)
    }, numeric(ncol(counts)))
    dev[m, ] <- observed - rowMeans(background)
    z[m, ] <- dev[m, ] / apply(background, 1, sd)
  }
  list(deviations = dev, z = z)
}
