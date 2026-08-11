########################################################################
# Helpers
########################################################################

# A 4 x N PPM whose columns already sum to 1.
mk_ppm <- function(n = 3L) {
  m <- matrix(
    rep(c(0.7, 0.1, 0.1, 0.1), n), nrow = 4L,
    dimnames = list(c("A", "C", "G", "T"), NULL)
  )
  m
}

# Facet keys of a logo plot. ggseqlogo builds `ggplot() + geom_logo(data =)`,
# so the plotted data lives on the layer rather than on the plot object.
logo_groups <- function(p) {
  unique(as.character(p$layers[[1]]$data$seq_group))
}

# A PFMatrix whose consensus is A, C, G, T at positions 1..4.
mk_pfm <- function(id = "MA0001", name = "TEST") {
  TFBSTools::PFMatrix(
    ID = id, name = name,
    profileMatrix = matrix(
      c(40, 10, 10, 10,
        10, 40, 10, 10,
        10, 10, 40, 10,
        10, 10, 10, 40),
      nrow = 4L, byrow = TRUE,
      dimnames = list(c("A", "C", "G", "T"), NULL)
    )
  )
}

########################################################################
# .pwm_to_ppm: plain matrices and validation
########################################################################

test_that(".pwm_to_ppm normalizes a count matrix to columns summing to 1", {
  counts <- matrix(
    c(10, 5, 1, 0,
      20, 5, 2, 0,
      30, 5, 3, 10,
      40, 5, 4, 0),
    nrow = 4L, byrow = TRUE,
    dimnames = list(c("A", "C", "G", "T"), NULL)
  )
  ppm <- .pwm_to_ppm(counts)
  expect_equal(unname(colSums(ppm)), rep(1, 4))
  expect_equal(rownames(ppm), c("A", "C", "G", "T"))
  expect_equal(unname(ppm["A", 1]), 10 / 100)
})

test_that(".pwm_to_ppm reorders rows to A, C, G, T", {
  shuffled <- matrix(
    c(1, 0, 0, 0,
      0, 0, 0, 1,
      0, 1, 0, 0,
      0, 0, 1, 0),
    nrow = 4L, byrow = TRUE,
    dimnames = list(c("T", "G", "C", "A"), NULL)
  )
  ppm <- .pwm_to_ppm(shuffled)
  expect_equal(rownames(ppm), c("A", "C", "G", "T"))
  # Row "A" was the last input row: 0 0 1 0
  expect_equal(unname(ppm["A", ]), c(0, 0, 1, 0))
  expect_equal(unname(ppm["T", ]), c(1, 0, 0, 0))
})

test_that(".pwm_to_ppm rejects a negative plain matrix", {
  neg <- matrix(
    c(-1, 0.5, 0.2, 0.3), nrow = 4L, ncol = 1L,
    dimnames = list(c("A", "C", "G", "T"), NULL)
  )
  expect_error(.pwm_to_ppm(neg), "negative")
})

test_that(".pwm_to_ppm rejects missing or wrong rownames", {
  expect_error(.pwm_to_ppm(matrix(1, nrow = 4L, ncol = 2L)), "rownames")
  wrong <- matrix(
    1, nrow = 4L, ncol = 2L,
    dimnames = list(c("A", "C", "G", "U"), NULL)
  )
  expect_error(.pwm_to_ppm(wrong), "A, C, G, T")
})

test_that(".pwm_to_ppm rejects a non-4-row matrix", {
  three <- matrix(
    1, nrow = 3L, ncol = 2L,
    dimnames = list(c("A", "C", "G"), NULL)
  )
  expect_error(.pwm_to_ppm(three), "4 rows")
})

test_that(".pwm_to_ppm rejects an all-zero column", {
  zero_col <- matrix(
    c(1, 0,
      1, 0,
      1, 0,
      1, 0),
    nrow = 4L, byrow = TRUE,
    dimnames = list(c("A", "C", "G", "T"), NULL)
  )
  expect_error(.pwm_to_ppm(zero_col), "zero or non-finite")
})

test_that(".pwm_to_ppm rejects an unsupported class", {
  expect_error(.pwm_to_ppm("not a matrix"), "Cannot convert")
})

########################################################################
# .pwm_to_ppm: TFBSTools S4 classes
########################################################################

test_that(".pwm_to_ppm handles a PFMatrix of counts", {
  skip_if_not_installed("TFBSTools")
  ppm <- .pwm_to_ppm(mk_pfm())
  expect_equal(unname(colSums(ppm)), rep(1, 4))
  expect_equal(unname(ppm["A", 1]), 40 / 70)
})

test_that(".pwm_to_ppm converts PWMatrix log-odds via 2^x * bg", {
  skip_if_not_installed("TFBSTools")
  pwm <- TFBSTools::toPWM(mk_pfm())

  ppm <- .pwm_to_ppm(pwm)

  lo <- pwm@profileMatrix[c("A", "C", "G", "T"), , drop = FALSE]
  expected <- 2^lo * pwm@bg[rownames(lo)]
  expected <- sweep(expected, 2, colSums(expected), "/")

  expect_equal(ppm, expected)
  expect_equal(unname(colSums(ppm)), rep(1, ncol(ppm)))
  expect_true(all(ppm >= 0))
})

test_that(".pwm_to_ppm on log-odds differs from naive column normalization", {
  skip_if_not_installed("TFBSTools")
  # Regression guard: ggseqlogo normalizes with x / colSums(x), which is wrong
  # for log-odds because negative column sums flip signs.
  pwm <- TFBSTools::toPWM(TFBSTools::PFMatrix(
    ID = "MA0002", name = "SHARP",
    profileMatrix = matrix(
      c(97, 1, 1, 1,
         1, 97, 1, 1,
         1, 1, 97, 1,
         1, 1, 1, 97),
      nrow = 4L, byrow = TRUE,
      dimnames = list(c("A", "C", "G", "T"), NULL)
    )
  ))
  lo <- pwm@profileMatrix
  naive <- sweep(lo, 2, colSums(lo), "/")
  correct <- .pwm_to_ppm(pwm)

  expect_true(any(naive < 0))
  expect_true(all(correct >= 0))
  expect_false(isTRUE(all.equal(unname(correct), unname(naive))))
})

test_that(".pwm_to_ppm handles an ICMatrix", {
  skip_if_not_installed("TFBSTools")
  icm <- TFBSTools::toICM(mk_pfm())
  ppm <- .pwm_to_ppm(icm)
  expect_equal(unname(colSums(ppm)), rep(1, ncol(ppm)))
  expect_true(all(ppm >= 0))
})

########################################################################
# .reverse_complement_ppm
########################################################################

test_that(".reverse_complement_ppm complements and reverses", {
  ppm <- matrix(
    c(1, 0, 0,
      0, 1, 0,
      0, 0, 1,
      0, 0, 0),
    nrow = 4L, byrow = TRUE,
    dimnames = list(c("A", "C", "G", "T"), NULL)
  )
  rc <- .reverse_complement_ppm(ppm)
  expect_equal(rownames(rc), c("A", "C", "G", "T"))
  # Forward reads A C G; reverse complement reads C G T.
  expect_equal(unname(rc["C", ]), c(1, 0, 0))
  expect_equal(unname(rc["G", ]), c(0, 1, 0))
  expect_equal(unname(rc["T", ]), c(0, 0, 1))
})

test_that(".reverse_complement_ppm is an involution", {
  set.seed(42)
  ppm <- matrix(
    runif(20), nrow = 4L,
    dimnames = list(c("A", "C", "G", "T"), NULL)
  )
  ppm <- sweep(ppm, 2, colSums(ppm), "/")
  expect_equal(.reverse_complement_ppm(.reverse_complement_ppm(ppm)), ppm)
})

########################################################################
# .motif_ppm_list
########################################################################

test_that(".motif_ppm_list uses list names and converts each entry", {
  out <- .motif_ppm_list(list(GATA1 = mk_ppm(), TAL1 = mk_ppm()))
  expect_equal(names(out), c("GATA1", "TAL1"))
  expect_equal(unname(colSums(out[["GATA1"]])), rep(1, 3))
})

test_that(".motif_ppm_list falls back to the name slot for unnamed lists", {
  skip_if_not_installed("TFBSTools")
  out <- .motif_ppm_list(list(mk_pfm("M1", "FOXA1"), mk_pfm("M2", "SOX2")))
  expect_equal(names(out), c("FOXA1", "SOX2"))
})

test_that(".motif_ppm_list suffixes duplicate names", {
  out <- .motif_ppm_list(list(GATA1 = mk_ppm(), GATA1 = mk_ppm()))
  expect_equal(names(out), c("GATA1_1", "GATA1_2"))
})

test_that(".motif_ppm_list subsets by motifs with grep semantics", {
  lst <- list(CEBPA_1 = mk_ppm(), CEBPB_2 = mk_ppm(), GATA1_3 = mk_ppm())
  expect_equal(
    names(.motif_ppm_list(lst, motifs = "CEBP")),
    c("CEBPA_1", "CEBPB_2")
  )
  expect_equal(names(.motif_ppm_list(lst, motifs = "gata")), "GATA1_3")
})

test_that(".motif_ppm_list errors on an unmatched motif name", {
  expect_error(
    .motif_ppm_list(list(GATA1 = mk_ppm()), motifs = "ghost"),
    "ghost"
  )
})

test_that(".motif_ppm_list errors on empty input", {
  expect_error(.motif_ppm_list(list()), "No motif profiles")
})

test_that(".motif_ppm_list applies reverse_complement to every entry", {
  ppm <- matrix(
    c(1, 0, 0, 0,
      0, 1, 0, 0,
      0, 0, 1, 0,
      0, 0, 0, 1),
    nrow = 4L, byrow = TRUE,
    dimnames = list(c("A", "C", "G", "T"), NULL)
  )
  out <- .motif_ppm_list(list(X = ppm), reverse_complement = TRUE)
  expect_equal(out[["X"]], .reverse_complement_ppm(ppm))
})

########################################################################
# plot_motif_logo
########################################################################

test_that("plot_motif_logo returns a ggplot for a plain matrix", {
  skip_if_not_installed("ggseqlogo")
  expect_s3_class(plot_motif_logo(mk_ppm()), "ggplot")
})

test_that("plot_motif_logo accepts method = probability", {
  skip_if_not_installed("ggseqlogo")
  expect_s3_class(plot_motif_logo(mk_ppm(), method = "probability"), "ggplot")
})

test_that("plot_motif_logo returns a ggplot for a PWMatrix", {
  skip_if_not_installed("ggseqlogo")
  skip_if_not_installed("TFBSTools")
  expect_s3_class(plot_motif_logo(TFBSTools::toPWM(mk_pfm())), "ggplot")
})

test_that("plot_motif_logo rejects motifs for single-motif input", {
  skip_if_not_installed("ggseqlogo")
  expect_error(plot_motif_logo(mk_ppm(), motifs = "GATA1"), "single motif")
})

test_that("plot_motif_logo facets a named list of motifs", {
  skip_if_not_installed("ggseqlogo")
  p <- plot_motif_logo(list(GATA1 = mk_ppm(), TAL1 = mk_ppm()))
  expect_s3_class(p, "ggplot")
  expect_setequal(
    logo_groups(p),
    c("GATA1", "TAL1")
  )
})

test_that("plot_motif_logo subsets a list by motifs", {
  skip_if_not_installed("ggseqlogo")
  p <- plot_motif_logo(
    list(CEBPA_1 = mk_ppm(), CEBPB_2 = mk_ppm(), GATA1_3 = mk_ppm()),
    motifs = "CEBP"
  )
  expect_setequal(
    logo_groups(p),
    c("CEBPA_1", "CEBPB_2")
  )
})

test_that("plot_motif_logo handles a PWMatrixList", {
  skip_if_not_installed("ggseqlogo")
  skip_if_not_installed("TFBSTools")
  pl <- TFBSTools::PWMatrixList(
    FOXA1 = TFBSTools::toPWM(mk_pfm("M1", "FOXA1")),
    SOX2  = TFBSTools::toPWM(mk_pfm("M2", "SOX2"))
  )
  p <- plot_motif_logo(pl)
  expect_s3_class(p, "ggplot")
  expect_setequal(
    logo_groups(p), c("FOXA1", "SOX2"))
})

test_that("plot_motif_logo resolves motifs from a project annotation", {
  skip_if_not_installed("ggseqlogo")
  proj <- create_test_project_with_peaks()
  proj$peak_annotations$Motif <- list(
    name = "Motif", type = "motif",
    pwms = list(GATA1_1 = mk_ppm(), TAL1_2 = mk_ppm())
  )

  p <- plot_motif_logo(proj)
  expect_s3_class(p, "ggplot")
  expect_setequal(
    logo_groups(p),
    c("GATA1_1", "TAL1_2")
  )

  p2 <- plot_motif_logo(proj, motifs = "gata")
  expect_setequal(logo_groups(p2), "GATA1_1")
})

test_that("plot_motif_logo errors on an unknown motif name", {
  skip_if_not_installed("ggseqlogo")
  proj <- create_test_project_with_peaks()
  proj$peak_annotations$Motif <- list(
    name = "Motif", type = "motif", pwms = list(GATA1_1 = mk_ppm())
  )
  expect_error(plot_motif_logo(proj, motifs = "ghost"), "ghost")
})

test_that("plot_motif_logo errors when no annotation carries profiles", {
  skip_if_not_installed("ggseqlogo")
  proj <- create_test_project_with_peaks()
  expect_error(plot_motif_logo(proj), "add_motif_annotations")
})

test_that("plot_motif_logo errors when the annotation is ambiguous", {
  skip_if_not_installed("ggseqlogo")
  proj <- create_test_project_with_peaks()
  proj$peak_annotations$First  <- list(name = "First",  pwms = list(A = mk_ppm()))
  proj$peak_annotations$Second <- list(name = "Second", pwms = list(A = mk_ppm()))
  expect_error(plot_motif_logo(proj), "First, Second")
})

test_that("plot_motif_logo honors an explicit annotation name", {
  skip_if_not_installed("ggseqlogo")
  proj <- create_test_project_with_peaks()
  proj$peak_annotations$First  <- list(name = "First",  pwms = list(A1 = mk_ppm()))
  proj$peak_annotations$Second <- list(name = "Second", pwms = list(B2 = mk_ppm()))
  p <- plot_motif_logo(proj, name = "Second")
  expect_setequal(
    logo_groups(p), "B2")
})
