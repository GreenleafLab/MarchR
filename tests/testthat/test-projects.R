# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

test_that("Creating a project works", {
  expect_true(!is.null(demo_project$project_attr))
})

# test_that("Creating a test project with a genome works", {
#   expect_true(!is.null(demo_project_with_genome$project_attr))
#   genome <- demo_project_with_genome$genome
#   # Check for gene annotations
#   expect_true(!is.null(genome$annotations[['transcripts']]))
#   # Check chromosome size
#   expect_true(is(genome$chromosome_size, 'data.frame'))
#   # Check blacklist
#   expect_true(!is.null(genome$annotations[['blacklist']]))
# })

########################################################################
# peak_annotations slot
########################################################################

test_that("MarchRProject() initializes empty peak_annotations", {
  proj <- MarchRProject(dir = tempdir())
  expect_true("peak_annotations" %in% names(proj))
  expect_equal(proj$peak_annotations, list())
})

test_that("validate_MarchRProject accepts a populated peak_annotations list", {
  proj <- MarchRProject(dir = tempdir())
  proj$peak_annotations[["Test"]] <- list(name = "Test", type = "regions")
  expect_silent(validate_MarchRProject(proj))
})

test_that("validate_MarchRProject rejects a non-list peak_annotations", {
  proj <- MarchRProject(dir = tempdir())
  proj$peak_annotations <- "not a list"
  expect_error(validate_MarchRProject(proj), "list")
})

########################################################################
# background_peaks slot
########################################################################

test_that("MarchRProject() initializes background_peaks as NULL", {
  proj <- MarchRProject(dir = tempdir())
  expect_true("background_peaks" %in% names(proj))
  expect_null(proj$background_peaks)
})

test_that("validate_MarchRProject accepts NULL or matrix background_peaks", {
  proj <- MarchRProject(dir = tempdir())
  expect_silent(validate_MarchRProject(proj))
  proj$background_peaks <- matrix(integer(0), nrow = 0, ncol = 0)
  expect_silent(validate_MarchRProject(proj))
})

test_that("validate_MarchRProject rejects non-matrix non-NULL background_peaks", {
  proj <- MarchRProject(dir = tempdir())
  proj$background_peaks <- "not a matrix"
  expect_error(validate_MarchRProject(proj), "matrix")
})

########################################################################
# kmer_bias slot
########################################################################

test_that("MarchRProject initializes kmer_bias as empty list", {
  proj <- MarchRProject()
  expect_true("kmer_bias" %in% names(proj))
  expect_type(proj$kmer_bias, "list")
  expect_length(proj$kmer_bias, 0)
})

test_that("validate_MarchRProject accepts named kmer_bias entries", {
  proj <- MarchRProject()
  proj$kmer_bias[["clusters"]] <- list(
    observed = matrix(0, 4, 1, dimnames = list(c("A", "C", "G", "T"), "g.r")),
    expected = setNames(rep(1, 4), c("A", "C", "G", "T")),
    k = 1L
  )
  expect_no_error(validate_MarchRProject(proj))
})

test_that("validate_MarchRProject rejects non-list kmer_bias", {
  proj <- MarchRProject(dir = tempdir())
  proj$kmer_bias <- "not a list"
  expect_error(validate_MarchRProject(proj), "list")
})
