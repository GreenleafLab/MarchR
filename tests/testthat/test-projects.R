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
