# Copyright 2025 MarchRProjects contributors
#
# Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
# https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
# <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
# option. This file may not be copied, modified, or distributed
# except according to those terms.

########################################################################
# Internal helpers
########################################################################

test_that(".assign_by_labels splits cells by sample label", {
  cells <- paste0("cell_", 1:100)
  labels <- rep(c("S1", "S2", "S3"), length.out = 100)
  names(labels) <- cells

  reps <- MarchR:::.assign_by_labels(
    cell_names = cells,
    sample_labels = labels,
    min_cells = 20,
    min_replicates = 2
  )

  expect_type(reps, "list")
  expect_true(length(reps) >= 2)
  # All returned cells should be from the input

  all_rep_cells <- unlist(reps)
  expect_true(all(all_rep_cells %in% cells))
})

test_that(".assign_by_labels redistributes when no sample meets min_cells", {
  cells <- paste0("cell_", 1:60)
  # 6 samples with 10 cells each — none meet min_cells = 20
  labels <- rep(paste0("S", 1:6), each = 10)
  names(labels) <- cells

  reps <- MarchR:::.assign_by_labels(
    cell_names = cells,
    sample_labels = labels,
    min_cells = 20,
    min_replicates = 3
  )

  expect_true(length(reps) >= 3)
  # All cells should be assigned
  expect_equal(sort(unlist(reps)), sort(cells))
})

test_that(".least_overlap_cells returns correct structure", {
  cells <- paste0("cell_", 1:100)

  reps <- MarchR:::.least_overlap_cells(
    cell_names = cells,
    n = 3,
    n_sample = 40,
    replace = FALSE
  )

  expect_type(reps, "list")
  expect_equal(length(reps), 3)
  # Each replicate should have exactly n_sample cells

  expect_true(all(vapply(reps, length, integer(1)) == 40))
  # All cells should come from input
  expect_true(all(unlist(reps) %in% cells))
})

test_that(".least_overlap_cells works with replacement", {
  cells <- paste0("cell_", 1:10)

  reps <- MarchR:::.least_overlap_cells(
    cell_names = cells,
    n = 2,
    n_sample = 40,
    replace = TRUE
  )

  expect_equal(length(reps), 2)
  # With replacement, assignment matrix deduplicates indices so each rep

  # has <= n_sample unique cells from the input
  expect_true(all(vapply(reps, function(r) length(r) > 0, logical(1))))
  expect_true(all(unique(unlist(reps)) %in% cells))
})

########################################################################
# add_group_coverages.default tests
########################################################################

test_that("add_group_coverages.default returns correct structure", {
  groups <- setNames(
    rep(c("A", "B"), each = 50),
    paste0("cell_", 1:100)
  )
  labels <- setNames(
    rep(c("S1", "S2"), length.out = 100),
    paste0("cell_", 1:100)
  )

  result <- add_group_coverages(
    groups,
    sample_labels = labels,
    verbose = FALSE
  )

  expect_type(result, "list")
  expect_true(all(c("A", "B") %in% names(result)))

  # Each group should have named replicates
  for (grp in names(result)) {
    reps <- result[[grp]]
    expect_type(reps, "list")
    expect_true(all(grepl("^Rep", names(reps))))
    # All cells should belong to that group
    expect_true(all(unlist(reps) %in% names(groups[groups == grp])))
  }
})

test_that("add_group_coverages.default errors without named vector", {
  groups <- rep("A", 10)
  expect_error(add_group_coverages(groups), "named vector")
})

test_that("add_group_coverages.default respects min/max replicates", {
  groups <- setNames(
    rep("A", 200),
    paste0("cell_", 1:200)
  )

  result <- add_group_coverages(
    groups,
    min_replicates = 3L,
    max_replicates = 3L,
    min_cells = 40L,
    use_labels = FALSE,
    verbose = FALSE
  )

  expect_equal(length(result[["A"]]), 3)
})

test_that("add_group_coverages.default caps replicates at max_cells", {
  groups <- setNames(
    rep("A", 1000),
    paste0("cell_", 1:1000)
  )

  result <- add_group_coverages(
    groups,
    max_cells = 100L,
    use_labels = FALSE,
    verbose = FALSE
  )

  for (rep_cells in result[["A"]]) {
    expect_true(length(rep_cells) <= 100)
  }
})

test_that("add_group_coverages.default is reproducible with same seed", {
  groups <- setNames(
    rep(c("A", "B"), each = 50),
    paste0("cell_", 1:100)
  )

  r1 <- add_group_coverages(groups, seed = 42L, use_labels = FALSE, verbose = FALSE)
  r2 <- add_group_coverages(groups, seed = 42L, use_labels = FALSE, verbose = FALSE)

  expect_equal(r1, r2)
})

test_that("add_group_coverages.default without labels", {
  groups <- setNames(
    rep("A", 100),
    paste0("cell_", 1:100)
  )

  result <- add_group_coverages(
    groups,
    use_labels = FALSE,
    verbose = FALSE
  )

  expect_type(result, "list")
  expect_true("A" %in% names(result))
  expect_true(length(result[["A"]]) >= 2)
})

test_that("add_group_coverages.default handles few-cell groups", {
  # Only 10 cells — should trigger with-replacement strategy
  groups <- setNames(
    rep("tiny", 10),
    paste0("cell_", 1:10)
  )

  result <- add_group_coverages(
    groups,
    min_cells = 40L,
    min_replicates = 2L,
    use_labels = FALSE,
    verbose = FALSE
  )

  expect_true("tiny" %in% names(result))
  reps <- result[["tiny"]]
  expect_true(length(reps) >= 2)
  # With replacement, replicates can have duplicates but cells must be from input
  expect_true(all(unique(unlist(reps)) %in% paste0("cell_", 1:10)))
})

test_that("add_group_coverages.default handles multiple groups", {
  groups <- setNames(
    rep(c("A", "B", "C"), each = 100),
    paste0("cell_", 1:300)
  )

  result <- add_group_coverages(
    groups,
    use_labels = FALSE,
    verbose = FALSE
  )

  expect_equal(sort(names(result)), c("A", "B", "C"))
})

########################################################################
# add_group_coverages.MarchRProject tests
########################################################################

# Helper: create a project with cluster metadata
create_gc_test_project <- function(n_cells = c(50, 50), n_clusters = 3) {
  proj <- MarchRProject()

  for (i in seq_along(n_cells)) {
    nc <- n_cells[i]
    mat <- matrix(runif(10 * nc), nrow = 10) %>%
      as("dgCMatrix") %>%
      as("IterableMatrix")
    rownames(mat) <- paste0("feat", seq_len(10))
    colnames(mat) <- paste0("cell", i, "_", seq_len(nc))
    proj <- add_matrix(proj, mat, "RNA", paste0("dataset", i))
  }

  # Add cluster metadata using the proper API
  all_cells <- unlist(
    lapply(names(proj$datasets), function(ds) cell_names(proj$datasets[[ds]])),
    use.names = FALSE
  )
  cluster_labels <- paste0("C", rep(seq_len(n_clusters), length.out = length(all_cells)))
  names(cluster_labels) <- all_cells
  proj <- add_cell_metadata_col(proj, cluster_labels, "clusters")

  proj
}

test_that("add_group_coverages.MarchRProject stores on project and returns project", {
  proj <- create_gc_test_project()

  proj2 <- add_group_coverages(
    proj,
    group_by = "clusters",
    use_labels = FALSE,
    verbose = FALSE
  )

  expect_s3_class(proj2, "MarchRProject")
  expect_true(!is.null(proj2$group_coverages))
  expect_true("clusters" %in% names(proj2$group_coverages))
})

test_that("add_group_coverages.MarchRProject default group_by is 'clusters'", {
  proj <- create_gc_test_project()

  proj2 <- add_group_coverages(
    proj,
    use_labels = FALSE,
    verbose = FALSE
  )

  expect_true("clusters" %in% names(proj2$group_coverages))
})

test_that("add_group_coverages.MarchRProject errors when column missing", {
  proj <- create_gc_test_project()

  expect_error(
    add_group_coverages(proj, group_by = "nonexistent", use_labels = FALSE, verbose = FALSE),
    "not found"
  )
})

test_that("add_group_coverages.MarchRProject accepts named vector input", {
  proj <- create_gc_test_project(n_cells = c(50, 50))

  # Build a named vector covering all cells
  all_cells <- unlist(
    lapply(names(proj$datasets), function(ds) cell_names(proj$datasets[[ds]])),
    use.names = FALSE
  )
  custom_groups <- setNames(
    rep(c("GroupX", "GroupY"), length.out = length(all_cells)),
    all_cells
  )

  proj2 <- add_group_coverages(
    proj,
    group_by = custom_groups,
    use_labels = FALSE,
    verbose = FALSE
  )

  expect_true("custom_groups" %in% names(proj2$group_coverages))
  expect_true(all(c("GroupX", "GroupY") %in% names(proj2$group_coverages[["custom_groups"]])))
})

test_that("add_group_coverages.MarchRProject errors when named vector misses cells", {
  proj <- create_gc_test_project(n_cells = c(50, 50))

  # Only provide labels for first dataset
  partial_cells <- cell_names(proj$datasets[["dataset1"]])
  partial_groups <- setNames(rep("A", length(partial_cells)), partial_cells)

  expect_error(
    add_group_coverages(proj, group_by = partial_groups, use_labels = FALSE, verbose = FALSE),
    "missing"
  )
})

test_that("add_group_coverages.MarchRProject warns and ignores extra cells in named vector", {
  proj <- create_gc_test_project(n_cells = c(50, 50))

  all_cells <- unlist(
    lapply(names(proj$datasets), function(ds) cell_names(proj$datasets[[ds]])),
    use.names = FALSE
  )
  # Add extra cells not in project
  extra_groups <- setNames(
    rep("A", length(all_cells) + 5),
    c(all_cells, paste0("extra_", 1:5))
  )

  expect_message(
    proj2 <- add_group_coverages(
      proj,
      group_by = extra_groups,
      use_labels = FALSE,
      verbose = TRUE
    ),
    "Ignoring"
  )

  expect_s3_class(proj2, "MarchRProject")
})

test_that("add_group_coverages.MarchRProject handles NAs in groups", {
  proj <- create_gc_test_project(n_cells = c(50, 50))

  all_cells <- unlist(
    lapply(names(proj$datasets), function(ds) cell_names(proj$datasets[[ds]])),
    use.names = FALSE
  )
  groups_with_na <- setNames(
    c(rep("A", 90), rep(NA, 10)),
    all_cells
  )

  expect_message(
    proj2 <- add_group_coverages(
      proj,
      group_by = groups_with_na,
      use_labels = FALSE,
      verbose = TRUE
    ),
    "Removing.*NA"
  )

  expect_true("custom_groups" %in% names(proj2$group_coverages))
})

test_that("add_group_coverages.MarchRProject works with single dataset", {
  proj <- create_gc_test_project(n_cells = c(100))

  proj2 <- add_group_coverages(
    proj,
    group_by = "clusters",
    use_labels = FALSE,
    verbose = FALSE
  )

  expect_true("clusters" %in% names(proj2$group_coverages))
  cov <- proj2$group_coverages[["clusters"]]
  expect_true(length(cov) >= 1)
})

########################################################################
# get_group_coverages tests
########################################################################

test_that("get_group_coverages auto-selects single grouping", {
  proj <- create_gc_test_project()
  proj <- add_group_coverages(proj, group_by = "clusters", use_labels = FALSE, verbose = FALSE)

  cov <- get_group_coverages(proj)
  expect_type(cov, "list")
})

test_that("get_group_coverages errors with multiple groupings and no group_by", {
  proj <- create_gc_test_project()
  proj <- add_group_coverages(proj, group_by = "clusters", use_labels = FALSE, verbose = FALSE)

  # Add a second grouping via named vector
  all_cells <- unlist(
    lapply(names(proj$datasets), function(ds) cell_names(proj$datasets[[ds]])),
    use.names = FALSE
  )
  custom <- setNames(rep("X", length(all_cells)), all_cells)
  proj <- add_group_coverages(proj, group_by = custom, use_labels = FALSE, verbose = FALSE)

  expect_error(get_group_coverages(proj), "Multiple")
})

test_that("get_group_coverages retrieves by name", {
  proj <- create_gc_test_project()
  proj <- add_group_coverages(proj, group_by = "clusters", use_labels = FALSE, verbose = FALSE)

  cov <- get_group_coverages(proj, group_by = "clusters")
  expect_type(cov, "list")
  expect_true(length(cov) >= 1)
})

test_that("get_group_coverages errors on nonexistent group", {
  proj <- create_gc_test_project()
  proj <- add_group_coverages(proj, group_by = "clusters", use_labels = FALSE, verbose = FALSE)

  expect_error(get_group_coverages(proj, group_by = "nonexistent"), "not found")
})

test_that("get_group_coverages returns NULL when no coverages exist", {
  proj <- create_gc_test_project()

  expect_message(result <- get_group_coverages(proj), "No group coverages")
  expect_null(result)
})
