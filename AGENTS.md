# Repository Guidelines

## Project Structure & Module Organization
MarchR is an R package bridging BPCells disk-backed data with domain logic. R-facing functions live under `R/` and follow the roxygen docs. C++20 implementations backing performance-sensitive code reside in `src/` and `src/cpp/…`, with `src/Makevars` pinning `clang++`. Tests are in `tests/testthat/`, including fixtures in `setup-*.R` and golden outputs under `_snaps/`. The `docs/` folder hosts the pkgdown site; contribute articles in `demo.Rmd` or new vignettes under `vignettes/` (create if needed).

## Build, Test, and Development Commands
- `R -q -e "devtools::load_all()"`: reload the package during iterative development.
- `R -q -e "devtools::test()"`: run the testthat suite defined in `tests/testthat`.
- `R CMD build .`: produce a tarball for release checks.
- `R CMD check MarchR_*.tar.gz`: run CRAN-style validation (warn-free before release).
- `R -q -e "pkgdown::build_site()"`: regenerate the reference site into `docs/`.

## Coding Style & Naming Conventions
R code follows tidyverse conventions: 2-space indent, `snake_case` functions, and S3 methods named `verb.Class`. Keep roxygen blocks accurate; run `devtools::document()` after editing exported APIs so NAMESPACE stays in sync. Prefer piping (`magrittr`) only where it clarifies flow. C++ files in `src/` use 4-space indentation, `std::span`, and must compile with the C++20 flags in `Makevars`. Guard new headers with pragma once and avoid printing from production code—use `Rcpp::Rcout` only for debug helpers.

## Testing Guidelines
Target meaningful coverage for new features; mirror existing `test-*.R` naming and group helper builders in `setup-*.R`. Snapshot updates in `_snaps/` require a paired explanation in your PR. For debugging individual tests, run `R -q -e "testthat::test_file('tests/testthat/test-foo.R')"`.

## Commit & Pull Request Guidelines
Commits use conventional prefixing seen in history (`feat([r] component): summary`, `fix([cpp] area): detail`). Keep subjects ≤72 chars and add concise body bullets when needed. PRs need a short overview, testing notes (e.g., "`devtools::test()`"), and references to GitHub issues. Include screenshots or log output when behaviour is user-visible, and confirm that documentation or pkgdown content is regenerated when APIs change.
