## Submission

This is a new submission.

## Test environments

* macOS Tahoe 26.7.3 (aarch64), R 4.5.3: `R CMD check --as-cran`, including the
  PDF manual (TinyTeX) and the `\donttest` examples
* win-builder: Windows Server 2022 x64, R-devel (2026-12-09 r91045 ucrt) and
  R 4.6.2

## R CMD check results

0 errors | 0 warnings | 1 note

* NOTE: "New submission". The maintainer is Andrew Elmore.

## Notes for the reviewer

* Nothing in the examples, tests or vignette needs the network. `ld_proxy()` and
  `region_plot(ld = "ldlink")` query the LDlink web service (https://ldlink.nih.gov),
  which needs a personal token; their tests use saved responses, and the test
  and the examples that call the service are skipped on CRAN or unless
  `LDLINK_TOKEN` is set.
* The bundled gene tables (`genes_grch37`, `genes_grch38`; Ensembl, 0.4 MB) are
  built by `data-raw/genes.R` in the GitHub repository.
* `simulate_gwas()` takes a `seed` argument (default 42) so that the example
  data are the same in every example and in the vignette. It restores the
  caller's random number generator state on exit, and `seed = NULL` uses the
  current state instead.
