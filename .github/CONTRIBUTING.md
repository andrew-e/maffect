# Contributing to maffect

Thank you for helping. Bug reports, plots that look wrong on your data,
suggestions and pull requests are all welcome.

## Reporting a problem or asking for help

Open an issue at <https://github.com/andrew-e/maffect/issues>. Please include:

* the call you made and the message, warning or error it gave;
* the output of `sessionInfo()`;
* where possible, a small example that shows the problem. Summary statistics
  rarely need to be shared: `simulate_gwas()` or a few rows with the same
  column names usually reproduce it. If a plot looks wrong, attach the image.

For a format that `standardise_sumstats()` does not recognise, the file's
header line and the name of the program that wrote it are enough.

## Proposing a change

For anything beyond a small fix, please open an issue first so we can agree on
the approach.

1. Fork the repository and create a branch from `main`.
2. Make the change. Follow the style of the surrounding code, and document
   exported functions with roxygen2 comments (run `devtools::document()`).
3. Add or update tests in `tests/testthat/` (testthat edition 3).
4. Check that `devtools::check()` passes with no errors, warnings or notes.
5. Add a line to `NEWS.md` under the development version.
6. Open a pull request describing what changed and why.

Changes to how plots look are easiest to review with before and after images
in the pull request.

## Code of conduct

Please note that this project is released with a
[Contributor Code of Conduct](../CODE_OF_CONDUCT.md). By participating in this
project you agree to abide by its terms.
