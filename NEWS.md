# brainflowprobes 1.21.2

SIGNIFICANT USER-VISIBLE CHANGES

* `brainflowprobes` now uses `cli` and `rlang` for its error, warning, and other
messages, following the tidyverse style, as done in `biocthis` for
<https://github.com/lcolladotor/biocthis/issues/47>.

# brainflowprobes 1.21.1

MINOR IMPROVEMENTS

* Updated the GitHub Actions workflow with `biocthis::use_bioc_github_action()`
from `biocthis` version 1.25.24, keeping the lines specific to `brainflowprobes`.
* Added the R-universe GitHub Actions workflow with
`biocthis::use_bioc_runiverse_action()`. It runs the same build, check, and
`BiocCheck` steps that R-universe runs for Bioconductor packages. The `README`
now has a badge for the results of this workflow.
* The `URL` field of `DESCRIPTION` and `_pkgdown.yml` now include the URL of
the documentation website, as `pkgdown::check_pkgdown()` requires. `BugReports`
and the links to the Bioconductor support site now use the
`https://support.bioconductor.org/tag/brainflowprobes` format.

# brainflowprobes 1.1.1

SIGNIFICANT USER-VISIBLE CHANGES

* Documentation website is now available at
http://LieberInstitute.github.io/brainflowprobes/. It gets updated with every
commit on the master branch (bioc-devel) using GitHub Actions and pkgdown.

# brainflowprobes 0.99.7

* Functions now use the data provided by `GenomicState::GenomicStateHub()`.
* Removed data/gs.rda and data/genes.rda using BFG from 
https://rtyley.github.io/bfg-repo-cleaner/.

# brainflowprobes 0.99.5

NEW FEATURES

* Added a `NEWS.md` file for describing changes across versions.
* Added the `OUTDIR` argument to `check_pdf()` and related functions. Updated
the documentation to reflect this change and also renamed the `PATH` argument
in `region_info()` to `OUTDIR` and changed the default from `'.'` to
`tempdir()` for consistency across functions. This resolves the task suggested
by @Liubuntu at https://github.com/Bioconductor/Contributions/issues/1191#issuecomment-530115005.

# brainflowprobes 0.99.3

NEW FEATURES

* Created three utility functions: `check_pdf()`, `get_nearest_annotation()`
and `get_region_cov()` and resolved other tasks suggested by
@Liubuntu at https://github.com/Bioconductor/Contributions/issues/1191#issuecomment-522762540
during the Bioconductor submission process.

# brainflowprobes 0.99.0

NEW FEATURES

* Created the `four_panels()`, `region_info()` and `plot_coverage()` functions.
* My first R/Bioconductor package! ^^
