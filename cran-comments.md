# CRAN submission comments

## Resubmission

This is a resubmission of polycdcat 0.5.0, which the automatic pretest returned
with 1 NOTE on both flavours. Exactly two things changed:

1. `inst/CITATION` no longer calls `utils::packageDescription()`. That call
   fails while the package is only being checked and not yet installed, which
   produced "Problems when reading CITATION file: no package 'polycdcat' was
   found". The file now uses the `meta` object that
   `utils::readCitationFile()` supplies, so `citation("polycdcat")` works in
   both situations.

2. The `Description` field was rewritten in plain words so that the incoming
   spell check (`aspell`, en_US + en_GB) reports no unknown words. The previous
   text listed method acronyms and author names; those now appear only in the
   help pages, where each one is defined.

No R code, no examples, no tests and no vignettes changed. All checks below
were re-run on 0.5.1.

## Package

- **Name**: polycdcat
- **Version**: 0.5.1
- **Submission type**: new package (second attempt after the pretest)
- **License**: GPL-3

## R CMD check results

Local check (Windows 11 x64, R 4.5.2, `--as-cran` with `--run-donttest`):

```
Status: OK

0 errors | 0 warnings | 0 notes
```

The local `--as-cran` run cannot reach CRAN from this machine (offline), so the
`CRAN incoming feasibility` and `future file timestamps` steps are skipped here;
everything the package itself controls (code, documentation, examples,
`\donttest` examples, vignettes, tests, spelling, ASCII-only sources) passes.

`_R_CHECK_DONTTEST_EXAMPLES_=true` was set, so all `\donttest{}` examples are
executed as well, not just the fast ones.

win-builder was not used; the package was instead checked on CRAN-like platforms
through GitHub Actions (see "Test environments" below). That covers Windows and
Linux on R-release, R-oldrel-1 and R-devel, all with `--as-cran` and
`_R_CHECK_DONTTEST_EXAMPLES_=true`.

CI record: <https://github.com/LiJunjie20261210/polycdcat/actions/runs/48621007609>

## Test environments

| Platform | R version | Result |
|---|---|---|
| Local: Windows 11 x64 | 4.5.2 | OK (0/0/0) |
| GitHub Actions: Windows | release | OK |
| GitHub Actions: Ubuntu | release | OK |
| GitHub Actions: Ubuntu | oldrel-1 | OK |
| GitHub Actions: Ubuntu | devel | OK |

## Package contents

- 114 exported functions in four independent modules (`p01_`, `n01_`, `ppoly_`,
  `npoly_`); a module-boundary checker (`tools/check-modules.R`) runs as part of
  the test suite and fails if one module references another.
- 133 Rd pages, 4 vignettes, 2 588 unit-test assertions in 46 test files.
- Source files are pure ASCII; `Language: en-US` and `inst/WORDLIST` are
  provided, and `spelling::spell_check_package()` returns no words.
- No compiled code, no `data/`, no `inst/extdata`.

## Dependencies

- `Imports`: `GDINA` (>= 2.9.4), `stats`. `GDINA` is used for the attribute
  pattern table, for simulating responses and for fitting sequential models; it
  is a hard requirement because most examples and all generators need it.
- `Suggests`: `cdmTools`, `knitr`, `rmarkdown`, `testthat` (>= 3.0.0).
  `cdmTools` is used by one optional function (`n01_gnpc_fit()`) and by the
  tests that exercise it. Those tests are guarded with
  `testthat::skip_if_not_installed("cdmTools")`, and the function itself raises
  an informative error if the package is absent, so `cdmTools` is genuinely
  optional.

## Examples and check time

`R CMD check --as-cran` takes about 5 minutes locally. The slower examples
(short CAT runs with a few hundred simulated examinees, and one GDINA fit) are
inside `\donttest{}`; the examples that run by default finish in under a minute
in total. No example writes to the working directory, touches the network, or
requires a display.

## Note on the package name

The name `polycdcat` was chosen deliberately. This package is **not** related to
the existing CRAN package `cdcat`; the two have separate code bases, separate
maintainers' code paths and no shared history. The prefix `polycdcat` reflects
the focus on polytomously scored items.

## Source code and bug reports

The complete source is publicly available at

- <https://github.com/LiJunjie20261210/polycdcat>

`URL` and `BugReports` in `DESCRIPTION` point there, and the repository carries
the full Git history as well as the research scripts and notes behind the
vignettes. Those scripts and notes are deliberately **not** part of the package
tarball (they are listed in `.Rbuildignore`); the tarball contains only the
package itself.

## Downstream dependencies

There are currently no downstream dependencies for this package (new
submission).

## Self-checks performed

| Check | Result |
|---|---|
| `R CMD check --as-cran`, `_R_CHECK_DONTTEST_EXAMPLES_=true` | 0 errors, 0 warnings, 0 notes |
| `R CMD check` on the built tarball | Status: OK |
| `testthat` suite | 2 588 assertions, 0 failures |
| `spelling::spell_check_package()` | no words flagged |
| Non-ASCII characters in `R/`, `man/`, `vignettes/`, `inst/` | none |
| All 131 Rd examples executed, including `\donttest{}` | no failures |
| Vignettes rebuilt from source | 4 of 4 succeed |
| Module isolation check | passes |
