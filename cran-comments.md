## Resubmission

This is a resubmission of `cellucid`. Version 0.9.8 was not accepted because the
overall check time on Windows was 19 minutes, more than the 10 allowed, mostly
from checking the tests (14 minutes). Thank you for the report and for the
suggestions. Version 0.9.9 was not submitted; `NEWS.md` has its changes too.

### What changed

As suggested, the less important tests now run only where an environment
variable is set that is not set on CRAN: `tests/testthat.R` runs every test
file when `NOT_CRAN` is `"true"` (as our CI and `devtools` set it) and
otherwise a short set of 11 files, listed in `tests/testthat/sets.R`. That set
keeps what a check on CRAN's machines can tell us that ours cannot: that on
each platform and R version the package writes a store from every kind of
object and reads it back, serves and answers over a local port and without
one, reads a session file, handles text in a session that is not UTF-8, and
computes the exact numbers of the shared conformance fixtures. It needs no
Python, no network and no other repository, uses at most two cores, and
writes only below `tempdir()`. The first line of `testthat.Rout` says which
set ran. Every test still runs in our CI on Linux, macOS and Windows, and one
CI job on Windows checks the package exactly as CRAN does and fails when its
tests take longer than three minutes.

The Description no longer uses the word "kernel's", flagged as a possibly
misspelled word. "Cellucid" (the viewer's name) and "embeddings" (a term of
the field) are spelled as intended.

### Check times

On our Linux server, with every suggested package installed:

- the tests: 27 s, against 294 s for 0.9.8 on the same machine;
- the whole `R CMD check --as-cran`: 128 s, against 393 s for 0.9.8.

0.9.8's tests took 2.9 times as long on CRAN's Windows machine as on this
server, so we expect about 80 s for the tests there and about 6.5 minutes for
the whole check.

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  Maintainer: 'Kemal Inecik <k.inecik@gmail.com>'

  New submission

## Test environments

- Local: Ubuntu 26.04 in a container on Rocky Linux 10 (x86_64, AMD EPYC 9745),
  R 4.5.3, `R CMD check --as-cran`
  without `NOT_CRAN` (the tests CRAN runs) and with `NOT_CRAN=true` (every test)
- GitHub Actions (`.github/workflows/R-CMD-check.yaml`), every test: ubuntu-latest on
  R 4.1, 4.2, 4.3, oldrel-1, release and devel with every suggested package
  that R can install (anndataR needs a newer R than 4.1 to oldrel-1, Rarr one
  newer than 4.1 and 4.2), and on R release with no suggested package and with
  SeuratObject 4.1.4; macos-latest and windows-latest on R 4.1 and release
- GitHub Actions, the check as CRAN runs it: windows-latest, R release

There are no downstream dependencies.
