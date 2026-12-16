## Resubmission

This is a resubmission of cellucid, which was archived during the pretest of
version 0.9.7 because its check created `~/.cache/cellucid`. Thank you for
the report; the cause is fixed in 0.9.8, and nothing the package runs during
`R CMD check` writes outside R's temporary directory any more.

### What was wrong

Every viewer the package starts with a local web server (`cellucid_serve()`,
and `cellucid_view()` outside a notebook) published a small record for AI agent
apps on the same computer into a folder in the user's cache directory,
`~/.cache/cellucid/agents` on Linux (`~/Library/Caches/cellucid/agents` on
macOS), and created that folder when it was missing. The example of
`?cellucid_view` and the vignette "Viewing data from R" start such a viewer
(`cellucid_serve(..., port = 0L, serve_web_ui = FALSE)`), so running the
examples created `~/.cache/cellucid/agents`, and rebuilding the vignette wrote
into it again. The tests were not the cause: they already used a folder under
`tempdir()`.

### What changed

No agent record is written in the user's filespace unless the user turns
agent access on. A viewer now publishes its record only into a folder that already exists,
and never creates it. The folder is created only by `cellucid_mcp()`, the
local agent server a user registers with an agent app (for example
`claude mcp add cellucid -- Rscript -e "cellucid::cellucid_mcp()"`) in order
to connect that app to their viewers; starting it is the user's explicit
request, and deleting the folder turns agent access off again. No example,
vignette or test runs `cellucid_mcp()` outside `tempdir()`. The folder is
shared with the Python package of the same name, which reads and writes the
same records, so its location stays where both packages look rather than
under `tools::R_user_dir()`.

The web application the viewer shows is downloaded at first interactive use
into `tools::R_user_dir("cellucid", "cache")` and replaced as a whole when a
new build is published; `cellucid_clear_web_cache()` removes it. No example,
vignette or test downloads it: they serve without it or use a cache in
`tempdir()`.

### How it was verified

- `R CMD build` and `R CMD check --as-cran` were run from a scratch
  directory with `HOME` pointed at an empty directory and `XDG_CACHE_HOME`,
  `XDG_DATA_HOME`, `XDG_CONFIG_HOME` and `R_USER_*` unset. Afterwards the
  directory was still empty (`find "$HOME" -mindepth 1` printed nothing). The
  same run of the code before this fix left
  `$HOME/Library/Caches/cellucid/agents`.
- A new test, `tests/testthat/test-user-filespace.R`, runs every example
  (`\donttest` included), the vignettes' code and a viewer in a separate R
  process whose home directory is empty, and fails if anything is written
  there. Run against the code before this fix it fails, naming
  `Library/Caches/cellucid/agents`. It runs in our CI on Linux, macOS and
  Windows; it is skipped on CRAN because it runs the examples a second time.

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  Maintainer: 'Kemal Inecik <k.inecik@gmail.com>'

  New submission

## Test environments

- Local: macOS Tahoe 26.7.3 (aarch64), R 4.5.3, `R CMD check --as-cran`
  with an empty home directory (above)
- GitHub Actions (`.github/workflows/R-CMD-check.yaml`): ubuntu-latest on
  R 4.1, 4.2, 4.3, oldrel-1, release and devel with every suggested package
  that R can install (anndataR needs a newer R than 4.1 to oldrel-1, Rarr one
  newer than 4.1 and 4.2), and on R release with no suggested package and with
  SeuratObject 4.1.4;
  macos-latest and windows-latest on R 4.1 and release

There are no downstream dependencies.
