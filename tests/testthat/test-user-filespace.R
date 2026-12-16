# What R CMD check runs of this package writes nothing outside R's temporary
# directory: the CRAN Repository Policy allows no writing in the user's home
# filespace. The examples (\donttest included, as --as-cran runs them), the
# vignettes' code and a viewer started with its defaults run in a child R
# whose home and user folders (HOME; the XDG folders, R's user folders and
# CELLUCID_AGENTS_DIR unset; on Windows the profile folders) are an empty
# folder of this test's. Whatever they write there -- the agents folder, the
# web app's cache, any other user folder, on Linux and macOS alike -- fails
# the test, which names it.

# The help pages and vignettes as the suite loaded the package: the source
# tree under test_local() (loaded by pkgload, which the child loads it with
# too: `tree`), the installed package under R CMD check (`tree` NULL).
check_time_sources <- function() {
  path <- getNamespaceInfo("cellucid", "path")
  if (dir.exists(file.path(path, "man")) && dir.exists(file.path(path, "vignettes"))) {
    if (!isNamespaceLoaded("pkgload")) testthat::skip("the source tree is loaded without pkgload")
    return(list(
      tree = path,
      rd = tools::Rd_db(dir = path),
      vignettes = list.files(file.path(path, "vignettes"), "\\.Rmd$", full.names = TRUE)
    ))
  }
  list(
    tree = NULL,
    rd = tools::Rd_db("cellucid", lib.loc = dirname(path)),
    vignettes = list.files(file.path(path, "doc"), "\\.Rmd$", full.names = TRUE)
  )
}

test_that("examples, vignettes and a viewer write nothing in the user's home or user folders", {
  # It runs every example a second time, so not in CRAN's check; R-CMD-check.yaml
  # runs it on Linux, macOS and Windows, and test_local() here.
  testthat::skip_on_cran()
  testthat::skip_if_not_installed("knitr")
  sources <- check_time_sources()
  expect_gt(length(sources$rd), 0L)
  expect_gt(length(sources$vignettes), 0L)
  scratch <- tempfile("cellucid-filespace-")
  home <- file.path(scratch, "home")
  scripts <- file.path(scratch, "scripts")
  dir.create(home, recursive = TRUE)
  dir.create(scripts)
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)

  examples <- character()
  for (name in names(sources$rd)) {
    script <- file.path(scripts, sub("\\.Rd$", ".R", name))
    tools::Rd2ex(sources$rd[[name]], script, commentDontrun = TRUE, commentDonttest = FALSE)
    if (file.exists(script)) examples <- c(examples, script)
  }
  vignettes <- vapply(sources$vignettes, function(rmd) {
    knitr::purl(rmd, output = file.path(scripts, sub("\\.Rmd$", ".vignette.R", basename(rmd))), documentation = 0L, quiet = TRUE)
  }, "", USE.NAMES = FALSE)
  # The path CRAN's check took: a viewer with a server, started with its defaults.
  viewer <- file.path(scripts, "viewer.R")
  writeLines(c(
    "viewer <- cellucid_serve(NULL, embeddings = list(X_umap = matrix(c(0, 0, 1, 1), 2, 2, byrow = TRUE)),",
    "                         port = 0L, serve_web_ui = FALSE, quiet = TRUE)",
    "cellucid_stop(viewer)"
  ), viewer)
  # The child reads its paths as data (an RDS file named on its command line),
  # never as text written into its code: a Windows path's backslashes and a
  # name in the native encoding stay what they are.
  settings <- file.path(scratch, "run.rds")
  saveRDS(list(tree = sources$tree, work = file.path(scratch, "work"), scripts = c(examples, vignettes, viewer)), settings)
  run <- file.path(scratch, "run.R")
  writeLines(c(
    "settings <- readRDS(commandArgs(trailingOnly = TRUE)[[1L]])",
    "if (is.null(settings$tree)) library(cellucid) else",
    "  pkgload::load_all(settings$tree, quiet = TRUE, helpers = FALSE, export_all = FALSE)",
    "options(warn = 1)",
    "dir.create(settings$work)",
    "setwd(settings$work)",
    "for (script in settings$scripts) {",
    "  message('running ', basename(script))",
    "  source(script, local = new.env(parent = globalenv()))",
    "}"
  ), run)

  user_folders <- c("XDG_CACHE_HOME", "XDG_DATA_HOME", "XDG_CONFIG_HOME", "XDG_STATE_HOME",
                    "R_USER_CACHE_DIR", "R_USER_DATA_DIR", "R_USER_CONFIG_DIR", "CELLUCID_AGENTS_DIR")
  homes <- c(HOME = home, USERPROFILE = home, R_USER = home,
             LOCALAPPDATA = file.path(home, "AppData", "Local"), APPDATA = file.path(home, "AppData", "Roaming"),
             R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  previous <- Sys.getenv(c(user_folders, names(homes)), unset = NA)
  on.exit({
    for (name in names(previous)) {
      if (is.na(previous[[name]])) Sys.unsetenv(name) else do.call(Sys.setenv, as.list(previous[name]))
    }
  }, add = TRUE, after = FALSE)
  Sys.unsetenv(user_folders)
  do.call(Sys.setenv, as.list(homes))
  output <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(run), shQuote(settings)), stdout = TRUE, stderr = TRUE))
  status <- attr(output, "status")

  expect_true(is.null(status) || identical(status, 0L), info = paste(output, collapse = "\n"))
  expect_true(any(grepl("running viewer.R", output, fixed = TRUE)), info = paste(output, collapse = "\n"))
  left <- list.files(home, all.files = TRUE, recursive = TRUE, include.dirs = TRUE, no.. = TRUE)
  expect_identical(left, character(), info = "written in the user's home or user folders at check time")
})
