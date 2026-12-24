# Where the repository is, and what must be in it.
#
# Two layouts run this suite, and they are told apart by which one matches
# rather than by probing for one file that might simply have been deleted:
#
#   testthat::test_local()    tests/testthat/../.. is the git checkout.
#   R CMD check <tarball>     tests/testthat/../.. is <package>.Rcheck, and
#                             the unpacked sources are one level further down,
#                             in 00_pkg_src/cellucid.
#
# Resolving the root wrongly is not a visible failure: it makes every
# path-based assertion in test-current-contract.R disappear instead. Under
# R CMD check a root taken to be the .Rcheck directory holds none of
# DESCRIPTION, NEWS.md, README.md, NAMESPACE, man/ or R/, and every assertion
# about the release identity would stop running while the suite stays green.
# An unrecognized layout is therefore an error here, never a quiet skip.
#
# The checkout holds every file. The tarball holds only what .Rbuildignore did
# not strip, so the pages that carry release and continuous-integration policy
# are genuinely absent there. Which of the two a path belongs to is declared in
# cellucid_required_paths() and asserted in both directions, so a deleted file
# fails by name instead of turning its assertions into no-ops.

cellucid_test_layout <- function() {
  base <- normalizePath(
    file.path(testthat::test_path(), "..", ".."),
    winslash = "/",
    mustWork = TRUE
  )
  if (file.exists(file.path(base, ".Rbuildignore"))) {
    return(list(root = base, checkout = TRUE))
  }
  unpacked <- file.path(base, "00_pkg_src", "cellucid")
  if (file.exists(file.path(unpacked, "DESCRIPTION"))) {
    return(list(
      root = normalizePath(unpacked, winslash = "/", mustWork = TRUE),
      checkout = FALSE
    ))
  }
  stop(
    "The cellucid test suite does not recognize this layout: it expects ",
    "either a git checkout, marked by an .Rbuildignore beside DESCRIPTION, ",
    "or an R CMD check directory holding 00_pkg_src/cellucid/DESCRIPTION, ",
    "and found neither under ",
    base,
    ".",
    call. = FALSE
  )
}

cellucid_repository_root <- function() {
  cellucid_test_layout()$root
}

cellucid_is_source_checkout <- function() {
  cellucid_test_layout()$checkout
}

# Every path test-current-contract.R reads, and which layout holds it. "both"
# means the file survives .Rbuildignore and ships inside the tarball too;
# "checkout" means .Rbuildignore strips it and only the git checkout has it.
cellucid_required_paths <- function() {
  specification <- matrix(
    c(
      "DESCRIPTION", "file", "both",
      "NAMESPACE", "file", "both",
      "NEWS.md", "file", "both",
      "README.md", "file", "both",
      "R", "directory", "both",
      "R/cellucid_prepare.R", "file", "both",
      "man", "directory", "both",
      "man/cellucid_prepare.Rd", "file", "both",
      "inst/CITATION", "file", "both",
      "inst/action_catalog.json", "file", "both",
      "vignettes", "directory", "both",
      "vignettes/installation.Rmd", "file", "both",
      ".Rbuildignore", "file", "checkout",
      "CITATION.cff", "file", "checkout",
      "_pkgdown.yml", "file", "checkout",
      "tools/generate-actions.R", "file", "checkout",
      ".github/workflows/R-CMD-check.yaml", "file", "checkout",
      ".github/workflows/pkgdown.yaml", "file", "checkout",
      ".github/workflows/release.yaml", "file", "checkout"
    ),
    ncol = 3L,
    byrow = TRUE,
    dimnames = list(NULL, c("path", "kind", "layout"))
  )
  as.data.frame(specification, stringsAsFactors = FALSE)
}

# The sibling repositories' checkouts: the web app ("cellucid") at
# CELLUCID_WEB_ROOT (a worktree of it) and cellucid-python at
# CELLUCID_PYTHON_ROOT when set, else the checkout beside this repository.
# The tests compare this package's copy of every shared file with them
# (expect_shared_file() below), as the web suite reads this package through
# CELLUCID_R_ROOT. A named folder that is there must be a checkout of that
# repository. A sibling that is not there (an installed package, a CRAN check,
# a variable naming a folder that does not exist) returns NULL, unless
# CELLUCID_REQUIRE_SIBLINGS is 1 (this repository's CI fetches both siblings
# at main and sets it, also under R CMD check, where the sources sit in
# <package>.Rcheck and nothing is beside them): then it is an error.
cellucid_siblings_required <- function() identical(Sys.getenv("CELLUCID_REQUIRE_SIBLINGS", ""), "1")

cellucid_sibling_variable <- function(repository) {
  switch(repository, cellucid = "CELLUCID_WEB_ROOT", `cellucid-python` = "CELLUCID_PYTHON_ROOT",
         stop("No sibling repository is called ", repository, ".", call. = FALSE))
}

# Where `repository` was looked for and not found, as one sentence.
cellucid_sibling_not_there <- function(repository) {
  variable <- cellucid_sibling_variable(repository)
  named <- Sys.getenv(variable, "")
  if (nzchar(named)) return(paste0(repository, " is not there: ", variable, " names ", named, ", which does not exist."))
  paste0(repository, " is not checked out beside this repository (set ", variable, " to name its checkout).")
}

cellucid_sibling_root <- function(repository) {
  variable <- cellucid_sibling_variable(repository)
  marker <- if (identical(repository, "cellucid")) file.path("assets", "js") else "pyproject.toml"
  named <- Sys.getenv(variable, "")
  root <- if (nzchar(named)) named else file.path(cellucid_repository_root(), "..", repository)
  if (file.exists(file.path(root, marker))) return(root)
  if (nzchar(named) && file.exists(root)) {
    stop(variable, " (", named, ") is not a checkout of ", repository, " (it has no ", marker, ").", call. = FALSE)
  }
  if (cellucid_siblings_required()) {
    stop("CELLUCID_REQUIRE_SIBLINGS is 1, and ", cellucid_sibling_not_there(repository), call. = FALSE)
  }
  NULL
}

# A file of a sibling checkout ("cellucid" for the web app, or
# "cellucid-python"): the test is skipped, saying so, only when that checkout
# is absent and not required; a checkout present that lacks the file fails it
# (a shared file renamed or deleted on one side is a divergence, never a skip),
# and so does a path CI does not fetch: beside a whole checkout the test would
# pass, and fail only there.
cellucid_sibling_file <- function(repository, ...) {
  root <- cellucid_sibling_root(repository)
  if (is.null(root)) testthat::skip(cellucid_sibling_not_there(repository))
  path <- file.path(root, ...)
  relative <- paste0(file.path(...), if (dir.exists(path)) "/")
  if (!cellucid_is_fetched_by_ci(repository, relative)) {
    testthat::fail(paste0("R-CMD-check.yaml does not fetch ", repository, "'s ", relative, ": add it to its `fetch` there."))
  } else if (!file.exists(path)) {
    testthat::fail(paste0("The ", repository, " checkout (", root, ") has no ", relative, "."))
  }
  path
}

# What this repository's CI fetches of each sibling, by repository: the
# `fetch <repository> <ref> <directory> <patterns...>` calls of
# R-CMD-check.yaml, each with its continuation lines joined.
cellucid_fetched_by_ci <- function() {
  workflow <- yaml::read_yaml(file.path(cellucid_repository_root(), ".github", "workflows", "R-CMD-check.yaml"))
  script <- paste(unlist(lapply(workflow$jobs[["R-CMD-check"]]$steps, function(step) step$run)), collapse = "\n")
  calls <- grep("^\\s*fetch cellucid", strsplit(gsub("\\\\\n", " ", script), "\n")[[1L]], value = TRUE)
  calls <- strsplit(trimws(calls), "[[:space:]]+")
  fetched <- lapply(calls, function(tokens) {
    list(ref = tokens[[3L]], directory = gsub("\"", "", tokens[[4L]]), patterns = sub("^/", "", tokens[-(1:4)]))
  })
  stats::setNames(fetched, vapply(calls, `[[`, "", 2L))
}

# Whether CI fetches `relative` (a folder ends in "/") of `repository`. The
# workflows are in the checkout only: elsewhere nothing is held to them.
cellucid_is_fetched_by_ci <- function(repository, relative) {
  if (!cellucid_is_source_checkout() || !requireNamespace("yaml", quietly = TRUE)) return(TRUE)
  patterns <- cellucid_fetched_by_ci()[[repository]]$patterns
  any(relative == patterns | (endsWith(patterns, "/") & startsWith(relative, patterns)))
}

# The one command that makes every copy of every shared file agree, run in
# the web repository: it writes the generated files again and copies every
# home into the packages.
cellucid_sync_shared_files <- "node scripts/sync-shared-files.mjs"

# This package's `ours` is byte for byte `repository`'s `theirs` (both named
# from their repository's root): the web app's file for a file whose home is
# the web repository, cellucid-python's for one only the two packages share.
# No digest is written anywhere. Skipped, saying so, without that checkout,
# unless the siblings are required (cellucid_sibling_file()): so it is a test
# of its own, never the first expectation of a test that goes on. `then` names
# what to run after the copies agree again, for a file generated code is
# written from.
expect_shared_file <- function(ours, theirs, repository = "cellucid", then = "") {
  other <- cellucid_sibling_file(repository, theirs)
  bytes <- function(path) readBin(path, "raw", file.size(path))
  testthat::expect(
    identical(bytes(file.path(cellucid_repository_root(), ours)), bytes(other)),
    paste0(
      ours, " is not byte for byte ", repository, "'s ", theirs, ". Run `", cellucid_sync_shared_files,
      "` in the web repository (cellucid): it makes every copy of every shared file agree", then, "."
    )
  )
  invisible(NULL)
}

# The `node` that runs the web app's code for `purpose`: skipped without Node,
# unless the siblings are required, where its absence is an error.
cellucid_node <- function(purpose) {
  node <- Sys.which("node")
  if (nzchar(node)) return(node)
  if (cellucid_siblings_required()) {
    stop("CELLUCID_REQUIRE_SIBLINGS is 1 but Node is not installed: ", purpose, " cannot run.", call. = FALSE)
  }
  testthat::skip(paste0("Node is not installed: ", purpose, " cannot run."))
}

# What the web app's generator `script` renders now from its source
# (renderHistoryModel from app/history/model.js, renderActionCatalog and
# renderMcpTools from the action definitions): a shared file this package holds
# is compared with the source itself, not only with the web app's committed
# copy, so a source changed without regenerating the copies fails here too
# (cellucid-python's tests/_web_root.py rendered_by_web()). Skipped without a
# web checkout or Node, unless the siblings are required.
cellucid_rendered_by_web <- function(script, render) {
  path <- cellucid_sibling_file("cellucid", script)
  node <- cellucid_node("the web app's generator")
  # The first argument is a word, never the script: the script runs its own
  # main() when argv[1] names it.
  code <- paste0(
    "import { pathToFileURL } from 'node:url';",
    "const [script, name] = process.argv.slice(2);",
    "const module = await import(pathToFileURL(script).href);",
    "process.stdout.write(module[name]());"
  )
  output <- tempfile("cellucid_rendered_")
  on.exit(unlink(output), add = TRUE)
  status <- system2(node, c("--input-type=module", "-e", shQuote(code), "render", shQuote(normalizePath(path)), render),
                    stdout = output, stderr = output)
  text <- readChar(output, file.size(output), useBytes = TRUE)
  if (!identical(status, 0L)) testthat::fail(paste0(script, " ", render, "() failed: ", text))
  text
}

# The values the web app's `module` (under assets/js) exports as `names`, as
# the module itself makes them: a value this package must share with the web
# app is compared with the web app's own, never with the text of its source
# (cellucid-python's tests/_web_root.py exported_by_web()). Skipped without a
# web checkout or Node, unless the siblings are required.
cellucid_exported_by_web <- function(module, names) {
  path <- cellucid_sibling_file("cellucid", "assets", "js", module)
  node <- cellucid_node("the web app's module")
  # The first argument is a word, as in cellucid_rendered_by_web().
  code <- paste0(
    "import { pathToFileURL } from 'node:url';",
    "const [module, ...names] = process.argv.slice(2);",
    "const loaded = await import(pathToFileURL(module).href);",
    # A class (a typed array's constructor) is written as its name.
    "const named = (key, value) => (typeof value === 'function' ? value.name : value);",
    "process.stdout.write(JSON.stringify(Object.fromEntries(names.map(name => [name, loaded[name]])), named));"
  )
  output <- tempfile("cellucid_exports_")
  on.exit(unlink(output), add = TRUE)
  status <- system2(node, c("--input-type=module", "-e", shQuote(code), "exports", shQuote(normalizePath(path)), shQuote(names)),
                    stdout = output, stderr = output)
  text <- text_of(readBin(output, "raw", file.size(output)))
  if (!identical(status, 0L)) testthat::fail(paste0(module, " could not be imported: ", text))
  exported <- jsonlite::fromJSON(text, simplifyVector = TRUE)
  missing <- setdiff(names, names(exported))
  if (length(missing) > 0L) testthat::fail(paste0(module, " exports no ", paste(missing, collapse = ", "), "."))
  exported
}

# The obsm elements the web app's reader makes of an R object saved with
# saveRDS() (data/anndata/transcode, through openDatasetStore, as the page
# opens a picked .rds): by key, an array's width or a frame's columns, as
# the obsm column name rule's entries (R/obsm-fields.R). Skipped without a
# web checkout or Node, unless the siblings are required.
cellucid_web_obsm_of_rds <- function(path) {
  .cellucid_web_read_rds(path, paste0(
    "const obsm = opened.root.get('obsm');",
    "for (const key of obsm.keys()) {",
    "  const element = obsm.get(key);",
    "  out.push(element.attrs?.['encoding-type'] === 'dataframe' ? { key, kind: 'frame', columns: element.attrs['column-order'] } : { key, kind: 'array', width: element.shape[1] });",
    "}"
  ))
}

# The data frame uns[key] the web app reads from an R object saved with
# saveRDS(), as a list a column: list(name, values), a missing number NULL.
cellucid_web_table_of_rds <- function(path, key) {
  .cellucid_web_read_rds(path, paste0(
    "const table = opened.root.get('uns/", key, "');",
    "if (table.attrs['encoding-type'] !== 'dataframe') throw new Error('not a data frame');",
    "await table.load();",
    "for (const name of table.attrs['column-order']) out.push({ name, values: Array.from(await table.get(name).read()) });"
  ))
}

# The list of text uns[key] the web app reads from an R object saved with saveRDS().
cellucid_web_uns_text_of_rds <- function(path, key) {
  .cellucid_web_read_rds(path, paste0("out.push(...await opened.root.get('uns/", key, "').read());"))
}

# A cell column of the modality `modality` as the web app reads it from an R
# object saved with saveRDS(): list(categories, colors), the colors Scanpy
# keeps for it.
cellucid_web_modality_column_of_rds <- function(path, modality, key) {
  read <- .cellucid_web_read_rds(path, paste0(
    "for (const at of ['obs/", key, "/categories', 'uns/", key, "_colors']) {",
    "  const array = opened.root.get('mod/", modality, "/' + at);",
    "  await array.load?.();",
    "  out.push(Array.from(await array.read()));",
    "}"
  ))
  stats::setNames(lapply(read, unlist), c("categories", "colors"))
}

# What `code` puts in `out` of the store the web app opens an R object's
# file as (`opened`), or a failure of the test with what node said.
.cellucid_web_read_rds <- function(path, code) {
  open <- cellucid_sibling_file("cellucid", "assets/js/data/anndata/open.js")
  node <- cellucid_node("the web app's reader of an R object")
  code <- paste0(
    "import { pathToFileURL } from 'node:url';",
    "import { readFileSync } from 'node:fs';",
    "const [open, file] = process.argv.slice(2);",
    "const { openDatasetStore } = await import(pathToFileURL(open).href);",
    "const opened = await openDatasetStore({ source: { file: new File([readFileSync(file)], 'object.rds') } }, { decodedChunkCacheBytes: 1 << 26 });",
    "const out = [];",
    code,
    "process.stdout.write(JSON.stringify(out));"
  )
  output <- tempfile("cellucid_rds_")
  on.exit(unlink(output), add = TRUE)
  status <- system2(node, c("--input-type=module", "-e", shQuote(code), "read", shQuote(normalizePath(open)), shQuote(normalizePath(path))),
                    stdout = output, stderr = output)
  text <- text_of(readBin(output, "raw", file.size(output)))
  if (!identical(status, 0L)) testthat::fail(paste0("The web app's reader failed on ", path, ": ", text))
  jsonlite::fromJSON(text, simplifyVector = FALSE)
}
