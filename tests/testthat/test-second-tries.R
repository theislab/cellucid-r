# On a hosted machine the file of a failed test runs again alone, and nothing but a failed test is tried again
# (second-tries.R). Each case is a small suite under the real tests/testthat.R, run as the workflow runs this one, in
# processes of its own: what the run ends with, what it says, and the record it leaves for the summary on GitHub.

times <- "times <- function() { cat('again\\n', file = 'times', append = TRUE); length(readLines('times')) }"
fails_once <- c(times, "test_that('fails once', expect(times() > 1, 'the machine stumbled'))")
fails_always <- "test_that('fails always', expect(FALSE, 'it is broken'))"
passes <- "test_that('passes', expect_true(TRUE))"

# How a run of `files` (each test file's lines) ended, what it said, its record, and how often times() was asked.
run_small_suite <- function(..., asked = "1") {
  # The suite is read with library(cellucid), which the source tree loaded in this process does not give another one.
  testthat::skip_if(length(find.package("cellucid", lib.loc = .libPaths(), quiet = TRUE)) == 0L, "cellucid is not installed")
  root <- tempfile("small_suite_")
  dir.create(file.path(root, "testthat"), recursive = TRUE)
  file.copy(testthat::test_path("..", "testthat.R"), root)
  file.copy(testthat::test_path(c("sets.R", "second-tries.R")), file.path(root, "testthat"))
  files <- list(...)
  for (name in names(files)) writeLines(files[[name]], file.path(root, "testthat", paste0("test-", name, ".R")))

  environment <- list(
    R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep), R_TESTS = "", NOT_CRAN = "true", TESTTHAT_PARALLEL = "FALSE",
    CELLUCID_SECOND_TRIES = asked, CELLUCID_CI_PART = "windows-latest (R 4.1, none)", RUNNER_OS = "Windows"
  )
  before <- Sys.getenv(names(environment), unset = NA)
  home <- setwd(root)
  on.exit({
    setwd(home)
    Sys.unsetenv(names(before)[is.na(before)])
    if (!all(is.na(before))) do.call(Sys.setenv, as.list(before[!is.na(before)]))
  })
  do.call(Sys.setenv, environment)
  said <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", "testthat.R"), stdout = TRUE, stderr = TRUE))
  records <- list.files(file.path(root, "test-results", "second-tries"), full.names = TRUE)
  asked_times <- file.path(root, "testthat", "times")
  list(
    green = is.null(attr(said, "status")), said = paste(said, collapse = "\n"), records = records,
    record = if (length(records) == 1L) jsonlite::fromJSON(records, simplifyVector = FALSE),
    times = if (file.exists(asked_times)) length(readLines(asked_times)) else 0L
  )
}

# What the record says of each test: its outcome and how often it ran.
tried <- function(run) {
  tests <- run$record$tests
  stats::setNames(vapply(tests, function(test) paste(test$outcome, test$tries), ""), vapply(tests, `[[`, "", "title"))
}

test_that("a test that passes alone keeps the run green and is named", {
  run <- run_small_suite(a = fails_once, b = passes)
  expect_true(run$green, info = run$said)
  expect_match(run$said, "second tries: unstable, it passed alone: test-a.R: fails once", fixed = TRUE)
  expect_identical(tried(run), c(`fails once` = "unstable 2"))
  # The file beside it passed, and does not run again.
  expect_match(run$said, "run 2 of what failed, alone: test-a.R\n", fixed = TRUE)

  # The record is one the web app's scripts read, which make the run's summary of it on GitHub.
  script <- cellucid_sibling_file("cellucid", "scripts", "report-second-tries.mjs")
  lib <- cellucid_sibling_file("cellucid", "scripts", "lib", "second-tries.mjs")
  reads <- tempfile("reads_", fileext = ".mjs")
  writeLines(c(
    "import { pathToFileURL } from 'node:url';",
    "const [script, lib, folder] = process.argv.slice(2);",
    "const { joinedRecord, summaryOf } = await import(pathToFileURL(script).href);",
    "const records = (await import(pathToFileURL(lib).href)).readRecords(folder);",
    "console.log(JSON.stringify({ joined: joinedRecord(records), summary: summaryOf(records) }));"
  ), reads)
  read <- system2(cellucid_node("the web app's reader of the record"), shQuote(c(reads, normalizePath(c(script, lib, dirname(run$records))))), stdout = TRUE)
  read <- jsonlite::fromJSON(enc2utf8(read), simplifyVector = FALSE)
  where <- paste0("R ", sub("^([0-9]+\\.[0-9]+).*$", "\\1", getRversion()), ", Windows")
  expect_identical(read$joined$ran, stats::setNames(list(list("tests/testthat/test-a.R", "tests/testthat/test-b.R")), where))
  test <- read$joined$tests[[1L]]
  expect_identical(test[c("outcome", "file", "line", "title", "error")], list(
    outcome = "unstable", file = "tests/testthat/test-a.R", line = 2L, title = "fails once", error = "the machine stumbled"
  ))
  expect_identical(test$met, list(list(part = "windows-latest (R 4.1, none)", where = where, tries = 2L)))
  for (word in c("Unstable tests: 1", "the machine stumbled", "windows-latest")) expect_match(read$summary, word, fixed = TRUE)
})

test_that("a test that passes in no run is red, whatever the others do", {
  run <- run_small_suite(a = c(fails_once, fails_always), b = passes)
  expect_false(run$green, info = run$said)
  expect_identical(tried(run), c(`fails once` = "unstable 3", `fails always` = "red 3"))
  expect_match(run$said, "second tries: red, it passed in no run: test-a.R: fails always", fixed = TRUE)
  # Nor does another of its title in its file pass for it.
  run <- run_small_suite(a = c(sub("fails always", "passes", fails_always), passes))
  expect_false(run$green, info = run$said)
  expect_identical(tried(run), c(passes = "red 3"))
})

test_that("what is no failed test is red at once", {
  crash <- run_small_suite(a = fails_once, b = "test_that('ends its process', quit(status = 3))")
  outside <- run_small_suite(a = fails_once, b = "stop('no such file')")
  unread <- run_small_suite(a = fails_once, b = "test_that('is cut off', {")
  for (run in list(crash, outside, unread)) {
    expect_false(run$green, info = run$said)
    # The test beside it, which would pass now, does not run again.
    expect_identical(run$times, 1L, info = run$said)
  }
  expect_match(outside$said, "nothing more runs again, and the run is red: test-b.R failed outside its tests", fixed = TRUE)
  expect_identical(tried(outside), c(`fails once` = "red 1", `outside its tests` = "red 1"))
})

test_that("a second try that ends its process or passes nothing is red", {
  later <- function(does) c(times, paste0("test_that('fails', if (times() > 1) ", does, " else fail('first it only fails'))"))
  crash <- run_small_suite(a = later("quit(status = 3)"))
  expect_match(crash$said, "the process that ran them again ended before they had (3)", fixed = TRUE)
  skipped <- run_small_suite(a = later("skip('no answer')"))
  expect_match(skipped$said, "red, it passed in no run: test-a.R: fails", fixed = TRUE)
  for (run in list(crash, skipped)) {
    expect_false(run$green, info = run$said)
    expect_match(tried(run), "^red ")
  }
})

test_that("without the switch the first failure is red, and nothing is left behind", {
  run <- run_small_suite(a = fails_once, asked = "")
  expect_false(run$green, info = run$said)
  expect_identical(run$times, 1L)
  expect_no_match(run$said, "second tries", fixed = TRUE)
  expect_length(run$records, 0L)
})

test_that("the workflow asks for second tries in its check of every test alone, and finds what they leave", {
  skip_if_not(cellucid_is_source_checkout(), "the workflows are in the checkout only")
  skip_if_not_installed("yaml")
  folder <- file.path(cellucid_repository_root(), ".github", "workflows")
  named <- function(part) sum(grepl("CELLUCID_SECOND_TRIES", c(names(unlist(part)), unlist(part)), fixed = TRUE))
  asked <- vapply(list.files(folder), function(file) named(yaml::read_yaml(file.path(folder, file))), 1L)
  expect_identical(asked[asked > 0L], c(`R-CMD-check.yaml` = 1L))
  job <- yaml::read_yaml(file.path(folder, "R-CMD-check.yaml"))$jobs[["R-CMD-check"]]
  check <- Filter(function(step) identical(step$env$CELLUCID_SECOND_TRIES, "1"), job$steps)
  expect_length(check, 1L)
  # The list of unstable tests finds the job's page by this name.
  expect_identical(check[[1L]]$env$CELLUCID_CI_PART, job$name)
  # R CMD check runs tests/testthat.R in the folder `tests` of its own.
  uploads <- Filter(function(step) startsWith(paste0(step$with$name, ""), "second-tries-"), job$steps)
  expect_length(uploads, 1L)
  left <- file.path("check", "cellucid.Rcheck", c("tests", "tests_x64"), "test-results", "second-tries", "")
  expect_match(left, utils::glob2rx(uploads[[1L]]$with$path))
})
