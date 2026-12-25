# A test that failed on a hosted machine runs again, in its file alone, and is red only if it passes in no run.
#
# A push runs this suite on a dozen small shared machines, and a red job must mean that something is broken. So the test
# files that hold a failed test run again, alone, in one new R process, up to twice. A test that passes in one of its
# runs is unstable: the job stays green, and the last job of the run on GitHub names the test with its first error.
#
# The workflow asks for it (CELLUCID_SECOND_TRIES=1, the web app's switch), never a guess from `CI`: everywhere else, on
# CRAN too, the first failure is red, and tests/testthat.R does not read this file. Nothing but a failed test is tried
# again. A process that ended amid a test, a file that cannot be read, and code that fails outside a test are red at
# once, whatever else failed.
#
# The record is left in test-results/second-tries beside testthat.Rout, in the format of the web app's own
# (cellucid/scripts/lib/second-tries.mjs): its script joins the jobs' in the workflow's last job, and
# cellucid/scripts/list-unstable-tests.py reads them over the newest runs. This file holds no test, and testthat does
# not source it.

# How often a test runs before it is red.
tries_most <- 3L

# Each test of `results` (testthat's), a row: its file, its title, whether it is no test but the file's code outside
# them, whether it passed, whether it failed, and what the first failure says and where. A skipped test did neither.
# Tests of one title in one file are one test here, which passed where every one of them did.
outcomes_of <- function(results) {
  rows <- lapply(results, function(test) {
    has <- function(kind) vapply(test$results, inherits, TRUE, what = paste0("expectation_", kind))
    failed <- has("failure") | has("error")
    first <- if (any(failed)) test$results[[which(failed)[[1L]]]]
    outside <- is.na(test$test)
    data.frame(
      file = test$file, title = if (outside) "outside its tests" else test$test, outside = outside,
      passed = !any(failed) && !any(has("skip")), failed = any(failed),
      error = if (is.null(first)) NA_character_ else in_short(conditionMessage(first)), line = line_of(first, test$file),
      stringsAsFactors = FALSE
    )
  })
  outcomes <- do.call(rbind, rows)
  outcomes <- outcomes[order(!outcomes$failed), ]
  outcomes$passed <- !key_of(outcomes) %in% key_of(outcomes[!outcomes$passed, ])
  outcomes[!duplicated(key_of(outcomes)), ]
}

# What a test is told by over the runs.
key_of <- function(outcomes) paste(outcomes$file, outcomes$title, sep = ": ")

# The first lines of an error that say something, on one line.
in_short <- function(message) {
  lines <- trimws(strsplit(gsub("\033\\[[0-9;]*[A-Za-z]", "", enc2utf8(message)), "\n", fixed = TRUE)[[1L]])
  said <- paste(utils::head(lines[nzchar(lines)], 4L), collapse = " | ")
  if (nchar(said) > 300L) paste0(substr(said, 1L, 299L), "\u2026") else said
}

# The line of `file` a failure points at; NA where it points at none, or at a helper's.
line_of <- function(failure, file) {
  at <- failure$srcref
  if (!inherits(at, "srcref") || !identical(basename(attr(at, "srcfile")$filename), file)) return(NA_integer_)
  as.integer(at)[[1L]]
}

# Why a run is red whatever its tests do when they run again, or NULL where only tests failed.
broken_by <- function(outcomes) {
  outside <- outcomes$file[outcomes$failed & outcomes$outside]
  if (length(outside) > 0L) paste(paste(unique(outside), collapse = ", "), "failed outside its tests")
}

# The outcomes of `files`, alone in one new R process, or why there are none.
run_again <- function(files) {
  told <- tempfile("outcomes_", fileext = ".rds")
  on.exit(unlink(told))
  ended <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(c(file.path("testthat", "second-tries.R"), told, files))))
  if (file.exists(told)) readRDS(told) else sprintf("the process that ran them again ended before they had (%d)", ended)
}

# Tries the tests that failed in `results` again, says what became of each, leaves the record, and stops where one is red.
second_tries <- function(results) {
  say <- function(...) cat("second tries: ", ..., "\n", sep = "")
  outcomes <- outcomes_of(results)
  ran <- sort(unique(outcomes$file))
  why <- broken_by(outcomes)
  tries <- 1L
  waiting <- function() outcomes[outcomes$failed & !key_of(outcomes) %in% key_of(outcomes[outcomes$passed, ]), ]
  while (nrow(waiting()) > 0L && is.null(why) && tries < tries_most) {
    tries <- tries + 1L
    files <- unique(waiting()$file)
    say("run ", tries, " of what failed, alone: ", paste(files, collapse = ", "))
    again <- run_again(files)
    if (is.character(again)) {
      why <- again
    } else {
      why <- broken_by(again)
      outcomes <- rbind(outcomes, again)
    }
  }
  # Each test that ever failed, once, by its first failure.
  failed <- outcomes[outcomes$failed, ]
  failed <- failed[!duplicated(key_of(failed)), ]
  failed$red <- key_of(failed) %in% key_of(waiting())
  failed$tries <- vapply(key_of(failed), function(one) sum(key_of(outcomes) == one), 1L)
  record_tries(ran, failed, why)
  for (i in seq_len(nrow(failed))) {
    say(if (failed$red[[i]]) "red, it passed in no run: " else "unstable, it passed alone: ", key_of(failed)[[i]])
  }
  if (!is.null(why)) say("nothing more runs again, and the run is red: ", why)
  if (!is.null(why) || any(failed$red)) stop("Test failures", call. = FALSE)
}

# The record of this run, which says what ran, on what, and each test that failed. `why`: why the red ones were not
# tried as often as they may be, or NULL.
record_tries <- function(ran, failed, why) {
  engine <- paste0("R ", R.version$major, ".", sub("\\..*$", "", R.version$minor))
  # As GitHub names its machine, and what the workflow calls this job.
  image <- trimws(paste(Sys.getenv("ImageOS"), Sys.getenv("ImageVersion")))
  part <- Sys.getenv("CELLUCID_CI_PART")
  record <- list(
    kind = "r",
    system = if (nzchar(Sys.getenv("RUNNER_OS"))) Sys.getenv("RUNNER_OS") else sub("Darwin", "macOS", Sys.info()[["sysname"]]),
    machine = paste(c(if (nzchar(image)) paste("image", image), paste("R", getRversion())), collapse = ", "),
    part = if (nzchar(part)) part,
    ran = list(list(engine = engine, files = I(file.path("tests", "testthat", ran)), took = structure(list(), names = character()))),
    tests = lapply(seq_len(nrow(failed)), function(i) {
      list(
        outcome = if (failed$red[[i]]) "red" else "unstable", file = file.path("tests", "testthat", failed$file[[i]]),
        line = failed$line[[i]], spec = NULL, title = failed$title[[i]],
        engine = engine, error = failed$error[[i]], tries = failed$tries[[i]], why = if (failed$red[[i]]) why, evidence = list()
      )
    })
  )
  folder <- file.path("test-results", "second-tries")
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  text <- jsonlite::toJSON(record, auto_unbox = TRUE, null = "null", na = "null", pretty = 2L)
  writeLines(enc2utf8(text), file.path(folder, paste0("r-", Sys.getpid(), ".json")), useBytes = TRUE)
}

# The new process, in the folder of tests/testthat.R: the outcomes of the files it is given, in the file named first.
if (sys.nframe() == 0L) {
  library(testthat)
  library(cellucid)
  source(file.path("testthat", "sets.R"))
  given <- commandArgs(TRUE)
  # In this process, one file after the other.
  Sys.setenv(TESTTHAT_PARALLEL = "FALSE")
  again <- set_filter(sub("^test-(.*)\\.[rR]$", "\\1", given[-1L]), "testthat")
  saveRDS(outcomes_of(test_check("cellucid", filter = again, reporter = check_reporter(), stop_on_failure = FALSE)), given[[1L]])
}
