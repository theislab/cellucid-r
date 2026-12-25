library(testthat)
library(cellucid)

# What each test file takes, printed after the last one, the longest waits first: the seconds that pass, and the
# processor's, of this R and of the programs it started and saw end (not on Windows, which does not tell them). Where
# the first is much the longer, the file waits: for a timer, an answer, a program. It says so before the failures,
# which stay the last lines, those R CMD check repeats. testthat's own reporters time tests, not files, and leave the
# programs out. Each file is named as it starts, on the unbuffered stream: where R crashes, the last one named is where.
file_times <- function() {
  reporter <- testthat::Reporter$new()
  on <- function(event, does) {
    unlockBinding(event, reporter)
    assign(event, does, envir = reporter)
  }
  taken <- list()
  file <- started <- NULL
  on("start_file", function(filename) {
    cat(filename, "\n", file = stderr())
    file <<- filename
    started <<- proc.time()
  })
  on("end_file", function() taken[[file]] <<- summary(proc.time() - started))
  on("end_reporter", function() {
    seconds <- do.call(rbind, taken)
    seconds <- cbind(clock = seconds[, 3L], processor = seconds[, 1L] + seconds[, 2L])
    seconds <- seconds[order(seconds[, "processor"] - seconds[, "clock"]), , drop = FALSE]
    cat("\nSeconds each test file takes, by the clock and of the processor, the longest waits first:\n")
    cat(sprintf("%8.1f %8.1f  %s\n", seconds[, "clock"], seconds[, "processor"], rownames(seconds)), sep = "")
    cat(sprintf("%8.1f %8.1f  all\n", sum(seconds[, "clock"]), sum(seconds[, "processor"])))
  })
  reporter
}

# Every test where NOT_CRAN is "true", as testthat and devtools set it and this
# package's CI sets it; the short set of testthat/sets.R everywhere else, so on
# CRAN, whose whole check has ten minutes.
source(file.path("testthat", "sets.R"))
every <- identical(Sys.getenv("NOT_CRAN"), "true")
cat(if (every) "Running every test (NOT_CRAN is \"true\").\n" else
  sprintf("Running the %d test files of CRAN's set (testthat/sets.R); NOT_CRAN=true runs every one.\n", length(cran_set)))
# The times where every test runs, one file after the other: in testthat's parallel mode the files run in other processes.
timed <- every && !identical(toupper(Sys.getenv("TESTTHAT_PARALLEL")), "TRUE")
# Where this package's workflow asks for it, and nowhere else, what failed runs again before the run is red.
again <- identical(Sys.getenv("CELLUCID_SECOND_TRIES"), "1")
results <- test_check(
  "cellucid",
  filter = if (!every) set_filter(cran_set, "testthat"),
  reporter = if (timed) MultiReporter$new(reporters = list(file_times(), CheckReporter$new())) else check_reporter(),
  stop_on_failure = !again
)
if (again) {
  source(file.path("testthat", "second-tries.R"))
  second_tries(results)
}
