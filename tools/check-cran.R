# R CMD check --as-cran as CRAN runs it, and a bound on the time its tests take.
#
#   Rscript <cellucid-r>/tools/check-cran.R [<tarball>] [<R CMD check option> ...]
#
# Run it from an empty folder: the tarball it builds of this package (or the one named) and cellucid.Rcheck are left
# there, as R CMD check leaves them. NOT_CRAN and the variables that name a sibling checkout or a Python of ours are
# unset, so the tests are the set CRAN runs (`cran_set`, tests/testthat/sets.R). It fails on an ERROR, on a WARNING,
# and when the tests take longer than `cpu_most` or `elapsed_most`. The full suite is tools/test.R, and R CMD check with
# NOT_CRAN=true.

# CRAN refuses a package whose whole check passes ten minutes on its Windows machine. The rest of the check takes five
# there, and a test about three times what it takes on a Linux server (measured: developer docs 38, "What CRAN runs"),
# so the tests may take three minutes there and a third of that in CPU time on a server. A test that waits shows in the
# elapsed time only, and a server's elapsed time also holds the wait for its other jobs, so each has a bound of its own.
elapsed_most <- 180
cpu_most <- 60

# The seconds of "* checking tests ... [12s/14s] OK", the CPU time and the elapsed one; Windows writes the elapsed one
# alone ("[14s]", its CPU time NA). m and h in a long run.
test_seconds <- function(line) {
  times <- strsplit(sub("^.*\\[([0-9.smh/]+)\\].*$", "\\1", line), "/", fixed = TRUE)[[1L]]
  seconds <- as.numeric(sub("[smh]$", "", times)) * c(s = 1, m = 60, h = 3600)[sub("^.*([smh])$", "\\1", times)]
  if (length(seconds) == 1L) seconds <- c(NA, seconds)
  c(cpu = seconds[[1L]], elapsed = seconds[[2L]])
}

# Why a check is not CRAN's to see, from the lines of its 00check.log ("" when it is).
refusal <- function(log) {
  status <- grep("^Status: ", log, value = TRUE)
  if (length(status) != 1L) return("R CMD check --as-cran did not end")
  if (grepl("ERROR|WARNING", status)) return(paste("R CMD check --as-cran:", status))
  took <- test_seconds(grep("^\\* checking tests \\.\\.\\. ", log, value = TRUE))
  most <- c(cpu = cpu_most, elapsed = elapsed_most)
  late <- which(took > most)
  if (length(late) == 0L) return("")
  sprintf("CRAN's tests took %g s of %s time, of the %g they may take: take a file out of cran_set (tests/testthat/sets.R), or make it faster",
          took[[late[[1L]]]], c(cpu = "CPU", elapsed = "elapsed")[[names(late)[[1L]]]], most[[late[[1L]]]])
}

check_cran <- function(source, arguments) {
  named <- grepl("\\.tar\\.gz$", arguments)
  r <- function(...) system2(file.path(R.home("bin"), "R"), c("CMD", ...))
  Sys.unsetenv(c("NOT_CRAN", grep("^CELLUCID_", names(Sys.getenv()), value = TRUE)))
  # Every time is written, however short (R writes those of ten seconds and more).
  Sys.setenv(`_R_CHECK_TIMINGS_` = "0")
  tarball <- if (any(named)) arguments[named] else {
    if (r("build", shQuote(source)) != 0L) stop("R CMD build failed", call. = FALSE)
    fields <- read.dcf(file.path(source, "DESCRIPTION"), c("Package", "Version"))
    paste0(fields[[1L]], "_", fields[[2L]], ".tar.gz")
  }
  r("check", "--as-cran", arguments[!named], shQuote(tarball))
  log <- readLines("cellucid.Rcheck/00check.log", encoding = "UTF-8", warn = FALSE)
  why <- refusal(log)
  if (nzchar(why)) stop(why, call. = FALSE)
  cat(sprintf("CRAN's tests ended within their %g s of CPU time and %g s in all.\n", cpu_most, elapsed_most))
}

if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  check_cran(dirname(dirname(normalizePath(script))), commandArgs(TRUE))
}
