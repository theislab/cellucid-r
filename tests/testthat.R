library(testthat)
library(cellucid)

# Every test where NOT_CRAN is "true", as testthat and devtools set it and this
# package's CI sets it; the short set of testthat/sets.R everywhere else, so on
# CRAN, whose whole check has ten minutes.
source(file.path("testthat", "sets.R"))
every <- identical(Sys.getenv("NOT_CRAN"), "true")
cat(if (every) "Running every test (NOT_CRAN is \"true\").\n" else
  sprintf("Running the %d test files of CRAN's set (testthat/sets.R); NOT_CRAN=true runs every one.\n", length(cran_set)))
test_check("cellucid", filter = if (!every) set_filter(cran_set, "testthat"))
