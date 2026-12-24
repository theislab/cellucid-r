# The fast run: each part of the package once, its files in parallel (tools/test.R's run_tests()): `core_set` of
# tests/testthat/sets.R, which holds what CRAN runs and more. Run it from the package's root after every change
# (Rscript tools/test-core.R); Rscript tools/test.R is the full run.
source("tests/testthat/sets.R")
Sys.setenv(CELLUCID_ROUND_TRIP_TIER = "core")
source("tools/test.R")
run_tests(filter = set_filter(core_set, "tests/testthat"))
