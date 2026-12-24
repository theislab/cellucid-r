# Every test file at once: Rscript tools/test.R from the package's root runs the files of tests/testthat, each in
# a process of its own (testthat's parallel mode); testthat::test_local() runs the same files in one process.
# tools/test-core.R runs the core files through run_tests().

# What the suite holds in memory: this process, the packages' files every process maps and the test files that hold
# the most, and each test process (the packages it loads, its files' objects, a program one starts). Where a Slurm
# job or a container may use less, the kernel kills a process that passes it, and testthat stops with a crashed
# subprocess. The measurements, in 1 to 49 processes: developer docs 38, "What the test runners hold".
suite_memory <- 2 * 2^30
process_memory <- 1 * 2^30

# The files `filter` keeps (every file without one), run in parallel: as many processes as the cores this process
# may use (cellucid's .usable_cores(): its CPU affinity, a cgroup's quota, mc.cores), at most one a file, and at
# most as many as the memory it may use holds (.usable_memory_bytes()); TESTTHAT_CPUS chooses another number. Each
# process loads the package from source: it is compiled here first, once, so that no two of them compile src/ into
# the same files at once. Each process's thread pools (OpenBLAS, OpenMP) take its share of the cores, where each
# would start one thread a core.
run_tests <- function(filter = NULL) {
  pkgload::load_all(".", helpers = FALSE, quiet = TRUE)
  files <- sub("^test-(.*)\\.R$", "\\1", list.files("tests/testthat", "^test-.*\\.R$"))
  count <- if (is.null(filter)) length(files) else sum(grepl(filter, files))
  cores <- cellucid:::.usable_cores()
  if (!nzchar(Sys.getenv("TESTTHAT_CPUS"))) Sys.setenv(TESTTHAT_CPUS = fitting(max(1L, min(cores, count))))
  share <- max(1L, cores %/% as.integer(Sys.getenv("TESTTHAT_CPUS")))
  Sys.setenv(TESTTHAT_PARALLEL = "TRUE", OMP_NUM_THREADS = share, OPENBLAS_NUM_THREADS = share, MKL_NUM_THREADS = share)
  testthat::test_local(filter = filter)
}

# At most `processes`, and as many as the memory this process may use holds; a message says when memory is what sets
# the number, and an error when it cannot hold one.
fitting <- function(processes) {
  memory <- cellucid:::.usable_memory_bytes()
  fit <- floor((memory - suite_memory) / process_memory)
  gb <- function(bytes) format(round(bytes / 2^30, 1), nsmall = 1)
  if (fit < 1) {
    stop(sprintf("not enough memory: the suite needs %s GB to run in one test process, and this process may use %s GB",
                 gb(suite_memory + process_memory), gb(memory)), call. = FALSE)
  }
  if (fit < processes) {
    message(sprintf("memory: %s GB allows %d test processes at once, of up to %d", gb(memory), as.integer(fit), processes))
  }
  as.integer(min(processes, fit))
}

if (sys.nframe() == 0L) run_tests()
