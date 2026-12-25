# Small single-cell objects of every class the object front door reads, made
# with the installed SeuratObject (v4 or v5: the suite runs against both) and
# SingleCellExperiment. Each helper skips, naming what is missing.

skip_without_seurat <- function() {
  testthat::skip_if_not_installed("SeuratObject")
  testthat::skip_if_not_installed("Matrix")
}

skip_without_sce <- function() {
  testthat::skip_if_not_installed("SingleCellExperiment")
  testthat::skip_if_not_installed("SummarizedExperiment")
  testthat::skip_if_not_installed("S4Vectors")
  testthat::skip_if_not_installed("Matrix")
}

seurat_v5 <- function() requireNamespace("SeuratObject", quietly = TRUE) && utils::packageVersion("SeuratObject") >= "5.0.0"

# A layer of a Seurat object's default assay set: SeuratObject 5 names it
# `layer`, SeuratObject 4 `slot` (where `layer` falls into `...` and the
# default slot, "data", is set instead).
set_assay_layer <- function(object, layer, data) {
  if (seurat_v5()) {
    SeuratObject::SetAssayData(object, layer = layer, new.data = data)
  } else {
    SeuratObject::SetAssayData(object, slot = layer, new.data = data)
  }
}

# SeuratObject's pbmc_small, brought to the installed version's layout (a v5
# Assay5 with SeuratObject 5, a v4 Assay with SeuratObject 4).
pbmc_seurat <- function() {
  env <- new.env()
  utils::data("pbmc_small", package = "SeuratObject", envir = env)
  object <- suppressWarnings(suppressMessages(SeuratObject::UpdateSeuratObject(env$pbmc_small)))
  if (seurat_v5() && !methods::is(object[["RNA"]], "Assay5")) {
    suppressWarnings(object[["RNA"]] <- methods::as(object[["RNA"]], "Assay5"))
  }
  object
}

# pbmc_small with a second assay (ADT-like: 5 features over every cell).
pbmc_multimodal <- function() {
  object <- pbmc_seurat()
  counts <- Matrix::Matrix(
    matrix(rpois(5L * ncol(object), 3), nrow = 5L, dimnames = list(paste0("prot", 1:5), colnames(object))),
    sparse = TRUE
  )
  create <- if (seurat_v5()) SeuratObject::CreateAssay5Object else SeuratObject::CreateAssayObject
  object[["ADT"]] <- create(counts = counts)
  object
}

# A SingleCellExperiment of 12 cells (logcounts, UMAP and PCA, an ADT altExp,
# an SNN graph) whose values are the same doubles on every platform, as the
# MuData cross-writer fixtures made from it (fixtures/cross_writer_mudata)
# need: integers from sample.int(), uniform draws from runif() (the
# generator's bits, then IEEE arithmetic), and log1p() rounded to the nearest
# 1/1024. rnorm() and rpois()
# go through the C library's log and exp, which round differently from one
# libm to another; log1p() of an integer up to 64, times 1024, is at least
# 0.008 from a rounding boundary, so its last bit cannot move the rounded
# value.
small_sce <- function(alt = TRUE) {
  set.seed(2)
  n_cells <- 12L
  counts <- Matrix::rsparsematrix(30L, n_cells, 0.3, rand.x = function(n) as.double(sample.int(9L, n, replace = TRUE)))
  dimnames(counts) <- list(paste0("gene", 1:30), paste0("cell", 1:n_cells))
  logcounts <- counts
  logcounts@x <- round(log1p(logcounts@x) * 1024) / 1024
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = counts, logcounts = logcounts),
    colData = S4Vectors::DataFrame(
      cluster = factor(rep(c("a", "b", "c"), 4L)),
      depth = seq_len(n_cells) * 10,
      label = paste0("L", seq_len(n_cells)),
      row.names = colnames(counts)
    ),
    rowData = S4Vectors::DataFrame(symbol = paste0("S", 1:30), row.names = rownames(counts)),
    reducedDims = list(
      UMAP = matrix(runif(n_cells * 2L, -3, 3), ncol = 2L),
      PCA = matrix(runif(n_cells * 4L, -3, 3), ncol = 4L)
    )
  )
  SingleCellExperiment::sizeFactors(sce) <- seq(0.5, 1.6, length.out = n_cells)
  if (alt) {
    adt <- Matrix::Matrix(matrix(sample.int(11L, 4L * n_cells, replace = TRUE) - 1L, 4L, dimnames = list(paste0("ab", 1:4), colnames(counts))), sparse = TRUE)
    SingleCellExperiment::altExp(sce, "ADT") <- SummarizedExperiment::SummarizedExperiment(list(counts = adt))
  }
  graph <- Matrix::sparseMatrix(
    i = c(1, 2, 3, 4), j = c(2, 1, 4, 3), x = c(0.5, 0.5, 1, 1), dims = c(n_cells, n_cells)
  )
  SingleCellExperiment::colPair(sce, "snn") <- graph
  sce
}

# A memory store written key by key to a folder (each chunk made as the
# server makes it, its expression matrices laid out first), so it is read as
# any store on disk.
dump_store <- function(store, folder = tempfile("cellucid_dumped_")) {
  cellucid:::.store_laid_out(store, timeout = 300)
  for (key in store$keys) {
    target <- file.path(folder, key)
    dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
    writeBin(cellucid:::.store_get(store, key), target)
  }
  folder
}

# The metadata of every node of a Zarr format 2 store (its .zmetadata
# members), with the codecs a served store leaves out removed: each array's
# compressor, and its filters (the shuffle filter; text keeps vlen-utf8); and
# what a served layer says of its values, which no file holds.
metadata_without_codecs <- function(folder) {
  members <- jsonlite::read_json(file.path(folder, ".zmetadata"), simplifyVector = FALSE)$metadata
  lapply(members, function(member) {
    if (!is.null(member$zarr_format) && !is.null(member$dtype)) {
      member$compressor <- NULL
      member$filters <- NULL
    }
    member[[cellucid:::.first_values_attribute]] <- NULL
    member
  })
}

# An expression matrix's data and indices (X, raw/X, a layer, a modality's),
# which a served store chunks in .chunk_elements_served values and a written
# one in .chunk_elements_sliced.
served_entries <- function(path) grepl("(^|/)(X|raw/X|layers/[^/]+)/(data|indices)$", path)

# The metadata and the files a served store holds for the arrays of a written
# store `folder`: the same, an expression matrix's entries in served chunks.
served_metadata <- function(folder) {
  metadata <- metadata_without_codecs(folder)
  for (key in grep("/\\.zarray$", names(metadata), value = TRUE)) {
    if (served_entries(sub("/\\.zarray$", "", key))) {
      length <- metadata[[key]]$shape[[1L]]
      metadata[[key]]$chunks <- list(as.integer(max(1, min(length, cellucid:::.chunk_elements_served))))
    }
  }
  metadata
}
served_files <- function(folder) {
  files <- list.files(folder, recursive = TRUE, all.files = TRUE)
  metadata <- served_metadata(folder)
  for (key in grep("/\\.zarray$", names(metadata), value = TRUE)) {
    array <- sub("/\\.zarray$", "", key)
    if (!served_entries(array)) next
    chunks <- grepl(paste0("^", array, "/[0-9]+$"), files)
    count <- ceiling(metadata[[key]]$shape[[1L]] / metadata[[key]]$chunks[[1L]])
    files <- c(files[!chunks], if (count > 0) paste0(array, "/", seq_len(count) - 1L))
  }
  files
}

# The store cellucid_view() serves (a memory store) holds the arrays of the
# store cellucid_prepare() wrote: the same keys, every metadata document the
# same but for the codecs, which the served one leaves out (it is read over
# loopback, uncompressed), and an expression matrix's entries, which it
# chunks for loopback (served_entries()), and every array the same dtype,
# shape and values -- read by this package's own test reader, and by
# zarr-python when one is found (compare_stores.py). `served` is the memory
# store, or a folder of the bytes its server answered with. A file that calls
# it ends with expect_zarr_python_compared(), which says so when zarr-python
# read none of them.
same_arrays <- new.env(parent = emptyenv())
same_arrays$stores <- 0L
same_arrays$by_zarr_python <- 0L

expect_same_arrays <- function(folder, served) {
  same_arrays$stores <- same_arrays$stores + 1L
  if (is.environment(served)) served <- dump_store(served)
  testthat::expect_setequal(list.files(served, recursive = TRUE, all.files = TRUE), served_files(folder))
  testthat::expect_identical(metadata_without_codecs(served), served_metadata(folder))
  served_members <- jsonlite::read_json(file.path(served, ".zmetadata"), simplifyVector = FALSE)$metadata
  arrays <- sub("/\\.zarray$", "", grep("(^|/)\\.zarray$", names(served_members), value = TRUE))
  for (key in arrays) {
    meta <- served_members[[paste0(key, "/.zarray")]]
    testthat::expect_null(meta$compressor, info = key)
    text <- identical(meta$dtype, "|O")
    testthat::expect_identical(meta$filters, if (text) list(list(id = "vlen-utf8")), info = key)
    testthat::expect_identical(store_array(served, key), store_array(folder, key), info = key)
  }
  python <- zarr_python()
  if (!is.null(python)) {
    testthat::expect_identical(python_answer(python, "compare_stores.py", folder, served, cellucid:::.chunk_elements_served), paste("ok", length(arrays)))
    same_arrays$by_zarr_python <- same_arrays$by_zarr_python + 1L
  }
  invisible(served)
}

# The last test of a file that calls expect_same_arrays(): zarr-python read
# every pair of stores the file compared. Without a Python that has
# zarr-python 3 those comparisons were left out, and this is the skip that
# says so.
expect_zarr_python_compared <- function() {
  stores <- same_arrays$stores
  read <- same_arrays$by_zarr_python
  same_arrays$stores <- 0L
  same_arrays$by_zarr_python <- 0L
  if (is.null(zarr_python())) {
    testthat::skip(paste0(
      "no Python with zarr-python 3 (set CELLUCID_ANNDATA_PYTHON): zarr-python read none of the ", stores,
      " pairs of stores this file compared"
    ))
  }
  testthat::expect_gt(stores, 0L)
  testthat::expect_identical(read, stores)
}

# --- The Python reference implementations ------------------------------------
#
# The checks against Python (cellucid-python's writer and server, anndata,
# mudata, zarr-python) run in the interpreter an environment variable names,
# else python3 on the PATH. No file that runs one is in CRAN's set (sets.R).
# Where the variable is set the check must run: the CI job that installs the
# Python side
# (.github/workflows/R-CMD-check.yaml) sets CELLUCID_PYTHON,
# CELLUCID_ANNDATA_PYTHON and CELLUCID_MUDATA_PYTHON, so there an interpreter
# that cannot import what a check needs is an error, not a skip. Where none is
# set (every other job, a user's machine) a test without a Python is skipped,
# saying what it needs.

# The first interpreter of those `variables` name, then python3, that runs
# `check` (Python source; it exits 0), or NULL.
find_python <- function(check, variables) {
  candidates <- c(Sys.getenv(variables), Sys.which("python3"))
  for (candidate in unique(candidates[nzchar(candidates)])) {
    status <- suppressWarnings(system2(candidate, c("-c", shQuote(check)), stdout = FALSE, stderr = FALSE))
    if (identical(status, 0L)) return(candidate)
  }
  NULL
}

# An error when `variables[[1]]`, the one that names this check's Python, is
# set: it names an interpreter without `needs`.
refuse_named_python <- function(variables, needs) {
  named <- Sys.getenv(variables[[1L]])
  if (nzchar(named)) {
    stop(variables[[1L]], " names '", named, "', which has no ", needs, ".", call. = FALSE)
  }
}

# The Python of a test that needs one: skipped without one.
require_python <- function(check, variables, needs) {
  python <- find_python(check, variables)
  if (is.null(python)) {
    refuse_named_python(variables, needs)
    testthat::skip(paste0("no Python with ", needs, " (set ", variables[[1L]], ")"))
  }
  python
}

# The last line `script` of testthat/python writes on its standard output,
# given `...`; a script that fails fails the test. What Python or a package
# says beside it, on the standard error, is no part of the answer: zarr-python
# ends with a notice there where the machine is slow to stop its thread. It is
# in the words of a failure, with everything else said.
python_answer <- function(python, script, ...) {
  beside <- tempfile("cellucid_python_said_")
  on.exit(unlink(beside), add = TRUE)
  answer <- suppressWarnings(system2(
    python, shQuote(c(testthat::test_path("python", script), ...)), stdout = TRUE, stderr = beside
  ))
  said <- paste(c(answer, readLines(beside, warn = FALSE, encoding = "UTF-8")), collapse = "\n")
  testthat::expect_null(attr(answer, "status"), info = paste(script, said, sep = "\n"))
  if (length(answer) == 0L) paste(script, "answered nothing:", said) else answer[[length(answer)]]
}

# The Python of a check a test adds when one is found (NULL: left out).
optional_python <- function(check, variables, needs) {
  python <- find_python(check, variables)
  if (is.null(python)) refuse_named_python(variables, needs)
  python
}

# A Python with zarr-python 3, for expect_same_arrays(): looked for once a
# run of the suite (each look starts an interpreter).
zarr_python <- function() {
  if (is.null(same_arrays$python)) {
    same_arrays$python <- list(optional_python(
      "import zarr, sys; sys.exit(int(zarr.__version__.split('.')[0]) < 3)",
      c("CELLUCID_ANNDATA_PYTHON", "CELLUCID_PYTHON"), "zarr-python 3"
    ))
  }
  same_arrays$python[[1L]]
}

memory_store_of <- function(components, cache_bytes = 268435456) {
  plan <- cellucid:::.plan_dataset(components)
  store <- cellucid:::.store_open_memory(2L, cache_bytes)
  plan$write(store)
  cellucid:::.store_close(store)
  cellucid:::.store_laid_out(store, timeout = 300)
  store
}

# The store cellucid_view() and cellucid_serve() serve `data` from (R/viewer-api.R .serve_object()).
served_store_of <- function(data, ..., cache_bytes = 268435456) {
  viewer <- new.env()
  suppressMessages(cellucid:::.serve_object(viewer, data, list(dataset_id = "s", dataset_name = "S", ...), "s", quiet = TRUE, cache_bytes = cache_bytes))
  viewer$store
}
