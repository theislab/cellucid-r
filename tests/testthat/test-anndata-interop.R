# The store is read back by Python's anndata, the reference implementation of
# the format, and compared with what R put in, value for value. The test runs
# wherever a Python with anndata is found: the interpreter named by the
# CELLUCID_ANNDATA_PYTHON environment variable, else CELLUCID_PYTHON, else
# python3 on the PATH (require_python(), helper-objects.R). It is skipped
# otherwise, and on CRAN; where CELLUCID_ANNDATA_PYTHON names an interpreter
# without them it fails.

# A Python whose anndata reads both Zarr formats: zarr-python 3 (zarr-python 2
# reads Zarr format 2 only, and answers a format 3 store "nothing found").
anndata_python <- function() {
  require_python(
    "import anndata, zarr; assert int(zarr.__version__.split('.')[0]) >= 3",
    c("CELLUCID_ANNDATA_PYTHON", "CELLUCID_PYTHON"), "anndata and zarr-python 3"
  )
}

# The outlier quantiles of the categorical obs columns with a category of 3
# cells (the rule itself is pinned by test-latent-outliers-conformance.R);
# NaN is null, as read_with_anndata.py reads it.
interop_outlier_fields <- function(args) {
  stored <- cellucid:::.stored_outlier_quantiles(args$obs, "X_pca", args$embeddings$X_pca, 3L)
  expect_identical(names(stored$fields), c("cluster", "batch", "flag"))
  lapply(stored$fields, function(field) {
    lapply(field$value, function(value) if (is.nan(value)) NULL else value)
  })
}

# `counts`: X holds counts, so the cells' totals are written (R/total-counts.R).
interop_expected <- function(args, x_dtype = "float32", counts = FALSE) {
  obs <- lapply(args$obs, function(column) {
    if (is.factor(column)) {
      codes <- as.integer(column) - 1L
      codes[is.na(codes)] <- -1L
      list(kind = "categorical", categories = levels(column), codes = codes, ordered = is.ordered(column))
    } else if (is.character(column) && anyDuplicated(column)) {
      categories <- sort(unique(column), method = "radix")
      list(kind = "categorical", categories = categories, codes = match(column, categories) - 1L, ordered = FALSE)
    } else {
      list(kind = "values", values = lapply(column, function(value) if (is.na(value)) NULL else value))
    }
  })
  if (counts) obs$total_counts <- list(kind = "values", values = as.list(as.numeric(Matrix::rowSums(args$gene_expression))))
  rows <- function(matrix) lapply(seq_len(nrow(matrix)), function(row) as.numeric(matrix[row, ]))
  list(
    obs_names = rownames(args$gene_expression),
    var_names = rownames(args$var),
    obs = obs,
    X = rows(as.matrix(args$gene_expression)),
    X_format = "csc",
    X_dtype = x_dtype,
    X_nnz = sum(args$gene_expression != 0),
    obsm = lapply(args$embeddings, rows),
    connectivities = rows(as.matrix(args$connectivities)),
    uns = list(
      title = args$dataset_name,
      cellucid = c(list(
        schema = 1L,
        id = args$dataset_id,
        name = args$dataset_name,
        citation = list(text = args$citation_text),
        defaults = list(
          embedding2d = "X_umap",
          latentKey = "X_pca",
          obsKeys = list("cluster", "score"),
          centroidMinPoints = 3L
        ),
        outlierQuantiles = list(
          latentKey = "X_pca",
          minPoints = 3L,
          fields = interop_outlier_fields(args)
        )
      ), if (counts) list(totalCounts = list(field = "total_counts", over = "stored genes")))
    )
  )
}

test_that("Python's anndata reads the folder and the .zarr.zip, Zarr format 2 and 3, without a warning", {
  skip_if_not_installed("Matrix")
  python <- anndata_python()
  script <- testthat::test_path("python", "read_with_anndata.py")

  args <- prepare_fixture(file.path(tempfile("cellucid_interop_"), "fixture.zarr"))
  # A stored zero is no value: anndata reads one fewer stored value.
  args$gene_expression@x[[3L]] <- 0
  args$citation_text <- "Doe et al."
  args$embedding_defaults <- c("2d" = "X_umap")
  args$latent_key <- "X_pca"
  args$obs_keys <- c("cluster", "score")
  args$centroid_min_points <- 3
  expected_path <- tempfile(fileext = ".json")
  jsonlite::write_json(
    interop_expected(args), expected_path,
    auto_unbox = TRUE, null = "null", digits = I(17)
  )

  folder <- dirname(args$out_path)
  # The cells as given and in priority order (the default), each format.
  for (order in list(NULL, 0)) {
    for (zarr_format in c(2L, 3L)) {
      for (format in c("zarr", "zarr.zip")) {
        label <- if (is.null(order)) "given" else "priority"
        args$out_path <- file.path(folder, paste0("fixture-", label, "-v", zarr_format, ".", format))
        args$format <- format
        args$zarr_format <- zarr_format
        args["priority_seed"] <- list(order)
        store <- suppressMessages(do.call(cellucid_prepare, args))
        output <- suppressWarnings(system2(
          python, c(shQuote(script), shQuote(store), shQuote(expected_path)),
          stdout = TRUE, stderr = TRUE
        ))
        expect_identical(output[length(output)], "ok", info = paste(label, format, zarr_format, paste(output, collapse = "\n")))
      }
    }
  }
})

test_that("Scanpy's graph tools read the graph through its record, which prepare() in Python writes the same", {
  skip_without_sce()
  python <- require_python("import scanpy, cellucid", c("CELLUCID_SCANPY_PYTHON", "CELLUCID_PYTHON"), "scanpy and cellucid")
  set.seed(4)
  n_cells <- 60L
  object <- SingleCellExperiment::SingleCellExperiment(
    list(counts = Matrix::rsparsematrix(20L, n_cells, 0.3, rand.x = function(n) as.double(rpois(n, 3) + 1))),
    reducedDims = list(X_scvi = matrix(rnorm(n_cells * 6L), n_cells, 6L))
  )
  colnames(object) <- paste0("cell", seq_len(n_cells))
  rownames(object) <- paste0("gene", seq_len(20L))
  # The exact 8 nearest cells of the latent space, made undirected: the graph and its record as zellkonverter carries them.
  nearest <- t(apply(as.matrix(stats::dist(SingleCellExperiment::reducedDim(object, "X_scvi"))), 1L, function(row) order(row)[2:9]))
  graph <- Matrix::sparseMatrix(i = rep(seq_len(n_cells), 8L), j = as.vector(nearest), x = 1, dims = c(n_cells, n_cells))
  SingleCellExperiment::colPair(object, "connectivities") <- methods::as(graph | Matrix::t(graph), "dMatrix")
  record <- list(
    connectivities_key = "connectivities", distances_key = "distances",
    params = list(n_neighbors = 8L, method = "umap", random_state = 0L, metric = "minkowski", use_rep = "X_scvi", metric_kwds = list(p = 2.5))
  )
  object@metadata$neighbors <- record
  store <- suppressMessages(cellucid_prepare(file.path(tempfile("cellucid_graph_"), "graph.zarr"), "zarr", data = object, dataset_id = "graph", dataset_name = "Graph"))
  record_path <- tempfile(fileext = ".json")
  jsonlite::write_json(record, record_path, auto_unbox = TRUE, digits = I(17))
  output <- suppressWarnings(system2(
    python, c(shQuote(testthat::test_path("python", "scanpy_graph_tools.py")), shQuote(store), shQuote(record_path)),
    stdout = TRUE, stderr = TRUE
  ))
  expect_identical(output[length(output)], "ok", info = paste(output, collapse = "\n"))
})

test_that("Python's anndata reads integer counts above 2^24 back exactly, as float64", {
  skip_if_not_installed("Matrix")
  python <- anndata_python()
  script <- testthat::test_path("python", "read_with_anndata.py")

  args <- prepare_fixture(file.path(tempfile("cellucid_interop_"), "counts.zarr"))
  args$gene_expression@x <- c(1, 2, 3, 2^24 + 1, 5, 6, 7, 2^30, 9)
  args$citation_text <- "Doe et al."
  args$embedding_defaults <- c("2d" = "X_umap")
  args$latent_key <- "X_pca"
  args$obs_keys <- c("cluster", "score")
  args$centroid_min_points <- 3
  expected_path <- tempfile(fileext = ".json")
  jsonlite::write_json(
    interop_expected(args, x_dtype = "float64", counts = TRUE), expected_path,
    auto_unbox = TRUE, null = "null", digits = I(17)
  )
  store <- suppressMessages(do.call(cellucid_prepare, args))
  output <- suppressWarnings(system2(
    python, c(shQuote(script), shQuote(store), shQuote(expected_path)),
    stdout = TRUE, stderr = TRUE
  ))
  expect_identical(output[length(output)], "ok", info = paste(output, collapse = "\n"))
})
