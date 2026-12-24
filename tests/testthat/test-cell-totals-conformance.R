# What a matrix's first cells add up to is said of every expression matrix
# written or served by gene (R/cell-totals.R): every matrix of the shared
# conformance fixture gives the numbers it lists, from each form it comes in.
#
# tests/testthat/fixtures/cell_totals_conformance.json is a byte-identical copy
# of the web app's tests/fixtures/cell-totals-conformance.json, which its own
# writers and cellucid-python's are held to as well.

expect_totals <- function(said, totals, info) {
  if (is.null(totals)) return(expect_null(said, info = info))
  numbers <- function(rows) vapply(rows, function(row) vapply(row, as.numeric, numeric(1L)), numeric(6L))
  expect_false(is.null(said), info = info)
  if (is.null(said)) return(invisible(NULL))
  expect_equal(dim(numbers(said)), dim(numbers(totals)), info = info)
  expect_true(all(abs(numbers(said) - numbers(totals)) <= 1e-12 * numbers(totals)), info = info)
}

totals_arguments <- function(matrix, values, ...) {
  umap <- cbind(seq_len(nrow(values)), 0)
  c(list(gene_expression = matrix, embeddings = list(X_umap = umap), var = data.frame(row.names = colnames(values)), dataset_id = "t", dataset_name = "T"), list(...))
}

totals_written <- function(matrix, values, ...) {
  path <- file.path(tempfile("cellucid_totals_"), "data.zarr")
  store <- suppressMessages(do.call(cellucid_prepare, c(list(path, "zarr"), totals_arguments(matrix, values, ...))))
  store_json(store, file.path("X", ".zattrs"))$cellucid_cell_totals
}

test_that("the fixture is the web app's, byte for byte", {
  expect_shared_file("tests/testthat/fixtures/cell_totals_conformance.json", "tests/fixtures/cell-totals-conformance.json")
})

test_that("cellucid_prepare() and a viewer say what the first cells add up to, of each form of a matrix", {
  for (case in cellucid_read_fixture("cell_totals_conformance.json")$matrices) {
    values <- case_matrix(case)
    forms <- matrix_forms(values)
    for (form in names(forms)) {
      info <- paste(case$name, form, sep = ", ")
      # In blocks of a few cells or genes, a matrix held outside R's memory.
      local_mocked_bindings(.backed_block_values = 16)
      expect_totals(totals_written(forms[[form]], values), case$totals, info)
      expect_totals(totals_written(forms[[form]], values, priority_seed = NULL), case$totals, paste(info, "as given", sep = ", "))
      store <- suppressMessages(memory_store_of(cellucid:::.dataset_components(NULL, totals_arguments(forms[[form]], values))))
      said <- jsonlite::fromJSON(text_of(cellucid:::.store_get(store, "X/.zattrs")), simplifyVector = FALSE)$cellucid_cell_totals
      expect_totals(said, case$totals, paste(info, "served", sep = ", "))
    }
  }
})

test_that("the genes kept are the ones added up", {
  values <- case_matrix(cellucid_read_fixture("cell_totals_conformance.json")$matrices[[1L]])
  kept <- c("g7", "g2", "g4")
  forms <- matrix_forms(values)
  cut <- matrix_forms(values[, kept])
  for (form in names(forms)) {
    expect_totals(totals_written(forms[[form]], values, gene_identifiers = kept), totals_written(cut[[form]], values[, kept]), form)
  }
})
