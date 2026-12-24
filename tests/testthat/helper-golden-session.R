# The shared golden history (fixtures/history_golden, written by the web
# repository's scripts/generate-history-golden.mjs; cellucid-python and
# cellucid-r each hold a copy the tests compare with it byte for byte), read
# by test-sessions.R and test-session-computed.R: the file, what reading it
# must give (history_golden.expected.json) and the dataset it was saved on.

golden_path <- function(name = "history_golden.cellucid-session") testthat::test_path("fixtures", "history_golden", name)
# What reading the golden's files gives, read once a process: every test reads the same files. Each test changes its
# own copy of it (R copies a value on change), and the session's environments only remember what its reader made,
# so every test sees what a fresh read gives.
golden_read <- new.env(parent = emptyenv())
golden_once <- function(name, read) {
  if (!exists(name, envir = golden_read, inherits = FALSE)) assign(name, read(), envir = golden_read)
  get(name, envir = golden_read, inherits = FALSE)
}
golden_expected <- function() golden_once("expected", function() jsonlite::read_json(golden_path("history_golden.expected.json"), simplifyVector = FALSE))
# The golden session's SHA-256, which names the file in a session, a plan and an apply record.
golden_sha256 <- function() cellucid_file_sha256(golden_path())
golden <- function() golden_once("session", function() cellucid_read_session(golden_path()))

# The dataset the golden session was saved on, as expected.json describes it:
# a SingleCellExperiment of its counts (X, cells by genes, as genes by
# cells), its var (rowData) and its obs; its reducedDim umap is obsm X_umap.
golden_sce <- function(dataset = golden_expected()$dataset) {
  cells <- unlist(dataset$obs_names)
  obs <- S4Vectors::DataFrame(row.names = cells)
  for (name in names(dataset$obs)) {
    column <- dataset$obs[[name]]
    categories <- unlist(column$categories)
    obs[[name]] <- factor(categories[unlist(column$codes) + 1L], levels = categories)
  }
  object <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = golden_counts(dataset$X, unlist(dataset$var_names), cells)), colData = obs)
  for (name in names(dataset$var)) SummarizedExperiment::rowData(object)[[name]] <- unlist(dataset$var[[name]])
  SingleCellExperiment::reducedDim(object, "umap") <- golden_umap(dataset)
  object
}

# A CSR matrix of cells by genes (expected.json's X) as a genes by cells dgCMatrix.
golden_counts <- function(x, genes, cells) {
  Matrix::sparseMatrix(i = as.integer(unlist(x$indices)) + 1L, p = as.integer(unlist(x$indptr)), x = as.double(unlist(x$data)),
                       dims = c(length(genes), length(cells)), dimnames = list(genes, cells))
}

golden_umap <- function(dataset) do.call(rbind, lapply(dataset$obsm$X_umap, function(row) as.double(unlist(row))))
