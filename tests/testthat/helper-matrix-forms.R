# A matrix of a shared conformance fixture, and the forms a caller passes one in.

# A fixture case's rows (null: a missing value), cells x genes.
case_matrix <- function(case) {
  values <- t(vapply(case$rows, function(row) {
    vapply(row, function(value) if (is.null(value)) NaN else as.numeric(value), numeric(1L))
  }, numeric(length(case$rows[[1L]]))))
  dimnames(values) <- list(paste0("c", seq_len(nrow(values))), paste0("g", seq_len(ncol(values))))
  values
}

# The matrix in each form a caller passes it, cells x genes or, of an object, genes x cells.
matrix_forms <- function(values) {
  sparse <- function(matrix) methods::as(Matrix::Matrix(matrix, sparse = TRUE), "generalMatrix")
  by_cell <- cellucid:::.feature_major
  forms <- list(
    `sparse, cells x genes` = sparse(values), `sparse, genes x cells` = by_cell(sparse(t(values))),
    `dense, cells x genes` = values, `dense, genes x cells` = by_cell(t(values))
  )
  if (requireNamespace("BPCells", quietly = TRUE)) {
    written <- getExportedValue("BPCells", "write_matrix_dir")(methods::as(sparse(t(values)), "IterableMatrix"), tempfile("cellucid_totals_"))
    forms$`BPCells, cells together` <- by_cell(written)
    forms$`BPCells, genes together` <- by_cell(getExportedValue("BPCells", "transpose_storage_order")(written, tempfile("cellucid_totals_")))
  }
  if (requireNamespace("DelayedArray", quietly = TRUE)) forms$DelayedArray <- by_cell(DelayedArray::DelayedArray(sparse(t(values))))
  forms
}
