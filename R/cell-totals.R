# What the first cells of an expression matrix add up to, said of the matrix as
# it is written or served by gene (its attribute `cellucid_cell_totals`).
#
# Values that never were whole numbers (TPM) show that they are logged by one
# sign alone: undone in the right base, every cell's add up to the same total.
# Stored by gene, whole cells lie all over the matrix, so the writer keeps what
# the first cells it was given add up to, read as they stand and as the log1p in
# e, 2 and 10: numbers alone, which the viewer judges
# (assets/js/data/anndata/cell-totals.js, log1p-evidence.js). cellucid-python
# writes the same numbers (prepare_data/_cell_totals.py), to the last digits in
# which two math libraries differ; one fixture holds the three to it
# (cell_totals_conformance.json), and the specification says what the attribute
# holds.

# How many cells are totaled, the first ones: as many as tell a half-precision
# matrix, whose totals are the least exact.
.totaled_cells <- 32L

# The ways the values are read: as they stand (NA), or as the log1p in e, 2 and
# 10, each by what turns a value into its natural log.
.totals_read_as <- c(NA, 1, log(2), log(10))

# The largest total recorded: one past it, which JSON may not hold, is said as
# it. No data adds up to it.
.largest_total <- 1e300

# list(cellucid_cell_totals =) of a matrix whose first `n_cells` cells hold
# `values`, each of the cell `cells` says (1-based): a row a cell, how many
# values above 0 it holds, the largest, and what they add up to read each way.
# NULL for whole numbers alone (counts), or where one lies below 0 (a scaled
# matrix), which no log1p gives.
.cell_totals <- function(cells, values, n_cells) {
  if (any(values < 0, na.rm = TRUE) || all(values == floor(values), na.rm = TRUE)) return(NULL)
  held <- which(values > 0)
  of_cell <- split(values[held], factor(cells[held], levels = seq_len(n_cells)))
  rows <- vapply(of_cell, function(own) {
    totals <- vapply(.totals_read_as, function(scale) sum(if (is.na(scale)) own else expm1(own * scale)), numeric(1L))
    c(length(own), max(own, 0), pmin(totals, .largest_total))
  }, numeric(2L + length(.totals_read_as)))
  list(cellucid_cell_totals = unname(t(rows)))
}

# What is said of an expression matrix (.expression_input()) stored in `dtype`:
# of the cells as its matrix holds them, before any order they are stored in,
# and of the genes kept.
.expression_cell_totals <- function(expression, dtype) {
  n_cells <- min(.expression_dims(expression)[[1L]], .totaled_cells)
  first <- .first_cell_values(expression, n_cells, single = identical(dtype, "<f4"))
  .cell_totals(first$cell, first$value, n_cells)
}

# The values its first `n_cells` cells hold of the genes kept, list(cell, value):
# in the order they are stored by gene, whatever order they were read in;
# `single`: as single precision holds them.
.first_cell_values <- function(expression, n_cells, single) {
  entries <- .first_cell_entries(expression, n_cells)
  gene <- if (is.null(expression$genes)) entries$gene else match(entries$gene, expression$genes)
  kept <- which(!is.na(gene))
  visit <- kept[order(entries$cell[kept], gene[kept], method = "radix")]
  values <- as.numeric(entries$value[visit])
  if (single) values <- readBin(writeBin(values, raw(), size = 4L), "double", length(values), size = 4L)
  list(cell = entries$cell[visit], value = values)
}

# The values the first `n_cells` cells hold: list(cell, gene, value), the cells
# and the matrix's genes 1-based. Never a pass over the matrix: a sparse
# genes x cells one holds them together, a cells x genes one among the first
# values of each gene, whose cells ascend, and one held outside R's memory gave
# those of `.totaled_cells` in its counting pass (.backed_counts()); of more, or
# with columns of it chosen (.expression_select_cells()), its first ones are read.
.first_cell_entries <- function(expression, n_cells) {
  matrix <- expression$matrix
  if (isTRUE(expression$backed)) {
    if (is.null(expression$columns) && n_cells <= .totaled_cells) return(expression$stats$first_cells)
    columns <- expression$columns %||% seq_len(ncol(matrix))
    chosen <- .backed_blocks(.subset_matrix(matrix, NULL, columns[seq_len(n_cells)]))
    return(.bind_entries(lapply(seq_len(chosen$n), function(k) .block_first_cells(chosen$read(k), n_cells))))
  }
  if (!expression$sparse) {
    rows <- if (expression$feature_major) matrix[, seq_len(n_cells), drop = FALSE] else t(matrix[seq_len(n_cells), , drop = FALSE])
    return(list(cell = rep(seq_len(n_cells), each = nrow(rows)), gene = rep.int(seq_len(nrow(rows)), n_cells), value = as.vector(rows)))
  }
  if (expression$feature_major) {
    at <- seq_len(matrix@p[[n_cells + 1L]])
    return(list(cell = rep.int(seq_len(n_cells), diff(matrix@p[seq_len(n_cells + 1L)])), gene = matrix@i[at] + 1L, value = matrix@x[at]))
  }
  held <- pmin.int(diff(matrix@p), n_cells)
  genes <- which(held > 0L)
  at <- sequence(held[genes], from = matrix@p[genes] + 1L)
  near <- matrix@i[at] < n_cells
  list(cell = matrix@i[at[near]] + 1L, gene = rep.int(genes, held[genes])[near], value = matrix@x[at[near]])
}

# Those of one block of a matrix held outside R's memory (.backed_blocks()).
.block_first_cells <- function(block, n_cells) {
  lines <- length(block$pointers) - 1L
  if (block$by_rows) {
    at <- which(block$index < n_cells)
    line <- findInterval(at - 1, block$pointers)
    return(list(cell = block$index[at] + 1L, gene = block$rows[line], value = block$values[at]))
  }
  own <- seq_len(max(0, min(lines, n_cells - block$col0)))
  at <- seq_len(block$pointers[[length(own) + 1L]])
  list(
    cell = as.integer(block$col0) + rep.int(own, diff(block$pointers[seq_len(length(own) + 1L)])),
    gene = block$rows[block$index[at] + 1L], value = block$values[at]
  )
}

.bind_entries <- function(parts) {
  part <- function(name) unlist(lapply(parts, `[[`, name))
  list(cell = as.integer(part("cell")), gene = as.integer(part("gene")), value = as.numeric(part("value")))
}
