# Turning what an R caller passes for a matrix -- a base matrix, a data
# frame of numeric columns, or a Matrix::Matrix -- into the storage this
# package computes on.

# A data frame stands in for a numeric matrix when every one of its columns is
# a native numeric vector, because as.matrix() then produces exactly the matrix
# the caller would have built by hand. A classed column does not qualify: it
# carries meaning in its attributes that the matrix drops, so what the store
# would hold is not what the caller passed.
#
# The two terms catch different classes, and the second is the one that earns
# its place. `is.numeric()` is an internal generic, and base R answers FALSE
# for Date, POSIXct, difftime, and factor, so those never reach the second
# term at all. What reaches it is every classed numeric that has no
# is.numeric() method -- units::units, bit64::integer64, and any S3 class a
# caller wrote -- where the attribute is the only thing that says what the
# numbers mean. as.matrix() drops it silently: a data frame of one meter
# column and one kilometre column becomes a matrix of equal numbers, and the
# store holds a 45-degree vector where the caller's data points 0.06
# degrees off axis. There is no later check that can notice, because by then
# the values are ordinary finite doubles.
#
# This is the one rule for every input that accepts a data frame in place of
# a matrix -- gene_expression, the embeddings, and the vector fields -- so the
# same input cannot be refused on one of them and accepted on another.
.is_numeric_data_frame <- function(x) {
  is.data.frame(x) &&
    all(vapply(x, function(column) {
      is.numeric(column) && !is.object(column)
    }, logical(1)))
}

# The largest finite IEEE 754 binary32 value. Every matrix is stored as
# float32 (expression may be float64, but must fit the same range), and a
# larger magnitude would be stored as an infinity.
.float32_max_magnitude <- (2 - 2^-23) * 2^127

# Every value finite and within the float32 range; `missing`: or a missing
# value (NA, NaN), which an expression matrix stores and the viewer draws
# neutral gray. Returns the extent measured.
.require_finite_float32 <- function(values, name, positions = TRUE, missing = FALSE) {
  # One pass over the values with no copy (src/extent.c). The values are
  # inspected one by one only to describe a problem.
  if (length(values) == 0L) {
    return(invisible(c(Inf, -Inf, 0, 0, 1, 0)))
  }
  extent <- .native_extent(values)
  if (extent[[3L]] > if (missing) extent[[6L]] else 0) {
    .argument_refused(
      "argument-not-finite",
      if (missing) .finite_or_missing(name) else paste0(name, " must contain only finite values. "),
      .describe_non_finite(values, name, positions = positions, missing = missing)
    )
  }
  .require_float32_range(extent, name)
  invisible(extent)
}

.finite_or_missing <- function(name) {
  paste0(name, " must hold numbers within the float32 range, or NA where a value is missing. ")
}

# `extent` (.native_extent()) within the float32 range; one of no finite value is.
.require_float32_range <- function(extent, name) {
  if (is.finite(extent[[1L]]) && max(abs(extent[1:2])) > .float32_max_magnitude) {
    .argument_refused(
      "argument-not-finite",
      name, " holds values beyond the float32 range (magnitude above ",
      "3.4e38), which would be stored as infinities."
    )
  }
}

# Each cell (row) of a per-cell matrix placed -- finite in every column and
# within the float32 range -- or not placed: a row holding NaN (or NA, or an
# infinity) is a cell the array has no value for (an embedding computed on
# some of the cells), stored as given and not drawn by the viewer in that
# embedding. At least one cell is placed. The rule of the Python writer
# (_require_placed_float32 in prepare_data/_inputs.py), in its words.
.require_placed_float32 <- function(x, name) {
  if (length(x) == 0L) {
    return(invisible(NULL))
  }
  extent <- .native_extent(x)
  if (extent[[3L]] == 0 && max(abs(extent[1:2])) <= .float32_max_magnitude) {
    return(invisible(NULL))
  }
  placed <- rowSums(!is.finite(x)) == 0L
  if (!any(placed)) {
    .argument_refused(
      "argument-no-cell-placed",
      name, ": no cell has a value in every column (NaN or infinite). A cell whose row ",
      "holds NaN is a cell the array has no value for; at least one cell needs finite values. ",
      "Leave the array out, or fill its missing values."
    )
  }
  if (max(abs(range(x[placed, , drop = FALSE]))) > .float32_max_magnitude) {
    .argument_refused(
      "argument-not-finite",
      name, " holds values beyond the float32 range (magnitude above ",
      "3.4e38), which would be stored as infinities."
    )
  }
  invisible(NULL)
}

# A numeric matrix with one row per cell: an embedding or a vector field. A
# plain numeric vector is the one column it declares. A row holding NaN is a
# cell the array does not place (.require_placed_float32()).
.as_cell_matrix <- function(x, name) {
  if (is.numeric(x) && !is.object(x) && is.null(dim(x))) {
    x <- matrix(x, ncol = 1L)
  } else if (.is_numeric_data_frame(x) || inherits(x, "Matrix")) {
    x <- as.matrix(x)
  } else if (!is.matrix(x) || !is.numeric(x) || is.object(x)) {
    .argument_refused("argument-not-numbers", name, " must be a real numeric matrix or vector.")
  }
  storage.mode(x) <- "double"
  .require_placed_float32(x, name)
  x
}

# The largest integer float32 holds exactly. Integer counts above it are
# stored as float64, so every count reads back as it was given.
.float32_exact_integer_limit <- 2^24

# The dtype the expression matrix is stored in: float32, unless every value
# is a whole number and one exceeds 2^24 in magnitude, which float32 cannot
# hold exactly -- then the whole matrix is float64. `values` are the stored
# values (a sparse matrix's non-zeros, a dense matrix's every value) of the
# genes that are stored, after gene_identifiers has chosen them, so a large
# count in a gene left out does not widen the genes kept. This is the rule of
# the Python writer (stored_expression in prepare_data/_inputs.py) for the
# types R has: an integer matrix is whole numbers by type, a double matrix
# when every value is, and a logical one never exceeds 1.
.expression_dtype <- function(values, extent = NULL) {
  if (length(values) == 0L) {
    return("<f4")
  }
  if (is.null(extent)) extent <- .native_extent(values)
  if (!is.finite(extent[[1L]]) || max(abs(extent[1:2])) <= .float32_exact_integer_limit) {
    return("<f4")
  }
  if (.native_extent(values, whole = TRUE)[[5L]] == 1) "<f8" else "<f4"
}

# Whether `x` is a base matrix of numbers or of TRUE and FALSE.
.is_base_numeric_matrix <- function(x) is.matrix(x) && (is.numeric(x) || is.logical(x)) && !is.object(x)

# A Matrix object or a base numeric matrix as a dgCMatrix of the values it
# holds, its names kept: a pattern's as 1, a dense one's all but 0 (NA and NaN
# among them). The one way here to that class. Matrix is loaded first, since R
# knows its classes only then, and a base matrix becomes a sparse one before it
# is anything else: the Matrix that R 4.1 comes with turns none into a "dMatrix".
.as_dgcmatrix <- function(x) {
  if (!requireNamespace("Matrix", quietly = TRUE)) {
    .argument_refused("argument-package-missing", "A sparse matrix or a neighbor graph needs the Matrix package: install.packages(\"Matrix\").")
  }
  if (is.matrix(x)) x <- methods::as(x, "CsparseMatrix")
  methods::as(methods::as(methods::as(x, "dMatrix"), "generalMatrix"), "CsparseMatrix")
}

# The expression matrix, cells x genes, as either a column-compressed sparse
# matrix (dgCMatrix: its columns are genes, which is exactly AnnData's
# gene-major csc_matrix) or a dense base matrix of doubles. A stored zero of a
# sparse matrix is no value and is dropped; NA and NaN are a missing value and
# are kept. Returns list(matrix, extent):
# the one-pass extent of its stored values (src/extent.c), which also decides
# its dtype (.expression_dtype()).
.as_expression_matrix <- function(x, name) {
  if (inherits(x, "sparseMatrix")) {
    if (inherits(x, "nMatrix")) {
      .argument_refused("argument-not-numbers", name, " must hold numbers, not a pattern of non-zeros (", class(x)[[1L]],
                        "). Multiply it by 1 for a matrix of 0 and 1.")
    }
    if (!methods::is(x, "dgCMatrix")) x <- .as_dgcmatrix(x)
    extent <- .require_finite_float32(x@x, name, positions = FALSE, missing = TRUE)
    # A stored zero is dropped; a matrix with none is kept as it is, uncopied.
    if (length(x@x) > 0L && extent[[4L]] == 1) {
      x <- Matrix::drop0(x)
    }
    return(list(matrix = x, extent = extent))
  }
  if (inherits(x, "Matrix") || .is_numeric_data_frame(x)) {
    x <- as.matrix(x)
  } else if (!.is_base_numeric_matrix(x)) {
    .argument_refused("argument-expression-type", name, " must be a real numeric matrix, a Matrix::Matrix, or a matrix held outside R's memory (BPCells, DelayedArray).")
  }
  storage.mode(x) <- "double"
  list(matrix = x, extent = .require_finite_float32(x, name, missing = TRUE))
}
