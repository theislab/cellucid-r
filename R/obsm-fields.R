# The name rule of an obsm column field: one column of one obsm element
# offered as a field of the cells, named by its element's key and the
# column, <key>[<column>] (the web app's data/obsm-column-fields.js and
# cellucid-python's anndata_session/_obsm_fields.py hold the same rule;
# tests/testthat/fixtures/obsm_column_fields.json is the cases the three run).
#
# - Column i of an array is <key>[i], counted from 0 without leading zeros,
#   as NumPy indexes and the viewer spells layouts (X_pca[0,1]); a vector is
#   one column, <key>[0]. In R that is column i + 1 of the matrix.
# - A data frame's column is <key>[<name>], by its name.
# - A key of that form held by an obs column is that column: the obsm column
#   is not offered under it.
# - A field key names an obsm column when exactly one way of splitting it at
#   a "[" before its final "]" names one; a name two columns would share is
#   offered for neither. No order of the obsm keys is consulted.
#
# An entry is what the rule knows of one obsm element: list(key, kind =
# "array", width) or list(key, kind = "frame", columns).

.obsm_array_column <- "^(0|[1-9][0-9]*)$"

.obsm_column_key <- function(key, column) paste0(key, "[", column, "]")

.obsm_require_entry <- function(entry, index) {
  if (!is.list(entry) || !.is_json_string(entry$key) || !nzchar(entry$key)) {
    .abort("obsm entry ", index - 1L, " names its key, a non-empty string.")
  }
  if (identical(entry$kind, "array")) {
    width <- entry$width
    if (!is.numeric(width) || length(width) != 1L || is.na(width) || width < 0 || width != round(width)) {
      .abort("obsm['", entry$key, "'] has a width of whole columns.")
    }
    return(entry)
  }
  if (identical(entry$kind, "frame")) {
    if (length(entry$columns) > 0L && !is.character(unlist(entry$columns))) {
      .abort("obsm['", entry$key, "'] lists its columns by name.")
    }
    return(entry)
  }
  .abort("obsm['", entry$key, "'] is an array or a frame, not '", format(entry$kind), "'.")
}

# Each column of the entries, in their order and each element's columns in
# order: list(key, obsm, column), column an integer for an array (from 0) or
# a name for a frame.
.obsm_columns_of <- function(entries) {
  out <- list()
  for (index in seq_along(entries)) {
    entry <- .obsm_require_entry(entries[[index]], index)
    columns <- if (identical(entry$kind, "array")) {
      as.list(seq_len(entry$width) - 1L)
    } else {
      as.list(as.character(unlist(entry$columns)))
    }
    out <- c(out, lapply(columns, function(column) list(key = .obsm_column_key(entry$key, column), obsm = entry$key, column = column)))
  }
  out
}

# The obsm column fields of the entries and the columns not offered, each in
# its place with why: "obs" (an obs column holds the name) or "ambiguous" (a
# column of another element has it too). list(fields, unlisted).
.obsm_column_fields <- function(entries, obs_keys) {
  columns <- .obsm_columns_of(entries)
  keys <- vapply(columns, function(column) column$key, "")
  shared <- keys %in% keys[duplicated(keys)]
  in_obs <- keys %in% as.character(unlist(obs_keys))
  fields <- columns[!shared & !in_obs]
  unlisted <- lapply(which(shared | in_obs), function(at) c(columns[[at]], list(reason = if (shared[[at]]) "ambiguous" else "obs")))
  list(fields = fields, unlisted = unlisted)
}

# The obsm column a field key names among the entries, by the rule:
# list(key, column) for the one split of it whose key is an entry and whose
# column is one of that entry's; NULL when none is, or more than one.
# Whether obs holds the key is the caller's to ask first.
.parse_obsm_column_key <- function(field_key, entries) {
  if (!.is_json_string(field_key) || !endsWith(field_key, "]")) return(NULL)
  keys <- vapply(seq_along(entries), function(index) .obsm_require_entry(entries[[index]], index)$key, "")
  characters <- strsplit(field_key, "", fixed = TRUE)[[1L]]
  n <- length(characters)
  found <- NULL
  for (at in which(characters == "[")) {
    if (at == 1L || at >= n) next
    held <- match(paste(characters[seq_len(at - 1L)], collapse = ""), keys)
    if (is.na(held)) next
    entry <- entries[[held]]
    text <- if (at + 1L <= n - 1L) paste(characters[(at + 1L):(n - 1L)], collapse = "") else ""
    column <- NULL
    if (identical(entry$kind, "array")) {
      if (grepl(.obsm_array_column, text) && as.numeric(text) < entry$width) column <- as.integer(text)
    } else if (text %in% as.character(unlist(entry$columns))) {
      column <- text
    }
    if (is.null(column)) next
    if (!is.null(found)) return(NULL)
    found <- list(key = entry$key, column = column)
  }
  found
}

# Why a column is not offered as a field, in one sentence.
.unlisted_obsm_column_words <- function(item) {
  which <- if (is.numeric(item$column)) paste0("column ", item$column) else paste0("column '", item$column, "'")
  if (identical(item$reason, "obs")) {
    paste0("obsm['", item$obsm, "'] ", which, " is not listed: obs holds a column named ", item$key, ".")
  } else {
    paste0("obsm['", item$obsm, "'] ", which, " is not listed: ", item$key, " names a column of another obsm element too.")
  }
}

# The entries of obsm elements as R holds them (a list by key of matrices,
# vectors and data frames, an object's view): an array's width, a data
# frame's columns.
.obsm_entries_of <- function(obsm) {
  lapply(names(obsm), function(key) {
    value <- obsm[[key]]
    if (is.data.frame(value)) return(list(key = key, kind = "frame", columns = names(value)))
    list(key = key, kind = "array", width = if (is.null(dim(value))) 1L else ncol(value))
  })
}

# One obsm column's values, by the rule: list(key, column) from
# .parse_obsm_column_key over the same obsm.
.obsm_column_values <- function(obsm, named) {
  value <- obsm[[named$key]]
  if (is.data.frame(value)) return(value[[named$column]])
  if (is.null(dim(value))) return(value)
  value[, named$column + 1L]
}
