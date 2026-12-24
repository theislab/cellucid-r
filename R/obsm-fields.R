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
# - An array whose columns the object names where it keeps uns is a table of
#   named columns too (denoised_proteins[CD3]): .obsm_name_lists() says where
#   the names are, and a list that is not one name a column, each once
#   (.obsm_column_names()), names none.
# - A key of that form held by an obs column is that column: the obsm column
#   is not offered under it.
# - A field key names an obsm column when exactly one way of splitting it at
#   a "[" before its final "]" names one; a name two columns would share is
#   offered for neither. No order of the obsm keys is consulted.
#
# An entry is what the rule knows of one obsm element: list(key, kind =
# "array", width) or list(key, kind = "frame", columns), a data frame or an
# array of named columns.

.obsm_array_column <- "^(0|[1-9][0-9]*)$"

# The uns lists scvi-tools' totalVI keeps the columns' names of its arrays in, by the array's name.
.totalvi_name_lists <- list(
  protein_expression = "protein_names",
  denoised_proteins = c("totalVI_proteins", "protein_names"),
  denoised_genes = "totalVI_genes"
)

# The uns keys that may name the columns of the obsm array `key`, the first
# that does being the one: <key>_columns, where Palantir keeps the names of a
# table it stores as an array, then totalVI's. An R object holds the array
# under its name with X_ (X_protein_expression), so a key with that prefix is
# asked for without it as well.
.obsm_name_lists <- function(key) {
  bare <- sub("^X_", "", key)
  unique(c(paste0(key, "_columns"), paste0(bare, "_columns"), .totalvi_name_lists[[bare]]))
}

# The names a list gives an array of `width` columns: the list as it is when
# it holds one text a column, none empty and each once; NULL otherwise, and
# the columns are then named by their numbers.
.obsm_column_names <- function(names, width) {
  if (!is.character(names) || width == 0L || length(names) != width || anyNA(names) || any(!nzchar(names)) || anyDuplicated(names)) return(NULL)
  as.vector(names)
}

# The list that names the columns of each matrix of `obsm` that has one, by
# the matrix's key: list(listed = <the uns key>, names). `held(key)` is what
# the object keeps under an uns key (Seurat misc, metadata(x)).
.held_column_names <- function(obsm, held) {
  out <- list()
  for (key in names(obsm)) {
    value <- obsm[[key]]
    if (is.data.frame(value) || is.null(dim(value))) next
    for (listed in .obsm_name_lists(key)) {
      names <- .obsm_column_names(held(listed), ncol(value))
      if (is.null(names)) next
      out[[key]] <- list(listed = listed, names = names)
      break
    }
  }
  out
}

# The uns entries naming the columns of the matrices written: those whose
# matrix is written as wide as it is named (one given in its place may be
# another).
.written_column_names <- function(held, matrices) {
  written <- list()
  for (key in names(held)) {
    if (key %in% names(matrices) && ncol(matrices[[key]]) == length(held[[key]]$names)) written[[held[[key]]$listed]] <- .uns_strings(held[[key]]$names)
  }
  written
}

.obsm_column_key <- function(key, column) paste0(key, "[", column, "]")

.obsm_require_entry <- function(entry, index) {
  if (!is.list(entry) || !.is_json_string(entry$key) || !nzchar(entry$key)) {
    .argument_refused("argument-obsm-entry", "obsm entry ", index - 1L, " names its key, a non-empty string.")
  }
  if (identical(entry$kind, "array")) {
    width <- entry$width
    if (!is.numeric(width) || length(width) != 1L || is.na(width) || width < 0 || width != round(width)) {
      .argument_refused("argument-obsm-entry", "obsm['", entry$key, "'] has a width of whole columns.")
    }
    return(entry)
  }
  if (identical(entry$kind, "frame")) {
    if (length(entry$columns) > 0L && !is.character(unlist(entry$columns))) {
      .argument_refused("argument-obsm-entry", "obsm['", entry$key, "'] lists its columns by name.")
    }
    return(entry)
  }
  .argument_refused("argument-obsm-entry", "obsm['", entry$key, "'] is an array or a frame, not '", format(entry$kind), "'.")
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
# vectors and data frames, an object's view): an array's width, or its
# columns by the names the object keeps for them (`named`,
# .held_column_names()), a data frame's columns.
.obsm_entries_of <- function(obsm, named = list()) {
  lapply(names(obsm), function(key) {
    value <- obsm[[key]]
    if (is.data.frame(value)) return(list(key = key, kind = "frame", columns = names(value)))
    if (!is.null(named[[key]])) return(list(key = key, kind = "frame", columns = named[[key]]$names))
    list(key = key, kind = "array", width = if (is.null(dim(value))) 1L else ncol(value))
  })
}

# One obsm column's values, by the rule: list(key, column) from
# .parse_obsm_column_key over the same obsm and the same `held` names.
.obsm_column_values <- function(obsm, named, held = list()) {
  value <- obsm[[named$key]]
  if (is.data.frame(value)) return(value[[named$column]])
  if (is.null(dim(value))) return(value)
  value[, if (is.character(named$column)) match(named$column, held[[named$key]]$names) else named$column + 1L]
}
