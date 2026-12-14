# scanpy's records that name an obs column, and what follows a column an
# apply renames: the one rule the web app, cellucid-python and this package
# hold (inst/computed_structures.json `groupings`, the web app's
# data/anndata/structure-homes.js GROUPINGS).
#
# A kind of record names the column in some of its members (`names`: a
# Marker genes record's params$groupby, a dendrogram's groupby, PAGA's
# groups, an embedding density's covariate, the doublet scores'
# batched_by), each one text (a character of length one, or a list of one),
# and scanpy may key it by the column (`key`: dendrogram_<column>,
# <column>_sizes). A record kept where the object keeps uns (Seurat misc,
# metadata(x), a data frame's attributes) is of the first kind whose names
# and holds it holds all; one under a key a kind keys by the column is of
# that kind.
#
# When an apply renames a column, every such record names it by its new
# name, in the form it was, and one keyed by the column moves to the key of
# its new name, replacing what the object held there (as a renamed column's
# colors do: .object_with_relabels). A record of any other structure is
# left as it is: nothing in it is taken for a column's name.

# Where a kind's key puts the column's name.
.grouping_column <- "<column>"

# The kinds of scanpy record that name a column, by id: each title (the
# words the renamed column's note names it by), calls, key (or NULL), names
# and holds (paths below the record).
.groupings <- function() .computed_structures()$groupings

# What goes with a column an apply renames, the note of its column-renamed
# row: its colors, and the kinds of .groupings() by their titles, each once
# in the table's order (the web app's renamedColumnNote, cellucid-python's
# renamed_column_note()).
.renamed_column_note <- function() {
  titles <- unique(vapply(.groupings(), function(row) row$title, character(1), USE.NAMES = FALSE))
  paste0("Its colors and scanpy's records that name it (", paste(titles, collapse = ", "),
         ") name it anew; uns records of other structures are left as they are.")
}

# Each name a record may give an obs column by that names another column
# once this apply is made, to that column's name there (the web app's
# columnNamesAfter), as a named character (old name naming the new one): a
# column this apply renames (`rename`), to its new name; a name an earlier
# apply renamed (`earlier`, Provenance$renamed oldest first, followed
# through every later one) that the object does not hold, to the name its
# column has now, as this apply leaves it (a record written now names a
# column by the session's key, which an earlier apply of another step may
# have renamed). `columns`: the object's obs columns, the computed ones the
# apply writes among them.
.column_names_after <- function(columns, rename, earlier) {
  now <- character()
  for (entry in earlier) {
    if (!identical(entry$kind, "column")) next
    now[now == entry$from] <- entry$to
    now[[entry$from]] <- entry$to
  }
  names_after <- rename
  for (name in names(now)) {
    current <- now[[name]]
    if (!name %in% columns && current %in% columns) {
      names_after[[name]] <- if (current %in% names(rename)) rename[[current]] else current
    }
  }
  names_after
}

# The key a record under `key` moves to once the columns `names_after`
# renames are renamed (a kind scanpy keys by its column, of a column
# renamed), or NULL when it stays.
.moved_grouping_key <- function(key, names_after) {
  for (row in .groupings()) {
    if (is.null(row$key)) next
    parts <- strsplit(row$key, .grouping_column, fixed = TRUE)[[1L]]
    before <- parts[[1L]]
    after <- if (length(parts) > 1L) parts[[2L]] else ""
    if (nchar(key) <= nchar(before) + nchar(after) || !startsWith(key, before) || !endsWith(key, after)) next
    column <- substr(key, nchar(before) + 1L, nchar(key) - nchar(after))
    if (column %in% names(names_after)) return(paste0(before, names_after[[column]], after))
  }
  NULL
}

# The member of `record` at `path` (a list of member names), or NULL.
.grouping_member <- function(record, path) {
  value <- record
  for (member in path) {
    if (!is.list(value) || is.null(names(value)) || !member %in% names(value)) return(NULL)
    value <- value[[member]]
  }
  value
}

# The kind of record `record` is that names a column by a member, told by
# the members it holds, or NULL.
.grouping_of <- function(record) {
  if (!is.list(record) || is.null(names(record))) return(NULL)
  for (row in .groupings()) {
    if (length(row$names) == 0L) next
    paths <- c(row$names, row$holds)
    if (all(vapply(paths, function(path) !is.null(.grouping_member(record, unlist(path))), TRUE))) return(row)
  }
  NULL
}

# A column's name as a member holds it: one text (a character of length one,
# or a list of one, as scanpy keeps a dendrogram's groupby); NULL otherwise.
.grouping_name <- function(value) {
  if (is.list(value) && length(value) == 1L) value <- value[[1L]]
  if (is.character(value) && length(value) == 1L && !is.na(value)) value else NULL
}

# `record` with each member of its kind that names a column `names_after`
# renames naming the new one, in its form; `record` itself when it names
# none.
.renamed_grouping <- function(record, names_after) {
  row <- if (length(names_after) > 0L) .grouping_of(record)
  if (is.null(row)) return(record)
  for (path in row$names) {
    path <- unlist(path)
    value <- .grouping_member(record, path)
    name <- .grouping_name(value)
    if (is.null(name) || !name %in% names(names_after)) next
    to <- names_after[[name]]
    record[[path]] <- if (is.list(value)) list(to) else to
  }
  record
}

# The object with every record of scanpy's it keeps where it keeps uns
# naming each column `names_after` renames by its new name, and each keyed
# by such a column under the key of the new name, replacing what was there;
# every other record, the cellucid record among them, as it is.
.object_with_renamed_groupings <- function(data, names_after) {
  if (length(names_after) == 0L) return(data)
  keys <- setdiff(.object_uns_keys(data), "cellucid")
  moved <- list()
  for (key in keys) {
    to <- .moved_grouping_key(key, names_after)
    if (!is.null(to)) moved[[key]] <- to
  }
  values <- list()
  for (key in names(moved)) values[key] <- list(NULL)
  for (key in setdiff(keys, names(moved))) {
    held <- .object_uns(data, key)
    renamed <- .renamed_grouping(held, names_after)
    if (!identical(renamed, held)) values[[key]] <- renamed
  }
  for (key in names(moved)) values[[moved[[key]]]] <- .renamed_grouping(.object_uns(data, key), names_after)
  .object_with_uns(data, values)
}
