# The names a step gives the columns of its computed tables.
#
# A table of the cells a computation made (an obsm data frame) offers each of
# its columns as a field, X_cnmf[Program 1] (R/obsm-fields.R), and a person
# may name one that is numbered: X_cnmf[Interferon], among the field-overlays
# value's renamedFields. No cell column has that name: the rename is of the
# table's column, and of the same column of every table its result keeps (a
# program's scores of the genes in varm['cnmf_scores'] beside its usages in
# obsm['X_cnmf']), by its place.
#
# A table the apply writes has the names of the step. One the object holds of
# the same result keeps the ones it has (a person may have named a column
# there) but for those the step says, and for one an earlier apply on the
# step's line gave that the person took back since (R/session-names.R). A name
# no file holds as a column's is written as one it does. The web app's copy
# (app/history/exports/anndata-copy.js planTableColumns) and cellucid-python
# (anndata_session/_table_columns.py) plan the same rows;
# tests/testthat/fixtures/computed_column_names.json holds the three to them.
#
# An R object holds a table as a matrix whose colnames are its columns, but
# for a Seurat reduction, whose columns Seurat names by its key: the table's
# are its misc$columns.

.table_words <- function(element) .computed_element_words(element$slot, element$key, element$modality)

# Of a column named: the tables it is in, and the name it has there where no
# file holds the one given.
.named_table_column_note <- function(elements, name, held) {
  where <- paste(vapply(elements, .table_words, ""), collapse = " and ")
  if (identical(name, held)) return(paste0("Named so in ", where, "."))
  paste0("Named \"", held, "\" in ", where, ": no file holds \"", name, "\" as a column's name.")
}
.taken_table_column_note <- function(element, name) {
  paste0(.table_words(element), " already has a column \"", name, "\" that Cellucid did not name so; it is never renamed.")
}
.other_table_columns_note <- function(element) {
  paste0(.table_words(element), " has other columns than Cellucid wrote, so none is named.")
}
.unapplied_table_note <- function(element) {
  paste0("The session's ", .table_words(element), " is not applied, so neither is what it calls its columns.")
}

# The columns the run gave a data frame of the cells or of the genes; NULL for
# any other element.
.run_columns <- function(element) {
  columns <- element$about$columns
  if (is.null(columns) || !identical(.computed_writer_of(element$structure), "frame")) return(NULL)
  as.character(unlist(columns))
}

# The gene table `name` of the feature metadata `frame` (.object_feature_frame).
.feature_table <- function(data, frame, name) {
  experiment <- if (identical(frame$where, "altexp")) SingleCellExperiment::altExp(data, frame$name) else data
  SummarizedExperiment::rowData(experiment)[[name]]
}

# The columns of the table the object holds an element as; NULL where it is
# none (a person made another of it).
.held_table_columns <- function(data, place) {
  name <- .computed_held(data, place)$name
  value <- switch(place$at,
    reduction = {
      if (identical(.object_kind(data), "seurat")) {
        reduction <- methods::slot(data, "reductions")[[name]]
        columns <- methods::slot(reduction, "misc")[["columns"]]
        return(if (is.character(columns) && length(columns) == ncol(methods::slot(reduction, "cell.embeddings"))) columns)
      }
      SingleCellExperiment::reducedDim(data, name, withDimnames = FALSE)
    },
    feature = .feature_table(data, place$frame, name),
    record = .object_uns(data, name)
  )
  if (!is.null(dim(value))) colnames(value)
}

# The object with the columns of the table at `place` called `columns`, in
# their order; the place's `name` is the one the object holds the table under.
.object_with_table_columns <- function(data, place, columns) {
  name <- place$name
  if (identical(place$at, "feature")) {
    value <- .feature_table(data, place$frame, name)
    colnames(value) <- columns
    return(.object_with_gene_column(data, place, value, FALSE))
  }
  if (identical(place$at, "record")) {
    value <- .object_uns(data, name)
    colnames(value) <- columns
    return(.object_with_uns(data, stats::setNames(list(value), name)))
  }
  if (identical(.object_kind(data), "seurat")) {
    reductions <- methods::slot(data, "reductions")
    methods::slot(reductions[[name]], "misc")[["columns"]] <- columns
    methods::slot(data, "reductions") <- reductions
    return(data)
  }
  value <- SingleCellExperiment::reducedDim(data, name, withDimnames = FALSE)
  colnames(value) <- columns
  SingleCellExperiment::reducedDim(data, name, withDimnames = FALSE) <- value
  data
}

# The step's computed tables of the cells, each list(key, result, columns,
# entry, together, asked): the name the viewer shows it by, the id of the
# result it is of, the columns its run gave it, its element as decided (.computed_decide), every element of its result
# with the same columns, itself among them, and what the field-overlays value
# calls its columns (list(key, name, place): the key of the field, the key it
# is shown under, the column's place). A key a cell column of the object has
# (`obs_columns`) is that column's.
.named_tables <- function(overlays, decided, obs_columns) {
  tables <- list()
  for (each in decided) {
    framed <- Filter(function(entry) !is.null(.run_columns(entry$element)), each$entries)
    for (entry in framed) {
      if (!identical(entry$element$slot, "obsm")) next
      columns <- .run_columns(entry$element)
      tables[[length(tables) + 1L]] <- list(
        key = .computed_page_key(entry$element), result = each$result$id, columns = columns, entry = entry,
        together = Filter(function(other) identical(.run_columns(other$element), columns), framed), asked = list()
      )
    }
  }
  if (length(tables) == 0L) return(tables)
  for (renamed in .session_label_entries(overlays)$renamed_fields) {
    if (!identical(renamed$source, "obs") || renamed$key %in% obs_columns) next
    for (at in seq_along(tables)) {
      table <- tables[[at]]
      place <- match(renamed$key, .obsm_column_key(table$key, table$columns))
      if (is.na(place)) next
      # Given as the column's name alone, or as the field's key whole.
      whole <- startsWith(renamed$name, paste0(table$key, "[")) && endsWith(renamed$name, "]")
      tables[[at]]$asked <- c(table$asked, list(list(
        key = renamed$key, name = if (whole) renamed$name else .obsm_column_key(table$key, renamed$name), place = place
      )))
    }
  }
  tables
}

# The keys of the field-overlays value's renamedFields that are columns of
# those tables: no cell column's.
.named_table_keys <- function(tables) {
  unlist(lapply(tables, function(table) vapply(table$asked, function(asked) asked$key, "")))
}

# The names of the step for the columns of its computed tables:
# list(rows, renamed, columns, names, held), the plan's rows; what the apply
# calls otherwise, as its record keeps it; each table whose columns are not
# those it is written with, or has, once the apply is made: list(place,
# columns), as .object_with_table_columns takes them; by the id of the result a
# table is of, the name of each column then, by its name at the run; and what
# the object's own records that name the columns of a table it holds are to
# call them, where one is named anew (`held`, as .grouping_names() has it).
.plan_table_columns <- function(tables, data, session) {
  parts <- lapply(tables, .plan_table, data = data, session = session)
  of <- function(member) unlist(lapply(parts, function(part) part[[member]]), recursive = FALSE)
  list(rows = of("rows"), renamed = of("renamed"), columns = of("columns"), names = of("names"), held = of("held"))
}

# One table of .plan_table_columns.
.plan_table <- function(table, data, session) {
  element <- table$entry$element
  applied <- c("write", "replace", "unchanged")
  rows <- list()
  renamed <- list()
  add <- function(name, status, from, note = NA_character_) {
    rows[[length(rows) + 1L]] <<- .apply_row("column-renamed", "field-overlays", name, status, from = from, note = note)
  }
  refused <- function(note) {
    for (asked in table$asked) add(asked$name, "not-applied", asked$key, note)
    list(rows = rows)
  }
  name_of <- function(key) substring(key, nchar(table$key) + 2L, nchar(key) - 1L)

  if (!table$entry$status %in% applied) return(refused(.unapplied_table_note(element)))
  already <- identical(table$entry$status, "unchanged")
  held <- if (already) .held_table_columns(data, table$entry$place) else table$columns
  if (length(held) != length(table$columns)) return(refused(.other_table_columns_note(element)))
  # The step's names as a file holds them, no two alike, and none the index's.
  said <- table$columns
  for (asked in table$asked) said[[asked$place]] <- name_of(asked$name)
  portable <- .portable_names(c("_index", said))[-1L]
  now <- .obsm_column_key(table$key, held)
  read <- .read_names(now, if (already) session$applied else list(), session$history, character())
  # The history calls each column what its run did, whatever the object calls it.
  read$likely <- list(list(names = .obsm_column_key(table$key, table$columns), places = seq_along(now)))
  plan <- .plan_names(now, read, list(
    from = vapply(table$asked, function(asked) asked$key, ""),
    to = vapply(table$asked, function(asked) .obsm_column_key(table$key, portable[[asked$place]]), "")
  ), merges = FALSE, on_line = function(apply, place) session$line(apply))
  present <- Filter(function(other) other$status %in% applied, table$together)
  elements <- lapply(present, function(other) other$element)

  # The row of a planned name: `was` the history's name of the column, `shown` the one the person gave it.
  settle <- function(planned, was, shown) {
    before <- now[[planned$place]]
    if (identical(planned$status, "write")) {
      renamed[[length(renamed) + 1L]] <<- list(kind = "column", column = NULL, from = before, to = planned$name)
      add(shown, "write", before, .named_table_column_note(elements, name_of(shown), name_of(planned$name)))
    } else if (identical(planned$status, "unchanged")) {
      add(shown, "unchanged", was)
    } else if (identical(planned$status, "taken")) {
      add(shown, "not-applied", was, .taken_table_column_note(element, name_of(planned$name)))
    }
  }
  for (at in seq_along(table$asked)) settle(plan$entries[[at]], table$asked[[at]]$key, table$asked[[at]]$name)
  for (planned in plan$back) settle(planned, now[[planned$place]], planned$name)

  after <- vapply(plan$after, name_of, "", USE.NAMES = FALSE)
  columns <- list()
  for (other in present) {
    place <- other$place
    names <- table$columns
    if (identical(other$status, "unchanged")) {
      names <- .held_table_columns(data, place)
      place$name <- .computed_held(data, place)$name
    }
    if (length(names) == length(after) && !identical(names, after)) columns[[length(columns) + 1L]] <- list(place = place, columns = after)
  }
  list(rows = rows, renamed = renamed, columns = columns,
       names = stats::setNames(list(stats::setNames(after, table$columns)), table$result),
       held = if (already && !identical(after, held)) {
         stats::setNames(list(list(lists = list(held), after = after)), .groups_key("obsm", table$key))
       })
}
