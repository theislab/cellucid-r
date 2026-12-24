# The records that name an obs column, scanpy's and an enrichment's, and what
# follows a column an apply renames: the one rule the web app,
# cellucid-python and this package hold (inst/computed_structures.json
# `groupings`, the web app's data/anndata/structure-homes.js GROUPINGS).
#
# A kind of record names the column in some of its members (`names`: a
# Marker genes record's and an enrichment's params$groupby, a dendrogram's
# groupby, PAGA's groups, an embedding density's covariate, the doublet
# scores' batched_by), each one text (a character of length one, or a list of
# one), and scanpy may key it by the column (`key`: dendrogram_<column>,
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
#
# A kind may name the column's categories too (`categories`: a Marker genes
# record's fields, the groups of an enrichment's table, a dendrogram's leaves,
# the samples of doublet scores): when an apply renames a category, or writes a record computed by the names
# of then, each is named as the category is called now
# (.category_names_after; the web app's data/anndata/grouping-names.js). Every
# other kind keeps its groups by their places among the categories, which a
# rename keeps. The groups of an enrichment of gene programs are the columns of
# a table of obsm, which a person may name (`of`): they follow those as the
# others follow a column's categories.

# Where a kind's key puts the column's name.
.grouping_column <- "<column>"

# The kinds of record that name a column, by id: each title (the
# words the renamed column's note names it by), calls, key (or NULL), of (what
# a name is of: an obs column, or a table of obsm, whose columns stand for the
# categories), names and holds (paths below the record), and categories (path, as, except: the
# members that name the column's categories, how, and the text that names none
# there).
.groupings <- function() .computed_structures()$groupings

# What the names of groups are found by: an obs column's by its name, a
# table's by "obsm/<table>", which no column of a file is called (the web app's
# groupsKey).
.groups_key <- function(of, name) if (identical(of, "obs")) name else paste0(of, "/", name)

# What goes with a column an apply renames, the note of its column-renamed
# row: its colors, and the kinds of .groupings() by their titles, each once
# in the table's order (the web app's renamedColumnNote, cellucid-python's
# renamed_column_note()).
.renamed_column_note <- function() {
  titles <- unique(vapply(.groupings(), function(row) row$title, character(1), USE.NAMES = FALSE))
  paste0("Its colors and the records that name it (", paste(titles, collapse = ", "),
         ") name it anew; uns records of other structures are left as they are.")
}

# Each name a record may give an obs column by that names another column
# once this apply is made, to that column's name there (the web app's
# columnNamesAfter), as a named character (old name naming the new one): a
# column this apply renames (`rename`), to its new name; a name an earlier
# apply renamed (Provenance$renamed, followed through every later one) that
# the object does not hold, to the name its column has now, as this apply
# leaves it (a record written now names a column by the session's key, which
# an earlier apply of another step may have renamed). `columns`: the object's
# obs columns, the computed ones the apply writes among them; `applied`: every
# earlier apply, oldest first. The renames of one apply are made at once: two
# names that change places are two renames of it.
.column_names_after <- function(columns, rename, applied) {
  now <- character()
  for (record in applied) {
    made <- .renames_of(record, "column")
    moved <- match(now, made$from)
    now[!is.na(moved)] <- made$to[moved[!is.na(moved)]]
    now[made$from] <- made$to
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

# The renames an earlier apply's record keeps of one kind ("column", or
# "category" of the column `column`), as list(from, to), each text by place.
.renames_of <- function(record, kind, column = NULL) {
  made <- Filter(function(entry) identical(entry$kind, kind) && (is.null(column) || identical(entry$column, column)), record$renamed)
  list(from = vapply(made, function(entry) entry$from, ""), to = vapply(made, function(entry) entry$to, ""))
}

# What the categories of a column the object holds were called: `now`, then
# before each earlier apply (`applied`, oldest first) that renamed one of
# them, latest first, by the same places. An apply that made two of them one
# ends the list: the categories before it were others.
.category_lists <- function(column, now, applied) {
  lists <- list(now)
  for (record in rev(applied)) {
    relabeled <- .renames_of(record, "category", column)
    if (length(relabeled$to) > 0L) {
      before <- lists[[length(lists)]]
      was <- match(before, relabeled$to)
      before[!is.na(was)] <- relabeled$from[was[!is.na(was)]]
      if (anyDuplicated(relabeled$to) > 0L || anyDuplicated(before) > 0L) break
      lists[[length(lists) + 1L]] <- before
    }
    columns <- .renames_of(record, "column")
    if (column %in% columns$to) column <- columns$from[[match(column, columns$to)]]
  }
  lists
}

# What the records of .groupings() call columns and their categories once an apply is
# made: `columns`, each name of a column that names another then, naming that
# one (.column_names_after); by the column a record names, what its categories
# are called, for a record the object holds (`held`) and, by its element's name
# (.computed_element_name), for one the apply writes, whose names are those of
# its run (`written`); those of a table's columns are among them by
# .groups_key(). A column is named as the viewer shows it, as a record of
# the dataset's names it; one of a modality's names the modality's columns by
# their keys there (.grouping_names_within). What the
# categories of a column are called is list(lists, after): the names they had
# at one time each, by place, what the object holds now first; and the names
# they have once the apply is made, by the same places (none where it makes two
# of them one: a record by the column says nothing of the groups there are
# then).
.grouping_names <- function(columns = character(), held = list(), written = list()) {
  list(columns = columns, held = held, written = written)
}

# The names for the records of the dataset (NULL) or of a modality: `written` by each record's key there.
.grouping_names_within <- function(names, modality) {
  by_key <- function(by_column) {
    keys <- lapply(names(by_column), .own_name, modality)
    own <- !vapply(keys, is.null, TRUE)
    stats::setNames(by_column[own], as.character(unlist(keys[own])))
  }
  columns <- by_key(names$columns)
  to <- lapply(columns, .own_name, modality)
  columns <- unlist(to[!vapply(to, is.null, TRUE)]) %||% character()
  elements <- lapply(names(names$written), .computed_element_of_name)
  own <- vapply(elements, function(element) identical(element$modality, modality), TRUE)
  written <- stats::setNames(lapply(names$written[own], by_key), vapply(elements[own], function(element) element$key, ""))
  .grouping_names(columns, by_key(names$held), written)
}

# What each of a record's categories (`names`) is called now (the web app's
# categoryNamesAfter); one no list holds keeps its name. The list the names
# are read by is the one that holds the most of them; of several, one that
# holds them in order (two categories that took each other's names are told
# apart by their places), then the first.
.category_names_after <- function(names, categories) {
  best <- list(held = 0L, ordered = FALSE, places = rep(NA_integer_, length(names)))
  for (listed in categories$lists) {
    places <- match(names, listed)
    held <- sum(!is.na(places))
    ordered <- !is.unsorted(places[!is.na(places)])
    if (held > best$held || held > 0L && held == best$held && ordered && !best$ordered) best <- list(held = held, ordered = ordered, places = places)
  }
  after <- categories$after[best$places]
  ifelse(is.na(after), names, after)
}

# The structures whose records may name the categories of a column they were
# computed by (.groupings()).
.naming_structures <- c("uns.hierarchy", "uns.record")

# What the records that name a column call its categories once the apply is made:
# list(of, held, written), `of` a function of an obs column the object holds
# (NULL where it holds no categories), `held` and `written` as
# .grouping_names() keeps them. The object's own records take those of each
# column this apply names anew; the records each computed result brings, those
# of every column it read, by what the run called them. A column two of whose
# categories this apply makes one gives none, and one written over from a field
# of the person's own its new names only while each cell keeps its group. The
# arguments are .computed_follow's.
.grouping_categories <- function(decided, planned, labels, applied, carried = list(), fields = list(), replaced = list(),
                                 column_of = identity) {
  table <- planned$table
  of <- function(column) {
    stored <- table[[column]]
    now <- .computed_category_labels(stored)
    if (is.null(now)) return(NULL)
    after <- if (column %in% names(labels$relabeled)) labels$relabeled[[column]] else now
    over <- if (!column %in% names(labels$rename)) replaced[[column]]
    if (!is.null(over)) after <- if (.same_groups(stored, over)) .computed_category_labels(over) else character()
    list(lists = .category_lists(column, now, applied), after = after)
  }
  held <- list()
  for (column in unique(c(names(labels$relabeled), names(replaced)))) {
    names <- of(column)
    if (!is.null(names) && length(names$after) > 0L && !identical(names$after, names$lists[[1L]])) {
      held[[column]] <- list(lists = names$lists[1L], after = names$after)
    }
  }
  written <- list()
  for (each in decided) for (entry in each$entries) {
    element <- entry$element
    if (is.null(each$result) || !identical(element$slot, "uns") || !element$structure %in% .naming_structures ||
      !entry$status %in% c("write", "replace")) next
    by_column <- list()
    for (read in each$result$recipe$inputs) {
      # An input of no key is every cell together: no column is read.
      if (!identical(read$slot, "obs") || is.null(read$key)) next
      called <- .shown_name(read$key, read$modality)
      note <- each$result$own[[read$role]]
      if (is.null(note)) {
        source <- column_of(called)
        if (!is.null(source)) by_column[[called]] <- of(source)
      } else if (!is.null(note$categories)) {
        now <- .computed_own_categories_now(each$result, read$role, fields, carried)
        if (!is.null(now)) by_column[[called]] <- list(lists = list(vapply(note$categories, .category_label, "", USE.NAMES = FALSE)), after = now)
      }
    }
    written[[entry$name]] <- by_column
  }
  list(of = of, held = held, written = written)
}

# Whether two columns of categories put each cell in the same group, by place.
.same_groups <- function(one, other) {
  is.factor(one) && is.factor(other) && nlevels(one) == nlevels(other) && identical(as.integer(one), as.integer(other))
}

# The groups of an analysis result, as it names them (the web app's
# GroupedBy): list(groupby, the field they are the categories of; column, the
# column that was (key, modality and, for a field of the person's own, its id
# `user` and what it said of every cell, `values`), with its categories at the
# run; each group's name (groups) and its place among those categories
# (places, from 1; NA for small groups pooled)). Refused where the result does
# not say them (`grouping`, and the `places` it holds, from 0).
.grouped_by <- function(groupby, grouping, groups, places) {
  if (!is.list(grouping) || length(grouping$columns) == 0L || .result_absent(grouping$categories) || length(unlist(places)) != length(groups)) {
    .round_trip_refused("apply-result-content", "A result must say the column its groups are the categories of, and which")
  }
  places <- as.integer(unlist(places))
  list(groupby = groupby, column = grouping$columns[[1L]], categories = vapply(grouping$categories, as.character, "", USE.NAMES = FALSE),
       groups = groups, places = ifelse(places < 0L, NA_integer_, places + 1L))
}

# What the column a result's groups are of and those groups are called once
# the apply is made (the web app's groupNamesOf), as list(groupby, groups). A
# field of the person's own names them by their places while it says of every
# cell what it said at the run; one changed since, a field the apply does not
# write, and small groups pooled keep the names the result has. The columns of a
# computed table (`result`, its id; `columns`, their names at its run) are
# called as the table's are, or as at the run where the step has that result no
# more; the table's own name is the result's. `rename`: the
# columns the apply renames (old name naming the new one); `source_of`,
# `categories_of`: the column the object holds that the session calls so, and
# what its categories are called; `fields`: each field of the person's own, by
# its id; `tables`: by the id of a computed result, the names of its table's
# columns, each by its name at the run (.plan_table_columns).
.group_names_of <- function(grouped, rename, source_of, categories_of, fields, tables = list()) {
  if (!is.null(grouped$result)) {
    now <- unname(tables[[grouped$result]][grouped$columns])
    if (is.null(now)) now <- rep(NA_character_, length(grouped$groups))
    return(list(groupby = grouped$groupby, groups = ifelse(is.na(now), grouped$groups, now)))
  }
  column <- grouped$column
  placed <- function(names) {
    named <- names[grouped$places]
    ifelse(is.na(named), grouped$groups, named)
  }
  if (!.result_absent(column$user)) {
    now <- fields[[column$user]]
    if (is.null(now) || identical(now$status, "not-applied") || is.null(now$values)) return(grouped[c("groupby", "groups")])
    same <- identical(.computed_own_codes_digest(now$values, NULL), column$values)
    return(list(groupby = now$key, groups = if (same) placed(.computed_category_labels(now$values)) else grouped$groups))
  }
  key <- .shown_name(column$key, if (!.result_absent(column$modality)) column$modality)
  source <- source_of(key)
  of <- if (!is.null(source)) categories_of(source)
  list(groupby = if (is.null(source)) key else if (source %in% names(rename)) rename[[source]] else source,
       groups = placed(if (is.null(of)) grouped$categories else .category_names_after(grouped$categories, of)))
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

# The names a member holds, by how it holds them (`as` of a kind's
# categories): one text; the names of a data frame's or a list's columns
# (scanpy's fields and columns, a mapping's keys); a list of texts, as a
# character vector or a list. NULL where it holds none so.
.grouping_names_held <- function(value, as) {
  if (as %in% c("fields", "columns", "keys")) return(if (is.list(value)) names(value) else if (is.matrix(value)) colnames(value))
  if (is.list(value) && length(value) > 0L && all(vapply(value, .is_json_string, TRUE))) value <- unlist(value, use.names = FALSE)
  if (is.character(value) && !anyNA(value) && (!identical(as, "text") || length(value) == 1L)) as.vector(value)
}

# `value` holding `names` in place of the ones it holds, in its form.
.with_grouping_names <- function(value, as, names) {
  if (as %in% c("fields", "columns", "keys")) {
    if (is.matrix(value)) colnames(value) <- names else names(value) <- names
  } else if (is.list(value)) {
    value[] <- as.list(names)
  } else {
    value[] <- names
  }
  value
}

# Whether a member can hold `names` in place of `held`: no two groups by one
# name, and, where the names are paths of a store, each a path of its own (the
# names given to keys are: .portable_names()).
.can_hold_grouping_names <- function(names, held, as) {
  paths <- as %in% c("columns", "keys")
  if (length(unique(if (paths) tolower(names) else names)) != length(unique(held))) return(FALSE)
  if (!identical(as, "columns")) return(TRUE)
  if ("_index" %in% names) return(FALSE)
  tryCatch({
    for (name in names) .validate_element_key(name, "The group")
    TRUE
  }, error = function(error) FALSE)
}

# `record` with each member of its kind that names a column, or a category of
# it, called otherwise (`names_after`, old name naming the new one;
# `categories`, by the column as the record names it) naming it anew, in its
# form; `record` itself when it names none. A record two of whose groups would
# take one name, or whose data frame would name a column as no store can, keeps
# the names of its groups, all of them. The samples of doublet scores are keys
# of a mapping: each is under its category's name as a store can name it
# (.portable_names()), as the web app's run writes it.
.renamed_grouping <- function(record, names_after, categories = list()) {
  row <- if (length(names_after) > 0L || length(categories) > 0L) .grouping_of(record)
  if (is.null(row)) return(record)
  called <- .grouping_name(.grouping_member(record, unlist(row$names[[1L]])))
  of <- if (!is.null(called) && length(row$categories) > 0L) categories[[.groups_key(row$of, called)]]
  if (!is.null(of)) record <- .with_renamed_categories(record, row$categories, of)
  for (path in if (identical(row$of, "obs")) row$names) {
    path <- unlist(path)
    value <- .grouping_member(record, path)
    name <- .grouping_name(value)
    if (is.null(name) || !name %in% names(names_after)) next
    to <- names_after[[name]]
    record[[path]] <- if (is.list(value)) list(to) else to
  }
  record
}

# `record` with each category its members (`members`, a kind's categories) name
# named as it is called now (`of`, .grouping_names()'s); `record` itself where
# one of them cannot hold the names.
.with_renamed_categories <- function(record, members, of) {
  held <- lapply(members, function(member) .grouping_names_held(.grouping_member(record, unlist(member$path)), member$as))
  # Every group any member names: the one a Marker genes record compares with is among no tested ones.
  groups <- unique(unlist(lapply(seq_along(members), function(at) setdiff(held[[at]], members[[at]]$except))))
  # A key is read by its category's own name (as scanpy holds it in memory) or by the one a store can hold.
  keyed <- any(vapply(members, function(member) identical(member$as, "keys"), TRUE))
  if (keyed) of$lists <- c(of$lists, lapply(of$lists, .portable_names))
  after <- .category_names_after(groups, of)
  if (keyed) keys <- .portable_names(of$after)
  named <- record
  for (at in seq_along(members)) {
    member <- members[[at]]
    names <- held[[at]]
    if (is.null(names)) next
    place <- match(names, groups)
    renamed <- ifelse(is.na(place), names, after[place])
    if (identical(member$as, "keys")) {
      changed <- which(renamed != names)
      renamed[changed] <- keys[match(renamed[changed], of$after)]
    }
    if (identical(renamed, names) || !is.null(member$except) && member$except %in% c(names, renamed)) next
    if (!.can_hold_grouping_names(renamed, names, member$as)) return(record)
    path <- unlist(member$path)
    named[[path]] <- .with_grouping_names(.grouping_member(record, path), member$as, renamed)
  }
  named
}

# The object with every record of such a kind it keeps where it keeps uns naming
# each column and category `names` (.grouping_names()) calls otherwise by its
# new name, and each keyed by such a column under the key of the new name,
# replacing what was there; every other record, the cellucid record among
# them, as it is. `records`: the modalities' own, by their names there
# (.modality_records).
.object_with_renamed_groupings <- function(data, names, records = list()) {
  if (length(names$columns) == 0L && length(names$held) == 0L && length(names$written) == 0L) return(data)
  modalities <- unique(vapply(records, function(element) element$modality, ""))
  of_modality <- stats::setNames(lapply(modalities, function(modality) .grouping_names_within(names, modality)), modalities)
  of_dataset <- .grouping_names_within(names, NULL)
  names_of <- function(key) if (is.null(records[[key]])) of_dataset else of_modality[[records[[key]]$modality]]
  renamed_record <- function(key) {
    called <- names_of(key)
    own <- records[[key]]$key %||% key
    .renamed_grouping(.object_uns(data, key), called$columns, if (own %in% names(called$written)) called$written[[own]] else called$held)
  }
  keys <- setdiff(.object_uns_keys(data), "cellucid")
  moved <- list()
  for (key in keys) {
    element <- records[[key]]
    to <- .moved_grouping_key(element$key %||% key, names_of(key)$columns)
    if (!is.null(to)) moved[[key]] <- .modality_record_name(to, element$modality, .computed_modalities(data)$default)
  }
  values <- list()
  for (key in names(moved)) values[key] <- list(NULL)
  for (key in setdiff(keys, names(moved))) {
    renamed <- renamed_record(key)
    if (!identical(renamed, .object_uns(data, key))) values[[key]] <- renamed
  }
  for (key in names(moved)) values[[moved[[key]]]] <- renamed_record(key)
  .object_with_uns(data, values)
}
