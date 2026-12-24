# The names a person gave columns and categories in the viewer, written by a
# pull (cellucid-python's anndata_session/_viewer_names.py, rule for rule).
#
# A live viewer sends what the person calls columns of the dataset's obs and
# categories of them (a "names" result), each by the dataset's own name. A pull
# renames them in the object by the road an apply takes: the names are read in
# the object as R/session-names.R says and planned by .apply_plan_labels(), and
# what follows a column follows it: its colors, the records of scanpy's and
# Cellucid's that name it or its categories, and the computed elements by its
# groups. The renames are recorded in cellucid$history_applied beside those of
# every apply, so a later pull, and a later apply of a session of the same
# history, reads each name as the column or category it is.

# What .write_viewer_names() did where nothing was asked: `data`, the object
# (NULL: as it was); `columns`, the obs columns renamed, a list of new names by
# the old one; `categories`, by the column's name now, the same of its
# categories; `removed`, the computed elements taken off the object (by groups
# that are no longer there); `skipped`, each name not written, with why.
.no_names_written <- list(data = NULL, columns = list(), categories = list(), removed = character(), skipped = list())

# Whose each cell column of `data` is, by the names `viewer` shows them (NULL:
# every one the dataset's): the served object's, or of a file of several
# modalities, what the object made from it holds as each modality's.
.pull_column_rule <- function(data, viewer) {
  if (!is.null(viewer$store)) return(viewer$column_rule)
  if (startsWith(viewer$served$kind, "mudata")) .dataset_components(data, list())$column_rule
}

# The object with its obs columns and their categories renamed as the viewer
# calls them. `names`: the meta of a "names" result; `rule`: .pull_column_rule();
# `take_back`: whether a name an earlier pull or apply of the same history gave,
# which the viewer no longer says, is taken back.
.write_viewer_names <- function(data, names, rule, take_back) {
  applied <- cellucid_history_applied(data)
  columns <- .shown_columns(data, rule)
  # A whole value of the domain, as a step holds one: the labels plan reads every part of it.
  overlays <- list(
    renamedFields = lapply(names$columns, function(entry) list(source = "obs", key = entry$key, name = entry$name)),
    renamedCategories = lapply(names$categories, function(entry) {
      list(source = "obs", field = entry$column, category = entry$category, name = entry$name)
    }),
    deletedFields = list(),
    userFields = list()
  )
  used <- unique(c(vapply(names$columns, `[[`, "", "key"), vapply(names$categories, `[[`, "", "column")))
  called <- .viewer_names(used, names$history, columns$names, data, applied, take_back)
  labels <- .apply_plan_labels(overlays, columns, called, .naming_keys(data, columns))
  not_applied <- Filter(function(row) identical(row$status, "not-applied"), labels$rows)
  written <- .no_names_written
  for (row in not_applied) {
    from <- row$from[[1L]]
    written$skipped[[if (is.na(row$column)) paste0("obs/", from) else paste0("obs/", row$column, ": ", from)]] <- row$note
  }
  if (length(labels$renamed) == 0L) return(written)
  if (.original_position_column %in% c(base::names(labels$replaced), base::names(labels$rename), unname(labels$rename))) {
    .round_trip_refused("apply-original-position", .apply_original_position_message)
  }
  after <- .column_names_after(columns$names, labels$rename, applied)
  column_of <- .session_column_of(called, labels$rename)
  followed <- .computed_follow(list(), columns, labels, applied, names_after = after, column_of = column_of,
                               clusters = .clusters_after(list(), columns, labels$rename, after, column_of))
  categories <- .grouping_categories(list(), columns, labels, applied, column_of = column_of)
  computed <- .computed_plan_rows(followed$decided, data, after, followed$relabeled)
  held <- .labels_held(labels, columns)
  written$data <- .object_with_writes(data, list(
    replaced = held$replaced, sources = held$sources, rename = held$rename, shown_rename = labels$rename, renamed = labels$renamed,
    computed = computed$writes, computed_removes = computed$removes, computed_tables = followed$tables, computed_record = computed$record,
    analyses_record = .analyses_renamed(data, after),
    grouping_names = .grouping_names(after, categories$held, categories$written),
    feature_frame = list(where = "none")
  ), list(
    session_sha256 = NULL,
    history = names$history,
    branch = names$branch,
    step = names$step,
    applied_at = .apply_iso_now(),
    cellucid_version = .session_package_version(),
    package = "r",
    columns = list(),
    renamed = labels$renamed,
    skipped = lapply(not_applied, function(row) list(kind = row$kind, name = row$name, note = row$note)),
    expression = NULL,
    session = NULL
  ))
  written$columns <- as.list(labels$rename)
  for (entry in labels$renamed) {
    if (identical(entry$kind, "category") && !identical(entry$from, entry$to)) written$categories[[entry$column]][[entry$from]] <- entry$to
  }
  written$removed <- vapply(Filter(function(row) identical(row$status, "remove"), computed$rows), `[[`, "", "name")
  written
}
