# The history's rules, as the web app keeps them (app/history/model.js), for
# the session reader: every record a session file holds is checked here before
# anything reads it -- its shape against the model's fields
# (R/history-model-generated.R, written from inst/history_model.schema.json),
# then the rules the types cannot say (who acted, a step's own rules by its
# kind, a squashed step's, a group's, a turn's, a journal entry's, and a
# history's whole tree: one root, branches that are lines from their fork step
# to their tip, groups that are runs of consecutive steps holding whole turns,
# unique names, the head on the active branch's path, every note and turn
# accounted for; and what a session's scope says it holds). The messages are
# the web app's and cellucid-python's, word for word.
#
# Names (branches, groups, histories, bookmarks) follow the model's rule: the stored
# form has the model's white space trimmed and each inner run one space, and
# the key is that form lower-cased. Base R has no Unicode normalization, so
# names are compared without NFC here (a file's names are stored in NFC by the
# writer already; one typed in another normalization finds nothing and is
# refused naming what there is).

# A record that breaks the model: an error of class
# cellucid_history_model_error, its message the path and the rule (in the
# session's own encoding, as .abort() writes one), its `code` the rule's, as
# the web app's history model names it (app/history/model.js), so a session
# file the two refuse is refused by the same code.
.history_model_error <- function(message, code) {
  structure(class = c("cellucid_history_model_error", "error", "condition"), list(message = message, call = NULL, code = code))
}

.history_fail <- function(code, ...) stop(.history_model_error(.condition_text(...), code))

.history_number <- function(id) as.numeric(substring(id, 2L))

.history_is_id <- function(kind, value) {
  .is_json_string(value) && grepl(.history_id_patterns[[kind]], value, perl = TRUE)
}

.history_id_examples <- c(
  history = "t-0b7c6f0e-3c1a-4a52-9d1e-5f2b8c4a7e10", step = "s12", branch = "b3", group = "g1", note = "n4", journal = "j2"
)

# --- Names ------------------------------------------------------------------------

.history_white_class <- paste0("[", intToUtf8(.history_name_white_space), "]")

.history_normalize_name <- function(text) {
  text <- enc2utf8(text)
  text <- gsub(paste0("^", .history_white_class, "+|", .history_white_class, "+$"), "", text, perl = TRUE)
  gsub(paste0(.history_white_class, "+"), " ", text, perl = TRUE)
}

.history_name_key <- function(text) tolower(.history_normalize_name(text))

.history_name_problem <- function(kind, text) {
  name <- .history_normalize_name(text)
  if (!nzchar(name)) return(paste0("A ", kind, " needs a name."))
  if (grepl("[\\x{1}-\\x{1f}\\x{7f}-\\x{9f}]", name, perl = TRUE)) {
    return(paste0("A ", kind, " name cannot hold control characters."))
  }
  if (kind %in% c("branch", "group", "history") && grepl(.history_id_patterns[[kind]], .history_name_key(name), perl = TRUE)) {
    return(paste0("A ", kind, " cannot be called \"", name, "\": that is the form of a ", kind, " id. Choose another name."))
  }
  NULL
}

.history_quoted_list <- function(items) {
  quoted <- paste0("\"", items, "\"")
  if (length(quoted) <= 1L) return(paste(quoted, collapse = ""))
  paste0(paste(quoted[-length(quoted)], collapse = ", "), " and ", quoted[[length(quoted)]])
}

.history_no_branch <- function(ref, names) {
  paste0("There is no branch \"", ref, "\"; the branches are ", .history_quoted_list(names), ".")
}

.history_no_history <- function(ref, names) {
  paste0("There is no history \"", ref, "\"; the histories are ", .history_quoted_list(names), ".")
}

# The web app's noStep with this package's call in place of the agents'
# history_get (cellucid-python's says History.steps).
.history_no_step <- function(step, history) {
  paste0("There is no step \"", step, "\" in the history \"", history, "\"; cellucid_steps(history) lists its steps.")
}

.history_no_group <- function(ref, names) {
  if (length(names) == 0L) return(paste0("There is no group \"", ref, "\"; the history has no group."))
  paste0("There is no group \"", ref, "\"; the groups are ", .history_quoted_list(names), ".")
}

# --- The order the work was computed in -------------------------------------------

# The steps of a path, as recorded, in the order the work was computed (the
# model's x-stepOrder, the web app's asComputed): a step whose result was
# prepared before it landed stands right after the last step numbered no
# higher than its read_at, several there as they were recorded, and no earlier
# than after the last squashed step or outside change before it that changed a
# domain it changes.
.history_as_computed <- function(path) {
  numbers <- vapply(path, function(step) .history_number(step$id), numeric(1))
  after <- seq_along(path) - 1L
  for (index in seq_along(path)) {
    step <- path[[index]]
    if (is.null(step$read_at)) next
    read <- .history_number(step$read_at)
    while (after[[index]] >= 1L && numbers[[after[[index]]]] > read) {
      before <- path[[after[[index]]]]
      if (!identical(before$kind, "action") && any(unlist(before$touches) %in% unlist(step$touches))) break
      after[[index]] <- after[[index]] - 1L
    }
  }
  path[order(after, after == seq_along(path) - 1L)]
}

# --- Shapes -----------------------------------------------------------------------

.history_expected <- function(spec) {
  base <- switch(spec$type,
    text = "a non-empty text",
    string = if (!is.null(spec$pattern)) paste0("text of the form ", spec$pattern) else "text",
    name = "a name in its stored form (NFC, trimmed, single-spaced)",
    time = "a time in milliseconds since 1970 or null",
    boolean = "true or false",
    hash = "a value hash (64 lower-case hex digits)",
    id = paste0("a ", spec$kind, " id like \"", .history_id_examples[[spec$kind]], "\""),
    integer = if (is.null(spec$maximum)) paste0("a whole number from ", spec$minimum) else
      paste0("a whole number from ", spec$minimum, " to ", spec$maximum),
    number = paste0("a number from ", spec$minimum),
    enum = paste0("one of ", paste0("\"", spec$values, "\"", collapse = ", ")),
    array = "a list",
    pair = "a pair",
    record = paste0("a ", spec$name, " record"),
    object = "a record",
    "a value"
  )
  if (isTRUE(spec$nullable) && !identical(spec$type, "time")) paste0(base, " or null") else base
}

.history_is_number <- function(value) {
  (is.numeric(value) && length(value) == 1L && !is.na(value) && is.finite(value))
}

.history_item_path <- function(path, item, index) {
  if (.is_json_object(item) && .is_json_string(item$id)) paste0(path, "[\"", item$id, "\"]") else paste0(path, "[", index - 1L, "]")
}

.history_check_value <- function(spec, value, path) {
  type <- spec$type
  if (is.null(value) && (isTRUE(spec$nullable) || type == "time" || type == "json")) return(invisible())
  wrong <- function() .history_fail("history-value", path, " must be ", .history_expected(spec))
  switch(type,
    text = if (!.is_json_string(value) || !nzchar(value)) wrong(),
    string = if (!.is_json_string(value) || (!is.null(spec$pattern) && !grepl(spec$pattern, value, perl = TRUE))) wrong(),
    name = if (!.is_json_string(value) || !nzchar(value) || !identical(.history_normalize_name(value), enc2utf8(value))) wrong(),
    time = if (!.history_is_number(value)) wrong(),
    boolean = if (!is.logical(value) || length(value) != 1L || is.na(value)) wrong(),
    hash = if (!.is_json_string(value) || !grepl(.history_value_hash_pattern, value, perl = TRUE)) wrong(),
    id = if (!.history_is_id(spec$kind, value)) wrong(),
    integer = {
      ok <- .history_is_number(value) && value == floor(value) && abs(value) <= 2^53 - 1 && value >= spec$minimum &&
        (is.null(spec$maximum) || value <= spec$maximum)
      if (!ok) wrong()
    },
    number = if (!.history_is_number(value) || value < spec$minimum) wrong(),
    enum = if (!.is_json_string(value) || !value %in% spec$values) wrong(),
    array = {
      if (!.is_json_array(value)) wrong()
      for (index in seq_along(value)) .history_check_value(spec$item, value[[index]], .history_item_path(path, value[[index]], index))
    },
    pair = {
      if (!.is_json_array(value) || length(value) != 2L) wrong()
      for (index in 1:2) .history_check_value(spec$items[[index]], value[[index]], paste0(path, "[", index - 1L, "]"))
    },
    record = .history_check_record(spec$name, value, path),
    object = if (!.is_json_object(value)) wrong(),
    json = invisible(),
    .history_fail("history-spec", path, " has an unknown spec")
  )
  invisible()
}

# Each record's field keys, in order (looked up once, not per record checked).
.history_field_keys <- lapply(.history_fields, function(fields) vapply(fields, function(field) field$key, ""))

.history_check_record <- function(name, value, path) {
  fields <- .history_fields[[name]]
  if (!.is_json_object(value)) .history_fail("history-record", path, " must be a ", name, " record")
  keys <- .history_field_keys[[name]]
  unknown <- setdiff(names(value), keys)
  if (length(unknown) > 0L) .history_fail("history-unknown-field", path, " has an unknown field \"", unknown[[1L]], "\"")
  present <- keys %in% names(value)
  for (at in seq_along(fields)) {
    field <- fields[[at]]
    if (!present[[at]]) {
      if (field$optional) next
      .history_fail("history-missing-field", path, " lacks \"", field$key, "\"")
    }
    .history_check_value(field$spec, value[[field$key]], paste0(path, ".", field$key))
  }
  invisible()
}

# --- Record rules -----------------------------------------------------------------

.history_check_by <- function(by, path) {
  origin <- by$origin
  if (identical(origin, "agent") != !is.null(by$agent)) .history_fail("history-by-agent", path, " names an agent exactly when its origin is \"agent\"")
  if (!is.null(by$model) && !identical(origin, "agent")) .history_fail("history-by-model", path, " names a model only for an agent")
  if (identical(origin, "host") != !is.null(by$host)) .history_fail("history-by-host", path, " names a host exactly when its origin is \"host\"")
  if (!is.null(by$turn) && !origin %in% c("agent", "host")) .history_fail("history-by-turn", path, " belongs to a turn only for an agent or a host")
}

.history_same_by <- function(a, b) {
  all(vapply(.history_fields$By, function(field) identical(a[[field$key]], b[[field$key]]), TRUE))
}

.history_check_notes <- function(notes, path) {
  for (note in notes) {
    label <- paste0(path, "[\"", note$id, "\"]")
    .history_check_by(note$by, paste0(label, ".by"))
    if (isTRUE(note$fromReply) && !identical(note$by$origin, "agent")) {
      .history_fail("history-note-from-reply", label, " is from an agent's reply only when an agent is its author")
    }
  }
}

.history_same_keys <- function(record, keys) {
  setequal(names(record) %||% character(), unlist(keys) %||% character()) &&
    length(names(record) %||% character()) == length(unlist(keys) %||% character())
}

.history_check_step_rules <- function(step, path) {
  .history_check_by(step$by, paste0(path, ".by"))
  .history_check_notes(step$notes, paste0(path, ".notes"))
  number <- .history_number(step$id)
  children <- unlist(step$children) %||% character()
  if (anyDuplicated(children)) .history_fail("history-step-children-twice", path, " lists a child twice")
  if (any(.history_number(children) <= number)) .history_fail("history-step-child-order", path, " has a child numbered before it")
  if (!is.null(step$at) && !is.null(step$until) && step$until < step$at) .history_fail("history-step-time-order", path, " ends (until) before it starts (at)")
  if (identical(step$status, "unapplicable") && is.null(step$reason)) .history_fail("history-step-reason", path, " no longer applies and must say why (reason)")
  kind <- step$kind
  if (is.null(step$parent) != identical(kind, "root")) .history_fail("history-step-root-kind", path, " is the root (kind \"root\") exactly when it has no parent")
  if (identical(kind, "squashed") != !is.null(step$squashed)) .history_fail("history-step-squashed", path, " says what it stands for (squashed) exactly when it is squashed")
  if (!identical(kind, "action") && !is.null(step$v)) .history_fail("history-step-version-kind", path, " records a parameters version (v) only for an action")
  if (is.null(step$parent)) {
    if (!identical(step$id, .history_root_step)) .history_fail("history-step-root-id", path, " has no parent, and only the root (", .history_root_step, ") has none")
    if (!is.null(step$type) || !is.null(step$params) || !is.null(step$code) || length(step$touches) > 0L ||
        length(step$before) > 0L || length(step$reads) > 0L || !is.null(step$readAt) || !is.null(step$outcome) || !is.null(step$coalesceKey) ||
        !is.null(step$replayOf) || step$merged != 1 || !is.null(step$ms) || !identical(step$status, "applied") ||
        !is.null(step$reason) || !is.null(step$group) || any(c("sentence", "views") %in% names(step))) {
      .history_fail("history-step-root-action", path, " is the root and records no action")
    }
    return(invisible())
  }
  if (.history_number(step$parent) >= number) .history_fail("history-step-parent-order", path, " is numbered before its parent")
  if (!is.null(step$readAt) && (!identical(kind, "action") || .history_number(step$readAt) >= number)) {
    .history_fail("history-step-read-at", path, " read its inputs (readAt) at a step numbered before it, and only an action says so")
  }
  if (identical(kind, "outside") != identical(step$type, .history_outside_change_type)) {
    .history_fail("history-step-outside-kind", path, " is of kind \"outside\" exactly when it is a change made outside an action (", .history_outside_change_type, ")")
  }
  if (identical(step$type, .history_outside_change_type) != identical(step$by$origin, "outside")) {
    .history_fail("history-step-outside-by", path, " is by \"outside\" exactly when it is a change made outside an action (", .history_outside_change_type, ")")
  }
  if (identical(kind, "squashed")) {
    if (!is.null(step$type) || !is.null(step$params) || !is.null(step$code) || !is.null(step$coalesceKey) || !is.null(step$replayOf)) {
      .history_fail("history-step-squashed-action", path, " is squashed and records no action of its own (type, params, code, coalesceKey and replayOf null)")
    }
    .history_check_squash_rules(step$squashed, paste0(path, ".squashed"))
  } else {
    if (is.null(step$type)) .history_fail("history-step-action-type", path, " names no action")
    if (is.null(step$params)) .history_fail("history-step-action-params", path, " records an action and its parameters (params)")
  }
  if (identical(kind, "action") && is.null(step$v)) .history_fail("history-step-action-version", path, " records the version of its action's parameters (v)")
  for (key in c("sentence", "views")) {
    if (identical(kind, "action") != (key %in% names(step))) .history_fail("history-step-action-fields", path, " holds ", key, " exactly when it records an action")
  }
  touches <- unlist(step$touches) %||% character()
  if (anyDuplicated(touches)) .history_fail("history-step-touches-twice", path, " lists a touched domain twice")
  if (!identical(.history_domains[.history_domains %in% touches], touches)) .history_fail("history-step-touches-order", path, " lists its touched domains out of domain order")
  if (!.history_same_keys(step$before, touches) || !.history_same_keys(step$after, touches)) {
    .history_fail("history-step-touches-values", path, " must hold a value before and after for exactly the domains it touches")
  }
  invisible()
}

# What a squashed step stands for (checkSquashRules).
.history_check_squash_rules <- function(squash, path) {
  counted <- squash$cause %in% c("steps", "clear")
  if (counted != !is.null(squash$count)) {
    .history_fail("history-squash-count", path, " counts the steps it replaced (count) exactly when they were recorded and shown (steps, clear)")
  }
  if (identical(squash$cause, "share") != (length(squash$by) == 0L)) .history_fail("history-squash-by", path, " names who acted (by) exactly unless it is a shared state")
  .history_check_distinct_bys(squash$by, paste0(path, ".by"))
  notes <- unlist(squash$carried$notes) %||% character()
  bookmarks <- unlist(squash$carried$bookmarks) %||% character()
  if (!identical(squash$cause, "steps") && (length(notes) > 0L || length(bookmarks) > 0L)) {
    .history_fail("history-squash-carried", path, " carries notes or bookmarks only for squashed steps (cause steps)")
  }
  if (anyDuplicated(notes)) .history_fail("history-squash-carried-twice", path, ".carried names a note twice")
  if (anyDuplicated(vapply(bookmarks, .history_name_key, "", USE.NAMES = FALSE))) .history_fail("history-squash-carried-twice", path, ".carried names a bookmark twice")
}

.history_check_distinct_bys <- function(bys, path) {
  for (index in seq_along(bys)) .history_check_by(bys[[index]], paste0(path, "[", index - 1L, "]"))
  for (index in seq_along(bys)[-1L]) {
    if (any(vapply(bys[seq_len(index - 1L)], function(other) .history_same_by(other, bys[[index]]), TRUE))) {
      .history_fail("history-by-twice", path, " names one author twice")
    }
  }
}

# A history's paused recording (checkPauseRules).
.history_check_pause_rules <- function(pause, path) {
  if (length(pause$by) == 0L) .history_fail("history-pause-by", path, " names who paused it (by)")
  .history_check_distinct_bys(pause$by, paste0(path, ".by"))
}

# How many recorded steps a step stands for: a squashed step its count (one
# when none was recorded), any other one.
.history_step_count <- function(step) {
  if (identical(step$kind, "squashed") && !is.null(step$squashed$count)) step$squashed$count else 1
}

.history_carried <- function(step, what) {
  if (identical(step$kind, "squashed")) unlist(step$squashed$carried[[what]]) %||% character() else character()
}

# A squash's journal entry held to the squash rules (checkSquashEntry): the
# squashed step takes the id of the range's last step; the range is one line
# of one branch; its count adds up what it replaced; the replaced steps' notes
# and bookmarks are carried; it stays inside one group or leaves none.
.history_check_squash_entry <- function(entry, path) {
  before_ids <- vapply(entry$before$steps, function(step) step$id, "")
  made <- Filter(function(step) {
    if (!identical(step$kind, "squashed") || !identical(step$squashed$cause, "steps")) return(FALSE)
    at <- match(step$id, before_ids)
    if (is.na(at)) return(TRUE)
    was <- entry$before$steps[[at]]
    !identical(was$kind, "squashed") || !identical(was$squashed, step$squashed)
  }, entry$after$steps)
  if (length(made) != 1L) .history_fail("history-squash-made", path, " makes exactly one squashed step (cause steps)")
  squashed <- made[[1L]]
  kept <- vapply(entry$after$steps, function(step) step$id, "")
  replaced <- Filter(function(step) !step$id %in% kept || identical(step$id, squashed$id), entry$before$steps)
  replaced_ids <- vapply(replaced, function(step) step$id, "")
  last <- replaced[match(squashed$id, replaced_ids)]
  if (anyNA(match(squashed$id, replaced_ids)) || any(.history_number(replaced_ids) > .history_number(squashed$id))) {
    .history_fail("history-squash-id", path, ": the squashed step takes the id of the last step it replaced")
  }
  last <- last[[1L]]
  ordered <- replaced[order(.history_number(replaced_ids))]
  for (index in seq_along(ordered)) {
    if (!identical(ordered[[index]]$branch, squashed$branch) || (index > 1L && !identical(ordered[[index]]$parent, ordered[[index - 1L]]$id))) {
      .history_fail("history-squash-run", path, " replaces consecutive steps of one branch")
    }
  }
  if (!identical(squashed$parent, ordered[[1L]]$parent) ||
      !identical(unlist(squashed$children) %||% character(), unlist(last$children) %||% character())) {
    .history_fail("history-squash-links", path, ": the squashed step keeps the first replaced step's parent and the last one's children")
  }
  if (!identical(as.numeric(squashed$squashed$count), as.numeric(sum(vapply(replaced, .history_step_count, 0))))) {
    .history_fail("history-squash-count-sum", path, ": its count adds up the steps it replaced (a squashed one counts its own)")
  }
  notes <- unlist(lapply(replaced, function(step) c(vapply(step$notes, function(note) note$id, ""), .history_carried(step, "notes")))) %||% character()
  bookmarks <- unlist(lapply(replaced, function(step) c(step$bookmark, .history_carried(step, "bookmarks")))) %||% character()
  own <- vapply(squashed$notes, function(note) note$id, "")
  carried_notes <- unlist(squashed$squashed$carried$notes) %||% character()
  if (!all(notes %in% own) || !identical(sort(unique(notes), method = "radix"), sort(carried_notes, method = "radix"))) {
    .history_fail("history-squash-notes", path, ": the notes of the steps it replaced are carried by the squashed step")
  }
  if (!identical(sort(bookmarks, method = "radix"), sort(unlist(squashed$squashed$carried$bookmarks) %||% character(), method = "radix"))) {
    .history_fail("history-squash-bookmarks", path, ": the bookmarks of the steps it replaced are carried by the squashed step")
  }
  groups <- unique(lapply(replaced, function(step) step$group))
  if (!is.null(squashed$group) && !(length(groups) == 1L && identical(groups[[1L]], squashed$group))) {
    .history_fail("history-squash-groups", path, ": a squash inside a group keeps it, and one that covers whole groups leaves none")
  }
}

# A group's own rules (checkGroupRules).
.history_check_group_rules <- function(group, path) {
  .history_check_by(group$by, paste0(path, ".by"))
  .history_check_notes(group$notes, paste0(path, ".notes"))
}

.history_check_turn_rules <- function(turn, path) {
  .history_check_by(turn$by, paste0(path, ".by"))
  if (!turn$by$origin %in% c("agent", "host")) .history_fail("history-turn-origin", path, " is an agent's or a notebook's")
  if (!identical(turn$by$turn, turn$id)) .history_fail("history-turn-id", path, ".by.turn must be the turn's own id")
  if (!is.null(turn$startedAt) && !is.null(turn$endedAt) && turn$endedAt < turn$startedAt) .history_fail("history-turn-time-order", path, " ends before it starts")
  .history_check_notes(turn$notes, paste0(path, ".notes"))
}

.history_check_start_rules <- function(start, path) {
  replay <- identical(start$kind, "replay")
  linked <- replay || identical(start$kind, "import")
  if (linked != !is.null(start$from)) .history_fail("history-start-from", path, " names where it comes from (from) exactly for a replay or an import")
  if (replay != !is.null(start$report)) .history_fail("history-start-report", path, " keeps a report exactly for a replay")
  if (!replay && !is.null(start$mapping)) .history_fail("history-start-mapping", path, " keeps a name mapping only for a replay")
  if (identical(start$kind, "import") && is.null(start$from$file)) .history_fail("history-start-import-file", path, " of an import names its file")
}

.history_check_patch_rules <- function(patch, path) {
  for (step in patch$steps) .history_check_step_rules(step, paste0(path, ".steps[\"", step$id, "\"]"))
  for (branch in patch$branches) {
    .history_check_by(branch$by, paste0(path, ".branches[\"", branch$id, "\"].by"))
    .history_check_notes(branch$notes, paste0(path, ".branches[\"", branch$id, "\"].notes"))
  }
  for (group in patch$groups) .history_check_group_rules(group, paste0(path, ".groups[\"", group$id, "\"]"))
  for (index in seq_along(patch$memberships)) {
    membership <- patch$memberships[[index]]
    if (.history_number(membership$from) > .history_number(membership$to)) {
      .history_fail("history-membership-order", path, ".memberships[", index - 1L, "] runs from a later step to an earlier one")
    }
  }
  if (anyDuplicated(vapply(patch$memberships, function(membership) membership$group, ""))) .history_fail("history-membership-twice", path, ".memberships names one group twice")
  for (turn in patch$turns) .history_check_turn_rules(turn, paste0(path, ".turns[\"", turn$id, "\"]"))
  for (kind in c("steps", "branches", "groups", "turns")) {
    ids <- vapply(patch[[kind]], function(item) item$id, "")
    if (anyDuplicated(ids)) .history_fail("history-patch-record-twice", path, ".", kind, " holds one record twice")
  }
}

.history_check_journal_rules <- function(entry, path) {
  .history_check_by(entry$by, paste0(path, ".by"))
  if (entry$purged != is.null(entry$before) || entry$purged != is.null(entry$after)) {
    .history_fail("history-journal-purge", path, " keeps what it replaced and made (before, after) exactly until it is purged")
  }
  if (entry$purged) return(invisible())
  .history_check_patch_rules(entry$before, paste0(path, ".before"))
  .history_check_patch_rules(entry$after, paste0(path, ".after"))
  if (!.history_same_keys(entry$before$history, names(entry$after$history))) {
    .history_fail("history-journal-history-fields", path, " must replace the same history fields it puts back")
  }
  if (startsWith(entry$op, "group.") && (length(entry$before$steps) > 0L || length(entry$after$steps) > 0L)) {
    .history_fail("history-journal-group-steps", path, " records which steps a group held (memberships), never the steps")
  }
  if (identical(entry$op, "squash")) .history_check_squash_entry(entry, path)
}

.history_in_id_order <- function(items) {
  numbers <- vapply(items, function(item) .history_number(item$id), 0)
  length(numbers) < 2L || all(diff(numbers) > 0)
}

.history_check_unique_names <- function(items, kind, label, name_of, path) {
  seen <- new.env(parent = emptyenv())
  for (item in items) {
    name <- name_of(item)
    if (is.null(name)) next
    problem <- .history_name_problem(kind, name)
    if (!is.null(problem)) .history_fail("history-name-form", path, ": ", problem)
    key <- .history_name_key(name)
    if (!is.null(seen[[key]])) .history_fail("history-name-shared", path, ": ", label(seen[[key]]), " and ", label(item), " share the name \"", name, "\"")
    assign(key, item, envir = seen)
  }
}

# One history's rules beyond its records' shapes (checked already).
.history_check_history_rules <- function(history, path) {
  where <- paste0(path, " \"", history$id, "\"")
  .history_check_by(history$by, paste0(path, ".by"))
  .history_check_start_rules(history$start, paste0(path, ".start"))
  if (!is.null(history$removed)) .history_check_by(history$removed$by, paste0(path, ".removed.by"))
  .history_check_notes(history$notes, paste0(path, ".notes"))

  steps <- new.env(parent = emptyenv())
  for (step in history$steps) {
    if (!is.null(steps[[step$id]])) .history_fail("history-id-twice", where, " holds the step \"", step$id, "\" twice")
    assign(step$id, step, envir = steps)
    .history_check_step_rules(step, paste0(path, ".steps[\"", step$id, "\"]"))
    if (.history_number(step$id) >= history$nextStep) .history_fail("history-id-past-next", where, ": step \"", step$id, "\" is numbered past nextStep")
  }
  if (!.history_in_id_order(history$steps)) .history_fail("history-id-order", where, " lists its steps out of id order")
  if (!identical(history$rootId, .history_root_step)) .history_fail("history-root-id", where, "'s root must be ", .history_root_step)
  root <- steps[[.history_root_step]]
  if (is.null(root)) .history_fail("history-root-missing", where, " has no root step ", .history_root_step)
  if (!.history_same_by(root$by, history$by)) .history_fail("history-root-by", where, "'s root is by whoever started it (its by)")
  for (step in history$steps) {
    if (!is.null(step$parent)) {
      parent <- steps[[step$parent]]
      if (is.null(parent) || !step$id %in% unlist(parent$children)) .history_fail("history-step-parent-link", where, ": step \"", step$id, "\" and its parent disagree")
    }
    for (child in unlist(step$children)) {
      found <- steps[[child]]
      if (is.null(found) || !identical(found$parent, step$id)) .history_fail("history-step-child-link", where, ": step \"", step$id, "\" lists a child that is not its own")
    }
  }

  branches <- new.env(parent = emptyenv())
  for (branch in history$branches) {
    if (!is.null(branches[[branch$id]])) .history_fail("history-id-twice", where, " holds the branch \"", branch$id, "\" twice")
    assign(branch$id, branch, envir = branches)
    .history_check_by(branch$by, paste0(path, ".branches[\"", branch$id, "\"].by"))
    .history_check_notes(branch$notes, paste0(path, ".branches[\"", branch$id, "\"].notes"))
    if (.history_number(branch$id) >= history$nextBranch) .history_fail("history-id-past-next", where, ": branch \"", branch$id, "\" is numbered past nextBranch")
  }
  if (!.history_in_id_order(history$branches)) .history_fail("history-id-order", where, " lists its branches out of id order")
  .history_check_unique_names(history$branches, "branch", function(item) paste0("branch \"", item$id, "\""), function(item) item$name, where)
  # Each branch's steps, in id order (one pass: a history of many steps on one branch costs what its steps cost).
  step_ids <- vapply(history$steps, function(step) step$id, "")
  step_branches <- vapply(history$steps, function(step) step$branch, "")
  branch_ids <- vapply(history$branches, function(branch) branch$id, "")
  stray <- which(!step_branches %in% branch_ids)
  if (length(stray) > 0L) {
    .history_fail("history-step-branch", where, ": step \"", step_ids[[stray[[1L]]]], "\" is on the branch \"", step_branches[[stray[[1L]]]], "\", which it does not hold")
  }
  own_steps <- split(step_ids, factor(step_branches, levels = branch_ids))
  root_branches <- Filter(function(branch) is.null(branch$base), history$branches)
  if (length(root_branches) != 1L) .history_fail("history-branch-root", where, " must have exactly one branch without a fork step (the one holding the root)")
  if (!identical(root$branch, root_branches[[1L]]$id)) .history_fail("history-branch-root-step", where, ": the root must be on the branch without a fork step")
  for (branch in history$branches) {
    label <- paste0(where, ": branch \"", branch$id, "\"")
    own <- own_steps[[branch$id]]
    if (length(own) == 0L) .history_fail("history-branch-empty", label, " has no step of its own")
    if (!is.null(branch$base)) {
      base <- steps[[branch$base]]
      if (is.null(base)) .history_fail("history-branch-fork-missing", label, " forks from a step the history does not hold")
      if (identical(base$branch, branch$id)) .history_fail("history-branch-fork-own", label, " forks from one of its own steps")
    }
    firsts <- Filter(function(id) {
      step <- steps[[id]]
      is.null(step$parent) || !identical(steps[[step$parent]]$branch, branch$id)
    }, own)
    if (length(firsts) != 1L || !identical(steps[[firsts[[1L]]]]$parent, branch$base)) {
      .history_fail("history-branch-line", label, "'s steps must form one line starting right after its fork step")
    }
    count <- 1L
    current <- steps[[firsts[[1L]]]]
    repeat {
      following <- Filter(function(child) identical(steps[[child]]$branch, branch$id), unlist(current$children))
      if (length(following) > 1L) .history_fail("history-branch-line", label, " splits at step \"", current$id, "\"; a branch is one line")
      if (length(following) == 0L) break
      current <- steps[[following[[1L]]]]
      count <- count + 1L
    }
    if (count != length(own)) .history_fail("history-branch-line", label, "'s steps must form one line starting right after its fork step")
    if (!identical(current$id, branch$tip)) .history_fail("history-branch-tip", label, "'s tip must be its last step (\"", current$id, "\")")
  }

  head <- steps[[history$headId]]
  if (is.null(head)) .history_fail("history-head-step", where, "'s head is not one of its steps")
  active <- branches[[history$activeBranch]]
  if (is.null(active)) .history_fail("history-active-branch", where, "'s active branch is not one of its branches")
  on_path <- FALSE
  walker <- steps[[active$tip]]
  while (!is.null(walker)) {
    if (identical(walker$id, head$id)) {
      on_path <- TRUE
      break
    }
    walker <- if (is.null(walker$parent)) NULL else steps[[walker$parent]]
  }
  if (!on_path) .history_fail("history-head-path", where, "'s head must be on its active branch's path")
  if (isTRUE(active$archived) && !identical(head$branch, active$id)) .history_fail("history-active-archived", where, "'s active branch is archived, so the head must be on it")
  main <- branches[[history$mainBranch]]
  if (is.null(main)) .history_fail("history-main-branch", where, "'s main branch is not one of its branches")
  if (isTRUE(main$archived)) .history_fail("history-main-archived", where, "'s main branch cannot be archived")
  if (!is.null(history$paused)) .history_check_pause_rules(history$paused, paste0(path, ".paused"))

  group_ids <- vapply(history$groups, function(group) group$id, "")
  if (anyDuplicated(group_ids)) .history_fail("history-id-twice", where, " holds the group \"", group_ids[anyDuplicated(group_ids)], "\" twice")
  for (group in history$groups) {
    .history_check_group_rules(group, paste0(path, ".groups[\"", group$id, "\"]"))
    if (.history_number(group$id) >= history$nextGroup) .history_fail("history-id-past-next", where, ": group \"", group$id, "\" is numbered past nextGroup")
  }
  if (!.history_in_id_order(history$groups)) .history_fail("history-id-order", where, " lists its groups out of id order")
  .history_check_unique_names(history$groups, "group", function(item) paste0("group \"", item$id, "\""), function(item) item$name, where)
  step_groups <- vapply(history$steps, function(step) step$group %||% NA_character_, "")
  stray <- which(!is.na(step_groups) & !step_groups %in% group_ids)
  if (length(stray) > 0L) {
    .history_fail("history-step-group", where, ": step \"", step_ids[[stray[[1L]]]], "\" is in the group \"", step_groups[[stray[[1L]]]], "\", which it does not hold")
  }
  grouped <- which(!is.na(step_groups))
  members <- split(grouped, factor(step_groups[grouped], levels = group_ids))
  for (group_id in group_ids) {
    own <- history$steps[members[[group_id]]]
    if (length(own) == 0L) .history_fail("history-group-empty", where, ": group \"", group_id, "\" has no step")
    # Steps are in id order, and along one branch a child's id is above its parent's.
    for (index in seq_along(own)[-1L]) {
      if (!identical(own[[index]]$branch, own[[1L]]$branch) || !identical(own[[index]]$parent, own[[index - 1L]]$id)) {
        .history_fail("history-group-run", where, ": group \"", group_id, "\"'s steps must be consecutive steps of one branch")
      }
    }
  }
  # A group never cuts a run of one turn's consecutive steps on its branch: a turn that acts
  # again after someone else's step starts a new run, which the group need not hold.
  for (step in history$steps) {
    if (is.null(step$by$turn) || is.null(step$parent)) next
    parent <- steps[[step$parent]]
    if (!is.null(parent) && identical(parent$branch, step$branch) && identical(parent$by$turn, step$by$turn) &&
        !identical(parent$group, step$group)) {
      .history_fail("history-group-turn", where, ": a group cuts the run of turn \"", step$by$turn, "\" between steps \"", parent$id, "\" and \"", step$id,
                    "\"; a group holds whole runs of a turn")
    }
  }

  bookmarked <- unlist(lapply(history$steps, function(step) {
    lapply(c(step$bookmark, .history_carried(step, "bookmarks")), function(name) list(id = step$id, name = name))
  }), recursive = FALSE)
  .history_check_unique_names(bookmarked, "bookmark", function(item) paste0("step \"", item$id, "\""), function(item) item$name, where)
  for (step in history$steps) {
    if (!identical(step$kind, "squashed")) next
    own <- vapply(step$notes, function(note) note$id, "")
    if (!all(.history_carried(step, "notes") %in% own)) .history_fail("history-squash-note-held", where, ": step \"", step$id, "\" carries a note it does not hold")
  }
  every_note <- c(
    history$notes,
    unlist(lapply(history$branches, function(branch) branch$notes), recursive = FALSE),
    unlist(lapply(history$groups, function(group) group$notes), recursive = FALSE),
    unlist(lapply(history$steps, function(step) step$notes), recursive = FALSE),
    unlist(lapply(history$turns, function(turn) turn$notes), recursive = FALSE)
  )
  note_ids <- vapply(every_note, function(note) note$id, "")
  if (anyDuplicated(note_ids)) .history_fail("history-id-twice", where, " holds the note \"", note_ids[anyDuplicated(note_ids)], "\" twice")
  past <- note_ids[.history_number(note_ids) >= history$nextNote]
  if (length(past) > 0L) .history_fail("history-id-past-next", where, ": note \"", past[[1L]], "\" is numbered past nextNote")
  turn_ids <- vapply(history$turns, function(turn) turn$id, "")
  if (anyDuplicated(turn_ids)) .history_fail("history-id-twice", where, " holds the turn \"", turn_ids[anyDuplicated(turn_ids)], "\" twice")
  for (turn in history$turns) {
    .history_check_turn_rules(turn, paste0(path, ".turns[\"", turn$id, "\"]"))
    if (is.null(branches[[turn$branch]])) .history_fail("history-turn-branch", where, ": turn \"", turn$id, "\" acts on a branch the history does not hold")
  }
  turn_of <- vapply(history$steps, function(step) step$by$turn %||% NA_character_, "")
  stray <- which(!is.na(turn_of) & !turn_of %in% turn_ids)
  if (length(stray) > 0L) {
    .history_fail("history-step-turn", where, ": step \"", step_ids[[stray[[1L]]]], "\" belongs to the turn \"", turn_of[[stray[[1L]]]], "\", which it does not hold")
  }
  # A turn that only acted outside the state (a vote published) keeps that on record.
  for (turn in history$turns) {
    if (!turn$id %in% turn_of && length(turn$outside) == 0L) .history_fail("history-turn-empty", where, ": turn \"", turn$id, "\" has no step and did nothing outside the state")
  }

  journal_ids <- vapply(history$journal, function(entry) entry$id, "")
  if (anyDuplicated(journal_ids)) .history_fail("history-id-twice", where, " holds the journal entry \"", journal_ids[anyDuplicated(journal_ids)], "\" twice")
  for (entry in history$journal) {
    if (.history_number(entry$id) >= history$nextJournal) .history_fail("history-id-past-next", where, ": journal entry \"", entry$id, "\" is numbered past nextJournal")
    .history_check_journal_rules(entry, paste0(path, ".journal[\"", entry$id, "\"]"))
  }
  if (!.history_in_id_order(history$journal)) .history_fail("history-id-order", where, " lists its journal out of id order")
  if (!is.null(history$removed) &&
      !any(vapply(history$journal, function(entry) identical(entry$op, "remove") && !isTRUE(entry$purged), TRUE))) {
    .history_fail("history-removed-journal", where, " is removed, so its journal must keep the removal (to restore it)")
  }
  invisible(history)
}

# A session file as read: its header records, every history, its scope
# naming exactly the histories it holds, and the stale steps it names holding
# on those histories (validateSession).
.history_validate_session <- function(session) {
  .history_check_record("Session", session, "session")
  ids <- character()
  for (history in session$histories) {
    .history_check_history_rules(history, "history")
    if (history$id %in% ids) .history_fail("history-id-twice", "session holds the history \"", history$id, "\" twice")
    ids <- c(ids, history$id)
  }
  .history_check_unique_names(
    Filter(function(history) is.null(history$removed), session$histories), "history",
    function(item) paste0("history \"", item$id, "\""), function(item) item$name, "session"
  )
  active <- Filter(function(history) identical(history$id, session$activeHistory), session$histories)
  if (length(active) == 0L) .history_fail("history-active-unknown", "session's active history is not one of its histories")
  if (!is.null(active[[1L]]$removed)) .history_fail("history-active-removed", "session's active history cannot be removed")
  if (!identical(unlist(session$scope$histories) %||% character(), ids)) {
    .history_fail("history-scope-histories", "session.scope must name exactly the histories it holds, in order")
  }
  for (entry in session$scope$branches) {
    history <- Filter(function(candidate) identical(candidate$id, entry$history), session$histories)
    if (length(history) == 0L) .history_fail("history-scope-history", "session.scope names branches of a history it does not hold (\"", entry$history, "\")")
    known <- vapply(history[[1L]]$branches, function(branch) branch$id, "")
    if (!all(unlist(entry$branches) %in% known)) .history_fail("history-scope-branch", "session.scope names a branch the history \"", entry$history, "\" does not hold")
  }
  types <- vapply(session$actions, function(stamp) stamp$type, "")
  versions <- vapply(session$actions, function(stamp) as.numeric(stamp$version), 0)
  ordered <- order(types, versions, method = "radix")
  if (!identical(ordered, seq_along(types)) || anyDuplicated(data.frame(types, versions))) {
    .history_fail("history-session-actions-order", "session.actions must be sorted by type then version, each pair once")
  }
  used <- character()
  for (history in session$histories) {
    journal_steps <- unlist(lapply(Filter(function(entry) !isTRUE(entry$purged), history$journal),
                                   function(entry) c(entry$before$steps, entry$after$steps)), recursive = FALSE)
    for (step in c(history$steps, journal_steps)) {
      if (identical(step$kind, "action")) used <- c(used, paste0(step$type, "@", format(step$v, scientific = FALSE)))
    }
    if (!is.null(history$paused) && !is.null(history$paused$draft)) {
      .history_fail("history-session-paused-draft", "session: history \"", history$id, "\" keeps a paused draft; a file squashes it into a step first")
    }
  }
  stamped <- if (length(types) == 0L) character() else paste0(types, "@", format(versions, scientific = FALSE, trim = TRUE))
  if (!setequal(stamped, unique(used)) || length(stamped) != length(unique(used))) {
    .history_fail("history-session-actions", "session.actions must stamp exactly each action and version its steps use")
  }
  .history_check_scope_holds(session$scope, session$histories)
  .history_validate_carried(session$computed, session$scope)
  .history_validate_library_files(session$library, session$scope)
  .history_check_stale(session$stale, session$histories)
  invisible(session)
}

# The stale steps a file names against its histories (checkStale): grouped by
# history in the file's order, each step once and in path order, applied and
# on the path to its history's head; each input one the step read, once, in
# the order of the read inputs, its cause on that path (before the step
# exactly when it changed while the step's result was computed); the step's
# cause the earliest of them.
.history_check_stale <- function(stale, histories) {
  order <- vapply(histories, function(history) history$id, "")
  last <- c(-1, -1)
  for (index in seq_along(stale)) {
    entry <- stale[[index]]
    where <- paste0("session.stale[", index - 1L, "]")
    at <- match(entry$history, order)
    if (is.na(at)) .history_fail("history-stale-owner", where, " names a history the file does not hold (\"", entry$history, "\")")
    if (at < last[[1L]]) .history_fail("history-stale-order", "session.stale lists its histories in another order than the file holds them")
    if (at != last[[1L]]) {
      # The path to the head, once a history: its stale steps stand together.
      history <- histories[[at]]
      steps <- stats::setNames(history$steps, vapply(history$steps, function(step) step$id, ""))
      path <- .steps_from_root(steps, steps[[history$headId]])
      ids <- vapply(path, function(step) step$id, "")
    }
    own <- match(entry$step, ids)
    if (is.na(own)) .history_fail("history-stale-step-path", where, " names step ", entry$step, ", which is not on the path to the head of \"", history$id, "\"")
    if (at == last[[1L]] && own <= last[[2L]]) .history_fail("history-stale-order", "session.stale lists the steps of \"", history$id, "\" more than once or out of path order")
    last <- c(at, own)
    step <- path[[own]]
    if (!identical(step$status, "applied")) .history_fail("history-stale-step-applied", where, " names step ", step$id, ", which no longer applies")
    if (length(entry$inputs) == 0L) .history_fail("history-stale-inputs", where, " names no input that changed")
    ranks <- match(vapply(entry$inputs, function(item) item$input, ""), .history_read_inputs)
    if (length(ranks) > 1L && any(diff(ranks) <= 0)) .history_fail("history-stale-inputs-order", where, " lists its inputs more than once or out of order")
    first <- NULL
    for (item in entry$inputs) {
      if (!item$input %in% names(step$reads)) .history_fail("history-stale-input-read", where, " names ", item$input, ", which step ", step$id, " did not read")
      if (is.null(item$cause)) {
        if (isTRUE(item$during)) .history_fail("history-stale-input-during", where, ": ", item$input, " changed while the step was computed, so its cause is a step")
        next
      }
      position <- match(item$cause, ids)
      if (identical(item$input, "history") || is.na(position) || position == own) {
        .history_fail("history-stale-cause-path", where, ": the cause of ", item$input, " is not another step on the path to the head")
      }
      if ((position < own) != isTRUE(item$during)) {
        .history_fail("history-stale-cause-order", where, ": ", item$input, "'s cause comes ", if (isTRUE(item$during)) "after" else "before", " the step")
      }
      if (is.null(first) || position < match(first, ids)) first <- item$cause
    }
    if (!identical(entry$cause, first)) .history_fail("history-stale-cause", where, "'s cause must be the earliest of its inputs' causes")
  }
  invisible(stale)
}

# The gene axis an element of `slot` lies on, as a session names it
# (data/anndata/var-axes.js, geneAxisOfElement): "X" or "raw",
# "mod/<modality>" or "mod/<modality>/raw" for a modality's; NULL for an
# element that is not on the genes.
.gene_axis <- function(slot, modality = NULL) {
  if (!slot %in% c("var", "varm", "raw.var", "raw.varm")) return(NULL)
  raw <- startsWith(slot, "raw.")
  if (is.null(modality)) return(if (raw) "raw" else "X")
  paste0("mod/", modality, if (raw) "/raw")
}

# The computed results a file names (ComputedCarried) against what it shares
# (validateCarried): each result once by each code, in the order of their ids
# and codes, with each element once; its values are carried for every element or for none, and
# with them the file holds the cells of the scope their rows are; a file of
# steps only names none. The digest of every gene axis its values lie on is
# there too, and no other.
.history_validate_carried <- function(carried, scope) {
  .history_check_record("ComputedCarried", carried, "session.computed")
  if (identical(scope$content, "steps") && (length(carried$results) > 0L || length(carried$scopes) > 0L)) {
    .history_fail("history-computed-scope", "session.computed of steps only names no computed result")
  }
  own <- vapply(carried$results, function(result) .computed_values_name(result$id, result$code), "")
  # Compared as text by code point, as JavaScript compares them, whatever the locale.
  if (anyDuplicated(own) > 0L || is.unsorted(order(own, method = "radix"))) {
    .history_fail("history-computed-order", "session.computed.results must be sorted by id and code, each once")
  }
  for (at in seq_along(carried$results)) {
    result <- carried$results[[at]]
    where <- paste0("session.computed.results[", at - 1L, "]")
    if (length(result$elements) == 0L) .history_fail("history-computed-elements", where, " names no element")
    with_values <- !is.null(result$elements[[1L]]$arrays)
    if (with_values && !is.null(result$scope) && !result$scope %in% names(carried$scopes)) {
      .history_fail("history-computed-scope-held", where, " carries values on a scope the file does not hold the cells of")
    }
    seen <- character()
    for (element in result$elements) {
      key <- paste(element$modality %||% "", element$slot, element$key, sep = "\u0001")
      if (key %in% seen) .history_fail("history-computed-element-twice", where, " holds ", element$slot, "/", element$key, " twice")
      seen <- c(seen, key)
      if (is.null(element$arrays) == with_values || is.null(element$literals) == with_values) {
        .history_fail("history-computed-values", where, " carries the values of every element of it, or of none")
      }
      for (digest in element$arrays) {
        if (!.is_json_string(digest)) .history_fail("history-computed-digest", where, " names an array of ", element$slot, "/", element$key, " without its digest")
      }
    }
  }
  for (digest in carried$scopes) {
    if (!.is_json_string(digest)) .history_fail("history-computed-scope-digest", "session.computed.scopes must name each scope's cells by the digest of an array")
  }
  carrying <- Filter(function(element) !is.null(element$arrays), unlist(lapply(carried$results, function(result) result$elements), recursive = FALSE))
  axes <- unique(unlist(lapply(carrying, function(element) .gene_axis(element$slot, element$modality))))
  digests <- vapply(carried$genes, function(digest) .is_json_string(digest) && grepl("^[0-9a-f]{16}$", digest), NA)
  if (!setequal(names(carried$genes), axes) || !all(digests)) {
    .history_fail("history-computed-genes", "session.computed.genes must name the digest of every gene axis its values lie on, and no other")
  }
  invisible(carried)
}

# The person's own files a session carries (OwnLibraryFile) against what it
# shares (validateLibraryFiles): each once, in the order of their digests, the
# content of each a Uint8Array with that digest, and none where the share left
# them out.
.history_validate_library_files <- function(files, scope) {
  if (!.is_json_array(files)) .history_fail("history-library-list", "session.library must be a list")
  if (identical(scope$library, "leave-out") && length(files) > 0L) {
    .history_fail("history-library-scope", "session.library holds files its scope leaves out (library)")
  }
  for (at in seq_along(files)) {
    file <- files[[at]]
    where <- paste0("session.library[", at - 1L, "]")
    .history_check_record("OwnLibraryFile", file, where)
    if (at > 1L && !(files[[at - 1L]]$sha256 < file$sha256)) {
      .history_fail("history-library-order", "session.library must be sorted by digest, each file once")
    }
    if (!grepl("^Uint8Array:[1-9][0-9]*:[0-9a-f]{64}$", file$array) || !endsWith(file$array, paste0(":", file$sha256))) {
      .history_fail("history-library-digest", where, " names a content that is not the file's own")
    }
  }
  invisible(files)
}

# What the share chose is what the file holds (checkScopeHolds).
.history_check_scope_holds <- function(scope, histories) {
  if (identical(scope$content, "steps") && (!identical(scope$results, "recompute") || !identical(scope$intermediates, "recompute"))) {
    .history_fail("history-scope-steps-results", "session.scope of steps only holds no results (results and intermediates are recompute)")
  }
  for (history in histories) {
    where <- paste0("session: history \"", history$id, "\"")
    if (!isTRUE(scope$chats) && length(history$chats) > 0L) .history_fail("history-scope-chats", where, " holds conversations its scope leaves out (chats)")
    if (!isTRUE(scope$journal) && length(history$journal) > 0L) .history_fail("history-scope-journal", where, " holds Recently deleted, which its scope leaves out (journal)")
    if (!isTRUE(scope$notes)) {
      items <- c(list(history), history$branches, history$groups, history$steps, history$turns)
      noted <- any(vapply(items, function(item) length(item$notes) > 0L, TRUE)) ||
        any(vapply(history$steps, function(step) !is.null(step$bookmark), TRUE))
      if (noted) .history_fail("history-scope-notes", where, " holds notes or bookmarks its scope leaves out (notes)")
    }
  }
  if (!identical(scope$content, "state")) return(invisible())
  if (length(histories) != 1L || length(histories[[1L]]$branches) != 1L) .history_fail("history-state-shape", "session.scope of a state holds one history of one branch")
  history <- histories[[1L]]
  steps <- history$steps
  if (length(steps) != 2L || !identical(steps[[2L]]$kind, "squashed") || !identical(steps[[2L]]$squashed$cause, "share") ||
      !identical(history$headId, steps[[2L]]$id)) {
    .history_fail("history-state-steps", "session.scope of a state holds the root and one squashed step (cause share), shown")
  }
  if (length(history$turns) > 0L || length(history$groups) > 0L || length(history$notes) > 0L || length(steps[[1L]]$notes) > 0L ||
      length(steps[[2L]]$notes) > 0L || length(history$journal) > 0L || length(history$chats) > 0L) {
    .history_fail("history-state-records", "session.scope of a state holds no turn, group, note, journal or conversation")
  }
  # Privacy: a state shared without its history names nobody (no agent, model, notebook, person or turn).
  anonymous <- function(by) {
    by$origin %in% c("user", "startup") && is.null(by$agent) && is.null(by$model) && is.null(by$host) && is.null(by$person) &&
      is.null(by$turn)
  }
  if (!all(vapply(c(list(history$by, steps[[1L]]$by, steps[[2L]]$by), history$paused$by), anonymous, TRUE))) {
    .history_fail("history-state-by", "session.scope of a state names nobody: every by is the person or the opening, with no agent, model, notebook, name or turn")
  }
  invisible()
}
