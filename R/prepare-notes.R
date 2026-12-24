# What cellucid_prepare() says of `data` as it writes it -- and
# cellucid_view() and cellucid_serve(), which read `data` through the same
# plan (dataset-plan.R): a part it does not write as `data` holds it, or what
# it changes or how it reads one, and why. A note is a record, as
# cellucid-python's prepare_data._data.Note is: the argument the part belongs
# to, a reason code, the parts it names and the sentence said. It is said as
# a message of class cellucid_note that carries those fields, so a caller
# reads what was left out, and why, from the condition, and muffles it with
# suppressMessages() as any message.

# Why (a note's `reason`). Each code's meaning, and which writers give it,
# is inst/prepare_note_reasons.json, the list this package shares with
# cellucid-python (its home: src/cellucid/prepare_note_reasons.json): a case
# both packages meet has one code. These are the codes this package gives.
.note_reasons <- c(
  "no-encoding", "not-coordinates", "one-matrix", "one-graph", "record-of-unwritten-graph",
  "no-stored-value", "not-a-record-part", "colors-not-text", "colors-not-categorical",
  "too-few-colors", "color-not-hex", "names-made-unique", "names-changed-when-read", "no-embedding",
  "key-read-twice", "not-a-store-key", "other-cells", "not-symmetric", "no-matrix", "unnamed-assays", "of-a-modality",
  "not-the-record-form", "values-not-stored", "read-failed", "read-in-blocks", "not-an-image", "fullres-image",
  "image-without-coordinates", "not-in-the-file", "totals-of-other-values"
)

# A note: `component`, the cellucid_prepare() argument the part belongs to
# (given, the argument replaces what `data` holds of it, and the note goes
# with it; NA for one no argument replaces); `reason`, one of .note_reasons;
# `elements`, where each part is in `data` (meta.data$day, reducedDims$umap,
# misc$small; the names themselves, for names made unique); and the sentence
# said, joined from `...` as message() joins its arguments. The record and
# the message said of it share the class and the fields, so a note is read
# the same way from components$notes and from the condition.
.note <- function(component, reason, elements, ...) {
  stopifnot(length(reason) == 1L, reason %in% .note_reasons)
  structure(
    list(component = component, reason = reason, elements = as.character(elements), text = .condition_text(...)),
    class = "cellucid_note"
  )
}

# The note with `prefix` before its sentence (which object it is about).
.note_prefixed <- function(note, prefix) {
  note$text <- .condition_text(prefix, note$text)
  note
}

# Say one note: a message of class cellucid_note carrying its fields.
.say_note <- function(note) {
  message(.classed_message("cellucid_note", unclass(note), note$text))
}

# The notes no argument given replaces (`replaced`: the names of the
# arguments whose values replace what `data` holds).
.notes_kept <- function(notes, replaced) {
  Filter(function(note) is.na(note$component) || !note$component %in% replaced, notes)
}

# The note of `what` ("Cell names", "Gene names") made unique (`renamed`, the
# pairs .make_unique_names() gives), naming each name held more than once.
.names_made_unique_note <- function(component, renamed, what) {
  repeated <- unique(vapply(renamed, function(pair) pair[[1L]], ""))
  .note(component, "names-made-unique", repeated, what, ": ", .unique_names_note(0, renamed, NULL))
}
