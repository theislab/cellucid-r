# What cellucid_prepare() says of `data` (R/prepare-notes.R): the value of
# `code` and each note it said (a message of class cellucid_note), muffled, in
# order. Each note's sentence is the message said.
notes_of <- function(code) {
  notes <- list()
  value <- withCallingHandlers(code, cellucid_note = function(note) {
    testthat::expect_identical(conditionMessage(note), paste0(note$text, "\n"))
    notes[[length(notes) + 1L]] <<- note
    invokeRestart("muffleMessage")
  })
  list(value = value, notes = notes)
}

# What notes say, as data: each one's reason and the parts of `data` it names,
# "<reason>: <part>, <part>".
noted <- function(notes) {
  vapply(notes, function(note) paste0(note$reason, ": ", paste(note$elements, collapse = ", ")), "")
}

# Each note's reason.
reasons_of <- function(notes) vapply(notes, function(note) note$reason, "")

# The notes of one component (the cellucid_prepare() argument they belong to).
notes_on <- function(notes, component) Filter(function(note) identical(note$component, component), notes)
