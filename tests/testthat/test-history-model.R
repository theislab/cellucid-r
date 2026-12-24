# The history model R reads sessions with, generated from the web app's
# (cellucid-python's tests/test_history_model.py, case for case).
#
# inst/history_model.schema.json is the web app's historyModelDocument
# (app/history/model.js) byte for byte: its home is the web repository's
# tests/fixtures/history-model.schema.json, and the test compares the two
# files. R/history-model-generated.R is written from it by
# tools/generate-history-model.R and must be current; the reading model
# (R/history.R, the session, the apply plan) exposes every field of every
# record the schema names; the names rule and the constants are the schema's.

# What to run once the schema is the web app's again: the model's R file is
# written from it.
.generate_history_model <- ", then `Rscript tools/generate-history-model.R` here"

schema_path <- function() file.path(cellucid_repository_root(), "inst", "history_model.schema.json")
history_schema <- function() jsonlite::read_json(schema_path(), simplifyVector = FALSE)

test_that("the schema is the web app's, byte for byte", {
  expect_shared_file("inst/history_model.schema.json", "tests/fixtures/history-model.schema.json", then = .generate_history_model)
})

test_that("the schema is the model the web app's source makes now", {
  # Against app/history/model.js itself, not only the web app's committed
  # file: a model changed (a domain added) without writing the copies again
  # fails here, as it fails the web suite.
  schema <- readChar(schema_path(), file.size(schema_path()), useBytes = TRUE)
  expect_identical(cellucid_rendered_by_web("scripts/generate-history-model.mjs", "renderHistoryModel"), schema,
                   info = paste0("Run `", cellucid_sync_shared_files, "` in the web repository (cellucid)", .generate_history_model, "."))
})

test_that("the generated model is current", {
  # The generator is in the checkout only (.Rbuildignore).
  skip_if_not(cellucid_is_source_checkout(), "the generator is in the checkout only")
  generator <- new.env()
  sys.source(file.path(cellucid_repository_root(), "tools", "generate-history-model.R"), envir = generator)
  target <- file.path(cellucid_repository_root(), "R", "history-model-generated.R")
  expect_identical(generator$render_history_model(cellucid_repository_root()), readChar(target, file.size(target), useBytes = TRUE),
                   info = "R/history-model-generated.R is stale: run Rscript tools/generate-history-model.R")
})

test_that("every record of the schema has its fields", {
  schema <- history_schema()
  fields <- cellucid:::.history_fields
  expect_setequal(names(fields), names(schema$`$defs`))
  for (name in names(schema$`$defs`)) {
    definition <- schema$`$defs`[[name]]
    keys <- vapply(fields[[name]], function(field) field$key, "")
    optional <- vapply(fields[[name]], function(field) field$optional, TRUE)
    expect_setequal(keys, names(definition$properties))
    expect_identical(keys[!optional], as.character(unlist(definition$required)), info = name)
  }
})

test_that("the reading model exposes every field of the schema", {
  session <- cellucid_read_session(testthat::test_path("fixtures", "history_golden", "history_golden.cellucid-session"))
  history <- cellucid_history(session)
  records <- list(
    History = history, Branch = history$branches[[2L]], Step = cellucid_step(history, "s5"), Turn = history$turns[[2L]],
    Note = history$notes[[1L]], JournalEntry = history$journal[[1L]], Start = cellucid_history(session, "Annotation (replay)")$start,
    Scope = session$scope, AppStamp = session$app, ActionStamp = session$actions[[1L]], Requires = session$requires, By = history$by,
    StaleStep = session$stale[[1L]], StaleInput = session$stale[[1L]]$inputs[[1L]]
  )
  for (name in names(records)) {
    for (field in cellucid:::.history_fields[[name]]) {
      expect_true(field$attr %in% names(records[[name]]) || field$key %in% names(records[[name]]),
                  info = paste0(name, ".", field$key, " is not exposed as ", field$attr))
    }
  }
  # A step table's columns are cellucid-python's.
  expect_identical(names(cellucid_steps(history)), cellucid:::.history_step_columns)
  # What the history adds to a step's parameters is read with them, and stands in its line of code.
  markers <- cellucid_step(history, "s4")
  expect_identical(markers$params, list(analysis = "markers", opened = list(markers = list(groupBy = "cell_type"))))
  expect_identical(markers$code, 'run_analysis("markers", opened={"groupBy":"cell_type"})')
})

test_that("names are compared as the web app compares them", {
  expect_identical(cellucid:::.history_normalize_name("  Without  alpha \t"), "Without alpha")
  expect_identical(cellucid:::.history_name_key("ÉQUIPE  One"), "équipe one")
  expect_identical(cellucid:::.history_name_problem("branch", "   "), "A branch needs a name.")
  expect_identical(cellucid:::.history_name_problem("branch", "a\u0007b"), "A branch name cannot hold control characters.")
  expect_identical(cellucid:::.history_name_problem("branch", "B7"),
                   'A branch cannot be called "B7": that is the form of a branch id. Choose another name.')
  expect_null(cellucid:::.history_name_problem("branch", "B2 cells"))
  expect_null(cellucid:::.history_name_problem("history", "T-cells"))
  expect_null(cellucid:::.history_name_problem("bookmark", "b7"))
  # The white space set is the schema's, code point for code point.
  expect_identical(sprintf("U+%04X", cellucid:::.history_name_white_space), unlist(history_schema()$`x-names`$whiteSpace))
})

test_that("a category is named by its label's text, as the schema writes it", {
  # The schema's examples are the web app's labels and their text: each reads the same here.
  examples <- history_schema()$`x-categoryLabels`$examples
  expect_true(length(examples) > 0L)
  for (example in examples) expect_identical(cellucid:::.category_label(example[[1L]]), example[[2L]])
  # A factor's levels are text, and R's integers and doubles name a category alike.
  expect_identical(cellucid:::.category_label(2L), cellucid:::.category_label(2))
})

test_that("a highlight group's column is named as the schema's examples say", {
  # One name for a group's column in every writer: an apply's and a pull's here, the web app's copy and exports.
  examples <- history_schema()$`x-highlightColumns`$examples
  expect_true(length(examples) > 0L)
  for (example in examples) {
    group <- unlist(example[[1L]])
    expect_identical(cellucid:::.highlight_column(group[[1L]], group[[2L]], group[[3L]], group[[4L]]), example[[2L]])
  }
})

test_that("a path's steps stand in the order the schema's examples say", {
  examples <- history_schema()$`x-stepOrder`$examples
  expect_true(length(examples) > 0L)
  for (example in examples) {
    path <- lapply(example[[1L]], function(step) list(id = step[[1L]], read_at = step[[2L]], kind = step[[3L]], touches = step[[4L]]))
    expect_identical(vapply(cellucid:::.history_as_computed(path), function(step) step$id, ""), unlist(example[[2L]]))
  }
})

test_that("two lists of numbers are the same as the schema's examples say", {
  # An R object holds floats as doubles and integers at 32 bits: each example whose values R holds so is the same,
  # or not, here as the schema says.
  r_values <- function(side) {
    values <- vapply(side$values, function(value) if (identical(value, "NaN")) NaN else as.numeric(value), numeric(1))
    if (startsWith(side$dtype, "float")) return(values)
    if (all(abs(values) <= .Machine$integer.max)) as.integer(values) else NULL
  }
  examples <- history_schema()$`x-sameNumbers`$examples
  expect_true(length(examples) > 0L)
  compared <- 0L
  for (example in examples) {
    a <- r_values(example[[1L]])
    b <- r_values(example[[2L]])
    if (is.null(a) || is.null(b)) next
    expect_identical(cellucid:::.apply_same_column(a, b), example[[3L]])
    expect_identical(cellucid:::.apply_same_column(b, a), example[[3L]])
    compared <- compared + 1L
  }
  expect_gt(compared, 0L)
})

test_that("the constants are the schema's", {
  schema <- history_schema()
  constants <- schema$`x-constants`
  expect_identical(c(cellucid:::.history_root_step, cellucid:::.history_first_branch, cellucid:::.history_first_branch_name),
                   c(constants$rootStep, constants$firstBranch, constants$firstBranchName))
  expect_identical(cellucid:::.history_lane_count, constants$laneCount)
  expect_identical(cellucid:::.history_outside_change_type, constants$outsideChangeType)
  expect_identical(as.list(cellucid:::.history_root_labels), constants$rootLabels)
  expect_identical(cellucid:::.history_domains, unlist(schema$`x-domains`))
  expect_identical(cellucid:::.history_method_domains, unlist(schema$`x-methodDomains`))
  expect_identical(cellucid:::.history_journal_ops, unlist(schema$`x-journalOps`))
  expect_identical(as.list(cellucid:::.history_id_patterns), schema$`x-ids`)
})

# What the history model refuses `object` by: its error's `code` (the web
# app's), or NULL where it takes it.
history_refusal <- function(object) {
  tryCatch({ object; NULL }, cellucid_history_model_error = function(error) error)
}

test_that("a record that breaks the model is refused naming the path and the rule", {
  by <- list(origin = "agent", agent = NULL, model = NULL, host = NULL, person = NULL, turn = NULL)
  error <- history_refusal(cellucid:::.history_check_by(by, "by"))
  expect_identical(error$code, "history-by-agent")
  # The sentence names the path and the rule.
  expect_identical(conditionMessage(error), 'by names an agent exactly when its origin is "agent"')
  expect_identical(history_refusal(cellucid:::.history_check_record("By", c(by, list(colour = 1)), "by"))$code, "history-unknown-field")
  user <- by
  user$origin <- "user"
  error <- history_refusal(cellucid:::.history_check_record("Branch", list(
    id = "b1", name = "X", base = "s1", tip = "s2", createdAt = 0, by = user, lane = 9L, locked = FALSE, archived = FALSE, notes = list()
  ), "branch"))
  expect_identical(error$code, "history-value")
  expect_identical(conditionMessage(error), "branch.lane must be a whole number from 0 to 7")
})

# --- The rules of a paused recording, a squash and a group edit --------------------
# (the web app's tests/history-model-contract.test.mjs and cellucid-python's
# test_history_model.py, on the golden history's own records)

golden_raw_histories <- function() {
  path <- test_path("fixtures", "history_golden", "history_golden.cellucid-session")
  file <- session_unframe(readBin(path, "raw", file.size(path)))
  ids <- vapply(file$manifest$chunks, function(entry) entry$id, "")
  json <- function(id) {
    at <- match(id, ids)
    jsonlite::parse_json(text_of(session_payload(file$manifest$chunks[[at]], file$chunks[[at]])), simplifyVector = FALSE)
  }
  lapply(file$manifest$histories, function(record) {
    record$steps <- do.call(c, lapply(unlist(record$steps), json))
    record$journal <- if (is.null(record$journal)) list() else json(record$journal)
    record$chats <- list()
    record
  })
}

raw_step_at <- function(history, id) which(vapply(history$steps, function(step) step$id, "") == id)

test_that("a pause, a squash and a group edit keep their rules", {
  histories <- golden_raw_histories()
  s14 <- raw_step_at(histories[[1L]], "s14")
  s16 <- raw_step_at(histories[[1L]], "s16")
  cases <- list(
    list(2L, function(t) { t$paused$by <- list(); t }, "history-pause-by"),
    list(2L, function(t) { t$paused$by <- c(t$paused$by, t$paused$by); t }, "history-by-twice"),
    list(1L, function(t) { t$steps[[s14]]$squashed$carried$bookmarks <- list("Kept"); t },
         "history-squash-carried"),
    list(1L, function(t) { t$steps[[s16]]$squashed$carried$notes <- list("n6", "n6"); t }, "history-squash-carried-twice"),
    list(1L, function(t) { t$steps[[s16]]$squashed$carried$bookmarks <- list("Before tidying", "BEFORE  tidying"); t },
         "history-squash-carried-twice"),
    list(1L, function(t) { t$steps[[s16]]$notes <- list(); t }, "history-squash-note-held"),
    list(1L, function(t) { t$steps[[s16]]$squashed$carried$bookmarks <- list("Markers saved"); t },
         "history-name-shared"),
    list(1L, function(t) { t$journal[[7L]]$after$steps[[2L]]$squashed$count <- 3L; t },
         "history-squash-count-sum"),
    list(1L, function(t) { t$journal[[7L]]$after$steps[[2L]]$squashed$carried$bookmarks <- list(); t },
         "history-squash-bookmarks"),
    list(1L, function(t) { t$journal[[7L]]$after$steps[[2L]]$squashed$carried$notes <- list(); t },
         "history-squash-notes"),
    list(1L, function(t) { t$journal[[7L]]$before$steps[[2L]]$branch <- "b1"; t }, "history-squash-run"),
    list(1L, function(t) { t$journal[[7L]]$after$steps[[2L]]$group <- "g0"; t },
         "history-squash-groups"),
    list(1L, function(t) {
      t$journal[[7L]]$after$steps[[2L]]$squashed$cause <- "clear"
      t$journal[[7L]]$after$steps[[2L]]$squashed$carried <- list(notes = list(), bookmarks = list())
      t
    }, "history-squash-made"),
    list(1L, function(t) { t$journal[[3L]]$after$memberships[[1L]]$from <- "s4"; t },
         "history-membership-order"),
    list(1L, function(t) { t$journal[[3L]]$after$memberships <- rep(t$journal[[3L]]$after$memberships, 2L); t },
         "history-membership-twice"),
    list(1L, function(t) { t$journal[[3L]]$after$steps <- list(t$steps[[raw_step_at(t, "s2")]]); t },
         "history-journal-group-steps")
  )
  for (case in cases) {
    history <- histories[[case[[1L]]]]
    expect_silent(cellucid:::.history_check_history_rules(history, "history"))
    expect_identical(history_refusal(cellucid:::.history_check_history_rules(case[[2L]](history), "history"))$code, case[[3L]])
  }
})

# --- The stale steps a file names (the web app's checkStale, cellucid-python's _check_stale) ----------

test_that("a session names stale steps that hold on its histories", {
  path <- test_path("fixtures", "history_golden", "history_golden.cellucid-session")
  manifest <- session_unframe(readBin(path, "raw", file.size(path)))$manifest
  histories <- golden_raw_histories()
  check <- function(stale) history_refusal(cellucid:::.history_check_stale(stale, histories))$code
  expect_null(check(manifest$stale))
  expect_identical(vapply(manifest$stale, function(entry) entry$step, ""), "s4")
  edit <- function(change) {
    stale <- manifest$stale
    stale[[1L]] <- change(stale[[1L]])
    stale
  }
  input <- function(entry, ...) { entry$inputs[[1L]] <- utils::modifyList(entry$inputs[[1L]], list(...)); entry }
  cases <- list(
    list(edit(function(entry) { entry$history <- "t-00000000-0000-4000-8000-000000000000"; entry }),
         "history-stale-owner"),
    list(edit(function(entry) { entry$step <- "s9"; entry }), "history-stale-step-path"),
    list(c(manifest$stale, manifest$stale), "history-stale-order"),
    list(edit(function(entry) { entry$inputs <- list(); entry }), "history-stale-inputs"),
    list(edit(function(entry) { entry$inputs <- c(entry$inputs, list(utils::modifyList(entry$inputs[[1L]], list(input = "cells")))); entry }),
         "history-stale-inputs-order"),
    list(edit(function(entry) input(entry, input = "camera")), "history-stale-input-read"),
    list(edit(function(entry) input(entry, during = TRUE)), "history-stale-cause-order"),
    list(edit(function(entry) input(entry, cause = "s4")), "history-stale-cause-path"),
    list(edit(function(entry) { entry$cause <- "s5"; entry }), "history-stale-cause")
  )
  for (case in cases) expect_identical(check(case[[1L]]), case[[2L]])
})
