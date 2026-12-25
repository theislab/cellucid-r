# Session format 5 in R: the golden history read exactly, and every apply
# rule -- cellucid-python's tests/test_sessions.py, case for case.
#
# The shared golden fixture (fixtures/history_golden, written by the web
# repository's scripts/generate-history-golden.mjs with the history model's
# own constructors; its home is the web repository's tests/fixtures/, and
# cellucid-python and cellucid-r each hold a copy the tests compare with it
# byte for byte) holds every kind of record the model has: histories (a replay,
# one removed, one paused), branches (a nested fork, a locked and an archived
# one), turns (a notebook's, an agent's with its summary), a group, a squashed
# step of what changed while recording was paused, notes, a bookmark, a deleted
# step and its journal entry, a flagged step, a stale result, each step's
# parameters version. history_golden.expected.json says what reading it must give, and
# the apply plans of a sequence of applies on one object: the tests compare
# field by field. Synthesized files (helper-session-files.R) test every other
# rule: what the share left out, damaged and newer files, and each apply rule
# on its own. The golden fixture and the small synthesized sessions are
# helper-golden-session.R's and helper-session-files.R's; the golden's
# applies are test-session-golden-apply.R's, and the computed results a
# session carries test-session-computed.R's.

# =============================================================================
# The golden fixture, read
# =============================================================================

test_that("the golden files are the web app's, byte for byte", {
  golden_files <- c(
    "history_golden.cellucid-session" = "history-golden.cellucid-session",
    "history_golden.expected.json" = "history-golden.expected.json",
    "history_golden_state.cellucid-session" = "history-golden-state.cellucid-session",
    "history_golden_names.cellucid-session" = "history-golden-names.cellucid-session",
    "history_golden_names.expected.json" = "history-golden-names.expected.json"
  )
  for (name in names(golden_files)) {
    expect_shared_file(file.path("tests", "testthat", "fixtures", "history_golden", name), file.path("tests", "fixtures", golden_files[[name]]))
  }
  # The session the help pages' examples read is the golden one.
  expect_shared_file("inst/extdata/history_golden.cellucid-session", "tests/fixtures/history-golden.cellucid-session")
})

test_that("the expected reading and the help pages' example name the golden session", {
  expect_identical(golden_expected()$sha256, golden_sha256())
  expect_identical(cellucid_file_sha256(system.file("extdata", "history_golden.cellucid-session", package = "cellucid")), golden_sha256())
})

test_that("a person's own gene-set file reads as written", {
  # The web app's golden of categoricals carries one; a file that carries none has none, and says nothing of it.
  session <- cellucid_read_session(golden_path("history_golden_categoricals.cellucid-session"))
  expected <- jsonlite::read_json(golden_path("history_golden_categoricals.expected.json"), simplifyVector = FALSE)$session$library
  held <- lapply(names(session$library), function(digest) {
    file <- session$library[[digest]]
    text <- rawToChar(file$content)
    Encoding(text) <- "UTF-8"
    list(sha256 = digest, kind = file$kind, name = file$name, text = text)
  })
  expect_identical(held, expected)
  expect_length(golden()$library, 0L)
  expect_identical(golden()$scope$library, "include")
})

test_that("the web app's current state only reads as one state", {
  # Save... > Current state: one history of the opening and one squashed step, nobody named, no time, no note.
  state <- cellucid_read_session(golden_path("history_golden_state.cellucid-session"))
  expect_identical(list(state$scope$content, state$scope$times, state$scope$notes, state$scope$chats), list("state", "none", FALSE, FALSE))
  expect_identical(state$created_at, "1970-01-01T00:00:00.000Z")
  expect_length(state$histories, 1L)
  history <- cellucid_history(state)
  expect_null(history$created_at)
  expect_length(history$steps, 2L)
  root <- history$steps[[1L]]
  shared <- history$steps[[2L]]
  expect_identical(list(root$kind, root$by$origin, shared$kind, shared$squashed$cause, shared$by$origin),
                   list("root", "startup", "squashed", "share", "user"))
  expect_identical(history$head_id, shared$id)
  # What the golden shows, value for value; a user field's creation time is left out as every time is.
  session <- golden()
  was_history <- cellucid_history(session)
  shown <- cellucid:::.history_hashes(history, shared$id)
  was <- cellucid:::.history_hashes(was_history, was_history$head_id)
  expect_setequal(names(shown), names(was))
  for (domain in setdiff(names(shown), c("field-overlays", "analysis"))) expect_identical(shown[[domain]], was[[domain]], info = domain)
  fields <- cellucid_step_state(history, shared$id)[["field-overlays"]]$userFields
  expect_true(all(vapply(fields, function(field) is.null(field$createdAt), TRUE)))
  # An analysis result's time is in its encoded payload: the two are the same result once decoded, its time left out.
  docked <- function(value) {
    result <- value$docked$modes$genesPanel$result
    value$docked$modes$genesPanel$result <- NULL
    result$payload <- cellucid:::.read_result_envelope(result, "markers")
    list(value = value, result = result)
  }
  now <- docked(cellucid_step_state(history, shared$id)$analysis)
  before <- docked(cellucid_step_state(was_history, was_history$head_id)$analysis)
  expect_true(is.finite(before$result$payload$stats$computedAt))
  before$result$payload$stats["computedAt"] <- list(NULL)
  expect_identical(now, before)
})

test_that("the header reads as written", {
  expected <- golden_expected()$session
  session <- golden()
  expect_identical(session$created_at, expected$created_at)
  expect_identical(c(session$app$version, session$app$catalog), c(expected$app$version, expected$app$catalog))
  expect_identical(vapply(session$actions, function(stamp) stamp$type, ""), unlist(expected$actions))
  expect_true(all(grepl("^[0-9a-f]{64}$", vapply(session$actions, function(stamp) stamp$params, ""))))
  for (key in c("content", "results", "notes", "chats", "journal", "times", "source")) {
    expect_identical(session$scope[[key]], expected$scope[[key]], info = key)
  }
  expect_identical(unlist(session$scope$histories), unlist(expected$scope$histories))
  expect_identical(as_json_value(lapply(session$requires, as.list)), expected$requires)
  # Page chrome outside the history (the pressed selection tool): read, never applied.
  expect_identical(session$chrome, expected$chrome)
  expect_identical(session$active_history, expected$active_history)
  expect_identical(session$sha256, golden_sha256())
  expect_identical(session$dataset_fingerprint$cellOrder$digest, golden_expected()$dataset$cell_order_digest)
  expect_identical(session$source, list(kind = "sample", dataset = golden_expected()$dataset$id))
  expect_null(session$cells)
  expect_null(session$genes)
  expect_output(print(session), "Cellucid session")
})

test_that("a session of a dataset shown with no embedding digests its obs names", {
  # Nothing drawn: the mapping enables no embedding, and the cell-order digest
  # is over the cells' obs names (embedding and dimension both null).
  nothing <- list(enabled = list(), defaults = list(`1d` = NULL, `2d` = NULL, `3d` = NULL))
  fingerprint <- session_fingerprint(6L, 2L, data_mapping = session_mapping(embeddings = nothing))
  fingerprint$cellOrder <- list(embedding = NULL, dimension = NULL, digest = "ea48ecd4fb41d8e9")
  read_back <- function(fingerprint) {
    cellucid_read_session(session_file(tempfile(fileext = ".cellucid-session"), fingerprint,
                                       list(list(id = "t1", name = "History 1", root = session_state(), steps = list()))))
  }
  session <- read_back(fingerprint)
  expect_identical(session$dataset_fingerprint$cellOrder, list(embedding = NULL, dimension = NULL, digest = "ea48ecd4fb41d8e9"))
  expect_length(session$dataset_fingerprint$dataMapping$embeddings$enabled, 0L)
  for (half in list(list(embedding = NULL, dimension = 2L), list(embedding = list(key = "X_umap", columns = list(0L, 1L)), dimension = NULL))) {
    fingerprint$cellOrder <- c(half, list(digest = "ea48ecd4fb41d8e9"))
    expect_session_refusal(read_back(fingerprint), "session-embedding-pair")
  }
})

test_that("a session of proteins applies to an object of two modalities and no reduction; one of a single modality is refused by name", {
  skip_without_sce()
  skip_without_seurat()
  cells <- paste0("cell_", 0:5)
  # A mapping that names a modality has the object looked through for a table of proteins kept as a reduction.
  nothing <- list(enabled = list(), defaults = list(`1d` = NULL, `2d` = NULL, `3d` = NULL))
  fingerprint <- session_fingerprint(6L, 3L, dataset_id = "exact", data_mapping = session_mapping(modality = "ADT", embeddings = nothing))
  fingerprint$cellOrder <- list(embedding = NULL, dimension = NULL, digest = cellucid:::.apply_cell_order_name_digest(cells))
  gate <- session_highlights(session_page("page_1", "QC", session_group("highlight_1", "Gate", c(0, 1))))
  path <- tempfile(fileext = ".cellucid-session")
  session_file(path, fingerprint, list(list(id = "t1", name = "History 1", root = session_state(), steps = list(list(set = list(highlights = gate))))))
  counts <- function(features) Matrix::Matrix(1, length(features), 6L, dimnames = list(features, cells), sparse = TRUE)
  proteins <- counts(c("P1", "P2", "P3"))
  one <- list(SingleCellExperiment::SingleCellExperiment(assays = list(counts = counts(c("G1", "G2")))),
              suppressWarnings(SeuratObject::CreateSeuratObject(counts = counts(c("G1", "G2")))))
  two <- one
  SingleCellExperiment::altExp(two[[1L]], "ADT") <- SummarizedExperiment::SummarizedExperiment(list(counts = proteins))
  suppressWarnings(two[[2L]][["ADT"]] <- SeuratObject::CreateAssayObject(counts = proteins))
  for (at in seq_along(two)) {
    out <- cellucid_apply_session(two[[at]], path, dry_run = FALSE)
    expect_true(attr(out, "cellucid_apply_report")$applied, info = class(out))
    expect_identical(as.logical(out$cellucid_highlight__QC__Gate), rep(c(TRUE, FALSE), c(2L, 4L)), info = class(out))
    expect_mapping_refusal(cellucid_apply_session(one[[at]], path), "mapping-modality-unexpected")
  }
})

test_that("every history reads as expected", {
  session <- golden()
  for (expected in golden_expected()$histories) {
    history <- cellucid_history(session, expected$id)
    expect_s3_class(history, "cellucid_history")
    expect_identical(list(history$id, history$name, !is.null(history$removed), history$start$kind),
                     list(expected$id, expected$name, expected$removed, expected$start))
    expect_identical(c(history$head_id, history$active_branch, history$main_branch),
                     c(expected$head, expected$active_branch, expected$main_branch))
    paused <- history$paused
    expect_identical(as_json_value(if (is.null(paused)) NULL else list(at = paused$at, origins = lapply(paused$by, function(by) by$origin),
                                                                           draft = paused$draft)),
                     expected$paused, info = expected$name)
    groups <- cellucid_groups(history)
    expect_identical(
      as_json_value(lapply(seq_len(nrow(groups)), function(at) list(
        id = groups$id[[at]], name = groups$name[[at]], branch = groups$branch[[at]], first = groups$first[[at]],
        last = groups$last[[at]], steps = as.list(cellucid_group(history, groups$id[[at]])$steps), n_notes = groups$n_notes[[at]]
      ))),
      expected$groups, info = expected$name
    )
    squashed <- Filter(function(step) identical(step$kind, "squashed"), history$steps)
    expect_identical(
      as_json_value(lapply(squashed, function(step) list(
        step = step$id, cause = step$squashed$cause, count = step$squashed$count,
        origins = lapply(step$squashed$by, function(by) by$origin), touches = step$touches,
        carried = list(notes = step$squashed$carried$notes, bookmarks = step$squashed$carried$bookmarks)
      ))),
      expected$squashed, info = expected$name
    )
    branches <- cellucid_branches(history)
    steps <- cellucid_steps(history)
    got <- lapply(seq_len(nrow(branches)), function(at) list(
      id = branches$id[[at]], name = branches$name[[at]], base = if (is.na(branches$base[[at]])) NULL else branches$base[[at]],
      tip = branches$tip[[at]], main = branches$main[[at]], locked = branches$locked[[at]], archived = branches$archived[[at]],
      n_notes = branches$n_notes[[at]], path = as.list(cellucid_steps(history, branches$id[[at]])$id),
      own = as.list(steps$id[steps$branch == branches$id[[at]]])
    ))
    expect_identical(as_json_value(got), expected$branches, info = expected$name)
    expect_identical(names(steps), unlist(expected$steps$columns))
    rows <- lapply(seq_len(nrow(steps)), function(at) {
      row <- as.list(steps[at, , drop = FALSE])
      row$at <- if (is.na(row$at)) NA else round(as.numeric(row$at) * 1000)
      lapply(row, function(value) if (length(value) == 1L && is.na(value)) NULL else value)
    })
    expect_identical(as_json_value(lapply(rows, unname)), expected$steps$rows, info = expected$name)
    expect_s3_class(steps$at, "POSIXct")
    turns <- cellucid_turns(history)
    expect_identical(
      as_json_value(lapply(seq_len(nrow(turns)), function(at) list(
        id = turns$id[[at]], label = turns$label[[at]], origin = turns$origin[[at]], branch = turns$branch[[at]],
        steps = as.list(steps$id[!is.na(steps$turn) & steps$turn == turns$id[[at]]]),
        summary = if (is.na(turns$summary[[at]])) NULL else turns$summary[[at]]
      ))),
      expected$turns
    )
    notes <- cellucid_notes(history)
    expect_identical(names(notes), cellucid:::.history_note_columns)
    expect_identical(
      as_json_value(lapply(seq_len(nrow(notes)), function(at) list(
        id = notes$id[[at]], on = stats::setNames(list(notes$target[[at]]), notes$on[[at]]), text = notes$text[[at]],
        origin = notes$origin[[at]]
      ))),
      expected$notes
    )
    journal <- cellucid_journal(history)
    expect_identical(
      as_json_value(lapply(seq_len(nrow(journal)), function(at) list(id = journal$id[[at]], op = journal$op[[at]],
                                                                    label = journal$label[[at]], purged = journal$purged[[at]]))),
      expected$journal
    )
    stale <- lapply(cellucid_stale(history), function(entry) {
      list(step = entry$step, cause = entry$cause, inputs = as.list(entry$inputs), reasons = as.list(entry$reasons))
    })
    expect_identical(as_json_value(stale), expected$stale)
    expect_identical(as_json_value(lapply(cellucid_conversations(session, history), function(entry) entry$conversation)),
                     expected$conversations)
    # The figures' pictures the file carries, as the web app wrote them.
    pictures <- do.call(c, lapply(cellucid_conversations(session, history), function(entry) {
      lapply(names(entry$figures), function(figure) {
        picture <- entry$figures[[figure]]
        list(conversation = entry$conversation, figure = figure, mime_type = picture$mime_type, bytes = length(picture$bytes),
             bytes_sha256 = cellucid:::.native_sha256(picture$bytes))
      })
    }))
    expect_identical(as_json_value(if (is.null(pictures)) list() else pictures), expected$figures)
  }
  expect_identical(cellucid_histories(session)$name, c("Annotation", "Annotation (replay)", "Annotation"))
  expect_output(print(cellucid_history(session)), "Annotation")
})

test_that("a step is out of date as the web app read it when it wrote the file", {
  # The removed history: a column "gate" pushed, its "out" cells hidden, the T cells shown highlighted (s4), a
  # category of cell_type renamed (s5), the gate's values pushed again (s6). Compared by what decides the
  # highlight's cells, the rename changes nothing; the gate's new values do, from s6.
  session <- golden()
  history <- cellucid_history(session, golden_expected()$histories[[3L]]$id)
  expect_identical(history$head_id, "s6")
  reasons <- "Fields and labels changed at step 6 (\"Added column gate\")."
  expect_identical(cellucid_stale(history), list(list(step = "s4", cause = "s6", inputs = "field-overlays", reasons = reasons)))
  steps <- cellucid_steps(history)
  expect_identical(steps$stale, steps$id == "s4")
  expect_identical(cellucid_step(history, "s5")$type, "category.rename")
  # The session holds it as the web app wrote it: each input with its own cause.
  held <- session$stale
  expect_identical(length(held), 1L)
  expect_identical(list(held[[1L]]$history, held[[1L]]$step, held[[1L]]$cause), list(history$id, "s4", "s6"))
  expect_identical(lapply(held[[1L]]$inputs, function(item) list(item$input, item$cause, item$during)), list(list("field-overlays", "s6", FALSE)))
  # The active history's Marker genes run, grouped by cell_type whose merge made a column of its own: up to date.
  expect_false(cellucid_steps(cellucid_history(session))$stale[cellucid_steps(cellucid_history(session))$id == "s4"])
})

test_that("the state at a step is the one written", {
  session <- golden()
  expected <- golden_expected()
  for (state in expected$states) {
    history <- cellucid_history(session, state$history)
    expect_identical(as.list(cellucid:::.history_hashes(history, state$step)), state$values)
    expect_setequal(names(cellucid_step_state(history, state$step)), names(state$values))
  }
  head <- cellucid_step_state(cellucid_history(session), "s13")
  fields <- head[["field-overlays"]]$userFields
  score <- Filter(function(field) identical(field$key, "score"), fields)[[1L]]
  expect_identical(as.numeric(score$values$cells), as.numeric(unlist(expected$values$score$cells)))
  expect_identical(attr(score$values$values, "cellucid_array"), "Float32Array")
  written <- vapply(expected$values$score$values, function(value) if (is.null(value)) NaN else value, 0)
  expect_equal(as.numeric(score$values$values), written, tolerance = 1e-6)
  merged <- Filter(function(field) identical(field$key, "cell_type (merged)"), fields)[[1L]]
  expect_identical(merged$categories, expected$values$merged$categories)
  expect_identical(as.numeric(merged$codes$values), as.numeric(unlist(expected$values$merged$codes)))
  expect_identical(as.numeric(head$highlights$pages[[1L]]$groups[[1L]]$cells), as.numeric(unlist(expected$values$doublets)))
  # Numbers JSON cannot hold come back as they were written.
  expect_identical(1 / head$camera$views[[1L]]$orbit$theta, -Inf)
  expect_true(is.nan(head$settings$controls$gamma$value))
})

test_that("diffs say what differs, domain by domain", {
  session <- golden()
  for (entry in golden_expected()$diffs) {
    a <- cellucid_history(session, entry$a$history)
    b <- cellucid_history(session, entry$b$history)
    diff <- cellucid_step_diff(a, entry$a$step, entry$b$step, other = b)
    expect_identical(names(diff), c("domain", "name", "line"))
    expect_identical(as_json_value(lapply(seq_len(nrow(diff)), function(at) as.list(diff[at, ]))), entry$rows)
    expect_identical(is.null(attr(diff, "common")), !identical(entry$a$history, entry$b$history))
  }
  history <- cellucid_history(session)
  expect_identical(attr(cellucid_step_diff(history, "s5", "s13"), "common"), "s5")
  expect_identical(attr(cellucid_step_diff(history, "s13", "s9"), "common"), "s2")
})

test_that("the methods paragraph and pseudocode are the web app's words", {
  session <- golden()
  expected <- golden_expected()
  for (entry in expected$methods) expect_identical(cellucid_methods(cellucid_history(session, entry$history), entry$branch), entry$text)
  for (entry in expected$pseudocode) expect_identical(cellucid_pseudocode(cellucid_history(session, entry$history), entry$branch), entry$text)
  # With no branch named, what the history shows: here Main at its tip.
  history <- cellucid_history(session)
  main <- expected$methods[[1L]]$text
  expect_identical(cellucid_methods(history), main)
  # After an undo, no undone step; a branch named, to its tip; on another branch, that branch.
  undone <- expected$undone
  shown <- cellucid_history(session, undone$history)
  shown$active_branch <- undone$branch
  shown$head_id <- undone$head
  expect_identical(cellucid_methods(shown), undone$methods)
  expect_identical(cellucid_pseudocode(shown), undone$pseudocode)
  expect_identical(cellucid_methods(shown, undone$branch), main)
  scratch <- history
  scratch$active_branch <- "b3"
  scratch$head_id <- cellucid_branch(history, "b3")$tip
  expect_identical(cellucid_pseudocode(scratch), cellucid_pseudocode(history, "b3"))
  expect_identical(cellucid_methods(scratch), cellucid_methods(history, "b3"))
  # A step whose result was computed while another was taken is told where it read its inputs.
  told <- expected$meanwhile
  meanwhile <- cellucid_history(session, told$history)
  steps <- as.list(attr(meanwhile, "cellucid_steps_by_id", exact = TRUE), all.names = TRUE)
  steps[[told$step]]$read_at <- told$read_at
  attr(meanwhile, "cellucid_steps_by_id") <- list2env(steps, parent = emptyenv())
  expect_identical(cellucid_methods(meanwhile, "b0"), told$methods)
  expect_identical(cellucid_pseudocode(meanwhile, "b0"), told$pseudocode)
  expect_false(identical(cellucid_pseudocode(meanwhile, "b0"), cellucid_pseudocode(history, "b0")))
})

test_that("records are found by name or id and refused naming the others", {
  session <- golden()
  ids <- vapply(golden_expected()$histories, function(history) history$id, "")
  # The removed history shares the active one's name: names are among the histories not removed.
  expect_identical(cellucid_history(session, "Annotation")$id, ids[[1L]])
  expect_identical(cellucid_history(session, " annotation ")$id, ids[[1L]])
  expect_false(is.null(cellucid_history(session, ids[[3L]])$removed))
  refused <- expect_session_refusal(cellucid_history(session, "Nothing"), "no-such-history")
  expect_identical(conditionMessage(refused), 'There is no history "Nothing"; the histories are "Annotation" and "Annotation (replay)".')
  history <- cellucid_history(session)
  expect_identical(cellucid_branch(history, "without SCORE")$id, "b1")
  expect_identical(cellucid_branch(history, "b2")$name, "Clusters")
  expect_identical(cellucid_branch(history)$id, history$active_branch)
  # Every branch named, in the history's order, as the expected reading lists them.
  names <- paste0('"', vapply(golden_expected()$histories[[1L]]$branches, function(branch) branch$name, ""), '"')
  expect_identical(utils::head(names, 2L), c('"Main"', '"Without score"'))
  refused <- expect_session_refusal(cellucid_branch(history, "Gone"), "no-such-branch")
  expect_identical(conditionMessage(refused),
                   paste0('There is no branch "Gone"; the branches are ', paste(utils::head(names, -1L), collapse = ", "), " and ",
                          utils::tail(names, 1L), "."))
  refused <- expect_session_refusal(cellucid_step(history, "s11"), "no-such-step")
  # The reader names its own call, not the agents' history_get.
  expect_identical(conditionMessage(refused),
                   'There is no step "s11" in the history "Annotation"; cellucid_steps(history) lists its steps.')
  # What is no session, and no history of one, breaks one rule.
  expect_argument_refusal(cellucid_histories(history), "argument-session")
  expect_argument_refusal(cellucid_steps(golden()), "argument-session")
})

test_that("steps carry every field of the model", {
  session <- golden()
  history <- cellucid_history(session)
  agent <- cellucid_step(history, "s5")
  expect_identical(agent$by[c("origin", "agent", "model", "turn")],
                   list(origin = "agent", agent = "Claude", model = "claude-sonnet-4-6", turn = "claude-1"))
  expect_identical(agent$bookmark, "Markers saved")
  expect_identical(vapply(agent$notes, function(note) note$text, ""), "Top hits match the paper.")
  expect_identical(list(agent$kind, agent$v, agent$group, agent$squashed), list("action", 1L, NULL, NULL))
  expect_false(any(c("picture", "picture_png") %in% names(agent)))
  expect_false(exists("cellucid_step_picture", envir = asNamespace("cellucid")))
  expect_identical(list(cellucid_step(history, "s0")$kind, cellucid_step(history, "s0")$v), list("root", NULL))
  # The notebook's whole turn, grouped.
  qc <- cellucid_group(history, "qc")
  expect_identical(list(qc$id, qc$name, qc$steps), list("g0", "QC", c("s2", "s3")))
  expect_identical(cellucid_group(history, "g0")$name, "QC")
  expect_identical(vapply(qc$notes, function(note) note$text, ""), "Doublets marked and the score pushed from the notebook.")
  expect_identical(cellucid_step(history, "s2")$group, "g0")
  refused <- expect_session_refusal(cellucid_group(history, "Clustering"), "no-such-step-group")
  expect_identical(conditionMessage(refused), 'There is no group "Clustering"; the groups are "QC" and "Run an analysis".')
  # What changed while recording was paused: one squashed step with no action of its own.
  paused <- cellucid_step(history, "s14")
  expect_identical(list(paused$kind, paused$type, paused$params, paused$v, paused$code), list("squashed", NULL, NULL, NULL, NULL))
  expect_identical(list(paused$squashed$cause, paused$squashed$count, vapply(paused$squashed$by, function(by) by$origin, "")),
                   list("paused", NULL, c("user", "host")))
  expect_identical(paused$label, "While paused: Colors, Settings")
  expect_identical(cellucid_step_state(history, "s14")$settings$controls$`point-size`$value, 5L)
  paused_history <- cellucid_history(session, "Annotation (replay)")$paused
  expect_identical(list(vapply(paused_history$by, function(by) by$origin, ""), paused_history$draft), list("user", NULL))
  expect_false(is.na(cellucid_histories(session)$paused_at[[2L]]))
  expect_false(cellucid_histories(session)$recording[[2L]])
  # A squash in mid-branch keeps the last replaced step's id; what the replaced steps carried is kept.
  tidied <- cellucid_step(history, "s16")
  expect_identical(list(tidied$kind, tidied$squashed$cause, tidied$squashed$count), list("squashed", "steps", 2L))
  expect_identical(unlist(tidied$squashed$carried$bookmarks), "Before tidying")
  expect_length(tidied$squashed$carried$notes, 1L)
  expect_identical(cellucid_step(history, "s17")$parent, "s16")
  expect_identical(cellucid_branch(history, "Tidy fork")$base, "s16")
  expect_session_refusal(cellucid_step(history, "s15"), "no-such-step")
  expect_setequal(names(cellucid_step(history, "s4")$reads), c("cells", "mapping", "expression", "field-overlays", "views", "filters", "visibility", "highlights", "computed", "analysis"))
  camera <- cellucid_step(history, "s10")
  expect_identical(list(camera$merged, camera$until - camera$at, camera$ms, camera$coalesce_key), list(3L, 2000, NULL, "camera:View 1"))
  flagged <- cellucid_step(history, "s12")
  expect_identical(flagged$status, "unapplicable")
  expect_identical(flagged$before, flagged$after)
  expect_identical(flagged$reason, 'There is no highlight "Gate" on page "QC"; its highlights are "Doublets".')
  replay <- cellucid_history(session, "Annotation (replay)")
  expect_identical(cellucid_step(replay, "s1")$replay_of[c("history", "step")], list(history = history$id, step = "s1"))
  expect_identical(replay$start$from$branch$name, "Main")
  expect_identical(vapply(replay$start$report, function(entry) entry$outcome, ""), c("applied", "applied", "unmatched"))
  expect_identical(replay$start$mapping$genes[[1L]]$from, "Cd3e")
  expect_identical(cellucid_journal(history)$op,
                   c("note.add", "bookmark.set", "group.create", "branch.lock", "branch.archive", "step.delete", "squash"))
  grouped <- history$journal[[3L]]$after
  # A group edit records which steps the group held (memberships), never the steps.
  expect_identical(vapply(grouped$groups, function(group) group$name, ""), "QC")
  expect_length(grouped$steps, 0L)
  expect_identical(grouped$memberships, list(list(group = "g0", from = "s2", to = "s3")))
  expect_identical(vapply(history$journal[[6L]]$before$steps, function(step) step$id, ""), c("s6", "s11", "s12"))
})

# =============================================================================
# Apply rules, one by one (synthesized files)
# =============================================================================

test_that("labels rename columns and categories in place", {
  skip_without_sce()
  overlays <- session_overlays(
    renamed_fields = list(list(source = "obs", key = "leiden", name = "cluster"), list(source = "obs", key = "absent", name = "x"),
                          list(source = "var", key = "G1", name = "Gene one")),
    renamed_categories = list(
      list(source = "obs", field = "cell_type", category = "B", name = "B cell"),
      list(source = "obs", field = "cell_type", category = "NK", name = "T"),
      list(source = "obs", field = "label", category = "x1", name = "y"),
      list(source = "obs", field = "count", category = 1L, name = "one"),
      list(source = "obs", field = "leiden", category = 1L, name = "One")
    ),
    deleted_fields = list(list(source = "obs", key = "label", purged = FALSE))
  )
  overlays$categoryOrders <- list(list(source = "obs", field = "cell_type", categories = list("NK", "T", "B")),
                                  list(source = "obs", field = "count", categories = list(1L, 2L)))
  plan <- small_apply(small_session(list(set = list(`field-overlays` = overlays))))
  rows <- plan$rows
  expect_identical(
    lapply(seq_len(nrow(rows)), function(at) c(rows$kind[[at]], rows$name[[at]], rows$column[[at]], paste(rows$from[[at]], collapse = ","),
                                                rows$status[[at]], rows$note[[at]])),
    list(
      c("column-renamed", "cluster", NA, "leiden", "write", cellucid:::.renamed_column_note()),
      c("column-renamed", "x", NA, "absent", "not-applied", 'The object has no obs column "absent".'),
      c("column-renamed", "Gene one", NA, "G1", "not-applied", "A gene's display name is recorded, never applied to the object."),
      c("categories-renamed", "B cell", "cell_type", "B", "write", NA),
      c("categories-merged", "T", "cell_type", "NK", "write", NA),
      c("categories-renamed", "y", "label", "x1", "write", NA),
      c("categories-renamed", "one", "count", "1", "not-applied", 'The obs column "count" holds numbers, not categories.'),
      # leiden holds "1" (text): the session's number 1 names it, a category being named by its label's text.
      c("categories-renamed", "One", "cluster", "1", "write", NA),
      c("categories-ordered", "cell_type", NA, "NK,T,B", "not-applied", cellucid:::.apply_order_note),
      c("categories-ordered", "count", NA, "1,2", "not-applied", cellucid:::.apply_order_note),
      c("field-deleted", "label", NA, "", "not-applied", "A deletion is recorded, never applied to the object: the column stays.")
    )
  )
  expect_identical(rows$cells[startsWith(rows$kind, "categories-") & rows$status == "write"], c(2L, 1L, 3L, 2L))
  out <- cellucid_apply_plan(plan)
  expect_identical(names(SummarizedExperiment::colData(out)), c("cell_type", "cluster", "label", "count"))
  expect_identical(as.character(out$cluster), c("0", "One", "2", "0", "One", "2"))
  expect_identical(levels(out$cell_type), c("B cell", "T"))
  expect_identical(as.character(out$cell_type), c("B cell", "T", "T", "T", "B cell", "T"))
  expect_identical(out$label, c("x0", "y", "x0", "y", "x0", "y"))
})

test_that("a column is found under the name it has, and a new name has no space around it", {
  skip_without_sce()
  data <- tiny_sce()
  names(SummarizedExperiment::colData(data))[[1L]] <- "Cell type "
  overlays <- session_overlays(
    renamed_fields = list(list(source = "obs", key = "Cell type ", name = "Cell type")),
    renamed_categories = list(list(source = "obs", field = "Cell type ", category = "B", name = "B cell")),
    deleted_fields = list(list(source = "obs", key = " absent", purged = FALSE))
  )
  plan <- small_apply(small_session(list(set = list(`field-overlays` = overlays))), data = data)
  expect_identical(plan$rows$name, c("Cell type", "B cell", " absent"))
  expect_identical(plan$rows$status, c("write", "write", "not-applied"))
  out <- cellucid_apply_plan(plan)
  expect_identical(names(SummarizedExperiment::colData(out)), c("Cell type", "leiden", "label", "count"))
  expect_identical(levels(out[["Cell type"]]), c("B cell", "T", "NK"))
  given <- session_overlays(renamed_fields = list(list(source = "obs", key = "leiden", name = "cluster ")))
  expect_round_trip_refusal(small_apply(small_session(list(set = list(`field-overlays` = given)))), "apply-field-name-space")
})

test_that("a logical column's categories are false and true, as the viewer reads it", {
  skip_without_sce()
  overlays <- session_overlays(renamed_categories = list(
    list(source = "obs", field = "flag", category = TRUE, name = "kept")
  ))
  data <- tiny_sce()
  data$flag <- c(TRUE, FALSE, TRUE, FALSE, FALSE, TRUE)
  plan <- small_apply(small_session(list(set = list(`field-overlays` = overlays))), data = data)
  expect_identical(plan$rows$status, "write")
  expect_identical(plan$rows$from[[1]], "true")
  expect_identical(plan$rows$cells, 3L)
  out <- cellucid_apply_plan(plan)
  expect_identical(out$flag, c("kept", "false", "kept", "false", "false", "kept"))
})

test_that("swapped column names rename at once", {
  skip_without_sce()
  overlays <- session_overlays(renamed_fields = list(
    list(source = "obs", key = "leiden", name = "label"), list(source = "obs", key = "label", name = "leiden"),
    list(source = "obs", key = "count", name = "cell_type")
  ))
  out <- small_apply(small_session(list(set = list(`field-overlays` = overlays))), dry_run = FALSE)
  expect_identical(attr(out, "cellucid_apply_report")$plan$rows$status, c("write", "write", "not-applied"))
  expect_identical(out$label, tiny_sce()$leiden)
})

test_that("a copied gene is read from a matrix given in the object's place, whose rows are the cells", {
  skip_without_sce()
  data <- tiny_sce()
  # Three times as many cells as genes: a column made of a cell's values would fill the cells without a word.
  given <- matrix(as.numeric(1:12), 6L, 2L, dimnames = list(colnames(data), rownames(data)))
  fields <- session_overlays(user_fields = list(session_user_copy("user_var_value_1", "copied", "var", "G2")))
  path <- small_session(list(set = list(`field-overlays` = fields)))
  copied <- function(...) small_apply(path, data = data, ..., dry_run = FALSE)$copied
  genes <- data.frame(row.names = rownames(data))
  expect_equal(copied(gene_expression = given, var = genes), 7:12)
  expect_equal(copied(gene_expression = given), 7:12)
  expect_equal(copied(gene_expression = unname(given), var = genes), 7:12)
  # A matrix of other cells is refused as the viewer refuses it.
  expect_argument_refusal(copied(gene_expression = given[1:3, ], var = genes), "argument-cells-count")
})

test_that("a copied gene is read from the matrix the session was saved reading", {
  skip_without_sce()
  # `counts` beside the values the viewer opens on.
  data <- tiny_sce()
  values <- as.matrix(SummarizedExperiment::assay(data, 1L))
  genes <- rownames(values)
  SummarizedExperiment::assays(data) <- list(logcounts = values, counts = values * 2 + 1)
  copied <- function(expression) {
    mapping <- session_mapping(expression = expression)
    fingerprint <- small_fingerprint()
    fingerprint$dataMapping <- mapping
    fields <- session_overlays(user_fields = list(session_user_copy("user_var_value_1", "copied", "var", genes[[2L]])))
    path <- tempfile(fileext = ".cellucid-session")
    session_file(path, fingerprint, list(list(id = "t1", name = "History 1", root = session_state(mapping = mapping),
                                              steps = list(list(set = list(`field-overlays` = fields))))))
    small_apply(path, data = data, dry_run = FALSE)$copied
  }
  expect_equal(copied("X"), unname(values[2L, ]))
  expect_equal(copied("layer:counts"), unname(values[2L, ] * 2 + 1))
  expect_round_trip_refusal(copied("layer:other"), "apply-mapping-missing")
})

test_that("user fields apply by kind", {
  skip_without_sce()
  # A copy's sourceIndex is its place in the viewer's list of the cells' fields, the continuous columns first: count,
  # the one, is 0 there and the fourth column of the cell metadata; the copy names its source by key.
  copied <- session_user_copy("user_obs_value_2", "copy of count", "obs", "count")
  copied$sourceField$sourceIndex <- 0L
  fields <- session_overlays(user_fields = list(
    session_user_category("user_cat_1", "annotation", c("a", "b"), c(0, 1, 255, 0, 1, 0)),
    session_user_values("user_obs_value_1", "pushed", c(0.5, NaN, 2), cells_of = c(0, 2, 4)),
    copied,
    session_user_category("user_cat_2", "deleted one", "c", rep(0, 6), deleted = TRUE)
  ))
  # Columns a person's table made say what it said of each category; they are written as any other.
  said <- list(list(list("0", "a"), list("1", "b")), list(list("0", 0.5), list("1", 2)))
  for (at in seq_along(said)) {
    fields$userFields[[at]]$operation <- list(type = "table-column", sources = list(list(source = "obs", key = "leiden")), from = "patients.csv, Patient", values = said[[at]])
  }
  plan <- small_apply(small_session(list(set = list(`field-overlays` = fields))))
  expect_identical(plan$rows$name, c("annotation", "pushed", "copy of count", "deleted one"))
  expect_identical(plan$rows$cells, c(5L, 2L, 6L, NA))
  expect_identical(plan$rows$status, c("write", "write", "write", "not-applied"))
  expect_identical(plan$rows$note, c(NA, NA, NA, "Deleted in the session."))
  out <- cellucid_apply_plan(plan)
  expect_identical(as.character(out$annotation), c("a", "b", NA, "a", "b", "a"))
  expect_true(all(is.na(out$pushed[c(2, 3, 4, 6)])))
  expect_identical(out$`copy of count`, as.double(0:5))
  expect_false("deleted one" %in% names(SummarizedExperiment::colData(out)))
})

test_that("a gene named twice and by an empty symbol is applied by the name the viewer gave it", {
  skip_without_sce()
  # Ensembl symbols as 10x data has them: the second "A" has none, and the viewer names it by its row name as the store
  # holds it, made unique.
  cells <- paste0("cell_", 0:5)
  object <- SingleCellExperiment::SingleCellExperiment(
    assays = list(logcounts = matrix(as.double(1:18), 3L, 6L, dimnames = list(c("A", "A", "B"), cells))),
    colData = S4Vectors::DataFrame(cell_type = factor(rep(c("B", "T"), 3L)), row.names = cells),
    rowData = S4Vectors::DataFrame(Symbol = c("P", NA, "Q"))
  )
  SingleCellExperiment::reducedDim(object, "umap") <- small_umap()
  store <- suppressMessages(cellucid_prepare(file.path(tempfile(), "twice.zarr"), "zarr", data = object, dataset_id = "exact",
                                             dataset_name = "Exact", var_gene_id_column = "Symbol"))
  expect_identical(store_array(store, "var/_index"), c("A", "A-1", "B"))
  mapping <- session_mapping(geneNames = "column:Symbol")
  record <- small_fingerprint()
  record$dataMapping <- mapping
  record$varCount <- 3L
  fields <- session_overlays(user_fields = list(session_user_copy("user_var_value_1", "copy of A-1", "var", "A-1")))
  path <- tempfile(fileext = ".cellucid-session")
  session_file(path, record, list(list(id = "t1", name = "History 1", root = session_state(mapping = mapping),
                                       steps = list(list(set = list(`field-overlays` = fields))))))
  out <- small_apply(path, data = object, dry_run = FALSE)
  expect_identical(out$`copy of A-1`, as.double(seq(2L, 17L, by = 3L)))
  # The session names the genes by a column of the object that no longer can.
  SummarizedExperiment::rowData(object)$Symbol <- c(0.5, 1.5, 2.5)
  expect_mapping_refusal(small_apply(path, data = object), "mapping-gene-names-column")
})

test_that("a user category field's palette is read and checked", {
  skip_without_sce()
  # The colors a field made from highlight pages opens with (its pages'), one
  # #rrggbb a category, or null.
  made <- session_user_category("user_cat_1", "annotation", c("a", "b"), c(0, 1, 255, 0, 1, 0))
  made$palette <- list("#dc2626", "#16a34a")
  plan <- small_apply(small_session(list(set = list(`field-overlays` = session_overlays(user_fields = list(made))))))
  expect_identical(plan$rows$status, "write")
  for (palette in list(list("#dc2626"), list("#DC2626", "#16a34a"), list("red", "#16a34a"), "#dc2626")) {
    bad <- made
    bad$palette <- palette
    expect_round_trip_refusal(
      small_apply(small_session(list(set = list(`field-overlays` = session_overlays(user_fields = list(bad)))))), "apply-value-color")
  }
  # The digests the viewer tells an out-of-date result by: one a category, and one of the cells of none.
  for (groups in list(list("0"), list("0", "1", 2), "012")) {
    bad <- made
    bad$groups <- groups
    expect_round_trip_refusal(
      small_apply(small_session(list(set = list(`field-overlays` = session_overlays(user_fields = list(bad)))))), "apply-value-list")
  }
})

test_that("a field of the intersections of 41 pages applies", {
  skip_without_sce()
  # Each intersection combines any number of pages; the session keys
  # its label by its pages' positions ("0+1+...+40"), a record of labels; the
  # column is its codes.
  pages <- lapply(0:40, function(p) list(pageId = paste0("page_", p), label = paste0("P", p)))
  every <- paste(0:40, collapse = "+")
  categories <- c(paste0("P", 0:40), "First two", "Every page")
  for (labels in list(stats::setNames(list("First two", "Every page"), c("0+1", every)))) {
    made <- session_user_category("user_cat_1", "pages", categories, c(42, 41, 0, 1, 2, 40))
    made$sourcePages <- pages
    made$overlapStrategy <- "intersections"
    made$intersectionLabels <- labels
    plan <- small_apply(small_session(list(set = list(`field-overlays` = session_overlays(user_fields = list(made))))))
    expect_identical(plan$rows$status, "write")
    out <- cellucid_apply_plan(plan)
    expect_identical(as.character(out$pages), c("Every page", "First two", "P0", "P1", "P2", "P40"))
  }
})

test_that("a written column's colors are the ones it is shown in", {
  skip_without_sce()
  # A field's palette goes with its column as Scanpy keeps colors,
  # uns['<key>_colors'] (metadata(x) of a SingleCellExperiment), one a
  # category in the column's order -- every category, used or not. A field
  # without a palette opens in Cellucid's own category colors, and is written
  # with them; a column of no categories (a highlight) takes no colors: those
  # under its name describe another column.
  made <- session_user_category("user_cat_1", "annotation", c("a", "b", "unused"), c(0, 1, 255, 0, 1, 0))
  made$palette <- list("#dc2626", "#16a34a", "#2563eb")
  plain <- session_user_category("user_cat_2", "plain", "x", rep(0, 6))
  groups <- session_highlights(session_page("page_1", "QC", session_group("highlight_1", "Gate", c(0, 1))))
  path <- small_session(list(set = list(`field-overlays` = session_overlays(user_fields = list(made, plain)), highlights = groups)))
  data <- tiny_sce()
  S4Vectors::metadata(data)$plain_colors <- c("#000000", "#111111", "#222222")
  S4Vectors::metadata(data)$cellucid_highlight__QC__Gate_colors <- "#000000"
  S4Vectors::metadata(data)$cell_type_colors <- c("#aaaaaa", "#bbbbbb", "#cccccc")
  plan <- small_apply(path, data)
  expect_null(attr(plan, "cellucid_context")$data@metadata$annotation_colors) # a dry run writes nothing
  out <- cellucid_apply_plan(plan)
  meta <- S4Vectors::metadata(out)
  expect_identical(levels(out$annotation), c("a", "b", "unused"))
  expect_identical(meta$annotation_colors, c("#dc2626", "#16a34a", "#2563eb"))
  expect_identical(meta$plain_colors, "#ff9900")
  expect_false("cellucid_highlight__QC__Gate_colors" %in% names(meta))
  expect_identical(meta$cell_type_colors, c("#aaaaaa", "#bbbbbb", "#cccccc")) # a column left as it is keeps its colors
  # Applied again: unchanged, colors as they are.
  S4Vectors::metadata(out)$annotation_colors <- c("#dc2626", "#16a34a", "#000000")
  again <- small_apply(path, out, dry_run = FALSE)
  expect_false(attr(again, "cellucid_apply_report")$applied)
  expect_identical(S4Vectors::metadata(again)$annotation_colors, c("#dc2626", "#16a34a", "#000000"))
  # Replaced (overwrite): the new palette replaces the colors.
  other <- made
  other$codes <- list(cells = NULL, values = typed("Uint8Array", rep(1, 6)))
  other$palette <- list("#111111", "#222222", "#333333")
  path <- small_session(list(set = list(`field-overlays` = session_overlays(user_fields = list(other, plain)), highlights = groups)))
  replaced <- small_apply(path, again, dry_run = FALSE, overwrite = TRUE)
  rows <- attr(replaced, "cellucid_apply_report")$plan$rows
  expect_identical(rows$status[rows$name == "annotation"], "replace")
  expect_identical(S4Vectors::metadata(replaced)$annotation_colors, c("#111111", "#222222", "#333333"))
})

test_that("colors follow a renamed column and merged categories", {
  skip_without_sce()
  overlays <- session_overlays(
    renamed_fields = list(list(source = "obs", key = "leiden", name = "cluster"), list(source = "obs", key = "count", name = "number")),
    renamed_categories = list(
      # B merges into T, in B's place: the category keeps B's color.
      list(source = "obs", field = "cell_type", category = "B", name = "T"),
      list(source = "obs", field = "label", category = "x1", name = "y")
    )
  )
  data <- tiny_sce()
  S4Vectors::metadata(data)$cell_type_colors <- c("#aa0000", "#00aa00", "#0000aa")
  S4Vectors::metadata(data)$leiden_colors <- c("#111111", "#222222", "#333333")
  S4Vectors::metadata(data)$cluster_colors <- "#999999" # stale: no column of that name
  S4Vectors::metadata(data)$count_colors <- matrix(0, 2, 4) # not Scanpy's form: not carried
  S4Vectors::metadata(data)$label_colors <- c("#444444", "#555555")
  out <- small_apply(small_session(list(set = list(`field-overlays` = overlays))), data, dry_run = FALSE)
  meta <- S4Vectors::metadata(out)
  expect_identical(levels(out$cell_type), c("T", "NK"))
  expect_identical(meta$cell_type_colors, c("#aa0000", "#0000aa"))
  expect_identical(meta$cluster_colors, c("#111111", "#222222", "#333333"))
  expect_false(any(c("leiden_colors", "count_colors", "number_colors") %in% names(meta)))
  # A text column relabeled: Scanpy colors it by its sorted labels, which the rename reorders.
  expect_false("label_colors" %in% names(meta))
})

test_that("merged categories drop colors that did not cover them", {
  skip_without_sce()
  overlays <- session_overlays(renamed_categories = list(
    list(source = "obs", field = "cell_type", category = "NK", name = "T"),
    list(source = "obs", field = "leiden", category = "0", name = "zero")
  ))
  data <- tiny_sce()
  S4Vectors::metadata(data)$cell_type_colors <- c("#aa0000", "#00aa00") # fewer than its 3 categories: Scanpy draws its own
  S4Vectors::metadata(data)$leiden_colors <- "#111111" # a rename alone: left as it is
  out <- small_apply(small_session(list(set = list(`field-overlays` = overlays))), data, dry_run = FALSE)
  expect_identical(levels(out$cell_type), c("B", "T"))
  expect_false("cell_type_colors" %in% names(S4Vectors::metadata(out)))
  expect_identical(S4Vectors::metadata(out)$leiden_colors, "#111111")
})

# One field's entry of a view's colors: its categories recolored.
recolor_entry <- function(field_id, ...) {
  pairs <- list(...)
  list(field = list(source = "obs", user = field_id),
       colors = lapply(pairs, function(pair) list(category = pair[[1L]], color = pair[[2L]])))
}

views_value <- function(focus, count) {
  view <- list(embedding = list(key = "X_umap", columns = list(0L, 1L)), followsDefault = TRUE,
               centroids = list(points = FALSE, labels = FALSE))
  list(layout = "grid", focus = focus, liveHidden = FALSE, camerasLinked = TRUE, views = rep(list(view), count))
}

test_that("a field's colors are the ones the view in focus shows", {
  skip_without_sce()
  # The colors a person or an agent gave a field's categories reach
  # <key>_colors: in the view in focus at the step, each category
  # recolored there, the rest in the colors it opens with -- its palette,
  # else Cellucid's own colors by position. Another view's colors stay how
  # the data was shown.
  stage <- session_user_category("user_cat_1", "stage", c("early", "mid", "late"), c(0, 1, 2, 0, 1, 2))
  fate <- session_user_category("user_cat_2", "fate", c("a", "b"), c(0, 1, 0, 1, 0, 1))
  fate$palette <- list("#dc2626", "#16a34a")
  live <- list(recolor_entry("user_cat_1", list("early", "#111111")))
  kept <- list(
    list(field = list(source = "obs", key = "cell_type"), colors = list(list(category = "B", color = "#000000"))),
    recolor_entry("user_cat_1", list("late", "#008080"), list("early", "#808080"), list("absent", "#ffffff")),
    recolor_entry("user_cat_2", list("b", "#ffd700"))
  )
  made <- list(set = list(`field-overlays` = session_overlays(user_fields = list(stage, fate))))
  root <- session_state(colors = list(views = list(list(), list())), views = views_value(0L, 2L))
  recolored <- function(focus) list(set = list(colors = list(views = list(live, kept)), views = views_value(focus, 2L)))
  out <- small_apply(small_session(made, recolored(1L), root = root), dry_run = FALSE)
  meta <- S4Vectors::metadata(out)
  expect_identical(meta$stage_colors, c("#808080", "#0077c8", "#008080"))
  expect_identical(meta$fate_colors, c("#dc2626", "#ffd700"))
  # The dataset column recolored in the view in focus.
  expect_identical(meta$cell_type_colors, c("#000000", "#0077c8", "#ad50e0"))
  rows <- attr(out, "cellucid_apply_report")$plan$rows
  colors <- rows[rows$domain == "colors", ]
  expect_identical(colors$kind, c("column-colors", "presentation"))
  expect_identical(colors$name[[1L]], "cell_type")
  expect_identical(colors$status, c("write", "not-applied"))
  expect_identical(colors$note[[2L]], cellucid:::.apply_colors_note)
  expect_identical(rows$note[rows$domain == "views"], "Presentation: not applied to the object.")
  meta <- S4Vectors::metadata(small_apply(small_session(made, recolored(0L), root = root), dry_run = FALSE))
  expect_identical(meta$stage_colors, c("#111111", "#0077c8", "#ad50e0"))
  expect_identical(meta$fate_colors, c("#dc2626", "#16a34a"))
  expect_false("cell_type_colors" %in% names(meta)) # recolored in another view only
  # The colors at the step before (none recolored): the colors the fields open with.
  path <- small_session(made, recolored(1L), root = root)
  before <- small_apply(path, step = "s1", dry_run = FALSE)
  expect_identical(S4Vectors::metadata(before)$stage_colors, c("#ff9900", "#0077c8", "#ad50e0"))
  # At the head: the columns are unchanged (their colors as they are); the
  # dataset column recolored there takes its colors, once.
  again <- small_apply(path, before, dry_run = FALSE)
  rows <- attr(again, "cellucid_apply_report")$plan$rows
  expect_identical(rows$kind[rows$domain == "colors"], c("column-colors", "presentation"))
  expect_identical(rows$status[rows$domain == "colors"], c("write", "not-applied"))
  expect_identical(S4Vectors::metadata(again)$stage_colors, c("#ff9900", "#0077c8", "#ad50e0"))
  third <- small_apply(path, again, dry_run = FALSE)
  expect_false(attr(third, "cellucid_apply_report")$applied)
  rows <- attr(third, "cellucid_apply_report")$plan$rows
  expect_identical(rows$status[rows$domain == "colors"], c("unchanged", "not-applied"))
  expect_identical(rows$note[rows$domain == "colors" & rows$kind == "presentation"], cellucid:::.apply_colors_note)
})

# A dataset column's entry of a view's colors: its categories recolored.
dataset_recolor <- function(key, ...) {
  pairs <- list(...)
  list(field = list(source = "obs", key = key),
       colors = lapply(pairs, function(pair) list(category = pair[[1L]], color = pair[[2L]])))
}

test_that("a recolored dataset column is written with the colors it is shown in", {
  skip_without_sce()
  # A column that came with the dataset, recolored in the view in focus,
  # takes the colors it is shown in: the categories recolored, the
  # rest in the colors it opens with -- the colors held for it, as drawn
  # (#rgb widened, alpha dropped), else Cellucid's own by position. Applied
  # again: unchanged. A column it cannot be written to says why (a column the
  # object lacks is refused before, as every field the state uses).
  recolors <- list(
    dataset_recolor("cell_type", list("T", "#123456")),
    dataset_recolor("leiden", list("1", "#00ff00")),
    dataset_recolor("label", list("x0", "#ffffff")),
    dataset_recolor("count", list("absent", "#ffffff"))
  )
  path <- small_session(list(set = list(colors = list(views = list(recolors)), views = views_value(0L, 1L))),
                        root = session_state(colors = list(views = list(list())), views = views_value(0L, 1L)))
  data <- tiny_sce()
  S4Vectors::metadata(data)$cell_type_colors <- c("#AA0000", "#0a0", "#0000aaff")
  S4Vectors::metadata(data)$leiden_colors <- "#111111" # fewer than its 3 categories: the viewer opens it in Cellucid's colors
  plan <- small_apply(path, data)
  rows <- plan$rows[plan$rows$domain == "colors", ]
  expect_identical(rows$kind, c(rep("column-colors", 4L), "presentation"))
  expect_identical(rows$name, c("cell_type", "leiden", "label", "count", "Colors"))
  expect_identical(rows$status, c("write", "write", "not-applied", "not-applied", "not-applied"))
  expect_identical(rows$note, c(
    NA, NA,
    "The obs column \"label\" is not categorical; Scanpy keeps colors for a categorical column only.",
    "The obs column \"count\" is not categorical; Scanpy keeps colors for a categorical column only.",
    cellucid:::.apply_colors_note
  ))
  expect_identical(rows$column, rep(NA_character_, 5L))
  expect_identical(rows$cells, rep(NA_integer_, 5L))
  expect_identical(S4Vectors::metadata(attr(plan, "cellucid_context")$data)$cell_type_colors,
                   c("#AA0000", "#0a0", "#0000aaff")) # a dry run writes nothing
  out <- cellucid_apply_plan(plan)
  report <- attr(out, "cellucid_apply_report")
  expect_true(report$applied)
  meta <- S4Vectors::metadata(out)
  expect_identical(meta$cell_type_colors, c("#aa0000", "#123456", "#0000aa"))
  expect_identical(meta$leiden_colors, c("#ff9900", "#00ff00", "#ad50e0"))
  expect_false("label_colors" %in% names(meta))
  skipped <- Filter(function(entry) identical(entry$kind, "column-colors"), report$provenance$skipped)
  expect_identical(vapply(skipped, function(entry) entry$name, ""), c("label", "count"))
  again <- small_apply(path, out, dry_run = FALSE)
  expect_false(attr(again, "cellucid_apply_report")$applied)
  rows <- attr(again, "cellucid_apply_report")$plan$rows
  expect_identical(rows$status[rows$kind == "column-colors"], c("unchanged", "unchanged", "not-applied", "not-applied"))
})

test_that("a recolored dataset column renamed in the session takes its colors by its new labels", {
  skip_without_sce()
  # The colors value names a dataset column by the key the dataset gives it
  # and its categories by the labels shown at the step: the column renamed
  # and a category relabeled by the same apply are written under the new
  # names, the colors in the column's order; a label the column lacks is
  # said, the others written.
  overlays <- session_overlays(
    renamed_fields = list(list(source = "obs", key = "cell_type", name = "kind")),
    renamed_categories = list(list(source = "obs", field = "cell_type", category = "B", name = "Bcell"))
  )
  recolors <- list(dataset_recolor("cell_type", list("Bcell", "#101010"), list("ghost", "#202020")))
  root <- session_state(colors = list(views = list(list())), views = views_value(0L, 1L))
  path <- small_session(list(set = list(`field-overlays` = overlays, colors = list(views = list(recolors)), views = views_value(0L, 1L))),
                        root = root)
  data <- tiny_sce()
  S4Vectors::metadata(data)$cell_type_colors <- c("#aa0000", "#00aa00", "#0000aa")
  out <- small_apply(path, data, dry_run = FALSE)
  expect_identical(levels(SummarizedExperiment::colData(out)$kind), c("Bcell", "T", "NK"))
  meta <- S4Vectors::metadata(out)
  expect_identical(meta$kind_colors, c("#101010", "#00aa00", "#0000aa"))
  expect_false("cell_type_colors" %in% names(meta))
  rows <- attr(out, "cellucid_apply_report")$plan$rows
  row <- rows[rows$kind == "column-colors", ]
  expect_identical(c(row$name, row$status, row$note),
                   c("kind", "write", "Not written: the color of \"ghost\", which the obs column \"kind\" does not have."))
  # Only labels the column lacks: nothing to write.
  only <- list(dataset_recolor("leiden", list("9", "#202020"), list("8", "#303030")))
  plan <- small_apply(small_session(list(set = list(colors = list(views = list(only)), views = views_value(0L, 1L))), root = root))
  row <- plan$rows[plan$rows$kind == "column-colors", ]
  expect_identical(c(row$status, row$note),
                   c("not-applied", "Not written: the colors of \"9\", \"8\", which the obs column \"leiden\" does not have."))
})

test_that("colors the session holds are checked", {
  skip_without_sce()
  stage <- session_user_category("user_cat_1", "stage", "early", rep(0, 6))
  made <- list(set = list(`field-overlays` = session_overlays(user_fields = list(stage))))
  root <- session_state(colors = list(views = list(list())), views = views_value(0L, 1L))
  bad_focus <- views_value(0L, 1L)
  bad_focus$focus <- -1L
  cases <- list(
    list(colors = list(views = list(list(recolor_entry("user_cat_1", list("early", "#FFFFFF"))))), views = NULL,
         code = "copy-colors-value"),
    list(colors = list(views = list(list(list(field = list(source = "obs", user = ""))))), views = NULL,
         code = "copy-colors-field-unnamed"),
    list(colors = list(views = list(list(list(field = list(source = "nope", key = "cell_type"))))), views = NULL,
         code = "apply-value-choice"),
    list(colors = list(views = list(list())), views = views_value(1L, 2L),
         code = "copy-colors-focus-outside"),
    list(colors = list(views = list(list())), views = bad_focus, code = "copy-views-focus")
  )
  for (case in cases) {
    changes <- list(colors = case$colors)
    if (!is.null(case$views)) changes$views <- case$views
    expect_round_trip_refusal(small_apply(small_session(made, list(set = changes), root = root)), case$code)
  }
})

test_that("a session applies to its dataset, whatever id it was saved under", {
  skip_without_sce()
  # A dataset has as many ids as ways to open it (dataset_id =, a file's
  # name, its address): the cells and genes say that it is the session's.
  record <- small_fingerprint()
  record$datasetId <- "pancreas-notebook"
  gate <- session_highlights(session_page("page_1", "QC", session_group("highlight_1", "Gate", c(0, 1))))
  path <- tempfile(fileext = ".cellucid-session")
  session_file(path, record, list(list(id = "t1", name = "History 1", root = session_state(), steps = list(list(set = list(highlights = gate))))))
  data <- tiny_sce()
  S4Vectors::metadata(data)$cellucid <- list(id = "pancreas")
  out <- cellucid_apply_session(data, path, dry_run = FALSE)
  expect_true(attr(out, "cellucid_apply_report")$applied)
  expect_identical(as.logical(out$cellucid_highlight__QC__Gate), c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
  pulled <- cellucid_pull(data, path, return_summary = TRUE)
  expect_identical(names(pulled$summary$columns), "cellucid_highlight__QC__Gate")
})

test_that("a viewer given another dataset id takes its own session back", {
  skip_without_sce()
  skip_if_not_installed("httpuv")
  # cellucid_view(object, dataset_id = ) serves the object under that id, and
  # the viewer saves its session under it; applied back through the viewer's
  # request, the session goes to the object it served, which declares its own
  # id. An object of other cells is refused, whatever its id.
  data <- tiny_sce()
  S4Vectors::metadata(data)$cellucid <- list(id = "pancreas")
  viewer <- cellucid:::.start_viewer(
    data, list(dataset_id = "pancreas-notebook"), label = "data",
    port = 0L, port_given = TRUE, host = "127.0.0.1", allowed_hosts = NULL, serve_web_ui = FALSE,
    web_cache_dir = NULL, web_source_url = NULL, cache_bytes = 0, quiet = TRUE, bind = FALSE
  )
  on.exit(cellucid_stop(viewer), add = TRUE)
  expect_identical(viewer$dataset_id, "pancreas-notebook")
  record <- small_fingerprint()
  record$datasetId <- "pancreas-notebook"
  stage <- session_user_category("user_cat_1", "stage", c("early", "late"), c(0, 1, 0, 1, 0, 1))
  answered <- function() {
    path <- tempfile(fileext = ".cellucid-session")
    session_file(path, record, list(list(id = "t1", name = "History 1", root = session_state(),
                                         steps = list(list(set = list(`field-overlays` = session_overlays(user_fields = list(stage))))))))
    entry <- new.env(parent = emptyenv())
    entry$answer <- list(path = path)
    id <- paste0("s", length(viewer$session_requests) + 1L)
    viewer$session_requests[[id]] <- entry
    structure(list(viewer = viewer, id = id), class = "cellucid_session_request")
  }
  out <- cellucid_apply_session(data, answered(), dry_run = FALSE)
  expect_identical(as.character(out$stage), c("early", "late", "early", "late", "early", "late"))
  expect_round_trip_refusal(cellucid_apply_session(data[, ncol(data):1], answered()), "apply-other-cell-order")
})

test_that("a pull of a session file writes a field's palette under its column", {
  skip_without_sce()
  made <- session_user_category("user_cat_1", "annotation", c("a", "b"), c(0, 1, 255, 0, 1, 0))
  made$palette <- list("#dc2626", "#16a34a")
  path <- small_session(list(set = list(`field-overlays` = session_overlays(user_fields = list(made)))))
  data <- tiny_sce()
  S4Vectors::metadata(data)$field__annotation_colors <- "#000000"
  out <- cellucid_pull(data, path, field_prefix = "field__", return_summary = TRUE)
  expect_identical(names(out$summary$columns), "field__annotation")
  expect_identical(S4Vectors::metadata(out$data)$field__annotation_colors, c("#dc2626", "#16a34a"))
  # Written beside a column of that name (on_conflict = "suffix"): under the name written.
  data <- tiny_sce()
  data$annotation <- 1
  S4Vectors::metadata(data)$annotation_colors <- "#000000"
  out <- cellucid_pull(data, path, on_conflict = "suffix", return_summary = TRUE)
  written <- names(out$summary$columns)
  expect_length(written, 1L)
  expect_false(identical(written, "annotation"))
  expect_identical(S4Vectors::metadata(out$data)[[paste0(written, "_colors")]], c("#dc2626", "#16a34a"))
  expect_identical(S4Vectors::metadata(out$data)$annotation_colors, "#000000")
})

test_that("a column's colors live where the object keeps uns", {
  # Seurat misc, metadata(x), a data frame's attributes: the cellucid
  # record's places, under uns['<column>_colors']'s own name.
  frame <- data.frame(a = factor(c("x", "y")), row.names = c("c1", "c2"))
  attr(frame, "a_colors") <- c("#000000", "#111111")
  out <- cellucid:::.object_with_columns(frame, list(list(name = "a", values = factor(c("y", "y")), colors = c("#123456", "#abcdef"))))
  expect_identical(attr(out, "a_colors"), c("#123456", "#abcdef"))
  out <- cellucid:::.object_with_columns(out, list(), remove = "a")
  expect_null(attr(out, "a_colors"))
  # The cellucid record is read by its exact name: a highlight column's
  # colors (cellucid_highlight__..._colors) are not it.
  skip_without_sce()
  sce <- tiny_sce()
  S4Vectors::metadata(sce)$cellucid_highlight__QC__Gate_colors <- c("#000000", "#111111")
  expect_identical(cellucid:::.object_record(sce), list())
})

test_that("highlight groups of every page are named by page and label", {
  skip_without_sce()
  groups <- session_highlights(
    session_page("page_1", "QC / pass", session_group("highlight_1", "Gate", c(0, 1)), session_group("highlight_2", "Gate!", 2)),
    session_page("page_2", "Types", session_group("highlight_3", "cell_type: T", c(1, 2, 5), kind = "category",
                                                  field = list(source = "obs", key = "cell_type"), category = "T"))
  )
  out <- small_apply(small_session(list(set = list(highlights = groups))), dry_run = FALSE)
  plan <- attr(out, "cellucid_apply_report")$plan
  highlight <- plan$rows[plan$rows$kind == "highlight", ]
  expect_identical(highlight$name, c("cellucid_highlight__QC_pass__Gate", "cellucid_highlight__QC_pass__Gate_2",
                                     "cellucid_highlight__Types__cell_type_T"))
  expect_identical(highlight$cells, c(2L, 1L, 3L))
  expect_type(out$cellucid_highlight__QC_pass__Gate, "logical")
  expect_identical(plan$requires, list(obs = "cell_type", var = character()))
})

test_that("a subsample knows only its cells", {
  skip_without_sce()
  n <- 6L
  subsample <- session_subsample_record(n, 4L, seed = 3L)
  kept <- as.double(subsample$kept)
  groups <- session_highlights(session_page("page_1", "QC", session_group("highlight_1", "Gate", kept[[1L]])))
  path <- session_file(tempfile(fileext = ".cellucid-session"), small_fingerprint(n, kept),
                       list(list(id = "t1", name = "History 1", root = session_state(), steps = list(list(set = list(highlights = groups))))),
                       cells_record = subsample$record)
  session <- cellucid_read_session(path)
  expect_identical(as.double(session$cells$kept), kept)
  out <- small_apply(session, dry_run = FALSE)
  column <- out$cellucid_highlight__QC__Gate
  unknown <- setdiff(seq_len(n) - 1, kept)
  expect_true(all(is.na(column[unknown + 1])))
  expect_false(anyNA(column[kept + 1]))
  expect_round_trip_refusal(small_apply(session, data = tiny_sce(5L)), "apply-other-cell-count")
})

test_that("an earlier apply's column is replaced only with overwrite", {
  skip_without_sce()
  one <- session_highlights(session_page("page_1", "QC", session_group("highlight_1", "Gate", c(0, 1))))
  two <- session_highlights(session_page("page_1", "QC", session_group("highlight_1", "Gate", c(2, 3, 4))))
  path <- small_session(list(set = list(highlights = one)), list(set = list(highlights = two)))
  first <- small_apply(path, step = "s1", dry_run = FALSE)
  plan <- small_apply(path, data = first, step = "s2")
  row <- plan$rows[plan$rows$kind == "highlight", ]
  expect_identical(c(row$status, row$note), c(
    "not-applied", 'An earlier apply (step s1) wrote "cellucid_highlight__QC__Gate" with other values; overwrite replaces it.'
  ))
  replaced <- small_apply(path, data = first, step = "s2", overwrite = TRUE, dry_run = FALSE)
  expect_identical(attr(replaced, "cellucid_apply_report")$plan$rows$status, "replace")
  expect_identical(replaced$cellucid_highlight__QC__Gate, c(FALSE, FALSE, TRUE, TRUE, TRUE, FALSE))
  expect_identical(vapply(cellucid_history_applied(replaced), function(record) record$step, ""), c("s1", "s2"))
})

test_that("gene sets are written once and never over the person's", {
  skip_without_sce()
  sets <- list(sets = list(list(name = "Markers", description = "d", genes = list("G1")),
                           list(name = "Mine", description = "", genes = list("G2"))))
  data <- tiny_sce()
  S4Vectors::metadata(data)$cellucid <- list(gene_sets = list(Mine = list(genes = c("G1", "G2"), description = "", origin = "user")))
  out <- small_apply(small_session(list(set = list(`gene-sets` = sets))), data = data, dry_run = FALSE)
  rows <- attr(out, "cellucid_apply_report")$plan$rows
  expect_identical(rows$status, c("write", "not-applied"))
  expect_identical(rows$note[[2L]], 'The object already has a gene set "Mine" that no session wrote; it is never replaced.')
  record <- S4Vectors::metadata(out)$cellucid
  expect_identical(record$gene_sets$Mine$genes, c("G1", "G2"))
  expect_identical(record$gene_sets$Markers$origin, "session")
})

# A session whose steps hold the gene sets `...` (each a list of sets), saved
# on `mapping` over `var_count` genes.
# A session saved reading `mapping`, its steps each a step's gene sets; `step_mapping`: a first step that sets the
# data mapping to it.
gene_set_session <- function(..., mapping = session_mapping(), var_count = 2L, step_mapping = NULL) {
  fingerprint <- small_fingerprint()
  fingerprint$varCount <- var_count
  fingerprint$dataMapping <- mapping
  steps <- lapply(list(...), function(sets) list(set = list(`gene-sets` = list(sets = sets))))
  if (!is.null(step_mapping)) steps <- c(list(list(set = list(mapping = step_mapping))), steps)
  session_file(tempfile(fileext = ".cellucid-session"), fingerprint,
               list(list(id = "t1", name = "History 1", root = session_state(mapping = mapping), steps = steps)))
}
gene_set <- function(name, ...) list(name = name, description = "", genes = list(...))

# The value of `expr`, and the warnings it gave.
with_warnings <- function(expr) {
  warned <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    warned <<- c(warned, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = warned)
}

test_that("a cut and a highlight that follow a gene are applied with the cells they hold", {
  # The golden's "Ranges" branch: a gene cut into ranges, two of the cut's categories merged, a range of the gene and a
  # category of the cut highlighted, each with the number of cells the viewer had read the gene for.
  skip_without_sce()
  entry <- golden_expected()$apply$ranges
  plan <- cellucid_apply_session(golden_sce(), golden(), history = entry$history, branch = entry$branch, step = entry$step)
  expect_identical(list(plan$history, plan$branch, plan$step), unname(entry$expect))
  expect_identical(as_json_value(lapply(plan$requires, as.list)), entry$requires)
  expect_identical(as_json_value(plan_rows(plan)), entry$rows)
  out <- cellucid_apply_plan(plan)
  expect_identical(attr(out, "cellucid_apply_report")$applied, entry$applied)
  for (name in names(entry$obs)) {
    expect_identical(levels(out[[name]]), unlist(entry$obs[[name]]$categories), info = name)
    expect_equal(as.integer(out[[name]]) - 1L, unlist(entry$obs[[name]]$codes), info = name)
  }
  for (name in names(entry$highlights)) expect_equal(which(as.logical(out[[name]])) - 1L, unlist(entry$highlights[[name]]), info = name)
})

test_that("what follows a gene says for how many cells it was read", {
  skip_without_sce()
  cut_of <- function(operation, kind = "gene-expression") {
    field <- session_user_category("user_cat_1", "cut", c("low", "high"), c(0, 1, 0, 1, 0, 1))
    field$sourceField <- list(kind = kind, sourceKey = "count", sourceIndex = 0L)
    field$operation <- operation
    list(`field-overlays` = session_overlays(user_fields = list(field)))
  }
  group_of <- function(source, kind = "range", ...) {
    of <- if (identical(kind, "range")) list(range = list(min = 1, max = 2)) else list(category = "a")
    list(highlights = session_highlights(session_page("page_1", "Page", do.call(session_group, c(
      list("highlight_1", "group", c(1, 2), kind = kind, field = list(source = source, key = if (identical(source, "obs")) "count" else "G1")), of, list(...)
    )))))
  }
  cut <- function(...) list(type = "cut", edges = list(0), ...)
  grouped <- function(...) list(type = "group-categories", cut = list(edges = list(0), labels = list(0L, 1L), ...))
  applied <- function(state) small_apply(small_session(list(set = state)))$rows$status
  for (state in list(
    cut_of(cut(known = 4L)), cut_of(grouped(known = 6L)), cut_of(cut(), "continuous-obs"),
    group_of("var", known = 6L), group_of("obs"), group_of("obs", "category"), group_of("obs", "category", known = 6L)
  )) expect_identical(applied(state), "write")
  refused <- list(
    list(cut_of(cut()), "apply-value-whole-number"),
    list(cut_of(cut(known = -1L)), "apply-value-whole-number"),
    list(cut_of(grouped()), "apply-value-whole-number"),
    list(cut_of(cut(known = 6L), "continuous-obs"), "apply-value-keys"),
    list(group_of("var"), "apply-value-keys"),
    list(group_of("var", known = 1.5), "apply-value-whole-number"),
    list(group_of("obs", known = 6L), "apply-value-keys"),
    list(group_of("obs", "category", known = -1L), "apply-value-whole-number")
  )
  for (case in refused) expect_round_trip_refusal(applied(case[[1L]]), case[[2L]])
})

test_that("the golden step that reads the raw matrix keeps its gene set in the record: an R object has no raw matrix", {
  skip_without_sce()
  entry <- golden_expected()$apply$raw
  expect_identical(entry$var_axis, "raw")
  plan <- cellucid_apply_session(golden_sce(), golden(), history = entry$history, branch = entry$branch, step = entry$step)
  expect_identical(list(plan$history, plan$branch, plan$step), unname(entry$expect))
  expect_identical(as_json_value(lapply(plan$requires, as.list)), entry$requires)
  expect_identical(as_json_value(plan_rows(plan)), entry$rows)
  out <- with_warnings(cellucid_apply_plan(plan))
  report <- attr(out$value, "cellucid_apply_report")
  expect_identical(report$applied, entry$applied)
  # The shared plan's rows; the gene set's column, which the AnnData takes in raw.var, has no frame here.
  expect_identical(attr(plan, "cellucid_context")$writes$var_columns, list())
  expect_identical(out$warnings, cellucid:::.apply_gene_sets_no_raw)
  expect_false(any(startsWith(names(SummarizedExperiment::rowData(out$value)), "cellucid_gene_set__")))
  expect_identical(S4Vectors::metadata(out$value)$cellucid$gene_sets[["Raw markers"]]$genes, c("NKG7", "NEAT1"))
})

test_that("gene sets are columns of the var the data mapping reads", {
  skip_without_sce()
  data <- tiny_sce()
  SummarizedExperiment::rowData(data)$symbol <- c("g1", "g2")
  path <- gene_set_session(list(
    gene_set("T cell markers", "G2"), gene_set("T-cell markers", "G1", "G2"), gene_set("!!!", "G1"),
    gene_set("Wide", "G1", "X1", "X2", "X3", "X4"), gene_set("Few", "G2", "Y1")
  ))
  out <- with_warnings(small_apply(path, data = data, dry_run = FALSE))
  frame <- SummarizedExperiment::rowData(out$value)
  expect_identical(names(frame), c("symbol", "cellucid_gene_set__T_cell_markers", "cellucid_gene_set__T_cell_markers_2",
                                   "cellucid_gene_set__gene_set", "cellucid_gene_set__Wide", "cellucid_gene_set__Few"))
  expect_identical(frame$cellucid_gene_set__T_cell_markers, c(FALSE, TRUE))
  expect_identical(frame$cellucid_gene_set__T_cell_markers_2, c(TRUE, TRUE))
  expect_identical(frame$cellucid_gene_set__Wide, c(TRUE, FALSE))
  expect_identical(out$warnings, c(
    'The gene set "Wide" names 4 genes the dataset does not have (X1, X2, X3, …), left out of its var column.',
    'The gene set "Few" names 1 gene the dataset does not have (Y1), left out of its var column.'
  ))
  # The plan's rows are the shared model's: no var column in them, none in the provenance.
  report <- attr(out$value, "cellucid_apply_report")
  expect_identical(report$plan$rows$status, rep("write", 5L))
  expect_length(report$provenance$columns, 0L)
  # The mapping names genes by a var column: the column's names mark the rows.
  named <- gene_set_session(list(gene_set("By symbol", "g2")), mapping = session_mapping(geneNames = "column:symbol"))
  frame <- SummarizedExperiment::rowData(small_apply(named, data = data, dry_run = FALSE))
  expect_identical(frame$cellucid_gene_set__By_symbol, c(FALSE, TRUE))
})

test_that("a gene set an earlier apply wrote keeps its var column's place when replaced", {
  skip_without_sce()
  path <- gene_set_session(list(gene_set("Markers", "G1")), list(gene_set("Markers", "G2")))
  first <- small_apply(path, step = "s1", dry_run = FALSE)
  SummarizedExperiment::rowData(first)$later <- c(1, 2)
  kept <- small_apply(path, data = first, step = "s2", dry_run = FALSE)
  expect_identical(attr(kept, "cellucid_apply_report")$plan$rows$status, "not-applied")
  expect_identical(SummarizedExperiment::rowData(kept)$cellucid_gene_set__Markers, c(TRUE, FALSE))
  replaced <- small_apply(path, data = first, step = "s2", overwrite = TRUE, dry_run = FALSE)
  expect_identical(attr(replaced, "cellucid_apply_report")$plan$rows$status, "replace")
  frame <- SummarizedExperiment::rowData(replaced)
  expect_identical(names(frame), c("cellucid_gene_set__Markers", "later"))
  expect_identical(frame$cellucid_gene_set__Markers, c(FALSE, TRUE))
  expect_identical(S4Vectors::metadata(replaced)$cellucid$gene_sets$Markers$genes, "G2")
  # A set the step no longer holds has no row: its record and its column stay.
  gone <- gene_set_session(list(gene_set("Markers", "G1")), list(gene_set("Other", "G2")))
  later <- small_apply(gone, data = small_apply(gone, step = "s1", dry_run = FALSE), step = "s2", dry_run = FALSE)
  expect_identical(names(SummarizedExperiment::rowData(later)), c("cellucid_gene_set__Markers", "cellucid_gene_set__Other"))
  expect_identical(names(S4Vectors::metadata(later)$cellucid$gene_sets), c("Markers", "Other"))
})

test_that("a var column the dataset holds is its own, never a gene set's", {
  skip_without_sce()
  data <- tiny_sce()
  SummarizedExperiment::rowData(data)$cellucid_gene_set__Markers <- c("mine", "mine")
  out <- with_warnings(small_apply(gene_set_session(list(gene_set("Markers", "G1"))), data = data, dry_run = FALSE))
  expect_identical(attr(out$value, "cellucid_apply_report")$plan$rows$status, "write")
  expect_identical(SummarizedExperiment::rowData(out$value)$cellucid_gene_set__Markers, c("mine", "mine"))
  expect_identical(S4Vectors::metadata(out$value)$cellucid$gene_sets$Markers$genes, "G1")
  expect_identical(out$warnings,
                   'The gene set "Markers" has no var column: the var column "cellucid_gene_set__Markers" is the dataset\'s own.')
})

test_that("a mapping that reads no genes keeps the gene sets in the record only", {
  skip_without_sce()
  path <- gene_set_session(list(gene_set("Markers", "G1")), mapping = session_mapping(expression = NULL), var_count = 0L)
  out <- with_warnings(small_apply(path, dry_run = FALSE))
  expect_identical(names(SummarizedExperiment::rowData(out$value)), character())
  expect_identical(S4Vectors::metadata(out$value)$cellucid$gene_sets$Markers$genes, "G1")
  expect_identical(out$warnings, cellucid:::.apply_gene_sets_record_only)
  # Nothing written, nothing said: applying again finds the set unchanged.
  again <- with_warnings(small_apply(path, data = out$value, dry_run = FALSE))
  expect_identical(again$warnings, character())
})

test_that("a gene set's column goes to the modality the mapping reads", {
  skip_without_sce()
  data <- tiny_sce()
  SingleCellExperiment::altExp(data, "ADT") <- SummarizedExperiment::SummarizedExperiment(
    list(counts = matrix(1, 3L, 6L, dimnames = list(c("P1", "P2", "P3"), colnames(data))))
  )
  path <- gene_set_session(list(gene_set("Proteins", "P2", "P3")), mapping = session_mapping(modality = "ADT"), var_count = 3L)
  out <- small_apply(path, data = data, dry_run = FALSE)
  expect_identical(SummarizedExperiment::rowData(SingleCellExperiment::altExp(out, "ADT"))$cellucid_gene_set__Proteins,
                   c(FALSE, TRUE, TRUE))
  expect_identical(names(SummarizedExperiment::rowData(out)), character())
  main <- gene_set_session(list(gene_set("Genes", "G1")), mapping = session_mapping(modality = "main"))
  out <- small_apply(main, data = data, dry_run = FALSE)
  expect_identical(SummarizedExperiment::rowData(out)$cellucid_gene_set__Genes, c(TRUE, FALSE))
  expect_identical(names(SummarizedExperiment::rowData(SingleCellExperiment::altExp(out, "ADT"))), character())
})

test_that("a gene set's column goes to the gene axis of the step's data mapping; one that reads the raw matrix has none in R", {
  skip_without_sce()
  data <- tiny_sce()
  SingleCellExperiment::altExp(data, "ADT") <- SummarizedExperiment::SummarizedExperiment(
    list(counts = matrix(1, 3L, 6L, dimnames = list(c("P1", "P2", "P3"), colnames(data))))
  )
  # Saved reading the main experiment; a step sets the mapping to ADT before the set: the step's mapping decides.
  stepped <- gene_set_session(list(gene_set("Proteins", "P2", "P3")), mapping = session_mapping(modality = "main"),
                              step_mapping = session_mapping(modality = "ADT"))
  out <- small_apply(stepped, data = data, dry_run = FALSE)
  expect_identical(SummarizedExperiment::rowData(SingleCellExperiment::altExp(out, "ADT"))$cellucid_gene_set__Proteins,
                   c(FALSE, TRUE, TRUE))
  expect_identical(names(SummarizedExperiment::rowData(out)), character())
  # A step that reads the raw matrix's genes (raw.var): an R object has no raw matrix, so the set is kept in the
  # record only and the apply says why, as for a computed raw.var element; nothing is marked on another frame.
  raw <- gene_set_session(list(gene_set("Markers", "G1")), step_mapping = session_mapping(expression = "raw"))
  plain <- tiny_sce()
  out <- with_warnings(small_apply(raw, data = plain, dry_run = FALSE))
  expect_identical(out$warnings, cellucid:::.apply_gene_sets_no_raw)
  rows <- attr(out$value, "cellucid_apply_report")$plan$rows
  expect_identical(rows$status[rows$kind == "gene-set"], "write")
  expect_identical(names(SummarizedExperiment::rowData(out$value)), character())
  expect_identical(S4Vectors::metadata(out$value)$cellucid$gene_sets$Markers$genes, "G1")
  # A step whose mapping names a modality the object does not have: no frame, said so.
  absent <- gene_set_session(list(gene_set("Proteins", "P2")), mapping = session_mapping(modality = "main"),
                             step_mapping = session_mapping(modality = "HTO"))
  out <- with_warnings(small_apply(absent, data = data, dry_run = FALSE))
  expect_identical(out$warnings, cellucid:::.apply_gene_sets_no_modality("HTO"))
})

test_that("a Seurat assay's feature metadata takes a gene set's column, an Assay and an Assay5 alike", {
  skip_without_seurat()
  skip_without_sce()
  sce <- tiny_sce()
  rna <- Matrix::Matrix(SummarizedExperiment::assay(sce, "logcounts"), sparse = TRUE)
  adt <- Matrix::Matrix(matrix(1, 3L, 6L, dimnames = list(c("P1", "P2", "P3"), colnames(sce))), sparse = TRUE)
  creators <- list(Assay = SeuratObject::CreateAssayObject)
  if (seurat_v5()) creators$Assay5 <- SeuratObject::CreateAssay5Object
  for (class in names(creators)) {
    object <- suppressWarnings(SeuratObject::CreateSeuratObject(creators[[class]](counts = rna)))
    suppressWarnings(object[["ADT"]] <- creators[[class]](counts = adt))
    umap <- small_umap()
    dimnames(umap) <- list(colnames(object), c("UMAP_1", "UMAP_2"))
    object[["umap"]] <- SeuratObject::CreateDimReducObject(umap, key = "UMAP_", assay = "RNA")
    object[["ADT"]][["existing"]] <- stats::setNames(c(1, 2, 3), c("P1", "P2", "P3"))
    path <- gene_set_session(list(gene_set("Proteins", "P3")), list(gene_set("Proteins", "P1")),
                             mapping = session_mapping(modality = "ADT"), var_count = 3L)
    first <- small_apply(path, data = object, step = "s1", dry_run = FALSE)
    expect_s4_class(first[["ADT"]], class)
    expect_identical(names(first[["ADT"]][[]]), c("existing", "cellucid_gene_set__Proteins"), info = class)
    expect_identical(first[["ADT"]][[]]$cellucid_gene_set__Proteins, c(FALSE, FALSE, TRUE), info = class)
    expect_false("cellucid_gene_set__Proteins" %in% names(first[["RNA"]][[]]))
    replaced <- small_apply(path, data = first, step = "s2", overwrite = TRUE, dry_run = FALSE)
    expect_identical(names(replaced[["ADT"]][[]]), c("existing", "cellucid_gene_set__Proteins"), info = class)
    expect_identical(replaced[["ADT"]][[]]$cellucid_gene_set__Proteins, c(TRUE, FALSE, FALSE), info = class)
  }
})

test_that("an apply never writes, renames or replaces the priority-order column", {
  skip_without_sce()
  field <- session_overlays(user_fields = list(session_user_values("f1", "cellucid_original_position", c(0, 1, 2, 3, 4, 5))))
  expect_round_trip_refusal(small_apply(small_session(list(set = list(`field-overlays` = field)))), "apply-original-position")
  onto <- session_overlays(renamed_fields = list(list(source = "obs", key = "leiden", name = "cellucid_original_position")))
  expect_round_trip_refusal(small_apply(small_session(list(set = list(`field-overlays` = onto)))), "apply-original-position")
  # Its own column (no priority record beside it, so the cells are in their order) is not renamed away either.
  data <- tiny_sce()
  data$cellucid_original_position <- as.double(seq_len(ncol(data)) - 1L)
  away <- session_overlays(renamed_fields = list(list(source = "obs", key = "cellucid_original_position", name = "position")))
  expect_round_trip_refusal(suppressWarnings(small_apply(small_session(list(set = list(`field-overlays` = away))), data = data, dry_run = FALSE)), "apply-original-position")
})

test_that("presentation domains are reported, never applied", {
  skip_without_sce()
  camera <- list(views = list(list(zoom = 2, ratio = 1)))
  plan <- small_apply(small_session(list(set = list(camera = camera))))
  expect_identical(unlist(plan$rows[, c("kind", "domain", "name", "status", "note")], use.names = FALSE),
                   c("presentation", "camera", "Camera", "not-applied", "Presentation: not applied to the object."))
  expect_false(attr(cellucid_apply_plan(plan), "cellucid_apply_report")$applied)
})

test_that("the step's expression values are recorded in its apply's record, never applied", {
  skip_without_sce()
  gate <- session_highlights(session_page("page_1", "QC", session_group("highlight_1", "Gate", c(0, 1))))
  # JSON's whole numbers read back as integers.
  fixed <- list(rule = "fixed", sum = 10000L, cells = NULL)
  root <- session_state(expression = list(normalize = FALSE, log1p = FALSE, target = fixed, proteins = "raw"))
  # Normalized to a median: the number used and the cells it was taken over travel as they were taken.
  shown <- list(normalize = TRUE, log1p = TRUE, target = list(rule = "median", sum = 2471.5, cells = 40000L), proteins = "clr")
  path <- small_session(list(set = list(expression = shown)), list(set = list(highlights = gate)), root = root)
  data <- tiny_sce()
  applied <- small_apply(path, data = data, dry_run = FALSE)
  report <- attr(applied, "cellucid_apply_report")
  expect_true(report$applied)
  presentation <- report$plan$rows[report$plan$rows$kind == "presentation", c("kind", "domain", "name", "status", "note")]
  expect_identical(unlist(presentation, use.names = FALSE),
                   c("presentation", "expression", "Expression values", "not-applied", "Presentation: not applied to the object."))
  expect_identical(report$provenance$expression, shown)
  expect_identical(lapply(cellucid_history_applied(applied), function(record) record$expression), list(shown))
  # Recorded, never applied: the object's expression values are as stored.
  expect_identical(SummarizedExperiment::assay(applied, "logcounts"), SummarizedExperiment::assay(data, "logcounts"))
  # The step before (only the expression values changed) writes nothing, so records nothing.
  expect_false(attr(small_apply(path, step = "s1", dry_run = FALSE), "cellucid_apply_report")$applied)
  # The opening's values (as stored) are recorded as they are.
  as_stored <- small_apply(small_session(list(set = list(highlights = gate)), root = root), dry_run = FALSE)
  expect_identical(cellucid_history_applied(as_stored)[[1L]]$expression, list(normalize = FALSE, log1p = FALSE, target = fixed, proteins = "raw"))
})

test_that("an apply that writes drops the record of saves into a folder", {
  # in_place records what saves into one Zarr folder from the web app wrote, whose elements carry its marks:
  # an object an apply writes is another, so it never carries it; an apply that writes nothing leaves it.
  skip_without_sce()
  gate <- session_highlights(session_page("page_1", "QC", session_group("highlight_1", "Gate", c(0, 1))))
  path <- small_session(list(set = list(highlights = gate)))
  record <- '[{"key":"obs/leiden","id":"result-1"}]'
  data <- tiny_sce()
  S4Vectors::metadata(data)$cellucid <- list(in_place = record)
  applied <- small_apply(path, data = data, dry_run = FALSE)
  expect_true(attr(applied, "cellucid_apply_report")$applied)
  expect_false("in_place" %in% names(S4Vectors::metadata(applied)[["cellucid"]]))
  marked <- applied
  S4Vectors::metadata(marked)$cellucid$in_place <- record
  again <- small_apply(path, data = marked, dry_run = FALSE)
  expect_false(attr(again, "cellucid_apply_report")$applied)
  expect_identical(S4Vectors::metadata(again)[["cellucid"]][["in_place"]], record)
})

test_that("a session without expression values records NULL, and another shape is refused", {
  skip_without_sce()
  gate <- session_highlights(session_page("page_1", "QC", session_group("highlight_1", "Gate", c(0, 1))))
  applied <- small_apply(small_session(list(set = list(highlights = gate))), dry_run = FALSE)
  record <- cellucid_history_applied(applied)[[1L]]
  expect_true("expression" %in% names(record))
  expect_null(record$expression)
  expect_identical(as_json_value(record["expression"]), list(expression = NULL))
  fixed <- list(rule = "fixed", sum = 10000, cells = NULL)
  root <- session_state(expression = list(normalize = FALSE, log1p = FALSE, target = fixed, proteins = "raw"))
  refused <- function(expression, code) {
    expect_round_trip_refusal(small_apply(small_session(list(set = list(expression = expression, highlights = gate)), root = root)), code)
  }
  refused(list(normalize = TRUE), "apply-value-keys")
  # A value that names no values of proteins has them raw.
  named <- list(normalize = TRUE, log1p = FALSE, target = fixed)
  shown <- small_apply(small_session(list(set = list(expression = named, highlights = gate)), root = root), dry_run = FALSE)
  expect_identical(cellucid_history_applied(shown)[[1L]]$expression$proteins, "raw")
  refused(list(normalize = TRUE, log1p = FALSE, target = fixed, proteins = "arcsinh"), "apply-expression-proteins")
  refused(list(normalize = TRUE, log1p = 1, target = fixed, proteins = "raw"), "apply-value-boolean")
  refused(list(normalize = TRUE, log1p = FALSE, target = list(rule = "fixed", sum = 2471.5, cells = NULL), proteins = "raw"),
          "apply-expression-target")
  refused(list(normalize = TRUE, log1p = FALSE, target = list(rule = "median", sum = 0, cells = 3L), proteins = "raw"),
          "apply-expression-target")
  refused(list(normalize = TRUE, log1p = FALSE, target = list(rule = "median", sum = 2.5, cells = 0L), proteins = "raw"),
          "apply-expression-target")
  refused(list(normalize = TRUE, log1p = FALSE, target = list(rule = "mean", sum = 2.5, cells = 1L), proteins = "raw"),
          "apply-expression-target")
})

test_that("a steps-only file reads and is not applied", {
  skip_without_sce()
  path <- small_session(list(set = list(camera = list(views = list(list(zoom = 2, ratio = 1))))), content = "steps")
  session <- cellucid_read_session(path)
  expect_identical(c(session$scope$content, session$scope$results), c("steps", "recompute"))
  expect_identical(cellucid_steps(cellucid_history(session))$id, c("s0", "s1"))
  expect_session_refusal(cellucid_step_state(cellucid_history(session), "s1"), "session-steps-only-state")
  expect_round_trip_refusal(small_apply(session), "apply-steps-only")
})

test_that("a state shared without its history names nobody", {
  groups <- session_highlights(session_page("page_1", "QC", session_group("highlight_1", "Gate", c(0, 1))))
  shared <- list(set = list(highlights = groups), label = "Shared state", agent = "Claude", squashed = list(cause = "share", count = NULL, by = list()))
  expect_session_refusal(cellucid_read_session(small_session(shared, content = "state")), "history-state-by")
})

test_that("a state-only file reads and applies as any file", {
  skip_without_sce()
  groups <- session_highlights(session_page("page_1", "QC", session_group("highlight_1", "Gate", c(0, 1))))
  shared <- list(set = list(highlights = groups), label = "Shared state", squashed = list(cause = "share", count = NULL, by = list()))
  session <- cellucid_read_session(small_session(shared, content = "state"))
  expect_identical(list(session$scope$content, session$scope$notes, session$scope$chats, session$scope$journal),
                   list("state", FALSE, FALSE, FALSE))
  history <- cellucid_history(session)
  steps <- cellucid_steps(history)
  expect_identical(steps$kind, c("root", "squashed"))
  expect_identical(steps$type, c(NA_character_, NA_character_))
  expect_identical(steps$v, c(NA_integer_, NA_integer_))
  expect_identical(steps$label, c("Opened", "Shared state"))
  expect_identical(cellucid_step(history, "s1")$squashed$cause, "share")
  out <- small_apply(session, dry_run = FALSE)
  report <- attr(out, "cellucid_apply_report")
  expect_true(report$applied)
  expect_identical(report$plan$rows$name[report$plan$rows$kind == "highlight"], "cellucid_highlight__QC__Gate")
  expect_identical(out$cellucid_highlight__QC__Gate, c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
})

test_that("a state file holds nothing but the state", {
  groups <- session_highlights(session_page("page_1", "QC", session_group("highlight_1", "Gate", c(0, 1))))
  path <- small_session(list(set = list(highlights = groups)), list(set = list(camera = list(views = list(list(zoom = 2, ratio = 1))))),
                        content = "state")
  expect_session_refusal(cellucid_read_session(path), "history-state-steps")
})

# =============================================================================
# Damaged and newer files
# =============================================================================

golden_bytes <- function() readBin(golden_path(), "raw", file.size(golden_path()))

# The golden file with `edit(file)` applied to its manifest and chunks
# (list(manifest, chunks)), written again.
rewritten <- function(edit) {
  file <- edit(golden_once("unframed", function() session_unframe(golden_bytes())))
  path <- tempfile(fileext = ".cellucid-session")
  writeBin(session_frame(file$manifest, file$chunks), path)
  path
}

chunk_index <- function(file, id) which(vapply(file$manifest$chunks, function(entry) entry$id, "") == id)

restore_sizes <- function(file) {
  for (at in seq_along(file$chunks)) {
    entry <- file$manifest$chunks[[at]]
    file$manifest$chunks[[at]]$storedBytes <- length(file$chunks[[at]])
    file$manifest$chunks[[at]]$uncompressedBytes <- if (identical(entry$codec, "gzip")) {
      length(cellucid:::.native_inflate(file$chunks[[at]], TRUE))
    } else {
      length(file$chunks[[at]])
    }
  }
  file
}

edit_json_chunk <- function(file, id, edit) {
  at <- chunk_index(file, id)
  entry <- file$manifest$chunks[[at]]
  payload <- jsonlite::parse_json(text_of(session_payload(entry, file$chunks[[at]])), simplifyVector = FALSE)
  stored <- session_store(entry[setdiff(names(entry), c("codec", "storedBytes", "uncompressedBytes"))], session_json(edit(payload)), entry$codec)
  file$manifest$chunks[[at]] <- stored$meta
  file$chunks[[at]] <- stored$bytes
  file
}

step_edit <- function(edit) function(file) edit_json_chunk(file, "steps/0/0", function(steps) {
  at <- which(vapply(steps, function(step) step$id, "") == "s1")
  steps[[at]] <- edit(steps[[at]])
  steps
})

manifest_edit <- function(edit) function(file) {
  file$manifest <- edit(file$manifest)
  file
}

figure_index <- function(file) which(vapply(file$manifest$chunks, function(entry) identical(entry$kind, "figure"), TRUE))[[1L]]

figure_edit <- function(edit) function(file) {
  at <- figure_index(file)
  file$manifest$chunks[[at]] <- edit(file$manifest$chunks[[at]], file)
  file
}

damages <- list(
  `cut gzip` = list(function(file) {
    at <- chunk_index(file, "values/eager/0")
    file$chunks[[at]] <- file$chunks[[at]][seq_len(length(file$chunks[[at]]) %/% 2L)]
    file$manifest$chunks[[at]]$storedBytes <- length(file$chunks[[at]])
    file
  }, "gzip-isize"),
  # Of the member's CRC-32, before its four size bytes: a byte of the compressed data breaks a rule that depends on
  # which byte it is.
  checksum = list(function(file) {
    at <- chunk_index(file, "values/eager/0")
    byte <- length(file$chunks[[at]]) - 7L
    file$chunks[[at]][[byte]] <- xor(file$chunks[[at]][[byte]], as.raw(0xff))
    file
  }, "gzip-member"),
  `wrong hash` = list(function(file) edit_json_chunk(file, "values/eager/0", function(values) {
    for (hash in names(values)) if (is.list(values[[hash]]) && length(values[[hash]]$pages) > 0L) values[[hash]]$pages[[1L]]$name <- "Page 9"
    values
  }), "session-value-hash"),
  `unreferenced value` = list(function(file) edit_json_chunk(file, "values/lazy/0", function(values) {
    values[[cellucid:::.value_hash(list(unused = TRUE))]] <- list(unused = TRUE)
    values
  }), "session-value-unused"),
  `missing value` = list(function(file) edit_json_chunk(file, "values/lazy/0", function(values) values[-1L]), "session-value-missing"),
  `picture chunk` = list(manifest_edit(function(m) {
    m$chunks[[length(m$chunks) + 1L]] <- c(m$chunks[[length(m$chunks)]][c("id", "priority", "codec", "storedBytes", "uncompressedBytes")],
                                           list(kind = "picture", hash = strrep("a", 64L)))
    m
  }), "session-chunk-kind"),
  `figure without its chat` = list(figure_edit(function(entry, file) {
    entry$conversation <- "conv-9"
    entry
  }), "session-figure-no-conversation"),
  `figure of another history` = list(figure_edit(function(entry, file) {
    entry$history <- file$manifest$histories[[2L]]$id
    entry
  }), "session-figure-no-conversation"),
  `figure not in its transcript` = list(figure_edit(function(entry, file) {
    entry$figure <- "f2"
    entry
  }), "session-figure-not-kept"),
  `figure twice` = list(function(file) {
    at <- figure_index(file)
    again <- file$manifest$chunks[[at]]
    again$id <- "figure/0/0/again"
    file$manifest$chunks[[length(file$manifest$chunks) + 1L]] <- again
    file$chunks[[length(file$chunks) + 1L]] <- file$chunks[[at]]
    file
  }, "session-figure-twice"),
  `figure id` = list(figure_edit(function(entry, file) {
    entry$figure <- "figure-1"
    entry
  }), "session-figure-id"),
  `figure type` = list(figure_edit(function(entry, file) {
    entry$mimeType <- "image/png"
    entry
  }), "session-figure-type"),
  `figure eager` = list(figure_edit(function(entry, file) {
    entry$priority <- "eager"
    entry
  }), "session-chunk-lazy"),
  `figure not an image` = list(function(file) {
    at <- figure_index(file)
    entry <- file$manifest$chunks[[at]]
    stored <- session_store(entry[setdiff(names(entry), c("codec", "storedBytes", "uncompressedBytes"))], as.raw(c(0x89, 0x50, 0x4e, 0x47)), "none")
    file$manifest$chunks[[at]] <- stored$meta
    file$chunks[[at]] <- stored$bytes
    file
  }, "session-figure-image"),
  `picture field` = list(step_edit(function(step) {
    step["picture"] <- list(NULL)
    step
  }), "history-unknown-field"),
  `no version` = list(step_edit(function(step) {
    step["v"] <- list(NULL)
    step
  }), "history-step-action-version"),
  `split turn` = list(function(file) edit_json_chunk(file, "steps/0/0", function(steps) {
    at <- which(vapply(steps, function(step) step$id, "") == "s3")
    steps[[at]]["group"] <- list(NULL)
    steps
  }), "history-group-turn"),
  `squashed action` = list(function(file) edit_json_chunk(file, "steps/0/0", function(steps) {
    at <- which(vapply(steps, function(step) step$id, "") == "s14")
    steps[[at]]$type <- "color.by"
    steps
  }), "history-step-squashed-action"),
  `paused by nobody` = list(manifest_edit(function(m) {
    m$histories[[2L]]$paused$by <- list()
    m
  }), "history-pause-by"),
  `stamps out of order` = list(manifest_edit(function(m) {
    m$actions[1:2] <- m$actions[2:1]
    m
  }), "history-session-actions-order"),
  `stamp unused` = list(manifest_edit(function(m) {
    m$actions[[1L]]$version <- m$actions[[1L]]$version + 1L
    m
  }), "history-session-actions"),
  `paused draft` = list(manifest_edit(function(m) {
    m$histories[[2L]]$paused$draft <- list(camera = strrep("a", 64L))
    m
  }), "history-session-paused-draft"),
  `state of a history` = list(manifest_edit(function(m) {
    m$scope$content <- "state"
    m
  }), "history-state-shape"),
  `head off its branch` = list(manifest_edit(function(m) {
    m$histories[[1L]]$headId <- "s8"
    m
  }), "history-head-path"),
  `duplicate branch names` = list(manifest_edit(function(m) {
    m$histories[[1L]]$branches[[2L]]$name <- "MAIN"
    m
  }), "history-name-shared"),
  `id-like name` = list(manifest_edit(function(m) {
    m$histories[[1L]]$branches[[2L]]$name <- "B7"
    m
  }), "history-name-form"),
  tree = list(step_edit(function(step) {
    step$children <- c(step$children, list("s5"))
    step
  }), "history-step-child-link"),
  touches = list(step_edit(function(step) {
    step$touches <- c(step$touches, list("camera"))
    step
  }), "history-step-touches-values"),
  origin = list(step_edit(function(step) {
    step$by$origin <- "robot"
    step
  }), "history-value"),
  `old step key` = list(step_edit(function(step) {
    step["note"] <- list(NULL)
    step
  }), "history-unknown-field"),
  `branch membership` = list(step_edit(function(step) {
    step$branch <- "b3"
    step
  }), "history-branch-line"),
  active = list(manifest_edit(function(m) {
    m$activeHistory <- "t-0"
    m
  }), "session-active-history"),
  `notes left out` = list(manifest_edit(function(m) {
    m$scope$notes <- FALSE
    m
  }), "history-scope-notes"),
  `dates only` = list(manifest_edit(function(m) {
    m$scope$times <- "dates"
    m
  }), "session-time-of-day"),
  `source name` = list(manifest_edit(function(m) {
    m$scope$source <- "name"
    m
  }), "session-source-left-out"),
  `citation with the name only` = list(manifest_edit(function(m) {
    m$scope$source <- "name"
    m["source"] <- list(NULL)
    m
  }), "session-source-left-out"),
  `citation empty` = list(manifest_edit(function(m) {
    m$citation <- ""
    m
  }), "session-text-empty"),
  `scope histories` = list(manifest_edit(function(m) {
    m$scope$histories <- rev(m$scope$histories)
    m
  }), "history-scope-histories"),
  order = list(manifest_edit(function(m) {
    last <- length(m$chunks)
    m$chunks <- c(m$chunks[last], m$chunks[-last])
    m
  }), "session-chunk-order"),
  requires = list(manifest_edit(function(m) {
    m$requires$obs <- list("z", "a")
    m
  }), "session-field-keys-order"),
  `field values digest` = list(manifest_edit(function(m) {
    m$fieldValues[[1L]]$digest <- "abc"
    m
  }), "session-digest"),
  `field values kind` = list(manifest_edit(function(m) {
    m$fieldValues[[1L]]$kind <- "text"
    m
  }), "session-field-values"),
  `field values order` = list(manifest_edit(function(m) {
    m$fieldValues <- c(m$fieldValues, m$fieldValues)
    m
  }), "session-field-keys-order"),
  `chrome missing` = list(manifest_edit(function(m) {
    m$chrome <- NULL
    m
  }), "record-keys"),
  `chrome not a record` = list(manifest_edit(function(m) {
    m$chrome <- list()
    m
  }), "session-chrome-keys"),
  `chrome key` = list(manifest_edit(function(m) {
    m$chrome$extra <- 1L
    m
  }), "session-chrome-keys"),
  `chrome pressed` = list(manifest_edit(function(m) {
    m$chrome$pressed <- list(1L)
    m
  }), "session-chrome-pressed"),
  `chrome empty group` = list(manifest_edit(function(m) {
    m$chrome$pressed <- c(m$chrome$pressed, stats::setNames(list("lasso"), ""))
    m
  }), "session-chrome-button-id"),
  `chrome empty button` = list(manifest_edit(function(m) {
    m$chrome$pressed[["highlight-mode"]] <- ""
    m
  }), "session-chrome-button-id"),
  `chrome not text` = list(manifest_edit(function(m) {
    m$chrome$pressed[["highlight-mode"]] <- 3L
    m
  }), "session-chrome-button-id")
)

test_that("a damaged file is refused whole, by the code of the rule it breaks", {
  for (name in names(damages)) {
    damage <- damages[[name]]
    expect_session_refusal(cellucid_read_session(rewritten(damage[[1L]])), damage[[2L]], info = name)
  }
  # Trailing bytes, a truncated file, a manifest length past the file, a file
  # that ends inside a length.
  bytes <- golden_bytes()
  magic <- length(cellucid:::.session_magic)
  manifest <- cellucid:::.read_le_u32(bytes, magic + 1L)
  path <- tempfile(fileext = ".cellucid-session")
  for (case in list(
    list(c(bytes, as.raw(0)), "bundle-trailing-bytes"),
    list(bytes[seq_len(length(bytes) - 10L)], "bundle-chunk-truncated"),
    list(bytes[seq_len(magic + 4L + manifest - 1L)], "bundle-manifest-truncated"),
    list(bytes[seq_len(magic + 2L)], "bundle-file-ended")
  )) {
    writeBin(case[[1L]], path)
    expect_session_refusal(cellucid_read_session(path), case[[2L]], info = case[[2L]])
  }
})

test_that("the damaged sessions every reader refuses are refused by the code of the rule each breaks", {
  # The web app's corpus: each case the golden session changed in one way,
  # refused by the same code by the web app, cellucid-python and this package.
  expect_shared_file("tests/testthat/fixtures/session_refusal_conformance.json", "tests/fixtures/session-refusal-conformance.json")
  bytes <- golden_bytes()
  file <- session_unframe(bytes)
  # The corpus names a chunk by its kind and its place among those of it, and a computed result by an element it
  # writes: here, its position in the golden session.
  kinds <- vapply(file$manifest$chunks, function(chunk) chunk$kind, "")
  text <- paste(readLines(test_path("fixtures", "session_refusal_conformance.json"), encoding = "UTF-8"), collapse = "\n")
  text <- gsub("{end}", length(kinds), text, fixed = TRUE)
  for (kind in unique(kinds)) {
    at <- which(kinds == kind) - 1L
    for (place in seq_along(at)) text <- gsub(sprintf("{%s:%d}", kind, place - 1L), at[[place]], text, fixed = TRUE)
  }
  results <- file$manifest$computed$results
  for (at in seq_along(results)) for (element in results[[at]]$elements) {
    text <- gsub(sprintf("{result:%s/%s}", element$slot, element$key), at - 1L, text, fixed = TRUE)
  }
  corpus <- jsonlite::fromJSON(text, simplifyVector = FALSE)
  # The web app's name of the golden session, which this package's fixtures hold as history_golden.
  expect_identical(corpus$session, "history-golden.cellucid-session")
  signature <- bytes[seq_along(cellucid:::.session_magic)]
  path <- tempfile(fileext = ".cellucid-session")
  for (case in corpus$cases) {
    damaged <- if (!is.null(case$signature)) {
      c(charToRaw(case$signature), bytes[-seq_along(signature)])
    } else if (!is.null(case$append)) {
      c(bytes, as.raw(unlist(case$append)))
    } else if (!is.null(case$truncate)) {
      bytes[seq_len(length(bytes) - case$truncate)]
    } else {
      text <- if (!is.null(case$manifestText)) case$manifestText else
        cellucid:::.js_json(json_patch(file$manifest, if (is.null(case$manifest)) list() else case$manifest))
      order <- unlist(json_patch(as.list(seq_along(file$chunks) - 1L), if (is.null(case$chunks)) list() else case$chunks)) + 1L
      session_framed(signature, charToRaw(enc2utf8(text)), file$chunks[order])
    }
    writeBin(damaged, path)
    expect_session_refusal(cellucid_read_session(path), case$code, info = case$name)
  }
})

test_that("a file from a newer Cellucid is newer, never damaged", {
  newer <- rewritten(manifest_edit(function(m) {
    m$app$version <- "99.0.0"
    # A field this package's model does not know (a newer web app's).
    m$histories[[1L]]$colour <- "teal"
    m
  }))
  package <- as.character(utils::packageVersion("cellucid"))
  refused <- expect_session_refusal(cellucid_read_session(newer), "session-newer")
  expect_identical(conditionMessage(refused), paste0(
    "This session was written by a newer Cellucid (99.0.0) than this package reads (", package,
    "); update the Cellucid package to read it."
  ))
  # A newer file this package reads is read.
  fine <- rewritten(manifest_edit(function(m) {
    m$app$version <- "99.0.0"
    m
  }))
  expect_identical(cellucid_read_session(fine)$app$version, "99.0.0")
  # The same unknown field from this version or an older one is damage.
  older <- rewritten(manifest_edit(function(m) {
    m$app$version <- "0.9.0"
    m$histories[[1L]]$colour <- "teal"
    m
  }))
  expect_session_refusal(cellucid_read_session(older), "record-keys")
})

test_that("a value nested past what R follows is refused in a sentence, as cellucid-python refuses it", {
  # One eager value replaced by lists nested 5000 deep, written as text: JSON
  # jsonlite reads, deeper than R's expression stack follows (before: R's
  # own "evaluation nested too deeply" error).
  skip_if(getRversion() < "4.4.0", "R names a stack overflow's class from 4.4.0 on")
  deep <- rewritten(function(file) {
    at <- which(vapply(file$manifest$chunks, function(entry) entry$kind, "") == "values")[[1L]]
    meta <- file$manifest$chunks[[at]]
    values <- jsonlite::parse_json(text_of(session_payload(meta, file$chunks[[at]])), simplifyVector = FALSE)
    values[[1L]] <- "DEEP"
    text <- sub("\"DEEP\"", paste0(strrep("[", 5000L), strrep("]", 5000L)), cellucid:::.js_json(values), fixed = TRUE)
    stored <- session_store(meta[setdiff(names(meta), c("codec", "storedBytes", "uncompressedBytes"))], charToRaw(text))
    file$manifest$chunks[[at]] <- stored$meta
    file$chunks[[at]] <- stored$bytes
    file
  })
  refused <- expect_session_refusal(cellucid_read_session(deep), "session-too-deep")
  expect_identical(conditionMessage(refused), cellucid:::.session_too_deep_message)
})

test_that("another format is refused with the web app's sentence", {
  other_format <- function(version) {
    paste0(
      "This is a Cellucid session file of format ", version, ", and this version of Cellucid reads session format 5. ",
      "It was not opened. Open it in the version of Cellucid that saved it."
    )
  }
  sentences <- list(
    "CELLUCID_SESSION/4\n" = other_format(4),
    "CELLUCID_SESSION/6\n" = other_format(6),
    "CELLUCID_SESSION/0\n" = "This file is not a Cellucid session file of format 5 (it does not start with CELLUCID_SESSION/5).",
    "PK\003\004 not a session at all" = "This file is not a Cellucid session file of format 5 (it does not start with CELLUCID_SESSION/5)."
  )
  codes <- c("bundle-other-format", "bundle-other-format", "bundle-signature", "bundle-signature")
  for (at in seq_along(sentences)) {
    path <- tempfile(fileext = ".cellucid-session")
    writeBin(c(charToRaw(names(sentences)[[at]]), as.raw(c(0x10, 0, 0, 0)), charToRaw("{}"), raw(64)), path)
    refused <- expect_session_refusal(cellucid_read_session(path), codes[[at]])
    expect_identical(conditionMessage(refused), sentences[[at]])
    refused <- expect_session_refusal(cellucid_apply_session(data.frame(), path), codes[[at]])
    expect_identical(conditionMessage(refused), sentences[[at]])
  }
  expect_session_refusal(cellucid_read_session(tempfile()), "session-file-missing")
})

# =============================================================================
# cellucid_pull() of a session file, and a session from a viewer
# =============================================================================

test_that("pulling a session file writes the state it shows", {
  skip_without_sce()
  out <- cellucid_pull(golden_sce(), golden_path(), return_summary = TRUE)
  expect_setequal(names(out$summary$columns), c("cellucid_highlight__QC__Doublets", "score", "cell_type (merged)"))
  # A pull writes results; renaming the object's own columns is apply's.
  expect_identical(levels(out$data$cell_type), c("B cell", "T cell", "NK cell"))
  expect_identical(names(out$summary$gene_sets), "T cell markers")
  record <- S4Vectors::metadata(out$data)$cellucid$pulled$cellucid_highlight__QC__Doublets
  expect_identical(c(record$kind, record$id, record$pulled_from), c("highlight", "highlight_1", "history_golden.cellucid-session"))
  again <- cellucid_pull(out$data, golden_path(), return_summary = TRUE)
  expect_setequal(names(again$summary$columns), names(out$summary$columns))
  expect_round_trip_refusal(cellucid_pull(golden_sce()[, 600:1], golden_path()), "apply-other-cell-order")
})

test_that("a session requested from a viewer is collected, then applied", {
  skip_without_sce()
  viewer <- test_viewer(golden_sce(), dataset_id = "history_golden", dataset_name = "History golden")
  client <- ws_welcomed(viewer)
  request <- cellucid_request_session(viewer)
  command <- ws_receive(client)$json
  expect_identical(command$type, "requestSessionBundle")
  header <- charToRaw(paste0("{\"type\":\"session_bundle\",\"requestId\":\"", command$requestId, "\"}"))
  ws_send_binary(client, c(cellucid:::.encode_uint32(length(header)), header, golden_bytes()))
  plan <- cellucid_apply_session(golden_sce(), request, timeout = patience)
  expect_true("score" %in% plan$rows$name)
  expect_round_trip_refusal(cellucid_apply_session(golden_sce(), viewer), "apply-request-type")
  ws_close(client)
})

test_that("a session file pulled again replaces the columns of the pull before, and brings only what is asked for", {
  skip_without_sce()
  object <- golden_sce()
  pulled <- cellucid_pull(object, golden_path(), highlight_prefix = "hl_")
  again <- cellucid_pull(pulled, golden_path(), highlight_prefix = "hl_")
  expect_identical(names(SummarizedExperiment::colData(again)), names(SummarizedExperiment::colData(pulled)))
  fields_only <- cellucid_pull(object, golden_path(), highlights = FALSE, return_summary = TRUE)
  expect_setequal(names(fields_only$summary$columns), c("score", "cell_type (merged)"))
})
