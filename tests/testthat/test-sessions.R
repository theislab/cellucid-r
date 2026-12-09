# Session format 4 in R: the golden history read exactly, and
# applied -- cellucid-python's tests/test_sessions.py, case for case.
#
# The shared golden fixture (fixtures/history_golden, written by the web
# repository's scripts/generate-history-golden.mjs with the history model's
# own constructors; its home is the web repository's tests/fixtures/, and
# cellucid-python and cellucid-r each hold a copy the tests compare with it
# byte for byte) holds every kind of record the model has: trackers (a replay,
# one removed, one paused), branches (a nested fork, a locked and an archived
# one), turns (a notebook's, an agent's with its summary), a group, a squashed
# step of what changed while recording was paused, notes, a bookmark, a deleted
# step and its journal entry, a flagged step, a stale result, each step's
# parameters version. history_golden.expected.json says what reading it must give, and
# the apply plans of a sequence of applies on one object: these tests compare
# field by field. Synthesized files (helper-session-files.R) test every other
# rule: what the share left out, damaged and newer files, and each apply rule
# on its own.

golden_path <- function(name = "history_golden.cellucid-session") testthat::test_path("fixtures", "history_golden", name)
golden_expected <- function() jsonlite::read_json(golden_path("history_golden.expected.json"), simplifyVector = FALSE)
# The golden session's SHA-256, which names the file in a session, a plan and an apply record.
golden_sha256 <- function() cellucid_file_sha256(golden_path())
golden <- function() cellucid_read_session(golden_path())
# The chunk kinds in the order the web app's writer puts them, as the golden holds them.
golden_kind_order <- function() session_kind_order(session_unframe(readBin(golden_path(), "raw", file.size(golden_path())))$manifest)

# The dataset the golden session was saved on, as expected.json describes it:
# a SingleCellExperiment of its counts (X, cells by genes, as genes by
# cells), its var (rowData) and its obs; its reducedDim umap is obsm X_umap.
golden_sce <- function(dataset = golden_expected()$dataset) {
  cells <- unlist(dataset$obs_names)
  obs <- S4Vectors::DataFrame(row.names = cells)
  for (name in names(dataset$obs)) {
    column <- dataset$obs[[name]]
    categories <- unlist(column$categories)
    obs[[name]] <- factor(categories[unlist(column$codes) + 1L], levels = categories)
  }
  object <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = golden_counts(dataset$X, unlist(dataset$var_names), cells)), colData = obs)
  for (name in names(dataset$var)) SummarizedExperiment::rowData(object)[[name]] <- unlist(dataset$var[[name]])
  SingleCellExperiment::reducedDim(object, "umap") <- golden_umap(dataset)
  object
}

# A CSR matrix of cells by genes (expected.json's X) as a genes by cells dgCMatrix.
golden_counts <- function(x, genes, cells) {
  Matrix::sparseMatrix(i = as.integer(unlist(x$indices)) + 1L, p = as.integer(unlist(x$indptr)), x = as.double(unlist(x$data)),
                       dims = c(length(genes), length(cells)), dimnames = list(genes, cells))
}

golden_umap <- function(dataset) do.call(rbind, lapply(dataset$obsm$X_umap, function(row) as.double(unlist(row))))

# A plan's rows as the shared expected plans write them.
plan_rows <- function(plan) {
  rows <- plan$rows
  lapply(seq_len(nrow(rows)), function(at) list(
    kind = rows$kind[[at]], domain = rows$domain[[at]], name = rows$name[[at]],
    column = if (is.na(rows$column[[at]])) NULL else rows$column[[at]], from = as.list(rows$from[[at]]),
    cells = if (is.na(rows$cells[[at]])) NULL else rows$cells[[at]], status = rows$status[[at]],
    note = if (is.na(rows$note[[at]])) NULL else rows$note[[at]]
  ))
}

# A uns['rank_genes_groups'] record of expected.json (record arrays, data
# frames) as R holds one: a data frame a record array, one column a group;
# pts by gene.
expected_rank_genes_groups <- function(record) {
  frame <- function(columns, names, row_names = NULL) {
    out <- data.frame(stats::setNames(lapply(columns, function(column) unlist(column$values)), names), check.names = FALSE)
    if (!is.null(row_names)) rownames(out) <- row_names
    out
  }
  out <- list(params = record$params)
  for (field in c("names", "scores", "logfoldchanges", "pvals", "pvals_adj")) {
    fields <- record[[field]][["$records"]]$fields
    out[[field]] <- frame(fields, vapply(fields, function(item) item$name, ""))
  }
  for (field in intersect(c("pts", "pts_rest"), names(record))) {
    columns <- record[[field]][["$frame"]]$columns
    out[[field]] <- frame(columns, vapply(columns, function(item) item$name, ""), unlist(record[[field]][["$frame"]]$index))
  }
  out
}

# The object holds each Marker genes result of the golden's applies as scanpy keeps it (`record(key)` reads one).
expect_golden_analyses <- function(record) {
  for (key in names(golden_expected()$apply$analyses)) {
    expect_equal(record(key), expected_rank_genes_groups(golden_expected()$apply$analyses[[key]]), tolerance = 0, info = key)
  }
}

as_json_value <- function(value) jsonlite::parse_json(jsonlite::toJSON(value, auto_unbox = TRUE, null = "null", digits = NA),
                                                       simplifyVector = FALSE)

# =============================================================================
# The golden fixture, read
# =============================================================================

test_that("the golden files are the web app's, byte for byte", {
  golden_files <- c(
    "history_golden.cellucid-session" = "history-golden.cellucid-session",
    "history_golden.expected.json" = "history-golden.expected.json",
    "history_golden_state.cellucid-session" = "history-golden-state.cellucid-session"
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

test_that("the web app's current state only reads as one state", {
  # Share > Current state only: one tracker of the opening and one squashed step, nobody named, no time, no note.
  state <- cellucid_read_session(golden_path("history_golden_state.cellucid-session"))
  expect_identical(list(state$scope$content, state$scope$times, state$scope$notes, state$scope$chats), list("state", "none", FALSE, FALSE))
  expect_identical(state$created_at, "1970-01-01T00:00:00.000Z")
  expect_length(state$trackers, 1L)
  tracker <- cellucid_tracker(state)
  expect_null(tracker$created_at)
  expect_length(tracker$steps, 2L)
  root <- tracker$steps[[1L]]
  shared <- tracker$steps[[2L]]
  expect_identical(list(root$kind, root$by$origin, shared$kind, shared$squashed$cause, shared$by$origin),
                   list("root", "startup", "squashed", "share", "user"))
  expect_identical(tracker$head_id, shared$id)
  # What the golden shows, value for value; a user field's creation time is left out as every time is.
  session <- golden()
  was_tracker <- cellucid_tracker(session)
  shown <- cellucid:::.history_hashes(tracker, shared$id)
  was <- cellucid:::.history_hashes(was_tracker, was_tracker$head_id)
  expect_setequal(names(shown), names(was))
  for (domain in setdiff(names(shown), c("field-overlays", "analysis"))) expect_identical(shown[[domain]], was[[domain]], info = domain)
  fields <- cellucid_step_state(tracker, shared$id)[["field-overlays"]]$userFields
  expect_true(all(vapply(fields, function(field) is.null(field$createdAt), TRUE)))
  # An analysis result's time is in its encoded payload: the two are the same result once decoded, its time left out.
  docked <- function(value) {
    result <- value$docked$modes$genesPanel$result
    value$docked$modes$genesPanel$result <- NULL
    result$payload <- cellucid:::.read_result_envelope(result, "markers")
    list(value = value, result = result)
  }
  now <- docked(cellucid_step_state(tracker, shared$id)$analysis)
  before <- docked(cellucid_step_state(was_tracker, was_tracker$head_id)$analysis)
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
  expect_identical(unlist(session$scope$trackers), unlist(expected$scope$trackers))
  expect_identical(as_json_value(lapply(session$requires, as.list)), expected$requires)
  # Page chrome outside the history (the pressed selection tool): read, never applied.
  expect_identical(session$chrome, expected$chrome)
  expect_identical(session$active_tracker, expected$active_tracker)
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
                                       list(list(id = "t1", name = "Tracker 1", root = session_state(), steps = list()))))
  }
  session <- read_back(fingerprint)
  expect_identical(session$dataset_fingerprint$cellOrder, list(embedding = NULL, dimension = NULL, digest = "ea48ecd4fb41d8e9"))
  expect_length(session$dataset_fingerprint$dataMapping$embeddings$enabled, 0L)
  for (half in list(list(embedding = NULL, dimension = 2L), list(embedding = list(key = "X_umap", columns = list(0L, 1L)), dimension = NULL))) {
    fingerprint$cellOrder <- c(half, list(digest = "ea48ecd4fb41d8e9"))
    expect_error(read_back(fingerprint), "cellOrder.embedding and dimension must both be null")
  }
})

test_that("every tracker reads as expected", {
  session <- golden()
  for (expected in golden_expected()$trackers) {
    tracker <- cellucid_tracker(session, expected$id)
    expect_s3_class(tracker, "cellucid_tracker")
    expect_identical(list(tracker$id, tracker$name, !is.null(tracker$removed), tracker$start$kind),
                     list(expected$id, expected$name, expected$removed, expected$start))
    expect_identical(c(tracker$head_id, tracker$active_branch, tracker$main_branch),
                     c(expected$head, expected$active_branch, expected$main_branch))
    paused <- tracker$paused
    expect_identical(as_json_value(if (is.null(paused)) NULL else list(at = paused$at, origins = lapply(paused$by, function(by) by$origin),
                                                                           draft = paused$draft)),
                     expected$paused, info = expected$name)
    groups <- cellucid_groups(tracker)
    expect_identical(
      as_json_value(lapply(seq_len(nrow(groups)), function(at) list(
        id = groups$id[[at]], name = groups$name[[at]], branch = groups$branch[[at]], first = groups$first[[at]],
        last = groups$last[[at]], steps = as.list(cellucid_group(tracker, groups$id[[at]])$steps), n_notes = groups$n_notes[[at]]
      ))),
      expected$groups, info = expected$name
    )
    squashed <- Filter(function(step) identical(step$kind, "squashed"), tracker$steps)
    expect_identical(
      as_json_value(lapply(squashed, function(step) list(
        step = step$id, cause = step$squashed$cause, count = step$squashed$count,
        origins = lapply(step$squashed$by, function(by) by$origin), touches = step$touches,
        carried = list(notes = step$squashed$carried$notes, bookmarks = step$squashed$carried$bookmarks)
      ))),
      expected$squashed, info = expected$name
    )
    branches <- cellucid_branches(tracker)
    steps <- cellucid_steps(tracker)
    got <- lapply(seq_len(nrow(branches)), function(at) list(
      id = branches$id[[at]], name = branches$name[[at]], base = if (is.na(branches$base[[at]])) NULL else branches$base[[at]],
      tip = branches$tip[[at]], main = branches$main[[at]], locked = branches$locked[[at]], archived = branches$archived[[at]],
      n_notes = branches$n_notes[[at]], path = as.list(cellucid_steps(tracker, branches$id[[at]])$id),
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
    turns <- cellucid_turns(tracker)
    expect_identical(
      as_json_value(lapply(seq_len(nrow(turns)), function(at) list(
        id = turns$id[[at]], label = turns$label[[at]], origin = turns$origin[[at]], branch = turns$branch[[at]],
        steps = as.list(steps$id[!is.na(steps$turn) & steps$turn == turns$id[[at]]]),
        summary = if (is.na(turns$summary[[at]])) NULL else turns$summary[[at]]
      ))),
      expected$turns
    )
    notes <- cellucid_notes(tracker)
    expect_identical(names(notes), cellucid:::.history_note_columns)
    expect_identical(
      as_json_value(lapply(seq_len(nrow(notes)), function(at) list(
        id = notes$id[[at]], on = stats::setNames(list(notes$target[[at]]), notes$on[[at]]), text = notes$text[[at]],
        origin = notes$origin[[at]]
      ))),
      expected$notes
    )
    journal <- cellucid_journal(tracker)
    expect_identical(
      as_json_value(lapply(seq_len(nrow(journal)), function(at) list(id = journal$id[[at]], op = journal$op[[at]],
                                                                    label = journal$label[[at]], purged = journal$purged[[at]]))),
      expected$journal
    )
    stale <- lapply(cellucid_stale(tracker), function(entry) {
      list(step = entry$step, cause = entry$cause, inputs = as.list(entry$inputs), reasons = as.list(entry$reasons))
    })
    expect_identical(as_json_value(stale), expected$stale)
    expect_identical(as_json_value(lapply(cellucid_conversations(session, tracker), function(entry) entry$conversation)),
                     expected$conversations)
    # The figures' pictures the file carries, as the web app wrote them.
    pictures <- do.call(c, lapply(cellucid_conversations(session, tracker), function(entry) {
      lapply(names(entry$figures), function(figure) {
        picture <- entry$figures[[figure]]
        list(conversation = entry$conversation, figure = figure, mime_type = picture$mime_type, bytes = length(picture$bytes),
             bytes_sha256 = cellucid:::.native_sha256(picture$bytes))
      })
    }))
    expect_identical(as_json_value(if (is.null(pictures)) list() else pictures), expected$figures)
  }
  expect_identical(cellucid_trackers(session)$name, c("Annotation", "Annotation (replay)", "Annotation"))
  expect_output(print(cellucid_tracker(session)), "Annotation")
})

test_that("a step is out of date as the web app read it when it wrote the file", {
  # The removed tracker: a column "gate" pushed, its "out" cells hidden, the T cells shown highlighted (s4), a
  # category of cell_type renamed (s5), the gate's values pushed again (s6). Compared by what decides the
  # highlight's cells, the rename changes nothing; the gate's new values do, from s6.
  session <- golden()
  tracker <- cellucid_tracker(session, golden_expected()$trackers[[3L]]$id)
  expect_identical(tracker$head_id, "s6")
  reasons <- "Fields and labels changed at step 6 (\"Added the categorical column gate\")."
  expect_identical(cellucid_stale(tracker), list(list(step = "s4", cause = "s6", inputs = "field-overlays", reasons = reasons)))
  steps <- cellucid_steps(tracker)
  expect_identical(steps$stale, steps$id == "s4")
  expect_identical(cellucid_step(tracker, "s5")$type, "category.rename")
  # The session holds it as the web app wrote it: each input with its own cause.
  held <- session$stale
  expect_identical(length(held), 1L)
  expect_identical(list(held[[1L]]$tracker, held[[1L]]$step, held[[1L]]$cause), list(tracker$id, "s4", "s6"))
  expect_identical(lapply(held[[1L]]$inputs, function(item) list(item$input, item$cause, item$during)), list(list("field-overlays", "s6", FALSE)))
  # The active tracker's Marker genes run, grouped by cell_type whose merge made a column of its own: up to date.
  expect_false(cellucid_steps(cellucid_tracker(session))$stale[cellucid_steps(cellucid_tracker(session))$id == "s4"])
})

test_that("the state at a step is the one written", {
  session <- golden()
  expected <- golden_expected()
  for (state in expected$states) {
    tracker <- cellucid_tracker(session, state$tracker)
    expect_identical(as.list(cellucid:::.history_hashes(tracker, state$step)), state$values)
    expect_setequal(names(cellucid_step_state(tracker, state$step)), names(state$values))
  }
  head <- cellucid_step_state(cellucid_tracker(session), "s13")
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
    a <- cellucid_tracker(session, entry$a$tracker)
    b <- cellucid_tracker(session, entry$b$tracker)
    diff <- cellucid_step_diff(a, entry$a$step, entry$b$step, other = b)
    expect_identical(names(diff), c("domain", "name", "line"))
    expect_identical(as_json_value(lapply(seq_len(nrow(diff)), function(at) as.list(diff[at, ]))), entry$rows)
    expect_identical(is.null(attr(diff, "common")), !identical(entry$a$tracker, entry$b$tracker))
  }
  tracker <- cellucid_tracker(session)
  expect_identical(attr(cellucid_step_diff(tracker, "s5", "s13"), "common"), "s5")
  expect_identical(attr(cellucid_step_diff(tracker, "s13", "s9"), "common"), "s2")
})

test_that("the methods paragraph and pseudocode are the web app's words", {
  session <- golden()
  expected <- golden_expected()
  for (entry in expected$methods) expect_identical(cellucid_methods(cellucid_tracker(session, entry$tracker), entry$branch), entry$text)
  for (entry in expected$pseudocode) expect_identical(cellucid_pseudocode(cellucid_tracker(session, entry$tracker), entry$branch), entry$text)
  # Main when no branch is named.
  expect_identical(cellucid_methods(cellucid_tracker(session)), expected$methods[[1L]]$text)
})

test_that("records are found by name or id and refused naming the others", {
  session <- golden()
  ids <- vapply(golden_expected()$trackers, function(tracker) tracker$id, "")
  # The removed tracker shares the active one's name: names are among the trackers not removed.
  expect_identical(cellucid_tracker(session, "Annotation")$id, ids[[1L]])
  expect_identical(cellucid_tracker(session, " annotation ")$id, ids[[1L]])
  expect_false(is.null(cellucid_tracker(session, ids[[3L]])$removed))
  expect_error(cellucid_tracker(session, "Nothing"),
               'There is no tracker "Nothing"; the trackers are "Annotation" and "Annotation (replay)".', fixed = TRUE)
  tracker <- cellucid_tracker(session)
  expect_identical(cellucid_branch(tracker, "without SCORE")$id, "b1")
  expect_identical(cellucid_branch(tracker, "b2")$name, "Clusters")
  expect_identical(cellucid_branch(tracker)$id, tracker$active_branch)
  # Every branch named, in the tracker's order, as the expected reading lists them.
  names <- paste0('"', vapply(golden_expected()$trackers[[1L]]$branches, function(branch) branch$name, ""), '"')
  expect_identical(utils::head(names, 2L), c('"Main"', '"Without score"'))
  expect_error(cellucid_branch(tracker, "Gone"),
               paste0('There is no branch "Gone"; the branches are ', paste(utils::head(names, -1L), collapse = ", "), " and ",
                      utils::tail(names, 1L), "."), fixed = TRUE)
  expect_error(cellucid_step(tracker, "s11"),
               'There is no step "s11" in the tracker "Annotation"; cellucid_steps(tracker) lists its steps.', fixed = TRUE)
})

test_that("steps carry every field of the model", {
  session <- golden()
  tracker <- cellucid_tracker(session)
  agent <- cellucid_step(tracker, "s5")
  expect_identical(agent$by[c("origin", "agent", "model", "turn")],
                   list(origin = "agent", agent = "Claude", model = "claude-sonnet-4-6", turn = "claude-1"))
  expect_identical(agent$bookmark, "Markers saved")
  expect_identical(vapply(agent$notes, function(note) note$text, ""), "Top hits match the paper.")
  expect_identical(list(agent$kind, agent$v, agent$group, agent$squashed), list("action", 1L, NULL, NULL))
  expect_false(any(c("picture", "picture_png") %in% names(agent)))
  expect_false(exists("cellucid_step_picture", envir = asNamespace("cellucid")))
  expect_identical(list(cellucid_step(tracker, "s0")$kind, cellucid_step(tracker, "s0")$v), list("root", NULL))
  # The notebook's whole turn, grouped.
  qc <- cellucid_group(tracker, "qc")
  expect_identical(list(qc$id, qc$name, qc$steps), list("g0", "QC", c("s2", "s3")))
  expect_identical(cellucid_group(tracker, "g0")$name, "QC")
  expect_identical(vapply(qc$notes, function(note) note$text, ""), "Doublets marked and the score pushed from the notebook.")
  expect_identical(cellucid_step(tracker, "s2")$group, "g0")
  expect_error(cellucid_group(tracker, "Clustering"), 'There is no group "Clustering"; the groups are "QC" and "Run an analysis".', fixed = TRUE)
  # What changed while recording was paused: one squashed step with no action of its own.
  paused <- cellucid_step(tracker, "s14")
  expect_identical(list(paused$kind, paused$type, paused$params, paused$v, paused$code), list("squashed", NULL, NULL, NULL, NULL))
  expect_identical(list(paused$squashed$cause, paused$squashed$count, vapply(paused$squashed$by, function(by) by$origin, "")),
                   list("paused", NULL, c("user", "host")))
  expect_identical(paused$label, "While paused: Colors, Settings")
  expect_identical(cellucid_step_state(tracker, "s14")$settings$controls$`point-size`$value, 5L)
  paused_tracker <- cellucid_tracker(session, "Annotation (replay)")$paused
  expect_identical(list(vapply(paused_tracker$by, function(by) by$origin, ""), paused_tracker$draft), list("user", NULL))
  expect_false(is.na(cellucid_trackers(session)$paused_at[[2L]]))
  expect_false(cellucid_trackers(session)$recording[[2L]])
  # A squash in mid-branch keeps the last replaced step's id; what the replaced steps carried is kept.
  tidied <- cellucid_step(tracker, "s16")
  expect_identical(list(tidied$kind, tidied$squashed$cause, tidied$squashed$count), list("squashed", "steps", 2L))
  expect_identical(unlist(tidied$squashed$carried$bookmarks), "Before tidying")
  expect_length(tidied$squashed$carried$notes, 1L)
  expect_identical(cellucid_step(tracker, "s17")$parent, "s16")
  expect_identical(cellucid_branch(tracker, "Tidy fork")$base, "s16")
  expect_error(cellucid_step(tracker, "s15"), "There is no step")
  expect_setequal(names(cellucid_step(tracker, "s4")$reads), c("cells", "mapping", "expression", "field-overlays", "views", "filters", "visibility", "highlights", "computed"))
  camera <- cellucid_step(tracker, "s10")
  expect_identical(list(camera$merged, camera$until - camera$at, camera$ms, camera$coalesce_key), list(3L, 2000, NULL, "camera:View 1"))
  flagged <- cellucid_step(tracker, "s12")
  expect_identical(flagged$status, "unapplicable")
  expect_identical(flagged$before, flagged$after)
  expect_identical(flagged$reason, 'There is no highlight "Gate" on page "QC"; its highlights are "Doublets".')
  replay <- cellucid_tracker(session, "Annotation (replay)")
  expect_identical(cellucid_step(replay, "s1")$replay_of[c("tracker", "step")], list(tracker = tracker$id, step = "s1"))
  expect_identical(replay$start$from$branch$name, "Main")
  expect_identical(vapply(replay$start$report, function(entry) entry$outcome, ""), c("applied", "applied", "unmatched"))
  expect_identical(replay$start$mapping$genes[[1L]]$from, "Cd3e")
  expect_identical(cellucid_journal(tracker)$op,
                   c("note.add", "bookmark.set", "group.create", "branch.lock", "branch.archive", "step.delete", "squash"))
  grouped <- tracker$journal[[3L]]$after
  # A group edit records which steps the group held (memberships), never the steps.
  expect_identical(vapply(grouped$groups, function(group) group$name, ""), "QC")
  expect_length(grouped$steps, 0L)
  expect_identical(grouped$memberships, list(list(group = "g0", from = "s2", to = "s3")))
  expect_identical(vapply(tracker$journal[[6L]]$before$steps, function(step) step$id, ""), c("s6", "s11", "s12"))
})

# =============================================================================
# Applying the golden fixture: the shared plans
# =============================================================================

test_that("the apply sequence gives the shared plans", {
  skip_without_sce()
  session <- golden()
  expected <- golden_expected()
  object <- golden_sce()
  expect_identical(cellucid:::.apply_cell_order_digest(SingleCellExperiment::reducedDim(object, "umap")),
                   expected$dataset$cell_order_digest)
  first <- NULL
  for (entry in expected$apply$sequence) {
    plan <- cellucid_apply_session(object, session, tracker = entry$tracker, branch = entry$branch, step = entry$step, overwrite = entry$overwrite)
    expect_s3_class(plan, "cellucid_apply_plan")
    expect_identical(list(plan$tracker, plan$branch, plan$step), unname(entry$expect))
    expect_identical(plan$session_sha256, golden_sha256())
    expect_identical(as_json_value(lapply(plan$requires, as.list)), entry$requires)
    expect_identical(as_json_value(plan_rows(plan)), entry$rows, info = entry$name)
    expect_identical(names(plan$rows), c("kind", "domain", "name", "column", "from", "cells", "status", "note"))
    object <- cellucid_apply_plan(plan)
    report <- attr(object, "cellucid_apply_report")
    expect_identical(report$applied, entry$applied, info = entry$name)
    expect_identical(is.null(report$provenance), !entry$applied)
    # The gene sets' columns of the var the mapping reads (rowData), the web app's and cellucid-python's.
    written <- attr(report$plan, "cellucid_context")$writes$var_columns
    expect_identical(lapply(written, function(column) list(name = column$name, values = as.list(column$values))),
                     entry$var_columns, info = entry$name)
    for (column in entry$var_columns) {
      expect_identical(SummarizedExperiment::rowData(object)[[column$name]], unlist(column$values), info = entry$name)
    }
    if (is.null(first)) first <- report
  }
  provenance <- first$provenance
  expect_identical(as_json_value(provenance[setdiff(names(provenance), c("applied_at", "cellucid_version", "package"))]),
                   expected$apply$provenance)
  expect_identical(provenance$package, "r")
  expect_identical(provenance$cellucid_version, as.character(utils::packageVersion("cellucid")))
  expect_match(provenance$applied_at, "^\\d{4}-\\d{2}-\\d{2}T\\d{2}:\\d{2}:\\d{2}\\.\\d{3}Z$")
  # What the object holds now.
  data <- SummarizedExperiment::colData(object)
  expect_identical(levels(data$cell_type), c("B cell", "T cell", "NK"))
  expect_true("cluster" %in% names(data))
  expect_false("leiden" %in% names(data))
  expect_identical(sum(data$cellucid_highlight__QC__Doublets), length(expected$values$doublets))
  expect_identical(sum(data$cellucid_highlight__Types__cell_type_T_cell), length(expected$values$t_cells))
  expect_type(data$score, "double")
  expect_identical(levels(data[["cell_type (merged)"]]), unlist(expected$values$merged$categories))
  gene_set <- S4Vectors::metadata(object)$cellucid$gene_sets[["T cell markers"]]
  expect_identical(list(gene_set$genes, gene_set$origin), list(c("CD3E", "NKG7"), "session"))
  # The var: the dataset's own column, the gene set's, then the gene columns the branches computed (a table of the genes,
  # a gene trend, is a matrix column of rowData), in the order they were written.
  on_var <- Filter(function(element) element$structure == "varm.table" || startsWith(element$structure, "var."), expected$computed$elements)
  computed_var <- sub("^varm?/", "", names(on_var))
  expect_identical(names(SummarizedExperiment::rowData(object)), c(names(expected$dataset$var), "cellucid_gene_set__T_cell_markers", computed_var))
  records <- cellucid_history_applied(object)
  applied <- Filter(function(entry) isTRUE(entry$applied), expected$apply$sequence)
  expect_identical(lapply(records, function(record) c(record$step, record$branch)),
                   lapply(applied, function(entry) c(entry$expect$step, entry$expect$branch)))
  # The Marker genes results, as scanpy keeps them, and the record of what wrote them.
  expect_golden_analyses(function(key) S4Vectors::metadata(object)[[key]])
  expect_identical(vapply(cellucid:::.apply_analyses_applied(object), function(entry) entry$key, ""), names(expected$apply$analyses))
})

test_that("the golden chains give the shared rows and records", {
  # apply$chains: tips applied one after another to a fresh object. "held": a step that no longer mounts PAGA's result
  # and merges two of its groups takes its elements off the object, by the labeling the record keeps with them.
  # "renamed": every record of the object's cellucid record that names a column names it by its new name, and the
  # computed column renamed is there already the second time. The rows and records are the web app's and Python's.
  skip_without_sce()
  session <- golden()
  chains <- golden_expected()$apply$chains
  expect_identical(vapply(chains, function(chain) chain$name, ""), c("held", "renamed"))
  for (chain in chains) {
    object <- golden_sce()
    if (!is.null(chain$seed)) S4Vectors::metadata(object)$cellucid <- chain$seed
    for (entry in chain$steps) {
      where <- paste0(chain$name, ", ", entry$name)
      plan <- cellucid_apply_session(object, session, tracker = entry$tracker, branch = entry$branch, step = entry$step)
      expect_identical(list(plan$tracker, plan$branch, plan$step), unname(entry$expect), info = where)
      rows <- Filter(function(row) row$kind %in% c("computed", "column-renamed"), plan_rows(plan))
      expect_identical(as_json_value(rows), entry$rows, info = where)
      object <- cellucid_apply_plan(plan)
      expect_identical(attr(object, "cellucid_apply_report")$applied, entry$applied, info = where)
    }
    # Compared as values: a recipe's numbers are JavaScript's shortest round-trip text, which JSON text from R is not.
    expect_identical(lapply(cellucid_computed_applied(object), cellucid:::.computed_record_json), chain$computed, info = chain$name)
    removed <- Filter(function(row) identical(row$status, "remove"), chain$steps[[length(chain$steps)]]$rows)
    for (row in removed) expect_false(sub("^uns/", "", row$name) %in% names(S4Vectors::metadata(object)), info = row$name)
    if (is.null(chain$cellucid)) next
    record <- S4Vectors::metadata(object)$cellucid
    want <- chain$cellucid
    expect_identical(as_json_value(record$defaults$obsKeys), want$defaults$obsKeys)
    expect_identical(as_json_value(record$outlierQuantiles), want$outlierQuantiles)
    expect_identical(as_json_value(record$pulled), want$pulled)
  }
})

test_that("a column renamed is renamed in its totalCounts record", {
  # totalCounts' field names the column of each cell's total: an AnnData's, and a MuData's by modality.
  rename <- c(n_counts = "library_size")
  record <- cellucid:::.apply_rename_column_records(
    list(totalCounts = list(field = "n_counts", over = "all genes"), defaults = list(obsKeys = c("n_counts", "x"))), rename
  )
  expect_identical(record, list(totalCounts = list(field = "library_size", over = "all genes"), defaults = list(obsKeys = c("library_size", "x"))))
  modal <- list(totalCounts = list(rna = list(field = "rna:total_counts", over = "stored genes"), adt = list(field = "nCount_ADT", over = "all genes")))
  expect_identical(cellucid:::.apply_rename_column_records(modal, c(`rna:total_counts` = "rna:depth"))$totalCounts,
                   list(rna = list(field = "rna:depth", over = "stored genes"), adt = list(field = "nCount_ADT", over = "all genes")))
  untouched <- list(totalCounts = list(field = "n_counts", over = "all genes"))
  expect_identical(cellucid:::.apply_rename_column_records(untouched, c(other = "renamed")), untouched)
})

test_that("applying again changes nothing, and dry_run = FALSE applies at once", {
  skip_without_sce()
  object <- cellucid_apply_session(golden_sce(), golden_path(), dry_run = FALSE)
  expect_true(attr(object, "cellucid_apply_report")$applied)
  again <- cellucid_apply_session(object, golden(), dry_run = FALSE)
  report <- attr(again, "cellucid_apply_report")
  expect_false(report$applied)
  expect_null(report$provenance)
  expect_setequal(unique(report$plan$rows$status), c("unchanged", "not-applied"))
  expect_length(cellucid_history_applied(again), 1L)
  expect_output(print(report$plan), "Cellucid apply plan")
})

test_that("keep_session keeps the file to rebuild the history", {
  skip_without_sce()
  object <- cellucid_apply_session(golden_sce(), golden(), dry_run = FALSE, keep_session = TRUE)
  provenance <- attr(object, "cellucid_apply_report")$provenance
  rebuilt <- tempfile(fileext = ".cellucid-session")
  writeBin(jsonlite::base64_dec(provenance$session), rebuilt)
  expect_identical(cellucid_file_sha256(rebuilt), golden_sha256())
  expect_identical(cellucid_steps(cellucid_tracker(cellucid_read_session(rebuilt)))$id, cellucid_steps(cellucid_tracker(golden()))$id)
})

test_that("a column the person made is never replaced", {
  skip_without_sce()
  object <- golden_sce()
  object$score <- as.double(seq_len(ncol(object)) - 1L)
  plan <- cellucid_apply_session(object, golden())
  row <- plan$rows[plan$rows$name == "score", ]
  expect_identical(c(row$status, row$note), c(
    "not-applied", 'The object already has an obs column "score" that Cellucid did not write; it is never replaced.'
  ))
  applied <- cellucid_apply_plan(plan)
  provenance <- attr(applied, "cellucid_apply_report")$provenance
  expect_identical(applied$score, as.double(seq_len(ncol(object)) - 1L))
  expect_false("score" %in% unlist(provenance$columns))
  expect_true(any(vapply(provenance$skipped, function(item) identical(item$kind, "user-field") && identical(item$name, "score"), TRUE)))
})

test_that("a plan refuses an object changed since it was made", {
  skip_without_sce()
  object <- golden_sce()
  plan <- cellucid_apply_session(object, golden())
  context <- attr(plan, "cellucid_context")
  context$data$score <- 1
  attr(plan, "cellucid_context") <- context
  expect_error(cellucid_apply_plan(plan), "The object changed since this plan was made")
})

test_that("the cells must be the session's, in its order", {
  skip_without_sce()
  object <- golden_sce()
  shuffled <- object[, c(2L, 1L, 3:ncol(object))]
  expect_error(cellucid_apply_session(shuffled, golden()),
               "This object's cells are not the cells the session was saved on, in the same order")
  # Other coordinates (an embedding computed again) are other cells too: the digest is over the stored values.
  moved <- object
  SingleCellExperiment::reducedDim(moved, "umap") <- SingleCellExperiment::reducedDim(moved, "umap") + 1
  expect_error(cellucid_apply_session(moved, golden()), "cell-order digest of obsm['X_umap'] (columns 0, 1)", fixed = TRUE)
  # The digest is the web app's, 32-bit words exact: the reference values of
  # the web app's own test of it (session-cell-order-digest-contract.test.mjs),
  # over a zero, a negative zero, a NaN and a value float32 rounds.
  values <- matrix(c(1.5, -2.25, 3, 0, 7, -0, NaN, 1e-30, 5, 0.1, 0.2, 0.3), ncol = 3L, byrow = TRUE)
  digest <- cellucid:::.apply_cell_order_digest
  expect_identical(digest(values), "30502b9d6c160185")
  expect_identical(digest(values, c(0, 1, 2, 3)), "30502b9d6c160185")
  expect_identical(digest(values, c(10, 4, 2, 9)), "3ffd095e4f30cb78")
  expect_identical(digest(matrix(as.vector(t(values))[1:8], ncol = 2L, byrow = TRUE)), "296f85d2505a0788")
  expect_identical(digest(matrix(as.vector(t(values))[1:4], ncol = 1L), c(5, 6, 7, 8)), "ea497757a7c4d82b")
  expect_match(digest(values[, 1L, drop = FALSE], c(7, 2^32 - 1, 0, 1)), "^[0-9a-f]{16}$")
})

test_that("the cell-order digest over the obs names is the web app's, and checks the cells of a session on the names basis", {
  # The shared vectors: each name's hash (an empty name, an ASCII barcode, tails of 1 to 3 bytes, a name that
  # is not ASCII), and the digest of every cell's name and of some cells' at their original positions.
  expected <- golden_expected()$dataset
  vectors <- expected$name_hashes
  expect_identical(cellucid:::.apply_name_hashes(vapply(vectors, function(entry) entry$name, "")),
                   vapply(vectors, function(entry) as.double(entry$hash), 0))
  bases <- Filter(function(entry) identical(entry$basis, "names"), expected$cell_order)
  expect_length(bases, 2L)
  for (entry in bases) {
    expect_identical(cellucid:::.apply_cell_order_name_digest(unlist(entry$names), unlist(entry$positions)), entry$digest)
  }
  # A session saved on no stored embedding names no embedding: the object's cell names are its cells.
  names <- paste0("cell_", 0:5)
  fingerprint <- list(cellOrder = list(embedding = NULL, dimension = NULL, digest = cellucid:::.apply_cell_order_name_digest(names)))
  expect_silent(cellucid:::.apply_check_cell_order(fingerprint, list(cells = names, obsm = list()), NULL))
  kept <- c(1, 4)
  some <- list(cellOrder = list(embedding = NULL, dimension = NULL, digest = cellucid:::.apply_cell_order_name_digest(names[kept + 1], kept)))
  expect_silent(cellucid:::.apply_check_cell_order(some, list(cells = names, obsm = list()), kept))
  # Its cells in another order, or renamed since the file was read (make.unique()), are other cells.
  for (other in list(names[c(2, 1, 3:6)], paste0(names, "-1"))) {
    expect_error(cellucid:::.apply_check_cell_order(fingerprint, list(cells = other, obsm = list()), NULL),
                 "the cell-order digest of its cell names is [0-9a-f]{16}, and the session's is ")
  }
})

test_that("the dataset must be the session's", {
  skip_without_sce()
  object <- golden_sce()
  S4Vectors::metadata(object)$cellucid <- list(id = "another")
  expect_error(cellucid_apply_session(object, golden()), "saved on the dataset 'history_golden', and this object is 'another'")
  expect_error(cellucid_apply_session(golden_sce()[, 1:599], golden()), "saved on 600 cells, and this object has 599")
})

test_that("only what the chosen step uses is required", {
  skip_without_sce()
  object <- golden_sce()
  names(SummarizedExperiment::colData(object))[names(SummarizedExperiment::colData(object)) == "cell_type"] <- "kind"
  # The bookmark colors by cell_type; the head colors by a gene.
  expect_error(cellucid_apply_session(object, golden(), step = "s5"), "The state at step s5 uses the obs column 'cell_type'")
  head <- cellucid_apply_session(object, golden())
  renamed <- head$rows[head$rows$kind == "categories-renamed", ]
  expect_identical(c(renamed$status, renamed$note), c("not-applied", 'The object has no obs column "cell_type".'))
})

test_that("a step off the branch named is refused", {
  skip_without_sce()
  expect_error(cellucid_apply_session(golden_sce(), golden(), branch = "Clusters", step = "s13"),
               'Step s13 is not on the branch "Clusters"', fixed = TRUE)
  plan <- cellucid_apply_session(golden_sce(), golden(), branch = "Clusters", step = "s2")
  expect_identical(c(plan$branch, plan$step), c("b2", "s2"))
})

test_that("the options are exact", {
  skip_without_sce()
  for (option in c("dry_run", "overwrite", "keep_session")) {
    arguments <- list(golden_sce(), golden())
    arguments[[option]] <- 1
    expect_error(do.call(cellucid_apply_session, arguments), option)
  }
  expect_error(cellucid_apply_session(golden_sce(), golden(), step = 3), "step must be one string")
  expect_error(cellucid_apply_session(golden_sce(), golden(), nope = 1), "nope")
  expect_error(cellucid_apply_plan(list()), "plan must be what cellucid_apply_session")
})

test_that("a Seurat object and a data frame are applied to as a SingleCellExperiment is", {
  skip_without_seurat()
  skip_without_sce()
  sce <- golden_sce()
  counts <- SummarizedExperiment::assay(sce, "counts")
  object <- suppressWarnings(SeuratObject::CreateSeuratObject(counts))
  object$cell_type <- sce$cell_type
  object$leiden <- sce$leiden
  umap <- SingleCellExperiment::reducedDim(sce, "umap")
  dimnames(umap) <- list(colnames(object), c("UMAP_1", "UMAP_2"))
  object[["umap"]] <- SeuratObject::CreateDimReducObject(umap, key = "UMAP_", assay = "RNA")
  out <- cellucid_apply_session(object, golden(), dry_run = FALSE)
  meta <- methods::slot(out, "meta.data")
  expect_true(all(c("score", "cell_type (merged)", "cellucid_highlight__QC__Doublets") %in% names(meta)))
  expect_identical(levels(meta$cell_type), c("B cell", "T cell", "NK"))
  expect_identical(cellucid_history_applied(out)[[1L]]$step, "s13")
  expect_identical(methods::slot(out, "misc")$cellucid$history_applied[[1L]]$package, "r")
})

# --- Marker genes results, as scanpy keeps them (R/analysis-codec.R, R/rank-genes-groups.R) ---

# A value of analysis_codec.json as R decodes one: a typed array ({$array, values}) its numbers with
# the type it is carried as, {$undefined: true} the decoder's undefined, a list of numbers a double
# vector, the names of the numbers JSON cannot hold those numbers.
codec_value <- function(value) {
  special <- c(`NaN` = NaN, Infinity = Inf, `-Infinity` = -Inf, `-0` = -0)
  number <- function(item) if (is.character(item)) special[[item]] else as.double(item)
  if (.is_codec_name(value)) return(special[[value]])
  if (!is.list(value)) return(value)
  if (isTRUE(value[["$undefined"]])) return(cellucid:::.codec_undefined)
  if (codec_text(value[["$array"]])) {
    values <- vapply(value$values, number, 0)
    type <- c(int8 = "Int8Array", uint8 = "Uint8Array", int16 = "Int16Array", uint16 = "Uint16Array", int32 = "Int32Array",
              uint32 = "Uint32Array", float32 = "Float32Array", float64 = "Float64Array")[[value[["$array"]]]]
    return(structure(values, cellucid_array = type))
  }
  if (is.null(names(value)) && length(value) > 0L && all(vapply(value, function(item) is.numeric(item) || .is_codec_name(item), TRUE))) {
    return(vapply(value, number, 0))
  }
  lapply(value, codec_value)
}
.is_codec_name <- function(item) is.character(item) && length(item) == 1L && item %in% c("NaN", "Infinity", "-Infinity", "-0")
codec_text <- function(value) is.character(value) && length(value) == 1L && !is.na(value)

# The same value with every typed array's numbers as doubles and its type kept, every string list a
# list: what the comparison of a decoded value and codec_value() looks at.
codec_plain <- function(value) {
  if (is.null(value) || inherits(value, "cellucid_undefined")) return(value)
  type <- attr(value, "cellucid_array", exact = TRUE)
  # The fixture names a Uint8ClampedArray's values as uint8, the type they are carried in.
  if (identical(type, "Uint8ClampedArray")) type <- "Uint8Array"
  if (!is.null(type)) return(list(type = type, values = as.double(value), negative_zero = 1 / as.double(value) < 0))
  if (is.list(value)) return(lapply(value, codec_plain))
  if (is.character(value) && length(value) != 1L) return(as.list(value))
  if (is.numeric(value)) return(list(values = as.double(value), negative_zero = 1 / as.double(value) < 0))
  value
}

test_that("an analysis result decodes as the web app encoded it", {
  expect_shared_file("tests/testthat/fixtures/analysis_codec.json", "tests/fixtures/analysis-codec.json")
  cases <- jsonlite::read_json(testthat::test_path("fixtures", "analysis_codec.json"), simplifyVector = FALSE)$cases
  # The encoded values as a session holds them: each array a typed array.
  as_session <- function(node) {
    if (!is.list(node)) return(node)
    if (codec_text(node[["$array"]])) return(codec_value(node))
    out <- lapply(node, as_session)
    if (length(out) == 0L && !is.null(names(node))) names(out) <- character()
    out
  }
  for (case in cases) {
    decoded <- cellucid:::.decode_analysis_result(as_session(case$encoded), case$name)
    expect_identical(codec_plain(decoded), codec_plain(codec_value(case$value)), info = case$name)
  }
  # A malformed node is refused naming where it is.
  expect_error(cellucid:::.decode_analysis_result(list(`$` = "ref", id = 3L), "result"), "result refers to a value not yet decoded", fixed = TRUE)
  expect_error(cellucid:::.decode_analysis_result(list(`$` = "typed", type = "Int8Array", values = structure(c(1L, 300L), cellucid_array = "Int32Array")), "result"),
               "result holds a value outside Int8Array", fixed = TRUE)
  expect_error(cellucid:::.decode_analysis_result(list(`$` = "labels", labels = list("a"), codes = structure(c(0L, 1L), cellucid_array = "Uint8Array")), "result"),
               "result code 1 has no label", fixed = TRUE)
})

test_that("a Marker genes result is written under the next key the object does not hold of its own", {
  skip_without_sce()
  object <- golden_sce()
  S4Vectors::metadata(object)$rank_genes_groups <- list(mine = TRUE)
  applied <- cellucid_apply_session(object, golden(), dry_run = FALSE)
  rows <- attr(applied, "cellucid_apply_report")$plan$rows
  rows <- rows[rows$kind == "analysis-result", ]
  expect_identical(list(rows$name, rows$status, rows$cells), list("uns/rank_genes_groups_2", "write", 600L))
  expect_identical(S4Vectors::metadata(applied)$rank_genes_groups, list(mine = TRUE))
  expect_equal(S4Vectors::metadata(applied)$rank_genes_groups_2,
               expected_rank_genes_groups(golden_expected()$apply$analyses$rank_genes_groups), tolerance = 0)
  # What wrote it: the key, the cells it was computed on (all of them: no scope, no gene sample).
  expect_identical(cellucid:::.apply_analyses_applied(applied),
                   list(list(kind = "markers", key = "rank_genes_groups_2", provenance = list(cells = 600L, scope = NULL, gene_sample = FALSE))))
  # Other values under a key an earlier apply wrote: kept without overwrite, replaced with it.
  changed <- applied
  S4Vectors::metadata(changed)$rank_genes_groups_2$params$method <- "t-test"
  kept <- cellucid_apply_session(changed, golden())
  row <- kept$rows[kept$rows$kind == "analysis-result", ]
  expect_identical(list(row$status, row$note), list("not-applied", "An earlier apply wrote uns['rank_genes_groups_2'] from another result; overwrite replaces it."))
  replaced <- cellucid_apply_session(changed, golden(), overwrite = TRUE, dry_run = FALSE)
  expect_identical(attr(replaced, "cellucid_apply_report")$plan$rows$status[kept$rows$kind == "analysis-result"], "replace")
  expect_identical(S4Vectors::metadata(replaced)$rank_genes_groups_2, S4Vectors::metadata(applied)$rank_genes_groups_2)
  expect_length(cellucid:::.apply_analyses_applied(replaced), 1L)
})

test_that("a Marker genes result left out of the share, or of another layout, is not written and says why", {
  skip_without_sce()
  head <- cellucid_step_state(cellucid_tracker(golden()), cellucid_tracker(golden())$head_id)$analysis
  envelope <- head$docked$modes$genesPanel$result
  plan <- function(result) {
    value <- head
    value$docked$modes$genesPanel$result <- result
    cellucid:::.apply_analyses(value, golden_sce(), FALSE, "X", character(), function(read) identity)$rows[[1L]]
  }
  left_out <- plan(list(kind = "markers", leftOut = TRUE, provenance = envelope$provenance))
  expect_identical(list(left_out$name, left_out$status, left_out$note), list("uns/rank_genes_groups", "not-applied", cellucid:::.apply_analysis_left_out_note))
  older <- envelope
  older$version <- 1L
  unread <- plan(older)
  expect_identical(list(unread$status, unread$note), list("not-applied", cellucid:::.apply_analysis_unread_note))
})

test_that("a Marker genes result is computed on its groups' cells, and a group no file can name is not written", {
  result <- cellucid:::.read_result_envelope(
    cellucid_step_state(cellucid_tracker(golden()), cellucid_tracker(golden())$head_id)$analysis$docked$modes$genesPanel$result, "markers"
  )
  expect_identical(cellucid:::.markers_computed_on(result), list(cells = 600, gene_sample = FALSE))
  # Against a group: the tested groups' cells and the reference's, not an untested group's.
  against <- result
  against$stats$groups[[1L]]$reference <- TRUE
  against$stats$groups[[1L]]$tested <- FALSE
  against$stats$groups[[2L]]$tested <- FALSE
  against$metadata$geneSample <- list(cells = 12L)
  expect_identical(cellucid:::.markers_computed_on(against), list(cells = 250 + 150, gene_sample = TRUE))
  record <- cellucid:::.rank_genes_groups_of(against, "layer:counts")
  expect_identical(record$params, list(groupby = "cell_type", reference = "T cell", method = "wilcoxon", use_raw = FALSE, layer = "counts",
                                       corr_method = "benjamini-hochberg"))
  expect_identical(names(record), c("params", "names", "scores", "logfoldchanges", "pvals", "pvals_adj", "pts"))
  expect_null(cellucid:::.rank_genes_groups_unwritable(cellucid:::.rank_genes_groups_of(result, "X")))
  for (names in list(c("a/b", "B cell", "NK"), c("nk", "B cell", "NK"), c("_index", "B cell", "NK"))) {
    renamed <- result
    for (at in seq_along(names)) renamed$stats$groups[[at]]$groupName <- names[[at]]
    expect_match(cellucid:::.rank_genes_groups_unwritable(cellucid:::.rank_genes_groups_of(renamed, "X")), "cannot be a column name in a file", fixed = TRUE)
  }
  twice <- cellucid:::.rank_genes_groups_of(result, "X", function(gene) if (gene %in% c("CD3E", "NKG7")) "CD3E" else gene)
  expect_match(cellucid:::.rank_genes_groups_unwritable(twice), "The gene \"CD3E\" is named twice", fixed = TRUE)
})

test_that("every test and correction of the shared table is written in scanpy's words", {
  expect_shared_file("inst/rank_genes_groups_names.json", "tests/fixtures/rank-genes-groups-names.json")
  # The table as the package ships it, read here as a file: the writer must name each row as it says.
  shipped <- jsonlite::read_json(system.file("rank_genes_groups_names.json", package = "cellucid"))
  expect_identical(shipped$schema, 1L)
  result <- cellucid:::.read_result_envelope(
    cellucid_step_state(cellucid_tracker(golden()), cellucid_tracker(golden())$head_id)$analysis$docked$modes$genesPanel$result, "markers"
  )
  with_test <- function(method, correction) {
    result$metadata$method <- method
    result$metadata$correction <- correction
    result
  }
  expect_gt(length(shipped$methods) * length(shipped$corrections), 0L)
  for (method in names(shipped$methods)) {
    for (correction in names(shipped$corrections)) {
      params <- cellucid:::.rank_genes_groups_of(with_test(method, correction), "X")$params
      expect_identical(params[c("method", "corr_method")], list(method = shipped$methods[[method]], corr_method = shipped$corrections[[correction]]),
                       info = paste(method, correction))
    }
  }
  expect_error(cellucid:::.rank_genes_groups_of(with_test("logreg", "bh"), "X"), "tested with 'logreg' has no scanpy name", fixed = TRUE)
  expect_error(cellucid:::.rank_genes_groups_of(with_test("wilcox", "holm"), "X"), "corrected with 'holm' has no scanpy name", fixed = TRUE)
  expect_error(cellucid:::.rank_genes_groups_of(with_test(list("wilcox"), "bh"), "X"), "has no scanpy name", fixed = TRUE)
})

# =============================================================================
# Apply rules, one by one (synthesized files)
# =============================================================================

small_umap <- function(n = 6L) cbind(seq_len(n) - 1, (seq_len(n) - 1) * 2)

# A small SingleCellExperiment: categories, text and numbers in its colData,
# two genes, a 2D umap (obsm X_umap).
tiny_sce <- function(n = 6L) {
  cells <- paste0("cell_", seq_len(n) - 1L)
  object <- SingleCellExperiment::SingleCellExperiment(
    assays = list(logcounts = matrix(1, 2L, n, dimnames = list(c("G1", "G2"), cells))),
    colData = S4Vectors::DataFrame(
      cell_type = factor(c("B", "T", "T", "NK", "B", "T")[seq_len(n)], levels = c("B", "T", "NK")),
      leiden = factor(as.character((seq_len(n) - 1L) %% 3L)),
      label = paste0("x", (seq_len(n) - 1L) %% 2L),
      count = as.integer(seq_len(n) - 1L),
      row.names = cells
    )
  )
  SingleCellExperiment::reducedDim(object, "umap") <- small_umap(n)
  object
}

small_apply <- function(path, data = tiny_sce(), ..., dry_run = TRUE) cellucid_apply_session(data, path, ..., dry_run = dry_run)

small_fingerprint <- function(n = 6L, kept = NULL) {
  values <- small_umap(n)
  digest <- cellucid:::.apply_cell_order_digest(if (is.null(kept)) values else values[kept + 1, , drop = FALSE], kept)
  session_fingerprint(cell_count = if (is.null(kept)) n else length(kept), var_count = 2L, dataset_id = "exact", digest = digest)
}

small_session <- function(..., root = session_state(), n = 6L, content = "history") {
  path <- tempfile(fileext = ".cellucid-session")
  session_file(path, small_fingerprint(n), list(list(id = "t1", name = "Tracker 1", root = root, steps = list(...))), content = content)
}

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
  plan <- small_apply(small_session(list(set = list(`field-overlays` = overlays))))
  rows <- plan$rows
  expect_identical(
    lapply(seq_len(nrow(rows)), function(at) c(rows$kind[[at]], rows$name[[at]], rows$column[[at]], paste(rows$from[[at]], collapse = ","),
                                                rows$status[[at]], rows$note[[at]])),
    list(
      c("column-renamed", "cluster", NA, "leiden", "write", NA),
      c("column-renamed", "x", NA, "absent", "not-applied", 'The object has no obs column "absent".'),
      c("column-renamed", "Gene one", NA, "G1", "not-applied", "A gene's display name is recorded, never applied to the object."),
      c("categories-renamed", "B cell", "cell_type", "B", "write", NA),
      c("categories-merged", "T", "cell_type", "NK", "write", NA),
      c("categories-renamed", "y", "label", "x1", "write", NA),
      c("categories-renamed", "one", "count", "1", "not-applied", 'The obs column "count" holds numbers, not categories.'),
      # leiden holds "1" (text), not the number 1: labels told apart as JavaScript tells them.
      c("categories-renamed", "One", "cluster", "1", "not-applied", 'The obs column "cluster" has no category "1".'),
      c("field-deleted", "label", NA, "", "not-applied", "A deletion is recorded, never applied to the object: the column stays.")
    )
  )
  expect_identical(rows$cells[startsWith(rows$kind, "categories-") & rows$status == "write"], c(2L, 1L, 3L))
  out <- cellucid_apply_plan(plan)
  expect_identical(names(SummarizedExperiment::colData(out)), c("cell_type", "cluster", "label", "count"))
  expect_identical(levels(out$cell_type), c("B cell", "T"))
  expect_identical(as.character(out$cell_type), c("B cell", "T", "T", "T", "B cell", "T"))
  expect_identical(out$label, c("x0", "y", "x0", "y", "x0", "y"))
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
    expect_error(
      small_apply(small_session(list(set = list(`field-overlays` = session_overlays(user_fields = list(bad)))))),
      "palette must be null or one #rrggbb color a category"
    )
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
         message = "color must be one #rrggbb color"),
    list(colors = list(views = list(list(list(field = list(source = "obs", user = ""))))), views = NULL,
         message = "field.user must be a non-empty text"),
    list(colors = list(views = list(list(list(field = list(source = "nope", key = "cell_type"))))), views = NULL,
         message = "field.source must be \"obs\" or \"var\""),
    list(colors = list(views = list(list())), views = views_value(1L, 2L),
         message = "colors value holds 1 view, and the view in focus is view 1"),
    list(colors = list(views = list(list())), views = bad_focus, message = "focus must be a non-negative whole number")
  )
  for (case in cases) {
    changes <- list(colors = case$colors)
    if (!is.null(case$views)) changes$views <- case$views
    expect_error(small_apply(small_session(made, list(set = changes), root = root)), case$message, fixed = TRUE)
  }
})

test_that("a session saved under the id an object was shown under applies when named", {
  skip_without_sce()
  # A viewer given dataset_id = serves the object under that id, and its
  # session is saved under it: naming it applies the session to the
  # object, which declares its own id; another id is refused.
  record <- small_fingerprint()
  record$datasetId <- "pancreas-notebook"
  gate <- session_highlights(session_page("page_1", "QC", session_group("highlight_1", "Gate", c(0, 1))))
  path <- tempfile(fileext = ".cellucid-session")
  session_file(path, record, list(list(id = "t1", name = "Tracker 1", root = session_state(), steps = list(list(set = list(highlights = gate))))))
  data <- tiny_sce()
  S4Vectors::metadata(data)$cellucid <- list(id = "pancreas")
  expect_error(cellucid_apply_session(data, path),
               "saved on the dataset 'pancreas-notebook', and this object is 'pancreas' (its cellucid record's id). Apply it to the dataset it was saved on; when it is that dataset, shown under another id (dataset_id = when it was shown), name that id: dataset_id = 'pancreas-notebook'.",
               fixed = TRUE)
  expect_error(cellucid_apply_session(data, path, dataset_id = "pancreas"),
               "saved on the dataset 'pancreas-notebook', and this object was shown as 'pancreas'", fixed = TRUE)
  expect_error(cellucid_apply_session(data, path, dataset_id = "no/slash"), "dataset_id")
  out <- cellucid_apply_session(data, path, dataset_id = "pancreas-notebook", dry_run = FALSE)
  expect_true(attr(out, "cellucid_apply_report")$applied)
  expect_identical(as.logical(out$cellucid_highlight__QC__Gate), c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
  # A plan made so is applied so (the plan is made again first).
  plan <- cellucid_apply_session(data, path, dataset_id = "pancreas-notebook")
  expect_true(attr(cellucid_apply_plan(plan), "cellucid_apply_report")$applied)
  # A pull of the session file takes the same id.
  expect_error(cellucid_pull(data, path), "this object is 'pancreas'")
  pulled <- cellucid_pull(data, path, dataset_id = "pancreas-notebook", return_summary = TRUE)
  expect_identical(names(pulled$summary$columns), "cellucid_highlight__highlight_1")
})

test_that("a viewer given another dataset id takes its own session back", {
  skip_without_sce()
  skip_if_not_installed("httpuv")
  # cellucid_view(object, dataset_id = ) serves the object under that id, and
  # the viewer saves its session under it; applied back through the viewer's
  # request, the session goes to the object it served, which declares its own
  # id. An object declaring another id is refused.
  data <- tiny_sce()
  S4Vectors::metadata(data)$cellucid <- list(id = "pancreas")
  viewer <- cellucid:::.start_viewer(
    data, list(dataset_id = "pancreas-notebook"), label = "data",
    port = 0L, port_given = TRUE, host = "127.0.0.1", allowed_hosts = NULL, serve_web_ui = FALSE,
    web_cache_dir = NULL, web_source_url = NULL, cache_bytes = 0, quiet = TRUE, bind = FALSE
  )
  on.exit(cellucid_stop(viewer), add = TRUE)
  expect_identical(c(viewer$dataset_id, viewer$declared_id), c("pancreas-notebook", "pancreas"))
  record <- small_fingerprint()
  record$datasetId <- "pancreas-notebook"
  stage <- session_user_category("user_cat_1", "stage", c("early", "late"), c(0, 1, 0, 1, 0, 1))
  answered <- function() {
    path <- tempfile(fileext = ".cellucid-session")
    session_file(path, record, list(list(id = "t1", name = "Tracker 1", root = session_state(),
                                         steps = list(list(set = list(`field-overlays` = session_overlays(user_fields = list(stage))))))))
    entry <- new.env(parent = emptyenv())
    entry$answer <- list(path = path)
    id <- paste0("s", length(viewer$session_requests) + 1L)
    viewer$session_requests[[id]] <- entry
    structure(list(viewer = viewer, id = id), class = "cellucid_session_request")
  }
  out <- cellucid_apply_session(data, answered(), dry_run = FALSE)
  expect_identical(as.character(out$stage), c("early", "late", "early", "late", "early", "late"))
  other <- data
  S4Vectors::metadata(other)$cellucid <- list(id = "garcia")
  expect_error(cellucid_apply_session(other, answered()), "saved on the dataset 'pancreas-notebook', and this object is 'garcia'")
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
                       list(list(id = "t1", name = "Tracker 1", root = session_state(), steps = list(list(set = list(highlights = groups))))),
                       cells_record = subsample$record)
  session <- cellucid_read_session(path)
  expect_identical(as.double(session$cells$kept), kept)
  out <- small_apply(session, dry_run = FALSE)
  column <- out$cellucid_highlight__QC__Gate
  unknown <- setdiff(seq_len(n) - 1, kept)
  expect_true(all(is.na(column[unknown + 1])))
  expect_false(anyNA(column[kept + 1]))
  expect_error(small_apply(session, data = tiny_sce(5L)), "saved on 4 of 6 cells, and this object has 5")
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
               list(list(id = "t1", name = "Tracker 1", root = session_state(mapping = mapping), steps = steps)))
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

test_that("the golden step that reads the raw matrix keeps its gene set in the record: an R object has no raw matrix", {
  skip_without_sce()
  entry <- golden_expected()$apply$raw
  expect_identical(entry$var_axis, "raw")
  plan <- cellucid_apply_session(golden_sce(), golden(), tracker = entry$tracker, branch = entry$branch, step = entry$step)
  expect_identical(list(plan$tracker, plan$branch, plan$step), unname(entry$expect))
  expect_identical(as_json_value(lapply(plan$requires, as.list)), entry$requires)
  expect_identical(as_json_value(plan_rows(plan)), entry$rows)
  out <- with_warnings(cellucid_apply_plan(plan))
  report <- attr(out$value, "cellucid_apply_report")
  expect_identical(report$applied, entry$applied)
  # The shared plan's rows; the gene set's column, which the AnnData takes in raw.var, has no frame here.
  expect_identical(attr(report$plan, "cellucid_context")$writes$var_columns, list())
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
  message <- paste0("obs['cellucid_original_position'] holds each row's original position in a file stored in priority order, ",
                    "so an apply never writes, renames or replaces it.")
  field <- session_overlays(user_fields = list(session_user_values("f1", "cellucid_original_position", c(0, 1, 2, 3, 4, 5))))
  expect_error(small_apply(small_session(list(set = list(`field-overlays` = field)))), message, fixed = TRUE)
  onto <- session_overlays(renamed_fields = list(list(source = "obs", key = "leiden", name = "cellucid_original_position")))
  expect_error(small_apply(small_session(list(set = list(`field-overlays` = onto)))), message, fixed = TRUE)
  # Its own column (no priority record beside it, so the cells are in their order) is not renamed away either.
  data <- tiny_sce()
  data$cellucid_original_position <- as.double(seq_len(ncol(data)) - 1L)
  away <- session_overlays(renamed_fields = list(list(source = "obs", key = "cellucid_original_position", name = "position")))
  expect_error(suppressWarnings(small_apply(small_session(list(set = list(`field-overlays` = away))), data = data, dry_run = FALSE)),
               message, fixed = TRUE)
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
  root <- session_state(expression = list(normalize = FALSE, log1p = FALSE, target = fixed))
  # Normalized to a median: the number used and the cells it was taken over travel as they were taken.
  shown <- list(normalize = TRUE, log1p = TRUE, target = list(rule = "median", sum = 2471.5, cells = 40000L))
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
  expect_identical(cellucid_history_applied(as_stored)[[1L]]$expression, list(normalize = FALSE, log1p = FALSE, target = fixed))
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
  root <- session_state(expression = list(normalize = FALSE, log1p = FALSE, target = fixed))
  refused <- function(expression, message) {
    expect_error(small_apply(small_session(list(set = list(expression = expression, highlights = gate)), root = root)), message, fixed = TRUE)
  }
  refused(list(normalize = TRUE), "expression value at step s1 has other fields than this version reads (missing log1p, target)")
  refused(list(normalize = TRUE, log1p = FALSE), "expression value at step s1 has other fields than this version reads (missing target)")
  refused(list(normalize = TRUE, log1p = 1, target = fixed), "expression value at step s1's log1p must be true or false.")
  refused(list(normalize = TRUE, log1p = FALSE, target = list(rule = "fixed", sum = 2471.5, cells = NULL)),
          "expression value at step s1's target is fixed: a sum of 10,000 and no cells.")
  refused(list(normalize = TRUE, log1p = FALSE, target = list(rule = "median", sum = 0, cells = 3L)),
          "expression value at step s1's target's sum must be above 0.")
  refused(list(normalize = TRUE, log1p = FALSE, target = list(rule = "median", sum = 2.5, cells = 0L)),
          "expression value at step s1's target's cells must be a whole number from 1.")
  refused(list(normalize = TRUE, log1p = FALSE, target = list(rule = "mean", sum = 2.5, cells = 1L)),
          "expression value at step s1's target's rule must be \"fixed\" or \"median\".")
})

test_that("a steps-only file reads and is not applied", {
  skip_without_sce()
  path <- small_session(list(set = list(camera = list(views = list(list(zoom = 2, ratio = 1))))), content = "steps")
  session <- cellucid_read_session(path)
  expect_identical(c(session$scope$content, session$scope$results), c("steps", "recompute"))
  expect_identical(cellucid_steps(cellucid_tracker(session))$id, c("s0", "s1"))
  expect_error(cellucid_step_state(cellucid_tracker(session), "s1"), "shared as its steps only")
  expect_error(small_apply(session), "shared as its steps only, without the values they leave behind, so it cannot be applied")
})

test_that("a state shared without its history names nobody", {
  groups <- session_highlights(session_page("page_1", "QC", session_group("highlight_1", "Gate", c(0, 1))))
  shared <- list(set = list(highlights = groups), label = "Shared state", agent = "Claude", squashed = list(cause = "share", count = NULL, by = list()))
  expect_error(cellucid_read_session(small_session(shared, content = "state")),
               "session.scope of a state names nobody: every by is the person or the opening", fixed = TRUE)
})

test_that("a state-only file reads and applies as any file", {
  skip_without_sce()
  groups <- session_highlights(session_page("page_1", "QC", session_group("highlight_1", "Gate", c(0, 1))))
  shared <- list(set = list(highlights = groups), label = "Shared state", squashed = list(cause = "share", count = NULL, by = list()))
  session <- cellucid_read_session(small_session(shared, content = "state"))
  expect_identical(list(session$scope$content, session$scope$notes, session$scope$chats, session$scope$journal),
                   list("state", FALSE, FALSE, FALSE))
  tracker <- cellucid_tracker(session)
  steps <- cellucid_steps(tracker)
  expect_identical(steps$kind, c("root", "squashed"))
  expect_identical(steps$type, c(NA_character_, NA_character_))
  expect_identical(steps$v, c(NA_integer_, NA_integer_))
  expect_identical(steps$label, c("Opened", "Shared state"))
  expect_identical(cellucid_step(tracker, "s1")$squashed$cause, "share")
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
  expect_error(cellucid_read_session(path),
               "session.scope of a state holds the root and one squashed step (cause share), shown", fixed = TRUE)
})

# =============================================================================
# Damaged and newer files
# =============================================================================

golden_bytes <- function() readBin(golden_path(), "raw", file.size(golden_path()))

# The golden file with `edit(file)` applied to its manifest and chunks
# (list(manifest, chunks)), written again.
rewritten <- function(edit) {
  file <- edit(session_unframe(golden_bytes()))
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
  payload <- jsonlite::parse_json(rawToChar(session_payload(entry, file$chunks[[at]])), simplifyVector = FALSE)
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
  }, 'the chunk "values/eager/0"'),
  `flipped byte` = list(function(file) {
    at <- chunk_index(file, "values/eager/0")
    middle <- length(file$chunks[[at]]) %/% 2L
    file$chunks[[at]][[middle]] <- xor(file$chunks[[at]][[middle]], as.raw(0xff))
    file
  }, 'the chunk "values/eager/0"'),
  `wrong hash` = list(function(file) edit_json_chunk(file, "values/eager/0", function(values) {
    for (hash in names(values)) if (is.list(values[[hash]]) && length(values[[hash]]$pages) > 0L) values[[hash]]$pages[[1L]]$name <- "Page 9"
    values
  }), "its eager values holds a value that does not match its hash."),
  `unreferenced value` = list(function(file) edit_json_chunk(file, "values/lazy/0", function(values) {
    values[[cellucid:::.value_hash(list(unused = TRUE))]] <- list(unused = TRUE)
    values
  }), "it holds a value no step refers to."),
  `missing value` = list(function(file) edit_json_chunk(file, "values/lazy/0", function(values) values[-1L]),
                         "a step refers to a value the file does not hold."),
  `picture chunk` = list(manifest_edit(function(m) {
    m$chunks[[length(m$chunks) + 1L]] <- c(m$chunks[[length(m$chunks)]][c("id", "priority", "codec", "storedBytes", "uncompressedBytes")],
                                           list(kind = "picture", hash = strrep("a", 64L)))
    m
  }), paste0("kind must be one of ", paste(golden_kind_order(), collapse = ", "), ".")),
  `figure without its chat` = list(figure_edit(function(entry, file) {
    entry$conversation <- "conv-9"
    entry
  }), 'its chunk "figure/0/0/f1" is a figure of a conversation it does not hold.'),
  `figure of another tracker` = list(figure_edit(function(entry, file) {
    entry$tracker <- file$manifest$trackers[[2L]]$id
    entry
  }), 'its chunk "figure/0/0/f1" is a figure of a conversation it does not hold.'),
  `figure not in its transcript` = list(figure_edit(function(entry, file) {
    entry$figure <- "f2"
    entry
  }), 'its chunk "figure/0/0/f1" is of figure f2, which its conversation does not keep.'),
  `figure twice` = list(function(file) {
    at <- figure_index(file)
    again <- file$manifest$chunks[[at]]
    again$id <- "figure/0/0/again"
    file$manifest$chunks[[length(file$manifest$chunks) + 1L]] <- again
    file$chunks[[length(file$chunks) + 1L]] <- file$chunks[[at]]
    file
  }, "it holds the picture of figure f1 of a conversation twice."),
  `figure id` = list(figure_edit(function(entry, file) {
    entry$figure <- "figure-1"
    entry
  }), "figure must be a figure id (f1, f2, \u2026)."),
  `figure type` = list(figure_edit(function(entry, file) {
    entry$mimeType <- "image/png"
    entry
  }), "mimeType must be one of image/jpeg."),
  `figure eager` = list(figure_edit(function(entry, file) {
    entry$priority <- "eager"
    entry
  }), ": a figure is read last."),
  `figure not an image` = list(function(file) {
    at <- figure_index(file)
    entry <- file$manifest$chunks[[at]]
    stored <- session_store(entry[setdiff(names(entry), c("codec", "storedBytes", "uncompressedBytes"))], as.raw(c(0x89, 0x50, 0x4e, 0x47)), "none")
    file$manifest$chunks[[at]] <- stored$meta
    file$chunks[[at]] <- stored$bytes
    file
  }, 'its chunk "figure/0/0/f1" is not an image of type image/jpeg.'),
  `picture field` = list(step_edit(function(step) {
    step["picture"] <- list(NULL)
    step
  }), 'has an unknown field "picture"'),
  `no version` = list(step_edit(function(step) {
    step["v"] <- list(NULL)
    step
  }), "records the version of its action's parameters (v)"),
  `split turn` = list(function(file) edit_json_chunk(file, "steps/0/0", function(steps) {
    at <- which(vapply(steps, function(step) step$id, "") == "s3")
    steps[[at]]["group"] <- list(NULL)
    steps
  }), 'a group cuts the run of turn "py-1" between steps "s2" and "s3"; a group holds whole runs of a turn'),
  `squashed action` = list(function(file) edit_json_chunk(file, "steps/0/0", function(steps) {
    at <- which(vapply(steps, function(step) step$id, "") == "s14")
    steps[[at]]$type <- "color.by"
    steps
  }), "is squashed and records no action of its own"),
  `paused by nobody` = list(manifest_edit(function(m) {
    m$trackers[[2L]]$paused$by <- list()
    m
  }), "tracker.paused names who paused it (by)"),
  `stamps out of order` = list(manifest_edit(function(m) {
    m$actions[1:2] <- m$actions[2:1]
    m
  }), "session.actions must be sorted by type then version, each pair once"),
  `stamp unused` = list(manifest_edit(function(m) {
    m$actions[[1L]]$version <- 2L
    m
  }), "session.actions must stamp exactly each action and version its steps use"),
  `paused draft` = list(manifest_edit(function(m) {
    m$trackers[[2L]]$paused$draft <- list(camera = strrep("a", 64L))
    m
  }), "keeps a paused draft; a file squashes it into a step first"),
  `state of a history` = list(manifest_edit(function(m) {
    m$scope$content <- "state"
    m
  }), "session.scope of a state holds one tracker of one branch"),
  `head off its branch` = list(manifest_edit(function(m) {
    m$trackers[[1L]]$headId <- "s8"
    m
  }), "head must be on its active branch's path."),
  `duplicate branch names` = list(manifest_edit(function(m) {
    m$trackers[[1L]]$branches[[2L]]$name <- "MAIN"
    m
  }), 'branch "b0" and branch "b1" share the name "MAIN"'),
  `id-like name` = list(manifest_edit(function(m) {
    m$trackers[[1L]]$branches[[2L]]$name <- "B7"
    m
  }), 'A branch cannot be called "B7": that is the form of a branch id.'),
  tree = list(step_edit(function(step) {
    step$children <- c(step$children, list("s5"))
    step
  }), "lists a child that is not its own"),
  touches = list(step_edit(function(step) {
    step$touches <- c(step$touches, list("camera"))
    step
  }), "must hold a value before and after for exactly the domains it touches"),
  origin = list(step_edit(function(step) {
    step$by$origin <- "robot"
    step
  }), 'by.origin must be one of "user", "agent", "host", "session", "replay", "startup", "outside"'),
  `old step key` = list(step_edit(function(step) {
    step["note"] <- list(NULL)
    step
  }), 'has an unknown field "note"'),
  `branch membership` = list(step_edit(function(step) {
    step$branch <- "b3"
    step
  }), "steps must form one line starting right after its fork step"),
  active = list(manifest_edit(function(m) {
    m$activeTracker <- "t-0"
    m
  }), "its active tracker is not one it holds."),
  `notes left out` = list(manifest_edit(function(m) {
    m$scope$notes <- FALSE
    m
  }), "holds notes or bookmarks its scope leaves out (notes)."),
  `dates only` = list(manifest_edit(function(m) {
    m$scope$times <- "dates"
    m
  }), "holds a time of day at"),
  `source name` = list(manifest_edit(function(m) {
    m$scope$source <- "name"
    m
  }), "shared with the dataset's name only"),
  `scope trackers` = list(manifest_edit(function(m) {
    m$scope$trackers <- rev(m$scope$trackers)
    m
  }), "session.scope must name exactly the trackers it holds, in order"),
  order = list(manifest_edit(function(m) {
    last <- length(m$chunks)
    m$chunks <- c(m$chunks[last], m$chunks[-last])
    m
  }), 'its chunk "steps/0/0" is out of order (eager before lazy; steps, parts, array, values, journal, chat, figure).'),
  requires = list(manifest_edit(function(m) {
    m$requires$obs <- list("z", "a")
    m
  }), "must be sorted and without duplicates."),
  `chrome missing` = list(manifest_edit(function(m) {
    m$chrome <- NULL
    m
  }), "missing chrome"),
  `chrome not a record` = list(manifest_edit(function(m) {
    m$chrome <- list()
    m
  }), "its page chrome must be exactly {pressed}."),
  `chrome key` = list(manifest_edit(function(m) {
    m$chrome$extra <- 1L
    m
  }), "its page chrome must be exactly {pressed}."),
  `chrome pressed` = list(manifest_edit(function(m) {
    m$chrome$pressed <- list(1L)
    m
  }), "its page chrome must map pressed-button groups to their pressed button."),
  `chrome empty group` = list(manifest_edit(function(m) {
    m$chrome$pressed <- c(m$chrome$pressed, stats::setNames(list("lasso"), ""))
    m
  }), 'its page chrome must name the pressed button of the group "" by its id.'),
  `chrome empty button` = list(manifest_edit(function(m) {
    m$chrome$pressed[["highlight-mode"]] <- ""
    m
  }), 'its page chrome must name the pressed button of the group "highlight-mode" by its id.'),
  `chrome not text` = list(manifest_edit(function(m) {
    m$chrome$pressed[["highlight-mode"]] <- 3L
    m
  }), 'its page chrome must name the pressed button of the group "highlight-mode" by its id.')
)

test_that("a damaged file is refused whole, naming the damage", {
  for (name in names(damages)) {
    damage <- damages[[name]]
    error <- tryCatch({
      cellucid_read_session(rewritten(damage[[1L]]))
      NULL
    }, error = function(error) conditionMessage(error))
    expect_false(is.null(error), info = name)
    if (is.null(error)) next
    if (!is.null(damage[[2L]])) expect_true(grepl(damage[[2L]], error, fixed = TRUE), info = paste(name, error))
  }
  # Trailing bytes, a truncated file, a manifest length past the file.
  bytes <- golden_bytes()
  path <- tempfile(fileext = ".cellucid-session")
  writeBin(c(bytes, as.raw(0)), path)
  expect_error(cellucid_read_session(path), "trailing bytes after declared chunks")
  writeBin(bytes[seq_len(length(bytes) - 10L)], path)
  expect_error(cellucid_read_session(path), "truncated|Unexpected end of file")
})

test_that("a file from a newer Cellucid is newer, never damaged", {
  newer <- rewritten(manifest_edit(function(m) {
    m$app$version <- "99.0.0"
    # A field this package's model does not know (a newer web app's).
    m$trackers[[1L]]$colour <- "teal"
    m
  }))
  package <- as.character(utils::packageVersion("cellucid"))
  expect_error(cellucid_read_session(newer), paste0(
    "This session was written by a newer Cellucid (99.0.0) than this package reads (", package,
    "); update the cellucid package to read it."
  ), fixed = TRUE)
  # A newer file this package reads is read.
  fine <- rewritten(manifest_edit(function(m) {
    m$app$version <- "99.0.0"
    m
  }))
  expect_identical(cellucid_read_session(fine)$app$version, "99.0.0")
  # The same unknown field from this version or an older one is damage.
  older <- rewritten(manifest_edit(function(m) {
    m$app$version <- "0.9.0"
    m$trackers[[1L]]$colour <- "teal"
    m
  }))
  expect_error(cellucid_read_session(older), "^This session file is damaged: ")
})

test_that("a value nested past what R follows is refused in a sentence, as cellucid-python refuses it", {
  # One eager value replaced by lists nested 5000 deep, written as text: JSON
  # jsonlite reads, deeper than R's expression stack follows (before: R's
  # own "evaluation nested too deeply" error).
  skip_if(getRversion() < "4.4.0", "R names a stack overflow's class from 4.4.0 on")
  deep <- rewritten(function(file) {
    at <- which(vapply(file$manifest$chunks, function(entry) entry$kind, "") == "values")[[1L]]
    meta <- file$manifest$chunks[[at]]
    values <- jsonlite::parse_json(rawToChar(session_payload(meta, file$chunks[[at]])), simplifyVector = FALSE)
    values[[1L]] <- "DEEP"
    text <- sub("\"DEEP\"", paste0(strrep("[", 5000L), strrep("]", 5000L)), cellucid:::.js_json(values), fixed = TRUE)
    stored <- session_store(meta[setdiff(names(meta), c("codec", "storedBytes", "uncompressedBytes"))], charToRaw(text))
    file$manifest$chunks[[at]] <- stored$meta
    file$chunks[[at]] <- stored$bytes
    file
  })
  expect_error(cellucid_read_session(deep), cellucid:::.session_too_deep_message, fixed = TRUE)
})

test_that("another format is refused with the web app's sentence", {
  sentences <- list(
    "CELLUCID_SESSION/3\n" = paste(
      "This session was saved by an earlier version of Cellucid (session format 3), which this version no",
      "longer reads: a session file now holds the history of every step (session format 4). It was not opened.",
      "Open it in the version of Cellucid that saved it, or re-create the session in this version."
    ),
    "CELLUCID_SESSION/5\n" = paste(
      "This session was saved by a newer version of Cellucid (session format 5), which this version cannot",
      "read. Open it in that version of Cellucid."
    ),
    "CELLUCID_SESSION/0\n" = "This file is not a Cellucid session file of format 4 (it does not start with CELLUCID_SESSION/4).",
    "PK\003\004 not a session at all" = "This file is not a Cellucid session file of format 4 (it does not start with CELLUCID_SESSION/4)."
  )
  for (prefix in names(sentences)) {
    path <- tempfile(fileext = ".cellucid-session")
    writeBin(c(charToRaw(prefix), as.raw(c(0x10, 0, 0, 0)), charToRaw("{}"), raw(64)), path)
    expect_error(cellucid_read_session(path), sentences[[prefix]], fixed = TRUE)
    expect_error(cellucid_apply_session(data.frame(), path), sentences[[prefix]], fixed = TRUE)
  }
  expect_error(cellucid_read_session(tempfile()), "No session file at")
})

# =============================================================================
# cellucid_pull() of a session file, and a session from a viewer
# =============================================================================

test_that("pulling a session file writes the state it shows", {
  skip_without_sce()
  out <- cellucid_pull(golden_sce(), golden_path(), return_summary = TRUE)
  expect_setequal(names(out$summary$columns), c("cellucid_highlight__highlight_1", "score", "cell_type (merged)"))
  # A pull writes results; renaming the object's own columns is apply's.
  expect_identical(levels(out$data$cell_type), c("B cell", "T cell", "NK cell"))
  expect_identical(names(out$summary$gene_sets), "T cell markers")
  record <- S4Vectors::metadata(out$data)$cellucid$pulled$cellucid_highlight__highlight_1
  expect_identical(c(record$kind, record$id, record$pulled_from), c("highlight", "highlight_1", "history_golden.cellucid-session"))
  again <- cellucid_pull(out$data, golden_path(), return_summary = TRUE)
  expect_setequal(names(again$summary$columns), names(out$summary$columns))
  other <- golden_sce()
  S4Vectors::metadata(other)$cellucid <- list(id = "another")
  expect_error(cellucid_pull(other, golden_path()), "saved on the dataset 'history_golden'")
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
  plan <- cellucid_apply_session(golden_sce(), request, timeout = 10)
  expect_true("score" %in% plan$rows$name)
  expect_error(cellucid_apply_session(golden_sce(), viewer), "Ask the viewer for its session first")
  ws_close(client)
})

# =============================================================================
# Computed results (R/session-computed.R)
# =============================================================================
#
# A session names the results of the computations its dataset was shown with
# (a clustering, an embedding, a neighbor graph, QC columns, a gene
# selection, PCA's scores, loadings and record) and carries their values
# beside its history when it was saved with them. The golden history holds
# one result of every structure a method writes (the web app's own kernels
# computed them) at the tips of seven branches, "Computed", "Prepare",
# "Trajectory" (from the tip of "Computed", whose results it holds too),
# "Embeddings" (from the tip of "Trajectory", likewise), "Clustering" (from the
# tip of "Embeddings"), "Cut" (from the tip of "Clustering", its leiden_R
# replacing the sub-clustering's, applied with overwrite) and "Quality" (from
# the tip of "Cut": doublets, layout quality, the label tools, batch mixing
# and condition enrichment): each
# is written by its structure on the object's cells or genes, as
# history_golden.expected.json's computed.elements says (what the web app's
# copy and cellucid-python write too), on a SingleCellExperiment and on a
# Seurat object. The MuData golden holds a modality's results. Then the rules
# the goldens do not hold, on small sessions, and the structure table.

computed_expected <- function() golden_expected()$computed
golden_tips <- c("Computed", "Prepare", "Trajectory", "Embeddings", "Clustering", "Cut", "Quality")

# Whether the shared sequence applies a tip with overwrite (the cut's leiden_R over the sub-clustering's).
golden_overwrite <- function(branch) {
  applied <- Filter(function(entry) isTRUE(entry$applied) && identical(entry$branch, branch), golden_expected()$apply$sequence)
  isTRUE(applied[[1L]]$overwrite)
}

computed_rows <- function(plan) {
  rows <- plan$rows[plan$rows$kind == "computed", ]
  stats::setNames(rows$status, rows$name)
}

# A value of expected.json as R holds it: an array ({shape, values}) a vector
# or a matrix, a list of numbers a vector.
expected_value <- function(value) {
  if (!is.list(value)) return(value)
  if (!is.null(value$shape) && !is.null(value$values)) {
    shape <- as.integer(unlist(value$shape))
    # A float array's NaN is null in JSON (PCA's mean and std outside the selection): NaN again here, as written.
    values <- unlist(lapply(value$values, function(entry) if (is.null(entry)) NaN else entry))
    return(if (length(shape) == 2L) matrix(values, nrow = shape[[1L]], ncol = shape[[2L]], byrow = TRUE) else values)
  }
  lapply(value, expected_value)
}

# A sparse matrix of expected.json ({$sparse: "csr", shape, indptr, indices, data}) as a dense matrix.
expected_sparse <- function(value) {
  shape <- as.integer(unlist(value$shape))
  indptr <- as.integer(unlist(value$indptr))
  dense <- matrix(0, shape[[1L]], shape[[2L]])
  rows <- rep(seq_len(shape[[1L]]), diff(indptr))
  dense[cbind(rows, as.integer(unlist(value$indices)) + 1L)] <- as.double(unlist(value$data))
  dense
}

# A column of expected.json (its values, null where a row holds none) as R
# writes it: NA there, the values by their dtype.
expected_column <- function(element) {
  values <- element$values
  missing <- vapply(values, is.null, logical(1L))
  kind <- element$encoding %||% element$dtype
  out <- switch(kind,
    bool = , `nullable-boolean` = rep(NA, length(values)),
    int32 = , `nullable-integer` = rep(NA_integer_, length(values)),
    rep(NA_real_, length(values))
  )
  out[!missing] <- unlist(values[!missing])
  out
}

# The object holds each computed element the golden file carries, as the
# shared expected values say. `object` reads the object: obs(), var(key),
# embedding(key), graph(key), record(key), loadings(), variance().
expect_golden_elements <- function(object, relabeled) {
  expected <- computed_expected()
  elements <- expected$elements
  n <- golden_expected()$dataset$n_obs
  outside <- rep(TRUE, n)
  outside[unlist(expected$scope$cells) + 1L] <- FALSE
  table <- object$obs()
  # Each clustering, the phase: a factor, NA outside the cells it was computed on. The session renames clusters 0
  # (on "Computed") and 7 (on "Trajectory") of the first.
  expect_identical(is.na(table[["leiden_2"]]), outside)
  for (name in names(Filter(function(element) identical(element$structure, "obs.labels"), elements))) {
    expect_golden_labels(table, name, elements[[name]], if (relabeled && name == "obs/leiden_2") c(`0` = "T-like", `7` = "Late") else NULL)
  }
  # QC's columns: numbers (NA outside), whole numbers and flags (a nullable column's mask as NA).
  for (name in grep("^obs/", names(elements), value = TRUE)) {
    element <- elements[[name]]
    if (!element$structure %in% c("obs.numbers", "obs.counts", "obs.flags")) next
    values <- table[[sub("^obs/", "", name)]]
    want <- expected_column(element)
    expect_identical(typeof(values), typeof(want), info = name)
    expect_equal(values, want, tolerance = 0, info = name)
  }
  # The gene columns: every gene of the var, by their dtype.
  for (name in grep("^var/", names(elements), value = TRUE)) {
    want <- expected_column(elements[[name]])
    values <- object$var(sub("^var/", "", name))
    expect_identical(typeof(values), typeof(want), info = name)
    expect_equal(unname(values), want, tolerance = 0, info = name)
  }
  # Each array and table of the cells (an embedding, a latent space, diffusion components, Palantir's multiscale
  # space, the fates by their names): one row a cell, NaN outside.
  of_cells <- c("obsm.embedding", "obsm.latent", "obsm.components", "obsm.space", "obsm.table")
  for (name in names(Filter(function(element) element$structure %in% of_cells, elements))) {
    key <- sub("^obsm/", "", name)
    want <- elements[[name]]
    values <- object$embedding(key)
    expect_identical(dim(values), as.integer(unlist(want$shape)), info = key)
    expect_true(all(is.nan(values[outside, ])) && !anyNA(values[!outside, ]), info = key)
    wanted <- do.call(rbind, lapply(want$rows[!outside], function(row) as.double(unlist(row))))
    expect_equal(unname(values[!outside, ]), wanted, tolerance = 0, info = key)
    if (!is.null(want$columns)) expect_identical(object$columns(key), unlist(want$columns), info = key)
  }
  # Each table of the genes (a gene trend): one row a gene of var, its columns the grid as Python prints it.
  for (name in names(Filter(function(element) identical(element$structure, "varm.table"), elements))) {
    key <- sub("^varm/", "", name)
    want <- elements[[name]]
    values <- object$trends(key)
    expect_identical(dim(values), as.integer(unlist(want$shape)), info = key)
    expect_identical(colnames(values), unlist(want$columns), info = key)
    wanted <- do.call(rbind, lapply(want$rows, function(row) vapply(row, function(value) if (is.null(value)) NaN else as.double(value), 0)))
    expect_equal(unname(values), wanted, tolerance = 0, info = key)
  }
  # PCA's loadings: the rows of the genes it used (a gene it did not use holds zeros), by gene.
  want <- do.call(rbind, lapply(elements[["varm/PCs"]]$rows, function(row) as.double(unlist(row))))
  used <- rowSums(want != 0) > 0
  genes <- unlist(golden_expected()$dataset$var_names)
  loadings <- object$loadings()
  expect_identical(rownames(loadings), genes[used])
  expect_equal(unname(loadings), want[used, ], tolerance = 0)
  expect_identical(sum(used), sum(unlist(elements[["var/highly_variable"]]$values)))
  # Its variance on the reduction: Seurat's stdev, a reducedDim's percentVar.
  variance <- expected_value(elements[["uns/pca"]]$value)
  expect_equal(object$variance(), if (object$seurat) sqrt(variance$variance) else 100 * variance$variance_ratio, tolerance = 0)
  # Each graph (t-SNE's own neighbors' too): cells by cells, no edge of a cell outside.
  for (key in sub("^obsp/", "", grep("^obsp/", names(elements), value = TRUE))) {
    matrix <- methods::as(methods::as(object$graph(key), "CsparseMatrix"), "RsparseMatrix")
    want <- elements[[paste0("obsp/", key)]]
    expect_identical(dim(matrix), as.integer(unlist(want$shape)), info = key)
    expect_identical(length(matrix@x), want$nnz, info = key)
    expect_identical(matrix@p, as.integer(unlist(want$indptr)), info = key)
    expect_identical(sum(as.numeric(matrix@j)), as.numeric(want$index_sum), info = key)
    expect_equal(sum(matrix@x), want$data_sum, tolerance = 1e-6, info = key)
    expect_identical(sum(diff(matrix@p)[outside]), 0L, info = key)
    expect_false(any(outside[matrix@j + 1L]), info = key)
    for (cell in names(want$rows)) {
      at <- as.integer(cell) + 1L
      entries <- seq.int(matrix@p[[at]] + 1L, length.out = matrix@p[[at + 1L]] - matrix@p[[at]])
      # A row is its entries, whatever order a sparse matrix class keeps them in.
      order <- order(matrix@j[entries])
      wanted <- order(as.integer(unlist(want$rows[[cell]]$indices)))
      expect_identical(matrix@j[entries][order], as.integer(unlist(want$rows[[cell]]$indices))[wanted], info = paste(key, cell))
      expect_equal(matrix@x[entries][order], as.double(unlist(want$rows[[cell]]$data))[wanted], tolerance = 0, info = paste(key, cell))
    }
  }
  # Each record, as scanpy keeps it; cells as the object's names of them; a graph of groups with its matrices sparse.
  for (name in grep("^uns/", names(elements), value = TRUE)) {
    key <- sub("^uns/", "", name)
    want <- elements[[name]]
    if (identical(want$structure, "uns.cells")) {
      expect_identical(object$record(key), unlist(want$value), info = key)
    } else if (identical(want$structure, "uns.abstraction")) {
      record <- object$record(key)
      expect_setequal(names(record), names(want$value))
      for (part in names(want$value)) {
        value <- want$value[[part]]
        if (is.list(value) && !is.null(value$`$sparse`)) {
          expect_s4_class(record[[part]], "sparseMatrix")
          expect_equal(as.matrix(record[[part]]), expected_sparse(value), tolerance = 0, info = paste(key, part))
        } else {
          expect_equal(record[[part]], expected_value(value), tolerance = 0, info = paste(key, part))
        }
      }
    } else {
      expect_equal(object$record(key), expected_value(want$value), tolerance = 0, info = key)
    }
  }
  expect_false("leiden_r0.5" %in% names(table))
  expect_null(object$record("leiden_r0.5"))
}

# A categorical column of the object as expected.json says (`relabel`: the categories the session renames).
expect_golden_labels <- function(table, name, want, relabel = NULL) {
  column <- table[[sub("^obs/", "", name)]]
  categories <- unlist(want$categories)
  if (!is.null(relabel)) categories[match(names(relabel), categories)] <- unname(relabel)
  expect_s3_class(column, "factor")
  expect_identical(levels(column), categories, info = name)
  codes <- unlist(want$codes)
  expect_identical(as.integer(column) - 1L, ifelse(codes < 0L, NA_integer_, codes), info = name)
}

# How the golden checks read a SingleCellExperiment and a Seurat object.
sce_reader <- function(applied) {
  list(
    seurat = FALSE,
    obs = function() SummarizedExperiment::colData(applied),
    var = function(key) SummarizedExperiment::rowData(applied)[[key]],
    embedding = function(key) SingleCellExperiment::reducedDim(applied, cellucid:::.computed_reduction_name(key, "sce")),
    columns = function(key) colnames(SingleCellExperiment::reducedDim(applied, cellucid:::.computed_reduction_name(key, "sce"))),
    trends = function(key) SummarizedExperiment::rowData(applied)[[key]],
    graph = function(key) SingleCellExperiment::colPair(applied, key, asSparse = TRUE),
    record = function(key) S4Vectors::metadata(applied)[[key]],
    loadings = function() attr(SingleCellExperiment::reducedDim(applied, "PCA"), "rotation"),
    variance = function() attr(SingleCellExperiment::reducedDim(applied, "PCA"), "percentVar")
  )
}
seurat_reader <- function(applied) {
  reduction <- function(name) methods::slot(applied, "reductions")[[name]]
  list(
    seurat = TRUE,
    obs = function() methods::slot(applied, "meta.data"),
    var = function(key) applied[["RNA"]][[]][[key]],
    embedding = function(key) unname(methods::slot(reduction(sub("^X_", "", key)), "cell.embeddings")),
    columns = function(key) methods::slot(reduction(sub("^X_", "", key)), "misc")$columns,
    trends = function(key) methods::slot(applied, "misc")[[key]],
    graph = function(key) methods::as(methods::slot(applied, "graphs")[[key]], "CsparseMatrix"),
    record = function(key) methods::slot(applied, "misc")[[key]],
    loadings = function() methods::slot(reduction("pca"), "feature.loadings"),
    variance = function() methods::slot(reduction("pca"), "stdev")
  )
}

# The golden's six tips applied one after the other, as the shared sequence applies them (the cut's with
# overwrite): their plans' computed rows, and the object. What the cut replaces is the sub-clustering's until then,
# and the dendrogram of the sub-clustering's groups, which the cut's apply takes off the object, is there until then;
# from the cut on the object holds none, so no record of groups contradicts the column it names.
apply_golden_tips <- function(object, reader) {
  rows <- character()
  for (branch in golden_tips) {
    applied <- cellucid_apply_session(object, golden(), branch = branch, dry_run = FALSE, overwrite = golden_overwrite(branch))
    expect_true(attr(applied, "cellucid_apply_report")$applied, info = branch)
    rows <- c(rows, computed_rows(attr(applied, "cellucid_apply_report")$plan))
    object <- applied
    removed <- unlist(lapply(computed_expected()$removed, names), use.names = FALSE)
    if (branch == "Clustering") {
      for (replaced in computed_expected()$replaced) {
        expect_golden_labels(reader(object)$obs(), "obs/leiden_R", replaced[["obs/leiden_R"]])
        expect_equal(reader(object)$record("leiden_R"), expected_value(replaced[["uns/leiden_R"]]$value), tolerance = 0)
      }
      for (gone in computed_expected()$removed) {
        tree <- gone[["uns/dendrogram_leiden_R"]]$value
        expect_equal(reader(object)$record("dendrogram_leiden_R"), expected_value(tree), tolerance = 0)
        expect_setequal(unlist(tree$categories_ordered), levels(reader(object)$obs()$leiden_R))
      }
    }
    if (branch %in% c("Cut", "Quality")) {
      expect_identical(removed, "uns/dendrogram_leiden_R")
      expect_null(reader(object)$record("dendrogram_leiden_R"))
      expect_length(levels(reader(object)$obs()$leiden_R), 13L)
    }
  }
  list(rows = rows, object = object)
}

# The Seurat object of the golden dataset (its counts, obs and umap).
golden_seurat <- function() {
  dataset <- golden_expected()$dataset
  cells <- unlist(dataset$obs_names)
  genes <- unlist(dataset$var_names)
  metadata <- data.frame(row.names = cells)
  for (name in names(dataset$obs)) {
    categories <- unlist(dataset$obs[[name]]$categories)
    metadata[[name]] <- factor(categories[unlist(dataset$obs[[name]]$codes) + 1L], levels = categories)
  }
  object <- suppressWarnings(SeuratObject::CreateSeuratObject(counts = golden_counts(dataset$X, genes, cells), meta.data = metadata))
  # The session was saved on these columns alone (a Seurat object adds its own counts columns and identity).
  umap <- golden_umap(dataset)
  dimnames(umap) <- list(cells, c("umap_1", "umap_2"))
  object[["umap"]] <- suppressWarnings(SeuratObject::CreateDimReducObject(embeddings = umap, key = "umap_", assay = "RNA"))
  object
}

test_that("the golden session carries its computed results", {
  session <- golden()
  expected <- computed_expected()
  expect_identical(session$scope$intermediates, "include")
  carried <- session$computed
  expect_setequal(names(carried), vapply(expected$results, function(result) result$id, ""))
  for (result in expected$results) {
    held <- carried[[result$id]]
    # A result of every cell has no scope's cells; the others are of the golden computations' cells.
    if (is.null(result$scope)) {
      expect_null(held$cells)
    } else {
      expect_identical(result$scope, expected$scope$digest)
      expect_identical(as.double(held$cells), as.double(unlist(expected$scope$cells)))
    }
    if (!result$carried) {
      expect_null(held$elements)
    } else {
      expect_identical(names(held$elements), unlist(result$keys))
    }
  }
  tracker <- cellucid_tracker(session)
  # The tips mount the results, Computed's, then Prepare's, then those Trajectory adds to Computed's, then those
  # Embeddings adds to Trajectory's, those Clustering adds to Embeddings', and the cut.
  tips <- unique(unlist(lapply(golden_tips, function(branch) {
    vapply(cellucid_step_state(tracker, cellucid_branch(tracker, branch)$tip)$computed$results, function(result) result$id, "")
  })))
  expect_identical(tips, vapply(expected$results, function(result) result$id, ""))
  expect_identical(length(cellucid_step_state(tracker, tracker$head_id)$computed$results), 0L)
})

test_that("the computed results are written by structure on a SingleCellExperiment's cells and genes", {
  skip_without_sce()
  expected <- computed_expected()
  object <- golden_sce()
  plan <- cellucid_apply_session(object, golden(), branch = "Computed")
  rows <- computed_rows(plan)
  expect_identical(plan$rows$note[plan$rows$name == "obs/leiden_r0.5"], expected$recipe_only_notes$final)
  expect_identical(as.list(cellucid:::.computed_recipe_only_notes), expected$recipe_only_notes)
  # A dry run writes nothing.
  expect_false("leiden_2" %in% names(SummarizedExperiment::colData(object)))
  tips <- apply_golden_tips(object, sce_reader)
  recipe_only <- unlist(lapply(Filter(function(result) !result$carried, expected$results), function(result) unlist(result$keys)))
  removed <- unlist(lapply(expected$removed, names), use.names = FALSE)
  expect_setequal(names(tips$rows)[tips$rows == "write"], c(names(expected$elements), removed))
  expect_setequal(names(tips$rows)[tips$rows == "remove"], removed)
  expect_setequal(names(tips$rows)[tips$rows == "not-applied"], c(recipe_only, removed))
  applied <- tips$object
  expect_golden_elements(sce_reader(applied), relabeled = TRUE)
  # PCA and t-SNE are scater's reducedDims PCA and TSNE, any other embedding (ForceAtlas2's in 2D and 3D among them:
  # scater names none) its key without X_, and the selection is rowData's only (a SingleCellExperiment keeps no
  # variable features).
  expect_true(all(c("PCA", "TSNE", "umap_2", "draw_graph_fa", "draw_graph_fa_3d") %in% SingleCellExperiment::reducedDimNames(applied)))
  expect_false(any(c("tsne", "DRAW_GRAPH_FA") %in% SingleCellExperiment::reducedDimNames(applied)))
  # A density is a column of colData, its record and the layouts' in metadata, as scanpy keeps them in obs and uns.
  densities <- grep("^obs/.*_density", names(expected$elements), value = TRUE)
  expect_identical(sort(densities), c("obs/draw_graph_fa_3d_density_leiden_2", "obs/tsne_density_leiden_2", "obs/umap_density"))
  expect_true(all(sub("^obs/", "", densities) %in% names(SummarizedExperiment::colData(applied))))
  records <- c("tsne", "tsne_neighbors", "draw_graph", "draw_graph_3d", paste0(sub("^obs/", "", densities), "_params"))
  expect_true(all(records %in% names(S4Vectors::metadata(applied))))
  # The record: each result written, with its recipe and the elements of it the object holds.
  expect_identical(lapply(cellucid_computed_applied(applied), cellucid:::.computed_record_json), expected$record)
  # The viewer shows the object again as the session showed it: the embedding and the graph where it reads them.
  view <- cellucid:::.session_view(applied, list())
  expect_true(all(c("X_umap", "X_umap_2", "X_pca", "X_tsne", "X_draw_graph_fa", "X_draw_graph_fa_3d") %in% names(view$obsm)))
  # Again: every element is there from its result already; nothing is written.
  again <- character()
  for (branch in golden_tips) {
    report <- attr(cellucid_apply_session(applied, golden(), branch = branch, dry_run = FALSE), "cellucid_apply_report")
    expect_false(report$applied, info = branch)
    again <- c(again, computed_rows(report$plan))
  }
  expect_setequal(names(again)[again == "unchanged"], names(expected$elements))
})

test_that("the computed results are written into a Seurat object: meta.data, feature metadata, reductions, graphs, misc", {
  skip_without_seurat()
  tips <- apply_golden_tips(golden_seurat(), seurat_reader)
  removed <- unlist(lapply(computed_expected()$removed, names), use.names = FALSE)
  expect_setequal(names(tips$rows)[tips$rows == "write"], c(names(computed_expected()$elements), removed))
  expect_setequal(names(tips$rows)[tips$rows == "remove"], removed)
  applied <- tips$object
  expect_golden_elements(seurat_reader(applied), relabeled = TRUE)
  expect_s4_class(methods::slot(applied, "graphs")[["connectivities"]], "Graph")
  # The layouts are the reductions tsne, draw_graph_fa and draw_graph_fa_3d, each density a meta.data column, their
  # records in misc.
  expect_true(all(c("tsne", "umap_2", "draw_graph_fa", "draw_graph_fa_3d") %in% names(methods::slot(applied, "reductions"))))
  densities <- c("tsne_density_leiden_2", "umap_density", "draw_graph_fa_3d_density_leiden_2")
  expect_true(all(densities %in% names(methods::slot(applied, "meta.data"))))
  records <- c("tsne", "tsne_neighbors", "draw_graph", "draw_graph_3d", paste0(densities, "_params"))
  expect_true(all(records %in% names(methods::slot(applied, "misc"))))
  expect_identical(length(cellucid_computed_applied(applied)), length(computed_expected()$record))
  # The selection is the assay's variable features, which it had none of; PCA is the reduction pca of the assay.
  marked <- unlist(golden_expected()$dataset$var_names)[unlist(computed_expected()$elements[["var/highly_variable"]]$values)]
  expect_setequal(SeuratObject::VariableFeatures(applied), marked)
  expect_identical(methods::slot(methods::slot(applied, "reductions")[["pca"]], "assay.used"), "RNA")
})

test_that("the reference mapping lands as each object keeps its kinds: a factor, numbers, two reductions and a record of matrices", {
  skip_without_sce()
  skip_without_seurat()
  expected <- computed_expected()
  mapping <- Filter(function(result) identical(result$method, "ingest"), expected$record)[[1L]]
  keys <- sub("^[a-z]+/", "", unlist(mapping$keys))
  names(keys) <- c("labels", "confidence", "projection", "placement", "record")
  grids <- expected$elements[[paste0("uns/", keys[["record"]])]]$value$density
  for (reader in list(sce = sce_reader, seurat = seurat_reader)) {
    object <- if (identical(reader, sce_reader)) golden_sce() else golden_seurat()
    read <- reader(apply_golden_tips(object, reader)$object)
    obs <- read$obs()
    mapped <- !is.na(obs[[keys[["labels"]]]])
    expect_identical(sum(mapped), length(unlist(expected$scope$cells)))
    expect_identical(levels(obs[[keys[["labels"]]]]), unlist(expected$elements[[paste0("obs/", keys[["labels"]])]]$categories))
    confidence <- obs[[keys[["confidence"]]]]
    expect_true(is.double(confidence) && all(confidence[mapped] >= 0 & confidence[mapped] <= 1) && all(is.na(confidence[!mapped])))
    expect_identical(dim(read$embedding(keys[["projection"]])), c(length(mapped), as.integer(mapping$recipe$params$n_pcs)))
    expect_identical(dim(read$embedding(keys[["placement"]])), c(length(mapped), 2L))
    # Each density grid a matrix of 64 rows of the second axis's bins, row by row as the session holds it.
    record <- read$record(keys[["record"]])
    for (side in c("reference", "query")) {
      expect_identical(dim(record$density[[side]]), c(64L, 64L), info = side)
      expect_identical(as.double(t(record$density[[side]])), as.double(unlist(grids[[side]]$values)), info = side)
    }
  }
})

test_that("an object that holds its own X_pca takes neither PCA's loadings nor its record", {
  skip_without_sce()
  skip_without_seurat()
  # expected.json's apply.with: the Prepare tip on a fresh object that holds obsm['X_pca'] of its own, in the three writers.
  entry <- golden_expected()$apply$with
  expect_identical(entry$holds, list(obsm = list("X_pca")))
  sce <- golden_sce()
  SingleCellExperiment::reducedDim(sce, "PCA") <- matrix(1, ncol(sce), 2L)
  seurat <- golden_seurat()
  own <- matrix(1, ncol(seurat), 2L, dimnames = list(colnames(seurat), c("PC_1", "PC_2")))
  seurat[["pca"]] <- suppressWarnings(SeuratObject::CreateDimReducObject(embeddings = own, key = "PC_", assay = "RNA"))
  for (object in list(sce, seurat)) {
    plan <- cellucid_apply_session(object, golden(), tracker = entry$tracker, branch = entry$branch, step = entry$step)
    expect_identical(list(plan$tracker, plan$branch, plan$step), unname(entry$expect))
    expect_identical(as_json_value(lapply(plan$requires, as.list)), entry$requires)
    expect_identical(as_json_value(plan_rows(plan)), entry$rows)
    applied <- cellucid_apply_plan(plan)
    expect_identical(attr(applied, "cellucid_apply_report")$applied, entry$applied)
    if (methods::is(applied, "Seurat")) {
      pca <- methods::slot(applied, "reductions")[["pca"]]
      expect_identical(list(unname(methods::slot(pca, "cell.embeddings")), nrow(methods::slot(pca, "feature.loadings")), methods::slot(pca, "stdev")),
                       list(unname(own), 0L, numeric()))
      expect_null(methods::slot(applied, "misc")[["pca"]])
    } else {
      expect_identical(SingleCellExperiment::reducedDim(applied, "PCA", withDimnames = FALSE), matrix(1, ncol(sce), 2L))
      expect_null(S4Vectors::metadata(applied)[["pca"]])
    }
  }
})

test_that("the follows rule and the eigenvalues' with rule give the shared rows on a SingleCellExperiment and a Seurat object", {
  skip_without_sce()
  skip_without_seurat()
  # expected.json's apply.follows: the trajectory's tip (or the merge after it) on a fresh object, one that holds a
  # column or a diffusion map of its own under the key where the case says. A graph of groups and its sizes are
  # written only where their column, as the apply leaves it, holds the categories they were computed by; the
  # eigenvalues only with their eigenvectors. The computed rows are the web app's and cellucid-python's.
  cases <- golden_expected()$apply$follows
  expect_gt(length(cases), 0L)
  # What an object holds of its own: an obs column (its stored clustering's values under the key), a diffusion map.
  holding <- function(object, holds) {
    seurat <- methods::is(object, "Seurat")
    for (key in unlist(holds$obs)) {
      if (seurat) object[[key]] <- object[["leiden"]][[1L]] else SummarizedExperiment::colData(object)[[key]] <- object$leiden
    }
    for (key in unlist(holds$obsm)) {
      own <- matrix(1, ncol(object), 2L, dimnames = list(colnames(object), c("DC_1", "DC_2")))
      if (seurat) {
        object[[cellucid:::.computed_reduction_name(key, "seurat")]] <- suppressWarnings(SeuratObject::CreateDimReducObject(embeddings = own, key = "DC_", assay = "RNA"))
      } else {
        SingleCellExperiment::reducedDim(object, cellucid:::.computed_reduction_name(key, "sce")) <- own
      }
    }
    object
  }
  for (entry in cases) {
    for (object in list(golden_sce(), golden_seurat())) {
      plan <- cellucid_apply_session(holding(object, entry$holds), golden(), tracker = entry$tracker, branch = entry$branch, step = entry$step)
      expect_identical(list(plan$tracker, plan$branch, plan$step), unname(entry$expect), info = entry$name)
      expect_identical(Filter(function(row) identical(row$kind, "computed"), as_json_value(plan_rows(plan))), entry$rows, info = entry$name)
    }
  }
})

test_that("a cell and cells are written as the shared cell references say", {
  # computed_cell_refs.json: a result's cell is its row among the object's cells, from 0 (scanpy's iroot), its cells
  # the object's names of them in their order (Palantir's waypoints). An R object is in its cells' original order,
  # so the row is the position; the browser's copy of a priority-ordered file holds the fixture's other rows.
  refs <- jsonlite::read_json(testthat::test_path("fixtures", "computed_cell_refs.json"), simplifyVector = FALSE)
  expect_shared_file("tests/testthat/fixtures/computed_cell_refs.json", "tests/fixtures/computed-cell-refs.json")
  names <- unlist(refs$obs_names)
  for (element in refs$elements) {
    if (identical(element$structure, "uns.cell")) {
      written <- cellucid:::.computed_cell(list(literals = list(form = "cell", cell = element$position)), length(names), element$key)
      expect_identical(written, as.integer(refs$original[[element$key]]))
    } else {
      written <- cellucid:::.computed_cells(list(parts = list(values = as.double(unlist(element$positions)))), names, element$key)
      expect_identical(written, unlist(refs$original[[element$key]]))
    }
  }
})

test_that("a cell named by its row is the same cell once the order is restored", {
  # A row names a cell only in the order it was written in: the file's own iroot and a cell its record of computed
  # results names, at the file's priority rows (computed_cell_refs.json's priority), name the same cells once
  # cellucid_restore_original_order() puts the rows back; cells named by name stay.
  refs <- jsonlite::read_json(testthat::test_path("fixtures", "computed_cell_refs.json"), simplifyVector = FALSE)
  names <- unlist(refs$obs_names)
  rows <- as.double(unlist(refs$priority$rows))
  stored <- refs$priority
  record <- list(
    priority = list(seed = refs$seed, specVersion = 1L, nObs = refs$n, levels = cellucid:::.prefix_levels(refs$n)),
    # As an importer carries an AnnData's uns['cellucid']['computed']: JSON text.
    computed = as.character(jsonlite::toJSON(list(list(id = strrep("0", 64), method = "dpt", recipe = setNames(list(), character()), keys = list("uns/iroot_2"))), auto_unbox = TRUE))
  )
  uns <- list(iroot = as.integer(stored$iroot), iroot_2 = as.double(stored$iroot), palantir_waypoints = unlist(stored$palantir_waypoints))
  obs <- data.frame(cellucid_original_position = rows, row.names = names[rows + 1])
  objects <- list(`data frame` = obs)
  if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
    objects$SingleCellExperiment <- SingleCellExperiment::SingleCellExperiment(colData = obs)
  }
  for (kind in names(objects)) {
    object <- cellucid:::.object_with_uns(cellucid:::.object_with_record(objects[[kind]], record), uns)
    back <- cellucid_restore_original_order(object)
    cells <- if (is.data.frame(back)) rownames(back) else colnames(back)
    expect_identical(cells, names, info = kind)
    expect_identical(cellucid:::.object_uns(back, "iroot"), as.integer(refs$original$iroot), info = kind)
    expect_identical(cellucid:::.object_uns(back, "iroot_2"), as.double(refs$original$iroot), info = kind)
    expect_identical(cellucid:::.object_uns(back, "palantir_waypoints"), unlist(refs$original$palantir_waypoints), info = kind)
  }
})

test_that("a key the object holds in another letter case is never written over", {
  skip_without_sce()
  # The shared row (computed_folded_row.json: an AnnData holding obsm['x_pca']). R reads a reducedDim
  # as X_<name>, so the clash here is a reducedDim Pca, obsm['X_Pca'].
  folded <- jsonlite::read_json(testthat::test_path("fixtures", "computed_folded_row.json"), simplifyVector = FALSE)
  expect_shared_file("tests/testthat/fixtures/computed_folded_row.json", "tests/fixtures/computed-folded-row.json")
  object <- golden_sce()
  SingleCellExperiment::reducedDim(object, "Pca") <- matrix(1, ncol(object), 2L)
  plan <- cellucid_apply_session(object, golden(), branch = folded$branch)
  rows <- Filter(function(row) row$name %in% vapply(folded$rows, function(item) item$name, ""), as_json_value(plan_rows(plan)))
  want <- lapply(folded$rows, function(row) {
    if (!is.null(row$note)) row$note <- sub("obsm['x_pca']", "obsm['X_Pca']", row$note, fixed = TRUE)
    row
  })
  expect_identical(rows, want)
  expect_identical(SingleCellExperiment::reducedDimNames(cellucid_apply_plan(plan)), c("umap", "Pca"))
})

# The MuData golden: one tracker over a dataset of two modalities, rna on every cell and adt on 500 of
# them (QC metrics and PCA on rna, then gene selection on adt, then neighbors of rna's components and PAGA by
# rna's own cell types).
mudata_path <- function(name) golden_path(paste0("history_golden_mudata", name))
mudata_expected <- function() jsonlite::read_json(mudata_path(".expected.json"), simplifyVector = FALSE)

# Each modality's own cell columns, as R keeps a modality's: <key>_<modality> in the object's one cell frame,
# NA on a cell the modality did not measure.
mudata_modality_columns <- function(dataset) {
  cells <- unlist(dataset$obs_names)
  columns <- list()
  for (modality in names(dataset$mod)) {
    measured <- match(cells, unlist(dataset$mod[[modality]]$obs_names))
    for (key in names(dataset$mod[[modality]]$obs)) {
      column <- dataset$mod[[modality]]$obs[[key]]
      categories <- unlist(column$categories)
      columns[[paste0(key, "_", modality)]] <- factor(categories[unlist(column$codes)[measured] + 1L], levels = categories)
    }
  }
  columns
}

# The MuData golden's dataset as a SingleCellExperiment: rna the main experiment, adt an altExp (on every
# cell: a SingleCellExperiment's altExps have its cells; the cells adt did not measure hold zeros).
mudata_sce <- function() {
  dataset <- mudata_expected()$dataset
  object <- golden_sce(c(dataset[c("obs_names", "obs", "obsm")], list(X = dataset$mod$rna$X, var_names = dataset$mod$rna$var_names)))
  for (name in names(columns <- mudata_modality_columns(dataset))) SummarizedExperiment::colData(object)[[name]] <- columns[[name]]
  SingleCellExperiment::mainExpName(object) <- "rna"
  adt <- dataset$mod$adt
  measured <- golden_counts(adt$X, unlist(adt$var_names), unlist(adt$obs_names))
  counts <- Matrix::Matrix(0, nrow(measured), ncol(object), sparse = TRUE, dimnames = list(rownames(measured), colnames(object)))
  counts[, colnames(measured)] <- measured
  SingleCellExperiment::altExp(object, "adt") <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = counts))
  object
}

# ... and as a Seurat object of two assays, adt over the cells it measured.
mudata_seurat <- function() {
  dataset <- mudata_expected()$dataset
  cells <- unlist(dataset$obs_names)
  metadata <- data.frame(row.names = cells)
  for (name in names(dataset$obs)) {
    categories <- unlist(dataset$obs[[name]]$categories)
    metadata[[name]] <- factor(categories[unlist(dataset$obs[[name]]$codes) + 1L], levels = categories)
  }
  for (name in names(columns <- mudata_modality_columns(dataset))) metadata[[name]] <- columns[[name]]
  rna <- dataset$mod$rna
  object <- suppressWarnings(SeuratObject::CreateSeuratObject(golden_counts(rna$X, unlist(rna$var_names), cells), assay = "rna", meta.data = metadata))
  adt <- dataset$mod$adt
  object[["adt"]] <- SeuratObject::CreateAssay5Object(counts = golden_counts(adt$X, unlist(adt$var_names), unlist(adt$obs_names)))
  umap <- golden_umap(dataset)
  dimnames(umap) <- list(cells, c("umap_1", "umap_2"))
  object[["umap"]] <- suppressWarnings(SeuratObject::CreateDimReducObject(embeddings = umap, key = "umap_", assay = "rna"))
  object
}

test_that("a modality's results go where R keeps a modality's: its cell columns named after it, its genes' columns in its feature metadata", {
  skip_without_sce()
  skip_without_seurat()
  expected <- mudata_expected()
  session <- cellucid_read_session(mudata_path(".cellucid-session"))
  expect_identical(session$sha256, expected$sha256)
  for (name in c(".cellucid-session", ".expected.json")) {
    expect_shared_file(file.path("tests", "testthat", "fixtures", "history_golden", paste0("history_golden_mudata", name)),
                       file.path("tests", "fixtures", paste0("history-golden-mudata", name)))
  }
  elements <- expected$computed$elements
  for (object in list(mudata_sce(), mudata_seurat())) {
    seurat <- methods::is(object, "Seurat")
    for (entry in expected$apply$sequence) {
      plan <- cellucid_apply_session(object, session, tracker = entry$tracker, branch = entry$branch, step = entry$step, overwrite = entry$overwrite)
      expect_identical(list(plan$tracker, plan$branch, plan$step), unname(entry$expect))
      # The tip colors by cell_type, which the dataset is asked for (the expected file's requires is the
      # session header's, which names no field).
      expect_identical(as_json_value(lapply(plan$requires, as.list)), list(obs = list("cell_type"), var = list()))
      expect_identical(as_json_value(plan_rows(plan)), entry$rows, info = entry$name)
      object <- cellucid_apply_plan(plan)
      expect_identical(attr(object, "cellucid_apply_report")$applied, entry$applied, info = entry$name)
    }
    expect_identical(lapply(cellucid_computed_applied(object), cellucid:::.computed_record_json), expected$computed$record)
    # A modality's cell columns: the object's one cell frame, <key>_<modality>.
    obs <- if (seurat) methods::slot(object, "meta.data") else SummarizedExperiment::colData(object)
    var <- function(modality) {
      if (seurat) object[[modality]][[]] else SummarizedExperiment::rowData(if (modality == "rna") object else SingleCellExperiment::altExp(object, modality))
    }
    for (name in names(elements)) {
      element <- elements[[name]]
      key <- sub("^[a-z]+:[a-z]+/", "", name)
      if (startsWith(element$structure, "obs.")) {
        expect_equal(obs[[paste0(key, "_", element$modality)]], expected_column(element), tolerance = 0, info = name)
      } else if (startsWith(element$structure, "var.")) {
        expect_equal(unname(var(element$modality)[[key]]), expected_column(element), tolerance = 0, info = name)
      }
    }
    # rna is the default modality: its PCA is the dataset's (pca, PCA); adt's record is named after adt.
    want <- do.call(rbind, lapply(elements[["rna:varm/PCs"]]$rows, function(row) as.double(unlist(row))))
    rownames(want) <- unlist(expected$dataset$mod$rna$var_names)
    want <- want[rowSums(want != 0) > 0, , drop = FALSE]
    pca <- expected_value(elements[["rna:uns/pca"]]$value)
    hvg <- expected_value(elements[["adt:uns/hvg"]]$value)
    marked <- unlist(expected$dataset$mod$adt$var_names)[unlist(elements[["adt:var/highly_variable"]]$values)]
    if (seurat) {
      reduction <- methods::slot(object, "reductions")[["pca"]]
      expect_identical(methods::slot(reduction, "assay.used"), "rna")
      expect_equal(unname(methods::slot(reduction, "feature.loadings")), unname(want), tolerance = 0)
      expect_identical(rownames(methods::slot(reduction, "feature.loadings")), rownames(want))
      expect_equal(methods::slot(reduction, "stdev"), sqrt(pca$variance), tolerance = 0)
      expect_equal(methods::slot(object, "misc")[c("pca", "hvg_adt")], list(pca = pca, hvg_adt = hvg), tolerance = 0)
      expect_setequal(SeuratObject::VariableFeatures(object[["adt"]]), marked)
    } else {
      expect_identical(SingleCellExperiment::reducedDimNames(object), c("umap", "PCA"))
      embedding <- SingleCellExperiment::reducedDim(object, "PCA")
      expect_equal(attr(embedding, "rotation"), want, tolerance = 0)
      expect_equal(attr(embedding, "percentVar"), 100 * pca$variance_ratio, tolerance = 0)
      expect_equal(S4Vectors::metadata(object)[c("pca", "hvg_adt")], list(pca = pca, hvg_adt = hvg), tolerance = 0)
    }
  }
})

test_that("a modality's graph of groups is held to the modality's own column, as the browser's copy and Python plan it", {
  skip_without_sce()
  skip_without_seurat()
  expected <- mudata_expected()
  session <- cellucid_read_session(mudata_path(".cellucid-session"))
  expect_true(length(expected$apply$follows) > 0L)
  for (case in expected$apply$follows) {
    for (make in list(mudata_sce, mudata_seurat)) {
      object <- make()
      held <- if (is.null(case$column)) NULL else {
        categories <- unlist(case$column$categories)
        factor(categories[unlist(case$column$codes) + 1L], levels = categories)
      }
      if (methods::is(object, "Seurat")) {
        metadata <- methods::slot(object, "meta.data")
        metadata$cell_type_rna <- held
        methods::slot(object, "meta.data") <- metadata
      } else {
        SummarizedExperiment::colData(object)$cell_type_rna <- held
      }
      plan <- cellucid_apply_session(object, session)
      rows <- Filter(function(row) identical(row$kind, "computed"), as_json_value(plan_rows(plan)))
      expect_identical(rows, case$rows, info = paste(case$name, class(object)[[1L]]))
    }
  }
})

test_that("an element of a modality the object lacks, or of raw's genes, says why it is not applied", {
  skip_without_sce()
  # The MuData golden on an object whose second modality is another one, and a gene column of raw's genes.
  object <- mudata_sce()
  SingleCellExperiment::altExpNames(object) <- "prot"
  plan <- cellucid_apply_session(object, mudata_path(".cellucid-session"))
  rows <- plan$rows[plan$rows$name == "adt:var/highly_variable", ]
  expect_identical(rows$status, "not-applied")
  expect_identical(rows$note, paste0("mod['adt'].var['highly_variable'] is an element of the modality 'adt', which this object does not have; ",
                                     "apply the session to the MuData (or the object) it was made on."))
  raw <- cellucid:::.computed_place(object, list(slot = "raw.var", key = "highly_variable", modality = NULL, structure = "var.selection"))
  expect_identical(raw$reason, "raw.var['highly_variable'] is on the genes of the raw matrix, which an R object does not have; apply the session to the AnnData it was made on.")
  frame <- cellucid:::.computed_place(data.frame(row.names = "a"), list(slot = "var", key = "means", modality = NULL, structure = "var.numbers"))
  expect_identical(frame$reason, "A data frame holds no genes: apply the session to a Seurat object or a SingleCellExperiment to write it.")
})

test_that("a reduction is named as each package names its own", {
  expect_identical(vapply(c("X_pca", "X_umap", "X_tsne", "X_diffmap", "X_umap_2", "X_made", "DM_EigenVectors"), cellucid:::.computed_reduction_name, "",
                          kind = "sce", USE.NAMES = FALSE),
                   c("PCA", "UMAP", "TSNE", "DiffusionMap", "umap_2", "made", "DM_EigenVectors"))
  expect_identical(vapply(c("X_pca", "X_umap", "X_tsne"), cellucid:::.computed_reduction_name, "", kind = "seurat", USE.NAMES = FALSE),
                   c("pca", "umap", "tsne"))
})

# --- The rules, on small sessions --------------------------------------------------

computed_result <- function(id, elements, method = "leiden", n = 6L, scope = NULL) {
  list(
    id = id, method = method, asked = list(type = paste0("compute.", method), v = 1L, params = json_object()),
    recipe = list(method = method, params = json_object(), inputs = list(), scope = list(cells = scope, n = n), seed = 0L, keys = json_object()),
    elements = lapply(elements, function(element) list(
      slot = element$slot, key = element$key, modality = element$modality, role = element$role %||% "final", structure = element$structure,
      digest = strrep("d", 64L), about = element$about %||% json_object()
    )),
    summary = list(cells = n)
  )
}
`%||%` <- function(a, b) if (is.null(a)) b else a

computed_labels <- list(slot = "obs", key = "clusters", structure = "obs.labels",
                        literals = list(form = "column", kind = "categorical", categories = list("0", "1"), ordered = FALSE))
computed_embedding <- list(slot = "obsm", key = "X_made", structure = "obsm.embedding", literals = list(form = "array", shape = list(6L, 2L)))
computed_graph <- list(slot = "obsp", key = "connectivities", structure = "obsp.connectivities", role = "intermediate",
                       literals = list(form = "sparse", format = "csr", shape = list(6L, 6L)))
computed_record <- list(slot = "uns", key = "neighbors", structure = "uns.record", role = "intermediate",
                        literals = list(form = "value", value = list(connectivities_key = "connectivities", params = list(n_neighbors = 2L, method = "umap"))))

computed_parts <- function(element, n = 6L) {
  switch(element$slot,
    obs = list(codes = typed("Int8Array", (seq_len(n) - 1L) %% 2L)),
    obsm = list(values = typed("Float32Array", (seq_len(2L * n) - 1L) / 4)),
    obsp = list(
      indptr = typed("Int32Array", (seq_len(n + 1L) - 1L) * 2L),
      indices = typed("Int32Array", unlist(lapply(seq_len(n) - 1L, function(row) sort(c((row - 1L) %% n, (row + 1L) %% n))))),
      data = typed("Float32Array", rep(0.5, 2L * n))
    ),
    list()
  )
}

# A session of one step that lands `results`: each list(mounted, elements, cells, carried).
computed_session <- function(results, mapping = NULL, set = list(), opening = session_state()) {
  value <- list(results = lapply(results, function(result) result$mounted), inputs = json_object())
  carried <- lapply(results, function(result) {
    n <- if (is.null(result$cells)) 6L else length(result$cells)
    list(id = result$mounted$id, cells = result$cells, elements = lapply(result$elements, function(element) {
      out <- list(slot = element$slot, key = element$key, modality = element$modality, role = element$role %||% "final")
      if (isTRUE(result$carried) && !is.null(element$parts)) {
        # An element given whole: its literals and its arrays as they are.
        out$literals <- element$literals
        out$parts <- element$parts
      } else if (isTRUE(result$carried)) {
        literals <- element$literals
        if (identical(element$slot, "obsm")) literals$shape <- list(n, 2L)
        if (identical(element$slot, "obsp")) literals$shape <- list(n, n)
        out$literals <- literals
        out$parts <- computed_parts(element, n)
      }
      out
    }))
  })
  fingerprint <- small_fingerprint()
  if (!is.null(mapping)) fingerprint$dataMapping <- mapping
  path <- tempfile(fileext = ".cellucid-session")
  session_file(path, fingerprint, list(list(id = "t1", name = "Computed", root = opening,
                                            steps = list(list(type = "compute.leiden", set = c(list(computed = value), set))))),
               computed = carried, intermediates = "include")
}

mounted <- function(id, elements, cells = NULL, carried = TRUE, ...) {
  list(mounted = computed_result(id, elements, ..., n = if (is.null(cells)) 6L else length(cells), scope = if (is.null(cells)) NULL else strrep("0", 16L)),
       elements = elements, cells = cells, carried = carried)
}

test_that("a person's copy of a computed column copies it, in the type the viewer holds the field it copies", {
  skip_without_sce()
  # The step's computed results are written before its fields are planned: a copy of a computed column or obsm column
  # reads the values the apply writes (its sourceIndex, a place in the viewer's list past the object's columns, is not
  # compared). A continuous field holds float32, or float64 for an integer type wider than 16 bits
  # (data/continuous-values.js): R's integers exactly, every other number rounded to float32.
  score <- list(slot = "obs", key = "score", structure = "obs.numbers", literals = list(form = "column", kind = "numbers"),
                parts = list(values = typed("Float64Array", (0:5) / 10)))
  copy <- function(at, source_key) {
    field <- session_user_copy(paste0("user_obs_value_", at), paste0(source_key, " (copy)"), "obs", source_key)
    field$sourceField$sourceIndex <- 99L
    field
  }
  fields <- session_overlays(user_fields = list(copy(1, "score"), copy(2, "X_made[1]"), session_user_copy("user_obs_value_3", "count (copy)", "obs", "count"),
                                                session_user_copy("user_obs_value_4", "floats (copy)", "obs", "floats")))
  path <- computed_session(list(mounted(strrep("a", 64L), list(score, computed_embedding))), set = list(`field-overlays` = fields))
  data <- tiny_sce()
  data$floats <- rep(0.1, 6L)
  out <- small_apply(path, data = data, dry_run = FALSE)
  rows <- attr(out, "cellucid_apply_report")$plan$rows
  expect_identical(rows$status[rows$kind == "user-field"], rep("write", 4L))
  expect_identical(out$`score (copy)`, cellucid:::.as_float32((0:5) / 10))
  expect_identical(out$`X_made[1] (copy)`, (seq(1, 11, by = 2)) / 4)
  expect_identical(out$`count (copy)`, as.double(0:5))
  expect_identical(out$`floats (copy)`, cellucid:::.as_float32(rep(0.1, 6L)))
})

test_that("a result on every cell and one on some of them", {
  skip_without_sce()
  sub_graph <- utils::modifyList(computed_graph, list(key = "sub"))
  sub_labels <- utils::modifyList(computed_labels, list(key = "sub_clusters"))
  path <- computed_session(list(
    mounted(strrep("a", 64L), list(computed_labels, computed_embedding)),
    mounted(strrep("b", 64L), list(sub_graph, sub_labels), cells = c(1, 2, 4), method = "neighbors")
  ))
  applied <- small_apply(path, dry_run = FALSE)
  rows <- attr(applied, "cellucid_apply_report")$plan$rows
  rows <- rows[rows$kind == "computed", ]
  expect_identical(rows$name, c("obs/clusters", "obsm/X_made", "obsp/sub", "obs/sub_clusters"))
  expect_identical(rows$status, rep("write", 4L))
  expect_identical(rows$cells, c(6L, 6L, 3L, 3L))
  data <- SummarizedExperiment::colData(applied)
  expect_identical(as.character(data$clusters), rep(c("0", "1"), 3L))
  expect_equal(unname(SingleCellExperiment::reducedDim(applied, "made")), matrix((seq_len(12L) - 1L) / 4, ncol = 2L, byrow = TRUE))
  # Some cells: the others have no category and no edge; an edge names its cells by their place in the object.
  expect_identical(as.integer(data$sub_clusters) - 1L, c(NA, 0L, 1L, NA, 0L, NA))
  graph <- methods::as(SingleCellExperiment::colPair(applied, "sub", asSparse = TRUE), "TsparseMatrix")
  edges <- paste(graph@i, graph@j)
  expect_setequal(edges, c("1 2", "1 4", "2 1", "2 4", "4 1", "4 2"))
})

test_that("a key the object holds of its own is never replaced, and an earlier apply's only with overwrite", {
  skip_without_sce()
  path <- computed_session(list(mounted(strrep("a", 64L), list(computed_labels, computed_embedding, computed_record))))
  own <- tiny_sce()
  SummarizedExperiment::colData(own)$clusters <- factor(rep("mine", 6L))
  S4Vectors::metadata(own)$neighbors <- list(mine = TRUE)
  for (overwrite in c(FALSE, TRUE)) {
    plan <- small_apply(path, own, overwrite = overwrite)
    rows <- plan$rows[plan$rows$kind == "computed", ]
    expect_identical(rows$status, c("not-applied", "write", "not-applied"))
    expect_identical(rows$note[[1L]], "The object already has obs['clusters'] that Cellucid did not write; it is never replaced.")
    expect_identical(rows$note[[3L]], "The object already has uns['neighbors'] that Cellucid did not write; it is never replaced.")
  }
  applied <- small_apply(path, own, dry_run = FALSE)
  expect_identical(as.character(SummarizedExperiment::colData(applied)$clusters), rep("mine", 6L))
  # The record names what the object holds of the result, and nothing it does not.
  record <- cellucid_computed_applied(applied)
  expect_identical(lapply(record, function(entry) entry$keys), list("obsm/X_made"))

  # Another session computed other values under the same keys: kept without overwrite, replaced with it.
  first <- small_apply(path, dry_run = FALSE)
  later <- computed_session(list(mounted(strrep("b", 64L), list(computed_embedding), method = "umap")))
  kept <- small_apply(later, first)
  expect_identical(kept$rows$status[kept$rows$kind == "computed"], "not-applied")
  expect_identical(kept$rows$note[kept$rows$kind == "computed"],
                   "An earlier apply wrote obsm['X_made'] from another computation; overwrite replaces it.")
  replaced <- small_apply(later, first, overwrite = TRUE, dry_run = FALSE)
  rows <- attr(replaced, "cellucid_apply_report")$plan$rows
  expect_identical(rows$status[rows$kind == "computed"], "replace")
  expect_identical(lapply(cellucid_computed_applied(replaced), function(entry) list(entry$id, entry$keys)),
                   list(list(strrep("a", 64L), c("obs/clusters", "uns/neighbors")), list(strrep("b", 64L), "obsm/X_made")))
})

test_that("a recipe-only result is reported with how to get its values", {
  skip_without_sce()
  path <- computed_session(list(
    mounted(strrep("a", 64L), list(computed_labels)),
    mounted(strrep("b", 64L), list(computed_graph, computed_record), carried = FALSE, method = "neighbors")
  ))
  expect_null(cellucid_read_session(path)$computed[[strrep("b", 64L)]]$elements)
  applied <- small_apply(path, dry_run = FALSE)
  rows <- attr(applied, "cellucid_apply_report")$plan$rows
  rows <- rows[rows$kind == "computed", ]
  expect_identical(rows$status, c("write", "not-applied", "not-applied"))
  expect_identical(rows$note[2:3], rep(cellucid:::.computed_recipe_only_notes[["intermediate"]], 2L))
  expect_false("connectivities" %in% SingleCellExperiment::colPairNames(applied))
  expect_identical(vapply(cellucid_computed_applied(applied), function(entry) entry$id, ""), strrep("a", 64L))
})

test_that("an array a notebook pushed is written by its structure, and one not in the file says why", {
  skip_without_sce()
  # No method is looked up: an embedding and a graph a notebook pushed into the viewer are written as any
  # result of their structures, on the cells they were pushed for.
  pushed_graph <- utils::modifyList(computed_graph, list(key = "given_graph", role = "final"))
  sub <- utils::modifyList(pushed_graph, list(key = "sub"))
  path <- computed_session(list(
    mounted(strrep("a", 64L), list(computed_embedding), method = "pushed"),
    mounted(strrep("b", 64L), list(sub), cells = c(1, 2, 4), method = "pushed"),
    mounted(strrep("c", 64L), list(pushed_graph), carried = FALSE, method = "pushed")
  ))
  applied <- small_apply(path, dry_run = FALSE)
  rows <- attr(applied, "cellucid_apply_report")$plan$rows
  rows <- rows[rows$kind == "computed", ]
  expect_identical(paste(rows$name, rows$status), c("obsm/X_made write", "obsp/sub write", "obsp/given_graph not-applied"))
  expect_equal(unname(SingleCellExperiment::reducedDim(applied, "made")), matrix((seq_len(12L) - 1L) / 4, ncol = 2L, byrow = TRUE))
  graph <- methods::as(SingleCellExperiment::colPair(applied, "sub", asSparse = TRUE), "TsparseMatrix")
  expect_setequal(paste(graph@i, graph@j), c("1 2", "1 4", "2 1", "2 4", "4 1", "4 2"))
  # Nothing computes a pushed array again: the row says to push it again.
  expect_identical(rows$note[[3L]], cellucid:::.computed_recipe_only_notes[["pushed"]])
  expect_false("given_graph" %in% SingleCellExperiment::colPairNames(applied))
  expect_identical(lapply(cellucid_computed_applied(applied), function(entry) list(entry$method, entry$keys)),
                   list(list("pushed", "obsm/X_made"), list("pushed", "obsp/sub")))
})

test_that("a key the session's own results present is not asked of the dataset", {
  skip_without_sce()
  mapping <- session_mapping(
    embeddings = list(
      enabled = list(list(key = "X_made", columns = list(0L, 1L)), list(key = "X_umap", columns = list(0L, 1L))),
      defaults = list(`1d` = NULL, `2d` = list(key = "X_made", columns = list(0L, 1L)), `3d` = NULL)
    ),
    knn = "connectivities"
  )
  results <- list(mounted(strrep("a", 64L), list(computed_labels, computed_embedding, computed_graph)))
  opening <- session_state(`active-field` = list(views = list(NULL)))
  path <- computed_session(results, mapping = mapping, opening = opening,
                           set = list(`active-field` = list(views = list(list(source = "obs", key = "clusters")))))
  plan <- small_apply(path)
  # The column its state is colored by is the session's own: not among the fields the dataset is asked for.
  expect_identical(plan$requires$obs, character())
  applied <- cellucid_apply_plan(plan)
  expect_true("clusters" %in% names(SummarizedExperiment::colData(applied)))
  expect_true("made" %in% SingleCellExperiment::reducedDimNames(applied))
  expect_true("connectivities" %in% SingleCellExperiment::colPairNames(applied))
  # The same mapping in a session that computed none of it is refused: the dataset does not have those keys.
  fingerprint <- small_fingerprint()
  fingerprint$dataMapping <- mapping
  plain <- session_file(tempfile(fileext = ".cellucid-session"), fingerprint,
                        list(list(id = "t1", name = "Plain", root = session_state(), steps = list())))
  expect_error(small_apply(plain), "X_made", fixed = TRUE)
})

test_that("a computed column is renamed and relabeled as the object's own", {
  skip_without_sce()
  overlays <- session_overlays(
    renamed_fields = list(list(source = "obs", key = "clusters", name = "groups")),
    renamed_categories = list(list(source = "obs", field = "clusters", category = "1", name = "one"))
  )
  path <- computed_session(list(mounted(strrep("a", 64L), list(computed_labels))), set = list(`field-overlays` = overlays))
  applied <- small_apply(path, dry_run = FALSE)
  rows <- attr(applied, "cellucid_apply_report")$plan$rows
  rows <- rows[rows$domain %in% c("computed", "field-overlays"), ]
  expect_identical(paste(rows$kind, rows$name, rows$status),
                   c("computed obs/clusters write", "column-renamed groups write", "categories-renamed one write"))
  data <- SummarizedExperiment::colData(applied)
  expect_false("clusters" %in% names(data))
  expect_identical(as.character(data$groups), rep(c("0", "one"), 3L))
})

test_that("an object with no place for an embedding or a graph says so, and takes the rest", {
  path <- computed_session(list(mounted(strrep("a", 64L), list(computed_labels, computed_embedding, computed_graph, computed_record))))
  frame <- as.data.frame(SummarizedExperiment::colData(tiny_sce()))
  skip_without_sce()
  plain <- SummarizedExperiment::SummarizedExperiment(
    assays = list(logcounts = SummarizedExperiment::assay(tiny_sce(), "logcounts")), colData = SummarizedExperiment::colData(tiny_sce())
  )
  # A SummarizedExperiment has no embedding the session's fingerprint could name: the plan is made of the rows alone.
  value <- cellucid_step_state(cellucid_tracker(cellucid_read_session(path)), "s1")$computed
  computed <- cellucid:::.computed_plan_rows(cellucid:::.computed_decide(value, plain, cellucid_read_session(path)$computed, FALSE), plain)
  statuses <- vapply(computed$rows, function(row) row$status, "")
  expect_identical(statuses, c("write", "not-applied", "not-applied", "write"))
  expect_match(computed$rows[[2L]]$note, "A SummarizedExperiment holds no embedding", fixed = TRUE)
  expect_match(computed$rows[[3L]]$note, "A SummarizedExperiment holds no neighbor graph", fixed = TRUE)
  on_frame <- cellucid:::.computed_plan_rows(cellucid:::.computed_decide(value, frame, cellucid_read_session(path)$computed, FALSE), frame)
  expect_match(on_frame$rows[[2L]]$note, "A data frame holds no embedding", fixed = TRUE)
  written <- cellucid:::.object_with_computed(frame, on_frame$writes)
  expect_identical(as.character(written$clusters), rep(c("0", "1"), 3L))
  expect_identical(attr(written, "neighbors")$connectivities_key, "connectivities")
})

# --- A trajectory's structures, on small sessions --------------------------------------

# One element of each structure a trajectory writes, given whole (its literals and arrays), on the 6 cells
# and 2 genes of tiny_sce(): a diffusion map and its eigenvalues, a root cell, Palantir's fates (a frame),
# eigenvectors, multiscale space and waypoints (cells), and gene trends (a frame of the genes).
trajectory_element <- function(slot, key, structure, literals, parts, role = "final", about = NULL) {
  list(slot = slot, key = key, structure = structure, role = role, literals = literals, parts = parts, about = about)
}
trajectory_array <- function(key, structure, columns, role = "intermediate") {
  values <- (seq_len(6L * columns) - 1L) / 8
  trajectory_element("obsm", key, structure, list(form = "array", shape = list(6L, columns)), list(values = typed("Float32Array", values)),
                     role = role, about = list(shape = list(6L, columns)))
}
trajectory_vector <- function(key, values, type = "Float32Array") {
  trajectory_element("uns", key, "uns.eigenvalues", list(form = "value", value = list(`$part` = "values", shape = list(length(values)))),
                     list(values = typed(type, values)), role = "intermediate")
}
trajectory_fates <- trajectory_element(
  "obsm", "palantir_fate_probabilities", "obsm.table",
  list(form = "frame", shape = list(6L, 2L), columns = list("Alpha", "Beta")), list(values = typed("Float32Array", rep(c(0.25, 0.75), 6L))),
  about = list(shape = list(6L, 2L), columns = list("Alpha", "Beta"))
)
trajectory_trends <- trajectory_element(
  "varm", "gene_trends_all", "varm.table",
  list(form = "frame", shape = list(2L, 3L), columns = list("0.0", "0.5", "1.0")), list(values = typed("Float32Array", c(1, 2, 3, NaN, NaN, NaN))),
  about = list(shape = list(2L, 3L), columns = list("0.0", "0.5", "1.0"))
)
trajectory_results <- function() {
  list(
    mounted(strrep("a", 64L), list(trajectory_array("X_diffmap", "obsm.components", 3L), trajectory_vector("diffmap_evals", c(1, 0.5, 0.25))), method = "diffmap"),
    mounted(strrep("b", 64L), list(trajectory_element("uns", "iroot", "uns.cell", list(form = "cell", cell = 4L), list())), method = "dpt"),
    mounted(strrep("c", 64L), list(
      trajectory_fates,
      trajectory_element("uns", "palantir_waypoints", "uns.cells", list(form = "cells"), list(values = typed("Uint32Array", c(5, 0, 2)))),
      trajectory_array("DM_EigenVectors", "obsm.components", 2L),
      trajectory_vector("DM_EigenValues", c(1, 0.9)),
      trajectory_array("DM_EigenVectors_multiscaled", "obsm.space", 2L)
    ), method = "palantir"),
    mounted(strrep("d", 64L), list(trajectory_trends), method = "gene-trends")
  )
}

# A Seurat object of tiny_sce()'s cells, genes, columns and umap.
tiny_seurat <- function() {
  sce <- tiny_sce()
  counts <- Matrix::Matrix(SummarizedExperiment::assay(sce, "logcounts"), sparse = TRUE)
  object <- suppressWarnings(SeuratObject::CreateSeuratObject(counts = counts, meta.data = as.data.frame(SummarizedExperiment::colData(sce))))
  umap <- small_umap()
  dimnames(umap) <- list(colnames(sce), c("umap_1", "umap_2"))
  object[["umap"]] <- suppressWarnings(SeuratObject::CreateDimReducObject(embeddings = umap, key = "umap_", assay = "RNA"))
  object
}

test_that("a trajectory's structures are written where R keeps them, and read back under their own keys", {
  skip_without_sce()
  skip_without_seurat()
  path <- computed_session(trajectory_results())
  components <- matrix((seq_len(18L) - 1L) / 8, ncol = 3L, byrow = TRUE)
  fates <- matrix(rep(c(0.25, 0.75), 6L), ncol = 2L, byrow = TRUE, dimnames = list(NULL, c("Alpha", "Beta")))
  trends <- matrix(c(1, 2, 3, NaN, NaN, NaN), nrow = 2L, byrow = TRUE, dimnames = list(c("G1", "G2"), c("0.0", "0.5", "1.0")))
  for (object in list(tiny_sce(), tiny_seurat())) {
    seurat <- methods::is(object, "Seurat")
    applied <- small_apply(path, object, dry_run = FALSE)
    rows <- attr(applied, "cellucid_apply_report")$plan$rows
    rows <- rows[rows$kind == "computed", ]
    expect_identical(rows$status, rep("write", 9L))
    # A cell and cells are on no axis: their rows count no cells.
    expect_identical(rows$cells[rows$name %in% c("uns/iroot", "uns/palantir_waypoints", "uns/diffmap_evals")], rep(NA_integer_, 3L))
    uns <- if (seurat) methods::slot(applied, "misc") else S4Vectors::metadata(applied)
    # scanpy's iroot: the root's row among the object's cells, from 0; Palantir's waypoints: the cells' names.
    expect_identical(uns$iroot, 4L)
    expect_identical(uns$palantir_waypoints, c("cell_5", "cell_0", "cell_2"))
    expect_equal(uns$diffmap_evals, c(1, 0.5, 0.25))
    expect_equal(uns$DM_EigenValues, c(1, 0.9), tolerance = 1e-7)
    if (seurat) {
      reductions <- methods::slot(applied, "reductions")
      expect_true(all(c("diffmap", "DM_EigenVectors", "DM_EigenVectors_multiscaled", "palantir_fate_probabilities") %in% names(reductions)))
      expect_equal(unname(methods::slot(reductions$diffmap, "cell.embeddings")), components)
      # Seurat names the columns by the key; the fates' own names are in the reduction's misc.
      expect_identical(methods::slot(reductions$palantir_fate_probabilities, "misc")$columns, c("Alpha", "Beta"))
      expect_equal(unname(methods::slot(reductions$palantir_fate_probabilities, "cell.embeddings")), unname(fates))
      # Gene trends: misc, genes by the grid, named (Seurat's feature metadata holds no matrix).
      expect_equal(uns$gene_trends_all, trends)
    } else {
      expect_true(all(c("DiffusionMap", "DM_EigenVectors", "DM_EigenVectors_multiscaled", "palantir_fate_probabilities") %in%
                        SingleCellExperiment::reducedDimNames(applied)))
      expect_equal(unname(SingleCellExperiment::reducedDim(applied, "DiffusionMap")), components)
      expect_equal(unname(SingleCellExperiment::reducedDim(applied, "palantir_fate_probabilities")), unname(fates))
      expect_identical(colnames(SingleCellExperiment::reducedDim(applied, "palantir_fate_probabilities")), colnames(fates))
      # Gene trends: a matrix column of rowData, genes by the grid.
      expect_equal(unname(SummarizedExperiment::rowData(applied)$gene_trends_all), unname(trends))
      expect_identical(colnames(SummarizedExperiment::rowData(applied)$gene_trends_all), colnames(trends))
    }
    # Read back, the viewer shows each under the key it was written from: a key without X_ stays as it is,
    # scater's DiffusionMap is X_diffmap, and the fates are a frame of their columns.
    obsm <- cellucid:::.session_view(applied, list())$obsm
    expect_setequal(names(obsm), c("X_umap", "X_diffmap", "DM_EigenVectors", "DM_EigenVectors_multiscaled", "palantir_fate_probabilities"))
    expect_s3_class(obsm$palantir_fate_probabilities, "data.frame")
    expect_identical(names(obsm$palantir_fate_probabilities), c("Alpha", "Beta"))
    expect_equal(obsm$palantir_fate_probabilities$Beta, rep(0.75, 6L))
    # The web app's reader of the object saved with saveRDS() reads the same keys, widths and columns.
    saved <- tempfile(fileext = ".rds")
    saveRDS(applied, saved)
    by_key <- function(entries) {
      entries <- lapply(entries, function(entry) {
        if (identical(entry$kind, "frame")) entry$columns <- as.character(unlist(entry$columns)) else entry$width <- as.integer(entry$width)
        entry
      })
      entries[order(vapply(entries, function(entry) entry$key, ""))]
    }
    expect_identical(by_key(cellucid_web_obsm_of_rds(saved)), by_key(cellucid:::.obsm_entries_of(obsm)))
    unlink(saved)
    # Again: every element is there from its result already; nothing is written.
    again <- attr(small_apply(path, applied, dry_run = FALSE), "cellucid_apply_report")
    expect_false(again$applied)
    expect_identical(unique(again$plan$rows$status[again$plan$rows$kind == "computed"]), "unchanged")
  }
})

test_that("a fate table an apply wrote is shown by its columns' names, and a session colouring by one applies to the object", {
  skip_without_sce()
  applied <- small_apply(computed_session(trajectory_results()), dry_run = FALSE)
  # cellucid_view() serves the object as cellucid_prepare() writes it: the fates an obsm data frame of the terminal states.
  store <- suppressMessages(cellucid_prepare(file.path(tempfile("cellucid_fates_"), "data.zarr"), "zarr", data = applied,
                                             dataset_id = "exact", dataset_name = "Fates", priority_seed = NULL))
  attrs <- jsonlite::read_json(file.path(store, "obsm", "palantir_fate_probabilities", ".zattrs"))
  expect_identical(attrs$`encoding-type`, "dataframe")
  expect_identical(unlist(attrs$`column-order`), c("Alpha", "Beta"))
  # A session made in that viewer colours by palantir_fate_probabilities[Beta]: the object holds it, and the apply goes on.
  colored <- function(key) {
    small_session(list(set = list(`active-field` = list(views = list(list(source = "obs", key = key))))),
                  root = session_state(`active-field` = list(views = list(NULL))))
  }
  plan <- small_apply(colored("palantir_fate_probabilities[Beta]"), applied)
  expect_identical(plan$requires$obs, "palantir_fate_probabilities[Beta]")
  # By position it names nothing: the object's fates are named.
  expect_error(small_apply(colored("palantir_fate_probabilities[0]"), applied),
               "uses the obs column 'palantir_fate_probabilities[0]', which this dataset does not have", fixed = TRUE)
})

test_that("a root cell or waypoints the object does not hold, and a frame column no file can name, are the session's defect", {
  skip_without_sce()
  outside <- computed_session(list(mounted(strrep("a", 64L), list(trajectory_element("uns", "iroot", "uns.cell", list(form = "cell", cell = 6L), list())))))
  expect_error(small_apply(outside), "uns['iroot'] names a cell the object does not have", fixed = TRUE)
  waypoints <- computed_session(list(mounted(strrep("a", 64L), list(
    trajectory_element("uns", "palantir_waypoints", "uns.cells", list(form = "cells"), list(values = typed("Uint32Array", c(1, 7, 9))))
  ))))
  expect_error(small_apply(waypoints), "uns['palantir_waypoints'] names 2 cells the object does not have", fixed = TRUE)
  index <- trajectory_fates
  index$literals$columns <- list("Alpha", "_index")
  expect_error(small_apply(computed_session(list(mounted(strrep("a", 64L), list(index))))), "'_index', the name of its index", fixed = TRUE)
  folded <- trajectory_fates
  folded$literals$columns <- list("Beta", "beta")
  expect_error(small_apply(computed_session(list(mounted(strrep("a", 64L), list(folded))))), "differ only in letter case", fixed = TRUE)
})

test_that("an element with nowhere to go on a SummarizedExperiment or a data frame says why", {
  skip_without_sce()
  path <- computed_session(trajectory_results())
  value <- cellucid_step_state(cellucid_tracker(cellucid_read_session(path)), "s1")$computed
  carried <- cellucid_read_session(path)$computed
  plain <- SummarizedExperiment::SummarizedExperiment(
    assays = list(logcounts = SummarizedExperiment::assay(tiny_sce(), "logcounts")), colData = SummarizedExperiment::colData(tiny_sce())
  )
  frame <- as.data.frame(SummarizedExperiment::colData(tiny_sce()))
  for (object in list(plain, frame)) {
    rows <- cellucid:::.computed_plan_rows(cellucid:::.computed_decide(value, object, carried, FALSE), object)$rows
    statuses <- stats::setNames(vapply(rows, function(row) row$status, ""), vapply(rows, function(row) row$name, ""))
    # Eigenvectors have no place, so neither have their eigenvalues; a cell and cells are records.
    expect_identical(unname(statuses[c("obsm/X_diffmap", "uns/diffmap_evals", "obsm/palantir_fate_probabilities", "uns/iroot", "uns/palantir_waypoints")]),
                     c("not-applied", "not-applied", "not-applied", "write", "write"))
    trends <- Filter(function(row) identical(row$name, "varm/gene_trends_all"), rows)[[1L]]
    # A SummarizedExperiment keeps a table by gene in its rowData; a data frame holds no genes.
    expect_identical(trends$status, if (is.data.frame(object)) "not-applied" else "write")
    if (is.data.frame(object)) expect_identical(trends$note, "A data frame holds no genes: apply the session to a Seurat object or a SingleCellExperiment to write it.")
  }
})

# A graph of groups by obs['<groups>'] and each group's size, by `categories`.
paga_elements <- function(groups, categories) {
  about <- list(groups = groups, categories = as.list(categories))
  k <- length(categories)
  list(
    trajectory_element("uns", "paga", "uns.abstraction",
                       list(form = "value", value = list(groups = groups, connectivities = list(`$sparse` = "c", format = "csr", shape = list(k, k)))),
                       list(`c/indptr` = typed("Int32Array", c(0L, rep(1L, k))), `c/indices` = typed("Int32Array", 1L),
                            `c/data` = typed("Float32Array", 0.5)), about = about),
    trajectory_element("uns", paste0(groups, "_sizes"), "uns.sizes", list(form = "value", value = list(`$part` = "values", shape = list(k))),
                       list(values = typed("Int32Array", rep(1L, k))), about = about)
  )
}
paga_rows <- function(plan) {
  rows <- plan$rows[plan$rows$kind == "computed" & plan$rows$name != "obs/clusters", ]
  stats::setNames(paste(rows$status, rows$note), rows$name)
}
# Both rows not applied, each saying why by the categories the graph recorded and those its column holds now: the one
# rule's words, which the history golden compares across the three languages.
paga_stale <- function(groups, recorded, now) {
  rep(paste("not-applied", .computed_unaligned_note("paga", groups, length(recorded), recorded, now)), 2L)
}

test_that("a graph of groups is written only where its grouping, as the apply leaves it, has the categories it was computed by", {
  skip_without_sce()
  clusters <- mounted(strrep("a", 64L), list(computed_labels))
  by_clusters <- function(...) computed_session(list(clusters, mounted(strrep("b", 64L), paga_elements("clusters", c("0", "1")), method = "paga")), ...)
  written <- small_apply(by_clusters(), dry_run = FALSE)
  rows <- paga_rows(attr(written, "cellucid_apply_report")$plan)
  expect_identical(unname(rows), c("write NA", "write NA"))
  paga <- S4Vectors::metadata(written)$paga
  expect_identical(paga$groups, "clusters")
  expect_s4_class(paga$connectivities, "dgCMatrix")
  expect_identical(S4Vectors::metadata(written)$clusters_sizes, c(1L, 1L))
  # A category renamed counts as itself.
  renamed <- session_overlays(renamed_categories = list(list(source = "obs", field = "clusters", category = "1", name = "one")))
  expect_identical(unname(paga_rows(small_apply(by_clusters(set = list(`field-overlays` = renamed))))), c("write NA", "write NA"))
  # Two categories merged: the graph is of groups the column no longer has.
  merged <- session_overlays(renamed_categories = list(list(source = "obs", field = "clusters", category = "1", name = "0")))
  expect_identical(unname(paga_rows(small_apply(by_clusters(set = list(`field-overlays` = merged))))),
                   paga_stale("clusters", c("0", "1"), "0"))
  # The object's own clusters: the grouping is not applied, nor its graph.
  own <- tiny_sce()
  SummarizedExperiment::colData(own)$clusters <- factor(rep(c("0", "1"), 3L))
  expect_identical(unname(paga_rows(small_apply(by_clusters(), own))),
                   rep("not-applied Computed by the groups of obs['clusters'], which is not applied.", 2L))
})

test_that("a graph of groups by a column the object holds is held to that column's categories", {
  skip_without_sce()
  paga_by <- function(groups, categories) computed_session(list(mounted(strrep("b", 64L), paga_elements(groups, categories), method = "paga")))
  # tiny_sce()'s leiden has the categories 0, 1, 2.
  expect_identical(unname(paga_rows(small_apply(paga_by("leiden", c("0", "1", "2"))))), c("write NA", "write NA"))
  expect_identical(unname(paga_rows(small_apply(paga_by("leiden", c("0", "2", "1"))))),
                   paga_stale("leiden", c("0", "2", "1"), c("0", "1", "2")))
  expect_identical(unname(paga_rows(small_apply(paga_by("lineage", c("0", "1"))))),
                   rep("not-applied Computed by the groups of obs['lineage'], which this object does not have.", 2L))
  expect_identical(unname(paga_rows(small_apply(paga_by("count", c("0", "1"))))),
                   c("not-applied uns['paga'] is by the groups of obs['count'], which this dataset does not hold as categories.",
                     "not-applied uns['count_sizes'] is by the groups of obs['count'], which this dataset does not hold as categories."))
  # Renamed in the session: the column under the key once the apply's renames are made.
  renamed <- session_overlays(renamed_fields = list(list(source = "obs", key = "leiden", name = "clusters")))
  path <- computed_session(list(mounted(strrep("b", 64L), paga_elements("clusters", c("0", "1", "2")), method = "paga")),
                           set = list(`field-overlays` = renamed))
  rows <- paga_rows(small_apply(path))
  expect_identical(unname(rows[c("uns/paga", "uns/clusters_sizes")]), c("write NA", "write NA"))
})

test_that("a field that is a column of an obsm element is the object's when it holds that column, and the session's when it computed it", {
  skip_without_sce()
  made <- utils::modifyList(computed_embedding, list(about = list(shape = list(6L, 2L))))
  colored <- function(key) {
    computed_session(list(mounted(strrep("a", 64L), list(made))),
                     opening = session_state(`active-field` = list(views = list(NULL))),
                     set = list(`active-field` = list(views = list(list(source = "obs", key = key)))))
  }
  # X_made is the session's own: its columns are not asked of the dataset.
  expect_identical(small_apply(colored("X_made[1]"))$requires$obs, character())
  # The object's umap reduction is obsm['X_umap'], of two columns: X_umap[1] is held, X_umap[2] is not.
  expect_identical(small_apply(colored("X_umap[1]"))$requires$obs, "X_umap[1]")
  expect_error(small_apply(colored("X_umap[2]")), "uses the obs column 'X_umap[2]', which this dataset does not have", fixed = TRUE)
  # A copy of an obsm column's values, read as the viewer reads them.
  fields <- session_overlays(user_fields = list(session_user_copy("user_obs_value_1", "copy of umap 1", "obs", "X_umap[1]")))
  out <- cellucid_apply_plan(small_apply(small_session(list(set = list(`field-overlays` = fields)))))
  expect_identical(out$`copy of umap 1`, small_umap()[, 2L])
})

test_that("a session saved on a file applies to the object made from it, each obsm key with X_ or without", {
  skip_without_sce()
  skip_without_seurat()
  n <- 6L
  # The file's obsm: X_umap, spatial (a layout without X_) and scanvi (the latent, without X_; Suo's). The object made
  # from it holds each as the reduction the key is written as: umap (scater's UMAP), spatial and scanvi, which read
  # alone are X_spatial and X_scanvi.
  umap <- small_umap(n)
  spatial <- umap * 3 + 1
  scanvi <- cbind((seq_len(n) - 1) / 4, (n - seq_len(n)) / 2, (seq_len(n) - 1) * 3)
  sce <- tiny_sce(n)
  SingleCellExperiment::reducedDims(sce) <- list(UMAP = umap, spatial = spatial, scanvi = scanvi)
  seurat <- suppressWarnings(SeuratObject::CreateSeuratObject(Matrix::Matrix(SummarizedExperiment::assay(sce, "logcounts"), sparse = TRUE)))
  reduction <- function(values, key) {
    dimnames(values) <- list(colnames(seurat), paste0(key, seq_len(ncol(values))))
    suppressWarnings(SeuratObject::CreateDimReducObject(values, key = key, assay = "RNA"))
  }
  seurat[["umap"]] <- reduction(umap, "UMAP_")
  seurat[["spatial"]] <- reduction(spatial, "spatial_")
  seurat[["scanvi"]] <- reduction(scanvi, "scanvi_")
  enabled <- function(...) lapply(c(...), function(key) list(key = key, columns = list(0L, 1L)))
  mapping <- session_mapping(embeddings = list(enabled = enabled("X_umap", "spatial"),
                                               defaults = list(`1d` = NULL, `2d` = list(key = "spatial", columns = list(0L, 1L)), `3d` = NULL)),
                             latent = "scanvi")
  # The cell order is digested on spatial; the step colors by scanvi[1] and copies scanvi[2].
  session_of <- function(mapping, digest = cellucid:::.apply_cell_order_digest(spatial)) {
    path <- tempfile(fileext = ".cellucid-session")
    fields <- session_overlays(user_fields = list(session_user_copy("user_obs_value_1", "scanvi 2", "obs", "scanvi[2]")))
    step <- list(set = list(`field-overlays` = fields, `active-field` = list(views = list(list(source = "obs", key = "scanvi[1]")))))
    root <- session_state(mapping = mapping, `active-field` = list(views = list(NULL)))
    session_file(path, session_fingerprint(n, 2L, dataset_id = "exact", data_mapping = mapping, embedding = "spatial", digest = digest),
                 list(list(id = "t1", name = "Tracker 1", root = root, steps = list(step))))
  }
  path <- session_of(mapping)
  for (object in list(sce = sce, seurat = seurat)) {
    kind <- class(object)[[1L]]
    plan <- small_apply(path, data = object)
    expect_identical(plan$requires$obs, "scanvi[1]", info = kind)
    out <- cellucid_apply_plan(plan)
    expect_identical(unname(out$`scanvi 2`), scanvi[, 3L], info = kind)
    # Read alone, each reduction is X_<name>; read against the session, under the key it names.
    expect_identical(names(cellucid:::.session_view(object, list())$obsm), c("X_umap", "X_spatial", "X_scanvi"), info = kind)
    expect_identical(names(cellucid:::.session_view(object, list(), c("X_umap", "spatial", "scanvi"))$obsm), c("X_umap", "spatial", "scanvi"), info = kind)
    # The cell order is checked on spatial, as on the file.
    expect_error(small_apply(session_of(mapping, digest = "0123456789abcdef"), data = object),
                 "the cell-order digest of obsm['spatial'] (columns 0, 1)", fixed = TRUE, info = kind)
    # A key a reduction is read as wins: a session naming X_scanvi and scanvi (two arrays of the file) finds the
    # object's one scanvi as X_scanvi, and no scanvi.
    both <- session_mapping(embeddings = list(enabled = enabled("X_scanvi", "X_umap"),
                                              defaults = list(`1d` = NULL, `2d` = list(key = "X_umap", columns = list(0L, 1L)), `3d` = NULL)),
                            latent = "scanvi")
    expect_error(small_apply(session_of(both), data = object), "latent uses obsm['scanvi'], which this dataset does not have", fixed = TRUE, info = kind)
  }
})

# --- The structure table --------------------------------------------------------------

test_that("the structure table is the web app's byte for byte", {
  expect_shared_file("inst/computed_structures.json", "tests/fixtures/computed-structures.json")
})

test_that("every structure a method writes has a writer", {
  document <- cellucid:::.computed_structures()
  expect_identical(document$schema, 3L)
  for (name in names(document$structures)) {
    structure <- document$structures[[name]]
    expect_true(paste0(structure$form, "/", structure$axis %||% "") %in% names(cellucid:::.computed_writers),
                info = paste0(name, ": R/session-computed.R writes no ", structure$form, " on ", structure$axis %||% "nothing"))
    expect_true(startsWith(name, paste0(structure$slot, ".")), info = name)
  }
  # The golden history holds a result of every one, so each writer above is run on real values.
  expected <- computed_expected()
  elements <- c(expected$elements, unlist(unname(expected$replaced), recursive = FALSE), unlist(unname(expected$removed), recursive = FALSE))
  held <- unique(vapply(elements, function(element) element$structure, ""))
  expect_setequal(held, names(document$structures))
})
