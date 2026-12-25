# The viewer's history, live, over the channel (R/viewer-api.R "The history,
# live"): notebook turns carried by every action sent inside one, a session
# file pushed into the viewer and answered by session_loaded, every
# history_changed kept and handed to the hooks, and the history's actions as
# the generated cellucid_history_*() functions -- cellucid-python's
# viewer.turn(), viewer.load_session(), viewer.replay_session() and
# viewer.history.

history_session_file <- function() testthat::test_path("fixtures", "history_golden", "history_golden.cellucid-session")

test_that("actions inside a turn carry it, and turns do not nest", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  client <- ws_welcomed(viewer)
  inside <- list()
  turn <- cellucid_turn(viewer, "  Normalize   and cluster ", {
    inside$color <- cellucid_color_by(viewer, field = list(source = "obs", key = "cluster"))
    inside$highlight <- cellucid_highlight_cells(viewer, c("cell1", "cell2"), color = "#00ff00")
    expect_viewer_refusal(cellucid_turn(viewer, "Inner", NULL), "viewer-turn-open")
  })
  expect_match(turn, "^r-[0-9a-f]{12}$")
  after <- cellucid_history_undo(viewer)
  first <- ws_receive(client)$json
  expect_identical(list(first$requestId, first$turn, first$turnLabel), list(inside$color$id, turn, "Normalize and cluster"))
  second <- ws_receive(client)$json
  expect_identical(list(second$requestId, second$turn, second$turnLabel), list(inside$highlight$id, turn, "Normalize and cluster"))
  third <- ws_receive(client)$json
  expect_identical(list(third$action, third$turn, third$turnLabel, third$requestId), list("history.undo", NULL, NULL, after$id))
  # A turn that stops on an error closes all the same.
  broken <- structure(class = c("broken", "error", "condition"), list(message = "no", call = NULL))
  expect_error(cellucid_turn(viewer, "Broken", stop(broken)), class = "broken")
  expect_null(viewer$turn)
  expect_argument_refusal(cellucid_turn(viewer, "   ", NULL), "argument-turn-label")
  expect_argument_refusal(cellucid_turn(viewer, "QC"), "argument-required")
  ws_close(client)
})

test_that("a session pushed in is one binary frame, answered by session_loaded", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  client <- ws_welcomed(viewer)
  path <- history_session_file()
  request <- cellucid_load_session(viewer, path)
  frame <- ws_receive(client)
  expect_identical(frame$opcode, 2L)
  command <- frame$json
  expect_identical(command[c("type", "requestId", "name", "replay")],
                   list(type = "load_session", requestId = request$id, name = basename(path), replay = NULL))
  expect_identical(command$file, readBin(path, "raw", file.size(path)))
  expect_output(print(request), "waiting")
  ws_send_json(client, list(type = "session_loaded", requestId = request$id,
                            history = list(id = "t-0b7c6f0e-3c1a-4a52-9d1e-5f2b8c4a7e10", name = "Annotation"), head = "s13", report = NULL))
  expect_identical(cellucid_load_session_result(request, timeout = patience),
                   list(history = list(id = "t-0b7c6f0e-3c1a-4a52-9d1e-5f2b8c4a7e10", name = "Annotation"), head = "s13"))
  expect_viewer_refusal(cellucid_load_session_result(request), "viewer-request-collected")
  # One read before is sent as its file.
  refused <- cellucid_load_session(viewer, cellucid_read_session(path))
  expect_identical(ws_receive(client)$json[c("name", "file")], command[c("name", "file")])
  ws_send_json(client, list(type = "command_error", command = "load_session", requestId = refused$id,
                            reason = "This session was saved on another dataset.", code = NULL, kind = NULL))
  told <- expect_viewer_refusal(cellucid_load_session_result(refused, timeout = patience), "viewer-load-refused")
  expect_identical(conditionMessage(told), "The viewer did not load history_golden.cellucid-session: This session was saved on another dataset.")
  expect_null(told$kind)
  # The rule's own code, and its kind, where the viewer named them.
  refused <- cellucid_load_session(viewer, path)
  ws_receive(client)
  ws_send_json(client, list(type = "command_error", command = "load_session", requestId = refused$id,
                            reason = "This session was saved on another dataset.", code = "session-other-dataset", kind = "no-target"))
  expect_identical(expect_viewer_refusal(cellucid_load_session_result(refused, timeout = patience), "session-other-dataset")$kind, "no-target")
  expect_session_refusal(cellucid_load_session(viewer, file.path(tempdir(), "absent.cellucid-session")), "session-file-missing")

  # A file's web address is downloaded here; a refusal names its host and never the address, whose query may hold a key.
  bytes <- readBin(path, "raw", n = file.size(path))
  local_mocked_bindings(curl_fetch_memory = function(url, handle) {
    page <- grepl("/page/", url, fixed = TRUE)
    list(status_code = if (grepl("/gone/", url, fixed = TRUE)) 404L else 200L,
         type = if (page) "text/html; charset=utf-8" else "application/octet-stream", content = if (page) charToRaw("<html></html>") else bytes)
  }, .package = "curl")
  for (address in list(c("https://example.org/files/my%20islets.cellucid-session?token=secret", "my islets.cellucid-session"),
                       c("https://example.org/files/islets.cellucid-session/content", "islets.cellucid-session"),
                       c("https://example.org/files/caf%C3%A9%201.cellucid-session", "caf\u00e9 1.cellucid-session"),
                       c("https://example.org/files/caf%E9.cellucid-session", "caf%E9.cellucid-session"))) {
    cellucid_load_session(viewer, address[[1L]])
    command <- ws_receive(client)
    expect_identical(command$json$name, address[[2L]])
    expect_identical(command$json$file, bytes)
  }
  for (kind in c("gone", "page")) {
    told <- expect_session_refusal(cellucid_load_session(viewer, paste0("https://example.org/", kind, "/a.cellucid-session?token=secret")), "session-download")
    expect_match(conditionMessage(told), "example.org", fixed = TRUE)
    expect_no_match(conditionMessage(told), "secret", fixed = TRUE)
  }
  for (address in c("https://", "https://user:key@example.org/a.cellucid-session")) {
    expect_session_refusal(cellucid_load_session(viewer, address), "session-address")
  }
  ws_close(client)
})

test_that("a session replayed names what to replay, and its result has the report of every step", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  client <- ws_welcomed(viewer)
  names <- list(fields = list(list(from = "cell_type", to = "celltype")))
  request <- cellucid_replay_session(viewer, cellucid_read_session(history_session_file()), branch = "Main", mapping = names)
  command <- ws_receive(client)$json
  expect_identical(command[c("type", "replay")], list(type = "load_session", replay = list(history = NULL, branch = "Main", mapping = names)))
  report <- list(list(source = "s1", label = "Colored by \"cell_type\"", outcome = "applied", step = "s1", reason = NULL, missing = NULL, note = NULL))
  answer <- list(history = list(id = "t-2", name = "Replay of Annotation"), head = "s1", report = report)
  ws_send_json(client, c(list(type = "session_loaded", requestId = request$id), answer))
  expect_identical(cellucid_load_session_result(request, timeout = patience), answer)
  refused <- cellucid_replay_session(viewer, history_session_file(), history = "Nobody", mapping = list())
  expect_null(ws_receive(client)$json$replay$mapping)
  ws_send_json(client, list(type = "command_error", command = "load_session", requestId = refused$id,
                            reason = "There is no history \"Nobody\" in this file.", code = NULL, kind = NULL))
  told <- expect_viewer_refusal(cellucid_load_session_result(refused, timeout = patience), "viewer-load-refused")
  expect_identical(conditionMessage(told), "The viewer did not replay history_golden.cellucid-session: There is no history \"Nobody\" in this file.")
  ws_close(client)
})

test_that("every history change is kept and reaches the hooks", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  client <- ws_welcomed(viewer)
  seen <- list()
  cellucid_on(viewer, "history_changed", function(change) seen[[length(seen) + 1L]] <<- change)
  expect_null(cellucid_last_history_change(viewer))
  change <- list(type = "history_changed", kind = "step", history = "t-1", head = "s4", step = "s4", branch = "b0")
  ws_send_json(client, change)
  moved <- utils::modifyList(change, list(kind = "moved", head = "s2"))
  moved["step"] <- list(NULL)
  moved["branch"] <- list(NULL)
  ws_send_json(client, moved)
  run_loop_until(function() length(seen) == 2L)
  expect_identical(seen[[1L]], change[-1L])
  expect_identical(seen[[2L]], moved[-1L])
  expect_identical(cellucid_last_history_change(viewer), moved[-1L])
  # A kind the protocol does not have breaks it.
  ws_send_json(client, utils::modifyList(change, list(kind = "renamed")))
  expect_identical(ws_receive(client)$code, 1008L)
  ws_close(client)
})

test_that("the history's actions are the generated functions", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  client <- ws_welcomed(viewer)
  requests <- list(
    list(cellucid_history_jump(viewer, step = "s3"), "history.jump", list(step = "s3")),
    list(cellucid_history_note_add(viewer, target = list(step = "s3"), text = "Looks right."), "history.note.add",
         list(target = list(step = "s3"), text = "Looks right.")),
    list(cellucid_history_turn_undo(viewer, turn = "r-1", only_own = TRUE), "history.turn.undo", list(turn = "r-1", only_own = TRUE))
  )
  for (entry in requests) {
    command <- ws_receive(client)$json
    expect_identical(list(command$requestId, command$action, command$params), list(entry[[1L]]$id, entry[[2L]], entry[[3L]]))
  }
  ws_close(client)
})
