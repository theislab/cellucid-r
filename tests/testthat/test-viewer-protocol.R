# The viewer channel's declarations, against the shared protocol fixture.
#
# tests/testthat/fixtures/viewer_protocol.json is a byte-identical copy of the
# web app's tests/fixtures/viewer-protocol.json (its home, written by
# assets/js/data/viewer-protocol.js, the source of truth) and of
# cellucid-python's tests/fixtures/viewer_protocol.json; each package's test
# compares its copy with the web repository's file. R receives events and
# sends commands, so
# it must accept every example event and binary event, and produce every
# example command -- a binary action byte for byte.

protocol_fixture <- function() cellucid_read_fixture("viewer_protocol.json")

hex_raw <- function(hex) {
  as.raw(strtoi(substring(hex, seq(1, nchar(hex), 2), seq(2, nchar(hex), 2)), 16L))
}

raw_hex <- function(bytes) paste(as.character(bytes), collapse = "")

test_that("the viewer protocol is the web app's, byte for byte", {
  expect_shared_file("tests/testthat/fixtures/viewer_protocol.json", "tests/fixtures/viewer-protocol.json")
})

test_that("the viewer protocol is of the schema this package speaks", {
  expect_identical(protocol_fixture()$schema, cellucid:::.viewer_protocol_schema)
  expect_identical(cellucid:::.viewer_hello_fields, as.character(unlist(protocol_fixture()$channel$hello)))
})

test_that("R declares exactly the fixture's channel, commands and events", {
  fixture <- protocol_fixture()
  strings <- function(x) lapply(x, function(keys) as.character(unlist(keys)))
  expect_identical(cellucid:::.viewer_channel_path, fixture$channel$path)
  expect_identical(as.list(cellucid:::.viewer_close_codes), fixture$channel$closeCodes)
  expect_identical(cellucid:::.viewer_command_fields, strings(fixture$commands))
  expect_identical(cellucid:::.viewer_binary_command_fields, strings(fixture$binaryCommands))
  expect_identical(cellucid:::.viewer_event_fields, strings(fixture$events))
  expect_identical(cellucid:::.viewer_binary_event_fields, strings(fixture$binaryEvents))
  expect_identical(cellucid:::.viewer_action_type_pattern, fixture$action$typePattern)
  expect_identical(cellucid:::.viewer_action_array_fields, as.character(unlist(fixture$action$arrayFields)))
  expect_identical(cellucid:::.viewer_action_step_fields, as.character(unlist(fixture$action$stepFields)))
  expect_identical(as.list(cellucid:::.viewer_action_unrecorded), fixture$action$unrecorded)
  expect_identical(cellucid:::.viewer_history_change_kinds, as.character(unlist(fixture$history$changeKinds)))
  expect_identical(cellucid:::.viewer_session_loaded_history_fields, as.character(unlist(fixture$history$sessionLoadedHistoryFields)))
  expect_identical(cellucid:::.viewer_data_mapping_origins, as.character(unlist(fixture$dataMappingOrigins)))
  expect_identical(cellucid:::.viewer_result_meta_fields, lapply(fixture$results$kinds, function(keys) as.character(unlist(keys))))
  expect_identical(cellucid:::.viewer_highlight_tools, as.character(unlist(fixture$results$highlightTools)))
  expect_identical(cellucid:::.viewer_result_origins, as.character(unlist(fixture$results$origins)))
  expect_identical(cellucid:::.viewer_unsent_reasons, as.character(unlist(fixture$results$unsentReasons)))
  expect_setequal(names(cellucid:::.unsent_words), cellucid:::.viewer_unsent_reasons)
  expect_identical(as.list(cellucid:::.viewer_value_types), fixture$results$valueTypes)
  expect_identical(cellucid:::.viewer_result_epoch_pattern, fixture$results$epochPattern)
  expect_gte(cellucid:::.viewer_reason_limit, fixture$commandErrorReasonLimit)
  # An agent command's connection and its id; names of any length.
  expect_identical(cellucid:::.viewer_agent_connection_fields, as.character(unlist(fixture$agent$connectionFields)))
  expect_identical(cellucid:::.viewer_agent_connection_id_pattern, fixture$agent$connectionIdPattern)
  expect_null(fixture$agent$nameLimit)
  expect_setequal(cellucid:::.viewer_agent_events, grep("^agent_", c(names(fixture$events), names(fixture$binaryEvents)), value = TRUE))
  # GET /_cellucid/protocol: the protocol's number, every command R sends, and
  # every event R accepts (an action's answer included).
  document <- jsonlite::fromJSON(cellucid:::.json_text(cellucid:::.viewer_protocol_document()), simplifyVector = FALSE)
  expect_identical(document, fixture$protocolDocument)
  expect_identical(unlist(document$commands), c(
    "action", "agent_answer", "agent_call", "agent_cancel", "agent_list", "debug_snapshot", "freeze", "load_session",
    "ping", "requestSessionBundle", "take_files"
  ))
  expect_true(all(c("action_result", "action_file", "history_changed", "session_loaded", "agent_tools", "agent_result", "agent_asking",
                    "agent_answered") %in% unlist(document$events)))
})

test_that("a handler takes every event of the fixture but an agent app's and a file, and a misspelt one is refused", {
  # cellucid-python's hooks take the same names (cellucid.jupyter.HOOK_EVENTS),
  # pinned to the same fixture. A misspelt event is refused by name: never
  # partially matched (match.arg()), never in R's generic words.
  fixture <- protocol_fixture()
  events <- setdiff(c(names(fixture$events), names(fixture$binaryEvents)), "action_file")
  expect_setequal(cellucid:::.hook_events(), c(grep("^agent_", events, value = TRUE, invert = TRUE), "message"))
  viewer <- new.env()
  class(viewer) <- "cellucid_viewer"
  for (event in list("selections", "sel", "agent_result", 1, NA_character_, c("click", "hover"))) {
    expect_argument_refusal(cellucid_on(viewer, event, identity), "argument-event")
    expect_argument_refusal(cellucid_off(viewer, event), "argument-event")
  }
})

test_that("every example event of the fixture is accepted", {
  fixture <- protocol_fixture()
  for (event in fixture$examples$events) {
    text <- as.character(jsonlite::toJSON(event, auto_unbox = TRUE, null = "null", digits = NA))
    parsed <- cellucid:::.parse_viewer_event(text)
    expect_identical(parsed$type, event$type)
    expect_setequal(names(parsed$payload), setdiff(names(event), "type"))
  }
  hello <- fixture$examples$hello
  parsed <- cellucid:::.parse_viewer_hello(as.character(jsonlite::toJSON(hello, auto_unbox = TRUE)))
  expect_identical(parsed$viewerToken, hello$viewerToken)
})

test_that("every example binary event of the fixture is decoded", {
  types <- character()
  for (example in protocol_fixture()$examples$binaryEvents) {
    parsed <- cellucid:::.parse_viewer_binary_event(hex_raw(example$hex))
    expect_identical(parsed$type, example$header$type)
    types <- c(types, parsed$type)
    if (identical(parsed$type, "selection")) {
      expect_equal(parsed$payload$cells, as.numeric(unlist(example$cells)))
      expect_identical(parsed$payload$source, example$header$source)
    } else if (identical(parsed$type, "result")) {
      expected_cells <- if (is.null(example$cells)) NULL else as.numeric(unlist(example$cells))
      expect_equal(parsed$payload$cells, expected_cells, info = example$header$kind)
      expect_equal(parsed$payload$values, if (is.null(example$values)) NULL else as.numeric(unlist(example$values)), info = example$header$kind)
      expect_identical(parsed$payload$kind, example$header$kind)
    } else if (identical(parsed$type, "action_result")) {
      # The outcome is the body's UTF-8 JSON, as jsonlite reads JSON.
      expect_identical(parsed$payload$requestId, example$header$requestId)
      expect_identical(parsed$payload$step, example$header$step)
      expect_identical(parsed$payload$unrecorded, example$header$unrecorded)
      expect_identical(as.list(parsed$payload$said), example$header$said)
      expect_identical(parsed$payload$outcome, example$outcome)
    } else if (parsed$type %in% c("agent_tools", "agent_result")) {
      # The body is UTF-8 JSON: the tools, or the call's MCP tool result.
      key <- if (identical(parsed$type, "agent_tools")) "tools" else "result"
      expect_identical(parsed$payload$requestId, example$header$requestId)
      expect_identical(parsed$payload[[key]], example$body)
    } else {
      expect_identical(rawToChar(parsed$body), example$bodyText)
      expect_identical(parsed$payload$requestId, example$header$requestId)
    }
  }
  expect_setequal(types, names(cellucid:::.viewer_binary_event_fields))
})

test_that("every example command is produced, a binary action byte for byte", {
  for (command in protocol_fixture()$examples$commands) {
    frame <- if (identical(command$type, "action")) {
      cellucid:::.encode_viewer_action(command$requestId, command$action, command$params, command$turn, command$turnLabel)
    } else {
      cellucid:::.viewer_command_frame(command)
    }
    expect_true(is.character(frame), info = command$type)
    expect_identical(jsonlite::fromJSON(frame, simplifyVector = FALSE), command, info = frame)
  }
  # A binary action: the header's params with each array placed at its path
  # (its key appended, as JavaScript appends one), encoded as the web app's
  # encodeViewerAction encodes it -- compact JSON in key order, padded with
  # spaces to 4 bytes, then each array little-endian.
  examples <- protocol_fixture()$examples$binaryCommands
  expect_length(examples, 8L)
  for (example in examples) {
    if (identical(example$header$type, "load_session")) {
      # A session file pushed in: the header, then the file's bytes.
      frame <- cellucid:::.encode_viewer_load_session(example$header$requestId, example$header$name, example$header$replay, charToRaw(example$bodyText))
      expect_identical(raw_hex(frame), example$hex)
      next
    }
    params <- example$header$params
    for (array in example$arrays) {
      params <- place_at(params, array$path, cellucid:::.typed_array(as.numeric(unlist(array$elements)), array$type))
    }
    frame <- cellucid:::.encode_viewer_action(example$header$requestId, example$header$action, params, example$header$turn,
                                              example$header$turnLabel)
    expect_identical(raw_hex(frame), example$hex, info = example$header$requestId)
    header_length <- readBin(frame[1:4], "integer", size = 4L, endian = "little")
    expect_identical(header_length %% 4L, 0L)
  }
})

test_that("ready names the dimension shown, or null when no embedding is shown", {
  # A dataset that stores no embedding opens with nothing drawn.
  for (dimensions in c("1", "3", "null")) {
    parsed <- cellucid:::.parse_viewer_event(paste0("{\"type\":\"ready\",\"n_cells\":5,\"n_obs\":5,\"dimensions\":", dimensions, "}"))
    expect_identical(parsed$type, "ready")
    if (identical(dimensions, "null")) expect_null(parsed$payload$dimensions) else expect_equal(parsed$payload$dimensions, as.numeric(dimensions))
  }
})

test_that("frames that break the protocol are refused by the code of the rule", {
  refused <- function(text, code) expect_protocol_refusal(cellucid:::.parse_viewer_event(text), code, info = text)
  refused("not json", "protocol-text-frame")
  refused("[1, 2]", "protocol-text-frame")
  refused("{\"type\":\"mystery\"}", "host-event-type")
  refused("{\"type\":\"selection\",\"source\":\"lasso\"}", "protocol-binary-event-as-text")
  refused("{\"type\":\"ready\",\"n_cells\":10,\"dimensions\":2}", "record-keys")
  refused("{\"type\":\"ready\",\"n_cells\":10,\"n_obs\":10,\"dimensions\":4}", "host-ready-dimensions")
  refused("{\"type\":\"ready\",\"n_cells\":10,\"n_obs\":10,\"dimensions\":0}", "host-ready-dimensions")
  refused("{\"type\":\"ready\",\"n_cells\":10,\"n_obs\":10,\"dimensions\":true}", "host-ready-dimensions")
  refused("{\"type\":\"ready\",\"n_cells\":10,\"n_obs\":10,\"dimensions\":\"2\"}", "host-ready-dimensions")
  refused("{\"type\":\"ready\",\"n_cells\":10,\"n_obs\":10}", "record-keys")
  refused("{\"type\":\"ready\",\"n_cells\":-1,\"n_obs\":10,\"dimensions\":2}", "host-integer")
  refused("{\"type\":\"ready\",\"n_cells\":11,\"n_obs\":10,\"dimensions\":2}", "protocol-ready-cells")
  refused("{\"type\":\"color_by\",\"field\":\"x\",\"source\":null,\"symbol\":null,\"cells_read\":null}", "host-color-by-pair")
  refused("{\"type\":\"color_by\",\"field\":\"x\",\"source\":\"obs\",\"symbol\":\"X\",\"cells_read\":null}", "host-color-by-symbol")
  refused("{\"type\":\"color_by\",\"field\":\"x\",\"source\":\"obs\",\"symbol\":null,\"cells_read\":5}", "host-color-by-cells")
  refused("{\"type\":\"color_by\",\"field\":\"x\",\"source\":\"var\",\"label\":null}", "record-keys")
  refused("{\"type\":\"result_removed\",\"epoch\":\"0123456789abcdef\",\"revision\":0,\"kind\":\"highlight\",\"id\":\"h\"}",
          "protocol-result-revision")
  refused("{\"type\":\"result_removed\",\"epoch\":\"0123456789ABCDEF\",\"revision\":1,\"kind\":\"highlight\",\"id\":\"h\"}",
          "host-result-removal-epoch")
  refused("{\"type\":\"results\",\"requestId\":null,\"revision\":1,\"nObs\":3,\"items\":[{\"kind\":\"nope\",\"id\":\"a\",\"revision\":1}]}",
          "record-keys")
  refused("{\"type\":\"results\",\"epoch\":\"0123456789abcdef\",\"dataset\":null,\"revision\":1,\"nObs\":3,\"items\":[{\"kind\":\"highlight\",\"id\":\"a\",\"revision\":1}]}",
          "host-results-other-dataset")
  refused("{\"type\":\"click\",\"cell\":1,\"button\":3,\"shift\":false,\"ctrl\":false}", "host-click-button")
  refused("{\"type\":\"hover\",\"cell\":1,\"position\":{\"x\":1,\"y\":2}}", "record-keys")
  # A command_error names its command, the request it refused (or null), why, the rule it broke and its kind
  # (one word each, or null).
  error_frame <- function(...) {
    frame <- list(type = "command_error", command = "action", requestId = "r1", reason = "x",
                  code = "no-such-field", kind = "no-target")
    changes <- list(...)
    frame[names(changes)] <- changes
    as.character(jsonlite::toJSON(frame, auto_unbox = TRUE, null = "null"))
  }
  accepted <- cellucid:::.parse_viewer_event(error_frame())$payload
  expect_identical(list(accepted$code, accepted$kind), list("no-such-field", "no-target"))
  expect_null(cellucid:::.parse_viewer_event(error_frame(code = NULL, kind = NULL))$payload$code)
  refused(error_frame(command = "nope"), "host-command-failure-type")
  refused("{\"type\":\"command_error\",\"command\":\"action\",\"reason\":\"x\",\"code\":null,\"kind\":null}", "record-keys")
  refused(error_frame(requestId = ""), "host-text")
  refused(error_frame(requestId = 7), "host-text")
  refused(error_frame(command = "ping", requestId = NULL, reason = strrep("x", cellucid:::.viewer_reason_limit + 1L)), "protocol-command-error-reason")
  refused(error_frame(code = ""), "host-text")
  refused(error_frame(code = "no such field"), "host-text")
  refused(error_frame(kind = 7), "host-text")
  refused("{\"type\":\"command_error\",\"command\":\"action\",\"requestId\":\"r1\",\"reason\":\"x\"}", "record-keys")
  # A command that is not the protocol's.
  refused(error_frame(command = "setColorBy", requestId = NULL), "host-command-failure-type")
  refused("{\"type\":\"data_mapping\",\"requestId\":\"r1\",\"origin\":\"notebook\",\"mapping\":{\"kind\":\"anndata\"}}", "record-keys")
  refused("{\"type\":\"data_mapping\",\"origin\":\"nowhere\",\"mapping\":{\"kind\":\"anndata\"}}", "host-data-mapping-origin")
  refused("{\"type\":\"pong\",\"requestId\":\"r1\",\"t\":1,\"viewerId\":\"v\"}", "record-keys")
  # A history change names a kind of the protocol, the history and the step shown.
  change <- "{\"type\":\"history_changed\",\"kind\":\"%s\",\"history\":%s,\"head\":\"s2\",\"step\":null,\"branch\":%s}"
  expect_identical(cellucid:::.parse_viewer_event(sprintf(change, "moved", "\"t-1\"", "null"))$payload$branch, NULL)
  expect_protocol_refusal(cellucid:::.parse_viewer_event(sprintf(change, "renamed", "\"t-1\"", "null")), "protocol-history-changed-kind")
  expect_protocol_refusal(cellucid:::.parse_viewer_event(sprintf(change, "moved", "null", "null")), "protocol-history-changed-id")
  expect_protocol_refusal(cellucid:::.parse_viewer_event(sprintf(change, "moved", "\"t-1\"", "7")), "protocol-history-changed-id")
  expect_protocol_refusal(cellucid:::.parse_viewer_event("{\"type\":\"history_changed\",\"kind\":\"moved\",\"history\":\"t-1\",\"head\":\"s2\"}"),
                          "protocol-history-changed")
  loaded <- "{\"type\":\"session_loaded\",\"requestId\":\"l1\",\"history\":%s,\"head\":\"s9\",\"report\":null}"
  expect_identical(cellucid:::.parse_viewer_event(sprintf(loaded, "{\"id\":\"t-1\",\"name\":\"T cell analysis\"}"))$payload$head, "s9")
  refused(sprintf(loaded, "{\"id\":\"t-1\"}"), "record-keys")
  refused(sprintf(loaded, "\"t-1\""), "record-type")
  schema <- cellucid:::.viewer_protocol_schema
  expect_protocol_refusal(cellucid:::.parse_viewer_hello(sprintf("{\"type\":\"hello\",\"viewerId\":\"a\",\"schema\":%d}", schema)),
                          "protocol-hello")
  # The hello of another release: only what says whose it is and its number is read of it.
  expect_null(cellucid:::.parse_viewer_hello("{\"type\":\"hello\",\"viewerId\":\"a\"}")$schema)
  expect_identical(cellucid:::.parse_viewer_hello(sprintf("{\"type\":\"hello\",\"schema\":%d,\"more\":1}", schema + 1L))$schema, schema + 1L)

  header <- charToRaw("{\"type\":\"selection\",\"source\":\"lasso\"}")
  frame <- function(cells) c(cellucid:::.encode_uint32(length(header)), header, cellucid:::.encode_uint32(cells))
  expect_protocol_refusal(cellucid:::.parse_viewer_binary_event(frame(c(3, 2))), "protocol-cells-order")
  expect_protocol_refusal(cellucid:::.parse_viewer_binary_event(frame(c(1, 1))), "protocol-cells-order")
  expect_protocol_refusal(cellucid:::.parse_viewer_binary_event(frame(numeric(0))), "protocol-cells-empty")
  expect_protocol_refusal(cellucid:::.parse_viewer_binary_event(c(frame(1), as.raw(0))), "protocol-cells-type")
  # A frame's own rules, by the code the web app's frame reader gives each.
  sized <- function(text) {
    bytes <- if (is.raw(text)) text else charToRaw(text)
    c(cellucid:::.encode_uint32(length(bytes)), bytes)
  }
  result_header <- paste0("{\"type\":\"result\",\"epoch\":\"", strrep("0", 16), "\",\"revision\":1,",
                          "\"kind\":\"highlight\",\"id\":\"g1\",\"nObs\":3,\"meta\":{},\"cells\":1}")
  frames <- list(
    "protocol-frame-short" = as.raw(c(7, 0)),
    "protocol-frame-header-length" = as.raw(c(200, 0, 0, 0, 1)),
    "protocol-frame-header-length" = c(cellucid:::.encode_uint32(1), charToRaw("{")),
    "protocol-frame-header-json" = sized(as.raw(c(0xff, 0xfe))),
    "protocol-frame-header-json" = sized("{x}"),
    "protocol-frame-header-json" = sized("[1]"),
    "protocol-event-header" = sized("{\"type\":\"selection\"}"),
    "protocol-event-header" = sized("{\"source\":\"lasso\"}"),
    "protocol-event-header" = sized("{\"type\":\"hover\",\"cell\":1,\"position\":null}"),
    "protocol-result-header" = sized(result_header)
  )
  for (index in seq_along(frames)) {
    expect_protocol_refusal(cellucid:::.parse_viewer_binary_event(frames[[index]]), names(frames)[[index]], info = index)
  }
  # A cell an event names is one of the dataset's (the viewer's 3 cells).
  three <- list(n_cells = 3)
  expect_protocol_refusal(cellucid:::.check_event_cells(three, list(type = "hover", payload = list(cell = 3))), "protocol-cells-range")
  expect_protocol_refusal(cellucid:::.check_event_cells(three, list(type = "selection", payload = list(cells = c(0, 7)))),
                          "protocol-cells-range")
  expect_identical(cellucid:::.check_event_cells(three, list(type = "click", payload = list(cell = 2)))$type, "click")

  # An action's answer: exact header keys, a step of exactly {id, label} or
  # null, a body of one UTF-8 JSON value.
  answer <- function(header, body) {
    bytes <- charToRaw(header)
    c(cellucid:::.encode_uint32(length(bytes)), bytes, body)
  }
  ok <- answer("{\"type\":\"action_result\",\"requestId\":\"a1\",\"step\":null,\"unrecorded\":null,\"said\":[]}", charToRaw("null"))
  expect_null(cellucid:::.parse_viewer_binary_event(ok)$payload$outcome)
  # Why a change made no step: one of the closed set, never beside a step.
  for (reason in names(cellucid:::.viewer_action_unrecorded)) {
    said <- answer(paste0("{\"type\":\"action_result\",\"requestId\":\"a1\",\"step\":null,\"unrecorded\":\"", reason, "\",\"said\":[]}"), charToRaw("null"))
    expect_identical(cellucid:::.parse_viewer_binary_event(said)$payload$unrecorded, reason)
  }
  refused_binary <- function(frame, code) expect_protocol_refusal(cellucid:::.parse_viewer_binary_event(frame), code)
  refused_binary(answer("{\"type\":\"action_result\",\"requestId\":\"a1\",\"step\":null,\"unrecorded\":null,\"said\":[]}", raw(0)), "protocol-body-json")
  refused_binary(answer("{\"type\":\"action_result\",\"requestId\":\"a1\",\"step\":null,\"unrecorded\":null,\"said\":[]}", charToRaw("{nope")), "protocol-body-json")
  refused_binary(answer("{\"type\":\"action_result\",\"requestId\":\"a1\",\"step\":null,\"unrecorded\":null,\"said\":[]}", as.raw(c(0x22, 0xff, 0x22))), "protocol-body-json")
  refused_binary(answer("{\"type\":\"action_result\",\"requestId\":\"a1\",\"step\":{\"id\":\"s1\"},\"unrecorded\":null,\"said\":[]}", charToRaw("null")), "record-keys")
  refused_binary(answer("{\"type\":\"action_result\",\"requestId\":\"\",\"step\":null,\"unrecorded\":null,\"said\":[]}", charToRaw("null")), "host-text")
  refused_binary(answer("{\"type\":\"action_result\",\"requestId\":\"a1\"}", charToRaw("null")), "protocol-event-header")
  refused_binary(answer("{\"type\":\"action_result\",\"requestId\":\"a1\",\"step\":null}", charToRaw("null")), "protocol-event-header")
  refused_binary(answer("{\"type\":\"action_result\",\"requestId\":\"a1\",\"step\":null,\"unrecorded\":\"forgotten\",\"said\":[]}", charToRaw("null")), "host-action-unrecorded")
  refused_binary(answer("{\"type\":\"action_result\",\"requestId\":\"a1\",\"step\":null,\"unrecorded\":3,\"said\":[]}", charToRaw("null")), "host-action-unrecorded")
  refused_binary(answer("{\"type\":\"action_result\",\"requestId\":\"a1\",\"step\":{\"id\":\"s1\",\"label\":\"Colored\"},\"unrecorded\":\"unchanged\",\"said\":[]}", charToRaw("null")), "host-action-unrecorded-step")
  refused_binary(answer("{\"type\":\"result\",\"requestId\":null,\"epoch\":\"0123456789abcdef\",\"revision\":1,\"kind\":\"visibility\",\"id\":\"visible\",\"nObs\":1,\"meta\":{},\"cells\":null,\"values\":null}", raw(0)), "protocol-result-header")
})

test_that("every event of the shared table is refused by its code, as cellucid-python refuses it", {
  expect_shared_file("tests/testthat/fixtures/viewer_event_refusals.json", "tests/fixtures/viewer_event_refusals.json",
                     repository = "cellucid-python")
  for (case in cellucid_read_fixture("viewer_event_refusals.json")$cases) {
    read <- if (is.null(case$header)) {
      function() cellucid:::.parse_viewer_event(case$text)
    } else {
      header <- charToRaw(case$header)
      function() cellucid:::.parse_viewer_binary_event(c(cellucid:::.encode_uint32(length(header)), header, charToRaw(case$body)))
    }
    expect_protocol_refusal(read(), case$code, info = case$name)
  }
})

test_that("a categorical result carries the colors it is shown in, one a category", {
  # The colors of the view in focus: one lowercase #rrggbb a
  # category, in the categories' order; a pull writes them with the column.
  categorical <- function(colors) {
    header <- list(type = "result", epoch = "0123456789abcdef", revision = 1, kind = "categorical", id = "user_cat_1", nObs = 3,
                   meta = list(key = "stage", categories = list("early", "late"), colors = colors, origin = "user"),
                   cells = NULL, values = "uint8")
    bytes <- charToRaw(as.character(jsonlite::toJSON(header, auto_unbox = TRUE, null = "null", digits = NA)))
    c(cellucid:::.encode_uint32(length(bytes)), bytes, as.raw(c(0, 1, 255)))
  }
  decoded <- cellucid:::.parse_viewer_binary_event(categorical(list("#808080", "#008080")))$payload
  expect_identical(unlist(decoded$meta$colors), c("#808080", "#008080"))
  expect_identical(as.double(decoded$values), c(0, 1, 255))
  for (colors in list(list("#808080"), list("#808080", "#008080", "#000000"), list("#808080", "#00808G"),
                      list("#808080", "#00FF00"), list("#808080", "#0f0"), list("#808080", 7), list())) {
    expect_protocol_refusal(cellucid:::.parse_viewer_binary_event(categorical(colors)), "protocol-categorical-colors")
  }
  # A categorical without its colors is not the protocol's.
  header <- list(type = "result", epoch = "0123456789abcdef", revision = 1, kind = "categorical", id = "user_cat_1", nObs = 3,
                 meta = list(key = "stage", categories = list("early", "late"), origin = "user"), cells = NULL, values = "uint8")
  bytes <- charToRaw(as.character(jsonlite::toJSON(header, auto_unbox = TRUE, null = "null", digits = NA)))
  expect_protocol_refusal(cellucid:::.parse_viewer_binary_event(c(cellucid:::.encode_uint32(length(bytes)), bytes, as.raw(c(0, 1, 255)))),
                          "protocol-result-meta")
})

test_that("a result that breaks a rule the web app holds is refused by the web app's code for it", {
  result <- function(..., meta = list(label = "Lasso", tool = "lasso", pageId = "p1", pageName = "Page 1", color = "#0077c8",
                                      enabled = TRUE),
                     body = cellucid:::.encode_uint32(0)) {
    header <- list(type = "result", epoch = "0123456789abcdef", revision = 1, kind = "highlight", id = "g1", nObs = 3,
                   meta = meta, cells = 1, values = NULL)
    changes <- list(...)
    header[names(changes)] <- changes
    bytes <- charToRaw(as.character(jsonlite::toJSON(header, auto_unbox = TRUE, null = "null", digits = NA)))
    c(cellucid:::.encode_uint32(length(bytes)), bytes, body)
  }
  parse <- cellucid:::.parse_viewer_binary_event
  expect_equal(parse(result())$payload$cells, 0)
  categorical <- list(key = "stage", categories = list("early", "late"), colors = list("#808080", "#008080"), origin = "user")
  continuous <- list(key = "score", origin = "user")
  given <- list(history = "t-1", branch = "b0", step = "s4", columns = list(list(key = "leiden", name = "cell_type")),
                categories = list(list(column = "leiden", category = "0", name = "T cell")))
  expect_identical(parse(result(kind = "names", id = "names", meta = given, cells = 0, body = raw(0)))$payload$meta, given)
  with <- function(meta, ...) {
    changes <- list(...)
    meta[names(changes)] <- changes
    meta
  }
  cases <- list(
    list(result(epoch = "0123"), "protocol-result-epoch"),
    list(result(revision = 0), "protocol-result-revision"),
    list(result(kind = "lasso"), "protocol-result-kind"),
    list(result(id = ""), "protocol-result-id"),
    list(result(nObs = -1), "protocol-result-n-obs"),
    list(result(cells = "1"), "protocol-result-cells"),
    list(result(values = "int8"), "protocol-result-values"),
    list(result(undeclared = 1), "protocol-result-header"),
    list(result(meta = list(label = "Lasso")), "protocol-result-meta"),
    list(result(kind = "continuous", meta = list(key = "score", origin = "nobody"), cells = NULL, values = "float32",
                body = writeBin(c(0, 0, 0), raw(), size = 4L, endian = "little")), "protocol-result-origin"),
    list(result(meta = list(label = "Lasso", tool = "pen", pageId = "p1", pageName = "Page 1", color = "#0077c8", enabled = TRUE)),
         "protocol-highlight-label"),
    list(result(meta = list(label = "Lasso", tool = "lasso", pageId = "page 1", pageName = "Page 1", color = "#0077c8", enabled = TRUE)),
         "protocol-highlight-page"),
    list(result(meta = list(label = "Lasso", tool = "lasso", pageId = "p1", pageName = "Page 1", color = "#0077c8", enabled = 1)),
         "protocol-highlight-color"),
    list(result(cells = 0, body = raw(0)), "protocol-highlight-cells"),
    list(result(cells = 2, body = cellucid:::.encode_uint32(c(2, 1))), "protocol-cells-order"),
    list(result(body = cellucid:::.encode_uint32(3)), "protocol-cells-range"),
    list(result(kind = "categorical", id = "stage", meta = with(categorical, categories = list("early", "early")),
                cells = NULL, values = "uint8", body = as.raw(c(0, 0, 0))), "protocol-text-list-repeat"),
    list(result(kind = "categorical", id = "stage", meta = categorical, cells = NULL, values = "uint8", body = as.raw(c(0, 2, 0))),
         "protocol-category-code"),
    list(result(kind = "categorical", id = "stage", meta = categorical, cells = NULL, values = "float32",
                body = writeBin(c(0, 0, 0), raw(), size = 4L, endian = "little")), "protocol-categorical-codes"),
    list(result(kind = "continuous", id = "score", meta = with(continuous, key = ""), cells = NULL, values = "float32",
                body = writeBin(c(0, 0, 0), raw(), size = 4L, endian = "little")), "protocol-continuous-key"),
    list(result(kind = "continuous", id = "score", meta = continuous, cells = NULL, values = "float32",
                body = writeBin(c(0, Inf, 0), raw(), size = 4L, endian = "little")), "protocol-values-finite"),
    list(result(kind = "geneSet", id = "set", meta = list(name = "T cells", description = "", genes = list("CD3E"),
                                                          symbols = list("CD3E", "X"), origin = "user"), cells = 0, body = raw(0)),
         "protocol-gene-set-symbols"),
    list(result(kind = "visibility", id = "shown", meta = structure(list(), names = character())), "protocol-visibility-result"),
    list(result(kind = "names", id = "labels", meta = given, cells = 0, body = raw(0)), "protocol-names-result"),
    list(result(kind = "names", id = "names", meta = with(given, history = ""), cells = 0, body = raw(0)), "protocol-names-result"),
    list(result(kind = "names", id = "names", meta = with(given, columns = list(list(key = "leiden"))), cells = 0, body = raw(0)), "protocol-names-result"),
    list(result(kind = "names", id = "names", meta = with(given, columns = rep(list(list(key = "leiden", name = "a")), 2L)), cells = 0, body = raw(0)),
         "protocol-names-result"),
    list(result(kind = "unsent", id = "obs/leiden", meta = list(reason = "lost"), cells = 0, body = raw(0)), "protocol-unsent-result")
  )
  for (case in cases) expect_protocol_refusal(parse(case[[1]]), case[[2]], info = case[[2]])
})

test_that("a selection of millions of cells and of indices past 2^31 decodes exactly", {
  cells <- c(seq(0, 2e6 - 1, by = 1), 2147483647, 2147483648, 4294967295)
  header <- charToRaw("{\"type\":\"selection\",\"source\":\"lasso\"}")
  frame <- c(cellucid:::.encode_uint32(length(header)), header, cellucid:::.encode_uint32(cells))
  elapsed <- system.time(parsed <- cellucid:::.parse_viewer_binary_event(frame))[["elapsed"]]
  expect_identical(parsed$payload$cells, cells)
  # Vectorized: two million indices decode in well under a second.
  expect_lt(elapsed, 2)
})

test_that("commands and actions with wrong fields are refused before they are sent", {
  frame <- cellucid:::.viewer_command_frame
  expect_protocol_refusal(frame(list(type = "ping")), "record-keys")
  expect_protocol_refusal(frame(list(type = "explode")), "host-command-unknown")
  # Every change is an action: the commands of schema 2 are gone.
  for (gone in c("highlight", "setColorBy", "setVisibility", "setDataMapping", "setGeneSet", "setField", "resetCamera", "clearHighlights")) {
    expect_protocol_refusal(frame(list(type = gone)), "host-command-unknown", info = gone)
  }
  expect_protocol_refusal(frame(list(type = "action", requestId = "r", action = "color.by", params = list())), "host-command-unknown")
  encode <- cellucid:::.encode_viewer_action
  # Each refused by the code the viewer's own check gives the same rule.
  expect_protocol_refusal(encode("", "color.by", list(a = 1)), "protocol-action-request-id")
  expect_protocol_refusal(encode("r1", "color", list(a = 1)), "protocol-action-type")
  expect_protocol_refusal(encode("r1", "Color.By", list(a = 1)), "protocol-action-type")
  expect_protocol_refusal(encode("r1", "color.by", list(1)), "protocol-action-params")
  # A turn is named with its label, or neither.
  expect_protocol_refusal(encode("r1", "color.by", list(a = 1), "r-1", NULL), "protocol-action-turn-pair")
  expect_protocol_refusal(encode("r1", "color.by", list(a = 1), "", "QC"), "protocol-action-turn")
  expect_protocol_refusal(encode("r1", "color.by", list(a = 1), "r-1", ""), "protocol-action-turn-label")
  expect_match(encode("r1", "color.by", list(a = 1)), "\"turn\":null,\"turnLabel\":null}$")
  load <- cellucid:::.encode_viewer_load_session
  expect_protocol_refusal(load("", "b.cellucid-session", NULL, as.raw(1)), "protocol-session-request-id")
  expect_protocol_refusal(load("r1", "a/b.cellucid-session", NULL, as.raw(1)), "protocol-session-name")
  expect_protocol_refusal(load("r1", "b.cellucid-session", NULL, raw(0)), "protocol-session-body")
  for (replay in list(list(), list(history = NULL, branch = NULL), list(history = "", branch = NULL, mapping = NULL),
                      list(history = NULL, branch = NULL, mapping = list(1)))) {
    expect_protocol_refusal(load("r1", "b.cellucid-session", replay, as.raw(1)), "protocol-session-replay")
  }
  # A typed array goes under a key, never directly in a list.
  expect_protocol_refusal(encode("r1", "x.y", list(items = list(cellucid:::.typed_array(1, "uint32")))), "protocol-action-typed-array")
  expect_protocol_refusal(encode("r1", "x.y", list(a = NA)), "protocol-json")
  expect_protocol_refusal(encode("r1", "x.y", list(a = Inf)), "protocol-json-number")
  expect_protocol_refusal(cellucid:::.typed_array(c(1, 256), "uint8"), "protocol-binary-array-type")
  expect_protocol_refusal(cellucid:::.typed_array(c(-1, 2), "uint32"), "protocol-binary-array-type")
  expect_protocol_refusal(cellucid:::.typed_array(1.5, "uint16"), "protocol-binary-array-type")
  expect_protocol_refusal(cellucid:::.typed_array(1, "int64"), "protocol-binary-array-type")
  # Floats: NA is NaN, no value.
  bytes <- encode("r1", "x.y", list(values = cellucid:::.typed_array(c(1, NA), "float64")))
  header_length <- readBin(bytes[1:4], "integer", size = 4L, endian = "little")
  expect_true(is.nan(readBin(bytes[(4L + header_length + 9L):length(bytes)], "double", size = 8L, endian = "little")))
})

test_that("an action of millions of cells is one binary frame, made in seconds", {
  cells <- seq(0, 1e7 - 1, by = 1)
  elapsed <- system.time(
    frame <- cellucid:::.encode_viewer_action("r1", "highlight.cells", list(cells = cellucid:::.typed_array(cells, "uint32")))
  )[["elapsed"]]
  header_length <- readBin(frame[1:4], "integer", size = 4L, endian = "little")
  expect_identical(length(frame), 4L + header_length + 40000000L)
  body <- frame[(5L + header_length):length(frame)]
  expect_identical(readBin(body, "integer", n = 1e7, size = 4L, endian = "little"), as.integer(cells))
  expect_lt(elapsed, 5)
})
