# The viewer's server and channel under conditions the happy path does not
# reach: HEAD answers, long ranges, stale answers, cell indices out of range,
# sockets that never say hello or keep sending after a violation, the
# package unloading, and the random credentials.

test_that("viewer credentials and the free port come from the system and leave .Random.seed alone", {
  set.seed(42)
  first <- cellucid:::.random_hex(16L)
  after_first <- runif(1L)
  set.seed(42)
  second <- cellucid:::.random_hex(16L)
  set.seed(42)
  expected <- runif(1L)
  expect_match(first, "^[0-9a-f]{32}$")
  # set.seed() does not make a token predictable ...
  expect_false(identical(first, second))
  # ... and drawing one does not move the caller's random stream.
  expect_identical(after_first, expected)

  # Nor does the port of a viewer started on any free one: two sessions with
  # one seed draw apart, or one would take the port the other lets go.
  ports <- vapply(1:5, function(i) {
    set.seed(42)
    cellucid:::.free_port("127.0.0.1")
  }, 1L)
  expect_gt(length(unique(ports)), 1L)
  expect_identical(runif(1L), expected)
  # A session that has drawn nothing yet still has no state of its own.
  rm(".Random.seed", envir = globalenv())
  cellucid:::.free_port("127.0.0.1")
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  # One that browsers refuse is drawn again.
  drawn <- c(1723L, 6000L, 8123L)
  local_mocked_bindings(randomPort = function(...) {
    port <- drawn[[1L]]
    drawn <<- drawn[-1L]
    port
  }, .package = "httpuv")
  expect_identical(cellucid:::.free_port("127.0.0.1"), 8123L)
})

test_that("a HEAD answer carries the Content-Length of the GET", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  for (key in c(".zmetadata", "obsm/X_umap/0.0")) {
    get <- http_request(served_url(viewer, key))
    head <- http_request(served_url(viewer, key), method = "HEAD")
    expect_identical(head$status, 200L, info = key)
    expect_identical(as.numeric(head$headers[["content-length"]]), as.numeric(length(get$body)), info = key)
    expect_length(head$body, 0L)
    expect_identical(head$headers[["content-encoding"]], "identity", info = key)
    expect_identical(get$headers[["content-encoding"]], "identity", info = key)
  }
  ranged <- http_request(served_url(viewer, ".zmetadata"), list(Range = "bytes=2-9"), method = "HEAD")
  expect_identical(ranged$status, 206L)
  expect_identical(ranged$headers[["content-length"]], "8")
})

test_that("nothing is compressed for a browser that accepts gzip, and every answer states its length", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  # httpuv gzips what it is not told to send as it is, one answer after
  # another on the thread that serves every connection, and states no length.
  browser <- list(`Accept-Encoding` = "gzip, deflate, br")
  # (A file of the web app that is kept compressed: test-viewer-server.R.)
  for (path in c("/index.html", "/_cellucid/health", "/_cellucid/nothing")) {
    get <- http_request(paste0(viewer$url, path), browser)
    head <- http_request(paste0(viewer$url, path), browser, method = "HEAD")
    for (answer in list(get, head)) {
      expect_identical(answer$headers[["content-encoding"]], "identity", info = path)
      expect_null(answer$headers[["transfer-encoding"]], info = path)
      expect_identical(as.numeric(answer$headers[["content-length"]]), as.numeric(length(get$body)), info = path)
    }
  }
  # An answer without a body ends with its headers: the connection's next
  # answer starts right after them.
  connection <- socketConnection("127.0.0.1", viewer$port, blocking = FALSE, open = "r+b", timeout = patience)
  on.exit(close(connection), add = TRUE)
  ask <- function(method, path, headers = character()) {
    writeBin(charToRaw(paste0(
      method, " ", path, " HTTP/1.1\r\nHost: 127.0.0.1:", viewer$port, "\r\nAccept-Encoding: gzip\r\n", headers, "\r\n"
    )), connection)
  }
  received <- raw(0)
  read_until <- function(pattern) {
    run_loop_until(function() {
      received <<- c(received, readBin(connection, "raw", 65536L))
      length(grepRaw(pattern, received)) > 0L
    })
  }
  ask("GET", sub(viewer$url, "", served_url(viewer, ".zmetadata"), fixed = TRUE), paste0("If-None-Match: ", viewer$etag, "\r\n"))
  read_until("\r\n\r\n")
  ask("OPTIONS", "/_cellucid/health")
  read_until("HTTP/1.1 204[^\r]*\r\n([^\r]+\r\n)+\r\n")
  ask("GET", "/_cellucid/health")
  read_until("\"status\":\"ok\"")
  answers <- strsplit(rawToChar(received), "\r\n\r\n", fixed = TRUE)[[1L]]
  expect_length(answers, 4L)
  expect_identical(substr(answers, 1L, 12L)[1:3], c("HTTP/1.1 304", "HTTP/1.1 204", "HTTP/1.1 200"))
})

test_that("the server's connections send an answer's last bytes without waiting for an acknowledgement", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  # Set already, when the viewer was bound; no socket listens on port 0.
  skip_on_os("windows")
  expect_true(cellucid:::.native_listener_nodelay(viewer$port))
  expect_identical(cellucid:::.native_listener_nodelay(0L), NA)
})

test_that("a file's range is read with its version from one open, and a HEAD sizes it", {
  skip_if_not_installed("Matrix")
  args <- prepare_fixture(file.path(tempfile(), "f.zarr.zip"))
  args$format <- "zarr.zip"
  zip <- suppressMessages(do.call(cellucid_prepare, args))
  viewer <- test_viewer(zip)
  url <- paste0(viewer$url, "/_cellucid/anndata/", viewer$served$route_name)
  bytes <- readBin(zip, "raw", file.size(zip))
  head <- http_request(url, method = "HEAD")
  expect_identical(as.numeric(head$headers[["content-length"]]), as.numeric(length(bytes)))
  # Read from the file opened, with the tag of that open: no temporary copy.
  before <- list.files(tempdir())
  part <- http_request(url, list(Range = "bytes=100-1099"))
  expect_identical(part$status, 206L)
  expect_identical(part$body, bytes[101:1100])
  expect_identical(part$headers[["content-range"]], paste0("bytes 100-1099/", length(bytes)))
  whole <- http_request(url, list(Range = "bytes=0-"))
  expect_identical(whole$status, 206L)
  expect_identical(whole$body, bytes)
  expect_identical(setdiff(list.files(tempdir()), before), character())
  read <- cellucid:::.native_file_range(zip, 100, 1000)
  expect_identical(read$bytes, bytes[101:1100])
  expect_identical(read$etag, cellucid:::.file_version(zip)$etag)
  # A range past the end is read as far as the file goes; a file gone is NULL.
  expect_identical(cellucid:::.native_file_range(zip, length(bytes) - 4, 100)$bytes, bytes[length(bytes) - 3:0])
  expect_null(cellucid:::.native_file_range(file.path(tempdir(), "no-such-file"), 0, 1))
  # A file replaced between its version and its bytes is refused, never mixed.
  local_mocked_bindings(
    .native_file_range = function(path, offset, length) list(size = 1, etag = "\"other\"", bytes = raw(length)),
    .package = "cellucid"
  )
  changed <- http_request(url, list(Range = "bytes=100-1099"))
  expect_identical(changed$status, 409L)
  expect_identical(changed$headers[["cellucid-refusal"]], "viewer-file-changed")
})

test_that("a damaged request path is a 400, and a failed request names nothing internal", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  for (path in c("/_cellucid/%00", "/_cellucid/%ff")) {
    response <- http_request(paste0(viewer$url, path))
    expect_identical(response$status, 400L, info = path)
    expect_false(grepl("Error|error in|URLdecode", rawToChar(response$body)), info = path)
  }
  # A route that fails says nothing of why to the page.
  local_mocked_bindings(.datasets_document = function(viewer) stop("a path of this computer"), .package = "cellucid")
  failed <- suppressMessages(http_request(paste0(viewer$url, "/_cellucid/datasets")))
  expect_identical(failed$status, 500L)
  expect_identical(failed$headers[["cellucid-refusal"]], "viewer-fault")
  expect_false(grepl("index.html|digest|SHA|tmp", rawToChar(failed$body)))
})

test_that("what the server cannot give is refused in its own words and code, over HTTP and to a widget", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  key <- "X/data/0"
  route <- paste0("_cellucid/anndata/", viewer$served$route_name, "/", key)
  answers <- function() {
    over_http <- suppressMessages(http_request(paste0(viewer$url, "/", route)))
    to_widget <- suppressMessages(cellucid:::.widget_response(viewer, list(method = "GET", path = route)))
    names(to_widget$headers) <- tolower(names(to_widget$headers))
    expect_identical(to_widget$status, over_http$status)
    if (over_http$status >= 400L) expect_identical(to_widget$body, rawToChar(over_http$body))
    expect_identical(to_widget$headers[["cellucid-refusal"]], over_http$headers[["cellucid-refusal"]])
    # A page of another origin may read the code.
    expect_match(over_http$headers[["access-control-expose-headers"]], "Cellucid-Refusal", fixed = TRUE)
    over_http
  }
  given <- answers()
  expect_identical(given$status, 200L)
  expect_null(given$headers[["cellucid-refusal"]])
  words <- "X could not be laid out: free some space in the temporary folder."
  local_mocked_bindings(.store_body = function(store, key) cellucid:::.viewer_refused("viewer-layout-failed", words), .package = "cellucid")
  refused <- answers()
  expect_identical(refused$status, 500L)
  expect_identical(refused$headers[["cellucid-refusal"]], "viewer-layout-failed")
  expect_identical(rawToChar(refused$body), words)
  # An error nobody foresaw may name files: the page is told where it is shown.
  local_mocked_bindings(.store_body = function(store, key) stop("/secret/folder/pbmc.rds"), .package = "cellucid")
  failed <- answers()
  expect_identical(failed$headers[["cellucid-refusal"]], "viewer-fault")
  expect_false(grepl("secret", rawToChar(failed$body)))
  cellucid_stop(viewer)
  stopped <- cellucid:::.widget_response(viewer, list(method = "GET", path = route))
  expect_identical(stopped$headers[["Cellucid-Refusal"]], "viewer-stopped")
})

test_that("the Host check applies unless the bind is a non-loopback IP address", {
  applies <- function(host, allowed = character()) {
    cellucid:::.host_check_applies(list(host = host, allowed_hosts = allowed))
  }
  expect_true(applies("127.0.0.1"))
  expect_true(applies("::1"))
  expect_true(applies("localhost"))
  # A host name bound is checked (cellucid-python's rule) ...
  expect_true(applies("my-laptop.local"))
  # ... an explicit non-loopback IP bind is a request for network exposure ...
  expect_false(applies("0.0.0.0"))
  expect_false(applies("::"))
  expect_false(applies("192.168.1.20"))
  # ... unless allowed_hosts names the proxy's host.
  expect_true(applies("0.0.0.0", "hub.example.org"))
})

test_that("hover and click name cells by 1-based position, and out-of-range cells are refused", {
  skip_without_sce()
  object <- small_sce(alt = FALSE)
  viewer <- test_viewer(object, dataset_id = "s", dataset_name = "S")
  seen <- list()
  order <- character()
  cellucid_on(viewer, "click", function(event) {
    seen$click <<- event
    order <<- c(order, "click")
  })
  # "message" catches every event, first, with its type (as Python's on_message).
  cellucid_on(viewer, "message", function(event) {
    seen$message <<- event
    order <<- c(order, "message")
  })
  client <- ws_welcomed(viewer)
  ws_send_json(client, list(type = "click", cell = 0, button = 0, shift = FALSE, ctrl = FALSE))
  run_loop_until(function() !is.null(seen$click))
  expect_identical(order, c("message", "click"))
  expect_identical(seen$message, c(list(event = "click"), seen$click))
  expect_identical(seen$click$cell, 1L)
  expect_identical(seen$click$cell_name, colnames(object)[[1L]])
  # The selection of the same cell names the same position.
  header <- charToRaw("{\"type\":\"selection\",\"source\":\"lasso\"}")
  ws_send_binary(client, c(cellucid:::.encode_uint32(length(header)), header, cellucid:::.encode_uint32(0)))
  run_loop_until(function() !is.null(viewer$selection))
  expect_identical(viewer$selection$cells, seen$click$cell)
  # A cell the dataset does not have closes the channel (1008).
  ws_send_binary(client, c(cellucid:::.encode_uint32(length(header)), header, cellucid:::.encode_uint32(c(1, 12))))
  closed <- ws_receive(client)
  expect_identical(closed$opcode, 8L)
  expect_identical(closed$code, 1008L)
  expect_identical(viewer$selection$cells, 1L)
  ws_close(client)
})

test_that("cellucid_wait_event() returns the next event its predicate takes, as Python's wait_for_event()", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  client <- ws_welcomed(viewer)
  click <- function(cell) ws_send_json(client, list(type = "click", cell = cell, button = 0, shift = FALSE, ctrl = FALSE))
  # Sent before the call, heard while it waits: the first click is passed over.
  click(0)
  click(1)
  event <- cellucid_wait_event(viewer, "click", timeout = patience, predicate = function(event) identical(event$cell, 2L))
  expect_identical(event$cell, 2L)
  expect_length(viewer$event_waiters, 0L)
  # An event received before the call is not returned: nothing more comes.
  expect_viewer_refusal(cellucid_wait_event(viewer, "click", timeout = 0.3), "viewer-timeout")
  expect_length(viewer$event_waiters, 0L)
  # A predicate that fails stops the wait with its reason.
  click(0)
  failed <- expect_viewer_refusal(cellucid_wait_event(viewer, "click", timeout = patience, predicate = function(event) stop("no cells")), "viewer-predicate")
  expect_identical(conditionMessage(failed), "predicate failed on a \"click\" event: no cells")
  expect_argument_refusal(cellucid_wait_event(viewer, "message"), "argument-event")
  expect_argument_refusal(cellucid_wait_event(viewer, "click", timeout = 0), "argument-timeout")
  # Every call that waits checks how long it is to wait.
  asked <- cellucid_request_session(viewer)
  loaded <- cellucid_load_session(viewer, golden_path())
  for (timeout in list("a", NA_real_, NULL, c(1, 2), -1)) {
    expect_argument_refusal(cellucid_wait_event(viewer, "click", timeout = timeout), "argument-timeout")
    expect_argument_refusal(cellucid_wait_ready(viewer, timeout = timeout), "argument-timeout")
    expect_argument_refusal(cellucid_session_result(asked, timeout = timeout), "argument-timeout")
    expect_argument_refusal(cellucid_load_session_result(loaded, timeout = timeout), "argument-timeout")
    expect_argument_refusal(cellucid_debug_connection(viewer, timeout = timeout), "argument-timeout")
  }
  expect_argument_refusal(cellucid_wait_event(viewer, "click", predicate = TRUE), "argument-function")
  ws_close(client)
})

test_that("nothing a socket sends after a violation is delivered", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  clicks <- 0L
  cellucid_on(viewer, "click", function(event) clicks <<- clicks + 1L)
  client <- ws_welcomed(viewer)
  # Two frames written at once: a frame of no known type, then a click.
  bad <- cellucid:::.json_text(list(type = "zoom", level = 2))
  good <- cellucid:::.json_text(list(type = "click", cell = 1, button = 0, shift = FALSE, ctrl = FALSE))
  writeBin(c(ws_frame(1, charToRaw(bad)), ws_frame(1, charToRaw(good))), client$connection)
  closed <- ws_receive(client)
  expect_identical(closed$code, 1008L)
  for (i in 1:20) later::run_now(0.02)
  expect_identical(clicks, 0L)
  ws_close(client)
})

test_that("a socket that never says hello is closed, and an open channel is kept alive", {
  skip_without_sce()
  local_mocked_bindings(.viewer_hello_seconds = 0.3, .viewer_keepalive_seconds = 0.3, .package = "cellucid")
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  silent <- ws_open(viewer)
  closed <- ws_receive(silent, timeout = patience)
  expect_identical(closed$opcode, 8L)
  expect_identical(closed$code, 1008L)
  ws_close(silent)

  pongs <- 0L
  cellucid_on(viewer, "pong", function(event) pongs <<- pongs + 1L)
  client <- ws_welcomed(viewer)
  ping <- ws_receive(client, timeout = patience)$json
  expect_identical(ping$type, "ping")
  expect_match(ping$requestId, "^keepalive-")
  ws_send_json(client, list(type = "pong", requestId = ping$requestId, t = 1))
  for (i in 1:20) later::run_now(0.02)
  # The keep-alive's answer is not an event of the caller's.
  expect_identical(pongs, 0L)
  expect_null(viewer$last$pong)
  ws_close(client)
})

test_that("cellucid_debug_connection reports the routes, the store and the channel", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  unconnected <- cellucid_debug_connection(viewer, timeout = patience)
  expect_identical(unconnected$server_health$status, "ok")
  expect_identical(unconnected$server_info$port, viewer$port)
  expect_identical(unconnected$server_datasets$datasets[[1L]]$id, "s")
  expect_identical(unconnected$anndata_store_probe$head$status, 200L)
  expect_identical(unconnected$anndata_store_probe$range$status, 206L)
  expect_false(unconnected$channel_connected)
  expect_false(unconnected$frontend_roundtrip$ok)
  # A report is pasted when asking for help: the page's address without the
  # token that grants the channel (the page's own snapshot drops it too).
  public <- paste0(viewer$url, "/?viewer=true&viewerId=", viewer$viewer_id, "&anndata=true")
  expect_identical(unconnected$viewer_url, public)
  expect_false(grepl(viewer$viewer_token, jsonlite::toJSON(unconnected, auto_unbox = TRUE, force = TRUE), fixed = TRUE))
  expect_match(viewer$viewer_url, "viewerToken=", fixed = TRUE)

  client <- ws_welcomed(viewer)
  # The page's side, answering each command as it arrives without blocking
  # R's event loop (the report waits on that loop for its HTTP probes too).
  answering <- TRUE
  respond <- function() {
    if (!answering) return(invisible(NULL))
    client$buffer <- c(client$buffer, readBin(client$connection, "raw", 65536L))
    buffer <- client$buffer
    n <- if (length(buffer) >= 2L) as.integer(buffer[[2L]]) %% 128L else NA
    if (!is.na(n) && n < 126L && length(buffer) >= 2L + n) {
      command <- jsonlite::fromJSON(text_of(buffer[2L + seq_len(n)]), simplifyVector = FALSE)
      client$buffer <- if (length(buffer) > 2L + n) buffer[(3L + n):length(buffer)] else raw(0)
      if (identical(command$type, "ping")) {
        ws_send_json(client, list(type = "pong", requestId = command$requestId, t = 5))
      } else if (identical(command$type, "debug_snapshot")) {
        ws_send_json(client, list(
          type = "debug_snapshot", requestId = command$requestId, ts = "now",
          locationHref = public, origin = viewer$url, serverUrl = viewer$url,
          connected = TRUE, userAgent = "test"
        ))
      }
    }
    later::later(respond, 0.01)
  }
  later::later(respond, 0.01)
  report <- cellucid_debug_connection(viewer, timeout = patience)
  expect_true(report$channel_connected)
  expect_true(report$frontend_roundtrip$ok)
  expect_identical(report$frontend_roundtrip$answer$t, 5L)
  expect_true(report$frontend_debug_snapshot$ok)
  expect_identical(report$frontend_debug_snapshot$answer$userAgent, "test")
  expect_false(grepl(viewer$viewer_token, jsonlite::toJSON(report, auto_unbox = TRUE, force = TRUE), fixed = TRUE))
  answering <- FALSE
  ws_close(client)
})

test_that("a logical vector of cells with NA is refused", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  cells <- rep(FALSE, 12L)
  cells[[1L]] <- TRUE
  cells[[3L]] <- NA
  expect_action_argument_refusal(cellucid_highlight_cells(viewer, cells), "action-cells-mask")
})

test_that("quiet = TRUE silences the notes reading the data writes", {
  skip_without_sce()
  object <- small_sce(alt = FALSE)
  SummarizedExperiment::colData(object)$when <- Sys.Date() + seq_len(12L)
  expect_silent(viewer <- cellucid_serve(
    object, dataset_id = "s", dataset_name = "S", port = 0L, serve_web_ui = FALSE, quiet = TRUE
  ))
  cellucid_stop(viewer)
})

test_that("a Zarr store whose identity cannot be read is said to be damaged", {
  skip_if_not_installed("Matrix")
  args <- prepare_fixture(file.path(tempfile(), "f.zarr"))
  folder <- suppressMessages(do.call(cellucid_prepare, args))
  # Its value's chunk damaged: the metadata every reader walks is intact
  # (cellucid-python refuses a store whose metadata cannot be read, before
  # its identity is read), so only the identity read meets the damage.
  writeLines("not a zlib stream", file.path(folder, "uns/cellucid/id/0"))
  expect_argument_refusal(cellucid_serve(folder, port = 0L, serve_web_ui = FALSE, quiet = TRUE), "argument-file-identity")
  # The name is still needed from the store, and still read.
  expect_argument_refusal(cellucid_serve(folder, dataset_name = "F", port = 0L, serve_web_ui = FALSE, quiet = TRUE), "argument-file-identity")
  # Named by the caller, the store's own id is not needed (as
  # cellucid-python's serve_anndata()): the store's readable name is.
  viewer <- cellucid_serve(folder, dataset_id = "f", port = 0L, serve_web_ui = FALSE, quiet = TRUE)
  expect_identical(viewer$dataset_id, "f")
  expect_identical(viewer$dataset_name, args$dataset_name)
  cellucid_stop(viewer)
  # A damaged name the caller replaces is not needed either; one it does not is.
  writeLines("not a zlib stream", file.path(folder, "uns/cellucid/name/0"))
  expect_argument_refusal(cellucid_serve(folder, dataset_id = "f", port = 0L, serve_web_ui = FALSE, quiet = TRUE), "argument-file-identity")
  viewer <- cellucid_serve(folder, dataset_id = "f", dataset_name = "F", port = 0L, serve_web_ui = FALSE, quiet = TRUE)
  expect_identical(viewer$dataset_name, "F")
  cellucid_stop(viewer)
})

test_that("unloading the package stops every viewer first", {
  skip_without_sce()
  viewer <- cellucid_serve(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S",
                           port = 0L, serve_web_ui = FALSE, quiet = TRUE)
  expect_true(viewer$running)
  # .onUnload() stops every viewer before it unloads the DLL; the stop is
  # called here alone, so the suite's copy of the DLL stays loaded.
  expect_match(paste(deparse(body(cellucid:::.onUnload)), collapse = "\n"), "^\\{\n\\s*\\.stop_viewers_on_unload\\(\\)")
  cellucid:::.stop_viewers_on_unload()
  expect_false(viewer$running)
  expect_length(cellucid_viewers(), 0L)
})
