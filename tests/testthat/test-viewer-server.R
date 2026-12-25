# The viewer's server: the routes cellucid-python's server answers, the
# served store with exact Range answers, the Host and Origin checks, and the
# viewer channel (WebSocket) end to end. Every server listens on a free
# loopback port and is stopped when its test ends; nothing is downloaded (the
# fixture web build) and no browser is opened.

test_that("the data routes describe the dataset as cellucid-python's server does", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "sce", dataset_name = "SCE")
  health <- http_json(paste0(viewer$url, "/_cellucid/health"))
  expect_identical(health, list(status = "ok", type = "anndata", version = as.character(utils::packageVersion("cellucid")),
                                format = "zarr", n_cells = 12L, n_genes = 30L))
  info <- http_json(paste0(viewer$url, "/_cellucid/info"))
  expect_identical(info$port, viewer$port)
  expect_identical(info[c("format", "n_cells", "n_genes")], health[c("format", "n_cells", "n_genes")])
  expect_identical(
    names(info), c("version", "type", "format", "host", "port", "n_cells", "n_genes", "runtime")
  )
  # The program serving the viewer, by a name the shared protocol declares.
  expect_identical(info$runtime, "r")
  expect_true(info$runtime %in% names(cellucid_read_fixture("viewer_protocol.json")$runtimes))
  # The page address names a host program's viewer by the protocol's key.
  page <- cellucid_read_fixture("viewer_protocol.json")$page
  query <- strsplit(sub("^[^?]*\\?", "", viewer$viewer_url), "&", fixed = TRUE)[[1]]
  keys <- vapply(strsplit(query, "=", fixed = TRUE), `[[`, "", 1L)
  expect_identical(keys, as.character(unlist(page$parameters)))
  expect_identical(query[[1]], paste0(page$mode, "=true"))
  datasets <- http_json(paste0(viewer$url, "/_cellucid/datasets"))
  expect_identical(datasets, list(datasets = list(list(
    id = "sce", name = "SCE",
    anndata = list(file = list(url = "_cellucid/anndata/sce.zarr/", kind = "zarr", layout = "folder"), defaults = structure(list(), names = character()))
  ))))
  protocol <- http_json(paste0(viewer$url, "/_cellucid/protocol"))
  expect_identical(protocol, cellucid_read_fixture("viewer_protocol.json")$protocolDocument)
  expect_identical(http_request(paste0(viewer$url, "/_cellucid/nothing"))$status, 404L)
  expect_identical(http_request(paste0(viewer$url, "/_cellucid/health"), method = "POST")$status, 405L)
})

test_that("a file of the web app goes to the browser as it came, under the tag of its content", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "sce", dataset_name = "SCE")
  index <- http_request(paste0(viewer$url, "/"))
  expect_identical(index$status, 200L)
  expect_identical(index$headers[["content-type"]], "text/html; charset=utf-8")
  expect_match(rawToChar(index$body), "fixture-build-1", fixed = TRUE)
  expect_identical(index$headers[["content-encoding"]], "identity")
  script <- paste0(viewer$url, "/assets/app.js")
  source <- testthat::test_path("fixtures", "web", "assets", "app.js")
  content <- readBin(source, "raw", file.size(source))
  # It is kept compressed, and sent so to a client that takes gzip; to another as it reads, under another tag.
  zipped <- http_request(script, list(`Accept-Encoding` = "gzip, deflate, br"))
  expect_identical(zipped$headers[c("content-type", "content-encoding")],
                   list(`content-type` = "text/javascript; charset=utf-8", `content-encoding` = "gzip"))
  expect_identical(zipped$body, content)
  plain <- http_request(script, list(`Accept-Encoding` = "identity"))
  expect_identical(plain$headers[["content-encoding"]], "identity")
  expect_identical(plain$body, content)
  expect_false(identical(plain$headers[["etag"]], zipped$headers[["etag"]]))
  head <- http_request(script, list(`Accept-Encoding` = "gzip"), method = "HEAD")
  expect_identical(head$headers[["content-length"]], zipped$headers[["content-length"]])
  # A page loaded again is sent nothing it holds.
  for (answer in list(list("gzip", zipped), list("identity", plain))) {
    held <- http_request(script, list(`Accept-Encoding` = answer[[1L]], `If-None-Match` = answer[[2L]]$headers[["etag"]]))
    expect_identical(held$status, 304L)
    expect_length(held$body, 0L)
    expect_match(held$headers[["vary"]], "Accept-Encoding", fixed = TRUE)
  }
  takes <- function(encodings) {
    identical(http_request(script, list(`Accept-Encoding` = encodings))$headers[["content-encoding"]], "gzip")
  }
  expect_identical(
    vapply(c("br, gzip;q=0.5", "gzip;q=0, identity", "gzip; q=0.00", "GZIP"), takes, logical(1L), USE.NAMES = FALSE),
    c(TRUE, FALSE, FALSE, TRUE)
  )
  expect_identical(http_request(paste0(viewer$url, "/assets/other.js"))$status, 404L)
  expect_identical(http_request(paste0(viewer$url, "/cellucid-web-assets.json"))$status, 404L)
  # A viewer serves the build it started with, whatever becomes of the folder.
  cellucid_clear_web_cache(viewer$web$dir)
  expect_identical(http_request(script)$body, content)
  # A file that can no longer be had is an answer that says so.
  viewer$web$unreachable <- "no network"
  rm(list = ls(viewer$web$held), envir = viewer$web$held)
  gone <- http_request(script)
  expect_identical(gone$status, 503L)
  expect_match(rawToChar(gone$body), "Start the viewer again", fixed = TRUE)
})

# Which answers carry the cross-origin isolation headers: the table this
# package shares byte for byte with cellucid-python (its home:
# cellucid-python's tests/fixtures/), whose server answers the same requests
# the same way.
test_that("the isolation headers conformance is cellucid-python's, byte for byte", {
  expect_shared_file("tests/testthat/fixtures/isolation_headers_conformance.json",
                     "tests/fixtures/isolation_headers_conformance.json", repository = "cellucid-python")
})

# The build the conformance describes, kept on this computer: its files (any
# bytes), and its pages served without the isolation headers.
conformance_web_cache <- function(build) {
  files <- stats::setNames(as.list(paste0(names(build$files), "\n")), names(build$files))
  kept_web_app(files, pages = build$pagesWithoutIsolationHeaders)
}

test_that("every answer of the web app carries the isolation headers, and no other does", {
  skip_without_sce()
  conformance <- cellucid_read_fixture("isolation_headers_conformance.json")
  expect_identical(cellucid:::.isolation_header_values, conformance$isolationHeaders)
  serve <- function(...) cellucid_serve(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S", port = 0L, quiet = TRUE, ...)
  viewers <- list(
    beside = serve(web_cache_dir = conformance_web_cache(conformance$build), web_source_url = NULL),
    alone = serve(serve_web_ui = FALSE)
  )
  on.exit(for (viewer in viewers) cellucid_stop(viewer))
  names_sent <- tolower(names(conformance$isolationHeaders))
  for (case in conformance$cases) {
    viewer <- viewers[[if (case$serveWebUi) "beside" else "alone"]]
    store <- paste0("/", http_json(paste0(viewer$url, "/_cellucid/datasets"))$datasets[[1L]]$anndata$file$url)
    answer <- http_request(
      paste0(viewer$url, sub("{store}", store, case$path, fixed = TRUE)), case$requestHeaders, method = case$method
    )
    sent <- answer$headers[names(answer$headers) %in% names_sent]
    info <- paste0(case$about, " (", case$method, " ", case$path, if (case$serveWebUi) ", beside" else ", without", " the web app)")
    expect_identical(answer$status, case$status, info = info)
    expect_identical(
      sent[order(names(sent))],
      if (case$isolated) stats::setNames(conformance$isolationHeaders, names_sent)[order(names_sent)] else stats::setNames(list(), character()),
      info = info
    )
    expect_identical(answer$headers[["access-control-allow-origin"]], case$allowOrigin, info = info)
  }
  # No embedder policy checks a WebSocket: the upgrade is not the web app's
  # answer. Nor is the agents' endpoint's, which no browser may read.
  channel <- ws_welcomed(viewers$beside)
  expect_identical(channel$status, 101L)
  expect_false(grepl("cross-origin-", tolower(channel$head), fixed = TRUE))
  ws_send_close(channel)
  ws_close(channel)
  agents <- http_request(paste0(viewers$beside$url, "/_cellucid/agent/", viewers$beside$viewer_id))
  expect_false(any(names(agents$headers) %in% names_sent))
})

test_that("a HEAD is answered with the GET's headers and no body, on a connection that answers on", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  connection <- socketConnection("127.0.0.1", viewer$port, blocking = FALSE, open = "r+b", timeout = patience)
  on.exit(close(connection), add = TRUE)
  held <- raw(0)
  # One request on the kept connection, read as a client reads it: the
  # headers, then for anything but a HEAD the body they declare. What a
  # server sent after a HEAD's headers would be read as the next answer.
  ask <- function(method, path, ...) {
    writeBin(charToRaw(paste0(method, " ", path, " HTTP/1.1\r\nHost: 127.0.0.1:", viewer$port, "\r\n", ..., "\r\n")), connection)
    more <- function() held <<- c(held, readBin(connection, "raw", 65536L))
    run_loop_until(function() { more(); handshake_end(held) > 0L })
    end <- handshake_end(held)
    lines <- strsplit(rawToChar(held[seq_len(end)]), "\r\n", fixed = TRUE)[[1L]]
    named <- grep(": ", lines, fixed = TRUE, value = TRUE)
    fields <- regmatches(named, regexpr(": ", named, fixed = TRUE), invert = TRUE)
    headers <- stats::setNames(lapply(fields, `[[`, 2L), tolower(vapply(fields, `[[`, "", 1L)))
    length <- if (identical(method, "HEAD")) 0 else as.numeric(headers[["content-length"]])
    run_loop_until(function() { more(); length(held) >= end + length })
    body <- held[end + seq_len(length)]
    held <<- held[-seq_len(end + length)]
    list(first = lines[[1L]], headers = headers, body = body)
  }
  key <- sub(viewer$url, "", served_url(viewer, ".zmetadata"), fixed = TRUE)
  for (path in c("/", "/assets/app.js", "/_cellucid/health", key, "/nothing")) {
    got <- ask("GET", path)
    head <- ask("HEAD", path)
    expect_identical(head$first, got$first, info = path)
    expect_identical(head$headers[["content-length"]], as.character(length(got$body)), info = path)
    for (name in c("content-type", "etag", "cross-origin-embedder-policy")) {
      expect_identical(head$headers[[name]], got$headers[[name]], info = paste(path, name))
    }
  }
  part <- ask("HEAD", key, "Range: bytes=2-5\r\n")
  expect_match(part$first, "^HTTP/1.1 206 ")
  expect_identical(part[["headers"]][c("content-range", "content-length")],
                   list(`content-range` = paste0("bytes 2-5/", length(ask("GET", key)$body)), `content-length` = "4"))
  # The connection answered every request in turn, each from its first byte.
  expect_identical(ask("GET", "/_cellucid/health")$first, "HTTP/1.1 200 OK")
  expect_length(held, 0L)
})

test_that("a listed page is left out at every address that serves it, the root among them", {
  serving <- function(pages) list(web = list(inventory = list(pages_without_isolation_headers = pages)))
  sent <- function(pages, path) cellucid:::.isolation_headers(serving(pages), list(PATH_INFO = path))
  for (path in c("/", "/index.html")) {
    expect_identical(sent("index.html", path), list(), info = path)
    expect_identical(sent("assets/auth/google.html", path), cellucid:::.isolation_header_values, info = path)
  }
  expect_identical(sent("index.html", "/assets/auth/google.html"), cellucid:::.isolation_header_values)
})

test_that("without the web build the data routes still answer", {
  skip_without_sce()
  viewer <- cellucid_serve(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S", port = 0L, serve_web_ui = FALSE, quiet = TRUE)
  on.exit(cellucid_stop(viewer))
  expect_identical(http_request(paste0(viewer$url, "/"))$status, 503L)
  expect_identical(http_request(paste0(viewer$url, "/_cellucid/health"))$status, 200L)
})

test_that("every key of the served store answers with the prepared store's arrays, with exact ranges", {
  skip_without_sce()
  object <- small_sce()
  adt <- SingleCellExperiment::altExp(object, "ADT")
  SummarizedExperiment::assay(adt, "logcounts") <- log1p(SummarizedExperiment::assay(adt, "counts"))
  SingleCellExperiment::altExp(object, "ADT") <- adt
  # Served in priority order under the served seed, as cellucid_prepare() writes it by default, with the counts
  # of each modality beside it.
  folder <- suppressMessages(cellucid_prepare(file.path(tempfile(), "s.zarr"), "zarr", data = object, dataset_id = "s", dataset_name = "S",
                                              layers = list(main = "counts", ADT = "counts")))
  viewer <- test_viewer(object, dataset_id = "s", dataset_name = "S")
  served <- tempfile("cellucid_answered_")
  for (key in list.files(folder, recursive = TRUE, all.files = TRUE)) {
    response <- http_request(served_url(viewer, key))
    expect_identical(response$status, 200L, info = key)
    expect_identical(response$headers[["content-length"]], as.character(length(response$body)), info = key)
    dir.create(dirname(file.path(served, key)), recursive = TRUE, showWarnings = FALSE)
    writeBin(response$body, file.path(served, key))
  }
  expect_same_arrays(folder, served)
  key <- "mod/main/X/data/0"
  whole <- http_request(served_url(viewer, key))$body
  size <- length(whole)
  part <- http_request(served_url(viewer, key), list(Range = "bytes=3-9"))
  expect_identical(part$status, 206L)
  expect_identical(part$body, whole[4:10])
  expect_identical(part$headers[["content-range"]], paste0("bytes 3-9/", size))
  tail <- http_request(served_url(viewer, key), list(Range = "bytes=-4"))
  expect_identical(tail$body, whole[(size - 3):size])
  open <- http_request(served_url(viewer, key), list(Range = paste0("bytes=", size - 2, "-")))
  expect_identical(open$body, whole[(size - 1):size])
  expect_identical(http_request(served_url(viewer, key), list(Range = paste0("bytes=", size, "-")))$status, 416L)
  expect_identical(http_request(served_url(viewer, key), list(Range = "bytes=1-2,4-5"))$status, 416L)
  etag <- part$headers[["etag"]]
  expect_identical(http_request(served_url(viewer, key), list(`If-None-Match` = etag))$status, 304L)
  # A range of another version is answered whole.
  expect_identical(http_request(served_url(viewer, key), list(Range = "bytes=0-1", `If-Range` = "\"other\""))$status, 200L)
  expect_identical(http_request(served_url(viewer, "no/such/key"))$status, 404L)
  expect_identical(http_request(served_url(viewer, "../escape"))$status, 404L)
  expect_identical(http_request(paste0(viewer$url, "/_cellucid/anndata/other.zarr/.zmetadata"))$status, 404L)
  head <- http_request(served_url(viewer, ".zmetadata"), method = "HEAD")
  expect_identical(head$status, 200L)
})

test_that("chunks made by a transform are kept within the cache budget", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S", cache_bytes = 2000)
  keys <- grep("/[0-9.]+$", viewer$store$keys, value = TRUE)
  for (key in keys) http_request(served_url(viewer, key))
  cache <- viewer$store$cache
  expect_lte(cache$used, 2000)
  expect_gt(length(cache$sizes), 0L)
  expect_identical(cache$used, sum(cache$sizes))
  # Chunks of text and of a matrix are kept; a chunk of a numeric vector, a
  # slice of it, never is, nor X's gene-major arrays (laid out once, outside
  # the cache: .laid_out_arrays()).
  transformed <- vapply(keys, function(key) {
    meta <- jsonlite::fromJSON(text_of(cellucid:::.store_get(viewer$store, sub("/[^/]+$", "/.zarray", key))))
    identical(meta$dtype, "|O") || length(meta$shape) == 2L
  }, logical(1L))
  expect_true(any(!transformed))
  expect_true(all(names(cache$sizes) %in% keys[transformed]))
})

# The layouts' scratch files in R's session folder. Linux and macOS remove a
# scratch file's name as soon as it is mapped; Windows keeps the name of an
# open file and removes it when the file is closed (FILE_FLAG_DELETE_ON_CLOSE,
# src/chunks.c), which the viewer stopping does -- and the system does
# however R ends.
layout_scratch <- function() list.files(tempdir(), pattern = "^cellucid-layout-")

test_that("a served expression matrix is laid out once in the background, its chunks made from the matrix until then", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S", cache_bytes = 2000)
  store <- viewer$store
  # Laid out (test_viewer waits): X's chunks are slices of the layout, the
  # cache never holds them, and no scratch file is named in the folder.
  expect_identical(cellucid:::.native_layout_state(store$layouts, 0L)[[1L]], 2)
  if (.Platform$OS.type != "windows") expect_identical(layout_scratch(), character())
  laid <- lapply(c("X/data/0", "X/indices/0"), function(key) http_request(served_url(viewer, key)))
  expect_identical(vapply(laid, `[[`, 0L, "status"), c(200L, 200L))
  expect_false(any(startsWith(as.character(names(store$cache$sizes)), "X")))
  # While a matrix is laid out, a chunk (or a range of one) is made from the
  # matrix itself: the same bytes, never a wait.
  testthat::local_mocked_bindings(.native_layout_state = function(layouts, index) c(1, 250, 1000, 3), .package = "cellucid")
  during <- lapply(c("X/data/0", "X/indices/0"), function(key) http_request(served_url(viewer, key)))
  expect_identical(vapply(during, `[[`, 0L, "status"), c(200L, 200L))
  expect_identical(lapply(during, `[[`, "body"), lapply(laid, `[[`, "body"))
  ranged <- http_request(served_url(viewer, "X/indices/0"), list(Range = "bytes=4-11"))
  expect_identical(ranged$status, 206L)
  expect_identical(ranged$body, laid[[2L]]$body[5:12])
})

test_that("stopping a viewer stops its layouts and lets their files go", {
  skip_without_sce()
  before <- layout_scratch()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  layouts <- viewer$store$layouts
  # The counts beside X, laid out once asked for.
  expect_identical(http_request(served_url(viewer, "layers/counts/data/0"))$status, 200L)
  later <- viewer$store$later_layouts[[1L]]$layouts
  # Its scratch files (two a matrix laid out): named only on Windows, while
  # they are open.
  named <- setdiff(layout_scratch(), before)
  laid_out <- unlist(lapply(c(list(viewer$store), viewer$store$later_layouts), `[[`, "layout_labels"))
  expect_identical(laid_out, c("X", "layers/counts"))
  expect_length(named, if (.Platform$OS.type == "windows") 2L * length(laid_out) else 0L)
  cellucid_stop(viewer)
  for (stopped in list(layouts, later)) expect_viewer_refusal(cellucid:::.native_layout_state(stopped, 0L), "viewer-store-closed")
  expect_identical(intersect(layout_scratch(), named), character())
})

test_that("a Host that does not name the server is refused, and so is a foreign WebSocket", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  health <- function(host) http_request(paste0(viewer$url, "/_cellucid/health"), list(Host = host))
  # The attacker of a rebound name chooses its port as freely, so no port
  # makes a foreign name this server's. The answer never says the name back,
  # and tells a person behind a proxy the way in.
  for (host in c("attacker.example", "127.0.0.1.nip.example", "localhost.attacker.example", "x.localhost")) {
    for (port in c("", paste0(":", viewer$port), ":80", ":9000")) {
      refused <- health(paste0(host, port))
      expect_identical(refused$status, 421L, info = paste0(host, port))
      expect_false(grepl(host, rawToChar(refused$body), fixed = TRUE))
    }
  }
  expect_match(rawToChar(refused$body), "allowed_hosts", fixed = TRUE)
  for (host in c("127.0.0.1:0", "127.0.0.1:65536", "me@127.0.0.1")) expect_identical(health(host)$status, 421L, info = host)
  # A loopback name is served on any port: `ssh -L 9000:127.0.0.1:<port>`.
  for (host in c(paste0("localhost:", viewer$port), "localhost", "localhost:9000", "127.0.0.1:9000", "[::1]:9000")) {
    expect_identical(health(host)$status, 200L, info = host)
  }
  # Each refused socket is closed by the server as httpuv opens it, never
  # left to say hello (ws_refused_close(), helper-viewer.R).
  foreign <- ws_open(viewer, origin = "https://attacker.example")
  expect_identical(foreign$status, 403L)
  expect_identical(ws_refused_close(foreign)$code, 1008L)
  ws_close(foreign)
  anonymous <- ws_open(viewer, origin = NULL)
  expect_identical(anonymous$status, 403L)
  expect_identical(ws_refused_close(anonymous)$code, 1008L)
  ws_close(anonymous)
  rebound <- ws_open(viewer, host = "attacker.example")
  expect_identical(rebound$status, 421L)
  expect_identical(ws_refused_close(rebound)$code, 1008L)
  ws_close(rebound)
  expect_null(viewer$socket)
})

test_that("cross-origin reads are open to the hosted app and loopback pages only, as in Python", {
  allowed <- function(origin) {
    headers <- cellucid:::.cors_headers(list(HTTP_ORIGIN = origin))
    identical(headers[["Access-Control-Allow-Origin"]], origin)
  }
  for (origin in c("https://app.cellucid.com", "http://localhost:3000", "http://127.0.0.1:8000")) {
    expect_true(allowed(origin), info = origin)
  }
  # No other page on a cellucid.com name: the documentation site runs its
  # host's scripts and must not read a served dataset.
  for (origin in c("https://cellucid.com", "https://docs.cellucid.com", "https://preview.cellucid.com", "http://app.cellucid.com",
                   "https://app.cellucid.com.example.org", "https://theislab.github.io", "null")) {
    expect_false(allowed(origin), info = origin)
  }
})

test_that("allowed_hosts lets a proxy's name through", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S", allowed_hosts = "rstudio.example.org")
  expect_identical(http_request(paste0(viewer$url, "/_cellucid/health"), list(Host = "rstudio.example.org:443"))$status, 200L)
  expect_argument_refusal(cellucid_serve(small_sce(), port = 0L, allowed_hosts = "https://x.org", quiet = TRUE), "argument-allowed-hosts-name")
})

test_that("the channel welcomes the viewer's credentials and refuses others", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  wrong <- ws_open(viewer)
  ws_send_json(wrong, utils::modifyList(page_hello(viewer), list(viewerToken = strrep("0", 32))))
  expect_identical(ws_receive(wrong)$code, 4401L)
  ws_close(wrong)
  rude <- ws_open(viewer)
  ws_send_json(rude, list(type = "ready", n_cells = 1, n_obs = 1, dimensions = 2))
  expect_identical(ws_receive(rude)$code, 1008L)
  ws_close(rude)
  elsewhere <- ws_open(viewer, path = "/elsewhere")
  expect_identical(ws_receive(elsewhere)$code, 1008L)
  ws_close(elsewhere)

  first <- ws_welcomed(viewer)
  second <- ws_welcomed(viewer)
  expect_identical(ws_receive(first)$code, 4409L)
  ws_close(first)
  # A frame that breaks the protocol closes the channel with 1008.
  ws_send_text(second, "{\"type\":\"ready\"}")
  expect_identical(ws_receive(second)$code, 1008L)
  ws_close(second)
})

test_that("a page of another release ends every wait with what to update", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  schema <- cellucid:::.viewer_protocol_schema
  for (other in list(NULL, schema - 1L, schema + 1L, "6")) {
    page <- ws_open(viewer)
    # Another release may say more in its hello than this one knows. The
    # person is told where they are: at once outside a notebook.
    expect_warning({
      ws_send_json(page, c(page_hello(viewer, other), more = 1))
      expect_identical(ws_receive(page)$code, 1008L)
    })
    ws_close(page)
    expect_viewer_refusal(cellucid_wait_ready(viewer, timeout = patience), "host-other-release")
  }
  # A page that fits opens the viewer: nothing is left of the refusal, and a
  # stray page of another release does not end its waits.
  fits <- ws_welcomed(viewer)
  stray <- ws_open(viewer)
  ws_send_json(stray, page_hello(viewer, schema + 1L))
  expect_identical(ws_receive(stray)$code, 1008L)
  ws_close(stray)
  expect_viewer_refusal(cellucid_wait_event(viewer, "click", timeout = 0.05), "viewer-timeout")
  ws_close(fits)
})

test_that("actions wait for the channel and go out in order, each answered or refused by its request", {
  skip_without_sce()
  object <- small_sce(alt = FALSE)
  viewer <- test_viewer(object, dataset_id = "s", dataset_name = "S")
  highlight <- cellucid_highlight_cells(viewer, c("cell3", "cell1"), color = "#123456")
  color <- cellucid_color_by(viewer, field = list(source = "obs", key = "cluster"))
  hide <- cellucid_cells_visibility_set(viewer, c(TRUE, FALSE, rep(TRUE, 10)), visible = FALSE)
  reset <- cellucid_camera_reset(viewer, "live")
  expect_identical(highlight$state, "waiting for the viewer")
  client <- ws_welcomed(viewer)
  frames <- lapply(1:4, function(i) ws_receive(client))
  received <- lapply(frames, function(frame) frame$json)
  # An action that names cells is a binary frame; every other one is text.
  expect_identical(vapply(frames, function(frame) frame$opcode, 0L), c(2L, 1L, 2L, 1L))
  expect_identical(vapply(received, function(x) x$type, ""), c("action", "action", "action", "action"))
  expect_identical(vapply(received[1:4], function(x) x$action, ""), c("highlight.cells", "color.by", "cells.visibility.set", "camera.reset"))
  # Cells by original position, 0-based, in the order given.
  expect_identical(received[[1L]]$params, list(color = "#123456", cells = c(2, 0)))
  expect_identical(received[[2L]]$params, list(field = list(source = "obs", key = "cluster")))
  expect_identical(received[[3L]]$params, list(visible = FALSE, cells = c(0, 2:11)))
  expect_identical(received[[4L]]$params, list(view = "live"))
  expect_identical(highlight$state, "sent")
  expect_identical(received[[1L]]$requestId, highlight$id)
  # Once welcomed, an action goes out at once.
  everyone <- cellucid_cells_visibility_set(viewer, NULL, visible = TRUE)
  expect_identical(ws_receive(client)$json$params, list(cells = NULL, visible = TRUE))
  single <- cellucid_highlight_cells(viewer, 12)
  expect_identical(ws_receive(client)$json$params$cells, 11)
  expect_action_argument_refusal(cellucid_highlight_cells(viewer, 13), "cells-not-in-dataset")
  expect_action_argument_refusal(cellucid_highlight_cells(viewer, "nope"), "cells-not-in-dataset")
  expect_action_argument_refusal(cellucid_highlight_cells(viewer, c(2, 2)), "action-cells-twice")

  # The viewer answers each: an outcome and the step it made, or a refusal
  # naming its request.
  answer <- function(id, outcome, step) {
    header <- charToRaw(as.character(jsonlite::toJSON(list(type = "action_result", requestId = id, step = step, unrecorded = NULL, said = list()), auto_unbox = TRUE, null = "null")))
    body <- charToRaw(as.character(jsonlite::toJSON(outcome, auto_unbox = TRUE, null = "null")))
    ws_send_binary(client, c(cellucid:::.encode_uint32(length(header)), header, body))
  }
  answer(highlight$id, list(group = "highlight_1", page = "Page 1", cells = 2L), list(id = "s1", label = "Highlighted 2 cells"))
  answer(color$id, NULL, list(id = "s2", label = "Colored by cluster"))
  ws_send_json(client, list(type = "command_error", command = "action", requestId = hide$id,
                            reason = "There is no field \"nope\".", code = "no-such-field", kind = "no-target"))
  seen <- list()
  cellucid_on(viewer, "action_result", function(event) seen[[length(seen) + 1L]] <<- event)
  said <- expect_warning(run_loop_until(function() hide$done))
  expect_identical(conditionMessage(said), "The viewer did not take cellucid_cells_visibility_set(): There is no field \"nope\".")
  expect_identical(cellucid_action_result(highlight, timeout = patience), list(group = "highlight_1", page = "Page 1", cells = 2L))
  expect_identical(highlight$step, list(id = "s1", label = "Highlighted 2 cells"))
  expect_null(cellucid_action_result(color, timeout = patience))
  expect_identical(color$state, "answered")
  expect_identical(expect_error(cellucid_action_result(hide, timeout = patience), class = "cellucid_action_refused")$code, "no-such-field")
  expect_identical(hide$state, "refused")
  expect_output(print(highlight), "highlight.cells .*answered, step s1: Highlighted 2 cells")
  # A refusal the call that asked waits for is said by that call alone.
  later::later(function() {
    ws_send_json(client, list(type = "command_error", command = "action", requestId = reset$id, reason = "No view.",
                              code = NULL, kind = NULL))
  }, 0.1)
  refused <- expect_no_warning(expect_error(cellucid_action_result(reset, timeout = patience), class = "cellucid_action_refused"))
  expect_identical(refused$reason, "No view.")
  expect_length(seen, 2L)
  # The answer is kept while the request is; an answer to a request nobody
  # holds any more is let go as it arrives.
  orphan <- everyone$id
  rm(everyone)
  invisible(gc())
  expect_true(viewer$action_requests[[orphan]]$orphan)
  answer(orphan, NULL, NULL)
  answer(single$id, list(group = "highlight_2"), list(id = "s3", label = "Highlighted 1 cell"))
  run_loop_until(function() is.null(viewer$action_requests[[orphan]]) && single$done)
  expect_identical(cellucid_action_result(single), list(group = "highlight_2"))
  expect_identical(cellucid_action_result(single), list(group = "highlight_2"))
  ws_close(client)
})

test_that("events reach the hooks, a selection by index and by name", {
  skip_without_sce()
  object <- small_sce(alt = FALSE)
  viewer <- test_viewer(object, dataset_id = "s", dataset_name = "S")
  seen <- list()
  cellucid_on(viewer, "selection", function(event) seen$selection <<- event)
  cellucid_on(viewer, "hover", function(event) seen$hover <<- event)
  cellucid_on(viewer, "click", function(event) stop("a broken hook"))
  client <- ws_welcomed(viewer)
  ws_send_json(client, list(type = "ready", n_cells = 12, n_obs = 12, dimensions = 2))
  ws_send_json(client, list(type = "hover", cell = 3, position = list(x = 0.5, y = -1, z = 0)))
  header <- charToRaw("{\"type\":\"selection\",\"source\":\"lasso\"}")
  ws_send_binary(client, c(cellucid:::.encode_uint32(length(header)), header, cellucid:::.encode_uint32(c(0, 4, 11))))
  run_loop_until(function() !is.null(seen$selection))
  expect_identical(seen$selection$cells, c(1L, 5L, 12L))
  expect_identical(seen$selection$cell_names, colnames(object)[c(1, 5, 12)])
  expect_identical(cellucid_selection(viewer)$source, "lasso")
  # Cells are R's 1-based positions in every event (the wire's 3 is cell 4).
  expect_identical(seen$hover$cell, 4L)
  expect_identical(seen$hover$cell_name, colnames(object)[[4L]])
  expect_identical(cellucid_wait_ready(viewer, timeout = patience), list(n_cells = 12L, n_obs = 12L, dimensions = 2L))
  # A "ready" handler registered once the viewer is ready (a later notebook
  # cell) runs at once with that event, and once: not again until the viewer
  # loads again.
  readies <- list()
  cellucid_on(viewer, "ready", function(event) readies[[length(readies) + 1L]] <<- event)
  expect_identical(readies, list(list(n_cells = 12L, n_obs = 12L, dimensions = 2L)))
  ws_send_json(client, list(type = "ready", n_cells = 12, n_obs = 12, dimensions = 3))
  run_loop_until(function() length(readies) == 2L)
  expect_identical(readies[[2L]]$dimensions, 3L)
  ws_send_json(client, list(type = "click", cell = 1, button = 0, shift = FALSE, ctrl = FALSE))
  said <- expect_warning(run_loop_until(function() !is.null(viewer$last$click)))
  expect_identical(conditionMessage(said), "A cellucid_on(\"click\") hook failed: a broken hook")
  cellucid_off(viewer, "selection")
  expect_null(viewer$hooks$selection)
  ws_close(client)
})

test_that("a large selection is decoded at once", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  # A viewer that knows neither its cells' names nor their count (a file
  # only the browser reads), so a million indices are all in range.
  viewer$cell_names <- NULL
  viewer$n_cells <- NULL
  client <- ws_welcomed(viewer)
  header <- charToRaw("{\"type\":\"selection\",\"source\":\"lasso\"}")
  cells <- seq(0, 1e6 - 1)
  ws_send_binary(client, c(cellucid:::.encode_uint32(length(header)), header, cellucid:::.encode_uint32(cells)))
  run_loop_until(function() !is.null(viewer$selection))
  expect_identical(length(viewer$selection$cells), 1000000L)
  expect_identical(viewer$selection$cells[[1000000L]], 1000000L)
  ws_close(client)
})

test_that("a session bundle arrives as the session file it asked for, read and checked", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  client <- ws_welcomed(viewer)
  # Unasked bundles are not kept.
  unasked <- charToRaw("{\"type\":\"session_bundle\",\"requestId\":\"nobody\"}")
  ws_send_binary(client, c(cellucid:::.encode_uint32(length(unasked)), unasked, charToRaw("CELLUCID")))
  suppressWarnings(for (i in 1:20) later::run_now(0.02))
  expect_null(viewer$last$session_bundle)
  fixture <- testthat::test_path("fixtures", "history_golden", "history_golden.cellucid-session")
  send <- function(body) {
    function() {
      command <- ws_receive(client)$json
      header <- charToRaw(paste0("{\"type\":\"session_bundle\",\"requestId\":\"", command$requestId, "\"}"))
      ws_send_binary(client, c(cellucid:::.encode_uint32(length(header)), header, body))
    }
  }
  later::later(send(readBin(fixture, "raw", file.size(fixture))), 0.2)
  target <- tempfile(fileext = ".cellucid-session")
  session <- cellucid_session_result(cellucid_request_session(viewer), file = target, timeout = patience)
  expect_s3_class(session, "cellucid_session")
  expect_identical(session$path, normalizePath(target, winslash = "/"))
  expect_identical(cellucid_file_sha256(target), cellucid_file_sha256(fixture))
  expect_identical(cellucid_histories(session)$name, c("Annotation", "Annotation (replay)", "Annotation"))
  expect_length(viewer$session_requests, 0L)
  # A file of another session format is reported to the one waiting for it,
  # in the viewer's own words.
  later::later(send(charToRaw("CELLUCID_SESSION/4\nbody")), 0.2)
  refused <- expect_no_warning(expect_viewer_refusal(cellucid_session_result(cellucid_request_session(viewer), timeout = patience), "bundle-other-format"))
  expect_match(conditionMessage(refused), viewer$last$command_error$reason, fixed = TRUE)
  # By the code every reader refuses such a file by, the error's too.
  expect_identical(viewer$last$command_error$code, "bundle-other-format")
  # One nobody waits for is said as it arrives (as every refused command is).
  request <- cellucid_request_session(viewer)
  send(charToRaw("not a session"))()
  said <- expect_warning(run_loop_until(function() !is.null(viewer$session_requests[[request$id]]$failed)))
  expect_identical(viewer$last$command_error$code, "bundle-signature")
  expect_identical(conditionMessage(said), paste0("The viewer did not take cellucid_request_session(): ", viewer$last$command_error$reason))
  expect_viewer_refusal(cellucid_session_result(request, timeout = patience), "bundle-signature")
  ws_close(client)
})

test_that("waiting on a viewer that never answers stops with what to do", {
  skip_without_sce()
  viewer <- test_viewer(small_sce(alt = FALSE), dataset_id = "s", dataset_name = "S")
  request <- cellucid_request_session(viewer)
  error <- expect_viewer_refusal(cellucid_session_result(request, timeout = 0.3), "viewer-timeout")
  # An error is logged and pasted: it never carries the viewer's token.
  expect_false(grepl(viewer$viewer_token, conditionMessage(error), fixed = TRUE))
  # The request stays open: collected later, once a viewer answers it.
  expect_length(viewer$session_requests, 1L)
})

test_that("stopping freezes the page, closes the channel and frees the port for a new viewer", {
  skip_without_sce()
  object <- small_sce(alt = FALSE)
  viewer <- cellucid_serve(object, dataset_id = "s", dataset_name = "S", port = 0L, web_cache_dir = viewer_fixture_web_cache(), web_source_url = NULL, quiet = TRUE)
  port <- viewer$port
  client <- ws_welcomed(viewer)
  expect_true(viewer$viewer_id %in% vapply(cellucid_viewers(), function(v) v$viewer_id, ""))
  cellucid_stop(viewer)
  # The open page is told to freeze (it keeps its last view), as Python's stop() tells it.
  expect_identical(ws_receive(client)$json$type, "freeze")
  expect_identical(ws_receive(client)$code, 1001L)
  ws_close(client)
  expect_false(viewer$running)
  expect_viewer_refusal(cellucid_highlight_cells(viewer, 1), "viewer-stopped")
  cellucid_stop(viewer)
  again <- cellucid_serve(object, dataset_id = "s", dataset_name = "S", port = port, web_cache_dir = viewer_fixture_web_cache(), web_source_url = NULL, quiet = TRUE)
  on.exit(cellucid_stop(again))
  expect_identical(again$port, port)
  expect_identical(http_request(paste0(again$url, "/_cellucid/health"))$status, 200L)
})

test_that("several viewers run at once, a taken port is refused or passed over", {
  skip_without_sce()
  object <- small_sce(alt = FALSE)
  first <- test_viewer(object, dataset_id = "one", dataset_name = "One")
  second <- test_viewer(object, dataset_id = "two", dataset_name = "Two")
  expect_false(identical(first$port, second$port))
  expect_identical(http_json(paste0(first$url, "/_cellucid/datasets"))$datasets[[1L]]$id, "one")
  expect_identical(http_json(paste0(second$url, "/_cellucid/datasets"))$datasets[[1L]]$id, "two")
  taken <- expect_viewer_refusal(
    cellucid_serve(object, port = first$port, web_cache_dir = viewer_fixture_web_cache(), web_source_url = NULL, quiet = TRUE),
    "viewer-port-taken"
  )
  # cellucid-python's bind_refusal() sentence, with R's spelling.
  expect_identical(conditionMessage(taken), paste0(
    "Port ", first$port, " is already in use on 127.0.0.1, so Cellucid could not start its server there. Another ",
    "program is listening on that port, often an earlier Cellucid that was never stopped. Serve on a ",
    "different port with port = 9000, or let the operating system pick a free one with port = 0 and use the ",
    "Viewer URL it prints."
  ))
  # The default port, taken, is passed over for the next free one. The port
  # `first` holds stands in for 8765, which any other program on the machine
  # may take or let go while this test runs.
  expect_identical(formals(cellucid_serve)$port, cellucid:::.default_port)
  taken <- first$port
  bind_viewer <- cellucid:::.bind_viewer
  local_mocked_bindings(
    .default_port = taken,
    .refused_ports = function() list(ports = taken + 1:2, notice = ""),
    .bind_viewer = function(viewer, port, port_given, quiet) bind_viewer(viewer, if (port_given) port else taken, port_given, quiet),
    .package = "cellucid"
  )
  # Every message captured: the address it says carries the viewer's token,
  # which test output (a CI log) never shows.
  said <- capture_messages(
    third <- cellucid_serve(object, dataset_id = "three", dataset_name = "Three", web_cache_dir = viewer_fixture_web_cache(), web_source_url = NULL)
  )
  on.exit(cellucid_stop(third), add = TRUE)
  expect_match(said, paste0("Port ", taken, " is in use; serving on [0-9]+"), all = FALSE)
  # The person is told the address to open, once, token and all.
  expect_identical(sum(grepl(third$viewer_token, said, fixed = TRUE)), 1L)
  expect_gt(third$port, taken + 2L)
  # The first started first.
  listed <- function() vapply(cellucid_viewers(), function(viewer) viewer$viewer_id, "")
  ids <- c(first$viewer_id, second$viewer_id, third$viewer_id)
  expect_identical(intersect(listed(), ids), ids)
  # One that does not stop leaves the others stopped, and can be tried again.
  server <- second$server
  second$server <- list(stop = function() stop("the port is held"))
  expect_viewer_refusal(cellucid_stop_all(), "viewer-shutdown")
  expect_identical(listed(), second$viewer_id)
  second$server <- server
  expect_identical(http_request(paste0(second$url, "/_cellucid/health"))$status, 200L)
  expect_identical(cellucid_stop_all(), 1L)
  expect_false(server$isRunning())
  expect_length(cellucid_viewers(), 0L)
})

test_that("a port that browsers refuse is served when asked for, and said even when quiet", {
  skip_without_sce()
  object <- small_sce(alt = FALSE)
  # Another program of this machine may hold one of them.
  expect_shared_file("inst/browser_refused_ports.json", "tests/fixtures/browser-refused-ports.json")
  for (port in Filter(function(port) port > 1023L, cellucid:::.refused_ports()$ports)) {
    said <- capture_messages(viewer <- tryCatch(
      cellucid_serve(object, dataset_id = "p", dataset_name = "P", port = port, serve_web_ui = FALSE, quiet = TRUE),
      cellucid_viewer_error = function(error) NULL
    ))
    if (!is.null(viewer)) break
  }
  on.exit(cellucid_stop(viewer))
  expect_identical(viewer$port, port)
  expect_identical(said, paste0(cellucid:::.fill_message(cellucid:::.refused_ports()$notice, port = port), "\n"))
})

test_that("a file rewritten while it is served is a new version, in place or replaced", {
  skip_if_not_installed("Matrix")
  args <- prepare_fixture(file.path(tempfile(), "f.zarr.zip"))
  args$format <- "zarr.zip"
  zip <- suppressMessages(do.call(cellucid_prepare, args))
  viewer <- test_viewer(zip)
  url <- paste0(viewer$url, "/_cellucid/anndata/", viewer$served$route_name)
  listed <- function() http_json(paste0(viewer$url, "/_cellucid/datasets"))$datasets[[1L]]$anndata$file
  first <- listed()
  expect_identical(http_request(url, list(`If-None-Match` = first$etag))$status, 304L)
  expect_identical(listed()$etag, first$etag)

  # Rewritten in place, the same size, its modification time put back (as a
  # copy that keeps it would): still a new version.
  bytes <- readBin(zip, "raw", file.size(zip))
  modified <- file.mtime(zip)
  Sys.sleep(0.05)
  connection <- file(zip, "r+b")
  seek(connection, 0L, rw = "write")
  writeBin(rev(bytes[1:8]), connection)
  close(connection)
  Sys.setFileTime(zip, modified)
  second <- listed()
  expect_identical(second$size, first$size)
  expect_false(identical(second$etag, first$etag))
  stale <- http_request(url, list(`If-None-Match` = first$etag))
  expect_identical(stale$status, 200L)
  expect_identical(stale$headers[["etag"]], second$etag)
  # A range asked of the old version is answered whole, as the new one.
  ranged <- http_request(url, list(Range = "bytes=0-7", `If-Range` = first$etag))
  expect_identical(ranged$status, 200L)
  expect_identical(ranged$body[1:8], rev(bytes[1:8]))

  # Replaced by another file moved over it.
  Sys.sleep(0.05)
  other <- tempfile(tmpdir = dirname(zip))
  writeBin(bytes, other)
  expect_true(file.rename(other, zip))
  expect_false(listed()$etag %in% c(first$etag, second$etag))

  # A file that is gone is not listed as if it were there.
  unlink(zip)
  gone <- http_request(paste0(viewer$url, "/_cellucid/datasets"))
  expect_identical(gone$status, 404L)
  expect_identical(rawToChar(gone$body), paste0(basename(zip), " is no longer readable"))
  expect_identical(gone$headers[["cellucid-refusal"]], "viewer-file-unreadable")
  gone <- http_request(url)
  expect_identical(gone$status, 404L)
  expect_identical(gone$headers[["cellucid-refusal"]], "viewer-file-unreadable")
})

test_that("a served file's validator is read from the file opened, never from its path", {
  # A name outside every single-byte code page: on Windows the file is opened by its UTF-16 name. A Linux session that is
  # not in UTF-8 has no such name.
  name <- if (.Platform$OS.type == "windows" || l10n_info()[["UTF-8"]]) "café α.h5ad" else "counts.h5ad"
  path <- file.path(tempfile("cellucid_version_"), name)
  dir.create(dirname(path))
  writeBin(as.raw(0:255), path)
  version <- cellucid:::.file_version(path)
  expect_identical(version$size, 256)
  # The size, modification time, status-change time and identity, as hex.
  expect_match(version$etag, "^\"100-[0-9a-f]+-[0-9a-f]+-[0-9a-f]+\"$")
  expect_identical(cellucid:::.file_version(path), version)
  # What a path's file.info() reports is not the validator (on Windows its
  # ctime is the creation time, which a rewrite in place keeps): times it
  # reports otherwise change nothing.
  file_info <- base::file.info
  testthat::local_mocked_bindings(
    file.info = function(...) {
      info <- file_info(...)
      info$mtime <- info$mtime - 1
      info$ctime <- info$ctime - 1
      info
    },
    .package = "base"
  )
  expect_identical(cellucid:::.file_version(path), version)
  # A copy with the same bytes, its modification time copied (cp -p), is
  # another file.
  copy <- file.path(dirname(path), "copy.h5ad")
  expect_true(file.copy(path, copy, copy.date = TRUE))
  expect_false(identical(cellucid:::.file_version(copy)$etag, version$etag))
  # A folder, or a file that is gone, has no version.
  expect_null(cellucid:::.file_version(dirname(path)))
  unlink(copy)
  expect_null(cellucid:::.file_version(copy))
})

test_that("a prepared store or file given by path is served from disk", {
  skip_if_not_installed("Matrix")
  args <- prepare_fixture(file.path(tempfile(), "f.zarr"))
  folder <- suppressMessages(do.call(cellucid_prepare, args))
  args$out_path <- sub("\\.zarr$", ".zarr.zip", args$out_path)
  args$format <- "zarr.zip"
  zip <- suppressMessages(do.call(cellucid_prepare, args))

  viewer <- test_viewer(zip)
  expect_identical(viewer$served[c("kind", "layout")], list(kind = "zarr", layout = "zip"))
  url <- paste0(viewer$url, "/_cellucid/anndata/", viewer$served$route_name)
  datasets <- http_json(paste0(viewer$url, "/_cellucid/datasets"))$datasets[[1L]]
  expect_identical(datasets$anndata$file$size, as.integer(file.size(zip)))
  # The store's own identity names it.
  expect_identical(datasets[c("id", "name")], list(id = "fixture", name = "Fixture"))
  expect_identical(datasets$anndata$file$url, "_cellucid/anndata/fixture.zarr.zip")
  whole <- http_request(url)
  expect_identical(whole$body, readBin(zip, "raw", file.size(zip)))
  part <- http_request(url, list(Range = "bytes=100-163"))
  expect_identical(part$body, whole$body[101:164])
  # The list states the validator the bytes are answered with: the version
  # the viewer files what it keeps of the file under.
  expect_match(datasets$anndata$file$etag, '^"[0-9a-f]+-[0-9a-f]+-[0-9a-f]+-[0-9a-f]+"$')
  expect_identical(whole$headers[["etag"]], datasets$anndata$file$etag)

  viewer <- test_viewer(folder, latent_key = "X_pca", obs_keys = c("cluster"))
  health <- http_json(paste0(viewer$url, "/_cellucid/health"))
  expect_identical(health[c("format", "n_cells", "n_genes")], list(format = "zarr", n_cells = 6L, n_genes = 4L))
  expect_identical(
    http_json(paste0(viewer$url, "/_cellucid/datasets"))$datasets[[1L]]$anndata$defaults,
    list(latentKey = "X_pca", obsKeys = list("cluster"))
  )
  # The neighbor graph and the expression matrix a file opens on, in the
  # viewer's spelling, as cellucid-python's serve_anndata(knn_key=,
  # expression_source=) states them.
  viewer <- test_viewer(folder, knn_key = "connectivities", expression_source = "layer:counts")
  expect_identical(
    http_json(paste0(viewer$url, "/_cellucid/datasets"))$datasets[[1L]]$anndata$defaults,
    list(knn = "connectivities", expression = "layers/counts")
  )
  for (case in list(c("X", "X"), c("raw", "raw/X"), c("layer:counts", "layers/counts"))) {
    expect_identical(cellucid:::.served_defaults(list(expression_source = case[[1L]]))$expression, case[[2L]])
  }
  for (bad in list("raw.X", "layer:", "layer:a/b", "layers/counts", NA_character_, 1)) {
    expect_argument_refusal(cellucid:::.served_defaults(list(expression_source = bad)), "argument-expression-source")
  }
  expect_argument_refusal(cellucid:::.served_defaults(list(knn_key = "")), "argument-text")
  expect_argument_refusal(cellucid:::.served_defaults(list(knn_key = c("a", "b"))), "argument-text")
  key <- http_request(served_url(viewer, "X/indptr/0"))
  expect_identical(key$body, readBin(file.path(folder, "X/indptr/0"), "raw", file.size(file.path(folder, "X/indptr/0"))))
  expect_identical(http_request(served_url(viewer, "../f.zarr.zip"))$status, 404L)

  # A folder without consolidated metadata gets it built in memory.
  unlink(file.path(folder, ".zmetadata"))
  viewer <- test_viewer(folder)
  consolidated <- jsonlite::fromJSON(text_of(http_request(served_url(viewer, ".zmetadata"))$body), simplifyVector = FALSE)
  expect_identical(consolidated$zarr_consolidated_format, 1L)
  expect_true(all(c(".zgroup", "obs/.zattrs", "X/data/.zarray") %in% names(consolidated$metadata)))
  expect_argument_refusal(cellucid_serve(folder, latent = "x", quiet = TRUE), "argument-path-argument")

  # A Zarr reader takes a 404 as an unwritten chunk, its fill value: only a
  # key of a folder that is there is answered so, never a file that cannot be
  # read, nor any key of a folder that was moved.
  absent <- http_request(served_url(viewer, "X/indptr/99"))
  expect_identical(absent$status, 404L)
  expect_null(absent$headers[["cellucid-refusal"]])
  unreadable <- function() {
    answer <- http_request(served_url(viewer, "X/indptr/0"))
    expect_identical(answer$status, 500L)
    expect_identical(answer$headers[["cellucid-refusal"]], "viewer-file-unreadable")
  }
  chunk <- file.path(folder, "X/indptr/0")
  Sys.chmod(chunk, "000")
  if (file.access(chunk, 4L) != 0L) unreadable()
  Sys.chmod(chunk, "644")
  Sys.chmod(dirname(chunk), "000")
  if (file.access(dirname(chunk), 1L) != 0L) unreadable()
  Sys.chmod(dirname(chunk), "755")
  expect_identical(http_request(served_url(viewer, "X/indptr/0"))$status, 200L)
  moved <- paste0(folder, ".moved")
  expect_true(file.rename(folder, moved))
  for (key in c("X/indptr/0", "X/indptr/99")) {
    gone <- http_request(served_url(viewer, key))
    expect_identical(gone$status, 409L)
    expect_identical(gone$headers[["cellucid-refusal"]], "viewer-file-changed")
    expect_match(rawToChar(gone$body), paste(basename(folder), "is gone from disk"), fixed = TRUE)
  }
})

test_that("arguments that do not choose what is shown are refused by name", {
  skip_without_sce()
  expect_argument_refusal(cellucid_serve(small_sce(), zarr_format = 3, quiet = TRUE), "argument-unknown")
  # How it opens is no argument of the data's: those that say it are named too.
  said <- expect_argument_refusal(cellucid_serve(small_sce(), open = FALSE, quiet = TRUE), "argument-unknown")
  expect_match(conditionMessage(said), "\"pane\"", fixed = TRUE)
  expect_argument_refusal(cellucid_serve(small_sce(), "positional", quiet = TRUE), "argument-unnamed")
  expect_argument_refusal(cellucid_view(), "argument-required")
  expect_argument_refusal(cellucid_serve(small_sce(), port = 70000, quiet = TRUE), "argument-port")
  # The seed of a served object's priority order is fixed (0, a prefix for the default subsample).
  expect_argument_refusal(cellucid_serve(small_sce(), priority_seed = 3, quiet = TRUE), "argument-unknown")
})

test_that("a served object takes total_counts, the column of its cells' totals, as cellucid_prepare() does", {
  skip_without_sce()
  sce <- small_sce()
  adt <- SummarizedExperiment::assay(SingleCellExperiment::altExp(sce, "ADT"))
  SummarizedExperiment::colData(sce)$adt_total <- as.numeric(Matrix::colSums(adt)) + 1
  viewer <- test_viewer(sce, total_counts = c(ADT = "adt_total"))
  expect_true("total_counts" %in% cellucid:::.view_plan_arguments)
  expect_argument_refusal(cellucid_serve(sce, total_counts = c(ADT = "nowhere"), quiet = TRUE), "argument-total-counts-column")
})

test_that("a folder of files is listed to the viewer, each file with its size and version, and served file by file", {
  contents <- list(
    "GSM1_matrix.mtx" = "%%MatrixMarket matrix coordinate integer general\n2 3 2\n1 1 4\n2 3 1\n",
    "GSM1_barcodes.tsv" = "AAAC-1\nAAAG-1\nAAAT-1\n", "GSM1_genes.tsv" = "ENSG1\tA\nENSG2\tB\n",
    "more/caf\u00e9 1.txt" = "x"
  )
  folder <- file.path(folder_of(contents))
  viewer <- test_viewer(folder, dataset_id = "geo", dataset_name = "GEO")
  file <- http_json(paste0(viewer$url, "/_cellucid/datasets"))$datasets[[1L]]$anndata$file
  # A browser cannot list a folder: exactly what the web app's served-anndata.js requires.
  expect_identical(file[c("url", "kind", "layout")], list(url = "_cellucid/anndata/geo/", kind = "mtx", layout = "folder"))
  expect_identical(vapply(file$files, `[[`, "", "path"), sort(enc2utf8(names(contents)), method = "radix"))
  for (listed in file$files) {
    expect_setequal(names(listed), c("path", "size", "etag"))
    answer <- http_request(paste0(viewer$url, "/", file$url, utils::URLencode(listed$path)))
    expect_identical(rawToChar(answer$body), contents[[which(enc2utf8(names(contents)) == listed$path)]])
    expect_identical(answer$headers[["etag"]], listed$etag)
    expect_identical(length(answer$body), listed$size)
  }
  matrix <- paste0(viewer$url, "/", file$url, "GSM1_matrix.mtx")
  expect_identical(rawToChar(http_request(matrix, list(Range = "bytes=2-14"))$body), "MatrixMarket ")
  expect_identical(http_request(paste0(viewer$url, "/", file$url, "absent.tsv"))$status, 404L)
  # A MatrixMarket folder is read whole once by the browser; an outs/ folder's cells are in their own order.
  expect_null(.path_order_note(.classify_path(folder)))
  expect_match(.path_order_note(.classify_path(folder_of(list("filtered_feature_bc_matrix.h5" = "")))),
               "Its cells are in their own order", fixed = TRUE)
})

test_that("a file served as it is says what a subsample of it reads, unless it is in priority order", {
  skip_if_not_installed("Matrix")
  # An HDF5 file (its signature), which R cannot read to put in priority order.
  loom <- tempfile(fileext = ".loom")
  writeBin(c(as.raw(c(0x89, 0x48, 0x44, 0x46, 0x0d, 0x0a, 0x1a, 0x0a)), raw(4000L)), loom)
  note <- .path_order_note(.classify_path(loom))
  expect_match(note, "is served as it is. Its cells are in their own order:", fixed = TRUE)
  expect_match(note, "cellucid_view(object)", fixed = TRUE)
  expect_match(note, "cellucid serve <path>", fixed = TRUE)
  expect_no_match(note, "unless cellucid_prepare", fixed = TRUE)
  h5ad <- tempfile(fileext = ".h5ad")
  file.copy(loom, h5ad)
  expect_match(.path_order_note(.classify_path(h5ad)), "unless cellucid_prepare() or prepare() wrote it", fixed = TRUE)
  # A store cellucid_prepare() wrote in priority order: nothing to say, folder or zip.
  args <- prepare_fixture(file.path(tempfile(), "f.zarr"))
  args$priority_seed <- 0
  folder <- suppressMessages(do.call(cellucid_prepare, args))
  expect_null(.path_order_note(.classify_path(folder)))
  args$out_path <- sub("\\.zarr$", ".zarr.zip", args$out_path)
  args$format <- "zarr.zip"
  expect_null(.path_order_note(.classify_path(suppressMessages(do.call(cellucid_prepare, args)))))
  # One in its own order (no uns['cellucid']['priority']) is told.
  unlink(file.path(folder, "uns", "cellucid", "priority"), recursive = TRUE)
  expect_match(.path_order_note(.classify_path(folder)), "no reader of Zarr chunks", fixed = TRUE)
  # A SpatialData store is read in place from either package, so no other way to serve it is named.
  slide <- file.path(tempfile(), "slide.zarr")
  dir.create(file.path(slide, "shapes", "cells"), recursive = TRUE)
  writeLines('{"zarr_format": 3, "node_type": "group", "attributes": {"spatialdata_attrs": {"version": "0.2"}}}', file.path(slide, "zarr.json"))
  shapes <- file.path(slide, "shapes", "cells", "shapes.parquet")
  writeBin(as.raw(0:99), shapes)
  note <- .path_order_note(.classify_path(slide))
  expect_match(note, "the browser reads it in place", fixed = TRUE)
  expect_no_match(note, "cellucid serve", fixed = TRUE)
  # Its shapes, a file beside the arrays, are served as its arrays are.
  expect_identical(http_request(served_url(test_viewer(slide), "shapes/cells/shapes.parquet"))$body, as.raw(0:99))
  # Said when it is served (not when quiet).
  messages <- character()
  viewer <- withCallingHandlers(
    cellucid_serve(loom, dataset_id = "l", dataset_name = "L", port = 0L, serve_web_ui = FALSE),
    message = function(condition) {
      messages <<- c(messages, conditionMessage(condition))
      invokeRestart("muffleMessage")
    }
  )
  on.exit(cellucid_stop(viewer), add = TRUE)
  expect_true(any(grepl("Its cells are in their own order", messages, fixed = TRUE)))
})

test_that("a host this machine cannot serve from is refused saying so, not as a port taken", {
  skip_without_sce()
  # cellucid-python's bind_refusal() sentence, with R's spelling.
  for (host in c("no-such-host.invalid", "192.0.2.1")) {
    refusal <- expect_viewer_refusal(
      cellucid_serve(small_sce(alt = FALSE), dataset_id = "h", dataset_name = "H", host = host,
                     port = 0L, web_cache_dir = viewer_fixture_web_cache(), web_source_url = NULL, quiet = TRUE),
      "viewer-host"
    )
    expect_identical(
      conditionMessage(refusal),
      paste0("Host '", host, "' is not an address this machine can serve from. Use host = \"127.0.0.1\" to serve ",
             "only this computer, which is the default, or host = \"0.0.0.0\" to accept connections from other machines.")
    )
  }
})

test_that("zarr-python read every pair of stores this file compared", {
  expect_zarr_python_compared()
})
