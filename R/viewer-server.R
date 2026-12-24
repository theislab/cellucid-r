# The viewer's server: one httpuv server per viewer, mirroring the routes of
# cellucid-python's AnnData server (anndata_server.py, _server_base.py), so
# the web app's served-AnnData source reads it unchanged:
#
#   GET  /, /index.html, /<asset>           the verified web build (web-cache.R)
#   GET  /_cellucid/health                  {status, type, version, format, n_cells, n_genes}
#   GET  /_cellucid/info                    the same, with host and port
#   GET  /_cellucid/datasets                the dataset, its store and launch defaults
#   GET  /_cellucid/protocol                the viewer channel (viewer-protocol.R)
#   GET  /_cellucid/anndata/<name>[/<key>]  the store's bytes, with Range,
#                                           If-Range, If-None-Match and ETag
#   WS   /_cellucid/ws                      the viewer channel
#   GET  /_cellucid/agent/<viewer id>[/events], POST .../command
#                                           the viewer's endpoint for agents on
#                                           this computer (R/agent-link.R)
#
# An R object is served as a Cellucid-ready AnnData (or MuData) Zarr store
# held in memory, its cells in priority order under the served seed
# (viewer-api.R, .serve_object): the plan cellucid_prepare() writes (dataset-plan.R),
# uncompressed (the browser reads it over loopback), every chunk made when the
# browser asks for it (a Range of one, only its bytes), the chunks made by a
# transform kept in a least-recently-used cache bounded by `cache_bytes`
# (zarr-store.R), its expression matrices laid out gene-major once in the
# background on every core (expression-input.R, .laid_out_arrays(); a chunk
# asked for before is made from the layout's progress, only the part not laid
# out yet passed over). A file or
# a Zarr folder given by path is served from disk. The object is read when the
# viewer starts: changing it afterwards does not change what the viewer shows
# (R copies on change), so view it again to see the change.
#
# httpuv does its network work on a background thread and runs these
# handlers on R's main thread whenever R is idle (an RStudio or Positron
# console waiting at its prompt), so the console stays usable while a viewer
# is open. Every request is checked first (onHeaders): a Host header that
# does not name this server is answered 421 (DNS rebinding), and a WebSocket
# upgrade from another origin 403 -- and its socket, which httpuv opens all
# the same, closed at once (.on_server_ws_open()).
#
# Every answer is finished in one place (.finish_answer()): a HEAD's is its
# headers alone (.headers_alone()), every answer carries the CORS headers
# (.cors_headers()), and every answer to a path of the web app the
# cross-origin isolation headers (.isolation_headers()).

.viewer_registry <- new.env(parent = emptyenv())

.json_response <- function(value, status = 200L) {
  list(
    status = status,
    headers = list(`Content-Type` = "application/json"),
    body = .json_text(value)
  )
}

# The header that names the rule this server refuses a request by (its code,
# tests/testthat/fixtures/refusal_codes.json), as cellucid-python sends it
# (_server_base.py REFUSAL_HEADER). By it the web app knows the answer as
# Cellucid's and says its sentence as it is; an error without one is a host's
# that is not Cellucid's, or a proxy's, and is said in general words. An
# absent key of a store (404) carries none: it is an answer, not a refusal.
.refusal_header <- "Cellucid-Refusal"

.text_response <- function(status, message, refusal = NULL) {
  headers <- list(`Content-Type` = "text/plain")
  headers[[.refusal_header]] <- refusal
  list(status = status, headers = headers, body = message)
}

.unforeseen_failure <- paste(
  "Cellucid's server in R failed on this request for a reason it did not foresee.",
  "The R console or the notebook it runs in shows the error."
)

# The answer to a request for `path` that ended with `error`, over HTTP and to
# a widget alike. A refusal of the viewer's (.viewer_refused()) is written for
# the person, and is the answer. The words of any other error may name files of
# this computer: they are the R session's to read, and the answer says so.
.failed_response <- function(error, path) {
  .inform("Cellucid viewer: a request for ", path, " failed: ", conditionMessage(error))
  if (inherits(error, "cellucid_viewer_error")) return(.text_response(500L, conditionMessage(error), error$code))
  .text_response(500L, .unforeseen_failure, "viewer-fault")
}

# A body httpuv streams from a file, `owned` when it removes the file after.
# On Windows httpuv takes the bytes of the name for UTF-8 (CreateFileW()
# after converting them), so the name is handed over in UTF-8: in an R session
# that is not UTF-8 (Windows R before 4.2) a native name with a character such
# as an e-acute -- a store under a user's folder, the web app's cache in it,
# the session's temporary folder -- would name no file. Elsewhere a file's name
# is bytes, httpuv opens them as they are, and R names files in its native
# encoding, so the name is handed over in that.
.file_body <- function(path, owned = FALSE) {
  list(file = if (.Platform$OS.type == "windows") enc2utf8(path) else enc2native(path), owned = owned)
}

# --- Requests ----------------------------------------------------------------

.request_header <- function(req, name) {
  value <- req[[paste0("HTTP_", toupper(gsub("-", "_", name, fixed = TRUE)))]]
  if (is.null(value) || !nzchar(value)) NULL else value
}

# The host a Host (or Origin) authority names, or NULL when it is malformed. A
# port is checked and left out: no rule depends on it.
.host_of_authority <- function(text) {
  if (is.null(text)) return(NULL)
  match <- regmatches(text, regexec("^(\\[[0-9A-Fa-f:.]+\\]|[^:/@\\s\\[\\]]+)(?::([1-9][0-9]{0,4}))?$", text, perl = TRUE))[[1L]]
  if (length(match) == 0L || (nzchar(match[[3L]]) && as.integer(match[[3L]]) > 65535L)) return(NULL)
  tolower(gsub("^\\[|\\]$", "", match[[2L]]))
}

# Whether a bind address is an IP literal (IPv4 dotted quad, or IPv6).
.is_ip_literal <- function(host) {
  host <- gsub("^\\[|\\]$", "", host)
  ipv4 <- regmatches(host, regexec("^([0-9]{1,3})\\.([0-9]{1,3})\\.([0-9]{1,3})\\.([0-9]{1,3})$", host))[[1L]]
  if (length(ipv4) > 0L) return(all(as.integer(ipv4[-1L]) <= 255L))
  grepl(":", host, fixed = TRUE) && grepl("^[0-9A-Fa-f:.]+$", host)
}

# The Host check is skipped only when the server was positively bound to a
# non-loopback IP address (0.0.0.0, ::, or one interface's address) and no
# allowed_hosts were named: an explicit request for network exposure, whose
# legitimate names cannot be known here. A host name bound, or anything
# undetermined, is checked (cellucid-python's _requires_loopback_host_header).
.host_check_applies <- function(viewer) {
  length(viewer$allowed_hosts) > 0L || !.is_ip_literal(viewer$host) || .is_loopback_host(viewer$host)
}

# The port is not compared (cellucid-python's _host_header_is_authorized). A
# page cannot set Host: the browser writes the address it opened, so what
# gives a rebinding page away is its name, on whatever port. A loopback name
# with another port than the bound one is this machine's own way here, such as
# an SSH tunnel whose local port differs (ssh -L 9000:127.0.0.1:8765).
.host_is_authorized <- function(viewer, req) {
  if (!.host_check_applies(viewer)) return(TRUE)
  host <- .host_of_authority(.request_header(req, "Host"))
  !is.null(host) && (.is_loopback_host(host) || host %in% viewer$allowed_hosts)
}

# What a request that names this server by another name is answered: the way
# in, and never the name it came with.
.foreign_host_answer <- paste(
  "This server does not answer to the name it was opened by. Open it as localhost or 127.0.0.1.",
  "If the name is your proxy's, start the server with that name in allowed_hosts."
)

# A WebSocket upgrade is accepted from a page on this server's own host (the
# request's Host), on a loopback name, or on a host named in allowed_hosts;
# a handshake with no Origin is refused (cellucid-python's
# origin_is_allowed: a browser always sends one).
.origin_is_allowed <- function(viewer, req) {
  origin <- .request_header(req, "Origin")
  if (is.null(origin)) return(FALSE)
  parts <- regmatches(origin, regexec("^(https?)://([^/]+)$", origin))[[1L]]
  if (length(parts) == 0L) return(FALSE)
  host <- .host_of_authority(parts[[3L]])
  if (is.null(host)) return(FALSE)
  if (.is_loopback_host(host) || host %in% viewer$allowed_hosts) return(TRUE)
  identical(.host_of_authority(.request_header(req, "Host")), host)
}

# The CORS headers of every answer, as cellucid-python sends them: the
# requesting origin when it is local (a loopback page) or the hosted app's,
# exactly (https://www.cellucid.com, https://cellucid.com; no other page on
# a cellucid.com name), the methods and headers a reader uses, and the
# headers a reader acts on exposed.
.cors_headers <- function(req) {
  headers <- list(
    `Access-Control-Allow-Methods` = "GET, HEAD, OPTIONS",
    `Access-Control-Allow-Headers` = "Content-Type, Range",
    `Access-Control-Expose-Headers` = paste0(
      "Accept-Ranges, Content-Encoding, Content-Length, Content-Range, ETag, Retry-After, ", .refusal_header
    ),
    `Cache-Control` = "no-cache"
  )
  origin <- .request_header(req, "Origin")
  if (!is.null(origin)) {
    parts <- regmatches(origin, regexec("^(https?)://([^/:]+)(:[0-9]+)?$", origin))[[1L]]
    allowed <- length(parts) > 0L && (
      parts[[3L]] %in% c("localhost", "127.0.0.1") ||
        origin %in% c(.cellucid_web_url, "https://cellucid.com")
    )
    if (allowed) {
      headers <- c(list(`Access-Control-Allow-Origin` = origin, Vary = "Origin"), headers)
    }
  }
  headers
}

# What a host of the web app sends to make its tabs cross-origin isolated, as
# cellucid-python sends them (_server_base.py ISOLATION_HEADERS; the web
# app's scripts/browser-test-ports.mjs, and the rule of the proxy in front of
# the hosted site): the opener and embedder policies isolate the page, a
# worker's script must declare the embedder policy itself, and the resource
# policy lets a page of another site that is itself isolated frame the app.
# All three or none: the opener policy alone isolates nothing, and a page
# under the embedder policy starts no worker from a script answered without
# it.
.isolation_header_values <- list(
  `Cross-Origin-Opener-Policy` = "same-origin",
  `Cross-Origin-Embedder-Policy` = "require-corp",
  `Cross-Origin-Resource-Policy` = "cross-origin"
)

# The server's own routes (the dataset's documents, the store's bytes, the
# viewer channel, the agents' endpoint) live under this first path segment;
# every other path is the web app's.
.server_route_segment <- "_cellucid"

# Whether `path` (percent-decoded) names one of the server's own routes, as
# .route() reads it: any leading slashes, then _cellucid and what is under it.
.is_server_route <- function(path) {
  route <- sub("^/+", "", path)
  identical(route, .server_route_segment) || startsWith(route, paste0(.server_route_segment, "/"))
}

# The path of the web app's asset a request for `path` (percent-decoded)
# names: the page for the root, else the path without its leading slash.
.web_asset_path <- function(path) {
  if (path %in% c("/", "/index.html")) "index.html" else substring(path, 2L)
}

# The path a request names, percent-decoded, as the routes read it; NULL
# when it is not valid percent-encoded UTF-8 (a %00, a lone %ff), which names
# nothing this server holds.
.request_path <- function(req) {
  tryCatch({
    raw_path <- req$PATH_INFO %||% "/"
    # URLdecode() would cut the path at an encoded NUL.
    if (grepl("%00", raw_path, fixed = TRUE)) .abort("an encoded NUL")
    # URLdecode() returns the bytes as native text; they are UTF-8.
    decoded <- .as_utf8(utils::URLdecode(raw_path))
    if (is.na(decoded)) .abort("not UTF-8")
    decoded
  }, error = function(error) NULL)
}

# The cross-origin isolation headers of the answer to `req`: all three
# (.isolation_header_values) or none.
#
# A server that serves the web app is that app's host, and sends them as a
# host does: on every answer to a path of the app, whatever it answers (the
# page, a script, any other file, a HEAD, an error), so the tab is isolated,
# each worker's script declares the embedder policy, and the page reads its
# own policy from a HEAD of its address. The pages the build's inventory
# lists (pages_without_isolation_headers: the window Google's sign-in runs
# in) are answered without them.
#
# The server's own routes carry none, served beside the app or alone. A page
# reads them with fetch (from this origin, or across origins under CORS) and
# over the viewer channel, which no embedder policy checks; and
# Cross-Origin-Resource-Policy: cross-origin would declare a private
# dataset's bytes loadable into any isolated page's process, which the CORS
# allow-list is there to refuse. A server that serves no web app
# (serve_web_ui = FALSE) is nobody's page.
.isolation_headers <- function(viewer, req) {
  if (is.null(viewer$web)) return(list())
  path <- .request_path(req)
  if (is.null(path)) return(.isolation_header_values)
  if (.is_server_route(path)) return(list())
  if (.web_asset_path(path) %in% viewer$web$inventory$pages_without_isolation_headers) return(list())
  .isolation_header_values
}

# `response` as it is sent: a HEAD's without its body, and with the headers
# every answer of this server carries. The encoding of its body is one of them,
# `identity` but for a file of the web app that is kept compressed
# (.web_file_response()): httpuv gzips every answer that names none to a
# browser that accepts gzip (even a 206, and a 304, which has no body: its
# bytes would be read as the start of the next answer), on the one thread that
# also reads and writes every other connection, so each of them waits while a
# script of the app is compressed; and a gzipped answer is sent chunked,
# without the Content-Length a reader sizes a key from. cellucid-python
# compresses nothing either.
.finish_answer <- function(viewer, response, req) {
  if (identical(req$REQUEST_METHOD, "HEAD")) response <- .headers_alone(response)
  if (is.null(response$headers[["Content-Encoding"]])) response$headers[["Content-Encoding"]] <- "identity"
  response$headers <- c(response$headers, .cors_headers(req), .isolation_headers(viewer, req))
  response
}

.on_headers <- function(viewer, req) {
  # The agents' endpoint takes loopback requests only, whatever the server
  # is bound to, and no browser's: its own checks, stricter than these.
  if (.is_agent_request(req)) return(.agent_request_refusal(req))
  if (!.host_is_authorized(viewer, req)) {
    return(.finish_answer(viewer, .text_response(421L, .foreign_host_answer), req))
  }
  upgrade <- .request_header(req, "Upgrade")
  if (!is.null(upgrade) && identical(tolower(upgrade), "websocket") && !.origin_is_allowed(viewer, req)) {
    return(.finish_answer(viewer, .text_response(403L, "WebSocket origin is not allowed"), req))
  }
  NULL
}

# One Range header against `size` bytes: NULL for none, c(start, end)
# (0-based, inclusive), or FALSE when it is not one satisfiable interval
# (cellucid-python's parse_byte_range).
.parse_byte_range <- function(value, size) {
  if (is.null(value)) return(NULL)
  match <- regmatches(value, regexec("^bytes=([0-9]{0,20})-([0-9]{0,20})$", value))[[1L]]
  if (length(match) == 0L || (!nzchar(match[[2L]]) && !nzchar(match[[3L]])) || size == 0) return(FALSE)
  if (nzchar(match[[2L]])) {
    start <- as.numeric(match[[2L]])
    end <- if (nzchar(match[[3L]])) as.numeric(match[[3L]]) else size - 1
    if (start >= size || end < start) return(FALSE)
    return(c(start, min(end, size - 1)))
  }
  suffix <- as.numeric(match[[3L]])
  if (suffix <= 0) return(FALSE)
  c(max(0, size - suffix), size - 1)
}

# The interval to answer: NULL for the whole resource, FALSE for 416. A
# Range sent with an If-Range naming another version is answered whole.
.range_interval <- function(req, size, etag) {
  range <- .request_header(req, "Range")
  condition <- .request_header(req, "If-Range")
  if (!is.null(range) && !is.null(condition) && !identical(trimws(condition), etag)) return(NULL)
  .parse_byte_range(range, size)
}

.not_modified <- function(req, etag) {
  condition <- .request_header(req, "If-None-Match")
  if (is.null(condition)) return(FALSE)
  tags <- sub("^W/", "", trimws(strsplit(condition, ",", fixed = TRUE)[[1L]]))
  etag %in% tags || "*" %in% tags
}

.range_not_satisfiable <- function(size) {
  list(
    status = 416L,
    headers = list(
      `Content-Type` = "text/plain", `Content-Range` = paste0("bytes */", format(size, scientific = FALSE)),
      `Accept-Ranges` = "bytes"
    ),
    body = "Requested byte range is not satisfiable"
  )
}

# The headers of the store's bytes.
.bytes_headers <- function(size, interval, etag) {
  headers <- list(`Content-Type` = "application/octet-stream", `Accept-Ranges` = "bytes", ETag = etag)
  if (!is.null(interval)) {
    headers$`Content-Range` <- paste0(
      "bytes ", format(interval[[1L]], scientific = FALSE), "-",
      format(interval[[2L]], scientific = FALSE), "/", format(size, scientific = FALSE)
    )
  }
  headers
}

# The answer to a HEAD for bytes: the headers of the GET's with the length of
# the body it would send, and no body made. httpuv states a length only from
# a body it is given, and writes every body it is given (.headers_alone()).
.bytes_head <- function(status, headers, size, interval) {
  length <- if (is.null(interval)) size else interval[[2L]] - interval[[1L]] + 1
  headers$`Content-Length` <- format(length, scientific = FALSE)
  list(status = status, headers = headers, body = raw(0))
}

# The length in bytes of a body as httpuv sends it: raw bytes, text (as
# UTF-8), or a file streamed from disk (.file_body()).
.body_size <- function(body) {
  if (is.list(body)) return(file.size(body$file))
  if (is.raw(body)) return(length(body))
  sum(nchar(enc2utf8(as.character(body)), type = "bytes"))
}

# A HEAD's answer: the headers of the GET's, the length of the body it would
# send, and no body. httpuv writes whatever body an answer holds, for a HEAD
# too, and a client that keeps its connection then reads those bytes as the
# start of its next answer. The length is stated here, since httpuv states
# one only from a body.
.headers_alone <- function(response) {
  headers <- response$headers
  body <- response$body
  if (is.null(headers[["Content-Length"]])) {
    size <- .body_size(body)
    if (size > 0) headers[["Content-Length"]] <- format(size, scientific = FALSE)
  }
  if (is.list(body) && isTRUE(body$owned)) unlink(body$file)
  list(status = response$status, headers = headers, body = raw(0))
}

# Bytes held in memory, or a range of them: exactly the bytes asked for.
# A body of the store (.store_body()): only the interval asked for is made.
.bytes_response <- function(req, source, etag, head_only) {
  if (.not_modified(req, etag)) return(list(status = 304L, headers = list(ETag = etag), body = raw(0)))
  size <- source$size
  interval <- .range_interval(req, size, etag)
  if (isFALSE(interval)) return(.range_not_satisfiable(size))
  status <- if (is.null(interval)) 200L else 206L
  headers <- .bytes_headers(size, interval, etag)
  # A HEAD is what a reader sizes the resource from: nothing is made for it.
  if (head_only) return(.bytes_head(status, headers, size, interval))
  body <- if (is.null(interval)) source$read(0, size) else source$read(interval[[1L]], interval[[2L]] + 1)
  list(status = status, headers = headers, body = body)
}


# One file's version: its size and a strong validator of its bytes, NULL when
# it is no longer a readable file. The validator is the file's size,
# modification time, status-change time and identity (inode; on Windows its
# file index, and NTFS's change time), read from the file opened
# (src/file_version.c), as cellucid-python's _file_version() reads them: a
# file rewritten in place has a new status-change time, even with its
# modification time put back, and one replaced by another (moved over it,
# even with its modification time copied: cp -p, rsync -t) a new identity
# and status-change time. file.info() cannot say this: it has no inode, and
# on Windows its ctime is the creation time, which a rewrite in place keeps.
# The browser files what it keeps of a served file under the validator (the
# dataset list states it beside the size, .datasets_document()), so a
# changed file is a new version.
.file_version <- function(path) {
  .native_file_version(path)
}

# A file on disk, or a range of it. A range is read with its version from
# the one file opened (src/file_version.c), as cellucid-python answers it
# from the descriptor it reads the tag from: a file replaced or rewritten
# meanwhile never sends new bytes under the old tag, and nothing is copied
# through a temporary file. Memory holds the range the browser asked for (its
# requests are sized by its own reading plan). A whole file is streamed by
# httpuv from disk, which opens it by its path again: httpuv sends no part of
# a file, and no file it did not open itself.
.file_response <- function(req, path, head_only) {
  version <- .file_version(path)
  if (is.null(version)) return(.unreadable_response(path))
  size <- version$size
  etag <- version$etag
  if (.not_modified(req, etag)) return(list(status = 304L, headers = list(ETag = etag), body = raw(0)))
  interval <- .range_interval(req, size, etag)
  if (isFALSE(interval)) return(.range_not_satisfiable(size))
  headers <- .bytes_headers(size, interval, etag)
  status <- if (is.null(interval)) 200L else 206L
  if (head_only) return(.bytes_head(status, headers, size, interval))
  if (size == 0) {
    return(list(status = status, headers = headers, body = raw(0)))
  }
  # httpuv streams a file body from disk on its own thread.
  if (is.null(interval) || (interval[[1L]] == 0 && interval[[2L]] == size - 1)) {
    return(list(status = status, headers = headers, body = .file_body(path)))
  }
  length <- interval[[2L]] - interval[[1L]] + 1
  read <- .native_file_range(path, interval[[1L]], length)
  if (is.null(read)) return(.unreadable_response(path))
  if (!identical(read$etag, etag) || length(read$bytes) != length) {
    # Replaced or rewritten since its version was read for the request:
    # answered as the browser answers a changed file, never with mixed bytes.
    return(.text_response(409L, paste0(basename(path), " changed while it was read"), "viewer-file-changed"))
  }
  list(status = status, headers = headers, body = read$bytes)
}

# The answer for a file that could not be read: 404 where there is none, else
# 500. A Zarr reader takes a 404 as "absent", and a chunk that is there but
# cannot be read (no permission, a network drive's fault) is not its fill value.
.unreadable_response <- function(path) {
  if (file.exists(path)) return(.text_response(500L, paste0(basename(path), " could not be read"), "viewer-file-unreadable"))
  .text_response(404L, paste0(basename(path), " is no longer readable"), "viewer-file-unreadable")
}

# --- The served store ------------------------------------------------------------

# A key of the store as the browser names it: a plain relative key, or NULL.
.canonical_store_key <- function(text) {
  if (!nzchar(text) || startsWith(text, "/") || grepl("[\\\\\001-\037]", text)) return(NULL)
  parts <- strsplit(text, "/", fixed = TRUE)[[1L]]
  if (endsWith(text, "/") || any(parts %in% c("", ".", ".."))) return(NULL)
  text
}

.store_response <- function(viewer, req, route, head_only) {
  served <- viewer$served
  not_found <- function() .text_response(404L, paste0("Not found: _cellucid/anndata/", route))
  if (!identical(served$layout, "folder")) {
    if (!identical(route, served$route_name)) return(not_found())
    return(.file_response(req, served$path, head_only))
  }
  prefix <- paste0(served$route_name, "/")
  if (!startsWith(route, prefix)) return(not_found())
  key <- .canonical_store_key(substring(route, nchar(prefix) + 1L))
  if (is.null(key)) return(not_found())
  if (!is.null(viewer$store)) {
    body <- .store_body(viewer$store, key)
    if (is.null(body)) return(.text_response(404L, paste0("No key '", key, "' in the store")))
    return(.bytes_response(req, body, viewer$etag, head_only))
  }
  generated <- served$generated
  if (!is.null(generated) && identical(key, generated$key)) {
    return(.bytes_response(req, .raw_body(generated$bytes), viewer$etag, head_only))
  }
  path <- file.path(served$path, key)
  if (!file.exists(path)) {
    # A key is absent only in a store that is there, in a folder that can be read.
    if (!dir.exists(served$path)) {
      return(.text_response(409L, paste0(
        basename(served$path), " is gone from disk since the server opened it (moved, renamed or removed): ",
        "serve it again from where it is now."
      ), "viewer-file-changed"))
    }
    parent <- dirname(path)
    if (dir.exists(parent) && file.access(parent, 1L) != 0L) {
      return(.text_response(500L, paste0(basename(path), " could not be read"), "viewer-file-unreadable"))
    }
  }
  if (!file.exists(path) || dir.exists(path)) return(.text_response(404L, paste0("No key '", key, "' in the store")))
  resolved <- normalizePath(path, winslash = "/", mustWork = TRUE)
  if (!startsWith(resolved, paste0(served$resolved, "/"))) {
    return(.text_response(404L, paste0("No key '", key, "' in the store")))
  }
  .file_response(req, resolved, head_only)
}

# --- HTTP routes -----------------------------------------------------------------

.on_call <- function(viewer, req) {
  if (.is_agent_request(req)) {
    return(tryCatch(.agent_endpoint_call(viewer, req), error = function(error) {
      .inform("Cellucid viewer: an agent's request failed: ", conditionMessage(error))
      .agent_answer(500L, list(error = .unforeseen_failure))
    }))
  }
  response <- tryCatch(.route(viewer, req), error = function(error) .failed_response(error, req$PATH_INFO %||% "/"))
  .finish_answer(viewer, response, req)
}

# An Accept-Encoding that takes gzip: names it, and not at quality 0.
.takes_gzip <- "(?:^|[\\s,])gzip(?!\\s*;\\s*q=0(?:\\.0*)?\\s*(?:,|$))"

# The web app's file at `path`; NULL when the build has none there. It is sent
# compressed as its source sent it, to a browser that takes gzip, so a page
# opened through an SSH tunnel costs a third of the bytes and this process
# compresses nothing. Its tag is the digest of its content: a page loaded again
# is sent nothing it holds.
.web_file_response <- function(web, req, path) {
  found <- tryCatch(.web_file(web, path), cellucid_web_cache_error = function(error) error)
  if (is.null(found)) return(NULL)
  if (inherits(found, "error")) return(.text_response(503L, conditionMessage(found)))
  gzipped <- found$file$gzipped && grepl(.takes_gzip, .request_header(req, "Accept-Encoding") %||% "", perl = TRUE, ignore.case = TRUE)
  etag <- paste0("\"", found$asset$sha256, if (gzipped) "-gzip", "\"")
  if (.not_modified(req, etag)) return(list(status = 304L, headers = list(ETag = etag, Vary = "Accept-Encoding"), body = raw(0)))
  list(
    status = 200L,
    headers = c(
      list(`Content-Type` = found$asset$content_type, ETag = etag, Vary = "Accept-Encoding"),
      if (gzipped) list(`Content-Encoding` = "gzip")
    ),
    body = if (gzipped) found$file$data else .web_plain(found$file, found$asset$bytes)
  )
}

.route <- function(viewer, req) {
  method <- req$REQUEST_METHOD
  if (identical(method, "OPTIONS")) return(list(status = 204L, headers = list(), body = raw(0)))
  if (!method %in% c("GET", "HEAD")) {
    return(.text_response(405L, paste0(method, " is not supported; the viewer channel is the WebSocket at /", .viewer_channel_path)))
  }
  head_only <- identical(method, "HEAD")
  path <- .request_path(req)
  if (is.null(path)) return(.text_response(400L, "The request path is not valid percent-encoded UTF-8"))
  if (!is.null(viewer$web)) {
    answer <- .web_file_response(viewer$web, req, .web_asset_path(path))
    if (!is.null(answer)) return(answer)
    if (path == "/assets" || startsWith(path, "/assets/")) return(.text_response(404L, "The web app has no such file"))
  }
  route <- sub("^/+", "", path)
  if (route %in% c("", "index.html")) return(.text_response(503L, "Cellucid viewer UI unavailable"))
  # The channel asked for as a plain request: httpuv takes an upgrade itself
  # and never calls this for one.
  if (identical(route, .viewer_channel_path)) {
    return(.text_response(426L, "The viewer channel is a WebSocket: open it with new WebSocket(...)"))
  }
  switch(route,
    `_cellucid/health` = return(.json_response(viewer$health)),
    `_cellucid/info` = return(.json_response(viewer$info)),
    `_cellucid/datasets` = {
      listed <- .datasets_document(viewer)
      if (is.null(listed)) {
        return(.text_response(404L, paste0(basename(viewer$served$path), " is no longer readable"), "viewer-file-unreadable"))
      }
      return(.json_response(listed))
    },
    `_cellucid/protocol` = return(.json_response(.viewer_protocol_document()))
  )
  if (startsWith(route, "_cellucid/anndata/")) {
    return(.store_response(viewer, req, substring(route, nchar("_cellucid/anndata/") + 1L), head_only))
  }
  .text_response(404L, paste0("Not found: ", route))
}

# --- The WebSocket channel ---------------------------------------------------------

.same_secret <- function(given, expected) {
  a <- charToRaw(given)
  b <- charToRaw(expected)
  if (length(a) != length(b)) return(FALSE)
  sum(as.integer(xor(a, b))) == 0L
}

# How long a socket may stay open without saying hello, and how often an
# open channel is pinged (cellucid-python's KEEPALIVE_SECONDS): a proxy
# between the page and this server (RStudio Server, Workbench, a notebook
# proxy) closes a connection that carries nothing for a while.
.viewer_hello_seconds <- 60
.viewer_keepalive_seconds <- 20

# How long cellucid_stop() lets an open page answer the channel's close before
# the server stops. httpuv writes a frame after another on its next turn of
# its event loop (a frame's empty last buffer leaves its write unfinished
# until then), and stopping the server drops what is not written yet: stopped
# at once, the close sent after the freeze would never reach the page. A page
# answers the close at once and the wait ends then; this bounds it for a page
# that never answers.
.viewer_close_seconds <- 1

# The requestId prefix of the keep-alive pings: their pongs keep the
# connection busy and are not events of the caller's.
.keepalive_prefix <- "keepalive-"

# A WebSocket the server opened. httpuv upgrades a connection whose
# handshake onHeaders answered all the same (it writes the 421 or 403, then
# its own 101, and opens the socket), so a refused socket is closed here
# before it can say anything: a page on another origin, or a rebound Host,
# never holds a channel. (A notebook widget's socket is no HTTP connection:
# .widget_socket() goes to .on_ws_open() directly.)
.on_server_ws_open <- function(viewer, ws) {
  refusal <- .on_headers(viewer, ws$request)
  if (!is.null(refusal)) {
    ws$close(.viewer_close_codes[["protocolViolation"]], refusal$body)
    return(invisible(NULL))
  }
  .on_ws_open(viewer, ws)
}

.on_ws_open <- function(viewer, ws) {
  path <- ws$request$PATH_INFO %||% ""
  if (!identical(sub("^/+", "", path), .viewer_channel_path)) {
    ws$close(.viewer_close_codes[["protocolViolation"]], "Not the viewer channel")
    return(invisible(NULL))
  }
  state <- new.env(parent = emptyenv())
  state$welcomed <- FALSE
  state$closed <- FALSE
  close_socket <- function(code, reason) {
    state$closed <- TRUE
    try(ws$close(code, enc2utf8(substr(reason, 1L, 120L))), silent = TRUE)
    invisible(NULL)
  }
  violation <- function(reason) close_socket(.viewer_close_codes[["protocolViolation"]], reason)
  # A socket that never says hello is closed, so it holds nothing open.
  later::later(function() {
    if (!state$welcomed && !state$closed) {
      close_socket(.viewer_close_codes[["protocolViolation"]], "No hello frame was received")
    }
  }, .viewer_hello_seconds)
  ws$onMessage(function(binary, message) {
    # Nothing a socket sends after it was closed for breaking the rules is
    # read: the frames httpuv already held are dropped here.
    if (state$closed) return(invisible(NULL))
    if (!state$welcomed) {
      hello <- tryCatch(
        if (binary) .refuse_frame("The first frame must be the text frame hello.", code = "protocol-hello") else .parse_viewer_hello(message),
        cellucid_protocol_error = function(error) error
      )
      if (inherits(hello, "error")) return(violation(conditionMessage(hello)))
      if (!.is_exact_text(hello$viewerId) || !.is_exact_text(hello$viewerToken) ||
          !identical(hello$viewerId, viewer$viewer_id) || !.same_secret(hello$viewerToken, viewer$viewer_token)) {
        close_socket(.viewer_close_codes[["unauthorized"]], "Invalid viewer credentials")
        return(invisible(NULL))
      }
      refusal <- .other_release(hello$schema)
      if (!is.null(refusal)) {
        violation(refusal)
        # No page holds the channel: every wait ends with it (.wait_for()).
        if (is.null(viewer$socket)) {
          viewer$other_release <- refusal
          .say_unhandled(viewer, refusal)
        }
        return(invisible(NULL))
      }
      viewer$other_release <- NULL
      previous <- viewer$socket
      viewer$socket <- ws
      state$welcomed <- TRUE
      if (!is.null(previous)) {
        try(previous$close(.viewer_close_codes[["replaced"]], "Replaced by a newer connection"), silent = TRUE)
        # The page that held it is gone (reloaded, opened again elsewhere):
        # the agent calls it was running get no answer now.
        .agent_port_page_gone(viewer)
      }
      ws$send(.json_text(list(type = "welcome")))
      queued <- viewer$queue
      viewer$queue <- list()
      for (entry in queued) {
        ws$send(entry$frame)
        if (!is.null(entry$record)) entry$record$sent <- TRUE
      }
      .keep_alive(viewer, ws, state)
      return(invisible(NULL))
    }
    event <- tryCatch(
      .check_event_cells(viewer, if (binary) .parse_viewer_binary_event(message) else .parse_viewer_event(message)),
      cellucid_protocol_error = function(error) error
    )
    if (inherits(event, "error")) return(violation(conditionMessage(event)))
    .deliver_event(viewer, event)
  })
  ws$onClose(function() {
    state$closed <- TRUE
    if (identical(viewer$socket, ws)) {
      viewer$socket <- NULL
      # The page holding the channel went: its agent calls end now.
      .agent_port_page_gone(viewer)
    }
  })
  invisible(NULL)
}

# A ping command every .viewer_keepalive_seconds while this socket is the
# viewer's channel; the viewer answers each with a pong, which is not
# delivered (.deliver_event()).
.keep_alive <- function(viewer, ws, state) {
  tick <- function() {
    if (state$closed || !isTRUE(viewer$running) || !identical(viewer$socket, ws)) return(invisible(NULL))
    sent <- tryCatch({
      ws$send(.viewer_command_frame(list(type = "ping", requestId = paste0(.keepalive_prefix, .random_hex(4L)))))
      TRUE
    }, error = function(error) FALSE)
    if (sent) later::later(tick, .viewer_keepalive_seconds)
    invisible(NULL)
  }
  later::later(tick, .viewer_keepalive_seconds)
}

# Every cell index an event names is one of the dataset's cells (when the
# server knows how many it has): a page in a browser is not a trusted caller.
.check_event_cells <- function(viewer, event) {
  n <- viewer$n_cells
  if (is.null(n)) return(event)
  if (identical(event$type, "result") && event$payload$nObs != n) {
    # A rule only the packages hold: the viewer's dataset is theirs to know.
    .refuse_frame("A result names a dataset of ", event$payload$nObs, " ", .plural(event$payload$nObs, "cell"), ", and this one has ", n, ".",
                  code = "protocol-result-dataset-size")
  }
  cells <- switch(event$type,
    selection = event$payload$cells,
    hover = event$payload$cell,
    click = event$payload$cell,
    NULL
  )
  if (length(cells) > 0L && max(cells) >= n) {
    .refuse_frame(event$type, " names cell ", format(max(cells), scientific = FALSE),
                  ", and the dataset has ", n, " ", .plural(n, "cell"), ".", code = "protocol-cells-range")
  }
  event
}

# Send one checked command (not an action: .act()), or keep it until the
# viewer's channel is open.
.viewer_send <- function(viewer, command) {
  .viewer_send_frame(viewer, .viewer_command_frame(command))
}

# Send one frame, or keep it (in order) until the viewer's channel is open;
# `record`, an action's request record, learns when it went.
.viewer_send_frame <- function(viewer, frame, record = NULL) {
  if (!isTRUE(viewer$running)) {
    .viewer_refused("viewer-stopped", "This viewer is stopped; open a new one with cellucid_view().")
  }
  if (is.null(viewer$socket)) {
    viewer$queue[[length(viewer$queue) + 1L]] <- list(frame = frame, record = record)
  } else {
    viewer$socket$send(frame)
    if (!is.null(record)) record$sent <- TRUE
  }
  invisible(viewer)
}

# An event from the viewer: kept as the latest of its type, and handed to
# every hook registered for it (cellucid_on()).
.deliver_event <- function(viewer, event) {
  type <- event$type
  payload <- event$payload
  # Cells are R's 1-based positions in every event, as the actions take them
  # (cellucid_highlight_cells()); the viewer's wire is 0-based.
  waited <- FALSE
  caller <- NULL
  # The requests a refused command fails (their ids).
  requests <- character()
  position <- function(index) {
    index <- index + 1
    if (all(index <= .Machine$integer.max)) as.integer(index) else index
  }
  if (identical(type, "pong") && startsWith(payload$requestId, .keepalive_prefix)) {
    return(invisible(NULL))
  }
  # An agent app's answers (cellucid_mcp(), cellucid mcp) are its own: they
  # reach the viewer's agent port (R/agent-link.R), never the hooks, the
  # viewer's last events or a printed notice -- a refused agent command too.
  if (type %in% .viewer_agent_events) {
    return(.agent_port_deliver(viewer, type, payload))
  }
  if (identical(type, "command_error") && startsWith(payload$command, "agent_")) {
    return(.agent_port_command_failed(viewer, payload))
  }
  # A file is its action's: never a hook's, nor the viewer's last event.
  if (identical(type, "action_file")) {
    return(.take_action_file(viewer, payload$requestId, payload$name, event$body))
  }
  if (identical(type, "selection")) {
    indices <- position(payload$cells)
    payload <- list(
      cells = indices,
      cell_names = if (!is.null(viewer$cell_names)) viewer$cell_names[indices],
      source = payload$source
    )
    viewer$selection <- payload
  } else if (type %in% c("hover", "click") && !is.null(payload$cell)) {
    payload$cell <- position(payload$cell)
    if (!is.null(viewer$cell_names)) payload$cell_name <- viewer$cell_names[[payload$cell]]
  } else if (identical(type, "session_bundle")) {
    request <- viewer$session_requests[[payload$requestId]]
    if (is.null(request)) {
      # Nobody asked for it any more (the request was withdrawn): dropped,
      # and the channel stays open.
      return(invisible(NULL))
    }
    if (!.is_session_bundle(event$body)) {
      # The one waiting is told now, in the form its wait accepts, with the
      # code a session file of no or another signature is refused by.
      refusal <- .session_signature_refusal(event$body[seq_len(min(length(event$body), length(.session_magic)))])
      return(.deliver_event(viewer, list(type = "command_error", payload = list(
        command = "requestSessionBundle", requestId = payload$requestId,
        reason = paste0("The viewer sent an invalid session file: ", refusal$message),
        code = refusal$code, kind = NULL
      ))))
    }
    path <- tempfile("cellucid-session-", fileext = ".cellucid-session")
    unsaved <- tryCatch({
      .write_file(event$body, path)
      NULL
    }, error = conditionMessage)
    if (!is.null(unsaved)) {
      # The one waiting is told now, instead of being given a session cut short.
      unlink(path)
      return(.deliver_event(viewer, list(type = "command_error", payload = list(
        command = "requestSessionBundle", requestId = payload$requestId,
        reason = paste0("The session bundle could not be saved: ", unsaved), code = NULL, kind = NULL
      ))))
    }
    payload <- list(requestId = payload$requestId, status = "ok", bytes = length(event$body), path = path)
    # The request holds its answer until it is collected
    # (cellucid_session_result()).
    request$answer <- payload
  } else if (identical(type, "action_result")) {
    record <- viewer$action_requests[[payload$requestId]]
    # Its file could not be saved: that was its answer.
    if (!is.null(record$failure)) return(invisible(NULL))
    outcome <- tryCatch(.outcome_with_file(record, payload$outcome), error = identity)
    if (inherits(outcome, "error")) return(.file_not_saved(viewer, payload$requestId, outcome))
    payload["outcome"] <- list(outcome)
    .settle_action(viewer, payload$requestId, outcome = payload$outcome, step = payload$step,
                   unrecorded = payload$unrecorded, said = payload$said)
  } else if (identical(type, "session_loaded")) {
    load <- viewer$session_loads[[payload$requestId]]
    if (!is.null(load)) load$answer <- payload
  } else if (type %in% c("result", "result_removed", "results") && !identical(payload$epoch, viewer$results_epoch)) {
    # Another epoch -- a reloaded page, the viewer shown again elsewhere,
    # another dataset opened in it -- starts afresh; its snapshot follows.
    viewer$results_epoch <- payload$epoch
    viewer$results <- list()
    viewer$results_inventory <- NULL
    viewer$results_dataset <- NULL
  }
  if (identical(type, "result")) {
    # The newest revision of each result: everything the viewer holds in its
    # epoch, as of the last event it sent (cellucid_results() reads it,
    # never asks).
    record <- .result_record(payload, viewer$cell_names)
    key <- .result_key(record)
    held <- viewer$results[[key]]
    if (is.null(held) || held$revision <= record$revision) viewer$results[[key]] <- record
    if (!is.null(viewer$results_inventory)) viewer$results_inventory <- union(viewer$results_inventory, key)
    payload <- record
  } else if (identical(type, "result_removed")) {
    key <- paste(payload$kind, payload$id, sep = ":")
    held <- viewer$results[[key]]
    if (!is.null(held) && held$revision < payload$revision) {
      viewer$results[[key]] <- NULL
      if (!is.null(viewer$results_inventory)) viewer$results_inventory <- setdiff(viewer$results_inventory, key)
    }
  } else if (identical(type, "results")) {
    # A snapshot's end: the complete set, which replaces what was kept, and
    # the dataset it describes (NULL: another one is open in the viewer).
    listed <- vapply(payload$items, function(item) paste(item$kind, item$id, sep = ":"), "")
    viewer$results <- viewer$results[intersect(names(viewer$results), listed)]
    viewer$results_inventory <- listed
    viewer$results_dataset <- payload$dataset
  } else if (identical(type, "command_error")) {
    # The request the viewer refused learns why: an action's, or a session's
    # (every open one, for a refusal that names none).
    payload$reason <- .r_action_names(payload$reason)
    if (identical(payload$command, "action") && !is.null(payload$requestId)) {
      requests <- payload$requestId
      caller <- viewer$action_requests[[payload$requestId]]$caller
      waited <- .settle_action(viewer, payload$requestId, reason = payload$reason, code = payload$code, kind = payload$kind)
    } else if (identical(payload$command, "load_session") && !is.null(payload$requestId)) {
      requests <- payload$requestId
      load <- viewer$session_loads[[payload$requestId]]
      if (!is.null(load)) {
        caller <- load$caller
        load$failed <- payload
        waited <- isTRUE(load$waiting)
      }
    } else if (identical(payload$command, "requestSessionBundle")) {
      ids <- if (is.null(payload$requestId)) names(viewer$session_requests) else payload$requestId
      for (id in intersect(ids, names(viewer$session_requests))) {
        request <- viewer$session_requests[[id]]
        if (is.null(request$answer)) {
          requests <- c(requests, id)
          request$failed <- payload
          waited <- waited || isTRUE(request$waiting)
        }
      }
    }
  } else if (identical(type, "data_mapping")) {
    viewer$data_mapping <- payload
  } else if (identical(type, "ready")) {
    viewer$ready <- payload
  }
  viewer$last[[type]] <- payload
  # A call waiting for this kind of event takes it when its predicate does.
  for (waiter in viewer$event_waiters) {
    if (!identical(waiter$event, type) || !is.null(waiter$payload) || !is.null(waiter$error)) next
    accepted <- tryCatch(
      is.null(waiter$predicate) || isTRUE(waiter$predicate(payload)),
      error = function(error) {
        waiter$error <- conditionMessage(error)
        FALSE
      }
    )
    if (accepted) waiter$payload <- payload
  }
  # "message" handlers first, each given the event with its type (`event`),
  # as cellucid-python's on_message hooks are; then the event's own.
  calls <- c(
    lapply(viewer$hooks[["message"]], function(hook) list(hook = hook, event = c(list(event = type), payload), kind = "message")),
    lapply(viewer$hooks[[type]], function(hook) list(hook = hook, event = payload, kind = type))
  )
  in_handler <- viewer$in_handler
  viewer$in_handler <- TRUE
  on.exit(viewer$in_handler <- in_handler, add = TRUE)
  if (length(calls) > 0L) .show_printed(viewer, function() {
    for (call in calls) {
      tryCatch(call$hook(call$event), error = function(error) {
        .warn("A cellucid_on(\"", call$kind, "\") hook failed: ", conditionMessage(error))
      })
    }
  })
  # A command the viewer refused is said, unless a hook handles it or the
  # call that asked waits for it (and stops with the reason): nothing else
  # waits for a command.
  if (identical(type, "command_error") && length(viewer$hooks[["command_error"]]) == 0L && !waited) {
    caller <- caller %||% .command_r_callers[[payload$command]] %||% payload$command
    .say_unhandled(viewer, .command_failure_text(caller, payload$reason, payload$code), requests)
  }
  invisible(NULL)
}

# What a command_error says of the R call `caller`: the viewer refused it, or
# carried it out and could not send its answer ("viewer-answer-not-sent").
.command_failure_text <- function(caller, reason, code) {
  if (identical(code, "viewer-answer-not-sent")) {
    return(.condition_text("The viewer carried out ", caller, ", but its answer could not be sent: ", reason))
  }
  .condition_text("The viewer did not take ", caller, ": ", reason)
}

# The R call behind each command other than an action (an action's request
# names its own), for what a refused one says.
.command_r_callers <- list(
  requestSessionBundle = "cellucid_request_session()", take_files = "an action's save_to", freeze = "cellucid_stop()", action = "an action",
  ping = "a ping", debug_snapshot = "cellucid_debug_connection()", load_session = "cellucid_load_session()",
  # Their refusals reach the agent that sent them (.agent_port_command_failed()).
  agent_list = "cellucid_mcp()", agent_call = "cellucid_mcp()", agent_cancel = "cellucid_mcp()",
  agent_answer = "cellucid_mcp()"
)

# A .cellucid-session file starts with its format's signature (.session_magic,
# R/session-file.R: the web app's bundle/format.js); the whole file is read and
# checked when it is collected (cellucid_session_result()).
.is_session_bundle <- function(body) {
  length(body) >= length(.session_magic) &&
    identical(body[seq_along(.session_magic)], .session_magic)
}
