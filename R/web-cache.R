# The web app a viewer of this package serves: one published build of
# app.cellucid.com, kept on this computer, with the rules of cellucid-python's
# web cache (web_cache.py), so both packages keep the same folder and each
# reads what the other wrote.
#
# The web app's address publishes, beside the app, the list of the build's
# files (cellucid-web-assets.json: each path with its SHA-256, length and media
# type). A start asks for that list, and fetches of the build what the app
# needs with no network: the page and the files the build itself names for it
# (assets/offline-files.json), compressed, over connections that are kept.
# Every other file (a source map, the sources, a page of its own) is fetched
# when a page asks for it, and kept then. The folder holds:
#
# - files/<sha256>, or files/<sha256>.gz where the source sent it compressed: a
#   file's bytes as they came, under the digest of its content. A name says
#   what the bytes must be, so a file is written once, whole, whoever writes
#   it, and every build shares the files that did not change.
# - build.json: the source, and the list of the build served and of the one
#   before it, each by its digest. It is replaced last, in one move: a
#   download cut short leaves the build that was there.
#
# A viewer serves the build it started with to its end, whatever a later start
# brings: it reads the files the app needs once, checks each against its
# digest, and holds them (7 MB). The app is far over what a CRAN package may
# ship, so it is never bundled. The folder's default place is
# tools::R_user_dir("cellucid", "cache").

.cellucid_web_url <- "https://app.cellucid.com"

# What a start says of the web app, word for word as cellucid-python says it
# (web_cache.py WEB_APP_*; its tests/test_r_python_parity_contract.py compares
# the two): the kept build served because the source gave no whole one, a build
# served that the folder does not take, a line that stands still, why there is
# no app to serve (`cache`: what the folder holds; `then`: what to do about it),
# a source that has not published this package's app yet, and a file that is not
# here when a page asks for it.
.web_app_kept_notice <- "Could not get the web app from {source} ({reason}); serving the one kept here (build {build_id})."
.web_app_unkept_notice <- paste0(
  "The web app could not be kept in {cache_dir} ({reason}). It works in this viewer; ",
  "each start downloads it again until that folder can be written to."
)
.web_app_waiting <- "Waiting for {source}: it has sent nothing for {seconds} seconds."
.web_app_silent <- "it sent nothing for {seconds} seconds"
.web_app_unavailable <- "The Cellucid web app could not be downloaded from {source} ({reason}), and {cache}. {then}"
.web_app_not_published <- paste0(
  "The web app of Cellucid {version} is not published at {source} yet ({reason}). Try again in a few minutes."
)
.web_app_not_kept <- "{cache_dir} holds no copy of it"
.web_app_part_kept <- "{cache_dir} holds {files} of its {all} files so far"
.web_app_some_kept <- "{cache_dir} holds only a part of it"
.web_app_copy_unreadable <- "the copy in {cache_dir} cannot be served ({problem})"
.web_app_go_on <- "Start the viewer again: the download goes on from there."
.web_app_try_again <- "Try again in a few minutes, or set web_cache_dir to a folder that holds a whole copy."
.web_app_connect <- "Connect to the internet once, or set web_cache_dir to a folder that holds a whole copy."
.web_app_file_missing <- paste0(
  "This file of the web app (build {build_id}) is not on this computer, and {source} did not send it ",
  "({reason}): {path}. Start the viewer again to get the newest build."
)

# What a source refuses with that publishes another build than this package's
# whole one: a release puts the packages out some minutes before the site, and
# a site that is being replaced may send its new list beside its old files.
.web_not_published_yet <- c("web-inventory-older", "web-asset-missing", "web-asset-digest")

# A message template with each {name} replaced by its value, as Python's str.format.
.fill_message <- function(template, ...) {
  values <- list(...)
  for (name in names(values)) {
    template <- gsub(paste0("{", name, "}"), as.character(values[[name]]), template, fixed = TRUE)
  }
  template
}

# The list of a build's files, as its address publishes it, and the build's own
# list of the files the app may need with no network.
.web_inventory_path <- "cellucid-web-assets.json"
.web_offline_files_path <- "assets/offline-files.json"

# Files asked for side by side, over connections that carry one file at a time:
# twelve keep a line with some delay busy, and are few for a host. An address
# that speaks HTTP/2 sends them all over one.
.web_at_once <- 12L

# The age, in seconds, at which a file no build names belongs to no start that
# runs: before, another start may have fetched it, and not yet said which build
# it is of.
.web_abandoned_seconds <- 24 * 3600

# What a source sent, or the folder holds, that is not the build the web app
# publishes, or neither there to serve, refused by the code cellucid-python's
# WebCacheError has for the rule.
.web_refused <- function(code, ...) {
  stop(.coded_error("cellucid_web_cache_error", code, ...))
}

.default_web_cache_dir <- function() {
  file.path(tools::R_user_dir("cellucid", "cache"), "web")
}

# The folder a person set aside for the web app, as `argument` names it.
# Clearing it removes it with every file it holds, so a folder nobody set
# aside for it (the root, the home folder and the one that holds every home,
# the working directory) is refused before anything is looked at or written,
# and no app is ever kept where clearing it would take a person's own files. A
# link to a folder is refused too: what it leads to is not the web app's.
.require_web_cache_dir <- function(value, argument) {
  given <- if (is.null(value)) .default_web_cache_dir() else .validate_required_string(value, argument)
  given <- sub("(.)/+$", "\\1", path.expand(given))
  as_kept <- function(path) normalizePath(path, winslash = "/", mustWork = FALSE)
  resolved <- .resolved_path(given)
  home <- path.expand("~")
  protected <- as_kept(c(home, dirname(home), getwd(), dirname(getwd()), "/"))
  if (resolved %in% protected || identical(dirname(resolved), resolved)) {
    .argument_refused(
      "argument-cache-dir",
      argument, " must name a dedicated web cache folder, not ", resolved, ": clearing ",
      "removes the whole folder."
    )
  }
  link <- Sys.readlink(given)
  if (!is.na(link) && nzchar(link)) .web_refused("web-cache-link", "The web app's folder must not be a symbolic link: ", given)
  if (file.exists(given) && !dir.exists(given)) .abort("The web app's folder is a file: ", given)
  place <- file.path(resolved, "build.json")
  record <- tryCatch(suppressWarnings(.read_json_file(place)), error = function(error) NULL)
  if (!is.null(record) && !all(c("source_url", "inventory") %in% names(record))) {
    .argument_refused(
      "argument-cache-dir",
      argument, " must name a folder of the web app's own: ", place, " is another program's file."
    )
  }
  resolved
}

# The address the web app is published at, without a slash at its end.
.require_source_url <- function(value) {
  if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(value) ||
      grepl("[[:space:]]", value)) {
    .argument_refused("argument-web-source-url", "web_source_url must be one URL without spaces.")
  }
  value <- sub("/+$", "", value)
  parts <- regmatches(value, regexec("^(https?)://([^/?#@]+)(/[^?#]*)?$", value))[[1L]]
  if (length(parts) == 0L) {
    .argument_refused(
      "argument-web-source-url",
      "web_source_url must be an absolute http:// or https:// address with no ",
      "credentials, query or fragment."
    )
  }
  host <- sub(":[0-9]+$", "", parts[[3L]])
  host <- gsub("^\\[|\\]$", "", host)
  # Over plain http an on-path attacker could rewrite the assets and the
  # inventory's digests together; only a loopback host, where there is no
  # path to stand on, may use it (a locally built web app).
  if (identical(parts[[2L]], "http") && !.is_loopback_host(host)) {
    .argument_refused(
      "argument-web-source-url-plain-http",
      "web_source_url must use https; plain http is accepted only for a loopback ",
      "host (localhost, 127.0.0.0/8, ::1), not '", host, "'."
    )
  }
  value
}

.is_loopback_host <- function(host) {
  host <- .lower(host)
  host %in% c("localhost", "::1", "0:0:0:0:0:0:0:1") ||
    grepl("^127\\.[0-9]{1,3}\\.[0-9]{1,3}\\.[0-9]{1,3}$", host) ||
    grepl("^::ffff:127\\.", host)
}

# --- The list of a build's files -------------------------------------------------

.web_asset_path_pattern <- "^[A-Za-z0-9._-]+(/[A-Za-z0-9._-]+)*$"
.media_type_pattern <- paste0(
  "^[a-z0-9][a-z0-9!#$&^_.+-]*/[a-z0-9][a-z0-9!#$&^_.+-]*",
  "(; [a-z0-9][a-z0-9!#$&^_.+-]*=[a-z0-9][a-z0-9!#$&^_.+-]*)*$"
)

# `field` of each of the parsed JSON objects `records`, NA where it is not one
# text (one whole number, for `whole`).
.web_field <- function(records, field, whole = FALSE) {
  vapply(records, function(record) {
    value <- if (is.list(record)) record[[field]]
    fits <- length(value) == 1L && if (whole) is.numeric(value) && value == floor(value) else is.character(value)
    if (fits) value else if (whole) NA_real_ else NA_character_
  }, if (whole) numeric(1L) else character(1L), USE.NAMES = FALSE)
}

# The list of a build's files: its build_id, the number of the viewer protocol
# its page speaks (NULL where the list says none, as those before it did), its
# files as a data frame (path, sha256, bytes, content_type), and the pages a
# host serves without the cross-origin isolation headers
# (.isolation_headers()). `version` alone says
# whether this package can read it. A field it does not know is left alone:
# the web app is published more often than a package is updated, so a list may
# say more than was known when this one was made.
.parse_web_inventory <- function(bytes) {
  raw <- tryCatch(jsonlite::parse_json(.utf8_text(bytes), simplifyVector = FALSE), error = function(error) {
    .web_refused("web-inventory-json", "The list of the web app's files is no JSON")
  })
  version <- if (is.list(raw)) raw[["version"]]
  if (!is.integer(version) || length(version) != 1L) {
    .web_refused("web-inventory-record", "The list of the web app's files is no object with a version")
  }
  if (version != 1L) {
    .web_refused(
      "web-inventory-version",
      "The list of the web app's files is of version ", version, ", and this Cellucid reads version 1: update the package"
    )
  }
  build_id <- raw[["build_id"]]
  listed <- raw[["assets"]]
  pages <- raw[["pages_without_isolation_headers"]]
  is_array <- function(value) is.list(value) && is.null(names(value))
  if (!is.character(build_id) || length(build_id) != 1L || !nzchar(build_id) || !is_array(listed) || !is_array(pages)) {
    .web_refused("web-inventory-record", "The list of the web app's files must say build_id, assets and pages_without_isolation_headers")
  }
  assets <- data.frame(
    path = .web_field(listed, "path"), sha256 = .web_field(listed, "sha256"),
    bytes = .web_field(listed, "bytes", whole = TRUE), content_type = .web_field(listed, "content_type"),
    stringsAsFactors = FALSE
  )
  no_path <- is.na(assets$path) | !grepl(.web_asset_path_pattern, assets$path) | grepl("(^|/)\\.\\.?(/|$)", assets$path)
  if (any(no_path)) {
    .web_refused("web-inventory-path", "The list of the web app's files names a path that is none: ", assets$path[no_path][[1L]])
  }
  if (anyDuplicated(assets$path)) .web_refused("web-inventory-path", "The list of the web app's files names a path twice")
  unsaid <- !grepl("^[0-9a-f]{64}$", assets$sha256) | is.na(assets$bytes) | assets$bytes < 0 |
    !grepl(.media_type_pattern, assets$content_type)
  if (any(unsaid)) {
    .web_refused(
      "web-inventory-record", "The list of the web app's files says no digest, length and media type for ", assets$path[unsaid][[1L]]
    )
  }
  # Every other file is served under the headers, and a worker's script must
  # be: a script named here would stop every worker of a page.
  pages <- vapply(pages, function(page) if (is.character(page) && length(page) == 1L) page else NA_character_, character(1L))
  no_page <- !startsWith(assets$content_type[match(pages, assets$path)], "text/html")
  if (anyNA(no_page) || any(no_page)) {
    .web_refused(
      "web-inventory-pages",
      "The list of the web app's files names a page without the isolation headers that is no page of it: ",
      pages[is.na(no_page) | no_page][[1L]]
    )
  }
  protocol <- raw[["viewer_protocol"]]
  list(
    build_id = build_id, viewer_protocol = if (is.integer(protocol) && length(protocol) == 1L) protocol,
    assets = assets, pages_without_isolation_headers = pages
  )
}

# The list of a build this package can serve: one whose page is not older than
# the package, and that says what the app needs. A page that is newer says so
# itself, and how to update the package.
.served_web_inventory <- function(bytes) {
  inventory <- .parse_web_inventory(bytes)
  if (is.null(inventory$viewer_protocol) || inventory$viewer_protocol < .viewer_protocol_schema) {
    .web_refused("web-inventory-older", "build ", inventory$build_id, " is older than this package")
  }
  for (path in c("index.html", .web_offline_files_path)) {
    if (!path %in% inventory$assets$path) {
      .web_refused("web-inventory-needs", "The list of the web app's files does not hold ", path, ", which the app needs")
    }
  }
  inventory
}

# The row of `inventory`'s files at `path`; NULL when it has none there.
.web_asset <- function(inventory, path) {
  row <- match(path, inventory$assets$path)
  if (is.na(row)) NULL else as.list(inventory$assets[row, ])
}

# The paths the app needs with no network: the page, the build's list of them
# (`offline_files`, that list's content) and what the list names, each at an
# address that may name its bytes (?v=).
.web_needed <- function(inventory, offline_files) {
  addresses <- tryCatch(jsonlite::parse_json(.utf8_text(offline_files), simplifyVector = FALSE), error = function(error) NA)
  paths <- if (is.list(addresses)) {
    vapply(addresses, function(address) if (is.character(address)) sub("[?].*$", "", address) else NA_character_, character(1L), USE.NAMES = FALSE)
  } else {
    NA_character_
  }
  unknown <- !paths %in% inventory$assets$path
  if (any(unknown)) {
    .web_refused("web-inventory-needs", .web_offline_files_path, " of the web app is no list of files of its build: ", paths[unknown][[1L]])
  }
  unique(c("index.html", .web_offline_files_path, paths))
}

# --- One file --------------------------------------------------------------------

.read_bytes <- function(path) readBin(path, "raw", n = file.size(path))

# A file's bytes as the source sent them (`gzipped`: compressed), and its content.
.web_bytes <- function(data, gzipped) list(data = data, gzipped = gzipped)
.web_plain <- function(file, size = -1) if (file$gzipped) .native_inflate(file$data, TRUE, size) else file$data

# Whether the bytes are the ones the build's list declares for `asset`.
.web_is_as_declared <- function(file, asset) {
  content <- tryCatch(.web_plain(file, asset$bytes), cellucid_codec_error = function(error) NULL)
  !is.null(content) && identical(.native_sha256(content), asset$sha256)
}

.web_place <- function(dir, sha256, gzipped = FALSE) file.path(dir, "files", if (gzipped) paste0(sha256, ".gz") else sha256)

# `asset` as the folder keeps it; NULL when it does not, has other bytes under
# its name, or keeps it from this account.
.web_stored <- function(dir, asset) {
  for (gzipped in c(TRUE, FALSE)) {
    place <- .web_place(dir, asset$sha256, gzipped)
    if (!file.exists(place)) next
    data <- tryCatch(suppressWarnings(.read_bytes(place)), error = function(error) NULL)
    if (is.null(data)) next
    file <- .web_bytes(data, gzipped)
    if (.web_is_as_declared(file, asset)) return(file)
  }
  NULL
}

# Write `bytes` at `target` in one move: whoever reads it finds all of it, or
# what was there. Windows moves no file over one that is being read, so FALSE
# says it was not replaced.
.web_write_whole <- function(target, bytes) {
  .dir_create(dirname(target))
  if (file.access(dirname(target), 2L) != 0L) .abort("Permission denied")
  partial <- tempfile(".", tmpdir = dirname(target), fileext = ".part")
  on.exit(unlink(partial, force = TRUE), add = TRUE)
  .write_file(bytes, partial, target)
  suppressWarnings(file.rename(partial, target))
}

# Write a file of the folder; FALSE when it was not. A folder that cannot be
# written to stops no start: the build is served from memory, and
# build$told$unwritten says why.
.web_write <- function(build, place, bytes) {
  tryCatch({
    replaced <- .web_write_whole(place, bytes)
    if (!replaced && !file.exists(place)) .abort("it takes no new file")
    replaced
  }, error = function(error) {
    if (is.null(build$told$unwritten)) build$told$unwritten <- conditionMessage(error)
    FALSE
  })
}

# Hold `file`, the bytes of `asset`, and put it in the folder under its digest.
# One that is there and being read has the same bytes.
.web_keep <- function(build, asset, file) {
  assign(asset$sha256, file, envir = build$held)
  .web_write(build, .web_place(build$dir, asset$sha256, file$gzipped), file$data)
  invisible(file)
}

# `asset` from what the build holds or the folder keeps; NULL when neither does.
.web_held <- function(build, asset) {
  held <- get0(asset$sha256, envir = build$held, inherits = FALSE)
  if (is.null(held)) {
    held <- .web_stored(build$dir, asset)
    if (!is.null(held)) assign(asset$sha256, held, envir = build$held)
  }
  held
}

# --- The source ------------------------------------------------------------------

# The address the web app is published at, as one start asks it. `timeout` is
# how many seconds a line may send nothing; `quiet` whether the person is told
# that it does. `answered` is whether the source ever sent anything, `begun` the
# build it is fetched for with the files that needs, `told` whether the person
# knows that the line stands still, `furthest` the most bytes of each file that
# ever came, and `further` whether this round brought more than the ones before.
.web_source <- function(url, timeout, quiet = TRUE) {
  source <- new.env(parent = emptyenv())
  source$url <- url
  source$timeout <- timeout
  source$quiet <- quiet
  source$answered <- FALSE
  source$told <- FALSE
  source$further <- FALSE
  source$furthest <- list()
  source$pool <- .web_connections()
  source
}

# A start's connections, kept from one file to the next.
.web_connections <- function() curl::new_pool(total_con = .web_at_once, host_con = .web_at_once)

# A request to the source: its bytes as they come, compressed or not. `etag`
# names a version that need not be sent again. A source on this computer, the
# only one over plain http, is asked past any proxy.
.web_handle <- function(source, etag = NULL) {
  handle <- curl::new_handle(
    USERAGENT = "cellucid-r/web-cache", FOLLOWLOCATION = FALSE,
    ACCEPT_ENCODING = "gzip", HTTP_CONTENT_DECODING = FALSE
  )
  if (startsWith(source$url, "http://")) curl::handle_setopt(handle, NOPROXY = "*")
  if (!is.null(etag)) curl::handle_setheaders(handle, `If-None-Match` = etag)
  handle
}

.web_url <- function(source_url, path) paste0(source_url, "/", utils::URLencode(path))

# The bytes a response of the source holds; NULL when it says that the version
# asked about is still the one. `listed`: the build's list names the file, so
# it should be there.
.web_answer <- function(source_url, path, response, etag = NULL, listed = FALSE) {
  url <- .web_url(source_url, path)
  if (identical(as.integer(response$status_code), 304L) && !is.null(etag)) return(NULL)
  headers <- curl::parse_headers_list(response$headers)
  if (!identical(as.integer(response$status_code), 200L)) {
    elsewhere <- headers[["location"]]
    .web_refused(
      if (listed && identical(as.integer(response$status_code), 404L)) "web-asset-missing" else "web-response-status", url, " answered HTTP ", response$status_code, if (!is.null(elsewhere)) paste0(" and leads to ", elsewhere)
    )
  }
  encoding <- .lower(trimws(headers[["content-encoding"]] %||% "identity"))
  if (!encoding %in% c("identity", "gzip")) {
    .web_refused("web-response-encoding", url, " came in an encoding that was not asked for: ", encoding)
  }
  c(.web_bytes(response$content, identical(encoding, "gzip")), list(etag = headers[["etag"]]))
}

# The bytes a response holds for `asset`, the ones the build's list declares.
.web_sent <- function(source_url, asset, response) {
  answer <- .web_answer(source_url, asset$path, response, listed = TRUE)
  file <- .web_bytes(answer$data, answer$gzipped)
  if (!.web_is_as_declared(file, asset)) {
    # A build that is being published, or an error page a proxy sends as the file.
    .web_refused("web-asset-digest", source_url, " sent other bytes for ", asset$path, " than its list of files declares")
  }
  file
}

# Seconds on a clock nobody sets.
.web_clock <- function() proc.time()[["elapsed"]]

# Ask for each of `paths`, side by side; `take(path, response)` gets each
# response as it comes. A file is given up when its connection is cut, or sends
# nothing for `source$timeout` seconds; when the whole line does, every file is.
# What was given up is asked for again, over new connections, as long as each
# round brings something: a file, or more of one than the rounds before. So a
# line that comes back is used, however often it stands still, and a dead one,
# or one that is always cut at the same place, ends in the error it last had.
# What the source refuses is not asked for again.
.web_each <- function(source, paths, take, etag = NULL) {
  while (length(paths) > 0L) {
    source$further <- FALSE
    left <- .web_round(source, paths, take, etag)
    paths <- left$paths
    if (length(paths) > 0L) {
      if (!source$further) .abort(left$reason)
      source$pool <- .web_connections()
    }
  }
  invisible(NULL)
}

# One round of .web_each(): the paths given up, and why the last one was. The
# next file is asked for when one has come: the time a file may send nothing is
# counted from when curl is given it, also while it waits for a connection.
# curl's own rule for a silent transfer (low_speed_time) goes by a mean of the
# last seconds: a file that was coming would be given up later than one that had
# not begun, and what a start does would hang on which there were.
.web_round <- function(source, paths, take, etag) {
  pool <- source$pool
  running <- list()
  last <- numeric()
  heard <- .web_clock()
  left <- list(paths = character(), reason = NULL)
  error <- NULL
  stop_all <- function() {
    for (handle in curl::multi_list(pool)) curl::multi_cancel(handle)
    running <<- list()
  }
  on.exit(stop_all(), add = TRUE)
  ended <- function(path) {
    running[[path]] <<- NULL
    last <<- last[names(last) != path]
  }
  give_up <- function(path, reason) {
    ended(path)
    left <<- list(paths = c(left$paths, path), reason = reason)
  }
  came <- function(path, size) {
    heard <<- last[[path]] <<- .web_clock()
    source$told <- FALSE
    source$answered <- TRUE
    if (size > (source$furthest[[path]] %||% 0)) {
      source$furthest[[path]] <- size
      source$further <- TRUE
    }
  }
  next_file <- function() {
    if (length(paths) == 0L) return(invisible(NULL))
    path <- paths[[1L]]
    paths <<- paths[-1L]
    pieces <- list()
    size <- 0
    handle <- .web_handle(source, etag)
    running[[path]] <<- handle
    last[[path]] <<- .web_clock()
    curl::curl_fetch_multi(
      .web_url(source$url, path),
      data = function(bytes, ...) {
        if (length(bytes) == 0L) return(invisible(NULL))
        pieces[[length(pieces) + 1L]] <<- bytes
        size <<- size + length(bytes)
        came(path, size)
      },
      done = function(response) {
        came(path, size)
        source$further <- TRUE
        ended(path)
        response$content <- as.raw(unlist(pieces))
        begun <- .web_clock()
        tryCatch(take(path, response), error = function(refused) error <<- refused)
        # The time this computer took to keep the file is not the line's.
        spent <- .web_clock() - begun
        last <<- last + spent
        heard <<- heard + spent
        if (is.null(error)) next_file() else stop_all()
      },
      fail = function(message) {
        give_up(path, message)
        next_file()
      },
      pool = pool, handle = handle
    )
  }
  for (each in seq_len(.web_at_once)) next_file()
  # Whether a file is still to come, after a look at the line. `running` says it, for curl's own count of what is
  # pending is from before it handed over what came, and leaves out a file asked for since.
  look <- function() {
    curl::multi_run(timeout = min(0.5, source$timeout / 15), pool = pool)
    length(running) > 0L
  }
  waiting <- source$timeout / 3
  silent <- .fill_message(.web_app_silent, seconds = format(source$timeout))
  while (look()) {
    now <- .web_clock()
    if (!source$quiet && !source$told && now - heard >= waiting) {
      source$told <- TRUE
      .inform(.fill_message(.web_app_waiting, source = source$url, seconds = format(waiting)))
    }
    if (now - heard >= source$timeout) {
      left <- list(paths = c(left$paths, names(running), paths), reason = silent)
      break
    }
    for (path in names(last)[now - last >= source$timeout]) {
      curl::multi_cancel(running[[path]])
      give_up(path, silent)
      next_file()
    }
  }
  if (!is.null(error)) stop(error)
  left
}

# Fetch the files at `paths` and keep each as it comes: what came whole stays,
# whatever becomes of the others.
.web_fetch <- function(source, build, paths) {
  .web_each(source, paths, function(path, response) {
    asset <- .web_asset(build$inventory, path)
    .web_keep(build, asset, .web_sent(source$url, asset, response))
  })
}

# --- The folder ------------------------------------------------------------------

# What build.json says: the source, the digest of the build's list of files,
# the tag the source gave that list, and the list of the build before. NULL
# when the folder holds no web app.
.read_web_record <- function(dir) {
  place <- file.path(dir, "build.json")
  if (!file.exists(place)) return(NULL)
  raw <- tryCatch(.read_json_file(place), error = function(error) .web_refused("web-cache-record", place, " is no JSON"))
  is_text <- function(value, pattern = "") is.character(value) && length(value) == 1L && grepl(pattern, value)
  digest <- "^[0-9a-f]{64}$"
  if (!is.list(raw) || !identical(raw[["version"]], 1L) || !is_text(raw[["source_url"]]) || !is_text(raw[["inventory"]], digest) ||
      !(is.null(raw[["etag"]]) || is_text(raw[["etag"]])) || !(is.null(raw[["previous"]]) || is_text(raw[["previous"]], digest))) {
    .web_refused("web-cache-record", place, " does not say which build of the web app is kept")
  }
  raw
}

.web_record_text <- function(source_url, inventory, etag, previous) {
  charToRaw(.json_text(list(version = 1L, source_url = source_url, inventory = inventory, etag = etag, previous = previous)))
}

# The content of a build's list of files, kept as it reads under `sha256`;
# NULL when the folder does not hold it whole.
.stored_web_list <- function(dir, sha256) {
  place <- .web_place(dir, sha256)
  content <- if (file.exists(place)) tryCatch(suppressWarnings(.read_bytes(place)), error = function(error) NULL)
  if (!is.null(content) && identical(.native_sha256(content), sha256)) content
}

# One build of the web app, as a viewer serves it. `unreachable` is why the
# source gave no whole build of its own when this one, kept from before, is
# served instead; `held` what it holds, by digest; `told$unwritten` why the
# folder does not take what was fetched.
.web_build <- function(dir, source_url, inventory, timeout) {
  list(
    dir = dir, source_url = source_url, inventory = inventory, timeout = timeout,
    unreachable = NULL, held = new.env(parent = emptyenv()), told = new.env(parent = emptyenv())
  )
}

# The needed files the folder does not hold whole, the largest first; every
# other one is read, checked and held.
.web_missing <- function(build, needed) {
  lost <- vapply(needed, function(path) is.null(.web_held(build, .web_asset(build$inventory, path))), logical(1L))
  sizes <- build$inventory$assets$bytes[match(needed, build$inventory$assets$path)]
  needed[order(-sizes)][lost[order(-sizes)]]
}

# The build the folder's record names, all of its needed files there.
.kept_web_build <- function(dir, record, timeout) {
  listed <- .stored_web_list(dir, record[["inventory"]])
  if (is.null(listed)) .web_refused("web-cache-files", dir, " has lost the list of the web app's files")
  build <- .web_build(dir, record[["source_url"]], .served_web_inventory(listed), timeout)
  offline <- .web_asset(build$inventory, .web_offline_files_path)
  needs <- .web_held(build, offline)
  lost <- if (is.null(needs)) offline$path else .web_missing(build, .web_needed(build$inventory, .web_plain(needs, offline$bytes)))
  if (length(lost) > 0L) {
    .web_refused("web-cache-files", dir, " has lost ", length(lost), " ", .plural(length(lost), "file"), " of the web app, ", lost[[1L]], " among them")
  }
  build
}

# Remove the files a day old that neither the build served nor the one before
# it names (a viewer that still runs may serve the latter), and what a download
# cut short left. A younger one may be of a start that runs. Windows removes
# none that is being read: the next new build does.
.sweep_web_files <- function(build, inventory, previous) {
  named <- c(inventory, previous, build$inventory$assets$sha256)
  before <- if (!is.null(previous)) .stored_web_list(build$dir, previous)
  if (!is.null(before)) named <- c(named, .parse_web_inventory(before)$assets$sha256)
  present <- list.files(file.path(build$dir, "files"), all.files = TRUE, no.. = TRUE)
  is_kept <- grepl("^[0-9a-f]{64}([.]gz)?$", present)
  places <- file.path(build$dir, "files", present)
  age <- as.numeric(Sys.time()) - as.numeric(file.mtime(places))
  gone <- ifelse(is_kept, !sub("[.]gz$", "", present) %in% named, grepl("^[.][0-9a-f]+[.]part$", present))
  unlink(places[which(gone & age > .web_abandoned_seconds)], force = TRUE)
}

# The build `source_url` publishes now, its needed files in the folder: `kept`,
# from before, when it is that build.
.published_web_build <- function(source, dir, kept, record) {
  source_url <- source$url
  etag <- if (!is.null(kept)) record[["etag"]]
  answer <- NULL
  .web_each(source, .web_inventory_path, function(path, response) answer <<- .web_answer(source_url, path, response, etag), etag)
  if (is.null(answer)) return(kept)
  content <- .web_plain(answer)
  digest <- .native_sha256(content)
  same <- identical(record[["inventory"]], digest)
  previous <- if (same) record[["previous"]] else record[["inventory"]]
  if (!is.null(kept) && same) {
    # Every file of it is there: a folder that takes no new tag for the list only has the list sent again.
    tryCatch(.web_write_whole(file.path(dir, "build.json"), .web_record_text(source_url, digest, answer$etag, previous)), error = function(error) NULL)
    return(kept)
  }
  build <- .web_build(dir, source_url, .served_web_inventory(content), source$timeout)
  .web_write(build, .web_place(dir, digest), content)
  offline <- .web_asset(build$inventory, .web_offline_files_path)
  if (is.null(.web_held(build, offline))) .web_fetch(source, build, offline$path)
  needed <- .web_needed(build$inventory, .web_plain(.web_held(build, offline), offline$bytes))
  source$begun <- list(build = build, needed = needed)
  missing <- .web_missing(build, needed)
  if (length(missing) > 0L) {
    if (!source$quiet) {
      .inform("Downloading the Cellucid web app (", length(missing), " ", .plural(length(missing), "file"), ") from ", source_url, " into ", dir, ".")
    }
    .web_fetch(source, build, missing)
  }
  # The record names a build whose files are all in the folder. One that another
  # start reads (Windows) is written by the next start.
  if (is.null(build$told$unwritten) &&
      .web_write(build, file.path(dir, "build.json"), .web_record_text(source_url, digest, answer$etag, previous))) {
    # The list of the build before may be one this package cannot read.
    tryCatch(.sweep_web_files(build, digest, previous), cellucid_web_cache_error = function(error) NULL)
  }
  # Said even when quiet, as the notice of a kept build is.
  if (!is.null(build$told$unwritten)) {
    .inform(.fill_message(.web_app_unkept_notice, cache_dir = dir, reason = build$told$unwritten))
  }
  build
}

# What the folder holds of the app after a download that did not end; NULL for nothing.
.web_kept_so_far <- function(dir, source) {
  begun <- source$begun
  if (!is.null(begun)) {
    here <- if (is.null(begun$build$told$unwritten)) length(begun$needed) - length(.web_missing(begun$build, begun$needed)) else 0L
    return(if (here > 0L) .fill_message(.web_app_part_kept, cache_dir = dir, files = here, all = length(begun$needed)))
  }
  if (any(grepl("^[0-9a-f]{64}([.]gz)?$", list.files(file.path(dir, "files"))))) .fill_message(.web_app_some_kept, cache_dir = dir)
}

# The web app to serve: the build `source_url` publishes now, the files it needs
# with no network in `dir`; what was there already is not fetched again. When
# the source gives no whole build (no network, a build that is being
# published), the one kept from it is served, and said; with none, the error
# says what is missing and how to get it. A file that got nothing for `timeout`
# seconds is given up and asked for again, as long as anything comes
# (.web_each()), and what came is kept for the next start. A folder that cannot
# be written to stops no start: the build is served from memory, and that is
# said. `source_url` NULL asks for nothing: the kept build, wherever it came from.
.establish_web_build <- function(dir, source_url, timeout = 15, quiet = FALSE) {
  source_url <- if (!is.null(source_url)) .require_source_url(source_url)
  record <- NULL
  read_kept <- function() {
    record <<- .read_web_record(dir)
    if (is.null(record)) .web_refused("web-cache-missing", .fill_message(.web_app_not_kept, cache_dir = dir))
    if (!is.null(source_url) && !identical(record[["source_url"]], source_url)) {
      .web_refused("web-cache-source-other", "it came from ", record[["source_url"]], ", not from ", source_url)
    }
    .kept_web_build(dir, record, timeout)
  }
  if (is.null(source_url)) return(read_kept())
  kept <- tryCatch(read_kept(), error = function(error) error)
  problem <- if (inherits(kept, "error")) kept
  if (!is.null(problem)) kept <- NULL
  source <- .web_source(source_url, timeout, quiet)
  tryCatch(.published_web_build(source, dir, kept, record), error = function(error) {
    reason <- conditionMessage(error)
    if (is.null(kept)) {
      if (inherits(error, "cellucid_web_cache_error") && error$code %in% .web_not_published_yet) {
        .web_refused("web-app-not-published", .fill_message(
          .web_app_not_published, version = as.character(utils::packageVersion("cellucid")), source = source_url, reason = reason
        ))
      }
      nothing_kept <- inherits(problem, "cellucid_web_cache_error") && identical(problem$code, "web-cache-missing")
      part <- if (nothing_kept || !is.null(source$begun)) .web_kept_so_far(dir, source)
      cache <- part %||% if (nothing_kept) {
        conditionMessage(problem)
      } else {
        .fill_message(.web_app_copy_unreadable, cache_dir = dir, problem = conditionMessage(problem))
      }
      then <- if (!source$answered) .web_app_connect else if (is.null(part)) .web_app_try_again else .web_app_go_on
      .web_refused("web-app-unavailable", .fill_message(.web_app_unavailable, source = source_url, reason = reason, cache = cache, then = then))
    }
    # Said even when quiet, as cellucid-python says it: the app is the one kept
    # here, not what the source publishes now.
    .inform(.fill_message(.web_app_kept_notice, source = source_url, reason = reason, build_id = kept$inventory$build_id))
    kept$unreachable <- reason
    kept
  })
}

# The file of the app at `path`: from what the build holds, else from the
# folder, else from the source; its asset and its bytes. NULL for a path the
# build does not have.
.web_file <- function(build, path) {
  asset <- .web_asset(build$inventory, path)
  if (is.null(asset)) return(NULL)
  file <- .web_held(build, asset)
  if (is.null(file)) {
    file <- tryCatch({
      if (!is.null(build$unreachable)) .abort(build$unreachable)
      .web_fetch(.web_source(build$source_url, build$timeout), build, path)
      .web_held(build, asset)
    }, error = function(error) {
      .web_refused("web-file-missing", .fill_message(
        .web_app_file_missing,
        build_id = build$inventory$build_id, source = build$source_url, reason = conditionMessage(error), path = path
      ))
    })
  }
  list(asset = asset, file = file)
}

# Hand-written help: man/cellucid_clear_web_cache.Rd.
cellucid_clear_web_cache <- function(cache_dir = NULL) {
  cache_dir <- .require_web_cache_dir(cache_dir, "cache_dir")
  if (dir.exists(cache_dir)) unlink(cache_dir, recursive = TRUE, force = TRUE)
  invisible(cache_dir)
}
