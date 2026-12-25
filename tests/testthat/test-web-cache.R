# The web app a viewer serves (R/web-cache.R): what a start fetches of it and
# keeps, by the rules of cellucid-python's web cache (web_cache.py). The
# address it comes from is a real one on this computer (python/web_site.py,
# which cellucid-python's tests use too), never the internet, so what is asked
# is what is asserted.

test_that("SHA-256 is computed as FIPS 180-4 defines it", {
  sha <- cellucid:::.native_sha256
  expect_identical(sha(raw(0)), "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855")
  expect_identical(sha(charToRaw("abc")), "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad")
  expect_identical(
    sha(charToRaw("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq")),
    "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"
  )
  expect_identical(sha(as.raw(rep(0x61, 1e6))), "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0")
})

# --- The address ------------------------------------------------------------------

inventory_name <- "cellucid-web-assets.json"
offline_name <- "assets/offline-files.json"

# The address a build is published at, until the calling test ends:
# `publish(files, ...)` writes the build (`...`: site.json's fields, see
# python/web_site.py), `asked()` says what was asked since it was last called,
# `stands()` whether the line stands still now.
local_web_site <- function(env = parent.frame()) {
  python <- Sys.which("python3")
  testthat::skip_if(!nzchar(python), "no python3 to serve a build")
  folder <- tempfile("cellucid_site_")
  dir.create(folder)
  folder <- normalizePath(folder, winslash = "/")
  site <- list(
    publish = function(files, ...) {
      unlink(setdiff(list.files(folder, full.names = TRUE), file.path(folder, "site.json")), recursive = TRUE)
      for (path in names(files)) {
        dir.create(dirname(file.path(folder, path)), recursive = TRUE, showWarnings = FALSE)
        writeBin(charToRaw(files[[path]]), file.path(folder, path))
      }
      writeLines(jsonlite::toJSON(list(...), auto_unbox = TRUE), file.path(folder, "site.json"))
    },
    asked = function() {
      log <- file.path(folder, ".asked")
      lines <- if (file.exists(log)) readLines(log) else character()
      unlink(log)
      lines
    },
    stands = function() file.exists(file.path(folder, ".still")),
    stop = function() writeLines("", file.path(folder, ".stop"))
  )
  port_file <- tempfile()
  system2(python, c(shQuote(testthat::test_path("python", "web_site.py")), shQuote(folder), shQuote(port_file)), wait = FALSE)
  do.call(base::on.exit, list(bquote(.(site$stop)()), TRUE), envir = env)
  run_loop_until(function() file.exists(port_file), what = "the address of the build")
  site$url <- paste0("http://127.0.0.1:", readLines(port_file, warn = FALSE))
  site
}

# The clock of the starts on `site` until the calling test ends, in place of the computer's: it goes while the line stands
# still, and by nothing else, so a busy computer that holds the site or a start up is no silent line. Where the line
# comes back when it is asked again (`back`), it goes in a start's first round alone: what the site takes to hear that
# it is asked again is on no clock.
computer_clock <- cellucid:::.web_clock
local_line_clock <- function(site, back = FALSE, env = parent.frame()) {
  round <- cellucid:::.web_round
  seconds <- 0
  before <- computer_clock()
  gave_up <- FALSE
  testthat::local_mocked_bindings(
    .web_clock = function() {
      now <- computer_clock()
      if (site$stands() && !(back && gave_up)) seconds <<- seconds + now - before
      before <<- now
      seconds
    },
    .web_round = function(...) {
      left <- round(...)
      gave_up <<- gave_up || length(left$paths) > 0L
      left
    },
    .package = "cellucid", .env = env
  )
}

web_build <- list(
  `index.html` = "<!doctype html><title>Cellucid</title>",
  `assets/app.js` = strrep("export const build = 1;\n", 50),
  `assets/app.js.map` = "{\"version\":3}",
  `assets/main.css` = "body { color: #123456; }\n"
)
needed <- I(c("assets/app.js", "assets/main.css"))
start <- function(dir, url, ...) cellucid:::.establish_web_build(dir, url, quiet = TRUE, ...)
# Every file of the folder as a start of two days ago wrote it.
a_day_older <- function(dir) {
  files <- list.files(file.path(dir, "files"), all.files = TRUE, no.. = TRUE, full.names = TRUE)
  Sys.setFileTime(files, file.mtime(files) - 2 * 24 * 3600)
}
content_of <- function(build, path) {
  found <- cellucid:::.web_file(build, path)
  rawToChar(cellucid:::.web_plain(found$file, found$asset$bytes))
}

# --- What a start fetches and keeps -------------------------------------------------

test_that("a first start fetches what the app needs with no network, and a later one asks one question", {
  site <- local_web_site()
  site$publish(web_build, offline = needed)
  dir <- file.path(tempfile("cellucid_cache_"), "web")
  expect_message(build <- cellucid:::.establish_web_build(dir, site$url), "Downloading the Cellucid web app (3 files)", fixed = TRUE)
  asked <- site$asked()
  expect_identical(asked[1:2], paste(c(inventory_name, offline_name), "200"))
  expect_setequal(asked[-(1:2)], paste(c("index.html", needed), "200"))
  for (path in c("index.html", needed)) expect_identical(content_of(build, path), web_build[[path]], info = path)
  expect_true(all(endsWith(setdiff(list.files(file.path(dir, "files")), cellucid:::.read_web_record(dir)$inventory), ".gz")))

  expect_silent(again <- cellucid:::.establish_web_build(dir, site$url))
  expect_identical(site$asked(), paste(inventory_name, "304"))
  expect_identical(again$inventory, build$inventory)

  # What only a page asks for is fetched when it does, and kept then.
  for (time in 1:2) expect_identical(content_of(again, "assets/app.js.map"), web_build[["assets/app.js.map"]])
  expect_identical(site$asked(), "assets/app.js.map 200")
  expect_null(cellucid:::.web_file(again, "assets/none.js"))

  # A running viewer keeps its build, whatever a later start brings or a person clears.
  site$publish(utils::modifyList(web_build, list(`assets/main.css` = "body {}")), build_id = "build-2", offline = needed)
  site$asked()
  expect_identical(start(dir, site$url)$inventory$build_id, "build-2")
  expect_setequal(site$asked(), paste(c(inventory_name, offline_name, "assets/main.css"), "200"))
  cellucid_clear_web_cache(dir)
  expect_identical(content_of(build, "assets/main.css"), web_build[["assets/main.css"]])
})

test_that("a slow address is waited for as long as it sends, however many files wait behind the first ones", {
  site <- local_web_site()
  many <- c(web_build, stats::setNames(as.list(sprintf("export default %d;\n", 1:44)), sprintf("assets/part-%02d.js", 1:44)))
  site$publish(many, offline = I(c(needed, names(many)[-(1:4)])))
  # One file at a time, each 0.2 s after the one before by the start's clock, which nothing else moves; and each asked
  # for when curl's look at the line is over.
  seconds <- 0
  handle <- cellucid:::.web_handle
  local_mocked_bindings(
    .web_at_once = 1L, .web_clock = function() seconds,
    .web_handle = function(...) {
      seconds <<- seconds + 0.2
      Sys.sleep(0.03)
      handle(...)
    },
    .package = "cellucid"
  )
  build <- start(file.path(tempfile("cellucid_cache_"), "web"), site$url, timeout = 0.3)
  expect_length(site$asked(), 2L + 47L)
  expect_identical(content_of(build, "assets/part-44.js"), "export default 44;\n")
})

test_that("an address on this computer is asked past the proxy the environment names", {
  site <- local_web_site()
  site$publish(web_build, offline = needed)
  before <- Sys.getenv("http_proxy", NA)
  Sys.setenv(http_proxy = "http://127.0.0.1:9")
  on.exit(if (is.na(before)) Sys.unsetenv("http_proxy") else Sys.setenv(http_proxy = before))
  expect_null(start(file.path(tempfile("cellucid_cache_"), "web"), site$url)$unreachable)
})

test_that("the folder is the one cellucid-python keeps, each reading what the other wrote", {
  site <- local_web_site()
  fixture <- cellucid_read_fixture("web_app_kept.json")
  dir <- file.path(tempfile("cellucid_cache_"), "web")
  for (build in fixture$builds) {
    if (dir.exists(dir)) a_day_older(dir)
    do.call(site$publish, c(list(build$files), utils::modifyList(build$site, list(offline = I(unlist(build$site$offline))))))
    start(dir, site$url)
    record <- cellucid:::.read_web_record(dir)
    expect_identical(record$source_url, site$url)
    expect_identical(record[names(record) != "source_url"], build$record, info = build$site$build_id)
    expect_setequal(list.files(file.path(dir, "files"), all.files = TRUE, no.. = TRUE), unlist(build$kept))
  }
  # What a download cut short left goes with the next new build, once it is a
  # day old, as a file no build names does: before, it may be of a start that
  # runs. A file of a person never does.
  old <- file.path(dir, "files", c(".0a1.part", "thesis.zip.part"))
  new <- file.path(dir, "files", c(".0a2.part", strrep("ab", 32L)))
  for (part in old) writeLines("half", part)
  a_day_older(dir)
  for (part in new) writeLines("half", part)
  site$publish(web_build, build_id = "build-4", offline = needed)
  start(dir, site$url)
  expect_identical(file.exists(c(old, new)), c(FALSE, TRUE, TRUE, TRUE))
})

test_that("a folder that cannot be written to or read stops no start, and that is said", {
  skip_on_os("windows")
  skip_if(identical(Sys.info()[["effective_user"]], "root"), "root writes into a folder without the right to")
  site <- local_web_site()
  site$publish(web_build, offline = needed)
  dir <- file.path(tempfile("cellucid_cache_"), "web")
  start(dir, site$url)
  places <- c(dir, file.path(dir, "files"))
  on.exit(Sys.chmod(places, "700"))
  Sys.chmod(places, "500")
  newer <- utils::modifyList(web_build, list(`assets/main.css` = "body {}"))
  site$publish(newer, build_id = "build-2", offline = needed)
  told <- cellucid:::.fill_message(cellucid:::.web_app_unkept_notice, cache_dir = dir, reason = "Permission denied")
  expect_message(build <- start(dir, site$url), told, fixed = TRUE)
  # It is not the address that failed, so what a page asks for beside is fetched.
  expect_null(build$unreachable)
  expect_identical(build$inventory$build_id, "build-2")
  for (path in names(web_build)) expect_identical(content_of(build, path), newer[[path]], info = path)
  Sys.chmod(places, "700")
  expect_identical(start(dir, NULL)$inventory$build_id, "build-1")
  # A file this account may not read is fetched like one that is not there.
  Sys.chmod(cellucid:::.web_place(dir, cellucid:::.native_sha256(charToRaw(web_build[["index.html"]])), TRUE), "000")
  site$asked()
  expect_silent(build <- start(dir, site$url))
  expect_identical(build$inventory$build_id, "build-2")
  expect_true("index.html 200" %in% site$asked())
  # Another program's record is left as it is.
  own <- folder_of(list(`build.json` = "{\"name\": \"thesis\"}"))
  expect_argument_refusal(cellucid_clear_web_cache(own), "argument-cache-dir")
  expect_argument_refusal(cellucid:::.require_web_cache_dir(own, "web_cache_dir"), "argument-cache-dir")
  expect_true(file.exists(file.path(own, "build.json")))
})

test_that("an address that forwards is refused with where it leads", {
  site <- local_web_site()
  site$publish(web_build, offline = needed, moved = "https://viewer.example")
  refused <- expect_web_refusal(start(file.path(tempfile("cellucid_cache_"), "web"), site$url), "web-app-unavailable")
  expect_match(conditionMessage(refused), paste0("https://viewer.example/", inventory_name), fixed = TRUE)
})

test_that("the two packages' files of the web app's folder and address are the same", {
  expect_shared_file("tests/testthat/python/web_site.py", "tests/_web_site.py", repository = "cellucid-python")
  expect_shared_file("tests/testthat/fixtures/web_app_kept.json", "tests/fixtures/web_app_kept.json", repository = "cellucid-python")
})

test_that("whatever goes wrong at the address, the kept build is served and the reason said", {
  site <- local_web_site()
  site$publish(web_build, offline = needed)
  dir <- file.path(tempfile("cellucid_cache_"), "web")
  first <- start(dir, site$url)
  said <- function(expr) {
    told <- character()
    withCallingHandlers(expr, message = function(condition) {
      told <<- c(told, conditionMessage(condition))
      invokeRestart("muffleMessage")
    })
    told
  }
  newer <- utils::modifyList(web_build, list(`assets/main.css` = "body {}"))
  for (wrong in list(list(wrong = I("assets/main.css")), list(missing = I("assets/main.css")), list(missing = I(inventory_name)))) {
    do.call(site$publish, c(list(newer, build_id = "build-2", offline = needed), wrong))
    # Quiet or not, it says that the app is the one kept here.
    told <- said(served <- start(dir, site$url))
    expect_identical(served$inventory, first$inventory)
    expect_identical(told, paste0(cellucid:::.fill_message(
      cellucid:::.web_app_kept_notice, source = site$url, reason = served$unreachable, build_id = "build-1"
    ), "\n"))
  }
  # With nothing kept there is nothing to serve; what came whole is not fetched again.
  other <- file.path(tempfile("cellucid_cache_"), "web")
  site$publish(newer, build_id = "build-2", offline = needed, wrong = I("assets/main.css"))
  expect_web_refusal(start(other, site$url), "web-app-not-published")
  site$publish(newer, build_id = "build-2", offline = needed)
  site$asked()
  expect_identical(start(other, site$url)$inventory$build_id, "build-2")
  expect_true("assets/main.css 200" %in% site$asked())
  # A damaged file is fetched again, whatever it unpacks to.
  place <- cellucid:::.web_place(other, cellucid:::.native_sha256(charToRaw("body {}")), TRUE)
  whole <- readBin(place, "raw", 1e4)
  for (damaged in list(utils::head(whole, -5L), raw(0), memCompress(raw(1e6), "gzip"))) {
    writeBin(damaged, place)
    expect_null(start(other, site$url)$unreachable)
    expect_identical(readBin(place, "raw", 1e4), whole)
    expect_identical(site$asked(), paste(c(inventory_name, "assets/main.css"), "200"))
  }
  # An address that compresses nothing is kept as it comes.
  site$publish(newer, build_id = "build-3", offline = needed, gzip = FALSE)
  plain <- file.path(tempfile("cellucid_cache_"), "web")
  start(plain, site$url)
  expect_false(any(endsWith(list.files(file.path(plain, "files")), ".gz")))
})

test_that("a package that is out before its web app says so, and the next start works", {
  site <- local_web_site()
  spoken <- cellucid:::.viewer_protocol_schema
  # The site in the minutes of a release: with the app of before 0.9.9, whose
  # list says neither which protocol it speaks nor what it needs, with one
  # whose page speaks the protocol before this package's, and half replaced.
  for (before in list(
    list(viewer_protocol = NA, missing = I("assets/offline-files.json")),
    list(viewer_protocol = spoken - 1L, offline = needed),
    list(offline = needed, missing = I("assets/offline-files.json")),
    list(offline = needed, wrong = I("assets/main.css"))
  )) {
    dir <- file.path(tempfile("cellucid_cache_"), "web")
    do.call(site$publish, c(list(web_build, build_id = "build-0"), before))
    refused <- expect_web_refusal(start(dir, site$url), "web-app-not-published")
    said <- cellucid:::.fill_message(
      cellucid:::.web_app_not_published, version = as.character(utils::packageVersion("cellucid")), source = site$url
    )
    expect_match(conditionMessage(refused), sub("[(].*$", "", said), fixed = TRUE)
    expect_false(file.exists(file.path(dir, "build.json")))
    site$publish(web_build, offline = needed, viewer_protocol = spoken)
    build <- expect_silent(start(dir, site$url))
    expect_identical(build$inventory$build_id, "build-1")
    expect_null(build$unreachable)
  }
  # A kept app older than the package is not served.
  listed <- jsonlite::parse_json(text_of(cellucid:::.stored_web_list(dir, cellucid:::.read_web_record(dir)$inventory)))
  listed$viewer_protocol <- spoken - 1L
  expect_web_refusal(cellucid:::.served_web_inventory(charToRaw(cellucid:::.json_text(listed))), "web-inventory-older")
})

test_that("with no network the kept build is served, and anything less says what is missing", {
  dir <- kept_web_app(web_build)
  nowhere <- "http://127.0.0.1:9"
  record <- cellucid:::.read_web_record(dir)
  save <- function(...) writeLines(cellucid:::.json_text(utils::modifyList(record, list(...))), file.path(dir, "build.json"))
  save(source_url = nowhere)
  build <- suppressMessages(start(dir, nowhere))
  expect_identical(build$inventory$build_id, "fixture-build-1")
  # What is not kept is not asked for either: a page gets its answer at once.
  rm(list = ls(build$held), envir = build$held)
  unlink(cellucid:::.web_place(dir, cellucid:::.native_sha256(charToRaw(web_build[["assets/main.css"]]))))
  refused <- expect_web_refusal(cellucid:::.web_file(build, "assets/main.css"), "web-file-missing")
  expect_true(grepl(build$unreachable, conditionMessage(refused), fixed = TRUE))
  refused <- expect_web_refusal(start(dir, nowhere), "web-app-unavailable")
  expect_true(grepl("assets/main.css", conditionMessage(refused), fixed = TRUE))
  none <- tempfile()
  refused <- expect_web_refusal(start(none, nowhere), "web-app-unavailable")
  not_kept <- cellucid:::.fill_message(cellucid:::.web_app_not_kept, cache_dir = none)
  expect_true(grepl(not_kept, conditionMessage(refused), fixed = TRUE))
  # Asked for what is kept, wherever it came from, a start says what is wrong with it.
  expect_web_refusal(start(none, NULL), "web-cache-missing")
  expect_web_refusal(start(dir, NULL), "web-cache-files")
  for (wrong in list(list(version = 2L), list(inventory = "../x"), list(source_url = 7L))) {
    do.call(save, wrong)
    expect_web_refusal(start(dir, NULL), "web-cache-record")
  }
  writeLines("{", file.path(dir, "build.json"))
  expect_web_refusal(start(dir, NULL), "web-cache-record")
  whole <- kept_web_app(web_build)
  expect_identical(start(whole, NULL)$inventory$build_id, "fixture-build-1")
  expect_web_refusal(start(whole, nowhere), "web-app-unavailable")
})

test_that("a line that stands still and comes back is used, and the person is told once that it waits", {
  # The two lists come, and one file of the three that follow.
  site <- local_web_site()
  site$publish(web_build, offline = needed, still = 3, back = TRUE)
  local_line_clock(site, back = TRUE)
  told <- character()
  dir <- file.path(tempfile("cellucid_cache_"), "web")
  build <- withCallingHandlers(cellucid:::.establish_web_build(dir, site$url, timeout = 1.5), message = function(condition) {
    told <<- c(told, conditionMessage(condition))
    invokeRestart("muffleMessage")
  })
  expect_identical(build$inventory$build_id, "build-1")
  expect_null(build$unreachable)
  waiting <- cellucid:::.fill_message(cellucid:::.web_app_waiting, source = site$url, seconds = 0.5)
  expect_identical(sum(told == paste0(waiting, "\n")), 1L)
  # What had stopped was asked for again, and what was here was not.
  times <- table(sub(" .*$", "", site$asked()))
  expect_identical(as.integer(times[c(inventory_name, offline_name)]), c(1L, 1L))
  expect_true(any(times == 2L))
})

test_that("a line that brings nothing more ends the start, and the next one goes on from what is here", {
  for (line in list(list(still = 3), list(cut = list(`assets/app.js` = 20)))) {
    site <- local_web_site()
    local_line_clock(site)
    do.call(site$publish, c(list(web_build, offline = needed), line))
    dir <- file.path(tempfile("cellucid_cache_"), "web")
    said <- conditionMessage(expect_web_refusal(start(dir, site$url, timeout = 1), "web-app-unavailable"))
    # Said as it is: what is here, and that a start goes on from it. The computer is connected.
    here <- length(list.files(file.path(dir, "files"))) - 1L
    expect_true(here > 0L && here < 4L)
    # Every round but the last brought a file, or more of one than those before it.
    expect_lte(max(table(sub(" .*$", "", site$asked()))), here + 2L)
    part <- cellucid:::.fill_message(cellucid:::.web_app_part_kept, cache_dir = dir, files = here, all = 4L)
    expect_true(grepl(part, said, fixed = TRUE))
    expect_true(endsWith(said, cellucid:::.web_app_go_on))
    said <- conditionMessage(expect_web_refusal(start(dir, "http://127.0.0.1:9"), "web-app-unavailable"))
    expect_true(grepl(cellucid:::.fill_message(cellucid:::.web_app_some_kept, cache_dir = dir), said, fixed = TRUE))
    expect_true(endsWith(said, cellucid:::.web_app_connect))
    site$publish(web_build, offline = needed)
    site$asked()
    start(dir, site$url)
    expect_length(site$asked(), 1L + 4L - here)
  }
  # A source that answers, and has no app: no word of a connection.
  site$publish(web_build, offline = needed, missing = I(inventory_name))
  said <- conditionMessage(expect_web_refusal(start(tempfile(), site$url), "web-app-unavailable"))
  expect_true(endsWith(said, cellucid:::.web_app_try_again))
})

test_that("a file another start reads is neither replaced nor removed, and no start fails for it", {
  # As on Windows, which moves no file over one that is open.
  site <- local_web_site()
  site$publish(web_build, offline = needed)
  dir <- file.path(tempfile("cellucid_cache_"), "web")
  start(dir, site$url)
  site$publish(utils::modifyList(web_build, list(`index.html` = "<title>2</title>")), build_id = "build-2", offline = needed)
  writing <- cellucid:::.web_write_whole
  testthat::with_mocked_bindings(
    build <- start(dir, site$url),
    .web_write_whole = function(target, bytes) if (file.exists(target)) FALSE else writing(target, bytes),
    .package = "cellucid"
  )
  expect_identical(build$inventory$build_id, "build-2")
  expect_null(build$unreachable)
  expect_identical(start(dir, NULL)$inventory$build_id, "build-1")
  start(dir, site$url)
  expect_identical(start(dir, NULL)$inventory$build_id, "build-2")
})

# --- The list of a build's files ------------------------------------------------------

test_that("a list of files that is none is refused, and one that says more than is known is read", {
  parse <- function(change = identity) {
    listed <- list(
      version = 1L, build_id = "b1", viewer_protocol = cellucid:::.viewer_protocol_schema, pages_without_isolation_headers = list("assets/auth/google.html"),
      assets = lapply(c("assets/app.js", "assets/auth/google.html", offline_name, "index.html"), function(path) {
        list(path = path, sha256 = strrep("ab", 32L), bytes = 8L,
             content_type = if (endsWith(path, ".html")) "text/html; charset=utf-8" else "text/javascript; charset=utf-8")
      })
    )
    cellucid:::.served_web_inventory(charToRaw(jsonlite::toJSON(change(listed), auto_unbox = TRUE, null = "null")))
  }
  known <- parse()
  expect_identical(known$pages_without_isolation_headers, "assets/auth/google.html")
  expect_identical(cellucid:::.web_asset(known, "index.html"), list(
    path = "index.html", sha256 = strrep("ab", 32L), bytes = 8, content_type = "text/html; charset=utf-8"
  ))
  expect_identical(parse(function(x) { x$later <- list(new = TRUE); x$assets[[1L]]$later <- 1L; x }), known)
  expect_web_refusal(cellucid:::.parse_web_inventory(charToRaw("<!doctype html>")), "web-inventory-json")
  first <- function(...) function(x) { x$assets[[1L]] <- utils::modifyList(x$assets[[1L]], list(...)); x }
  without <- function(path) function(x) { x$assets <- Filter(function(asset) asset$path != path, x$assets); x }
  pages <- function(...) function(x) { x$pages_without_isolation_headers <- list(...); x }
  refusals <- list(
    `web-inventory-record` = list(
      function(x) x[names(x) != "version"], function(x) { x$version <- TRUE; x }, function(x) { x$build_id <- ""; x },
      function(x) x[names(x) != "pages_without_isolation_headers"], function(x) { x$assets <- list(a = 1L); x },
      first(sha256 = strrep("A", 64L)), first(bytes = -1L), first(bytes = 1.5), first(content_type = "text/css\r\nX: y")
    ),
    `web-inventory-version` = list(function(x) { x$version <- 2L; x }),
    `web-inventory-path` = list(
      first(path = "/assets/app.js"), first(path = "assets/../app.js"), first(path = "assets/a b.js"), first(path = "index.html"),
      function(x) { x$assets <- c(x$assets, list("index.html")); x }
    ),
    `web-inventory-needs` = list(without("index.html"), without(offline_name)),
    `web-inventory-pages` = list(pages("assets/none.html"), pages("assets/app.js"), pages(7L))
  )
  for (code in names(refusals)) for (change in refusals[[code]]) expect_web_refusal(parse(change), code, info = deparse(change))
  # The files needed with no network are files of the build, at an address that may name their bytes.
  need <- function(text) cellucid:::.web_needed(known, charToRaw(text))
  expect_identical(need("[\"assets/app.js?v=0123\"]"), c("index.html", offline_name, "assets/app.js"))
  for (text in c("[\"assets/none.js\"]", "[7]", "no json")) expect_web_refusal(need(text), "web-inventory-needs", info = text)
})

# --- The address and the folder a person names ------------------------------------------

test_that("the source must be https, or http on this machine only", {
  expect_argument_refusal(cellucid:::.require_source_url("http://example.org"), "argument-web-source-url-plain-http")
  expect_argument_refusal(cellucid:::.require_source_url("https://"), "argument-web-source-url")
  expect_identical(cellucid:::.require_source_url("https://example.org/app/"), "https://example.org/app")
  expect_argument_refusal(cellucid:::.require_source_url("https://user@example.org"), "argument-web-source-url")
  expect_identical(cellucid:::.require_source_url("http://127.0.0.1:4173"), "http://127.0.0.1:4173")
})

test_that("clearing removes the web app's folder, and no person's own is ever taken for one", {
  dir <- viewer_fixture_web_cache()
  resolved <- normalizePath(dir, winslash = "/")
  expect_identical(cellucid_clear_web_cache(dir), resolved)
  expect_false(dir.exists(dir))
  for (own in c("~", dirname(path.expand("~")), getwd(), ".", "..", "/")) {
    expect_argument_refusal(cellucid_clear_web_cache(own), "argument-cache-dir", info = own)
    expect_argument_refusal(cellucid:::.require_web_cache_dir(own, "web_cache_dir"), "argument-cache-dir", info = own)
  }
  skip_on_os("windows")
  data <- folder_of(list(`keep.txt` = "a person's own"))
  link <- tempfile()
  file.symlink(data, link)
  expect_web_refusal(cellucid_clear_web_cache(link), "web-cache-link")
  expect_web_refusal(cellucid_clear_web_cache(paste0(link, "/")), "web-cache-link")
  expect_true(file.exists(file.path(data, "keep.txt")))
})
