# A test tells a refusal apart by its code, never by the words of its message.
#
# A check that matches a refusal's message (expect_error(x, "words")) breaks
# whenever the wording improves, and passes when another refusal happens to
# share the phrase: the check cannot say which rule refused. A refusal of the
# package's own rules is a condition whose `code` names the rule
# (cellucid_protocol_error, cellucid_action_refused,
# cellucid_action_argument_error, cellucid_argument_error,
# cellucid_viewer_error, cellucid_viewer_unavailable, cellucid_agents_folder,
# cellucid_agent_tools, cellucid_web_cache_error, cellucid_session_error,
# cellucid_history_model_error, cellucid_round_trip_error,
# cellucid_data_mapping_error, cellucid_codec_error, cellucid_native_error,
# cellucid_subsample_error), and its test asserts the code
# (the expect_*_refusal() checks of helper-refusals.R); the words a person
# reads are checked once, where they are written.
#
# refusal_phrase_checks() (helper-refusals.R) finds every such check in this
# package's tests, one that names neither a class nor a code included: no file
# holds one, and there is no list of exceptions. cellucid-python's
# test_refusal_codes_contract.py and the web app's
# tests/refusal-codes-contract.test.mjs hold the same rule.

test_that("no test tells a refusal apart by the words of its message", {
  folder <- file.path(cellucid_repository_root(), "tests", "testthat")
  files <- setdiff(list.files(folder, pattern = "[.][Rr]$"), "test-refusal-codes.R")
  found <- unlist(lapply(files, function(file) {
    vapply(refusal_phrase_checks(file.path(folder, file)), function(check) paste0(file, ":", check$line, " ", substr(check$words, 1L, 60L)), "")
  }))
  expect_identical(as.character(found), character(), info = "Give the refusal a code and check it (the expect_*_refusal() checks of helper-refusals.R).")
})

test_that("the scan finds every form of a check by a phrase and passes a check by code or class", {
  lines <- function(source) {
    file <- tempfile(fileext = ".R")
    on.exit(unlink(file))
    writeLines(source, file)
    vapply(refusal_phrase_checks(file), function(check) check$line, 0L)
  }
  expect_identical(lines('expect_error(run(), "must be a boolean")'), 1L)
  expect_identical(lines('expect_warning(run(), regexp = "no longer read")'), 1L)
  expect_identical(lines('testthat::expect_condition(\n  run(),\n  "is not open"\n)'), 1L)
  expect_identical(lines('expect_error(run(), "read-only", class = "cellucid_protocol_error")'), 1L)
  expect_identical(lines('expect_error(run(), class = "cellucid_protocol_error")'), integer())
  expect_identical(lines('expect_protocol_refusal(run(), "protocol-json")'), integer())
  expect_identical(lines('expect_error(run(), "TOO_LARGE")'), 1L)
  expect_identical(lines('# expect_error(run(), "must be a boolean")'), integer())
  # Words held in a variable, and a check any error at all passes.
  expect_identical(lines('expect_error(run(), pattern)'), 1L)
  expect_identical(lines('expect_error(run())'), 1L)
  # A warning's own check may follow it (conditionMessage()).
  expect_identical(lines('expect_warning(run())'), integer())
})

test_that("the error classes a help page names are those its functions raise", {
  pages <- list.files(file.path(cellucid_repository_root(), "man"), pattern = "[.]Rd$", full.names = TRUE)
  texts <- vapply(pages, function(page) paste(readLines(page, warn = FALSE, encoding = "UTF-8"), collapse = "\n"), "")
  names(texts) <- sub("[.]Rd$", "", basename(pages))
  matches <- function(text, pattern) unique(regmatches(text, gregexpr(pattern, text, perl = TRUE))[[1L]])
  classes_on <- function(page) matches(texts[[page]], "(?<=code\\{)cellucid_[a-z_]+(_error|_refused)(?=\\})")
  # A class a page names is one that something its functions call raises.
  space <- asNamespace("cellucid")
  functions <- Filter(is.function, mget(ls(space, all.names = TRUE), envir = space))
  calls <- lapply(functions, function(each) intersect(all.names(body(each)), names(functions)))
  texts_in <- function(code) if (is.character(code)) code else if (is.call(code)) unlist(lapply(as.list(code)[-1L], function(part) if (!missing(part)) texts_in(part)))
  raised <- lapply(functions, function(each) grep("^cellucid_[a-z_]+(_error|_refused)$", texts_in(body(each)), value = TRUE))
  for (page in names(texts)[vapply(names(texts), function(page) length(classes_on(page)) > 0L, TRUE)]) {
    reached <- character()
    at <- intersect(matches(texts[[page]], "(?<=alias\\{)[^}]+"), names(functions))
    while (length(at) > 0L) {
      reached <- c(reached, at)
      at <- setdiff(unlist(calls[at]), reached)
    }
    expect_identical(setdiff(classes_on(page), unlist(raised[reached])), character(), info = page)
  }
  # What a person meets is on the page: one refusal of each class these three raise.
  prepare <- function(...) do.call(cellucid_prepare, utils::modifyList(prepare_fixture(file.path(tempfile(), "x.zarr")), list(...)))
  cells <- data.frame(kind = "a")
  refusals <- list(
    cellucid_prepare = list(function() prepare(var_gene_id_column = "nope"), function() prepare(priority_seed = -1)),
    cellucid_view = list(function() cellucid_serve(1), function() cellucid_serve(prepare(), port = -1),
                         function() cellucid_serve(prepare(), web_cache_dir = tempfile(), web_source_url = "http://127.0.0.1:1", quiet = TRUE)),
    cellucid_apply_session = list(function() cellucid_apply_session(cells, golden(), step = 3),
                                  function() cellucid_apply_session(cells, tempfile()),
                                  function() cellucid_apply_session(cells, golden(), step = "none"),
                                  function() cellucid_apply_session(cells, golden(), dataset_id = "a/b"))
  )
  for (page in names(refusals)) {
    for (refused in refusals[[page]]) {
      condition <- tryCatch(suppressMessages(refused()), error = identity)
      expect_true(class(condition)[[1L]] %in% classes_on(page), info = paste0(page, ": ", conditionMessage(condition)))
    }
  }
})

test_that("every code this package names is the web app's or one of the packages' own", {
  # A code of the packages' rules, by the family it starts with, and the web
  # app's modules that hold the rules it shares with the packages (assets/js/;
  # the viewer protocol's codes are in its document), as
  # test_refusal_codes_contract.py reads them.
  pattern <- paste0("^((action|agent|apply|argument|browser|bundle|cell-order|cell-set|cells|copy|file|folder|gmt|gzip|highlights|history|host|no-such",
                    "|mapping|object|protocol|pull|push|session|stored-cell-set|subsample|subset|value|varint|viewer|web|write|zarr)-[a-z0-9]+(-[a-z0-9]+)*",
                    "|record-(keys|type))$")
  web_sources <- c("app/session", "app/history", "app/actions/refusal-codes.js", "app/compute/pushes.js", "app/state/domains/highlights.js",
                   "data/subsample.js", "data/cell-identity.js", "data/cell-set.js", "data/data-mapping.js", "data/data-source.js", "data/viewer-host-source.js",
                   "data/anndata/dataframe.js", "data/anndata/subsample-plan.js",
                   "formats/zarr/codecs/vlen.js", "utils/exact-record.js")
  quoted <- function(file, quote) {
    lines <- readLines(file, warn = FALSE)
    codes <- gsub(quote, "", unlist(regmatches(lines, gregexpr(paste0(quote, "[a-z0-9]+(-[a-z0-9]+)+", quote), lines))), fixed = TRUE)
    codes[grepl(pattern, codes)]
  }
  web <- unique(c(unlist(cellucid_read_fixture("viewer_protocol.json")$refusalCodes), unlist(lapply(web_sources, function(source) {
    path <- cellucid_sibling_file("cellucid", "assets", "js", source)
    files <- if (endsWith(source, ".js")) path else list.files(path, pattern = "[.]js$", recursive = TRUE, full.names = TRUE)
    lapply(files, quoted, quote = "'")
  }))))
  entries <- cellucid_read_fixture("refusal_codes.json")$codes
  own <- vapply(entries, function(entry) entry$code, "")
  expect_identical(own, sort(unique(own), method = "radix"))
  # A rule the web app holds has the web app's code.
  expect_identical(intersect(web, own), character())
  root <- cellucid_repository_root()
  strings <- function(file) {
    tokens <- utils::getParseData(parse(file, keep.source = TRUE))
    text <- tokens$text[tokens$token == "STR_CONST"]
    text <- substring(text, 2L, nchar(text) - 1L)
    text[grepl(pattern, text)]
  }
  # The package's R strings, and the codes its C code raises (cellucid_refuse()).
  named <- unique(c(unlist(lapply(list.files(file.path(root, "R"), pattern = "[.]R$", full.names = TRUE), strings)),
                    unlist(lapply(list.files(file.path(root, "src"), pattern = "[.]c$", full.names = TRUE), quoted, quote = "\""))))
  expect_identical(sort(setdiff(named, c(web, own)), method = "radix"), character())
  checked_here <- own[vapply(entries, function(entry) "r" %in% unlist(entry$checkedBy), TRUE)]
  expect_identical(sort(intersect(named, own), method = "radix"), checked_here)
  expect_shared_file("tests/testthat/fixtures/refusal_codes.json", "tests/fixtures/refusal_codes.json", repository = "cellucid-python")
})
