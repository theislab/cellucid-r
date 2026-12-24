# Telling a refusal apart by its class and its code (test-refusal-codes.R says
# why): the checks the tests use, and the scan that finds a check by words.

# A check that `object` stops with an error of `class` whose `code` names the
# rule broken; it returns the condition, invisibly, for its other fields.
refusal_check <- function(class) {
  force(class)
  function(object, code, info = NULL) {
    condition <- testthat::expect_error(object, class = class, info = info)
    testthat::expect_identical(condition$code, code, info = info)
    invisible(condition)
  }
}

# What a function was given (cellucid_prepare(), a viewer, any exported one).
expect_argument_refusal <- refusal_check("cellucid_argument_error")
# An action's own argument, before anything is sent (R/actions.R).
expect_action_argument_refusal <- refusal_check("cellucid_action_argument_error")
# A viewer, its server or a request to it in no state to do what is asked.
expect_viewer_refusal <- refusal_check("cellucid_viewer_error")
# A frame or a command of the viewer protocol (the web app's code for the rule).
expect_protocol_refusal <- refusal_check("cellucid_protocol_error")
# The web app's cache (R/web-cache.R): what a source sent, or the cache holds,
# is not the app's build.
expect_web_refusal <- refusal_check("cellucid_web_cache_error")
expect_session_refusal <- refusal_check("cellucid_session_error")
expect_subsample_refusal <- refusal_check("cellucid_subsample_error")
# A file or a folder that could not be written (R/output.R).
expect_write_refusal <- refusal_check("cellucid_write_error")
# A session's own data mapping, in an apply.
expect_mapping_refusal <- refusal_check("cellucid_data_mapping_error")
# A size the C code cannot hold (src/chunks.c): no damage of what it reads.
expect_native_refusal <- refusal_check("cellucid_native_error")
# An apply, a pull or a push.
expect_round_trip_refusal <- refusal_check("cellucid_round_trip_error")

# The checks a test file tells a refusal apart by its words with
# (test-refusal-codes.R): an expect_error(), expect_warning() or
# expect_condition() whose pattern (`regexp`, or the second argument) is a
# string of words, or no literal at all; and an
# expect_error() that names neither a pattern nor a class, which any failure
# passes. Each check: its line and the words.
refusal_phrase_checks <- function(file) {
  tokens <- utils::getParseData(parse(file, keep.source = TRUE))
  calls <- tokens[tokens$token == "SYMBOL_FUNCTION_CALL" &
                    tokens$text %in% c("expect_error", "expect_warning", "expect_condition"), ]
  found <- list()
  for (row in seq_len(nrow(calls))) {
    call_id <- tokens$parent[tokens$id == tokens$parent[tokens$id == calls$id[[row]]]]
    call <- str2lang(utils::getParseText(tokens, call_id))
    arguments <- as.list(call)[-1L]
    named <- if (is.null(names(arguments))) rep("", length(arguments)) else names(arguments)
    pattern <- if ("regexp" %in% named) arguments[["regexp"]] else {
      positional <- arguments[!nzchar(named)]
      if (length(positional) >= 2L) positional[[2L]] else NULL
    }
    by_words <- if (is.character(pattern)) refusal_is_phrase(pattern) else if (is.null(pattern)) {
      calls$text[[row]] == "expect_error" && !"class" %in% named
    } else {
      !"class" %in% named
    }
    if (by_words) {
      found[[length(found) + 1L]] <- list(line = tokens$line1[tokens$id == call_id], words = paste(deparse(pattern), collapse = " "))
    }
  }
  found
}

refusal_is_phrase <- function(pattern) {
  grepl("[A-Za-z]{2,}", gsub("\\\\.", " ", pattern))
}
