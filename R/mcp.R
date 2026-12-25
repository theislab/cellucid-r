# cellucid_mcp(): a local MCP server that lets an agent app on this computer
# -- Claude Code, Claude Desktop, Cursor -- work in a Cellucid viewer. The
# help page is hand-written: man/cellucid_mcp.Rd.
#
# It speaks MCP (JSON-RPC 2.0, one message per line) on this process's
# standard input and output and drives a viewer the Cellucid R or Python
# package serves on this computer, with no relay and no deployed site in
# between: cellucid_mcp(open = <file>) serves the file and opens its viewer
# itself, and stops it when the app ends the server; cellucid_mcp() drives a
# viewer opened elsewhere (cellucid_view() in an R session, show_anndata() in
# Python), found among those published on this computer (R/agent-link.R).
# Starting it turns agent access on: it makes the agents folder, the one
# place viewers publish to, which no viewer makes.
#
# The protocol is written here, the part this server needs, as cellucid-python
# writes it (cellucid/_mcp_wire.py): the tools are the web app's own --
# generated into inst/mcp_tools.json, and listed by the open page itself, the
# same whatever the person's settings -- and every call is run by the page
# (the mcptools package on CRAN serves R functions as tools defined in R).
# Two kinds of app are served: after a handshake (initialize,
# notifications/initialized), and per request (the protocol's version and the
# client's capabilities in each request's _meta, server/discover), whose
# results say resultType "complete" and carry the server's info. Both have
# ping, tools/list, tools/call and notifications/cancelled, and the server's
# own elicitation/create and notifications/progress. No request of a server's
# reaches a per-request client during a call: the call is answered with the
# person's question (resultType "input_required"), and the client sends it
# again with their answer. Which versions, names, codes and sentences: the one
# list all of Cellucid's servers read (.mcp_protocol).
#
# R runs one thread: standard input is read without blocking (src/stdio.c:
# poll() on Linux and macOS, PeekNamedPipe() for an app's pipe on Windows)
# while R's event loop runs the viewer this process serves (its httpuv
# server, the page's channel) and the requests to viewers of other processes
# (curl's multi interface), so a call waiting for the person never stops the
# server from reading the app's next message: an answer to its question, a
# cancellation, another call. Nothing but protocol messages reaches standard
# output: R's own output is sunk to standard error while the server runs, and
# the messages are written past it, by the output's descriptor.

.mcp_tools_schema <- 1L
# How long a page may take to list its tools.
.mcp_list_seconds <- 30

# What this server, cellucid-python's and the web relay say alike -- the
# protocol versions, the names in a message, the error codes and their
# sentences, the question's form -- is written once in the web app
# (mcp-protocol.js) and read from mcp_tools.json.
.mcp_protocol <- function() .mcp_tools_document()$protocol
.mcp_versions <- function(kinds) unlist(.mcp_protocol()$versions[kinds], use.names = FALSE)
# Of the initialize handshake, the newest first: the answer to an app that asks for another.
.mcp_handshake_versions <- function() .mcp_versions(c("handshake", "handshakeOverStdio"))
.mcp_every_version <- function() c(.mcp_versions("perRequest"), .mcp_handshake_versions())
.mcp_told <- function(sentence, ...) .agent_sentence(.mcp_protocol()$sentences[[sentence]], ...)

# What a call is answered with when no viewer can take it, and when the
# viewer `viewer =` names is not found (the shared fixture's sentences).
.mcp_no_viewer <- paste0(
  "No Cellucid viewer is open on this computer. Ask the person to open their dataset in a viewer ",
  "(\"cellucid mcp --open FILE\", or \"cellucid serve FILE\"; cellucid.show_anndata(...) in Python; ",
  "cellucid::cellucid_view(...) in R), ",
  "then try again (a viewer opened before this server first started on this computer must be opened again); ",
  "cellucid_status says which viewers are found."
)
.mcp_not_found <- "No Cellucid viewer on this computer is {choice}. cellucid_status lists the viewers found."

# The answer to a call sent back with a question's answer when no such question is open.
.mcp_question_gone <- "The question this answers is not open any more, so nothing was done. Call the tool again."

.mcp_cache <- new.env(parent = emptyenv())

# The generated document missing, of another schema or made from another
# catalog, by the rule `code` names (cellucid-python's McpToolsDocumentError).
.agent_tools_error <- function(code, ...) {
  stop(.coded_error("cellucid_agent_tools", code, ...))
}

# The generated document (inst/mcp_tools.json, the web connector's tool list
# for this package's own action catalog, written by the web repository's
# scripts/generate-action-catalog.mjs): the tools, the instructions, the
# status tool and the app names, checked against the catalog it was made
# from; each tool's JSON text kept.
.mcp_tools_document <- function() {
  document <- .mcp_cache$document
  if (!is.null(document)) return(document)
  path <- system.file("mcp_tools.json", package = "cellucid")
  catalog <- system.file("action_catalog.json", package = "cellucid")
  if (!nzchar(path) || !nzchar(catalog)) {
    .agent_tools_error("agent-tools-missing", "This Cellucid installation lacks its agent tools: inst/mcp_tools.json or inst/action_catalog.json is missing.")
  }
  document <- jsonlite::parse_json(.utf8_text(readBin(path, "raw", file.size(path))), simplifyVector = FALSE)
  if (!is.list(document) || !identical(document[["schema"]], .mcp_tools_schema)) {
    .agent_tools_error("agent-tools-schema", "mcp_tools.json is not of the schema this Cellucid reads")
  }
  if (!identical(document[["catalogDigest"]], .native_sha256(readBin(catalog, "raw", file.size(catalog))))) {
    .agent_tools_error("agent-tools-catalog", "mcp_tools.json was made from another action catalog than this Cellucid's: reinstall the package")
  }
  # The tools this package answers itself, in every list; the ones that open
  # files and windows (localTools) are cellucid-python's.
  document$own_json <- c(.js_json(document$guideTool), .js_json(document$statusTool))
  document$find_json <- vapply(document$findTools, .js_json, "", USE.NAMES = FALSE)
  .mcp_cache$document <- document
  document
}

# Text on one line: runs of white space as one space, none at either end.
.mcp_one_line <- function(text) {
  text <- gsub("(*UCP)^\\s+|\\s+$", "", enc2utf8(text), perl = TRUE)
  gsub("(*UCP)\\s+", " ", text, perl = TRUE)
}

# The agent an app's clientInfo names, as the viewer shows it: its title when
# it gives one, else the name Cellucid knows it by (claude-code is Claude
# Code), else its name as given, else "Local agent". On one line, whole.
.mcp_agent_name <- function(name, title = NULL) {
  document <- .mcp_tools_document()
  known <- if (.is_single_text(name) && nzchar(name)) document$agentNames[[name]]
  for (candidate in list(title, known, name)) {
    if (.is_single_text(candidate)) {
      text <- .mcp_one_line(candidate)
      if (nzchar(text)) return(text)
    }
  }
  document$agentFallback
}

# JSON as a result's data, as the Cellucid tab writes every result
# (relay-protocol.js resultDataText): between the data tags of mcp_tools.json
# (resultData$tags), every "<" written as the six characters \u003c, so a
# name written by others in it is data an agent never takes for instructions
# and nothing in it can close the tags.
.mcp_result_data <- function(json) {
  tags <- .mcp_tools_document()$resultData$tags
  paste0(tags$open, gsub("<", "\\u003c", enc2utf8(json), fixed = TRUE), tags$close)
}

# A name written by others marked as data where the sentence is built, as the
# tab marks every name it quotes (targets/names.js quoteName): the data tags
# around the name as one JSON string, every "<" in it written \u003c, so no
# name can end its quotes, its line or its mark.
.mcp_quote_name <- function(name) {
  tags <- .mcp_tools_document()$resultData$tags
  paste0(tags$open, gsub("<", "\\u003c", .js_strings(name), fixed = TRUE), tags$close)
}

# A name .mcp_quote_name marked: the tags around one JSON string with no raw
# "<", newline or unescaped quote in it (targets/names.js MARKED_NAME).
.mcp_marked_name <- "<cellucid-data>(\"(?:[^\"\\\\\n<]|\\\\.)*\")</cellucid-data>"

# A sentence of this package's as an agent reads it, as the tab sends its
# refusals (mcp-content.js refusalText): the names in it were marked where it
# was built (.mcp_quote_name); every other "<" is escaped, so nothing else can
# open or close a mark. Nothing is marked here.
.mcp_refusal_text <- function(text) {
  text <- enc2utf8(text)
  escape <- function(part) gsub("<", "\\u003c", part, fixed = TRUE)
  marks <- gregexpr(.mcp_marked_name, text, perl = TRUE)[[1L]]
  if (marks[[1L]] == -1L) return(escape(text))
  sizes <- attr(marks, "match.length")
  out <- character()
  at <- 1L
  for (index in seq_along(marks)) {
    out <- c(out, escape(substr(text, at, marks[[index]] - 1L)), substr(text, marks[[index]], marks[[index]] + sizes[[index]] - 1L))
    at <- marks[[index]] + sizes[[index]]
  }
  paste(c(out, escape(substr(text, at, nchar(text)))), collapse = "")
}

# An agent's tool result; an error is a sentence whose quoted names are marked as data.
.mcp_tool_result <- function(text, error) {
  if (isTRUE(error)) text <- .mcp_refusal_text(text)
  .js_json(list(content = list(list(type = "text", text = text)), isError = error))
}

# =============================================================================
# One agent connection: which viewer it drives, and what it answers
# =============================================================================

# One agent connection (one cellucid_mcp() process and its app). `choice`
# names the viewer to drive among those published on this computer (its
# viewer id, dataset id or dataset name), or NULL for the most recently
# opened one whose page is open (else the most recent); `discover` lists the
# published viewers (tests give their own). With `summaries_only` agents see
# names and summaries only of every dataset it works on: each call says it
# (.mcp_connection), and the page turns its switch on before it runs the call.
.mcp_session <- function(choice = NULL, discover = .agent_discover, tools = NULL, summaries_only = FALSE) {
  session <- new.env(parent = emptyenv())
  # Which tools the app is told of ("all", "short"), or NULL: as it says it finds them.
  session$tools <- tools
  session$summaries_only <- summaries_only
  session$connection_id <- paste0("local-", .random_hex(6L))
  session$client_name <- NULL
  session$agent <- .mcp_tools_document()$agentFallback
  session$opened <- NULL
  session$opening <- NULL
  session$choice <- choice
  session$discover <- discover
  session$link <- NULL
  session$remote_viewer <- NULL
  # Why the agents folder was refused, when it was (its sentence).
  session$folder_error <- NULL
  session$number <- 0L
  session
}

# The app this connection serves (its clientInfo).
.mcp_adopt_client <- function(session, name, title = NULL) {
  client <- if (.is_single_text(name)) .mcp_one_line(name)
  session$client_name <- if (!is.null(client) && nzchar(client)) client
  session$agent <- .mcp_agent_name(name, title)
  invisible(session)
}

# The connection as agent commands carry it ({id, client, summariesOnly}).
.mcp_connection <- function(session) {
  list(id = session$connection_id, client = session$client_name, summariesOnly = session$summaries_only)
}

.mcp_drop_link <- function(session) {
  if (!is.null(session$link) && !identical(session$link, session$opened)) session$link$close()
  session$link <- NULL
  session$remote_viewer <- NULL
  invisible(NULL)
}

# The viewer this process serves itself, once it started (open =); `opening`
# says it is still starting (its file), or why it failed.
.mcp_set_opened <- function(session, link, opening = NULL) {
  session$opened <- link
  session$opening <- opening
  session$link <- link
  invisible(session)
}

.mcp_matches <- function(record, choice) {
  dataset <- record[["dataset"]]
  any(vapply(list(record[["viewer"]], .json_field(dataset, "id"), .json_field(dataset, "name")),
             function(value) identical(value, choice), TRUE))
}

# The newest viewer whose page is open; else the newest.
.mcp_choose <- function(records) {
  if (length(records) == 0L) return(NULL)
  for (record in records) if (isTRUE(.agent_describe_record(record)$connected)) return(record)
  records[[1L]]
}

# The published viewers, or none with the sentence of a refused agents folder
# kept for what the agent reads.
.mcp_discover <- function(session) {
  tryCatch({
    records <- session$discover()
    session$folder_error <- NULL
    records
  }, cellucid_agents_folder = function(error) {
    session$folder_error <- conditionMessage(error)
    list()
  })
}

# The viewer this connection drives now: the one it opened, else one
# published on this computer, found again when the one it had stopped, or,
# when none was named, when its page is not open and another viewer's is (a
# link let go fails its waiting calls with the page-gone sentence).
.mcp_link <- function(session) {
  if (!is.null(session$opened)) return(session$opened)
  current <- session$link
  if (!is.null(current) && is.null(current$stopped()) && (!is.null(session$choice) || isTRUE(current$connected()))) {
    return(current)
  }
  records <- .mcp_discover(session)
  if (!is.null(session$choice)) records <- Filter(function(record) .mcp_matches(record, session$choice), records)
  chosen <- .mcp_choose(records)
  if (is.null(chosen)) {
    .mcp_drop_link(session)
    return(NULL)
  }
  if (identical(session$remote_viewer, chosen[["viewer"]]) && !is.null(session$link)) return(session$link)
  .mcp_drop_link(session)
  link <- .agent_link_of(chosen, session$connection_id)
  session$link <- link
  session$remote_viewer <- chosen[["viewer"]]
  link
}

# `quote`: how the viewer asked for is named (marked as data in a refusal;
# inside the status's data already, quoted as JSON).
.mcp_unavailable_sentence <- function(session, quote = .mcp_quote_name) {
  if (!is.null(session$opening)) return(session$opening)
  if (!is.null(session$folder_error)) return(session$folder_error)
  if (!is.null(session$choice)) return(sub("{choice}", quote(session$choice), .mcp_not_found, fixed = TRUE))
  .mcp_no_viewer
}

# cellucid_status: the viewer driven, every viewer found, and what to tell the person.
.mcp_status <- function(session) {
  link <- .mcp_link(session)
  driven <- if (!is.null(link)) link$describe()
  found <- lapply(.mcp_discover(session), function(record) {
    list(
      viewer = record[["viewer"]], runtime = record[["runtime"]], dataset = record[["dataset"]], url = record[["url"]],
      driven = !is.null(driven) && identical(driven[["viewer"]], record[["viewer"]])
    )
  })
  advice <- if (is.null(driven)) {
    .mcp_unavailable_sentence(session, quote = .js_strings)
  } else if (!isTRUE(driven[["connected"]])) {
    .not_open_sentence(driven)
  }
  list(
    agent = session$agent,
    connected = !is.null(driven) && isTRUE(driven[["connected"]]),
    viewer = driven,
    viewers = found,
    advice = advice
  )
}

.mcp_next_request_id <- function(session) {
  session$number <- session$number + 1L
  paste0(session$connection_id, "-", session$number)
}

# Send one call to the viewer this connection drives; a
# cellucid_viewer_unavailable error with the sentence an agent reads when
# none can take it.
.mcp_start_call <- function(session, request_id, tool, args, listener) {
  link <- .mcp_link(session)
  if (is.null(link)) .viewer_unavailable("agent-viewer-none", .mcp_unavailable_sentence(session))
  link$start_call(request_id, tool, args, session$agent, .mcp_connection(session), listener)
  link
}

# The viewer's tools, handed to `done`: the open page's list, else the
# generated one (the same tools when the page is of this package's Cellucid
# version).
.mcp_page_tools <- function(session, done) {
  generated <- function() done(.mcp_tools_document()$tools)
  link <- .mcp_link(session)
  if (is.null(link) || !isTRUE(link$connected())) return(generated())
  tryCatch(
    link$list_tools(.mcp_connection(session), .mcp_list_seconds, function(kind, value) {
      if (identical(kind, "tools")) done(value) else generated()
    }),
    error = function(error) generated()
  )
  invisible(NULL)
}

# The mark of a tool an agent app shows its model from the start
# (mcp-tools.js ALWAYS_LOAD).
.mcp_always_load <- "anthropic/alwaysLoad"

# The tools an app is told of, handed to `done` as JSON texts: `every` one,
# for an app that finds those it needs by a search of its own; else the
# everyday ones and the two that find and call the others. None depends on the
# person's settings (the page tells the agent those after its tool results),
# and the server never says the list changed: an agent app lists it once, and
# a changed list makes it rewrite its cached prompt.
.mcp_list_tools <- function(session, every, done) {
  document <- .mcp_tools_document()
  .mcp_page_tools(session, function(tools) {
    if (!every) tools <- Filter(function(tool) isTRUE(tool[["_meta"]][[.mcp_always_load]]), tools)
    done(c(vapply(tools, .js_json, "", USE.NAMES = FALSE), if (!every) document$find_json, document$own_json))
  })
}

# --- Finding a tool by what it does (cellucid-python's _agent_find.py and the
# web app's agent/bridge/find-tools.js, held to one table of examples) ---

# How many tools a search answers with, whole: their definitions are what an
# agent reads before it calls one.
.mcp_best <- 5L
# How many more it names, with their titles: a person's word for a thing is
# often not the tool's ("close" a view that is removed), so the tool that fits
# stands below the best, and an agent that does not see it says that there is
# none.
.mcp_more <- 15L
# How many a name there is not is answered with: those its own words fit best.
.mcp_near <- 3L

# The words of a text, in lower case, a plural as its singular.
.mcp_words <- function(text) {
  words <- regmatches(.lower(text), gregexpr("[a-z0-9]+", .lower(text)))[[1L]]
  ifelse(nchar(words) > 3L & endsWith(words, "s"), substr(words, 1L, nchar(words) - 1L), words)
}

# Whether `word` is among `words`, or begins one of them.
.mcp_holds <- function(words, word) word %in% words || (nchar(word) > 3L && any(startsWith(words, word)))

# The tools that fit a request best, the best first: a word counts by how few
# tools have it, and by where (the name, the title, the description).
.mcp_find_tools <- function(tools, request, most = .mcp_best) {
  told <- lapply(tools, function(tool) lapply(tool[c("name", "title", "description")], .mcp_words))
  scores <- numeric(length(tools))
  for (word in unique(.mcp_words(request))) {
    found <- vapply(told, function(texts) {
      if (.mcp_holds(texts$name, word)) 4 else if (.mcp_holds(texts$title, word)) 2 else if (.mcp_holds(texts$description, word)) 1 else 0
    }, 0)
    scores <- scores + found * log((1 + length(tools)) / (1 + sum(found > 0)))
  }
  # Rounded, so that two languages' sums rank alike; the list's order between equals.
  ranked <- order(-round(scores, 6L), seq_along(tools))
  tools[utils::head(ranked[scores[ranked] > 0], most)]
}

# The tools of these names (`found`); for each name there is not, the names
# nearest to it (`near`): an agent that guesses a name is a word away from the
# tool.
.mcp_named_tools <- function(tools, names) {
  known <- vapply(tools, `[[`, "", "name")
  absent <- setdiff(names, known)
  near <- lapply(absent, function(name) lapply(.mcp_find_tools(tools, name, .mcp_near), `[[`, "name"))
  list(found = tools[match(names[names %in% known], known)], near = stats::setNames(near, absent))
}

# cellucid_find_tools: the tools that fit `words` (the best whole, the next by
# name and title), the definitions of `names` (and what is nearest to one there
# is not), or every name; its answer handed to `done`.
.mcp_find_result <- function(session, args, done) {
  words <- .json_field(args, "words")
  names <- .json_field(args, "names")
  if (!is.null(words) && !.is_single_text(words)) return(done(.mcp_tool_result("cellucid_find_tools takes a text as words.", TRUE)))
  if (!is.null(names) && !(is.list(names) && all(vapply(names, .is_single_text, TRUE)))) {
    return(done(.mcp_tool_result("cellucid_find_tools takes a list of tool names as names.", TRUE)))
  }
  .mcp_page_tools(session, function(tools) {
    near <- list()
    more <- list()
    if (length(names) > 0L) {
      named <- .mcp_named_tools(tools, unlist(names))
      found <- named$found
      near <- named$near
      if (length(found) == 0L) {
        nearest <- vapply(near, function(few) if (length(few) > 0L) paste0(" (nearest: ", paste(few, collapse = ", "), ")") else "", "")
        unknown <- paste0(vapply(names(near), .mcp_quote_name, ""), nearest, collapse = ", ")
        return(done(.mcp_tool_result(paste0("No tool is named ", unknown, ". cellucid_find_tools finds tools by words, and lists every name without any."), TRUE)))
      }
    } else if (!is.null(words) && nzchar(words)) {
      ranked <- .mcp_find_tools(tools, words, .mcp_best + .mcp_more)
      found <- utils::head(ranked, .mcp_best)
      more <- utils::tail(ranked, -.mcp_best)
    } else {
      return(done(.mcp_tool_result(.js_json(list(names = lapply(tools, `[[`, "name"))), FALSE)))
    }
    answer <- list(run_with = "cellucid_call", tools = lapply(unname(found), `[`, c("name", "description", "inputSchema")))
    if (length(more) > 0L) answer$more <- stats::setNames(lapply(more, `[[`, "title"), vapply(more, `[[`, "", "name"))
    if (length(near) > 0L) answer$no_such_tool <- near
    done(.mcp_tool_result(.js_json(answer), FALSE))
  })
}

# cellucid_call: the tool it calls and with what (`name`, `args`), or what is
# wrong with the call (`problem`). Arguments given beside `arguments` are
# refused, not dropped: the tool would act on its defaults and not say so.
.mcp_called <- function(args) {
  name <- .json_field(args, "name")
  given <- .json_field(args, "arguments")
  if (!.is_single_text(name) || name %in% c("", "cellucid_call")) {
    return(list(problem = "cellucid_call takes the tool's name as name, as cellucid_find_tools lists it."))
  }
  # An object written as its JSON text.
  if (.is_single_text(given)) given <- tryCatch(jsonlite::parse_json(given, simplifyVector = FALSE), error = function(error) given)
  if (is.null(given) || (is.list(given) && length(given) == 0L)) given <- structure(list(), names = character())
  if (!is.list(given) || is.null(names(given)) || length(setdiff(names(args), c("name", "arguments"))) > 0L) {
    return(list(problem = "cellucid_call takes the tool's arguments as an object: arguments."))
  }
  list(name = name, args = given)
}

.mcp_session_close <- function(session) {
  .mcp_drop_link(session)
  invisible(NULL)
}

# =============================================================================
# The protocol: JSON-RPC 2.0 messages, one per line
# =============================================================================

.mcp_server <- function(session, write) {
  server <- new.env(parent = emptyenv())
  server$session <- session
  server$write <- write
  server$closed <- FALSE
  server$initialized <- FALSE
  server$answered_initialize <- FALSE
  server$protocol <- NULL
  server$elicitation <- FALSE
  server$calls <- new.env(parent = emptyenv())
  server$elicitations <- new.env(parent = emptyenv())
  # The calls whose question a per-request client was handed, by the state it sends back.
  server$handed <- new.env(parent = emptyenv())
  server$out_id <- 0L
  server
}

.mcp_send <- function(server, text) {
  if (server$closed) return(invisible(FALSE))
  sent <- tryCatch(isTRUE(server$write(text)), error = function(error) FALSE)
  # The app closed its end: nothing more can be said.
  if (!sent) server$closed <- TRUE
  invisible(sent)
}

.mcp_server_info <- function() {
  c(.mcp_protocol()$server, list(version = as.character(utils::packageVersion("cellucid"))))
}

.mcp_capabilities <- function() list(tools = .mcp_protocol()$tools)

# A result (its JSON text) as the request's protocol answers it: a
# per-request client's says it is complete and names the server.
.mcp_complete <- function(result, modern, type = "complete") {
  if (!modern) return(result)
  inner <- substr(result, 2L, nchar(result) - 1L)
  meta <- paste0("\"_meta\":", .js_json(structure(list(.mcp_server_info()), names = .mcp_protocol()$meta$server)))
  paste0("{\"resultType\":\"", type, "\",", if (nzchar(inner)) paste0(inner, ","), meta, "}")
}

.mcp_answer <- function(server, id, result, modern = FALSE, type = "complete") {
  .mcp_send(server, paste0("{\"jsonrpc\":\"2.0\",\"id\":", id, ",\"result\":", .mcp_complete(result, modern, type), "}"))
}

.mcp_fail <- function(server, id, code, message, data = NULL) {
  error <- list(code = code, message = message)
  if (!is.null(data)) error$data <- data
  .mcp_send(server, paste0("{\"jsonrpc\":\"2.0\",\"id\":", id %||% "null", ",\"error\":", .js_json(error), "}"))
}

.mcp_refuse <- function(server, id, code, sentence) {
  .mcp_fail(server, id, .mcp_protocol()$errors[[code]], .mcp_told(sentence))
}

.mcp_notify <- function(server, method, params) {
  .mcp_send(server, .js_json(list(jsonrpc = "2.0", method = .mcp_protocol()$methods[[method]], params = params)))
}

# A request that cannot be served: by the protocol's name of the error, with
# its sentence and what is filled into it.
.mcp_failure <- function(code, sentence, ..., data = NULL) {
  error <- structure(class = c("cellucid_mcp_failure", "error", "condition"),
                     list(message = .mcp_told(sentence, ...), code = .mcp_protocol()$errors[[code]], data = data, call = NULL))
  stop(error)
}

# One line from the app.
.mcp_handle_line <- function(server, bytes) {
  if (length(bytes) > 0L && bytes[[length(bytes)]] == as.raw(13L)) bytes <- bytes[-length(bytes)]
  if (length(bytes) == 0L) return(invisible(NULL))
  text <- .utf8_text(bytes)
  if (!is.na(text) && !grepl("\\S", text, perl = TRUE)) return(invisible(NULL))
  message <- if (is.na(text)) NULL else tryCatch(list(value = jsonlite::parse_json(text, simplifyVector = FALSE)),
                                                 error = function(error) NULL)
  if (is.null(message)) return(.mcp_refuse(server, NULL, "parse", "parse"))
  .mcp_handle_message(server, message$value)
}

.mcp_handle_message <- function(server, message) {
  if (!is.list(message) || is.null(names(message))) {
    return(.mcp_refuse(server, NULL, "invalidRequest", "notOneMessage"))
  }
  method <- message[["method"]]
  has_id <- "id" %in% names(message)
  id <- message[["id"]]
  valid_id <- (.is_single_text(id)) || (is.numeric(id) && length(id) == 1L && !is.na(id) && id == floor(id))
  id_text <- if (valid_id) .js_json(id)
  if (!identical(message[["jsonrpc"]], "2.0")) {
    return(.mcp_refuse(server, id_text, "invalidRequest", "notVersion2"))
  }
  if (!.is_single_text(method)) {
    # An answer to a request of this server's (an elicitation).
    if (valid_id && ("result" %in% names(message) || "error" %in% names(message))) {
      return(.mcp_heard_answer(server, id_text, message[["result"]]))
    }
    return(.mcp_refuse(server, id_text, "invalidRequest", "noMethod"))
  }
  if (!has_id) return(.mcp_handle_notification(server, method, message[["params"]]))
  if (!valid_id) return(.mcp_refuse(server, NULL, "invalidRequest", "badId"))
  tryCatch(
    .mcp_handle_request(server, id_text, method, message),
    cellucid_mcp_failure = function(failure) .mcp_fail(server, id_text, failure$code, conditionMessage(failure), failure$data),
    error = function(error) .mcp_fail(server, id_text, .mcp_protocol()$errors$internal, conditionMessage(error))
  )
}

.mcp_handle_notification <- function(server, method, params) {
  methods <- .mcp_protocol()$methods
  if (identical(method, methods$initialized)) {
    server$initialized <- TRUE
  } else if (identical(method, methods$cancelled)) {
    # The app gave up on a call: it is stopped in the viewer (a change rolled
    # back, a question withdrawn), and it is not answered.
    id <- .json_field(params, "requestId")
    if (.is_single_text(id) || (is.numeric(id) && length(id) == 1L && !is.na(id))) .mcp_cancel_call(server, .js_json(id))
  }
  invisible(NULL)
}

# Which protocol a request speaks: the per-request one when its _meta names
# a version, else the handshake's.
.mcp_is_modern <- function(method, params) {
  said <- .mcp_protocol()$meta
  meta <- .json_field(params, "_meta")
  version <- .json_field(meta, said$version)
  if (identical(method, .mcp_protocol()$methods$initialize) || is.null(version)) return(FALSE)
  if (!.is_single_text(version)) .mcp_failure("invalidParams", "noMeta", name = said$version)
  if (!version %in% .mcp_versions("perRequest")) {
    .mcp_failure("unsupportedVersion", "unsupportedVersion", data = list(supported = I(.mcp_every_version()), requested = version))
  }
  capabilities <- .json_field(meta, said$capabilities)
  if (!is.list(capabilities) || is.null(names(capabilities))) .mcp_failure("invalidParams", "noMeta", name = said$capabilities)
  TRUE
}

# Whether an app of these capabilities is asked by a form elicitation: it
# declared elicitation, and not for URLs alone (an empty declaration means
# forms, as before modes).
.mcp_takes_forms <- function(capabilities) {
  elicitation <- .json_field(capabilities, "elicitation")
  !is.null(elicitation) && (!is.null(.json_field(elicitation, "form")) || is.null(.json_field(elicitation, "url")))
}

.mcp_handle_request <- function(server, id, method, message) {
  params <- message[["params"]]
  if (!is.null(params) && !(is.list(params) && !is.null(names(params)))) {
    .mcp_failure("invalidParams", "paramsNotObject")
  }
  modern <- .mcp_is_modern(method, params)
  session <- server$session
  document <- .mcp_tools_document()
  protocol <- document$protocol
  if (modern) {
    # Which app asks, and whether it can ask the person, is in every request.
    meta <- .json_field(params, "_meta")
    info <- .json_field(meta, protocol$meta$client)
    if (!is.null(info)) .mcp_adopt_client(session, .json_field(info, "name"), .json_field(info, "title"))
    server$elicitation <- .mcp_takes_forms(.json_field(meta, protocol$meta$capabilities))
  }
  switch(method,
    initialize = {
      requested <- .json_field(params, "protocolVersion")
      spoken <- .mcp_handshake_versions()
      version <- if (.is_single_text(requested) && requested %in% spoken) requested else spoken[[1L]]
      server$protocol <- version
      server$elicitation <- .mcp_takes_forms(.json_field(params, "capabilities"))
      info <- .json_field(params, "clientInfo")
      .mcp_adopt_client(session, .json_field(info, "name"), .json_field(info, "title"))
      .mcp_answer(server, id, .js_json(list(
        protocolVersion = version, capabilities = .mcp_capabilities(), serverInfo = .mcp_server_info(),
        instructions = document$instructions
      )))
      server$answered_initialize <- TRUE
    },
    ping = .mcp_answer(server, id, "{}", modern),
    `server/discover` = {
      if (!modern) .mcp_failure("methodNotFound", "methodNotFound", method = method)
      .mcp_answer(server, id, .js_json(list(
        supportedVersions = I(.mcp_every_version()), capabilities = .mcp_capabilities(),
        instructions = document$instructions, ttlMs = protocol$keptMs, cacheScope = "public"
      )), modern)
    },
    `tools/list` = {
      # Claude Code says, asking for the list, that it finds tools by a search of its own.
      searches <- !is.null(.json_field(.json_field(params, "_meta"), protocol$meta$searchesTools))
      every <- if (is.null(session$tools)) searches else identical(session$tools, "all")
      .mcp_list_tools(session, every, function(tools) {
        extra <- if (modern) paste0(",\"ttlMs\":", protocol$keptMs, ",\"cacheScope\":\"private\"") else ""
        .mcp_answer(server, id, paste0("{\"tools\":[", paste(tools, collapse = ","), "]", extra, "}"), modern)
      })
    },
    `tools/call` = .mcp_call_tool(server, id, params, modern),
    .mcp_failure("methodNotFound", "methodNotFound", method = method)
  )
  invisible(NULL)
}

# --- A call ---------------------------------------------------------------------

.mcp_call_tool <- function(server, id, params, modern) {
  session <- server$session
  name <- .json_field(params, "name")
  if (!.is_single_text(name)) .mcp_failure("invalidParams", "noTool")
  args <- .json_field(params, "arguments")
  if (is.null(args)) args <- structure(list(), names = character())
  if (!is.list(args) || (length(args) > 0L && is.null(names(args)))) {
    .mcp_failure("invalidParams", "argumentsNotObject")
  }
  if (is.null(names(args))) args <- structure(list(), names = character())
  document <- .mcp_tools_document()
  if (identical(name, document$findTools[[2L]]$name)) {
    # cellucid_call: the tool it names, with the arguments given for it.
    called <- .mcp_called(args)
    if (!is.null(called$problem)) return(.mcp_answer(server, id, .mcp_tool_result(called$problem, TRUE), modern))
    name <- called$name
    args <- called$args
  }
  if (identical(name, document$findTools[[1L]]$name)) {
    return(.mcp_find_result(session, args, function(result) .mcp_answer(server, id, result, modern)))
  }
  if (identical(name, document$guideTool$name)) return(.mcp_answer(server, id, .mcp_tool_result(document$guide, FALSE), modern))
  if (identical(name, document$statusTool$name)) {
    return(.mcp_answer(server, id, .mcp_tool_result(.mcp_result_data(.js_json(.mcp_status(session))), FALSE), modern))
  }
  if (modern && !is.null(.json_field(params, "requestState"))) return(.mcp_answered_call(server, id, params))
  call <- new.env(parent = emptyenv())
  # The request the call is answered to; none while the app holds its question.
  call$id <- id
  call$modern <- modern
  # Its answer, when it came while the app held its question.
  call$outcome <- NULL
  call$progress <- .json_field(.json_field(params, "_meta"), "progressToken")
  call$request_id <- .mcp_next_request_id(session)
  call$asking <- NULL
  call$finished <- FALSE
  call$link <- NULL
  # A call's progress notifications count 1, 2, ... (they must grow).
  call$step <- 0L
  finish <- function(result) {
    if (call$finished) return(invisible(NULL))
    if (is.null(call$id)) {
      call$outcome <- result
      return(invisible(NULL))
    }
    call$finished <- TRUE
    .mcp_forget_call(server, call)
    .mcp_answer(server, call$id, result, modern)
  }
  call$finish <- finish
  # What it is doing or asks, to an app that shows it; none while the app
  # holds its question, as no request waits for it then.
  tell <- function(message) {
    if (is.null(call$progress) || is.null(call$id)) return(invisible(NULL))
    call$step <- call$step + 1L
    .mcp_notify(server, "progress", list(progressToken = call$progress, progress = call$step, message = message))
  }
  listener <- function(kind, data) {
    if (call$finished) return(invisible(NULL))
    switch(kind,
      waiting = tell(data$message),
      asking = {
        message <- data$message
        tell(message)
        if (server$elicitation && modern) {
          .mcp_hand_over(server, call, message)
        } else if (server$elicitation && is.null(call$asking)) {
          .mcp_elicit(server, call, message)
        }
      },
      answered = .mcp_forget_elicitation(server, call),
      result = finish(.js_json(data$result)),
      # The page refused it, or went before it answered: the sentence says which.
      failed = finish(.mcp_tool_result(data$reason, TRUE)),
      stopped = finish(.mcp_tool_result(.agent_sentence(.agent_stopped, reason = data$reason), TRUE))
    )
    invisible(NULL)
  }
  assign(id, call, envir = server$calls)
  call$link <- tryCatch(
    .mcp_start_call(session, call$request_id, name, args, listener),
    error = function(error) {
      finish(.mcp_tool_result(conditionMessage(error), TRUE))
      NULL
    }
  )
  invisible(NULL)
}

# The question's form, as either protocol carries it.
.mcp_question_params <- function(message) {
  question <- .mcp_protocol()$question
  list(message = .agent_sentence(question$alsoInViewer, question = message), requestedSchema = question$schema)
}

# A per-request client's call is answered with the person's question; the
# call itself waits in the viewer until the client sends it again.
.mcp_hand_over <- function(server, call, message) {
  id <- call$id
  if (is.null(id)) return(invisible(NULL))
  state <- .random_hex(16L)
  .mcp_forget_call(server, call)
  call$id <- NULL
  assign(state, call, envir = server$handed)
  request <- list(method = .mcp_protocol()$methods$ask, params = c(list(mode = "form"), .mcp_question_params(message)))
  .mcp_answer(server, id, .js_json(list(
    inputRequests = structure(list(request), names = .mcp_protocol()$question$name), requestState = state
  )), TRUE, "input_required")
}

# The call sent again with the person's answer: Accept allows, Decline
# denies, anything else leaves the viewer's card to answer.
.mcp_answered_call <- function(server, id, params) {
  state <- .json_field(params, "requestState")
  call <- if (.is_single_text(state)) get0(state, envir = server$handed, inherits = FALSE)
  if (is.null(call)) return(.mcp_answer(server, id, .mcp_tool_result(.mcp_question_gone, TRUE), TRUE))
  rm(list = state, envir = server$handed)
  call$id <- id
  call$progress <- .json_field(.json_field(params, "_meta"), "progressToken")
  assign(id, call, envir = server$calls)
  if (!is.null(call$outcome)) return(call$finish(call$outcome))
  .mcp_take_answer(call, .json_field(.json_field(params, "inputResponses"), .mcp_protocol()$question$name))
}

.mcp_take_answer <- function(call, answer) {
  action <- .json_field(answer, "action")
  if (.is_single_text(action) && action %in% c("accept", "decline") && !is.null(call$link)) {
    try(call$link$answer(call$request_id, identical(action, "accept")), silent = TRUE)
  }
  invisible(NULL)
}

.mcp_forget_call <- function(server, call) {
  if (exists(call$id, envir = server$calls, inherits = FALSE)) rm(list = call$id, envir = server$calls)
  .mcp_forget_elicitation(server, call)
}

# The question asked in the app is withdrawn there (the page answered it,
# or the call ended): notifications/cancelled for the elicitation request,
# and its late answer is not heard.
.mcp_forget_elicitation <- function(server, call) {
  asking <- call$asking
  call$asking <- NULL
  if (!is.null(asking) && exists(asking, envir = server$elicitations, inherits = FALSE)) {
    rm(list = asking, envir = server$elicitations)
    .mcp_notify(server, "cancelled", list(requestId = as.integer(asking), reason = .mcp_protocol()$question$withdrawn))
  }
  invisible(NULL)
}

# The person's question, asked in the agent's app too (an MCP form
# elicitation): Accept allows, Decline denies; dismissing it leaves the
# viewer's card to answer. The model never answers it: the app shows it.
.mcp_elicit <- function(server, call, message) {
  server$out_id <- server$out_id + 1L
  id <- .js_json(server$out_id)
  params <- .mcp_question_params(message)
  # Before the version that names the mode, every question is a form.
  if (server$protocol >= .mcp_protocol()$versions$questionNamesMode) params <- c(list(mode = "form"), params)
  call$asking <- id
  assign(id, call, envir = server$elicitations)
  .mcp_send(server, paste0("{\"jsonrpc\":\"2.0\",\"id\":", id, ",\"method\":\"", .mcp_protocol()$methods$ask, "\",\"params\":", .js_json(params), "}"))
}

.mcp_heard_answer <- function(server, id, result) {
  call <- get0(id, envir = server$elicitations, inherits = FALSE)
  if (is.null(call)) return(invisible(NULL))
  rm(list = id, envir = server$elicitations)
  if (call$finished || !identical(call$asking, id)) return(invisible(NULL))
  # Answered in the app: nothing to withdraw.
  call$asking <- NULL
  .mcp_take_answer(call, result)
}

.mcp_cancel_call <- function(server, id) {
  call <- get0(id, envir = server$calls, inherits = FALSE)
  if (is.null(call) || call$finished) return(invisible(NULL))
  call$finished <- TRUE
  .mcp_forget_call(server, call)
  if (!is.null(call$link)) try(call$link$cancel(call$request_id), silent = TRUE)
  invisible(NULL)
}

# =============================================================================
# cellucid_mcp()
# =============================================================================

# Serve `path` in a viewer of this process (open =) and open its page; NULL,
# said to the agent and on standard error, when it cannot open.
.mcp_open_viewer <- function(session, path, port, browser, web_source_url, web_cache_dir) {
  viewer <- tryCatch(
    .start_viewer(
      path.expand(path), list(), label = path, port = port %||% .default_port, port_given = !is.null(port),
      host = .default_host, allowed_hosts = NULL, serve_web_ui = TRUE, web_cache_dir = web_cache_dir,
      web_source_url = web_source_url, cache_bytes = NULL, quiet = FALSE,
      # The viewer says what opened it: this server, which the agent app runs.
      runtime = "r-mcp"
    ),
    error = function(error) error
  )
  if (inherits(viewer, "error")) {
    sentence <- paste0("The Cellucid viewer of ", path, " could not open: ", conditionMessage(viewer))
    .inform(sentence)
    .mcp_set_opened(session, NULL, opening = sentence)
    return(NULL)
  }
  .inform("Cellucid viewer: ", viewer$viewer_url)
  if (browser) {
    opened <- tryCatch({
      utils::browseURL(viewer$viewer_url)
      TRUE
    }, error = function(error) FALSE)
    if (!opened) .inform("Open the address above in a browser: no browser could be opened from here.")
  }
  .mcp_set_opened(session, .local_viewer_link(viewer))
  viewer
}

cellucid_mcp <- function(
    open = NULL,
    viewer = NULL,
    port = NULL,
    browser = TRUE,
    web_source_url = "https://app.cellucid.com",
    web_cache_dir = NULL,
    tools = NULL,
    summaries_only = FALSE
) {
  # Standard output is the protocol's from the first line: what R printed
  # before goes out now, and whatever it prints while the server runs goes to
  # standard error; the messages are written past both, by the output's
  # descriptor.
  flush(stdout())
  sinks <- sink.number()
  sink(stderr())
  on.exit(while (sink.number() > sinks) sink(), add = TRUE)
  if (!is.null(open)) open <- .validate_required_string(open, "open")
  if (!is.null(viewer)) viewer <- .validate_required_string(viewer, "viewer")
  if (!is.null(open) && !is.null(viewer)) .argument_refused("argument-open-or-viewer", "Give open or viewer, not both: open drives the viewer it opens.")
  if (!is.null(port)) port <- .validate_port(port)
  browser <- .validate_flag(browser, "browser")
  if (!is.null(tools) && !identical(tools, "all") && !identical(tools, "short")) {
    .argument_refused("argument-tools", "tools is \"all\", \"short\" or NULL.")
  }
  summaries_only <- .validate_flag(summaries_only, "summaries_only")
  if (isTRUE(.native_stdin_console())) {
    .viewer_refused(
      "viewer-no-pipe",
      "cellucid_mcp() talks to an AI app over a pipe, and this is a console: add it to the app's ",
      "settings (Rscript -e \"cellucid::cellucid_mcp()\"), which starts it."
    )
  }
  .mcp_tools_document()
  # Starting the server is how the person turns agent access on: it makes the
  # agents folder, and viewers publish into it from then on (R/agent-link.R).
  # A folder it cannot make or that is refused is said here, and
  # cellucid_status tells the agent why.
  tryCatch(.agents_private_folder(), error = function(error) .inform("cellucid_mcp(): ", conditionMessage(error)))
  session <- .mcp_session(choice = viewer, tools = tools, summaries_only = summaries_only)
  server <- .mcp_server(session, function(text) .native_stdout_write(charToRaw(paste0(enc2utf8(text), "\n"))))
  served <- NULL
  # Run before the sink is removed: what stopping the viewer prints still
  # goes to standard error.
  on.exit({
    .mcp_session_close(session)
    if (!is.null(served)) try(cellucid_stop(served), silent = TRUE)
  }, add = TRUE, after = FALSE)
  # A viewer to open is opened once the app's handshake is answered (or after
  # two seconds without one): its server, and at first use the web app's
  # download, take a while, and the app waits for its first answer.
  opening <- !is.null(open)
  if (opening) {
    .mcp_set_opened(session, NULL, opening = paste0("The Cellucid viewer of ", open, " is still opening; try again in a moment."))
  } else if (is.null(.mcp_link(session))) {
    .inform("cellucid_mcp(): ", .mcp_status(session)$advice, " The server waits; its tools work once one is open.")
  }
  started <- .agent_clock()
  buffer <- raw(0)
  repeat {
    chunk <- .native_stdin_read(0.02)
    ended <- !is.null(chunk) && length(chunk) == 0L
    if (length(chunk) > 0L) {
      buffer <- c(buffer, chunk)
      while (!server$closed && length(ends <- which(buffer == as.raw(10L))) > 0L) {
        line <- buffer[seq_len(ends[[1L]] - 1L)]
        buffer <- buffer[-seq_len(ends[[1L]])]
        .mcp_handle_line(server, line)
      }
    }
    if (ended) {
      # The input ended: a last line without its newline is read too.
      if (length(buffer) > 0L && !server$closed) .mcp_handle_line(server, buffer)
      break
    }
    if (server$closed) break
    if (opening && (server$answered_initialize || .agent_clock() - started > 2)) {
      opening <- FALSE
      served <- .mcp_open_viewer(session, open, port, browser, web_source_url, web_cache_dir)
    }
    later::run_now(0)
    link <- session$link
    if (!is.null(link)) link$pump()
  }
  invisible(NULL)
}
