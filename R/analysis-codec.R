# An analysis result as the web app keeps one in a session, decoded: the
# payload of an analysis result envelope ({kind, version, payload,
# provenance}) is written by the web app's
# app/analysis/shared/analysis-result-codec.js as tagged nodes, and this is
# its decoder (cellucid-python's anndata_session/_analysis_codec.py is the
# other). tests/testthat/fixtures/analysis_codec.json, written by the web
# repository, holds values with what the encoder makes of them; the tests
# decode each and compare.
#
# A node is one of:
#
# - null, a boolean, a string or a finite number: itself (NULL, TRUE, ...);
# - {$: "number", value: "NaN" | "Infinity" | "-Infinity" | "-0"};
# - {$: "undefined"}: .codec_undefined, apart from NULL (null);
# - {$: "typed", type, values}: a typed array, as the session holds one (an
#   R vector whose attribute "cellucid_array" names its JavaScript type); an
#   Int8Array or Int16Array is carried as an Int32Array, a
#   Uint8ClampedArray as a Uint8Array, each checked against its range;
# - {$: "numbers" | "counts", values}: an array of numbers, a double vector;
# - {$: "labels", labels, codes}: an array of repeated strings, a character
#   vector;
# - {$: "records", length, keys, present, columns}: an array of records kept
#   by column, a list of named lists, each with the keys it has;
# - {$: "array", items}: any other array, a list;
# - {$: "object", keys, values, nullPrototype}: a named list, in key order (a
#   null value kept as a NULL entry);
# - {$: "ref", id}: a value met before, counted in the order the encoder met
#   them (objects, arrays and typed arrays; a record of a records list
#   too). R copies values, so a value reached twice is decoded once and
#   placed in both.
#
# A malformed node is refused naming its path, as the web app's decoder
# refuses it.

# What {$: "undefined"} decodes to: a field the result holds with no value,
# which is not null.
.codec_undefined <- structure(list(), class = "cellucid_undefined")

.codec_native_types <- c("Uint8Array", "Uint16Array", "Uint32Array", "Int32Array", "Float32Array", "Float64Array")
# A narrower type carried in a wider one: the type it is carried in and its range.
.codec_widened_types <- list(
  Int8Array = list(carried = "Int32Array", range = c(-128, 127)),
  Int16Array = list(carried = "Int32Array", range = c(-32768, 32767)),
  Uint8ClampedArray = list(carried = "Uint8Array", range = c(0, 255))
)
.codec_special_numbers <- c(`NaN` = NaN, Infinity = Inf, `-Infinity` = -Inf, `-0` = -0)

.codec_fail <- function(code, path, what) .round_trip_refused(code, path, " ", what)

# A value decoded from an analysis result's payload (`encoded`, as the
# session holds it).
.decode_analysis_result <- function(encoded, label = "Analysis result") {
  nodes <- new.env(parent = emptyenv())
  nodes$values <- list()
  nodes$done <- logical()
  reserve <- function() {
    nodes$values[length(nodes$values) + 1L] <- list(NULL)
    nodes$done <- c(nodes$done, FALSE)
    length(nodes$values)
  }
  settle <- function(at, value) {
    nodes$values[at] <- list(value)
    nodes$done[[at]] <- TRUE
    value
  }
  is_tag <- function(node) is.list(node) && !is.null(names(node)) && .is_json_string(node[["$"]])
  require_tag <- function(node, path, keys) {
    if (!setequal(names(node), c("$", keys)) || length(node) != length(keys) + 1L) {
      .codec_fail("apply-result-keys", path, paste0("must hold exactly ", paste(sort(c("$", keys)), collapse = ", ")))
    }
  }
  typed_type <- function(values) attr(values, "cellucid_array", exact = TRUE)

  decode_node <- function(node, path) {
    if (is.null(node) || .is_json_string(node) || (is.logical(node) && length(node) == 1L && !is.na(node))) return(node)
    if (is.numeric(node) && length(node) == 1L && is.null(typed_type(node))) {
      if (!is.finite(node)) .codec_fail("apply-result-number", path, "must be a finite number")
      return(node)
    }
    if (!is_tag(node)) .codec_fail("apply-result-node", path, "must be an encoded result node")
    switch(node[["$"]],
      undefined = {
        require_tag(node, path, character())
        .codec_undefined
      },
      number = {
        require_tag(node, path, "value")
        if (!.is_json_string(node$value) || !node$value %in% names(.codec_special_numbers)) .codec_fail("apply-result-number",
                                                                                                        path, "names an unknown number")
        .codec_special_numbers[[node$value]]
      },
      ref = {
        require_tag(node, path, "id")
        id <- node$id
        if (!.is_json_integer(id) || id < 0 || id >= length(nodes$values)) .codec_fail("apply-result-reference",
                                                                                       path, "refers to a value not yet decoded")
        if (!nodes$done[[id + 1L]]) .codec_fail("apply-result-reference", path, "refers to a value inside itself, which R does not hold")
        nodes$values[[id + 1L]]
      },
      typed = {
        require_tag(node, path, c("type", "values"))
        type <- node$type
        values <- node$values
        if (.is_json_string(type) && type %in% .codec_native_types) {
          if (!identical(typed_type(values), type)) .codec_fail("apply-result-array", path, paste0("values must be a ", type))
          return(settle(reserve(), values))
        }
        widened <- if (.is_json_string(type)) .codec_widened_types[[type]]
        if (is.null(widened)) .codec_fail("apply-result-array-type", path, "names an unknown typed array type")
        if (!identical(typed_type(values), widened$carried)) .codec_fail("apply-result-array", path, paste0("values must be a ", widened$carried))
        if (any(values < widened$range[[1L]] | values > widened$range[[2L]])) .codec_fail("apply-result-array-value",
                                                                                          path, paste0("holds a value outside ", type))
        attr(values, "cellucid_array") <- type
        settle(reserve(), values)
      },
      object = {
        require_tag(node, path, c("keys", "values", "nullPrototype"))
        keys <- node$keys
        values <- node$values
        texts <- is.list(keys) && all(vapply(keys, .is_json_string, logical(1L)))
        if (!texts || !is.list(values) || !is.null(names(keys)) || !is.null(names(values)) || length(keys) != length(values) ||
            anyDuplicated(unlist(keys)) > 0L || !(is.logical(node$nullPrototype) && length(node$nullPrototype) == 1L && !is.na(node$nullPrototype))) {
          .codec_fail("apply-result-keys", path, "must list distinct string keys and one value per key")
        }
        at <- reserve()
        out <- structure(list(), names = character())
        for (index in seq_along(keys)) {
          key <- keys[[index]]
          out[key] <- list(decode_node(values[[index]], paste0(path, ".", key)))
        }
        settle(at, out)
      },
      {
        at <- reserve()
        settle(at, decode_list(node, path))
      }
    )
  }

  # The elements of a list node. A list that is itself a node was reserved by
  # the caller; a column of records is not a node.
  decode_list <- function(node, path) {
    if (!is_tag(node)) .codec_fail("apply-result-node", path, "must be an encoded list")
    switch(node[["$"]],
      numbers = {
        require_tag(node, path, "values")
        if (!identical(typed_type(node$values), "Float64Array")) .codec_fail("apply-result-array", path, "values must be a Float64Array")
        as.double(node$values)
      },
      counts = {
        require_tag(node, path, "values")
        if (!identical(typed_type(node$values), "Uint32Array")) .codec_fail("apply-result-array", path, "values must be a Uint32Array")
        as.double(node$values)
      },
      labels = {
        require_tag(node, path, c("labels", "codes"))
        labels <- node$labels
        if (!is.list(labels) || !all(vapply(labels, .is_json_string, logical(1L))) ||
            !typed_type(node$codes) %in% c("Uint8Array", "Uint16Array", "Uint32Array")) {
          .codec_fail("apply-result-labels", path, "must hold string labels and integer codes")
        }
        labels <- as.character(unlist(labels))
        codes <- as.double(node$codes)
        unknown <- codes[codes >= length(labels)]
        if (length(unknown) > 0L) .codec_fail("apply-result-labels", path, paste0("code ", unknown[[1L]], " has no label"))
        labels[codes + 1]
      },
      records = {
        require_tag(node, path, c("length", "keys", "present", "columns"))
        n <- node$length
        keys <- node$keys
        if (!.is_json_integer(n) || n < 1 || !is.list(keys) || !all(vapply(keys, .is_json_string, logical(1L))) ||
            anyDuplicated(unlist(keys)) > 0L || !is.list(node$present) || length(node$present) != length(keys) ||
            !is.list(node$columns) || length(node$columns) != length(keys)) {
          .codec_fail("apply-result-records", path, "must describe records by keys, presence and columns")
        }
        keys <- as.character(unlist(keys))
        slots <- vapply(seq_len(n), function(index) reserve(), integer(1L))
        columns <- vector("list", length(keys))
        for (k in seq_along(keys)) {
          flags <- node$present[[k]]
          if (!is.null(flags) && !(identical(typed_type(flags), "Uint8Array") && length(flags) == n)) {
            .codec_fail("apply-result-records", paste0(path, ".", keys[[k]]), "presence must be null or one Uint8Array flag per record")
          }
          if (!is.null(flags) && any(!flags %in% c(0L, 1L))) .codec_fail("apply-result-records",
                                                                         paste0(path, ".", keys[[k]]), "presence flags must be 0 or 1")
          values <- decode_list(node$columns[[k]], paste0(path, "[*].", keys[[k]]))
          expected <- if (is.null(flags)) n else sum(flags == 1L)
          if (length(values) != expected) {
            .codec_fail("apply-result-records",
                        paste0(path, "[*].", keys[[k]]), paste0("holds ", .format_count(length(values)), " ", .plural(length(values), "value"),
                        " for ", .format_count(expected), " ", .plural(expected, "record")))
          }
          columns[[k]] <- list(values = values, flags = flags)
        }
        records <- lapply(seq_len(n), function(index) structure(list(), names = character()))
        for (k in seq_along(keys)) {
          flags <- columns[[k]]$flags
          at <- if (is.null(flags)) seq_len(n) else which(flags == 1L)
          values <- columns[[k]]$values
          for (cursor in seq_along(at)) records[[at[[cursor]]]][keys[[k]]] <- list(values[[cursor]])
        }
        for (index in seq_len(n)) settle(slots[[index]], records[[index]])
        records
      },
      array = {
        require_tag(node, path, "items")
        if (!is.list(node$items) || !is.null(names(node$items))) .codec_fail("apply-result-node", path, "items must be an array")
        lapply(seq_along(node$items), function(index) decode_node(node$items[[index]], paste0(path, "[", index - 1L, "]")))
      },
      .codec_fail("apply-result-node", path, paste0("has an unknown tag \"", node[["$"]], "\""))
    )
  }

  decode_node(encoded, label)
}

# The version of every analysis result payload the web app writes today
# (analysis-result-session.js ANALYSIS_RESULT_VERSION).
.analysis_result_version <- 2L
# What a result was computed on, by its fields (result-provenance.js).
.analysis_provenance_keys <- c("arrays", "cells", "code", "dataset", "genesBy", "genesReadFor", "mapping", "options", "pages", "values", "visible")
# Beside them where something the result says was renamed since its run: what
# the run called it. The result itself says the names of the session
# (analysis/shared/result-names.js).
.analysis_provenance_names <- "names"

# Whether a session's result is the record of one the share left out:
# exactly kind, leftOut (TRUE) and provenance.
.analysis_left_out <- function(value) {
  is.list(value) && setequal(names(value), c("kind", "leftOut", "provenance")) && length(value) == 3L &&
    isTRUE(value$leftOut) && .is_json_string(value$kind)
}

# The decoded payload of a result envelope of `kind`, refused when it is not
# one this version reads (analysis-result-session.js readResultEnvelope).
.read_result_envelope <- function(envelope, kind) {
  if (!is.list(envelope) || !setequal(names(envelope), c("kind", "version", "payload", "provenance")) || length(envelope) != 4L) {
    .round_trip_refused("apply-result-keys", "A ", kind, " result must hold exactly kind, version, payload and provenance")
  }
  if (!is.list(envelope$provenance) || !setequal(setdiff(names(envelope$provenance), .analysis_provenance_names), .analysis_provenance_keys)) {
    .round_trip_refused("apply-result-keys", "A ", kind, " result's provenance must hold exactly ", paste(.analysis_provenance_keys, collapse = ", "))
  }
  code <- envelope$provenance$code
  if (!.is_json_string(code) || !grepl(.history_fields$AppliedAnalysis[[match("code", .history_field_keys$AppliedAnalysis)]]$spec$pattern, code, perl = TRUE)) {
    .round_trip_refused("apply-result-provenance", "A ", kind, " result's provenance must name the code behind it, each method with its fingerprint")
  }
  if (!is.null(envelope$provenance$names) && !.is_json_object(envelope$provenance$names)) {
    .round_trip_refused("apply-result-provenance", "A ", kind, " result's provenance names must hold what its run called what was renamed since")
  }
  if (!identical(envelope$kind, kind)) .round_trip_refused("apply-result-kind",
                                                           "A ", as.character(envelope$kind)[1L], " result cannot be restored into the ", kind, " analysis")
  if (!.is_json_integer(envelope$version) || envelope$version != .analysis_result_version) {
    .round_trip_refused("apply-result-version",
                        kind, " result version ", format(envelope$version), " is not one this version reads (expected ", .analysis_result_version, ")")
  }
  .decode_analysis_result(envelope$payload, paste(kind, "result"))
}
