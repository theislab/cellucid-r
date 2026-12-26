# The shared data-mapping conformance fixture, run against this package.
#
# tests/testthat/fixtures/data_mapping_conformance.json is a byte-identical
# copy of the web app's tests/fixtures/data-mapping-conformance.json (its
# home), which cellucid-python also carries; each package's test compares its
# copy with the web repository's file.
#
# A writer applies four of its rules: making gene names unique
# (makeUniqueNames), the one-line note that reports what that changed
# (uniqueNamesNote), the vector-field key rule (vectorFieldKeys), by which
# cellucid_prepare() names each vector field '<field>_<basis>' and checks that
# the viewer reads it back as that field on 'X_<basis>' (in its modality's
# namespace), and the default neighbor graph (defaultGraph), by which it
# chooses the graph it writes. A session file is checked by DataMapping
# validation (dataMapping), the facts of a valid mapping (mappingReport) and
# the check of a mapping's modality (mappingModality); the slots a store opens
# with (embeddingSlots) and the default modality (defaultModality) are the
# reader's rules cellucid_view() follows. All of these are run here case for
# case. The other sections hold rules this package has no counterpart for: the
# best-guess embedding and expression choices, the representations enabled
# when a file opens, the default vector bindings and what obsm holds when none
# of it is an embedding (noEmbeddingDetail) are what a reader does with an
# AnnData or MuData file; and
# embeddingColumns and canonicalEmbeddingId describe the
# 0-based, typed column selection of cellucid-python's guessing API.
# cellucid_prepare() takes caller-named embedding ids and 1-based columns
# instead.

test_that("the conformance fixture is the web app's, byte for byte", {
  expect_shared_file("tests/testthat/fixtures/data_mapping_conformance.json", "tests/fixtures/data-mapping-conformance.json")
})

test_that("the conformance fixture has the sections this suite runs", {
  fixture <- cellucid_read_fixture("data_mapping_conformance.json")
  expect_identical(fixture$version, 11L)
  expect_identical(
    names(fixture),
    c(
      "_about", "version", "makeUniqueNames", "uniqueNamesNote",
      "bestGuessTier", "embeddingSlots", "enabledEmbeddings",
      "embeddingColumns", "canonicalEmbeddingId", "defaultExpression",
      "vectorFieldKeys", "defaultVectorBindings", "noEmbeddingDetail",
      "dataMapping", "mappingReport", "defaultModality", "mappingModality", "defaultGraph"
    )
  )
})

test_that("make-unique matches every case of the shared conformance fixture", {
  fixture <- cellucid_read_fixture("data_mapping_conformance.json")
  for (case in fixture$makeUniqueNames) {
    index <- if (is.null(case$index)) {
      NULL
    } else {
      vapply(case$index, function(value) if (is.null(value)) NA_character_ else value, character(1))
    }
    run <- function() {
      cellucid:::.make_unique_names(case$names, index = index, join = case$join)
    }
    if (!is.null(case$expected$error)) {
      condition <- tryCatch(run(), cellucid_data_mapping_error = identity)
      expect_s3_class(condition, "cellucid_data_mapping_error")
      expect_identical(condition$code, case$expected$error, info = case$name)
      next
    }
    result <- run()
    expect_identical(result$names, as.character(unlist(case$expected$names)), info = case$name)
    expect_identical(anyDuplicated(result$names), 0L, info = case$name)
    expect_identical(
      lapply(result$renamed, as.character),
      lapply(case$expected$renamed, function(pair) as.character(unlist(pair))),
      info = case$name
    )
    expect_identical(
      as.integer(result$filled_from_index),
      as.integer(case$expected$filledFromIndex),
      info = case$name
    )
  }
})

test_that("the make-unique note matches the shared conformance fixture word for word", {
  fixture <- cellucid_read_fixture("data_mapping_conformance.json")
  for (case in fixture$uniqueNamesNote) {
    renamed <- lapply(case$renamed, function(pair) as.character(unlist(pair)))
    note <- cellucid:::.unique_names_note(case$filledFromIndex, renamed, case$source)
    if (is.null(case$expected)) {
      expect_null(note)
    } else {
      expect_identical(note, enc2utf8(case$expected))
    }
  }
})

test_that("the vector-field key rule matches every case of the shared conformance fixture", {
  fixture <- cellucid_read_fixture("data_mapping_conformance.json")
  for (case in fixture$vectorFieldKeys) {
    keys <- vapply(case$keys, enc2utf8, character(1))
    found <- list()
    for (key in keys) {
      parsed <- cellucid:::.parse_vector_field_key(key, keys)
      if (!is.null(parsed)) {
        expect_identical(paste0(parsed$field, "_", parsed$basis), key, info = case$name)
        found[[length(found) + 1L]] <- list(
          key = key, field = parsed$field, basis = parsed$basis, embeddingKey = parsed$embedding
        )
      }
    }
    expected <- lapply(case$expected, function(entry) {
      list(
        key = enc2utf8(entry$key), field = enc2utf8(entry$field), basis = enc2utf8(entry$basis),
        embeddingKey = enc2utf8(entry$embeddingKey)
      )
    })
    expect_identical(found, expected, info = case$name)
  }
})

# A mapping as the fixture holds it and as .validate_data_mapping() returns
# it, in one form: every embedding reference's columns an integer vector.
comparable_mapping <- function(value) {
  if (!is.list(value)) return(value)
  out <- lapply(seq_along(value), function(index) {
    key <- names(value)[[index]]
    item <- value[[index]]
    if (identical(key, "columns")) as.integer(unlist(item)) else comparable_mapping(item)
  })
  names(out) <- names(value)
  out
}

test_that("data mapping validation matches every case of the shared conformance fixture", {
  # The rule a session file's mapping is checked by (R/session-file.R).
  fixture <- cellucid_read_fixture("data_mapping_conformance.json")
  expect_gt(length(fixture$dataMapping), 0L)
  for (case in fixture$dataMapping) {
    if (!is.null(case$expected$error)) {
      condition <- tryCatch(cellucid:::.validate_data_mapping(case$value), cellucid_data_mapping_error = identity)
      expect_s3_class(condition, "cellucid_data_mapping_error")
      expect_identical(condition$code, case$expected$error, info = case$name)
      next
    }
    canonical <- cellucid:::.validate_data_mapping(case$value)
    expect_identical(comparable_mapping(canonical), comparable_mapping(case$expected), info = case$name)
    expect_identical(names(canonical), names(case$expected), info = case$name)
  }
})

test_that("the facts of a mapping match every case of the shared conformance fixture", {
  fixture <- cellucid_read_fixture("data_mapping_conformance.json")
  expect_gt(length(fixture$mappingReport), 0L)
  for (case in fixture$mappingReport) {
    expect_identical(cellucid:::.data_mapping_report(case$value), as.character(unlist(case$expected)), info = case$name)
  }
})

test_that("a mapping's modality is checked as every case of the shared conformance fixture", {
  fixture <- cellucid_read_fixture("data_mapping_conformance.json")
  expect_gt(length(fixture$mappingModality), 0L)
  for (case in fixture$mappingModality) {
    modalities <- if (is.null(case$modalities)) NULL else as.character(unlist(case$modalities))
    run <- function() cellucid:::.require_mapping_modality(case$mapping, modalities)
    if (is.null(case$expected)) {
      expect_null(run(), info = case$name)
      next
    }
    condition <- tryCatch(run(), cellucid_data_mapping_error = identity)
    expect_s3_class(condition, "cellucid_data_mapping_error")
    expect_identical(condition$code, case$expected$error, info = case$name)
  }
})

test_that("the default modality matches every case of the shared conformance fixture", {
  # The modality a multimodal dataset opens with; cellucid_prepare() and the
  # viewer apply it to choose the modality the gene arguments describe.
  fixture <- cellucid_read_fixture("data_mapping_conformance.json")
  expect_gt(length(fixture$defaultModality), 0L)
  for (case in fixture$defaultModality) {
    names <- as.character(unlist(case$names))
    expect_identical(cellucid:::.default_modality(names), case$expected, info = paste(names, collapse = ","))
  }
})

test_that("the embedding slots match every case of the shared conformance fixture", {
  # Every width alike: the default rule's slots, then each empty width's
  # best-ranked array (guessed); a wide array in 2d only when none is filled.
  fixture <- cellucid_read_fixture("data_mapping_conformance.json")
  expect_gt(length(fixture$embeddingSlots), 0L)
  for (case in fixture$embeddingSlots) {
    widths <- vapply(case$obsm, function(entry) {
      if (isTRUE(entry$usable) && !is.null(entry$width)) as.integer(entry$width) else NA_integer_
    }, integer(1L))
    names(widths) <- vapply(case$obsm, function(entry) entry$key, character(1L))
    failures <- case$loadFailures
    resolved <- cellucid:::.resolve_embedding_slots(
      widths, case$latentKey, case$modality,
      load_check = function(key, columns) failures[[key]]
    )
    as_ref <- function(ref) if (is.null(ref)) NULL else list(key = ref$key, columns = as.integer(unlist(ref$columns)))
    expected_slots <- lapply(c(`1d` = "1d", `2d` = "2d", `3d` = "3d"), function(slot) as_ref(case$expected$slots[[slot]]))
    expect_identical(lapply(resolved$slots, as_ref), expected_slots, info = case$name)
    expect_identical(resolved$guessed, as.character(unlist(case$expected$guessed)), info = case$name)
    expect_identical(
      lapply(resolved$rejected, function(pair) as.character(unlist(pair))),
      lapply(case$expected$rejected, function(pair) as.character(unlist(pair))),
      info = case$name
    )
  }
})

test_that("the default neighbor graph matches every case of the shared conformance fixture", {
  # cellucid_prepare() writes the graph this rule chooses (Seurat graphs, SCE
  # colPairs) as obsp['connectivities'], the one the viewer opens with.
  fixture <- cellucid_read_fixture("data_mapping_conformance.json")
  expect_gt(length(fixture$defaultGraph), 0L)
  for (case in fixture$defaultGraph) {
    keys <- as.character(unlist(case$keys))
    candidates <- cellucid:::.graph_candidates(keys, case$modality)
    expect_identical(if (length(candidates) > 0L) candidates[[1L]], case$expected, info = case$name)
  }
})

test_that("a self-loop is no edge: a graph given with a unit diagonal (Seurat SNN) is kept without it", {
  # The web app and cellucid-python leave the diagonal out the same way.
  ring <- Matrix::sparseMatrix(i = c(1:5, 2:6), j = c(2:6, 1:5), x = 0.5, dims = c(6L, 6L))
  graph <- cellucid:::.resolve_connectivities(ring + Matrix::Diagonal(6), 6L)
  expect_identical(sum(Matrix::diag(graph)), 0)
  expect_identical(as.matrix(graph), as.matrix(methods::as(ring, "generalMatrix")))
  expect_argument_refusal(
    cellucid:::.resolve_connectivities(Matrix::sparseMatrix(i = 1, j = 2, x = 1, dims = c(2L, 2L)), 2L),
    "argument-connectivities-symmetric"
  )
})
