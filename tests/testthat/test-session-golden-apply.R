# Session format 5 in R: the golden history applied -- the shared apply plans
# of a sequence of applies on one object (history_golden.expected.json's
# `apply`), case for case cellucid-python's tests/test_sessions.py, and the
# Marker genes and Enrichment results as an object keeps them. Reading the golden fixture and
# every other apply rule are test-sessions.R's; the fixture is
# helper-golden-session.R's.

# The object holds each Marker genes and Enrichment result of the golden's applies as the shared record says (`record(key)` reads one).
expect_golden_analyses <- function(record) {
  for (key in names(golden_expected()$apply$analyses)) {
    expect_equal(record(key), expected_analysis(golden_expected()$apply$analyses[[key]]), tolerance = 0, info = key)
  }
}

# =============================================================================
# Applying the golden fixture: the shared plans
# =============================================================================

test_that("the golden apply sequence leaves the object as the golden says", {
  skip_without_sce()
  session <- golden()
  expected <- golden_expected()
  object <- golden_sce()
  expect_identical(cellucid:::.apply_cell_order_digest(SingleCellExperiment::reducedDim(object, "umap")),
                   expected$dataset$cell_order_digest)
  # Each entry's plan (its step, rows, requirements, var columns, whether it wrote) against the golden's is the
  # round-trip driver's (test-anndata-round-trip.R); here, what the applies leave on a SingleCellExperiment.
  first <- NULL
  for (entry in expected$apply$sequence) {
    plan <- cellucid_apply_session(object, session, history = entry$history, branch = entry$branch, step = entry$step, overwrite = entry$overwrite)
    expect_s3_class(plan, "cellucid_apply_plan")
    expect_identical(names(plan$rows), c("kind", "domain", "name", "column", "from", "cells", "status", "note"))
    # Printed, each row and its whole note, in the width of the screen.
    lines <- utils::capture.output(print(plan))
    printed <- gsub("\\s+", " ", paste(lines, collapse = " "))
    for (row in seq_len(nrow(plan$rows))) {
      expect_match(printed, paste(plan$rows$kind[[row]], plan$rows$name[[row]]), fixed = TRUE)
      if (!is.na(plan$rows$note[[row]])) expect_match(printed, plan$rows$note[[row]], fixed = TRUE)
    }
    expect_true(all(nchar(lines[startsWith(lines, "    ")]) <= max(getOption("width"), 40L)))
    object <- cellucid_apply_plan(plan)
    report <- attr(object, "cellucid_apply_report")
    expect_identical(is.null(report$provenance), !entry$applied)
    # The gene sets' columns of the var the mapping reads (rowData), the web app's and cellucid-python's.
    for (column in entry$var_columns) {
      expect_identical(SummarizedExperiment::rowData(object)[[column$name]], unlist(column$values), info = entry$name)
    }
    if (is.null(first)) first <- report
  }
  provenance <- first$provenance
  expect_identical(as_json_value(provenance[setdiff(names(provenance), c("applied_at", "cellucid_version", "package"))]),
                   expected$apply$provenance)
  expect_identical(provenance$package, "r")
  expect_identical(provenance$cellucid_version, as.character(utils::packageVersion("cellucid")))
  expect_match(provenance$applied_at, "^\\d{4}-\\d{2}-\\d{2}T\\d{2}:\\d{2}:\\d{2}\\.\\d{3}Z$")
  # What the object holds now.
  data <- SummarizedExperiment::colData(object)
  expect_identical(levels(data$cell_type), c("B cell", "T cell", "NK"))
  expect_true("cluster" %in% names(data))
  expect_false("leiden" %in% names(data))
  expect_identical(sum(data$cellucid_highlight__QC__Doublets), length(expected$values$doublets))
  expect_identical(sum(data$cellucid_highlight__Types__cell_type_T_cell), length(expected$values$t_cells))
  expect_type(data$score, "double")
  expect_identical(levels(data[["cell_type (merged)"]]), unlist(expected$values$merged$categories))
  gene_set <- S4Vectors::metadata(object)$cellucid$gene_sets[["T cell markers"]]
  expect_identical(list(gene_set$genes, gene_set$origin), list(c("CD3E", "NKG7"), "session"))
  # The var: the dataset's own column, the gene set's, then the gene columns the branches computed (a table of the genes,
  # a gene trend, is a matrix column of rowData), in the order they were written.
  on_var <- Filter(function(element) element$structure == "varm.table" || startsWith(element$structure, "var."), expected$computed$elements)
  computed_var <- sub("^varm?/", "", names(on_var))
  expect_identical(names(SummarizedExperiment::rowData(object)), c(names(expected$dataset$var), "cellucid_gene_set__T_cell_markers", computed_var))
  records <- cellucid_history_applied(object)
  applied <- Filter(function(entry) isTRUE(entry$applied), expected$apply$sequence)
  expect_identical(lapply(records, function(record) c(record$step, record$branch)),
                   lapply(applied, function(entry) c(entry$expect$step, entry$expect$branch)))
  # The Marker genes and Enrichment results, and the record of what wrote them.
  expect_golden_analyses(function(key) S4Vectors::metadata(object)[[key]])
  # What each was tested on is in that record: the counts normalized (to the fixed total, to the median) and log1p.
  expect_identical(as_json_value(cellucid_analyses_applied(object)), as_json_value(expected$apply$analyses_applied))
})

test_that("the golden chains give the shared rows and records", {
  # apply$chains: tips applied one after another to a fresh object. "held": a step that no longer mounts PAGA's result
  # and merges two of its groups takes its elements off the object, by the labeling the record keeps with them.
  # "renamed": every record of the object's cellucid record that names a column names it by its new name, so do
  # scanpy's records of the object's own (one keyed by the column under the key of its new name, one of no structure
  # scanpy has as it was), and the computed column renamed is there already the second time. "followed": PAGA and its
  # sizes follow the clustering renamed. The rows and records are the web app's and Python's.
  skip_without_sce()
  session <- golden()
  chains <- golden_expected()$apply$chains
  expect_identical(vapply(chains, function(chain) chain$name, ""), c("held", "renamed", "followed"))
  # A plain uns value as zellkonverter reads it into metadata(x): a list of values a vector, a mapping a named list.
  as_read <- function(value) if (is.list(value) && is.null(names(value))) unlist(value) else if (is.list(value)) lapply(value, as_read) else value
  for (chain in chains) {
    object <- golden_sce()
    if (!is.null(chain$seed)) S4Vectors::metadata(object)$cellucid <- chain$seed
    for (key in names(chain$seed_uns)) S4Vectors::metadata(object)[[key]] <- as_read(chain$seed_uns[[key]])
    for (entry in chain$steps) {
      where <- paste0(chain$name, ", ", entry$name)
      plan <- cellucid_apply_session(object, session, history = entry$history, branch = entry$branch, step = entry$step)
      expect_identical(list(plan$history, plan$branch, plan$step), unname(entry$expect), info = where)
      rows <- Filter(function(row) row$kind %in% c("computed", "column-renamed"), plan_rows(plan))
      expect_identical(as_json_value(rows), entry$rows, info = where)
      object <- cellucid_apply_plan(plan)
      expect_identical(attr(object, "cellucid_apply_report")$applied, entry$applied, info = where)
    }
    # Compared as values: a recipe's numbers are JavaScript's shortest round-trip text, which JSON text from R is not.
    expect_identical(lapply(cellucid_computed_applied(object), cellucid:::.computed_record_json), chain$computed, info = chain$name)
    # One text is a character of length one in R, whether scanpy kept it as text or as a list of one.
    held <- S4Vectors::metadata(object)
    for (key in names(chain$uns)) {
      expect_true(key %in% names(held), info = paste(chain$name, key))
      members <- chain$uns[[key]]
      for (at in seq_along(members)) {
        path <- names(members)[[at]]
        value <- if (identical(path, "")) held[[key]] else held[[key]][[strsplit(path, "/", fixed = TRUE)[[1L]]]]
        expect_equal(unlist(as_json_value(value)), unlist(members[[at]]), info = paste(chain$name, key, path))
      }
    }
    for (key in unlist(chain$uns_absent)) expect_false(key %in% names(held), info = paste(chain$name, key))
    removed <- Filter(function(row) identical(row$status, "remove"), chain$steps[[length(chain$steps)]]$rows)
    for (row in removed) expect_false(sub("^uns/", "", row$name) %in% names(S4Vectors::metadata(object)), info = row$name)
    if (is.null(chain$cellucid)) next
    record <- S4Vectors::metadata(object)$cellucid
    want <- chain$cellucid
    expect_identical(as_json_value(record$defaults$obsKeys), want$defaults$obsKeys)
    expect_identical(as_json_value(record$outlierQuantiles), want$outlierQuantiles)
    expect_identical(as_json_value(record$pulled), want$pulled)
  }
})

test_that("an object that holds an earlier apply's names is read as the history means it", {
  # history_golden_names: histories that rename the golden dataset's columns and categories in every way, and what
  # applying one step after another of them leaves on one object. The rows are the web app's and Python's.
  skip_without_sce()
  session <- cellucid_read_session(golden_path("history_golden_names.cellucid-session"))
  chains <- jsonlite::read_json(golden_path("history_golden_names.expected.json"), simplifyVector = FALSE)$chains
  dataset <- golden_expected()$dataset
  for (chain in chains) {
    object <- golden_sce()
    for (at in seq_along(chain$steps)) {
      entry <- chain$steps[[at]]
      where <- paste0(chain$name, ", ", at, ": ", entry$step)
      plan <- cellucid_apply_session(object, session, history = entry$history, step = entry$step)
      rows <- Filter(function(row) !identical(row$kind, "presentation"), plan_rows(plan))
      expect_identical(as_json_value(rows), entry$rows, info = where)
      object <- cellucid_apply_plan(plan)
      expect_identical(attr(object, "cellucid_apply_report")$applied, entry$applied, info = where)
      cells <- SummarizedExperiment::colData(object)
      expect_identical(ncol(cells), length(dataset$obs), info = where)
      for (name in names(entry$obs)) {
        called <- unlist(entry$obs[[name]]$categories)
        expect_identical(levels(cells[[name]]), unique(called), info = paste(where, name))
        expect_identical(as.character(cells[[name]]), called[unlist(dataset$obs[[entry$obs[[name]]$was]]$codes) + 1L], info = paste(where, name))
      }
    }
  }
})

test_that("a column renamed is renamed in its totalCounts record", {
  # totalCounts' field names the column of each cell's total: an AnnData's, and a MuData's by modality.
  rename <- c(n_counts = "library_size")
  record <- cellucid:::.apply_rename_column_records(
    list(totalCounts = list(field = "n_counts", over = "all genes"), defaults = list(obsKeys = c("n_counts", "x"))), rename
  )
  expect_identical(record, list(totalCounts = list(field = "library_size", over = "all genes"), defaults = list(obsKeys = c("library_size", "x"))))
  modal <- list(totalCounts = list(rna = list(field = "rna:total_counts", over = "stored genes"), adt = list(field = "nCount_ADT", over = "all genes")))
  expect_identical(cellucid:::.apply_rename_column_records(modal, c(`rna:total_counts` = "rna:depth"))$totalCounts,
                   list(rna = list(field = "rna:depth", over = "stored genes"), adt = list(field = "nCount_ADT", over = "all genes")))
  untouched <- list(totalCounts = list(field = "n_counts", over = "all genes"))
  expect_identical(cellucid:::.apply_rename_column_records(untouched, c(other = "renamed")), untouched)
})

test_that("applying again changes nothing, and dry_run = FALSE applies at once", {
  skip_without_sce()
  object <- cellucid_apply_session(golden_sce(), golden_path(), dry_run = FALSE)
  expect_true(attr(object, "cellucid_apply_report")$applied)
  again <- cellucid_apply_session(object, golden(), dry_run = FALSE)
  report <- attr(again, "cellucid_apply_report")
  expect_false(report$applied)
  expect_null(report$provenance)
  expect_setequal(unique(report$plan$rows$status), c("unchanged", "not-applied"))
  expect_length(cellucid_history_applied(again), 1L)
  expect_output(print(report$plan), "Cellucid apply plan")
  # The report replaces the one before it and holds no object: applying again leaves the object as heavy as it was.
  third <- cellucid_apply_session(again, golden(), dry_run = FALSE)
  expect_identical(length(serialize(third, NULL)), length(serialize(again, NULL)))
  # A report's plan was applied already: it is never applied again.
  expect_round_trip_refusal(cellucid_apply_plan(report$plan), "apply-plan-applied")
})

test_that("a record this version cannot read is refused before anything is written, and can be deleted", {
  skip_without_sce()
  applied <- cellucid_apply_session(golden_sce(), golden(), branch = "Prepare", dry_run = FALSE)
  earlier <- S4Vectors::metadata(applied)$cellucid$history_applied
  expect_identical(cellucid_history_applied(applied), earlier)
  # Of another version, which said "tracker"; a list of anything else; no list; no JSON.
  other <- earlier
  names(other[[1L]])[names(other[[1L]]) == "history"] <- "tracker"
  unreadable <- list(history_applied = other, history_applied = list("s1", 5), history_applied = list(not = "a list"),
                     computed = list("s1"), analyses = "not JSON")
  for (at in seq_along(unreadable)) {
    object <- golden_sce()
    S4Vectors::metadata(object)$cellucid[[names(unreadable)[[at]]]] <- unreadable[[at]]
    expect_round_trip_refusal(cellucid_apply_session(object, golden(), dry_run = FALSE), "object-record")
  }
  # What the sentence says to do, for each kind of object, lets the apply through.
  metadata <- S4Vectors::metadata
  `metadata<-` <- S4Vectors::`metadata<-`
  advice <- function(object) {
    message <- tryCatch(cellucid_history_applied(object), cellucid_round_trip_error = conditionMessage)
    eval(parse(text = sub(".*Delete it \\((.*) <- NULL\\).*", "\\1 <- NULL", message)))
    object
  }
  object <- golden_sce()
  S4Vectors::metadata(object)$cellucid$history_applied <- other
  expect_true(attr(cellucid_apply_session(advice(object), golden(), dry_run = FALSE), "cellucid_apply_report")$applied)
  cells <- data.frame(score = 1:2)
  attr(cells, "cellucid") <- list(history_applied = other)
  expect_identical(cellucid_history_applied(advice(cells)), list())
  skip_if_not_installed("SeuratObject")
  seurat <- SeuratObject::CreateSeuratObject(golden_counts(golden_expected()$dataset$X, unlist(golden_expected()$dataset$var_names),
                                                           unlist(golden_expected()$dataset$obs_names)))
  methods::slot(seurat, "misc")$cellucid <- list(history_applied = other)
  expect_identical(cellucid_history_applied(advice(seurat)), list())
})

test_that("an object made from an AnnData applies: a LinearEmbeddingMatrix's sample factors, an obsm data frame, the records as JSON text", {
  # As anndataR makes a SingleCellExperiment of an AnnData: obsm['X_pca'] with varm['PCs'] a LinearEmbeddingMatrix,
  # an obsm data frame a data.frame reducedDim, uns['cellucid']'s records the JSON text the AnnData keeps them as.
  skip_without_sce()
  applied <- cellucid_apply_session(golden_sce(), golden(), branch = "Prepare", dry_run = FALSE)
  record <- S4Vectors::metadata(applied)$cellucid
  object <- applied
  for (key in c("history_applied", "computed")) {
    S4Vectors::metadata(object)$cellucid[[key]] <- as.character(jsonlite::toJSON(record[[key]], auto_unbox = TRUE, null = "null", digits = NA))
  }
  pca <- SingleCellExperiment::reducedDim(applied, "PCA")
  SingleCellExperiment::reducedDim(object, "PCA") <- SingleCellExperiment::LinearEmbeddingMatrix(
    sampleFactors = unname(pca[, , drop = FALSE]), featureLoadings = attr(pca, "rotation")
  )
  expect_identical(as_json_value(cellucid_history_applied(object)), as_json_value(cellucid_history_applied(applied)))
  expect_identical(as_json_value(cellucid_computed_applied(object)), as_json_value(cellucid_computed_applied(applied)))
  fates <- data.frame(Alpha = seq_len(ncol(object)) / ncol(object), Beta = rev(seq_len(ncol(object))) / ncol(object),
                      row.names = colnames(object))
  SingleCellExperiment::reducedDim(object, "fates") <- fates
  expect_equal(unname(cellucid:::.dataset_from(object)$embeddings$X_pca), unname(pca[, , drop = FALSE]), tolerance = 0, ignore_attr = TRUE)
  # The web app's reader of the object saved with saveRDS() reads the same keys, widths and columns as cellucid-r.
  obsm <- cellucid:::.session_view(object, list())$obsm
  expect_identical(names(obsm$X_fates), c("Alpha", "Beta"))
  saved <- tempfile(fileext = ".rds")
  saveRDS(object, saved)
  by_key <- function(entries) {
    entries <- lapply(entries, function(entry) {
      if (identical(entry$kind, "frame")) entry$columns <- as.character(unlist(entry$columns)) else entry$width <- as.integer(entry$width)
      entry
    })
    entries[order(vapply(entries, function(entry) entry$key, ""))]
  }
  expect_identical(by_key(cellucid_web_obsm_of_rds(saved)), by_key(cellucid:::.obsm_entries_of(obsm)))
  unlink(saved)
  # The same step again finds every element there already.
  again <- cellucid_apply_session(object, golden(), branch = "Prepare")
  expect_false(any(again$rows$status %in% c("write", "replace")))
})

test_that("keep_session keeps the file to rebuild the history", {
  skip_without_sce()
  object <- cellucid_apply_session(golden_sce(), golden(), dry_run = FALSE, keep_session = TRUE)
  provenance <- attr(object, "cellucid_apply_report")$provenance
  rebuilt <- tempfile(fileext = ".cellucid-session")
  writeBin(jsonlite::base64_dec(provenance$session), rebuilt)
  expect_identical(cellucid_file_sha256(rebuilt), golden_sha256())
  expect_identical(cellucid_steps(cellucid_history(cellucid_read_session(rebuilt)))$id, cellucid_steps(cellucid_history(golden()))$id)
})

test_that("a column the person made is never replaced", {
  skip_without_sce()
  object <- golden_sce()
  object$score <- as.double(seq_len(ncol(object)) - 1L)
  plan <- cellucid_apply_session(object, golden())
  row <- plan$rows[plan$rows$name == "score", ]
  expect_identical(c(row$status, row$note), c(
    "not-applied", 'The object already has an obs column "score" that Cellucid did not write; it is never replaced.'
  ))
  applied <- cellucid_apply_plan(plan)
  provenance <- attr(applied, "cellucid_apply_report")$provenance
  expect_identical(applied$score, as.double(seq_len(ncol(object)) - 1L))
  expect_false("score" %in% unlist(provenance$columns))
  expect_true(any(vapply(provenance$skipped, function(item) identical(item$kind, "user-field") && identical(item$name, "score"), TRUE)))
})

test_that("a plan refuses an object changed since it was made", {
  skip_without_sce()
  object <- golden_sce()
  plan <- cellucid_apply_session(object, golden())
  context <- attr(plan, "cellucid_context")
  context$data$score <- 1
  attr(plan, "cellucid_context") <- context
  expect_round_trip_refusal(cellucid_apply_plan(plan), "apply-object-changed")
})

test_that("the cells must be the session's, in its order", {
  skip_without_sce()
  object <- golden_sce()
  shuffled <- object[, c(2L, 1L, 3:ncol(object))]
  expect_round_trip_refusal(cellucid_apply_session(shuffled, golden()), "apply-other-cell-order")
  # Other coordinates (an embedding computed again) are other cells too: the digest is over the stored values.
  moved <- object
  SingleCellExperiment::reducedDim(moved, "umap") <- SingleCellExperiment::reducedDim(moved, "umap") + 1
  expect_round_trip_refusal(cellucid_apply_session(moved, golden()), "apply-other-cell-order")
  # The digest is the web app's, 32-bit words exact: the reference values of
  # the web app's own test of it (session-cell-order-digest-contract.test.mjs),
  # over a zero, a negative zero, a NaN and a value float32 rounds.
  values <- matrix(c(1.5, -2.25, 3, 0, 7, -0, NaN, 1e-30, 5, 0.1, 0.2, 0.3), ncol = 3L, byrow = TRUE)
  digest <- cellucid:::.apply_cell_order_digest
  expect_identical(digest(values), "30502b9d6c160185")
  expect_identical(digest(values, c(0, 1, 2, 3)), "30502b9d6c160185")
  expect_identical(digest(values, c(10, 4, 2, 9)), "3ffd095e4f30cb78")
  expect_identical(digest(matrix(as.vector(t(values))[1:8], ncol = 2L, byrow = TRUE)), "296f85d2505a0788")
  expect_identical(digest(matrix(as.vector(t(values))[1:4], ncol = 1L), c(5, 6, 7, 8)), "ea497757a7c4d82b")
  expect_match(digest(values[, 1L, drop = FALSE], c(7, 2^32 - 1, 0, 1)), "^[0-9a-f]{16}$")
})

test_that("an object whose cells carry other labels is applied to, and said", {
  skip_without_sce()
  object <- golden_sce()
  relabeled <- object
  SummarizedExperiment::colData(relabeled)$cell_type[1:3] <- "NK cell"
  said <- expect_warning(plan <- cellucid_apply_session(relabeled, golden()))
  expect_match(conditionMessage(said), 'obs column "cell_type"', fixed = TRUE)
  expect_s3_class(plan, "cellucid_apply_plan")
  # The same labels in another order of levels, one no cell carries among them, or as text, are the same values.
  same <- object
  column <- SummarizedExperiment::colData(same)$cell_type
  SummarizedExperiment::colData(same)$cell_type <- factor(as.character(column), levels = c("Unseen", rev(levels(factor(column)))))
  text <- object
  SummarizedExperiment::colData(text)$cell_type <- as.character(column)
  # A column of dates is none the viewer reads as the session's: nothing is said of it.
  dates <- object
  SummarizedExperiment::colData(dates)$cell_type <- as.Date("2026-01-01") + seq_len(ncol(object))
  for (other in list(same, text, dates)) expect_no_warning(cellucid_apply_session(other, golden()))
  # Nor of categories an earlier apply gave the session's names.
  applied <- cellucid_apply_session(object, golden(), dry_run = FALSE)
  expect_no_warning(cellucid_apply_session(applied, golden()))
})

test_that("the digest of a column is the web app's", {
  vectors <- golden_expected()$dataset$field_values
  text <- vapply(vectors[[1L]]$labels, function(label) if (is.null(label)) NA_character_ else label, "")
  positions <- as.double(unlist(vectors[[1L]]$positions))
  digest <- cellucid:::.apply_field_digest
  expect_identical(digest(text, "category", positions), vectors[[1L]]$digest)
  expect_identical(digest(factor(text), "category", positions), vectors[[1L]]$digest)
  numbers <- vapply(vectors[[2L]]$numbers, function(number) if (is.null(number)) NA_real_ else as.double(number), 0)
  expect_identical(digest(numbers, "continuous", positions), vectors[[2L]]$digest)
  # A file whose integers the viewer read as labels, and a column that is not of the kind it was.
  expect_identical(digest(c(1L, 2L, 1L), "category"), digest(c("1", "2", "1"), "category"))
  expect_null(digest(c("a", "b"), "continuous"))
})

test_that("the cell-order digest over the obs names is the web app's, and checks the cells of a session on the names basis", {
  # The shared vectors: each name's hash (an empty name, an ASCII barcode, tails of 1 to 3 bytes, a name that
  # is not ASCII), and the digest of every cell's name and of some cells' at their original positions.
  expected <- golden_expected()$dataset
  vectors <- expected$name_hashes
  expect_identical(cellucid:::.native_name_hashes(vapply(vectors, function(entry) entry$name, "")),
                   vapply(vectors, function(entry) as.double(entry$hash), 0))
  bases <- Filter(function(entry) identical(entry$basis, "names"), expected$cell_order)
  expect_length(bases, 2L)
  for (entry in bases) {
    expect_identical(cellucid:::.apply_cell_order_name_digest(unlist(entry$names), unlist(entry$positions)), entry$digest)
  }
  # A session saved on no stored embedding names no embedding: the object's cell names are its cells.
  names <- paste0("cell_", 0:5)
  fingerprint <- list(cellOrder = list(embedding = NULL, dimension = NULL, digest = cellucid:::.apply_cell_order_name_digest(names)))
  expect_silent(cellucid:::.apply_check_cell_order(fingerprint, list(cells = names, obsm = list()), NULL))
  kept <- c(1, 4)
  some <- list(cellOrder = list(embedding = NULL, dimension = NULL, digest = cellucid:::.apply_cell_order_name_digest(names[kept + 1], kept)))
  expect_silent(cellucid:::.apply_check_cell_order(some, list(cells = names, obsm = list()), kept))
  # Its cells in another order, or renamed since the file was read (make.unique()), are other cells.
  for (other in list(names[c(2, 1, 3:6)], paste0(names, "-1"))) {
    expect_round_trip_refusal(cellucid:::.apply_check_cell_order(fingerprint, list(cells = other, obsm = list()), NULL), "apply-other-cell-order")
  }
  # A session that tells its cells by a map: another map, none, or one of fewer columns cannot confirm them.
  map <- cbind(as.double(0:5), as.double(0:5) * 2)
  mapped <- list(cellOrder = list(embedding = list(key = "X_umap", columns = list(0L, 1L)), dimension = 2L,
                                  digest = cellucid:::.apply_cell_order_digest(map)))
  check <- function(obsm) cellucid:::.apply_check_cell_order(mapped, list(cells = names, obsm = obsm), NULL)
  expect_silent(check(list(X_umap = map)))
  expect_round_trip_refusal(check(list(X_umap = map * 2)), "apply-other-cell-order")
  for (obsm in list(list(), list(X_tsne = map), list(X_umap = map[, 1L, drop = FALSE]))) {
    expect_round_trip_refusal(check(obsm), "apply-cell-order-missing")
  }
})

test_that("the dataset must be the session's", {
  skip_without_sce()
  expect_round_trip_refusal(cellucid_apply_session(golden_sce()[, 1:599], golden()), "apply-other-cell-count")
  expect_round_trip_refusal(cellucid_apply_session(golden_sce()[-1, ], golden()), "apply-other-gene-count")
  expect_round_trip_refusal(cellucid_apply_session(golden_sce()[, 600:1], golden()), "apply-other-cell-order")
})

test_that("only what the chosen step uses is required", {
  skip_without_sce()
  object <- golden_sce()
  names(SummarizedExperiment::colData(object))[names(SummarizedExperiment::colData(object)) == "cell_type"] <- "kind"
  # The bookmark colors by cell_type; the head colors by a gene.
  expect_round_trip_refusal(cellucid_apply_session(object, golden(), step = "s5"), "apply-field-missing")
  head <- cellucid_apply_session(object, golden())
  renamed <- head$rows[head$rows$kind == "categories-renamed", ]
  expect_identical(c(renamed$status, renamed$note), c("not-applied", 'The object has no obs column "cell_type".'))
})

test_that("a step off the branch named is refused", {
  skip_without_sce()
  expect_round_trip_refusal(cellucid_apply_session(golden_sce(), golden(), branch = "Clusters", step = "s13"), "history-step-off-branch")
  plan <- cellucid_apply_session(golden_sce(), golden(), branch = "Clusters", step = "s2")
  expect_identical(c(plan$branch, plan$step), c("b2", "s2"))
})

test_that("the options are exact", {
  skip_without_sce()
  for (option in c("dry_run", "overwrite", "keep_session")) {
    arguments <- list(golden_sce(), golden())
    arguments[[option]] <- 1
    expect_round_trip_refusal(do.call(cellucid_apply_session, arguments), "apply-option-type", info = option)
  }
  expect_round_trip_refusal(cellucid_apply_session(golden_sce(), golden(), step = 3), "apply-option-type")
  # An argument of cellucid_view() is refused as cellucid_view() refuses it.
  expect_argument_refusal(cellucid_apply_session(golden_sce(), golden(), embeddings = "umap"), "argument-embeddings")
  expect_round_trip_refusal(cellucid_apply_session(golden_sce(), golden(), nope = 1), "apply-option-type")
  expect_round_trip_refusal(cellucid_apply_plan(list()), "apply-plan-type")
})

test_that("a Seurat object and a data frame are applied to as a SingleCellExperiment is", {
  skip_without_seurat()
  skip_without_sce()
  sce <- golden_sce()
  counts <- SummarizedExperiment::assay(sce, "counts")
  object <- suppressWarnings(SeuratObject::CreateSeuratObject(counts))
  object$cell_type <- sce$cell_type
  object$leiden <- sce$leiden
  umap <- SingleCellExperiment::reducedDim(sce, "umap")
  dimnames(umap) <- list(colnames(object), c("UMAP_1", "UMAP_2"))
  object[["umap"]] <- SeuratObject::CreateDimReducObject(umap, key = "UMAP_", assay = "RNA")
  out <- cellucid_apply_session(object, golden(), dry_run = FALSE)
  meta <- methods::slot(out, "meta.data")
  expect_true(all(c("score", "cell_type (merged)", "cellucid_highlight__QC__Doublets") %in% names(meta)))
  expect_identical(levels(meta$cell_type), c("B cell", "T cell", "NK"))
  expect_identical(cellucid_history_applied(out)[[1L]]$step, "s13")
  expect_identical(methods::slot(out, "misc")$cellucid$history_applied[[1L]]$package, "r")
})

test_that("the names a session gives a Seurat object's identities are given to Idents()", {
  skip_without_seurat()
  skip_without_sce()
  tiny <- tiny_sce()
  object <- suppressWarnings(SeuratObject::CreateSeuratObject(SummarizedExperiment::assay(tiny, "logcounts")))
  object[["umap"]] <- SeuratObject::CreateDimReducObject(
    `dimnames<-`(small_umap(), list(colnames(object), c("UMAP_1", "UMAP_2"))), key = "UMAP_", assay = "RNA"
  )
  SeuratObject::Idents(object) <- tiny$leiden
  named <- list(renamed_categories = list(list(source = "obs", field = "active_ident", category = "0", name = "T cell")))
  relabeled <- c("T cell", "1", "2")[as.integer(tiny$leiden)]
  out <- small_apply(small_session(root = session_state(`field-overlays` = do.call(session_overlays, named))), object, dry_run = FALSE)
  expect_identical(as.character(SeuratObject::Idents(out)), relabeled)
  expect_identical(names(SeuratObject::Idents(out)), colnames(object))
  expect_false("active_ident" %in% names(out@meta.data))
  # The field named too is a column of the object under that name.
  named$renamed_fields <- list(list(source = "obs", key = "active_ident", name = "cell type"))
  out <- small_apply(small_session(root = session_state(`field-overlays` = do.call(session_overlays, named))), object, dry_run = FALSE)
  expect_identical(as.character(SeuratObject::Idents(out)), relabeled)
  expect_identical(as.character(out@meta.data[["cell type"]]), relabeled)
})

# --- Marker genes results, as scanpy keeps them (R/analysis-codec.R, R/rank-genes-groups.R) ---

# A value of analysis_codec.json as R decodes one: a typed array ({$array, values}) its numbers with
# the type it is carried as, {$undefined: true} the decoder's undefined, a list of numbers a double
# vector, the names of the numbers JSON cannot hold those numbers.
codec_value <- function(value) {
  special <- c(`NaN` = NaN, Infinity = Inf, `-Infinity` = -Inf, `-0` = -0)
  number <- function(item) if (is.character(item)) special[[item]] else as.double(item)
  if (.is_codec_name(value)) return(special[[value]])
  if (!is.list(value)) return(value)
  if (isTRUE(value[["$undefined"]])) return(cellucid:::.codec_undefined)
  if (codec_text(value[["$array"]])) {
    values <- vapply(value$values, number, 0)
    type <- c(int8 = "Int8Array", uint8 = "Uint8Array", int16 = "Int16Array", uint16 = "Uint16Array", int32 = "Int32Array",
              uint32 = "Uint32Array", float32 = "Float32Array", float64 = "Float64Array")[[value[["$array"]]]]
    return(structure(values, cellucid_array = type))
  }
  if (is.null(names(value)) && length(value) > 0L && all(vapply(value, function(item) is.numeric(item) || .is_codec_name(item), TRUE))) {
    return(vapply(value, number, 0))
  }
  lapply(value, codec_value)
}
.is_codec_name <- function(item) is.character(item) && length(item) == 1L && item %in% c("NaN", "Infinity", "-Infinity", "-0")
codec_text <- function(value) is.character(value) && length(value) == 1L && !is.na(value)

# The same value with every typed array's numbers as doubles and its type kept, every string list a
# list: what the comparison of a decoded value and codec_value() looks at.
codec_plain <- function(value) {
  if (is.null(value) || inherits(value, "cellucid_undefined")) return(value)
  type <- attr(value, "cellucid_array", exact = TRUE)
  # The fixture names a Uint8ClampedArray's values as uint8, the type they are carried in.
  if (identical(type, "Uint8ClampedArray")) type <- "Uint8Array"
  if (!is.null(type)) return(list(type = type, values = as.double(value), negative_zero = 1 / as.double(value) < 0))
  if (is.list(value)) return(lapply(value, codec_plain))
  if (is.character(value) && length(value) != 1L) return(as.list(value))
  if (is.numeric(value)) return(list(values = as.double(value), negative_zero = 1 / as.double(value) < 0))
  value
}

test_that("an analysis result decodes as the web app encoded it", {
  expect_shared_file("tests/testthat/fixtures/analysis_codec.json", "tests/fixtures/analysis-codec.json")
  cases <- jsonlite::read_json(testthat::test_path("fixtures", "analysis_codec.json"), simplifyVector = FALSE)$cases
  # The encoded values as a session holds them: each array a typed array.
  as_session <- function(node) {
    if (!is.list(node)) return(node)
    if (codec_text(node[["$array"]])) return(codec_value(node))
    out <- lapply(node, as_session)
    if (length(out) == 0L && !is.null(names(node))) names(out) <- character()
    out
  }
  for (case in cases) {
    decoded <- cellucid:::.decode_analysis_result(as_session(case$encoded), case$name)
    expect_identical(codec_plain(decoded), codec_plain(codec_value(case$value)), info = case$name)
  }
  # A malformed node is refused naming where it is.
  expect_round_trip_refusal(cellucid:::.decode_analysis_result(list(`$` = "ref", id = 3L), "result"), "apply-result-reference")
  expect_round_trip_refusal(cellucid:::.decode_analysis_result(list(`$` = "typed", type = "Int8Array", values = structure(c(1L, 300L), cellucid_array = "Int32Array")), "result"), "apply-result-array-value")
  expect_round_trip_refusal(cellucid:::.decode_analysis_result(list(`$` = "labels", labels = list("a"), codes = structure(c(0L, 1L), cellucid_array = "Uint8Array")), "result"), "apply-result-labels")
})

test_that("a Marker genes result is written under the next key the object does not hold of its own", {
  skip_without_sce()
  object <- golden_sce()
  S4Vectors::metadata(object)$rank_genes_groups <- list(mine = TRUE)
  applied <- cellucid_apply_session(object, golden(), dry_run = FALSE)
  rows <- attr(applied, "cellucid_apply_report")$plan$rows
  rows <- rows[rows$kind == "analysis-result", ]
  expect_identical(list(rows$name, rows$status, rows$cells), list("uns/rank_genes_groups_2", "write", 600L))
  expect_identical(S4Vectors::metadata(applied)$rank_genes_groups, list(mine = TRUE))
  expect_equal(S4Vectors::metadata(applied)$rank_genes_groups_2,
               expected_analysis(golden_expected()$apply$analyses$rank_genes_groups), tolerance = 0)
  # What wrote it: the key, the code behind it as the session says it, the cells it was computed on (all of them: no
  # scope, no gene sample), and the values it read, which its row says too.
  record <- cellucid_analyses_applied(applied)
  code <- cellucid_step_state(cellucid_history(golden()), cellucid_history(golden())$head_id)$analysis$docked$modes$genesPanel$result$provenance$code
  expect_match(code, "^markers:[0-9a-f]{16}$")
  expect_identical(record, list(list(kind = "markers", key = "rank_genes_groups_2", code = code, provenance = list(
    cells = 600L, scope = NULL, gene_sample = FALSE, matrix = "X", modality = NULL,
    values = list(normalize = TRUE, log1p = TRUE, target = list(rule = "fixed", sum = 10000L, cells = NULL), totals = NULL),
    fold_change = list(mode = "log1p", base = NULL, by = "run")
  ))))
  expect_identical(rows$note, cellucid:::.apply_tested_on_note(record[[1L]]$provenance))
  # What its fold changes are made of is said where nothing else in the object does.
  for (case in golden_expected()$apply$fold_change_notes) {
    expect_identical(cellucid:::.apply_fold_change_note(case["fold_change"]), case$note)
  }
  # Other values under a key an earlier apply wrote: kept without overwrite, replaced with it.
  changed <- applied
  S4Vectors::metadata(changed)$rank_genes_groups_2$params$method <- "t-test"
  kept <- cellucid_apply_session(changed, golden())
  row <- kept$rows[kept$rows$kind == "analysis-result", ]
  expect_identical(list(row$status, row$note), list("not-applied", "An earlier apply wrote uns['rank_genes_groups_2'] from another result; overwrite replaces it."))
  replaced <- cellucid_apply_session(changed, golden(), overwrite = TRUE, dry_run = FALSE)
  expect_identical(attr(replaced, "cellucid_apply_report")$plan$rows$status[kept$rows$kind == "analysis-result"], "replace")
  expect_identical(S4Vectors::metadata(replaced)$rank_genes_groups_2, S4Vectors::metadata(applied)$rank_genes_groups_2)
  expect_length(cellucid_analyses_applied(replaced), 1L)
})

test_that("a Marker genes result names its genes where the matrix was given in the object's place", {
  skip_without_sce()
  object <- golden_sce()
  counts <- SummarizedExperiment::assay(object, "counts")
  names_of <- function(...) S4Vectors::metadata(suppressWarnings(cellucid_apply_session(object, golden(), ..., dry_run = FALSE)))$rank_genes_groups$names
  own <- names_of()
  expect_true(all(unlist(own) %in% rownames(counts)))
  # Its rows are the cells, whose names are no gene's.
  expect_identical(names_of(gene_expression = Matrix::t(counts), var = data.frame(row.names = rownames(counts))), own)
})

test_that("a Marker genes result left out of the share, or of another layout, is not written and says why", {
  skip_without_sce()
  head <- cellucid_step_state(cellucid_history(golden()), cellucid_history(golden())$head_id)$analysis
  envelope <- head$docked$modes$genesPanel$result
  plan <- function(result) {
    value <- head
    value$docked$modes$genesPanel$result <- result
    cellucid:::.apply_analyses(value, golden_sce(), FALSE, character(), function(mapped) identity)$rows[[1L]]
  }
  left_out <- plan(list(kind = "markers", leftOut = TRUE, provenance = envelope$provenance))
  expect_identical(list(left_out$name, left_out$status, left_out$note), list("uns/rank_genes_groups", "not-applied", cellucid:::.apply_analysis_left_out_note("Marker genes")))
  older <- envelope
  older$version <- 1L
  unread <- plan(older)
  expect_identical(list(unread$status, unread$note), list("not-applied", cellucid:::.apply_analysis_unread_note("Marker genes")))
})

test_that("a result that does not name the code behind it, or lacks a part of what it was computed on, is refused", {
  envelope <- cellucid_step_state(cellucid_history(golden()), cellucid_history(golden())$head_id)$analysis$docked$modes$genesPanel$result
  read <- function(change) cellucid:::.read_result_envelope(change(envelope), "markers")
  expect_no_error(read(identity))
  for (code in list("markers", "markers:12", 1L)) {
    expect_round_trip_refusal(read(function(value) { value$provenance$code <- code; value }), "apply-result-provenance")
  }
  expect_round_trip_refusal(read(function(value) { value$provenance$arrays <- NULL; value }), "apply-result-keys")
  # A group named since its run: the provenance holds what the run called it.
  names <- list(fields = list(cell_type = list(categories = list("T cells" = "0"))))
  expect_no_error(read(function(value) { value$provenance$names <- names; value }))
  expect_round_trip_refusal(read(function(value) { value$provenance$names <- list("T cells"); value }), "apply-result-provenance")
})

test_that("the results of a step go in the web app's order, and an enrichment left out or of another layout says why under its name", {
  skip_without_sce()
  state <- cellucid_step_state(cellucid_history(golden()), cellucid_history(golden())$head_id)$analysis
  envelope <- state$docked$modes$genesPanel$result
  left_out <- function(kind) list(result = list(kind = kind, leftOut = TRUE, provenance = envelope$provenance))
  other <- list(result = list(kind = "enrichment", version = 1L, payload = list(), provenance = envelope$provenance))
  # The panels in another order: the docked results go Marker genes first, then the windows' as they are.
  value <- list(docked = list(modes = list(enrichment = left_out("enrichment"), genesPanel = left_out("markers"), other = left_out("correlation"))),
                windows = list(other, left_out("markers")))
  rows <- cellucid:::.apply_analyses(value, golden_sce(), FALSE, character(), function(mapped) identity)$rows
  expect_identical(vapply(rows, function(row) row$name, ""), paste0("uns/", c("rank_genes_groups", "enrichment", "enrichment", "rank_genes_groups")))
  expect_identical(vapply(rows, function(row) row$note, ""), c(
    cellucid:::.apply_analysis_left_out_note("Marker genes"), cellucid:::.apply_analysis_left_out_note("Enrichment"),
    cellucid:::.apply_analysis_unread_note("Enrichment"), cellucid:::.apply_analysis_left_out_note("Marker genes")
  ))
})

test_that("an enrichment is written strongest first, with the genes that make each set", {
  expect_shared_file("inst/enrichment_record.json", "tests/fixtures/enrichment-record.json")
  sets <- list(names = list("S0", "S1", "S2"), setStart = c(0L, 2L, 4L, 6L), setGene = c(0L, 1L, 1L, 2L, 2L, 3L))
  # d has no value, so no place in the ranking: b, a, c.
  result <- list(
    method = "gsea", genes = c("a", "b", "c", "d"), sets = sets, filters = NULL,
    source = list(analysis = "differential", of = "T vs B"), library = list(record = list(name = "mine.gmt", missing_genes = list())),
    parameters = list(method = "gsea", rankBy = "score", minSize = 2L, draws = 10L, geneSets = list(name = "mine.gmt")),
    columns = list(list(
      name = "Contrast", values = c(1, 2, -3, NaN), set = 0:2, size = c(2L, 2L, 1L), es = c(1, 0.5, -1), nes = c(1.5, NaN, -1.2),
      p = c(0.01, NaN, 0.01), adjusted = c(0.02, NaN, 0.02), log2err = c(0.1, NaN, NaN), edge = c(2L, 1L, 1L), refined = c(0L, 0L, 0L)
    ))
  )
  record <- cellucid:::.enrichment_of(result, toupper)
  expect_identical(names(record), c("params", "gene_sets", "table"))
  expect_identical(record$params, list(method = "gsea", source = "differential", contrast = "T vs B", rank_by = "score", min_size = 2L, first_draws = 10L))
  expect_identical(record$gene_sets, list(name = "mine.gmt", missing_genes = list()))
  # Two sets of one p-value by their effect; a set with no p-value last.
  expect_identical(record$table, data.frame(
    group = "Contrast", set = c("S0", "S2", "S1"), size = c(2L, 1L, 2L), es = c(1, -1, 0.5), nes = c(1.5, -1.2, NaN), pval = c(0.01, 0.01, NaN),
    padj = c(0.02, 0.02, NaN), log2err = c(0.1, NaN, NaN), genes = c("B;A", "C", "B"), row.names = c("0", "1", "2")
  ))
  # A network's targets, those that pull the score its way by how much; a list's genes, by their value.
  ulm <- result
  ulm$method <- "ulm"
  ulm$source <- list(analysis = "markers", of = "leiden")
  ulm$sets <- list(names = c("P", "Q"), source = c(1L, 0L, 0L, 1L, 0L), gene = c(0L, 0L, 1L, 2L, 2L), weight = c(1, 2, -1, 1, 1))
  ulm$columns <- list(list(name = "T", values = c(1, -9, 3, NaN), set = 0:1, size = c(3L, 2L), score = c(4, 5), p = c(0.2, 0.1), adjusted = c(0.2, 0.2)))
  # The column and the group as the object calls them.
  record <- cellucid:::.enrichment_of(ulm, groupby = "leiden_2", groups = "T cells")
  expect_identical(list(names(record)[[2L]], record$params$groupby, unique(record$table$group)), list("network", "leiden_2", "T cells"))
  expect_identical(record$table[c("set", "genes")], data.frame(set = c("Q", "P"), genes = c("c;a", "b;c;a"), row.names = c("0", "1")))
  ora <- result
  ora$method <- "ora"
  ora$filters <- list(maxAdjP = 0.05)
  ora$columns <- list(list(name = "Up", values = c(1, 2, -3, NaN), state = c(2L, 2L, 1L, 0L), set = c(0L, 2L), size = c(2L, 1L), overlap = c(2L, 0L),
                           fold = c(2, 0), p = c(0.1, 1), adjusted = c(0.2, 1)))
  record <- cellucid:::.enrichment_of(ora)
  expect_identical(record$params$max_adj_p, 0.05)
  expect_identical(record$table$genes, c("b;a", ""))
})

test_that("a Marker genes result is computed on its groups' cells, and a group no file has a column for is written without its shares", {
  result <- cellucid:::.read_result_envelope(
    cellucid_step_state(cellucid_history(golden()), cellucid_history(golden())$head_id)$analysis$docked$modes$genesPanel$result, "markers"
  )
  computed_on <- cellucid:::.markers_computed_on(result)
  expect_identical(computed_on[c("cells", "geneSample", "matrix", "mapped")], list(cells = 600, geneSample = FALSE, matrix = "X", mapped = TRUE))
  # Against a group: the tested groups' cells and the reference's, not an untested group's.
  against <- result
  against$stats$groups[[1L]]$reference <- TRUE
  against$stats$groups[[1L]]$tested <- FALSE
  against$stats$groups[[2L]]$tested <- FALSE
  against$metadata$geneSample <- list(cells = 12L)
  against$metadata$matrixRead$matrix <- "layer:counts"
  expect_identical(cellucid:::.markers_computed_on(against)[c("cells", "geneSample", "matrix")], list(cells = 250 + 150, geneSample = TRUE, matrix = "layer:counts"))
  record <- cellucid:::.rank_genes_groups_of(against)
  expect_identical(record$params, list(groupby = "cell_type", reference = "T cell", method = "wilcoxon", use_raw = FALSE, layer = "counts",
                                       corr_method = "benjamini-hochberg", tie_correct = FALSE, cellucid_pvals = "normal"))
  expect_identical(names(record), c("params", "names", "scores", "logfoldchanges", "pvals", "pvals_adj", "pts"))
  expect_null(cellucid:::.rank_genes_groups_shares_left_out(cellucid:::.rank_genes_groups_of(result)))
  skip_without_sce()
  # As scanpy writes it without pts=True: a field of its record arrays takes any text.
  history <- cellucid_history(golden())
  tip <- Filter(function(branch) identical(branch$name, "Prepare"), history$branches)[[1L]]$tip
  value <- cellucid_step_state(history, tip)$analysis
  plan <- function(names, id_of = identity) {
    called <- function(grouped) list(groupby = "cell_type", groups = c(names, paste("group", seq_along(grouped$groups)))[seq_along(grouped$groups)])
    cellucid:::.apply_analyses(value, golden_sce(), FALSE, character(), function(mapped) id_of, names_of = called)
  }
  whole <- plan(c("T cell", "B cell"))
  expect_true(all(c("pts", "pts_rest") %in% names(whole$uns$rank_genes_groups)))
  for (left in c("a/b", "b CELL", "_index")) {
    made <- plan(c("B cell", left))
    expect_identical(made$rows[[1L]]$status, "write")
    expect_match(made$rows[[1L]]$note, paste0("a file keeps them in a column named by the group, and \"", left, "\" cannot be one"), fixed = TRUE)
    record <- made$uns$rank_genes_groups
    expect_identical(names(record), setdiff(names(whole$uns$rank_genes_groups), c("pts", "pts_rest")))
    expect_true(left %in% names(record$names))
    # An enrichment's groups are in its rows, which take any text.
    expect_true(left %in% made$uns$enrichment$table$group)
  }
  # An R data frame's row names name each gene once.
  twice <- plan(c("T cell", "B cell"), function(gene) if (gene %in% c("CD3E", "NKG7")) "CD3E" else gene)
  expect_match(twice$rows[[1L]]$note, "name \"CD3E\" twice", fixed = TRUE)
  expect_null(twice$uns$rank_genes_groups$pts)
  expect_identical(sum(twice$uns$rank_genes_groups$names[[1L]] == "CD3E"), 2L)
  # A group of no name has no field: no such record is written, and its row says why.
  for (names in list(c("", "B cell"), c("B cell", "B cell"))) {
    none <- plan(names)
    expect_identical(none$rows[[1L]]$status, "not-applied")
    expect_match(none$rows[[1L]]$note, paste0("and \"", names[[1L]], "\" is none"), fixed = TRUE)
    expect_length(grep("^rank_genes_groups", names(none$uns)), 0L)
    expect_true("enrichment" %in% names(none$uns))
  }
})

test_that("the results of genes the person renamed name them as the object does", {
  skip_without_sce()
  # Run after two genes changed names and a third was given one of its own: the records of the same results without.
  history <- cellucid_history(golden())
  raw <- cellucid:::.history_raw_state(history, history$head_id)
  under <- function(value, called) {
    type <- attr(value, "cellucid_array", exact = TRUE)
    if (!is.null(type)) return(typed(type, value))
    if (is.list(value)) {
      # In place: what tells an empty object from an empty array stays.
      value[] <- lapply(value, under, called)
      return(value)
    }
    if (is.character(value) && length(value) == 1L && value %in% names(called)) called[[value]] else value
  }
  records <- function(called) {
    overlays <- session_overlays(renamed_fields = lapply(names(called), function(key) list(source = "var", key = key, name = called[[key]])))
    path <- session_file(tempfile(fileext = ".cellucid-session"), golden()$dataset_fingerprint, list(list(
      id = "one", name = "Renamed", steps = list(),
      root = session_state(mapping = raw$mapping, analysis = under(raw$analysis, called), `field-overlays` = overlays)
    )))
    S4Vectors::metadata(cellucid_apply_session(golden_sce(), path, dry_run = FALSE))$rank_genes_groups
  }
  as_run <- records(character())
  expect_true(all(c("CD3E", "MS4A1", "CD79A") %in% rownames(as_run$pts)))
  expect_identical(records(c(CD3E = "T marker", MS4A1 = "CD79A", CD79A = "MS4A1")), as_run)
})

test_that("a SingleCellExperiment that names a gene twice is applied to, its genes named as the viewer named them", {
  skip_without_sce()
  object <- golden_sce()
  genes <- rownames(object)
  # 10x symbols name some genes twice (rownames(sce) <- rowData(sce)$Symbol), which Bioconductor allows.
  rownames(object)[[2L]] <- genes[[1L]]
  plan <- cellucid_apply_session(object, golden())
  columns <- c("kind", "name", "status")
  expect_identical(plan$rows[, columns], cellucid_apply_session(golden_sce(), golden())$rows[, columns])
  applied <- cellucid_apply_session(object, golden(), dry_run = FALSE)
  expect_identical(rownames(applied), rownames(object))
  # The viewer shows the second as <name>-1 (the shared rule), and a result naming it means the var name it has: a
  # Marker genes record of both names one gene twice, and is written without its shares: an R data frame's row names
  # name each gene once.
  view <- cellucid:::.session_view(object, NULL)
  mapping <- list(geneNames = "index")
  expect_identical(cellucid:::.session_all_gene_names(view, mapping), c(genes[[1L]], paste0(genes[[1L]], "-1"), genes[-(1:2)]))
  id_of <- cellucid:::.apply_gene_id_of(view, mapping, character(), TRUE)
  expect_identical(id_of(paste0(genes[[1L]], "-1")), genes[[1L]])
  # A gene with no name is its position, counted from 0.
  rownames(object)[[2L]] <- ""
  expect_identical(cellucid:::.session_all_gene_names(cellucid:::.session_view(object, NULL), mapping), c(genes[[1L]], "1", genes[-(1:2)]))
  result <- cellucid:::.read_result_envelope(
    cellucid_step_state(cellucid_history(golden()), cellucid_history(golden())$head_id)$analysis$docked$modes$genesPanel$result, "markers"
  )
  result$stats$genes[[2L]] <- paste0(genes[[1L]], "-1")
  expect_match(cellucid:::.rank_genes_groups_shares_left_out(cellucid:::.rank_genes_groups_of(result, id_of)),
               paste0("name \"", genes[[1L]], "\" twice"), fixed = TRUE)
})

test_that("every test and correction of the shared table is written in scanpy's words", {
  expect_shared_file("inst/rank_genes_groups_names.json", "tests/fixtures/rank-genes-groups-names.json")
  # The table as the package ships it, read here as a file: the writer must name each row as it says.
  shipped <- jsonlite::read_json(system.file("rank_genes_groups_names.json", package = "cellucid"))
  expect_identical(shipped$schema, 1L)
  result <- cellucid:::.read_result_envelope(
    cellucid_step_state(cellucid_history(golden()), cellucid_history(golden())$head_id)$analysis$docked$modes$genesPanel$result, "markers"
  )
  with_test <- function(method, correction) {
    result$metadata$method <- method
    result$metadata$correction <- correction
    result
  }
  expect_gt(length(shipped$methods) * length(shipped$corrections), 0L)
  for (method in names(shipped$methods)) {
    for (correction in names(shipped$corrections)) {
      params <- cellucid:::.rank_genes_groups_of(with_test(method, correction))$params
      expect_identical(params[c("method", "corr_method")], list(method = shipped$methods[[method]], corr_method = shipped$corrections[[correction]]),
                       info = paste(method, correction))
    }
  }
  expect_round_trip_refusal(cellucid:::.rank_genes_groups_of(with_test("logreg", "bh")), "apply-result-scanpy-name")
  expect_round_trip_refusal(cellucid:::.rank_genes_groups_of(with_test("wilcox", "holm")), "apply-result-scanpy-name")
  expect_round_trip_refusal(cellucid:::.rank_genes_groups_of(with_test(list("wilcox"), "bh")), "apply-result-scanpy-name")
  # A Wilcoxon record says the tie_correct its score was computed under and its p-value convention; a t-test's holds neither.
  expect_identical(shipped$tie_correct, list(exact = TRUE, normal = FALSE, normal_tie = TRUE))
  for (convention in names(shipped$tie_correct)) {
    convened <- with_test("wilcox", "bh")
    convened$metadata$pConvention <- convention
    params <- cellucid:::.rank_genes_groups_of(convened)$params
    expect_identical(params[c("tie_correct", "cellucid_pvals")], list(tie_correct = shipped$tie_correct[[convention]], cellucid_pvals = convention),
                     info = convention)
  }
  expect_null(cellucid:::.rank_genes_groups_of(with_test("ttest", "bh"))$params$tie_correct)
  unknown <- with_test("wilcox", "bh")
  unknown$metadata$pConvention <- "exact_mid"
  expect_round_trip_refusal(cellucid:::.rank_genes_groups_of(unknown), "apply-result-scanpy-name")
})
