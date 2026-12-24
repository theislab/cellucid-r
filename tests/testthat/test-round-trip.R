# The round trip: what a person made in the viewer, pulled onto the object in
# one call, and columns pushed into the viewer. The viewer is played by a
# WebSocket client in this process that sends what app/viewer-host/results.js
# sends: one result per result, then the results inventory.

# One result frame as the viewer sends it: header, then cells (0-based) and values.
result_frame <- function(kind, id, meta, cells, values = NULL, type = NULL,
                         revision = 1, n_obs, epoch = "0123456789abcdef") {
  header <- list(
    type = "result", epoch = epoch, revision = revision, kind = kind, id = id, nObs = n_obs,
    meta = meta, cells = if (is.null(cells)) NULL else length(cells), values = type
  )
  text <- as.character(jsonlite::toJSON(header, auto_unbox = TRUE, null = "null", digits = NA))
  if (is.list(meta) && length(meta) == 0L) text <- sub("\"meta\":\\[\\]", "\"meta\":{}", text)
  bytes <- charToRaw(text)
  c(cellucid:::.encode_uint32(length(bytes)), bytes,
    if (length(cells) > 0L) cellucid:::.encode_uint32(cells),
    if (!is.null(values)) cellucid:::.encode_wire_values(values, type))
}

viewer_results <- function(n) {
  list(
    list(kind = "highlight", id = "highlight_1", cells = c(0, 2),
         meta = list(label = "Lasso selection", tool = "lasso", pageId = "page_1", pageName = "Page 1",
                     color = "#e41a1c", enabled = TRUE)),
    list(kind = "categorical", id = "user_cat_1", cells = NULL, type = "uint8",
         values = c(0, 1, 255, rep(0, n - 3)),
         meta = list(key = "annotation", categories = I(c("B", "T")), colors = I(c("#e41a1c", "#377eb8")), origin = "user")),
    # A Gene signature's score: a computed column, NaN where a cell has no score.
    list(kind = "continuous", id = "obs/T_cells", cells = NULL, type = "float32", values = c(NaN, 0.5, NaN, -1, rep(NaN, n - 4)),
         meta = list(key = "T_cells", origin = "computed")),
    list(kind = "continuous", id = "user_obs_value_1", cells = NULL, type = "float32", values = rep(0, n),
         meta = list(key = "pushed", origin = "notebook")),
    list(kind = "geneSet", id = "gene_set_1", cells = numeric(0),
         meta = list(name = "T", description = "", genes = I("CD3E"), symbols = NULL, origin = "notebook")),
    list(kind = "visibility", id = "visible", cells = c(0, 1, 2), meta = structure(list(), names = character())),
    # Two columns a computation made in the viewer: Leiden's labels, and a count of each cell.
    list(kind = "categorical", id = "obs/leiden", cells = NULL, type = "uint8", values = seq_len(n) %% 2,
         meta = list(key = "leiden", categories = I(c("0", "1")), colors = I(c("#1f77b4", "#ff7f0e")), origin = "computed")),
    list(kind = "continuous", id = "obs/total_counts", cells = NULL, type = "float32", values = (seq_len(n) - 1) * 100,
         meta = list(key = "total_counts", origin = "computed"))
  )
}

# What the viewer sends once its dataset opened: every result, then the
# inventory (app/viewer-host/results.js), over the client's socket.
send_snapshot <- function(viewer, client, held, n, epoch = "0123456789abcdef", dataset = viewer$dataset_id) {
  for (index in seq_along(held)) {
    result <- held[[index]]
    ws_send_binary(client, result_frame(result$kind, result$id, result$meta, result$cells, result$values,
                                        result$type, revision = index, n_obs = n, epoch = epoch))
  }
  items <- lapply(seq_along(held), function(index) list(kind = held[[index]]$kind, id = held[[index]]$id, revision = index))
  ws_send_json(client, list(type = "results", epoch = epoch, dataset = dataset, revision = length(held), nObs = n,
                            items = items))
  run_loop_until(function() identical(viewer$results_epoch, epoch) && !is.null(viewer$results_inventory))
}

test_that("one pull writes every highlight, label and score onto a Seurat object, from what the viewer sent", {
  skip_without_seurat()
  object <- pbmc_seurat()
  n <- ncol(object)
  viewer <- test_viewer(object, dataset_id = "p", dataset_name = "P")
  expect_round_trip_refusal(cellucid_pull(object, viewer), "pull-not-sent-yet")
  client <- ws_welcomed(viewer)
  send_snapshot(viewer, client, viewer_results(n), n)
  pulled <- cellucid_pull(object, viewer, return_summary = TRUE)
  meta <- pulled$data@meta.data
  expect_identical(meta$cellucid_highlight__Page_1__Lasso_selection[1:4], c(TRUE, FALSE, TRUE, FALSE))
  expect_identical(levels(meta$annotation), c("B", "T"))
  expect_identical(as.character(meta$annotation[1:3]), c("B", "T", NA))
  # The colors the viewer shows it in go with it, where the object keeps uns.
  expect_identical(pulled$data@misc$annotation_colors, c("#e41a1c", "#377eb8"))
  expect_equal(meta[["T_cells"]][1:4], c(NA, 0.5, NA, -1))
  expect_false("pushed" %in% names(meta))
  expect_false("cellucid_visible" %in% names(meta))
  expect_identical(pulled$summary$skipped[["continuous:user_obs_value_1"]],
                   "pushed from a notebook (include_pushed = TRUE brings it back)")
  expect_identical(pulled$data@misc$cellucid$gene_sets$T$genes, "CD3E")
  # Leiden's labels and a count a computation made, each under its key: the
  # labels in the colors the viewer shows them in.
  expect_identical(levels(meta$leiden), c("0", "1"))
  expect_identical(as.character(meta$leiden[1:4]), c("1", "0", "1", "0"))
  expect_identical(pulled$data@misc$leiden_colors, c("#1f77b4", "#ff7f0e"))
  expect_equal(meta$total_counts[1:3], c(0, 100, 200))
  expect_identical(pulled$data@misc$cellucid$pulled$total_counts,
                   list(kind = "continuous", id = "obs/total_counts", pulled_from = "viewer", key = "total_counts",
                        origin = "computed"))
  expect_setequal(names(pulled$data@misc$cellucid$pulled),
                  c("cellucid_highlight__Page_1__Lasso_selection", "annotation", "T_cells", "leiden", "total_counts"))
  # They are fields: fields = FALSE leaves them out, as it leaves the person's own, a Gene signature's score too.
  no_fields <- cellucid_pull(object, viewer, fields = FALSE)
  expect_false(any(c("leiden", "total_counts", "annotation", "T_cells") %in% names(no_fields@meta.data)))

  # The person deletes the highlight: its column goes, the rest is replaced.
  ws_send_json(client, list(type = "result_removed", epoch = "0123456789abcdef", revision = 20, kind = "highlight",
                            id = "highlight_1"))
  run_loop_until(function() is.null(viewer$results[["highlight:highlight_1"]]))
  again <- cellucid_pull(pulled$data, viewer, return_summary = TRUE)
  expect_false("cellucid_highlight__Page_1__Lasso_selection" %in% names(again$data@meta.data))
  expect_identical(again$summary$removed, "cellucid_highlight__Page_1__Lasso_selection")

  # A column Cellucid did not write is a conflict.
  object$annotation <- "mine"
  expect_round_trip_refusal(cellucid_pull(object, viewer), "pull-name-taken")
  suffixed <- cellucid_pull(object, viewer, on_conflict = "suffix")
  expect_true(all(suffixed$annotation == "mine"))
  expect_true("annotation_2" %in% names(suffixed@meta.data))
  # Pulled again, the same result is written where it was: no annotation_3.
  for (round in 1:3) suffixed <- cellucid_pull(suffixed, viewer, on_conflict = "suffix")
  expect_identical(grep("^annotation", names(suffixed@meta.data), value = TRUE), c("annotation", "annotation_2"))
  replaced <- cellucid_pull(suffixed, viewer, on_conflict = "replace", return_summary = TRUE)
  expect_identical(levels(replaced$data$annotation), c("B", "T"))
  expect_identical(replaced$summary$removed, "annotation_2")
  ws_close(client)
})

test_that("prune removes only what the viewer no longer holds", {
  skip_without_seurat()
  object <- pbmc_seurat()
  n <- ncol(object)
  viewer <- test_viewer(object, dataset_id = "p", dataset_name = "P")
  client <- ws_welcomed(viewer)
  send_snapshot(viewer, client, viewer_results(n), n)
  pulled <- cellucid_pull(object, viewer, include_pushed = TRUE, visibility = TRUE)
  expect_identical(pulled@misc$cellucid$pulled$annotation,
                   list(kind = "categorical", id = "user_cat_1", pulled_from = "viewer", key = "annotation", origin = "user"))
  expect_identical(pulled@misc$cellucid$gene_sets$T,
                   list(genes = "CD3E", description = "", origin = "notebook", pulled_from = "viewer",
                        id = "gene_set_1"))
  # Results left out of a pull keep their columns.
  again <- cellucid_pull(pulled, viewer, highlights = FALSE, return_summary = TRUE)
  expect_identical(again$summary$removed, character())
  expect_true(all(c("cellucid_highlight__Page_1__Lasso_selection", "pushed", "cellucid_visible") %in% names(again$data@meta.data)))
  # A file's columns are not the viewer's to remove; a gene set gone from the
  # viewer goes from the record too.
  folder <- tempfile("exports_")
  dir.create(folder)
  writeLines(c("obs_name,my_groups", "kind,categorical", 'categories,"[""a""]"', paste0(colnames(object)[1], ",a")), file.path(folder, "my_groups.csv"))
  withfile <- cellucid_pull(again$data, file.path(folder, "my_groups.csv"))
  expect_identical(withfile@misc$cellucid$pulled$my_groups$pulled_from, "my_groups.csv")
  ws_send_json(client, list(type = "result_removed", epoch = "0123456789abcdef", revision = 30, kind = "geneSet",
                            id = "gene_set_1"))
  run_loop_until(function() is.null(viewer$results[["geneSet:gene_set_1"]]))
  last <- cellucid_pull(withfile, viewer, return_summary = TRUE)
  expect_true("my_groups" %in% names(last$data@meta.data))
  expect_identical(last$summary$removed, character())
  expect_identical(last$summary$removed_gene_sets, "T")
  expect_length(last$data@misc$cellucid$gene_sets, 0L)
  # Opened again, the browser holds the count's recipe and not its values: the
  # pull says so, with what else it does not write, and leaves its column.
  held <- Filter(function(result) !result$id %in% c("obs/total_counts", "obs/leiden"), viewer_results(n))
  unsent <- Map(function(id, reason) list(kind = "unsent", id = id, cells = numeric(0), meta = list(reason = reason)),
                c("obs/total_counts", "obsm/X_umap", "obs/pct"), c("no-values", "not-obs", "no-values"), USE.NAMES = FALSE)
  send_snapshot(viewer, client, c(held, unsent), n, epoch = "fedcba9876543210")
  opened <- cellucid_pull(last$data, viewer, return_summary = TRUE)
  expect_identical(opened$summary$removed, "leiden")
  expect_true("total_counts" %in% names(opened$data@meta.data))
  expect_true(all(c("obs/total_counts", "obsm/X_umap") %in% names(opened$summary$skipped)))
  # Without the summary a message says it, but for what the object holds already.
  said <- NULL
  alone <- withCallingHandlers(cellucid_pull(last$data, viewer), message = function(note) {
    said <<- c(said, conditionMessage(note))
    invokeRestart("muffleMessage")
  })
  expect_identical(alone, opened$data)
  expect_length(said, 1L)
  for (id in names(opened$summary$skipped)) {
    expect_identical(grepl(id, said, fixed = TRUE), !startsWith(opened$summary$skipped[[id]], "pushed"), label = id)
    expect_lte(lengths(regmatches(said, gregexpr(opened$summary$skipped[[id]], said, fixed = TRUE))), 1L)
  }
  ws_close(client)
})

# What the person calls columns of the dataset and their categories, each by the dataset's own name.
viewer_names <- function(categories = list(), columns = list(), history = "t-0b7c6f0e-3c1a-4a52-9d1e-5f2b8c4a7e10", step = "s4") {
  list(kind = "names", id = "names", cells = numeric(0), meta = list(
    history = history, branch = "b0", step = step,
    columns = lapply(names(columns), function(key) list(key = key, name = columns[[key]])),
    categories = unlist(lapply(names(categories), function(column) {
      lapply(names(categories[[column]]), function(category) list(column = column, category = category, name = categories[[column]][[category]]))
    }), recursive = FALSE) %||% list()
  ))
}

test_that("clusters renamed in the viewer are renamed in the object, and the pull says so", {
  skip_without_seurat()
  object <- pbmc_seurat()
  n <- ncol(object)
  object@misc$RNA_snn_res.1_colors <- c("#111111", "#222222", "#333333")
  # What an apply wrote says which clusters it is of, by the name of their column.
  analysis <- list(kind = "markers", key = "rank_genes_groups", code = "",
                   provenance = list(cells = n, scope = NULL, gene_sample = FALSE, matrix = "X", modality = NULL, values = NULL,
                                     fold_change = list(mode = "log1p", base = NULL, by = "run")),
                   clusters = list(groups = "RNA_snn_res.1", of = strrep("f", 64L)))
  object@misc$cellucid <- list(analyses = list(analysis))
  clusters <- as.character(object$RNA_snn_res.1)
  viewer <- test_viewer(object, dataset_id = "p", dataset_name = "P")
  client <- ws_welcomed(viewer)
  revision <- 100
  say <- function(...) {
    revision <<- revision + 1
    names <- viewer_names(...)
    ws_send_binary(client, result_frame("names", "names", names$meta, numeric(0), revision = revision, n_obs = n))
    run_loop_until(function() isTRUE(viewer$results[["names:names"]]$revision == revision))
  }
  send_snapshot(viewer, client, c(viewer_results(n), list(viewer_names())), n)
  plain <- cellucid_pull(object, viewer, return_summary = TRUE)
  expect_identical(plain$summary$renamed_categories, list())
  expect_length(cellucid_history_applied(plain$data), 0L)

  say(list(RNA_snn_res.1 = list("0" = "T cell", "2" = "NK")), list(RNA_snn_res.1 = "cell_type"))
  named <- cellucid_pull(object, viewer, return_summary = TRUE)
  expect_identical(named$summary$renamed_columns, list(RNA_snn_res.1 = "cell_type"))
  expect_identical(named$summary$renamed_categories, list(cell_type = list("0" = "T cell", "2" = "NK")))
  expect_identical(as.character(named$data$cell_type), unname(c("0" = "T cell", "1" = "1", "2" = "NK")[clusters]))
  expect_false("RNA_snn_res.1" %in% names(named$data@meta.data))
  expect_identical(named$data@misc$cell_type_colors, c("#111111", "#222222", "#333333"))
  expect_identical(cellucid_analyses_applied(named$data)[[1L]]$clusters, list(groups = "cell_type", of = strrep("f", 64L)))
  # The record names the history and no session file; a pull that renames nothing adds none.
  entry <- cellucid_history_applied(named$data)[[1L]]
  expect_null(entry$session_sha256)
  expect_identical(entry[c("history", "branch", "step")], list(history = viewer_names()$meta$history, branch = "b0", step = "s4"))
  again <- cellucid_pull(named$data, viewer, return_summary = TRUE)
  expect_identical(again$summary$renamed_columns, list())
  expect_length(cellucid_history_applied(again$data), 1L)
  # Without the summary a message says it.
  expect_message(cellucid_pull(object, viewer), "RNA_snn_res.1 is now cell_type", fixed = TRUE)

  # Renamed again, and one taken back: each is the category it was, whatever the object calls it now.
  say(list(RNA_snn_res.1 = list("0" = "CD4 T cell")), list(RNA_snn_res.1 = "cell_type"), step = "s6")
  expect_identical(cellucid_pull(again$data, viewer, renames = FALSE, return_summary = TRUE)$summary$renamed_categories, list())
  second <- cellucid_pull(again$data, viewer, return_summary = TRUE)
  expect_identical(second$summary$renamed_categories, list(cell_type = list("T cell" = "CD4 T cell", "NK" = "2")))
  say(step = "s0")
  expect_identical(cellucid_pull(second$data, viewer, prune = FALSE, return_summary = TRUE)$summary$renamed_columns, list())
  back <- cellucid_pull(second$data, viewer)
  expect_identical(levels(back$RNA_snn_res.1), c("0", "1", "2"))
  # Another history says nothing of a name this one gave.
  say(list(RNA_snn_res.1 = list("0" = "T cell")))
  back <- cellucid_pull(back, viewer)
  say(history = "t-5d0e1c2b-7a4f-4e8b-9c3d-2f1a0b9c8d7e")
  expect_identical(levels(cellucid_pull(back, viewer)$RNA_snn_res.1), c("T cell", "1", "2"))
  ws_close(client)
})

test_that("a pull says a name it does not write, and two clusters given one name become one", {
  skip_without_seurat()
  object <- pbmc_seurat()
  n <- ncol(object)
  viewer <- test_viewer(object, dataset_id = "p", dataset_name = "P")
  client <- ws_welcomed(viewer)
  given <- viewer_names(list(RNA_snn_res.1 = list("0" = "T cell", "1" = "T cell", "9" = "B cell"), gone = list(a = "b")), list(RNA_snn_res.1 = "groups"))
  send_snapshot(viewer, client, c(viewer_results(n), list(given)), n)
  pulled <- cellucid_pull(object, viewer, return_summary = TRUE)
  expect_identical(pulled$data$groups, object$groups, label = "a column the object has")
  skipped <- pulled$summary$skipped
  expect_setequal(grep("^obs/", names(skipped), value = TRUE), c("obs/RNA_snn_res.1", "obs/RNA_snn_res.1: 9", "obs/gone: a"))
  expect_match(skipped[["obs/RNA_snn_res.1"]], "already has an obs column", fixed = TRUE)
  expect_match(skipped[["obs/RNA_snn_res.1: 9"]], "no category", fixed = TRUE)
  expect_identical(levels(pulled$data$RNA_snn_res.1), c("T cell", "2"))
  expect_identical(pulled$summary$renamed_categories, list(RNA_snn_res.1 = list("0" = "T cell", "1" = "T cell")))
  # A pull that cannot write its columns is refused whole; one renamed out of the way leaves its name.
  object$annotation <- "mine"
  expect_round_trip_refusal(cellucid_pull(object, viewer), "pull-name-taken")
  given <- viewer_names(columns = list(annotation = "mine"))
  send_snapshot(viewer, client, c(viewer_results(n), list(given)), n, epoch = "fedcba9876543210")
  moved <- cellucid_pull(object, viewer, return_summary = TRUE)
  expect_identical(moved$summary$renamed_columns, list(annotation = "mine"))
  expect_true(all(moved$data$mine == "mine"))
  expect_identical(levels(moved$data$annotation), c("B", "T"))
  ws_close(client)
})

test_that("a modality's own column is renamed where the object keeps it", {
  skip_without_seurat()
  object <- pbmc_multimodal()
  n <- ncol(object)
  object$leiden_ADT <- factor(rep(c("0", "1"), length.out = n))
  viewer <- test_viewer(object, dataset_id = "p", dataset_name = "P")
  client <- ws_welcomed(viewer)
  given <- viewer_names(list("ADT:leiden" = list("0" = "T cell")), list("ADT:leiden" = "ADT:cell_type"))
  send_snapshot(viewer, client, c(viewer_results(n), list(given)), n)
  pulled <- cellucid_pull(object, viewer, return_summary = TRUE)
  expect_identical(pulled$summary$renamed_columns, list("ADT:leiden" = "ADT:cell_type"))
  expect_identical(levels(pulled$data$cell_type_ADT), c("T cell", "1"))
  expect_false("leiden_ADT" %in% names(pulled$data@meta.data))
  ws_close(client)
})

test_that("a new page replaces the old one's results; another dataset's are refused", {
  skip_without_seurat()
  object <- pbmc_seurat()
  n <- ncol(object)
  viewer <- test_viewer(object, dataset_id = "p", dataset_name = "P")
  client <- ws_welcomed(viewer)
  lasso <- function(cells) {
    list(kind = "highlight", id = "highlight_1", cells = cells,
         meta = list(label = "L", tool = "lasso", pageId = "page_1", pageName = "Page 1", color = "#e41a1c",
                     enabled = TRUE))
  }
  visible <- function(cells) list(kind = "visibility", id = "visible", cells = cells, meta = structure(list(), names = character()))
  # Page 1 at revisions 15 and 16; the page reloads and counts from 1 again.
  send_snapshot(viewer, client, list(lasso(c(1, 2, 3)), visible(c(0, 1))), n)
  ws_send_binary(client, result_frame("highlight", "highlight_1", lasso(c(1, 2, 3))$meta, c(1, 2, 3), revision = 15, n_obs = n))
  ws_send_binary(client, result_frame("visibility", "visible", visible(c(0, 1))$meta, c(0, 1), revision = 16, n_obs = n))
  send_snapshot(viewer, client, list(lasso(c(7, 8)), visible(0:8)), n, epoch = "fedcba9876543210")
  held <- cellucid_results(viewer)
  cells <- stats::setNames(lapply(held, `[[`, "cells"), vapply(held, `[[`, "", "kind"))
  expect_identical(cells$highlight, c(8, 9))
  expect_identical(cells$visibility, as.numeric(1:9))

  # The person opens another dataset in the viewer: nothing of it is pulled.
  ws_send_json(client, list(type = "results", epoch = "1111111111111111", dataset = NULL, revision = 0, nObs = 2700,
                            items = list()))
  run_loop_until(function() identical(viewer$results_epoch, "1111111111111111"))
  expect_round_trip_refusal(cellucid_pull(object, viewer), "pull-dataset-not-opened")
  expect_round_trip_refusal(cellucid_gene_sets(viewer), "pull-dataset-not-opened")
  send_snapshot(viewer, client, list(lasso(c(0))), n, epoch = "2222222222222222", dataset = "other")
  expect_round_trip_refusal(cellucid_subset(object, viewer, "highlight_1"), "pull-other-dataset")
  send_snapshot(viewer, client, list(lasso(c(4))), n, epoch = "3333333333333333")
  expect_identical(cellucid_results(viewer)[[1L]]$cells, 5)
  ws_close(client)
})

test_that("push sends the field.push action at once; gene sets, subsets and selections read what the viewer sent", {
  skip_without_seurat()
  object <- pbmc_seurat()
  n <- ncol(object)
  viewer <- test_viewer(object, dataset_id = "p", dataset_name = "P")
  client <- ws_welcomed(viewer)
  send_snapshot(viewer, client, viewer_results(n), n)
  some <- c(2.5, -1)
  names(some) <- colnames(object)[c(5, 2)]
  pushed <- cellucid_push(viewer, some, key = "score")
  frame <- ws_receive(client)
  expect_identical(frame$opcode, 2L)
  expect_identical(frame$json$action, "field.push")
  expect_identical(frame$json$requestId, pushed$id)
  # Cells ascending by original position, each value with its cell, float32.
  expect_identical(frame$json$params, list(key = "score", kind = "continuous", categories = NULL, n_obs = as.integer(n),
                                           cells = c(1, 4), values = c(-1, 2.5)))
  expect_identical(vapply(frame$json$arrays, function(array) array$type, ""), c("uint32", "float32"))
  expect_round_trip_refusal(cellucid_push(viewer, c(nope = 1), key = "x"), "push-cell-unknown")

  # An embedding: rows named by cell, in another order; ascending by original position, float32 rows.
  rows <- rbind(c(1, 2), c(3, NA))
  rownames(rows) <- colnames(object)[c(5, 2)]
  embedding <- cellucid_push_embedding(viewer, rows, key = "X_some")
  frame <- ws_receive(client)
  expect_identical(frame$opcode, 2L)
  expect_identical(frame$json$action, "embedding.push")
  expect_identical(frame$json$requestId, embedding$id)
  expect_identical(frame$json$params[c("key", "n_obs", "cells", "dimensions")],
                   list(key = "X_some", n_obs = as.integer(n), cells = c(1, 4), dimensions = 2L))
  expect_identical(frame$json$params$values, c(3, NaN, 1, 2))
  expect_identical(vapply(frame$json$arrays, function(array) array$type, ""), c("uint32", "float32"))
  # The viewer's answer reaches the request as it came, what its landing did included: its notes, and, asked to show
  # it (the action's own function takes show), whether it was shown. Each key is one the catalog's result declares.
  shown <- cellucid_embedding_push(viewer, key = "X_shown", n_obs = n, cells = NULL, dimensions = 2L,
                                   values = numeric(2 * n), show = TRUE)
  expect_true(ws_receive(client)$json$params$show)
  landed <- function(key, ...) {
    list(result = strrep("0", 64), name = key, arrays = list(list(slot = "obsm", key = key)), cells = 2L, ...)
  }
  answers <- list(landed("X_some", notes = list()),
                  landed("X_shown", notes = list("No dataset is shown now, so it is not shown."), shown = FALSE))
  declared <- names(cellucid:::.action_catalog()[["embedding.push"]]$result$properties)
  for (each in list(list(embedding, answers[[1L]]), list(shown, answers[[2L]]))) {
    expect_true(all(names(each[[2L]]) %in% declared))
    header <- jsonlite::toJSON(list(type = "action_result", requestId = each[[1L]]$id,
                                    step = list(id = "s1", label = paste("Added the embedding", each[[2L]]$name)),
                                    unrecorded = NULL, said = list()), auto_unbox = TRUE, null = "null")
    ws_send_binary(client, c(cellucid:::.encode_uint32(nchar(header, type = "bytes")), charToRaw(header),
                             charToRaw(jsonlite::toJSON(each[[2L]], auto_unbox = TRUE))))
  }
  run_loop_until(function() embedding$done && shown$done)
  # A push says how it was matched to the viewer's cells; the action's own function was given its cells.
  expect_identical(list(cellucid_action_result(embedding, timeout = 0), cellucid_action_result(shown, timeout = 0)),
                   list(c(answers[[1L]], matched = "name"), answers[[2L]]))
  expect_round_trip_refusal(cellucid_push_embedding(viewer, matrix(0, n, 4), key = "X_wide"), "push-embedding-width")
  expect_round_trip_refusal(cellucid_push_embedding(viewer, matrix(0, n - 1, 2), key = "X_short"), "push-cell-count")
  expect_round_trip_refusal(cellucid_push_embedding(viewer, matrix(Inf, n, 2), key = "X_inf"), "push-embedding-infinite")

  # A graph: every cell in order, compressed rows, stored zeros left out.
  ring <- Matrix::sparseMatrix(i = c(seq_len(n), seq_len(n)), j = c(c(2:n, 1), c(n, seq_len(n - 1))), x = 0.5, dims = c(n, n))
  graph <- cellucid_push_graph(viewer, ring, key = "ring")
  frame <- ws_receive(client)
  expect_identical(frame$json$action, "graph.push")
  expect_identical(frame$json$requestId, graph$id)
  expect_identical(frame$json$params$key, "ring")
  expect_null(frame$json$params$cells)
  expect_identical(frame$json$params$indptr, as.double(2 * (0:n)))
  expect_identical(frame$json$params$indices[1:2], c(1, n - 1))
  expect_identical(unique(frame$json$params$data), 0.5)
  expect_identical(vapply(frame$json$arrays, function(array) array$type, ""), c("uint32", "uint32", "float32"))
  named <- cellucid_push_graph(viewer, `dimnames<-`(ring, list(NULL, colnames(object))), key = "named")
  expect_identical(ws_receive(client)$json$params[c("indptr", "indices", "data")], frame$json$params[c("indptr", "indices", "data")])
  matched <- function(request) get("record", envir = request, inherits = FALSE)$matched
  expect_identical(list(matched(graph), matched(named)), list("position", "name"))
  expect_round_trip_refusal(cellucid_push_graph(viewer, matrix(0, 2, 3), key = "bad"), "push-graph-shape")
  cellucid_gene_set_save(viewer, "T cells", c("CD3E", "CD3D"))
  expect_identical(ws_receive(client)$json$params, list(name = "T cells", genes = list("CD3E", "CD3D")))

  expect_identical(cellucid_gene_sets(viewer), list(T = "CD3E"))
  # Named by the var index, the viewer sends no symbols: the names shown are
  # the identifiers.
  expect_identical(cellucid_gene_sets(viewer, symbols = TRUE), list(T = "CD3E"))
  # A flag is refused as every option of a pull is.
  expect_round_trip_refusal(cellucid_gene_sets(viewer, symbols = 1), "pull-option-type")
  for (option in c("highlights", "fields", "visibility", "gene_sets", "include_pushed", "prune", "return_summary")) {
    arguments <- list(object, viewer)
    arguments[[option]] <- 1
    expect_round_trip_refusal(do.call(cellucid_pull, arguments), "pull-option-type", info = option)
  }
  subset <- cellucid_subset(object, viewer, "Lasso selection")
  expect_identical(colnames(subset), colnames(object)[c(1, 3)])
  expect_round_trip_refusal(cellucid_subset(object, viewer, "none"), "subset-group")
  ws_send_binary(client, c(
    cellucid:::.encode_uint32(nchar("{\"type\":\"selection\",\"source\":\"lasso\"}")),
    charToRaw("{\"type\":\"selection\",\"source\":\"lasso\"}"),
    cellucid:::.encode_uint32(c(1, 4))
  ))
  run_loop_until(function() !is.null(cellucid_selection(viewer)))
  expect_identical(cellucid_selection(viewer)$cell_names, colnames(object)[c(2, 5)])
  expect_identical(colnames(cellucid_subset(object, viewer)), colnames(object)[c(2, 5)])
  # Cells filtered away since: a place in this object is another cell's, whatever is asked for.
  fewer <- object[, -3L]
  for (which in list(NULL, "Lasso selection", "visible")) {
    expect_round_trip_refusal(cellucid_subset(fewer, viewer, which), "pull-other-cell-count")
  }
  expect_round_trip_refusal(cellucid_pull(fewer, viewer), "pull-other-cell-count")
  # The same cells in another order are refused, never given the wrong cells
  # (a Seurat object keeps its cells' order when subset: its meta.data reordered).
  reordered <- object@meta.data[rev(seq_len(n)), , drop = FALSE]
  expect_round_trip_refusal(cellucid_subset(reordered, viewer), "object-cell-order")
  expect_round_trip_refusal(cellucid_pull(reordered, viewer), "object-cell-order")
  ws_close(client)
})

test_that("an object whose cells are not the viewer's in order is refused by pull and subset", {
  names <- paste0("cell-", 1:6)
  by_names <- new.env()
  by_names$cell_names <- names
  in_order <- data.frame(score = 1:6, row.names = names)
  expect_silent(cellucid:::.require_viewer_order(in_order, by_names))
  expect_round_trip_refusal(cellucid:::.require_viewer_order(in_order[6:1, , drop = FALSE], by_names), "object-cell-order")
  other <- data.frame(score = 1:6, row.names = paste0("other-", 1:6))
  expect_round_trip_refusal(cellucid:::.require_viewer_order(other, by_names), "object-other-cells")
  # A file served from disk: its names are not read here, so an object in a
  # Cellucid-ready file's stored order is told by its priority record.
  from_disk <- new.env()
  from_disk$cell_names <- NULL
  from_disk$n_cells <- 6L
  expect_round_trip_refusal(cellucid:::.require_viewer_order(in_order[1:5, , drop = FALSE], from_disk), "pull-other-cell-count")
  positions <- order(cellucid:::.subsample_rank(0, 0:5), method = "radix") - 1
  stored <- data.frame(cellucid_original_position = positions, row.names = names)
  attr(stored, "cellucid") <- list(priority = list(seed = 0, specVersion = 1, nObs = 6, levels = cellucid:::.prefix_levels(6)))
  expect_round_trip_refusal(cellucid:::.require_viewer_order(stored, from_disk), "object-stored-order")
  # A position column with no record names no order: the rows are taken as they are.
  attr(stored, "cellucid") <- NULL
  expect_silent(cellucid:::.require_viewer_order(stored, from_disk))
  expect_silent(cellucid:::.require_viewer_order(in_order, from_disk))
  # The object the viewer serves keeps a stale position column out of the
  # store: in its own order, it is taken.
  expect_silent(cellucid:::.require_viewer_order(cbind(in_order, cellucid_original_position = 5:0), by_names))
})

test_that("the object the viewer shows is taken back whatever its cell names are", {
  shown <- function(object) list2env(list(cell_names = cellucid:::.plan_dataset(cellucid:::.dataset_components(object, list()))$cell_names))
  if (requireNamespace("SeuratObject", quietly = TRUE)) {
    # A cell table written over with other row names: the cells' own are the assay's.
    object <- pbmc_seurat()
    object@misc$cellucid <- list(id = "p", name = "P")
    numbered <- object
    rownames(numbered@meta.data) <- seq_len(ncol(object))
    expect_identical(cellucid:::.object_cells(numbered), colnames(object))
    viewer <- suppressMessages(shown(numbered))
    expect_silent(cellucid:::.require_viewer_order(numbered, viewer))
  }
  skip_without_sce()
  object <- golden_sce()
  object@metadata$cellucid <- list(id = "s", name = "S")
  twice <- object
  colnames(twice)[[2L]] <- colnames(object)[[1L]]
  viewer <- suppressMessages(shown(twice))
  expect_silent(cellucid:::.require_viewer_order(twice, viewer))
  expect_round_trip_refusal(cellucid:::.require_viewer_order(twice[, rev(seq_len(ncol(twice)))], viewer), "object-cell-order")
  nameless <- object
  colnames(nameless) <- NULL
  viewer <- suppressMessages(shown(nameless))
  expect_silent(cellucid:::.require_viewer_order(nameless, viewer))
  expect_round_trip_refusal(cellucid:::.require_viewer_order(nameless[, -1L], viewer), "pull-other-cell-count")
})

test_that("the names given to a Seurat object's identities are given to Idents()", {
  skip_without_seurat()
  object <- pbmc_seurat()
  n <- ncol(object)
  before <- SeuratObject::Idents(object)
  # The identities may list the cells in an order of their own.
  object@active.ident <- before[rev(names(before))]
  viewer <- test_viewer(object, dataset_id = "p", dataset_name = "P")
  client <- ws_welcomed(viewer)
  given <- viewer_names(list(active_ident = list("0" = "T cell")))
  send_snapshot(viewer, client, c(viewer_results(n), list(given)), n)
  named <- cellucid_pull(object, viewer, return_summary = TRUE)
  expect_identical(named$summary$renamed_categories, list(active_ident = list("0" = "T cell")))
  relabeled <- before
  levels(relabeled)[levels(before) == "0"] <- "T cell"
  expect_identical(SeuratObject::Idents(named$data)[names(before)], relabeled)
  expect_false("active_ident" %in% names(named$data@meta.data))
  expect_false(any(grepl("active_ident", names(named$summary$skipped), fixed = TRUE)))
  expect_identical(cellucid_pull(named$data, viewer, return_summary = TRUE)$summary$renamed_categories, list())

  # The column renamed too: a column of the object under that name, of the labels Idents() has.
  given <- viewer_names(list(active_ident = list("0" = "T cell")), list(active_ident = "cell_type"))
  send_snapshot(viewer, client, c(viewer_results(n), list(given)), n, epoch = "fedcba9876543210")
  renamed <- cellucid_pull(object, viewer, return_summary = TRUE)
  expect_identical(renamed$summary$renamed_columns, list(active_ident = "cell_type"))
  expect_identical(stats::setNames(renamed$data$cell_type, NULL), unname(relabeled))
  expect_identical(SeuratObject::Idents(renamed$data)[names(before)], relabeled)
  again <- cellucid_pull(renamed$data, viewer, return_summary = TRUE)
  expect_identical(again$summary[c("renamed_columns", "renamed_categories")], list(renamed_columns = list(), renamed_categories = list()))
  ws_close(client)
})

test_that("a subsampled viewer leaves its unopened cells NA", {
  n <- 6
  open <- list(kind = "subset", id = "open", cells = c(0, 2, 3, 4), meta = list(digest = "0123456789abcdef"))
  results <- lapply(c(list(open), viewer_results(n)[1:2]), function(result) {
    frame <- result_frame(result$kind, result$id, result$meta, result$cells,
                          if (identical(result$kind, "categorical")) c(0, 1, 255, 1) else NULL,
                          result$type, n_obs = n,
                          revision = 1)
    if (identical(result$kind, "categorical")) {
      frame <- result_frame(result$kind, result$id, result$meta, open$cells, c(0, 1, 255, 1), "uint8", n_obs = n)
    }
    cellucid:::.result_record(cellucid:::.parse_viewer_binary_event(frame)$payload, NULL)
  })
  frame <- data.frame(row.names = paste0("cell-", 1:6))
  options <- cellucid:::.pull_options(TRUE, TRUE, FALSE, TRUE, FALSE, "cellucid_highlight__", "", "error", TRUE, TRUE)
  planned <- cellucid:::.result_candidates(frame, results, options)
  columns <- stats::setNames(lapply(planned$candidates, `[[`, "values"), vapply(planned$candidates, `[[`, "", "wanted"))
  expect_identical(columns$cellucid_highlight__Page_1__Lasso_selection, c(TRUE, NA, TRUE, FALSE, FALSE, NA))
  expect_identical(as.character(columns$annotation), c("B", NA, "T", NA, "T", NA))
})

test_that("a session file pulls the state it shows, its columns named with every other one of the pull", {
  skip_without_sce()
  out <- cellucid_pull(golden_sce(), golden_path(), highlight_prefix = "hl_", return_summary = TRUE)
  added <- SummarizedExperiment::colData(out$data)
  expect_true(all(c("hl_QC__Doublets", "cell_type (merged)", "score") %in% names(added)))
  # A pull writes columns; the labels a session renames are cellucid_apply_session()'s.
  expect_identical(levels(added$cell_type), c("B cell", "T cell", "NK cell"))
  record <- S4Vectors::metadata(out$data)$cellucid
  expect_identical(record$pulled$hl_QC__Doublets$pulled_from, "history_golden.cellucid-session")
  expect_identical(record$gene_sets[["T cell markers"]]$genes, c("CD3E", "NKG7"))
  expect_identical(record$gene_sets[["T cell markers"]]$origin, "notebook")
})

test_that("the web app's exports pull onto a data frame in one call", {
  folder <- tempfile("exports_")
  dir.create(folder)
  writeLines(c("obs_name,cellucid_highlight__QC__Doublets", "kind,highlight", "categories,",
               paste0("cell-", 1:6, ",", c("true", "false", "true", "false", "false", "false"))),
             file.path(folder, "highlight.csv"))
  writeLines(c("obs_name,annotation", "kind,categorical", 'categories,"[""B"",""T""]"', "cell-1,T", "cell-2,B", "cell-6,T"),
             file.path(folder, "annotation.csv"))
  writeLines(c("obs_name,T score", "kind,continuous", "categories,", "cell-4,1.5", "cell-2,"), file.path(folder, "score.csv"))
  cellucid_write_gmt(list(T = "CD3E"), file.path(folder, "markers.gmt"))
  cells <- data.frame(n = 1:6, row.names = paste0("cell-", 1:6))
  pulled <- cellucid_pull(cells, folder, return_summary = TRUE)
  out <- pulled$data
  expect_identical(out$cellucid_highlight__QC__Doublets, c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE))
  expect_identical(as.character(out$annotation), c("T", "B", NA, NA, NA, "T"))
  expect_identical(levels(out$annotation), c("B", "T"))
  expect_equal(out[["T score"]], c(NA, NA, NA, 1.5, NA, NA))
  expect_identical(pulled$summary$gene_sets, list(T = "CD3E"))
  expect_identical(attr(out, "cellucid")$gene_sets$T$genes, "CD3E")
  # Again: the columns and gene sets it wrote are replaced, not conflicts.
  again <- cellucid_pull(out, folder, on_conflict = "suffix", return_summary = TRUE)
  expect_setequal(names(again$summary$columns), names(pulled$summary$columns))
  expect_identical(names(attr(again$data, "cellucid")$gene_sets), "T")
  writeLines(c("obs_name,x", "kind,continuous", "categories,", "cell-99,1"), file.path(folder, "bad.csv"))
  expect_round_trip_refusal(cellucid_pull(cells, file.path(folder, "bad.csv")), "pull-csv-cell-unknown")
  writeLines(c("obs_name,x", "cell-1,1"), file.path(folder, "bad.csv"))
  expect_round_trip_refusal(cellucid_pull(cells, file.path(folder, "bad.csv")), "pull-csv-header")
  writeLines(c("obs_name,x", "kind,continuous", "categories,", "cell-1,one"), file.path(folder, "bad.csv"))
  expect_round_trip_refusal(cellucid_pull(cells, file.path(folder, "bad.csv")), "pull-csv-number")
  writeLines(c("obs_name,x", "kind,label", "categories,", "cell-1,one"), file.path(folder, "bad.csv"))
  expect_round_trip_refusal(cellucid_pull(cells, file.path(folder, "bad.csv")), "pull-csv-kind")
})

test_that("a field's CSV keeps the field's category order and its empty categories", {
  # Taken from the rows, the categories would come in their order of first
  # appearance, and a category no cell holds would be lost.
  path <- tempfile(fileext = ".csv")
  writeLines(c("obs_name,stage", "kind,categorical",
               'categories,"[""Pre-endocrine"",""Progenitor"",""Endocrine"",""Unassigned""]"',
               "cell-1,Endocrine", "cell-2,Progenitor", "cell-3,Pre-endocrine", "cell-4,"), path)
  cells <- data.frame(n = 1:6, row.names = paste0("cell-", 1:6))
  out <- cellucid_pull(cells, path)
  expect_identical(levels(out$stage), c("Pre-endocrine", "Progenitor", "Endocrine", "Unassigned"))
  expect_identical(as.character(out$stage), c("Endocrine", "Progenitor", "Pre-endocrine", NA, NA, NA))
  # The categories row is the file's word on each column; anything else is refused.
  refusals <- list(
    list('categories,"[""a""]"', "cell-1,b", "pull-csv-category-unlisted"),
    list("categories,", "cell-1,a", "pull-csv-categories-missing"),
    list('categories,"[""a"",1]"', "cell-1,a", "pull-csv-categories-json"),
    list('categories,"[""a"""', "cell-1,a", "pull-csv-categories-json"),
    list('categories,"{""a"":1}"', "cell-1,a", "pull-csv-categories-json"),
    list('categories,"[""a"",""a""]"', "cell-1,a", "pull-csv-category-twice"),
    # A label is the categories row's exactly: " a" is not "a".
    list('categories,"[""a""]"', "cell-1, a", "pull-csv-category-unlisted")
  )
  for (refusal in refusals) {
    writeLines(c("obs_name,x", "kind,categorical", refusal[[1]], refusal[[2]]), path)
    expect_round_trip_refusal(cellucid_pull(cells, path), refusal[[3]])
  }
  writeLines(c("obs_name,x", "kind,continuous", 'categories,"[""a""]"', "cell-1,1"), path)
  expect_round_trip_refusal(cellucid_pull(cells, path), "pull-csv-categories-kind")
  # The two-row layout (no categories row) is not an obs-column CSV.
  writeLines(c("obs_name,x", "kind,categorical", "cell-1,a"), path)
  expect_round_trip_refusal(cellucid_pull(cells, path), "pull-csv-header")
})

# The files the web app, cellucid-python and this package each read in their
# round-trip tests (their home: the web repository's tests/fixtures/).
test_that("the shared round-trip fixtures are the web app's, byte for byte", {
  expect_shared_file("tests/testthat/fixtures/gene_sets.gmt", "tests/fixtures/gene-sets.gmt")
  expect_shared_file("tests/testthat/fixtures/obs_columns.csv", "tests/fixtures/obs-columns.csv")
})

test_that("the shared obs-column CSV fixture keeps every declared kind", {
  path <- cellucid_fixture_path("obs_columns.csv")
  cells <- data.frame(n = 1:6, row.names = c("c0", "c,1", "c2", "c3", "c4", "c5"))
  pulled <- cellucid_pull(cells, path, return_summary = TRUE)
  out <- pulled$data
  expect_identical(out$cellucid_highlight__QC__Doublets, c(TRUE, FALSE, TRUE, NA, FALSE, NA))
  # Labels that read as numbers, or as True/False, stay labels; the levels
  # are the categories row's, in its order (not the rows'), one no cell
  # holds among them. The apostrophe that keeps a spreadsheet from running a
  # label is not the label's.
  expect_identical(levels(out$leiden), c("10", "1", "0", "=SUM(1;2)", 'unused, "quoted"'))
  expect_identical(as.character(out$leiden), c("0", "1", "10", "=SUM(1;2)", NA, NA))
  expect_identical(levels(out$flag), c("False", "True"))
  expect_identical(as.character(out$flag), c("True", "False", "True", NA, "False", NA))
  expect_equal(out$score, c(0.5, NA, -1.25, 3, 1000, NA))
})

test_that("GMT files round trip, by the rules the web app and Python share", {
  path <- tempfile(fileext = ".gmt")
  cellucid_write_gmt(list(`T cells` = c("CD3E", "CD3D", "CD3E"), `B\tcells` = "MS4A1", `B\r\ncells` = "CD79A", `a  b` = "X"),
                     path, descriptions = list(`T cells` = "markers"))
  expect_identical(readLines(path), c("T cells\tmarkers\tCD3E\tCD3D", "B cells\t\tMS4A1", "B cells (2)\t\tCD79A", "a  b\t\tX"))
  expect_identical(cellucid_read_gmt(path),
                   list(`T cells` = c("CD3E", "CD3D"), `B cells` = "MS4A1", `B cells (2)` = "CD79A", `a  b` = "X"))
  # A file that is not there, and a folder that is not.
  for (missing in c(tempfile(fileext = ".gmt"), tempdir())) expect_round_trip_refusal(cellucid_read_gmt(missing), "pull-file-missing")
  expect_write_refusal(cellucid_write_gmt(list(a = "CD4"), file.path(tempfile("no_folder_"), "a.gmt")), "write-folder-missing")
  fixture <- cellucid_fixture_path("gene_sets.gmt")
  expect_identical(cellucid_read_gmt(fixture),
                   list(`T cells` = c("CD3E", "CD3D"), `Set 2` = "X", `T cells (2)` = "CD2", B = "MS4A1"))
})

test_that("gene sets of one name are named by one rule; a logical column is pushed as false/true", {
  sets <- cellucid:::.gene_sets_of(lapply(c("a", "b", "c"), function(id) {
    list(kind = "geneSet", id = id, meta = list(name = "T", description = "", genes = list(id), symbols = NULL, origin = "markers"))
  }))
  expect_identical(vapply(sets, `[[`, "", "name"), c("T", "T (2)", "T (3)"))
  # The names shown go beside the identifiers only when the viewer sent them
  # (a var column names the genes in its data mapping).
  named <- cellucid:::.gene_sets_of(list(list(kind = "geneSet", id = "g", meta = list(
    name = "S", description = "", genes = list("ENSG00000198851"), symbols = list("CD3E"), origin = "markers"
  ))))
  expect_identical(named[[1L]]$entry$genes, "ENSG00000198851")
  expect_identical(named[[1L]]$entry$symbols, "CD3E")
  expect_null(sets[[1L]]$entry$symbols)
  params <- cellucid:::.field_push_params(c(TRUE, FALSE, NA), "flag", 3, NULL)
  expect_identical(unlist(params$categories), c("false", "true"))
  expect_identical(params$values$values, c(1, 0, 255))
  expect_identical(params$values$type, "uint8")
})

test_that("a graph is any matrix of numbers, whatever class holds it and whether or not Matrix is loaded", {
  path <- matrix(0, 4, 4)
  path[cbind(1:3, 2:4)] <- path[cbind(2:4, 1:3)] <- c(1, 2, 3)
  sparse <- Matrix::Matrix(path, sparse = TRUE)
  general <- methods::as(sparse, "generalMatrix")
  held <- list(
    numbers = path, integers = `storage.mode<-`(path, "integer"), flags = path > 0, `missing values` = replace(path, 2, NA),
    symmetric = sparse, general = general, triangle = Matrix::triu(general), `by rows` = methods::as(general, "RsparseMatrix"),
    triplets = methods::as(general, "TsparseMatrix"), logical = general > 1,
    pattern = Matrix::sparseMatrix(i = 1:3, j = 2:4, dims = c(4, 4)), diagonal = Matrix::Diagonal(4), permutation = methods::as(4:1, "pMatrix"),
    dense = Matrix::Matrix(path, sparse = FALSE), `one row` = path[1, , drop = FALSE], `no rows` = path[0, ]
  )
  for (kind in names(held)) {
    values <- as.matrix(held[[kind]])
    storage.mode(values) <- "double"
    taken <- cellucid:::.as_dgcmatrix(held[[kind]])
    expect_identical(class(taken)[[1L]], "dgCMatrix", info = kind)
    expect_identical(unname(as.matrix(taken)), unname(values), info = kind)
  }
  expect_round_trip_refusal(cellucid:::.graph_push_params(letters, "k", 4, NULL), "push-graph-type")
  expect_round_trip_refusal(cellucid:::.graph_push_params(matrix("1", 4, 4), "k", 4, NULL), "push-graph-type")

  # An R that has loaded no package with Matrix: it knows none of its classes until something does.
  testthat::skip_on_cran()
  loaded <- getNamespaceInfo("cellucid", "path")
  tree <- file.exists(file.path(loaded, "R", "round-trip.R"))
  if (tree && !isNamespaceLoaded("pkgload")) testthat::skip("the source tree is loaded without pkgload")
  folder <- tempfile("graph_")
  dir.create(folder)
  script <- file.path(folder, "graph.R")
  saveRDS(list(path = path, loaded = loaded, libraries = .libPaths()), file.path(folder, "given.rds"))
  writeLines(c(
    "folder <- commandArgs(TRUE)",
    "given <- readRDS(file.path(folder, 'given.rds'))",
    ".libPaths(given$libraries)",
    if (tree) "pkgload::load_all(given$loaded, quiet = TRUE, helpers = FALSE, export_all = FALSE)" else "loadNamespace('cellucid')",
    "stopifnot(!isNamespaceLoaded('Matrix'))",
    "saveRDS(cellucid:::.graph_push_params(given$path, 'k', 4, NULL), file.path(folder, 'sent.rds'))"
  ), script)
  output <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(c(script, folder))), stdout = TRUE, stderr = TRUE))
  expect_true(file.exists(file.path(folder, "sent.rds")), info = paste(output, collapse = "\n"))
  expect_identical(readRDS(file.path(folder, "sent.rds")), cellucid:::.graph_push_params(path, "k", 4, NULL))
})

test_that("a pushed column is the field.push action, encoded as the protocol's binary action", {
  params <- cellucid:::.field_push_params(factor(c("a", NA, "b")), "k", 3, NULL)
  expect_identical(params$values$values, c(0, 255, 1))
  frame <- cellucid:::.encode_viewer_action("r1", "field.push", params)
  command <- binary_command(frame)
  expect_identical(command$params, list(key = "k", kind = "categorical", categories = list("a", "b"), n_obs = 3L,
                                        cells = NULL, values = c(0, 255, 1)))
  expect_identical(vapply(command$arrays, function(array) array$type, ""), "uint8")
  # Past 255 categories the codes are 16-bit, their largest value no category.
  wide <- cellucid:::.field_push_params(factor(c(paste0("c", 1:300), NA)), "k", 301, NULL)
  expect_identical(wide$values$type, "uint16")
  expect_identical(wide$values$values[[301L]], 65535)
  expect_round_trip_refusal(cellucid:::.field_push_params(c(1, Inf, 0), "k", 3, NULL), "push-column-infinite")
  expect_round_trip_refusal(cellucid:::.field_push_params(c(1, -1e39, NA), "k", 3, NULL), "push-column-float32")
  expect_round_trip_refusal(cellucid:::.embedding_push_params(matrix(c(1, 1e39, NA, 0), 2), "k", 2, NULL), "push-embedding-infinite")
  # A name two of the viewer's cells have says neither: nothing is given to the first. Every cell in order needs no name.
  twice <- c("a", "b", "a")
  expect_round_trip_refusal(cellucid:::.field_push_params(c(b = 1), "k", 3, twice), "push-viewer-names-twice")
  rows <- matrix(1:2, 1, dimnames = list("a", NULL))
  expect_round_trip_refusal(cellucid:::.embedding_push_params(rows, "k", 3, twice), "push-viewer-names-twice")
  expect_null(cellucid:::.field_push_params(c(a = 1, b = 2, a = 3), "k", 3, twice)$cells)
  # Names R cannot look up (the viewer shows a file) are refused, never read as an order.
  turned <- c(d = 4, c = 3, b = 2, a = 1)
  expect_round_trip_refusal(cellucid:::.field_push_params(turned, "k", 4, NULL), "push-viewer-names-unknown")
  expect_round_trip_refusal(cellucid:::.embedding_push_params(cbind(x = turned, y = turned), "k", 4, NULL), "push-viewer-names-unknown")
  # A graph by the names of its rows and columns, in any order; a side without names lists the cells as the other does.
  cells <- letters[1:4]
  path <- matrix(0, 4, 4, dimnames = list(cells, cells))
  path[cbind(1:3, 2:4)] <- path[cbind(2:4, 1:3)] <- c(1, 2, 3)
  expected <- cellucid:::.graph_push_params(unname(path), "k", 4, cells)
  mixed <- path[c(3, 1, 4, 2), c(3, 1, 4, 2)]
  rows <- mixed
  colnames(rows) <- NULL
  for (graph in list(mixed, rows, mixed[, cells], Matrix::Matrix(mixed, sparse = TRUE))) {
    expect_identical(cellucid:::.graph_push_params(graph, "k", 4, cells), expected)
  }
  expect_round_trip_refusal(cellucid:::.graph_push_params(mixed, "k", 4, NULL), "push-viewer-names-unknown")
  # Labels are categories in code-point order, as a file holds them, whatever the computer's locale.
  labels <- c("a", "B", "A_1", "A1", "b", NA)
  local({
    old <- Sys.getlocale("LC_COLLATE")
    on.exit(Sys.setlocale("LC_COLLATE", old))
    for (locale in c("C", "C.UTF-8", "en_US.UTF-8")) {
      suppressWarnings(Sys.setlocale("LC_COLLATE", locale))
      expect_identical(unlist(cellucid:::.field_push_params(labels, "k", 6, NULL)$categories), c("A1", "A_1", "B", "a", "b"), info = locale)
    }
  })
  expect_round_trip_refusal(cellucid:::.field_push_params(1:2, "k", 3, NULL), "push-cell-count")
  # Before the dataset's cell count is known (a file only the browser reads,
  # before the viewer said), the column names every cell in order and the
  # viewer refuses one of another length.
  unknown <- cellucid:::.field_push_params(c(0.5, 1), "k", NULL, NULL)
  expect_identical(unknown$n_obs, 2L)
  expect_null(unknown$cells)
})

test_that("Run All: a push and a data mapping sent before the viewer opened go once it connects, answered by the viewer", {
  skip_without_seurat()
  object <- pbmc_seurat()
  n <- ncol(object)
  viewer <- test_viewer(object, dataset_id = "p", dataset_name = "P")
  # As for a format only the browser reads: the cell count is not known yet.
  viewer$n_cells <- NULL
  score <- cellucid_push(viewer, seq_len(n) / n, key = "score")
  short <- cellucid_push(viewer, 1:2, key = "short")
  mapping <- cellucid_mapping_set(viewer, expression = "X")
  expect_identical(score$state, "waiting for the viewer")
  # One value per cell in order names no cell, which its answer says.
  expect_identical(get("record", envir = score, inherits = FALSE)$matched, "position")
  client <- ws_welcomed(viewer)
  sent <- lapply(1:3, function(i) ws_receive(client)$json)
  expect_identical(vapply(sent, function(command) command$action, ""), c("field.push", "field.push", "mapping.set"))
  expect_identical(sent[[1L]]$params$n_obs, as.integer(n))
  expect_identical(sent[[2L]]$params$n_obs, 2L)
  expect_identical(sent[[3L]]$params, list(expression = "X"))
  # The viewer refuses the column of another dataset, by its request.
  reason <- "The column \"short\" has 2 cells and this dataset 80 cells: it belongs to another dataset."
  ws_send_json(client, list(type = "command_error", command = "action", requestId = short$id, reason = reason,
                            code = "push-other-dataset", kind = "refused"))
  warned <- expect_warning(run_loop_until(function() short$done))
  expect_identical(conditionMessage(warned), paste0("The viewer did not take cellucid_push(): ", reason))
  refused <- expect_error(cellucid_action_result(short), class = "cellucid_action_refused")
  expect_identical(refused$code, "push-other-dataset")
  ws_close(client)
})
