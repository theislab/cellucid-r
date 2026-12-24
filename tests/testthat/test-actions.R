# The viewer's actions from R: the catalog the package carries (byte for byte
# the web repository's tests/fixtures/action-catalog.json, its home), the
# functions and help pages generated from it
# (tools/generate-actions.R), and how R values become an action's parameters.
# The viewer is played here by the frames R queues before its page connects
# (R/viewer-server.R .viewer_send_frame()), read as the viewer reads them.

# What to run once the catalog is the web app's again: the functions, help
# pages and exports are written from it.
.generate_actions <- ", then `Rscript tools/generate-actions.R` here"

catalog_path <- function() file.path(cellucid_repository_root(), "inst", "action_catalog.json")
read_catalog <- function() jsonlite::read_json(catalog_path(), simplifyVector = FALSE)

# A viewer that is running but whose page has not connected: what R sends
# waits in its queue, in order.
queued_viewer <- function(n_cells = 6L, cell_names = paste0("c", seq_len(n_cells))) {
  viewer <- new.env(parent = emptyenv())
  class(viewer) <- "cellucid_viewer"
  viewer$running <- TRUE
  viewer$queue <- list()
  viewer$action_requests <- list()
  viewer$session_requests <- list()
  viewer$hooks <- list()
  viewer$last <- list()
  viewer$n_cells <- n_cells
  viewer$cell_names <- cell_names
  viewer
}

last_sent <- function(viewer) sent_command(viewer$queue[[length(viewer$queue)]]$frame)

test_that("the action catalog is the web app's, byte for byte", {
  expect_shared_file("inst/action_catalog.json", "tests/fixtures/action-catalog.json", then = .generate_actions)
})

test_that("the package reads the catalog it carries", {
  catalog <- read_catalog()
  expect_identical(catalog$schema, 1L)
  expect_gt(length(catalog$actions), 100L)
  # The installed package reads the same file.
  expect_identical(names(cellucid:::.action_catalog()), vapply(catalog$actions, function(action) action$type, ""))
})

test_that("the generated functions, help pages and exports are the catalog's, fresh", {
  root <- cellucid_repository_root()
  catalog <- read_catalog()
  names <- vapply(catalog$actions, function(action) paste0("cellucid_", action$tool), "")
  namespace <- getNamespaceExports("cellucid")
  # One exported function per action, its first argument the viewer and then those the action requires, in its
  # order: what it is about comes first, as cellucid-python's methods take it by position. The others are given by
  # name alone.
  for (index in seq_along(names)) {
    expect_true(names[[index]] %in% namespace, info = names[[index]])
    required <- unlist(catalog$actions[[index]]$params$required)
    taken <- names(formals(get(names[[index]], envir = asNamespace("cellucid"))))
    expect_identical(sub("_$", "", taken[seq_len(2L + length(required))]), c("viewer", required, "..."), info = names[[index]])
    # The file of an action that writes one, or draws a picture, goes where R says.
    expect_identical("save_to" %in% taken, cellucid:::.writes_file(catalog$actions[[index]]), info = names[[index]])
  }
  if (!cellucid_is_source_checkout()) {
    # The generator is not in the built package (.Rbuildignore); the checkout
    # held the files below to it.
    expect_false(file.exists(file.path(root, "tools", "generate-actions.R")))
    return(invisible(NULL))
  }
  generator <- new.env()
  sys.source(file.path(root, "tools", "generate-actions.R"), envir = generator)
  files <- generator$render_actions(root)
  expect_setequal(names(files), c("R/actions-generated.R", "NAMESPACE", "_pkgdown.yml", file.path("man", paste0(names, ".Rd"))))
  stale <- character()
  for (path in names(files)) {
    on_disk <- readLines(file.path(root, path), warn = FALSE, encoding = "UTF-8")
    if (!identical(on_disk, enc2utf8(files[[path]]))) stale <- c(stale, path)
  }
  expect_identical(stale, character(), info = "run `Rscript tools/generate-actions.R` from the package root")
  # No page is left over from an action the catalog no longer has.
  expect_identical(generator$stale_pages(root, files), character())
})

test_that("a help page says one key of a parameter's forms once, with every value that tells them apart", {
  skip_if_not(cellucid_is_source_checkout(), "the generator is in the checkout only")
  generator <- new.env()
  sys.source(file.path(cellucid_repository_root(), "tools", "generate-actions.R"), envir = generator)
  text <- list(type = "string")
  form <- function(properties, required = names(properties)) list(type = "object", properties = properties, required = as.list(required))
  mode <- function(value) list(type = "string", const = value)
  items <- function(...) {
    said <- generator$describe_keys(list(oneOf = list(...)))
    keys <- strsplit(said, "\\item{", fixed = TRUE)[[1L]]
    stats::setNames(keys[-1L], sub("^\\\\code\\{([^}]*)\\}.*$", "\\1", keys[-1L]))
  }
  # {mode: "all"} or {mode: "subset", ids}: ids goes with the second alone.
  told <- items(form(list(mode = mode("all"))), form(list(mode = mode("subset"), ids = text)))
  expect_named(told, c("mode", "ids"))
  expect_true(all(vapply(c("\"all\"", "\"subset\""), grepl, TRUE, x = told[["mode"]], fixed = TRUE)))
  expect_match(told[["ids"]], "\"subset\"", fixed = TRUE)
  expect_no_match(told[["ids"]], "\"all\"", fixed = TRUE)
  # Forms told apart by the keys they need: none of those is required of every call.
  either <- items(form(list(entry = text, version = text), "entry"), form(list(file = text, sha256 = text)))
  expect_no_match(paste(either, collapse = " "), "Required", fixed = TRUE)
  expect_match(either[["version"]], "Optional", fixed = TRUE)
})

test_that("a generated name never takes a hand-written export's, and none takes an R reserved word", {
  root <- cellucid_repository_root()
  skip_if_not(cellucid_is_source_checkout(), "the generator is in the checkout only")
  generator <- new.env()
  sys.source(file.path(root, "tools", "generate-actions.R"), envir = generator)
  scratch <- tempfile("cellucid_generate_")
  dir.create(file.path(scratch, "inst"), recursive = TRUE)
  file.copy(catalog_path(), file.path(scratch, "inst", "action_catalog.json"))
  file.copy(file.path(root, "_pkgdown.yml"), file.path(scratch, "_pkgdown.yml"))
  namespace <- readLines(file.path(root, "NAMESPACE"), warn = FALSE)
  writeLines(c("export(cellucid_color_by)", namespace), file.path(scratch, "NAMESPACE"))
  refusal_check("generate_actions_error")(generator$render_actions(scratch), "export-name-taken")
  writeLines(namespace, file.path(scratch, "NAMESPACE"))
  expect_silent(generator$render_actions(scratch))
  # A parameter named as an R reserved word is the argument <name>_.
  expect_identical(generator$argument_name("in"), "in_")
  expect_true("in_" %in% names(formals(cellucid_analysis_run)))
  expect_identical(cellucid:::.action_param_name("in_"), "in")
  expect_identical(cellucid:::.action_param_name("field_"), "field_")
})

test_that("a generated function sends its action: required parameters, others only when given", {
  viewer <- queued_viewer()
  request <- cellucid_color_by(viewer, field = list(source = "obs", key = "cell_type"))
  expect_s3_class(request, "cellucid_action_request")
  command <- last_sent(viewer)
  expect_identical(command[c("type", "action")], list(type = "action", action = "color.by"))
  expect_identical(command$requestId, request$id)
  expect_identical(command$params, list(field = list(source = "obs", key = "cell_type")))
  expect_identical(request$state, "waiting for the viewer")
  expect_false(request$done)
  expect_null(request$step)
  expect_output(print(request), "<cellucid action color.by \\(a[0-9a-f]{16}\\): waiting for the viewer>")
  # Optional parameters are left out unless given; a default is the viewer's own.
  cellucid_history_get(viewer)
  expect_identical(last_sent(viewer)$params, structure(list(), names = character()))
  cellucid_history_get(viewer, all_branches = TRUE)
  expect_identical(last_sent(viewer)$params, list(all_branches = TRUE))
  # An array parameter is an array whatever its length; NULL is JSON null.
  cellucid_gene_set_save(viewer, "T cells", "CD3E")
  expect_identical(last_sent(viewer)$params, list(name = "T cells", genes = list("CD3E")))
  cellucid_gene_set_save(viewer, "T cells", c("CD3E", "CD3D"), description = "from R")
  expect_identical(last_sent(viewer)$params, list(name = "T cells", genes = list("CD3E", "CD3D"), description = "from R"))
  visibility <- cellucid_cells_visibility_set(viewer, NULL, TRUE)
  expect_identical(viewer$queue[[length(viewer$queue)]]$frame, paste0(
    "{\"type\":\"action\",\"requestId\":\"", visibility$id,
    "\",\"action\":\"cells.visibility.set\",\"params\":{\"cells\":null,\"visible\":true},\"turn\":null,\"turnLabel\":null}"
  ))
  # A reserved word's argument is sent under the parameter's own name.
  cellucid_analysis_run(viewer, "markers", in_ = 2)
  expect_identical(last_sent(viewer)$params, list(analysis = "markers", `in` = 2L))
  # A required parameter not given says which.
  error <- expect_action_argument_refusal(cellucid_color_by(viewer), "action-parameter-missing")
  expect_identical(conditionMessage(error), "cellucid_color_by() needs field: see ?cellucid_color_by.")
  expect_action_argument_refusal(cellucid_category_rename(viewer, list(source = "obs", key = "x"), "a"), "action-parameter-missing")
})

test_that("what an action does not require is given by its name, written whole", {
  viewer <- queued_viewer()
  sent <- length(viewer$queue)
  # A value that stands past what the action requires is never read as whichever argument comes there; it is not
  # evaluated either.
  expect_action_argument_refusal(cellucid_field_duplicate(viewer, "leiden", stop("read")), "action-parameter-unnamed")
  expect_action_argument_refusal(cellucid_compute_leiden(viewer, "all"), "action-parameter-unnamed")
  expect_action_argument_refusal(cellucid_field_duplicate(viewer, "leiden", name = "mine", "View 1"), "action-parameter-unnamed")
  expect_action_argument_refusal(cellucid_field_export(viewer, "leiden", "csv"), "action-parameter-unnamed")
  # Nor is a name the function has not, or has only the start of.
  expect_action_argument_refusal(cellucid_field_duplicate(viewer, "leiden", nam = "mine"), "action-parameter-unknown")
  expect_action_argument_refusal(cellucid_color_by(viewer, colour = "leiden"), "action-parameter-unknown")
  expect_action_argument_refusal(cellucid_history_undo(viewer, steps = 2), "action-parameter-unknown")
  expect_length(viewer$queue, sent)
  # By name in any order, before or after what is required; a comma before the closing parenthesis is no argument.
  cellucid_field_duplicate(viewer, name = "mine", "leiden", )
  expect_identical(last_sent(viewer)$params, list(field = list(source = "obs", key = "leiden"), name = "mine"))
})

test_that("cells are R's: 1-based positions, TRUE/FALSE or names, sent as 0-based original positions in order", {
  viewer <- queued_viewer()
  cellucid_highlight_cells(viewer, c(3, 1), label = "Two")
  command <- last_sent(viewer)
  expect_identical(command$params, list(label = "Two", cells = c(2, 0)))
  expect_identical(vapply(command$arrays, function(array) array$type, ""), "uint32")
  cellucid_highlight_cells(viewer, c("c6", "c2"))
  expect_identical(last_sent(viewer)$params$cells, c(5, 1))
  cellucid_highlight_cells(viewer, c(FALSE, TRUE, TRUE, FALSE, FALSE, TRUE))
  expect_identical(last_sent(viewer)$params$cells, c(1, 2, 5))
  cellucid_highlight_cells(viewer, factor("c4"))
  expect_identical(last_sent(viewer)$params$cells, 3)
  # TRUE/FALSE, or positions, that name their cells are read by the names, in whatever order they stand.
  flags <- c(c6 = TRUE, c5 = FALSE, c4 = FALSE, c3 = FALSE, c2 = TRUE, c1 = FALSE)
  for (named in list(flags, which(flags), as.list(flags), flags[1:5])) {
    cellucid_highlight_cells(viewer, named)
    expect_identical(last_sent(viewer)$params$cells, c(5, 1), info = deparse(named))
  }
  # What is selected in the viewer is its cells.
  cellucid_highlight_cells(viewer, list(cells = c(5, 1), cell_names = c("c5", "c1"), source = "lasso"))
  expect_identical(last_sent(viewer)$params$cells, c(4, 0))
  # Nothing selected is no cell, which the viewer refuses in those words; NULL is no value of the action's.
  cellucid_highlight_cells(viewer, NULL)
  expect_identical(as.numeric(last_sent(viewer)$params$cells), numeric())
  # In a oneOf (cells, or NULL for every cell) the cells take the x-cells form.
  cellucid_cells_visibility_set(viewer, 2:3, visible = FALSE)
  expect_identical(last_sent(viewer)$params, list(visible = FALSE, cells = c(1, 2)))
  count <- length(viewer$queue)
  refused <- list(
    list(c(2, 2), "action-cells-twice"),
    list(c("c1", "c1"), "action-cells-twice"),
    list(7, "cells-not-in-dataset"),
    list(0, "cells-not-in-dataset"),
    list(1.5, "action-cells-type"),
    list(NA_real_, "action-cells-type"),
    list(c(TRUE, FALSE), "action-cells-mask"),
    list(c(TRUE, NA, FALSE, FALSE, FALSE, FALSE), "action-cells-mask"),
    list("nope", "cells-not-in-dataset"),
    list(list(1, "a"), "action-cells-type")
  )
  for (case in refused) expect_action_argument_refusal(cellucid_highlight_cells(viewer, case[[1L]]), case[[2L]], info = deparse(case[[1L]]))
  # Nothing refused was sent.
  expect_length(viewer$queue, count)
  # Names need the cell names of an object; positions do for a file.
  file_viewer <- queued_viewer(n_cells = NULL, cell_names = NULL)
  for (named in list("c1", flags, which(flags))) {
    expect_action_argument_refusal(cellucid_highlight_cells(file_viewer, named), "action-cells-names", info = deparse(named))
  }
  cellucid_highlight_cells(file_viewer, 4294967296)
  expect_identical(last_sent(file_viewer)$params$cells, 4294967295)
  # Repeated names in the object cannot name one cell.
  twice <- queued_viewer(n_cells = 3L, cell_names = c("a", "a", "b"))
  expect_action_argument_refusal(cellucid_highlight_cells(twice, "a"), "action-cells-names")
  cellucid_highlight_cells(twice, "b")
  expect_identical(last_sent(twice)$params$cells, 2)
})

test_that("one cell beside its category is R's: a 1-based position or a name, sent as its 0-based position", {
  # A root as an option of kind `cell` is a parameter (the web app's definitions/analysis.js): a field, a
  # category of it, and one cell (`x-cell`) by its original position or NULL for the category's earliest.
  root <- list(
    type = list("object", "null"), additionalProperties = FALSE, required = list("field", "category"),
    properties = list(
      field = list(type = "string", minLength = 1L, `x-array` = "obs"),
      category = list(type = "string", minLength = 1L),
      cell = list(type = list("integer", "null"), minimum = 0L, `x-cell` = TRUE)
    )
  )
  roots <- list(type = "array", items = root)
  viewer <- queued_viewer()
  value <- function(x, schema = root) .action_value(viewer, x, schema, "root")
  expect_identical(value(list(field = "clusters", category = "Ductal", cell = 5)), list(field = "clusters", category = "Ductal", cell = 4))
  expect_identical(value(list(field = "clusters", category = "Ductal", cell = "c3"))$cell, 2)
  expect_identical(value(list(field = "clusters", category = "Ductal", cell = 2L))$cell, 1)
  expect_identical(value(list(field = "clusters", category = "Ductal", cell = NULL)), list(field = "clusters", category = "Ductal", cell = NULL))
  expect_identical(value(list(field = "clusters", category = "Ductal")), list(field = "clusters", category = "Ductal"))
  expect_identical(
    value(list(list(field = "c", category = "A", cell = "c6"), list(field = "c", category = "B")), roots),
    list(list(field = "c", category = "A", cell = 5), list(field = "c", category = "B"))
  )
  for (case in list(list(7, "cells-not-in-dataset"), list(0, "cells-not-in-dataset"), list("nope", "cells-not-in-dataset"),
                    list(c(1, 2), "action-cell-one"), list(TRUE, "action-cell-one"))) {
    expect_action_argument_refusal(value(list(field = "clusters", category = "Ductal", cell = case[[1L]])), case[[2L]], info = deparse(case[[1L]]))
  }
  # The help says how R takes it.
  if (cellucid_is_source_checkout()) {
    generator <- new.env()
    sys.source(file.path(cellucid_repository_root(), "tools", "generate-actions.R"), envir = generator)
    expect_match(generator$describe_keys(root), "One cell: its 1-based position or its cell name", fixed = TRUE)
    expect_identical(generator$r_value(list(field = "c", category = "A", cell = 4), root), "list(field = \"c\", category = \"A\", cell = 5)")
  }
})

test_that("a file of one's own goes by its name and content, and sets named here by the form that holds their names", {
  viewer <- queued_viewer()
  folder <- tempfile("files_")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE))
  path <- file.path(folder, "my model.pkl")
  # Any bytes, and more than one line of base64: a model is a binary file.
  bytes <- as.raw(rep(0:255, 3L))
  writeBin(bytes, path)
  own <- cellucid_library_file(path)
  cellucid_compute_celltypist(viewer, model = own)
  model <- last_sent(viewer)$params$model
  expect_identical(names(model), c("file", "content"))
  expect_identical(model$file, "my model.pkl")
  expect_match(model$content, "^[A-Za-z0-9+/]+=*$")
  expect_identical(jsonlite::base64_dec(model$content), bytes)
  cellucid_analysis_enrichment_set(viewer, options = list(geneSets = own))
  expect_identical(last_sent(viewer)$params$options$geneSets, model)
  # Printed by its name, never by its bytes.
  expect_output(print(own), "^<cellucid library file my model.pkl>$")
  expect_argument_refusal(cellucid_library_file(file.path(folder, "none.gmt")), "argument-file-missing")

  # A set of one gene is a list of one, in whichever of the option's forms holds its names.
  cellucid_analysis_enrichment_set(viewer, options = list(geneSets = list(name = "mine", sets = list(list(name = "T", genes = "CD3D")))))
  expect_identical(last_sent(viewer)$params$options$geneSets, list(name = "mine", sets = list(list(name = "T", genes = list("CD3D")))))
})

test_that("a field given as a text alone is the column of the cells of that name", {
  viewer <- queued_viewer()
  leiden <- list(source = "obs", key = "leiden")
  cellucid_color_by(viewer, field = "leiden")
  expect_identical(last_sent(viewer)$params$field, leiden)
  cellucid_category_rename(viewer, field = factor("leiden"), category = "0", name = "T")
  expect_identical(last_sent(viewer)$params$field, leiden)
  cellucid_cells_values(viewer, cells = 1:2, fields = c("leiden", "phase"))
  expect_identical(last_sent(viewer)$params$fields, list(leiden, list(source = "obs", key = "phase")))
  cellucid_color_by(viewer, field = list(source = "var", key = "CD3D"))
  expect_identical(last_sent(viewer)$params$field, list(source = "var", key = "CD3D"))
})

test_that("genes given as a vector alone are a named set", {
  viewer <- queued_viewer()
  genes <- list("CD3D", "CD3E")
  cellucid_compute_score_genes(viewer, gene_list = c("CD3D", "CD3E"))
  expect_identical(last_sent(viewer)$params$gene_list, list(name = "score", genes = genes))
  cellucid_compute_score_genes(viewer, gene_list = genes, key_added = "T cells")
  expect_identical(last_sent(viewer)$params$gene_list, list(name = "T cells", genes = genes))
  cellucid_compute_score_genes(viewer, gene_list = "CD3D")
  expect_identical(last_sent(viewer)$params$gene_list, list(name = "score", genes = genes[1L]))
  # A published set is asked by its name: the viewer reads its genes.
  published <- list(name = "Interferon gamma response", library = "hallmark-human")
  cellucid_compute_score_genes(viewer, gene_list = published)
  expect_identical(last_sent(viewer)$params$gene_list, published)
  cellucid_compute_score_genes_cell_cycle(viewer, s_genes = factor("MCM5"), g2m_genes = list(name = "mine", genes = c("CD3D", "CD3E")))
  expect_identical(last_sent(viewer)$params$s_genes, list(name = "s_genes", genes = list("MCM5")))
  expect_identical(last_sent(viewer)$params$g2m_genes, list(name = "mine", genes = genes))
})

test_that("a column takes its value type: codes of a factor, 0/1, whole numbers, numbers", {
  viewer <- queued_viewer()
  push <- function(values, kind = "continuous", categories = NULL) {
    cellucid_field_push(viewer, key = "k", kind = kind, categories = categories, n_obs = 6L, cells = NULL, values = values)
    command <- last_sent(viewer)
    list(values = command$params$values, type = command$arrays[[1L]]$type, params = command$params)
  }
  sent <- push(factor(c("a", NA, "b", "a", "b", "b")), "categorical", c("a", "b"))
  expect_identical(sent$type, "uint8")
  expect_identical(sent$values, c(0, 255, 1, 0, 1, 1))
  expect_identical(sent$params$categories, list("a", "b"))
  expect_null(sent$params$cells)
  sent <- push(factor(c(paste0("x", 1:300), NA))[1:6], "categorical", paste0("x", 1:300))
  expect_identical(sent$type, "uint16")
  sent <- push(c(TRUE, FALSE, TRUE, TRUE, FALSE, FALSE))
  expect_identical(sent[c("values", "type")], list(values = c(1, 0, 1, 1, 0, 0), type = "uint8"))
  sent <- push(c(0L, 3L, 255L, 0L, 1L, 2L))
  expect_identical(sent$type, "uint8")
  sent <- push(c(0L, 3L, 256L, 0L, 1L, 2L))
  expect_identical(sent$type, "uint16")
  sent <- push(c(0L, 3L, 70000L, 0L, 1L, 2L))
  expect_identical(sent$type, "uint32")
  sent <- push(c(-1L, 3L, 7L, 0L, 1L, 2L))
  expect_identical(sent$type, "float64")
  sent <- push(c(0.5, NA, -2, 1e10, 0, 1))
  expect_identical(sent$type, "float64")
  expect_true(is.nan(sent$values[[2L]]))
  expect_identical(sent$values[-2L], c(0.5, -2, 1e10, 0, 1))
  expect_action_argument_refusal(push(c(1L, NA, 2L, 3L, 4L, 5L)), "action-values-missing")
  expect_action_argument_refusal(push(c(TRUE, NA, TRUE, TRUE, FALSE, FALSE)), "action-values-missing")
  expect_action_argument_refusal(push(c(1, Inf, 2, 3, 4, 5)), "action-values-infinite")
  expect_action_argument_refusal(push(c("a", "b")), "action-values-type")
  # Values named by cell may stand in another order than the cells: cellucid_push() reads the names.
  expect_action_argument_refusal(push(c(c6 = 1, c5 = 2, c4 = 3, c3 = 4, c2 = 5, c1 = 6)), "action-values-names")
  # A matrix has two orders to be flattened in, R's own (by column) not the rows' the viewer reads: refused, never sent
  # with each cell at another's coordinates.
  expect_action_argument_refusal(
    cellucid_embedding_push(viewer, key = "X", n_obs = 6L, cells = NULL, dimensions = 2L, values = matrix(1:12, 6L)),
    "action-values-type"
  )
  # The neighbors of a graph are the rows a sparse matrix holds, from 0, a cell as often as it is a neighbor.
  ring <- Matrix::sparseMatrix(i = c(2, 6, 1, 3, 2, 4, 3, 5, 4, 6, 1, 5), p = 2 * (0:6), x = 1, dims = c(6L, 6L))
  cellucid_graph_push(viewer, key = "ring", n_obs = 6L, cells = NULL, indptr = ring@p, indices = ring@i, data = ring@x)
  expect_identical(last_sent(viewer)$params$indices, as.numeric(ring@i))
  # Cells of a column: x-cells too.
  cellucid_field_push(viewer, key = "k", kind = "continuous", categories = NULL, n_obs = 6L, cells = c("c2", "c5"),
                      values = c(1.5, 2.5))
  expect_identical(last_sent(viewer)$params$cells, c(1, 4))
})

test_that("cellucid_act() sends any action by its type, a newer viewer's too", {
  viewer <- queued_viewer()
  request <- cellucid_act(viewer, "highlight.cells", cells = 2:3, page = "Notebook")
  expect_identical(last_sent(viewer)$params, list(page = "Notebook", cells = c(1, 2)))
  expect_identical(request$action, "highlight.cells")
  # A parameter named like the start of cellucid_act()'s own arguments is a
  # parameter (`view` is not partly `viewer`).
  cellucid_act(viewer, "view.focus", view = 2)
  expect_identical(last_sent(viewer)$params, list(view = 2L))
  cellucid_act(viewer, "analysis.run", analysis = "markers", in_ = 1)
  expect_identical(last_sent(viewer)$params, list(analysis = "markers", `in` = 1L))
  # An action the catalog does not describe goes as JSON of its shape.
  cellucid_act(viewer, "future.thing", a = c(1, 2), b = list(c = "d"), e = NULL, f = I("one"))
  expect_identical(last_sent(viewer)$params, list(a = list(1L, 2L), b = list(c = "d"), e = NULL, f = list("one")))
  expect_action_argument_refusal(cellucid_act(viewer, "colorby"), "protocol-action-type")
  expect_action_argument_refusal(cellucid_act(viewer, "color.by", list(source = "obs")), "action-parameter-unnamed")
  expect_action_argument_refusal(cellucid_act(viewer, "x.y", a = 1, a = 2), "action-parameter-twice")
  expect_action_argument_refusal(cellucid_act(viewer, "x.y", a = NA), "action-value-missing")
  error <- expect_action_argument_refusal(cellucid_act(viewer, "x.y", a = list(b = Inf)), "action-value-not-finite")
  # The sentence names the value where it stands.
  expect_identical(conditionMessage(error), "a$b must be a finite number.")
  expect_action_argument_refusal(cellucid_act(viewer, "x.y", a = mean), "action-value-type")
  expect_action_argument_refusal(cellucid_act(viewer, "x.y", a = stats::setNames(list(1, 2), c("b", ""))), "action-list-names")
  expect_argument_refusal(cellucid_act("not a viewer", "x.y"), "argument-viewer")
  viewer$running <- FALSE
  expect_viewer_refusal(cellucid_act(viewer, "camera.reset", view = "live"), "viewer-stopped")
})

test_that("an answer reaches its request; a refusal stops its collection, and is said when nobody waits", {
  viewer <- queued_viewer()
  request <- cellucid_history_get(viewer)
  deliver <- function(type, payload) cellucid:::.deliver_event(viewer, list(type = type, payload = payload))
  outcome <- list(head = "s4", steps = list(list(id = "s0", label = "Opened")))
  deliver("action_result", list(requestId = request$id, step = NULL, unrecorded = NULL, outcome = outcome))
  expect_true(request$done)
  expect_identical(request$state, "answered")
  expect_identical(cellucid_action_result(request, timeout = 0), outcome)
  expect_identical(viewer$last$action_result$outcome, outcome)
  change <- cellucid_camera_reset(viewer, "live")
  deliver("action_result", list(requestId = change$id, step = list(id = "s5", label = "Reset the camera"), unrecorded = NULL, outcome = NULL))
  # A step, or a read, warns nothing.
  expect_no_warning(expect_null(cellucid_action_result(change)))
  expect_null(change$unrecorded)
  expect_null(request$unrecorded)
  expect_identical(change$step, list(id = "s5", label = "Reset the camera"))
  expect_output(print(change), "answered, step s5: Reset the camera")
  refused <- cellucid_category_rename(viewer, list(source = "obs", key = "cell_type"), "T", "T cells")
  said <- expect_warning(
    deliver("command_error", list(command = "action", requestId = refused$id, reason = "There is no category \"T\".",
                                  code = "no-such-category", kind = "no-target"))
  )
  expect_identical(conditionMessage(said), "The viewer did not take cellucid_category_rename(): There is no category \"T\".")
  expect_identical(refused$state, "refused")
  # The refusal's rule and kind, as the viewer named them; its words are the viewer's.
  condition <- expect_error(cellucid_action_result(refused), class = "cellucid_action_refused")
  expect_identical(list(condition$code, condition$kind), list("no-such-category", "no-target"))
  expect_identical(condition$reason, "There is no category \"T\".")
  expect_output(print(refused), "refused: There is no category")
  # An action the viewer's words name is this package's function of it; a name of the data (quoted) is left as it is.
  named <- cellucid_analysis_communication_get(viewer)
  told <- expect_warning(deliver("command_error", list(
    command = "action", requestId = named$id, code = "compute-no-interactions", kind = NULL,
    reason = "\u201ccompute_liana\u201d holds none: compute one first (compute_liana), see compute_result() and my_compute_liana."
  )))
  expect_true(grepl("(cellucid_compute_liana())", conditionMessage(told), fixed = TRUE))
  expect_identical(
    expect_error(cellucid_action_result(named), class = "cellucid_action_refused")$reason,
    "\u201ccompute_liana\u201d holds none: compute one first (cellucid_compute_liana()), see cellucid_compute_result() and my_compute_liana."
  )
  # A handler of command_error takes the refusal instead of the warning.
  caught <- NULL
  cellucid_on(viewer, "command_error", function(event) caught <<- event)
  other <- cellucid_act(viewer, "x.y")
  expect_no_warning(deliver("command_error", list(command = "action", requestId = other$id, reason = "Unknown action x.y.",
                                                  code = NULL, kind = NULL)))
  expect_identical(caught$requestId, other$id)
  # Stopping the viewer answers every open request: none will come.
  open <- cellucid_camera_reset(viewer, "live")
  cellucid:::.stop_action_requests(viewer)
  expect_viewer_refusal(cellucid_action_result(open), "viewer-stopped")
  # In a notebook a cell cannot wait: it says what to do instead.
  notebook <- queued_viewer()
  notebook$widget <- new.env()
  pending <- cellucid_camera_reset(notebook, "live")
  expect_viewer_refusal(cellucid_action_result(pending), "viewer-not-answered")
  expect_argument_refusal(cellucid_action_result(list()), "argument-request")
  expect_argument_refusal(cellucid_action_result(pending, timeout = -1), "argument-timeout")
})

# The viewer's answer to `request`: the file it wrote as `name` (NULL: none), then its outcome.
deliver_file <- function(viewer, request, name, outcome = list(file = name), content = "<svg/>") {
  if (!is.null(name)) {
    cellucid:::.deliver_event(viewer, list(type = "action_file", payload = list(requestId = request$id, name = name), body = charToRaw(content)))
  }
  cellucid:::.deliver_event(viewer, list(type = "action_result", payload = list(
    requestId = request$id, step = NULL, unrecorded = NULL, outcome = outcome
  )))
}

test_that("save_to places the file of an action, or a picture, on this computer", {
  folder <- tempfile("saved_")
  dir.create(folder)
  folder <- normalizePath(folder, winslash = "/")
  on.exit(unlink(folder, recursive = TRUE))
  viewer <- queued_viewer()
  # Where the file is, below the folder, once it holds what the viewer wrote.
  saved <- function(request, name, content = "<svg/>") {
    deliver_file(viewer, request, name, content = content)
    outcome <- cellucid_action_result(request, timeout = 0)
    expect_identical(outcome$file, name)
    expect_identical(readChar(outcome$saved, 100L), content)
    sub(paste0(folder, "/"), "", outcome$saved, fixed = TRUE)
  }
  # The ending is the format of an action that takes one; a format asked for stands.
  exported <- cellucid_analysis_export(viewer, analysis = "markers", save_to = file.path(folder, "a", "Markers.SVG"))
  commands <- lapply(viewer$queue, function(queued) sent_command(queued$frame))
  expect_identical(vapply(commands, `[[`, "", "type"), c("take_files", "action"))
  expect_identical(vapply(commands, `[[`, "", "requestId"), rep(exported$id, 2L))
  expect_identical(commands[[2L]]$params, list(analysis = "markers", format = "svg"))
  expect_identical(saved(exported, "markers.svg"), "a/Markers.SVG")
  # A path without an ending gets the file's; a file there is replaced.
  expect_identical(saved(cellucid_figure_export(viewer, save_to = file.path(folder, "umap")), "Demo.svg", "one"), "umap.svg")
  expect_identical(saved(cellucid_figure_export(viewer, save_to = file.path(folder, "umap.svg")), "Demo.svg", "two"), "umap.svg")
  expect_identical(saved(cellucid_history_anndata_save(viewer, save_to = file.path(folder, "copy")), "Demo.zarr.zip"), "copy.zarr.zip")
  # Into a folder, there or named as one, under the file's own name, numbered where that is taken.
  expect_identical(saved(cellucid_figure_export(viewer, save_to = file.path(folder, "a")), "Demo.svg"), "a/Demo.svg")
  expect_identical(saved(cellucid_figure_export(viewer, save_to = file.path(folder, "a")), "Demo.svg"), "a/Demo (2).svg")
  expect_identical(saved(cellucid_act(viewer, "figure.export", .save_to = paste0(folder, "/b/")), "Demo.svg"), "b/Demo.svg")
  # A picture is the answer itself, so the page is asked for nothing more; its bytes go to the file only.
  viewer$queue <- list()
  picture <- cellucid_view_picture(viewer, save_to = file.path(folder, "view.png"))
  expect_length(viewer$queue, 1L)
  deliver_file(viewer, picture, NULL, list(png = jsonlite::base64_enc(charToRaw("PNG")), width = 640L))
  expect_identical(cellucid_action_result(picture, timeout = 0), list(width = 640L, saved = file.path(folder, "view.png")))
  expect_identical(readChar(file.path(folder, "view.png"), 100L), "PNG")
  # From here, wherever this session works when the file arrives.
  home <- setwd(folder)
  relative <- tryCatch(cellucid_figure_export(viewer, save_to = "here.svg"), finally = setwd(home))
  expect_identical(saved(relative, "Demo.svg"), "here.svg")
  expect_length(list.files(folder, "partial$", recursive = TRUE, all.files = TRUE), 0L)
})

test_that("save_to is refused before anything is sent, or says why there is no file", {
  folder <- tempfile("saved_")
  dir.create(folder)
  folder <- normalizePath(folder, winslash = "/")
  on.exit(unlink(folder, recursive = TRUE))
  writeLines("one", file.path(folder, "file"))
  viewer <- queued_viewer()
  expect_action_argument_refusal(cellucid_act(viewer, "fields.list", .save_to = folder), "action-writes-no-file")
  expect_argument_refusal(cellucid_cells_export(viewer, save_to = 7), "argument-path")
  expect_argument_refusal(cellucid_cells_export(viewer, save_to = " "), "argument-path")
  expect_argument_refusal(cellucid_cells_export(viewer, save_to = file.path(folder, "file", "cells.csv")), "argument-path")
  expect_action_argument_refusal(cellucid_cells_export(viewer, save_to = file.path(folder, "cells.tsv")), "argument-save-to-ending")
  expect_action_argument_refusal(cellucid_cells_export(viewer, format = "csv", save_to = file.path(folder, "cells.h5ad")), "argument-save-to-ending")
  # A folder nobody may write in is told before the viewer draws the figure.
  shut <- file.path(folder, "shut")
  dir.create(shut, mode = "0500")
  if (file.access(shut, 2L) != 0L) {
    expect_write_refusal(cellucid_figure_export(viewer, save_to = file.path(shut, "umap.svg")), "write-not-allowed")
  }
  unlink(shut, recursive = TRUE)
  expect_length(viewer$queue, 0L)
  expect_length(viewer$action_requests, 0L)

  # What it failed by is said when the file arrives, and raised as it is; the answer after it changes nothing.
  fails <- function(request, name, class, code, outcome = list(file = name)) {
    said <- NULL
    withCallingHandlers(deliver_file(viewer, request, name, outcome), warning = function(condition) {
      said <<- c(said, conditionMessage(condition))
      invokeRestart("muffleWarning")
    })
    expect_length(said, 1L)
    refusal_check(class)(cellucid_action_result(request, timeout = 0), code)
  }
  # An action that takes no format writes the one it has.
  fails(cellucid_field_export(viewer, "leiden", save_to = file.path(folder, "leiden.txt")), "leiden.csv", "cellucid_argument_error", "argument-save-to-ending")
  # An action that answers without a file (a report as text).
  fails(cellucid_history_report(viewer, as = "text", save_to = file.path(folder, "report.html")), NULL, "cellucid_viewer_error", "viewer-no-file", list(html = "<html>"))
  dir.create(file.path(folder, "taken.svg"))
  fails(cellucid_figure_export(viewer, save_to = file.path(folder, "taken")), "Demo.svg", "cellucid_write_error", "write-not-moved")
  expect_setequal(list.files(folder, all.files = TRUE, no.. = TRUE), c("file", "taken.svg"))
})

test_that("a change that made no step says why: kept on its request, warned when collected", {
  viewer <- queued_viewer()
  deliver <- function(type, payload) cellucid:::.deliver_event(viewer, list(type = type, payload = payload))
  sentences <- cellucid_read_fixture("viewer_protocol.json")$action$unrecorded
  expect_identical(as.list(cellucid:::.viewer_action_unrecorded), sentences)
  for (reason in names(sentences)) {
    change <- cellucid_color_by(viewer, list(source = "obs", key = "cell_type"))
    expect_null(change$unrecorded)
    deliver("action_result", list(requestId = change$id, step = NULL, unrecorded = reason, outcome = list(field = "cell_type")))
    expect_null(change$step)
    expect_identical(change$unrecorded, reason)
    expect_output(print(change), paste0("answered, no step: ", reason), fixed = TRUE)
    caught <- NULL
    outcome <- withCallingHandlers(
      cellucid_action_result(change, timeout = 0),
      cellucid_action_not_recorded = function(condition) {
        caught <<- condition
        invokeRestart("muffleWarning")
      }
    )
    expect_identical(outcome, list(field = "cell_type"))
    expect_s3_class(caught, c("cellucid_action_not_recorded", "warning", "condition"))
    expect_identical(conditionMessage(caught), paste0("cellucid_color_by(): ", sentences[[reason]]))
    expect_identical(caught$unrecorded, reason)
    expect_null(conditionCall(caught))
  }
})

test_that("a gene named otherwise than the data do is said: kept on its request, a message when collected", {
  viewer <- queued_viewer()
  sentence <- "\"PD-1\" is \"PDCD1\" in this dataset."
  change <- cellucid_color_by(viewer, list(source = "var", key = "PD-1"))
  cellucid:::.deliver_event(viewer, list(type = "action_result", payload = list(
    requestId = change$id, step = list(id = "s1", label = "Colored by PDCD1"), unrecorded = NULL, said = sentence, outcome = NULL
  )))
  expect_identical(change$said, sentence)
  caught <- expect_message(expect_null(cellucid_action_result(change, timeout = 0)), class = "cellucid_action_names")
  expect_identical(conditionMessage(caught), paste0("cellucid_color_by(): ", sentence, "\n"))
  expect_identical(caught$said, sentence)
  header <- list(type = "action_result", requestId = "r1", step = NULL, unrecorded = NULL)
  answer <- function(said) cellucid:::.decode_action_result(c(header, list(said = said)), charToRaw("null"))
  expect_identical(answer(list(sentence))$said, sentence)
  expect_identical(answer(list())$said, character())
  for (said in list(NULL, sentence, list(3), list(""))) expect_error(answer(said), class = "error")
})

test_that("the catalog is the one the web app's action definitions make now", {
  # Against the definitions themselves, not only the web app's committed file.
  expect_identical(cellucid_rendered_by_web("scripts/generate-action-catalog.mjs", "renderActionCatalog"),
                   readChar(catalog_path(), file.size(catalog_path()), useBytes = TRUE),
                   info = paste0("Run `", cellucid_sync_shared_files, "` in the web repository (cellucid)", .generate_actions, "."))
})
