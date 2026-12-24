# The AnnData round-trip matrix in R: the cases of the shared case table
# (fixtures/anndata_round_trip.json, written by the web repository's
# scripts/generate-round-trip-cases.mjs) whose driver is cellucid-r, run as a
# person runs them. Their inputs are the web repository's
# tests/fixtures/round-trip/ files (an .rds or .rda of a Seurat object or a
# SingleCellExperiment); a step is cellucid's apply of each of the case's
# entries of a golden session, or cellucid_prepare(); a reader is the object
# itself (sce, seurat: each element in its R home, with the values the golden
# says, and Seurat's own calls on it) or anndataR (the prepared store read
# back). Expectations are the table's, made from the goldens; the values come
# from the golden's expected file and the session itself, never from the
# table. A case's `open` marks name what an open defect holds back: each must
# fail, and one that passes fails the case as an unrecorded fix.
#
# The tier comes from CELLUCID_ROUND_TRIP_TIER: core (tools/test-core.R),
# else full.

round_trip_table <- function() {
  jsonlite::read_json(testthat::test_path("fixtures", "anndata_round_trip.json"), simplifyVector = FALSE)
}

# The cases this package's driver runs at the current tier.
round_trip_cases <- function(table = round_trip_table()) {
  tier <- Sys.getenv("CELLUCID_ROUND_TRIP_TIER", "full")
  tiers <- switch(tier, core = "core", full = c("core", "full"), heavy = c("core", "full", "heavy"),
                  stop("CELLUCID_ROUND_TRIP_TIER must be core, full or heavy, not ", tier, ".", call. = FALSE))
  Filter(function(kase) identical(kase$driver, "cellucid-r") && kase$tier %in% tiers, table$cases)
}

# A golden of the table (golden, mudata, categoricals): its session read, its
# expected file, and each apply entry by name. The package's copies of the
# web repository's files (history_golden/, names with underscores). Read once a
# process (golden_once(), helper-golden-session.R), as every case uses it.
round_trip_golden <- function(table, id) golden_once(paste0("round-trip:", id), function() {
  files <- table$sessions[[id]]
  # history-golden-mudata.expected.json is history_golden_mudata.expected.json: the name's dashes, not its extension's.
  copy <- function(name) testthat::test_path("fixtures", "history_golden", paste0(gsub("-", "_", sub("\\..*$", "", name)), sub("^[^.]*", "", name)))
  expected <- jsonlite::read_json(copy(files$expected), simplifyVector = FALSE)
  list(id = id, path = copy(files$session), session = cellucid_read_session(copy(files$session)), expected = expected,
       entries = stats::setNames(expected$apply$sequence, vapply(expected$apply$sequence, function(entry) entry$name, "")))
})

# The object an input fixture holds (the web repository's tests/fixtures/).
round_trip_input <- function(input) {
  path <- do.call(cellucid_sibling_file, c(list("cellucid", "tests", "fixtures"), as.list(strsplit(input$fixture, "/")[[1L]])))
  if (identical(input$format, "rda")) {
    held <- new.env()
    return(get(load(path, envir = held)[[1L]], envir = held))
  }
  readRDS(path)
}

# The packages of the classes `value` holds, in its slots and elements too:
# an R file names the package of each class in it. A file written by a newer
# release can name a package an older one does not have (Seqinfo, its own
# package from Bioconductor 3.22 on, holds the seqinfo of every
# SingleCellExperiment's rowRanges), and no release before it reads the file.
round_trip_class_packages <- function(value) {
  packages <- attr(attr(value, "class"), "package")
  parts <- attributes(value)
  parts$class <- NULL
  if (is.list(value)) parts <- c(unclass(value), parts)
  for (part in parts) if (!is.environment(part) && !is.function(part)) packages <- c(packages, round_trip_class_packages(part))
  unique(packages)
}

# A plan's rows as the shared expected plans write them.
plan_rows <- function(plan) {
  rows <- plan$rows
  lapply(seq_len(nrow(rows)), function(at) list(
    kind = rows$kind[[at]], domain = rows$domain[[at]], name = rows$name[[at]],
    column = if (is.na(rows$column[[at]])) NULL else rows$column[[at]], from = as.list(rows$from[[at]]),
    cells = if (is.na(rows$cells[[at]])) NULL else rows$cells[[at]], status = rows$status[[at]],
    note = if (is.na(rows$note[[at]])) NULL else rows$note[[at]]
  ))
}

as_json_value <- function(value) jsonlite::parse_json(jsonlite::toJSON(value, auto_unbox = TRUE, null = "null", digits = NA),
                                                       simplifyVector = FALSE)

# A value of expected.json as R holds it: an array ({shape, values}) a vector
# or an array of its shape, a list of numbers a vector.
expected_value <- function(value) {
  if (!is.list(value)) return(value)
  if (!is.null(value$shape) && !is.null(value$values)) {
    shape <- as.integer(unlist(value$shape))
    # A float array's NaN is null in JSON (PCA's mean and std outside the selection), its infinity a name (the log2 of
    # no edge at all): each a number again here, as written.
    infinity <- c(Infinity = Inf, `-Infinity` = -Inf)
    values <- unlist(lapply(value$values, function(entry) {
      if (is.null(entry)) NaN else if (is.character(entry) && entry %in% names(infinity)) infinity[[entry]] else entry
    }))
    if (length(shape) > 1L) {
      # Each value's place, the last axis running fastest.
      places <- as.matrix(expand.grid(lapply(rev(shape), seq_len)))[, rev(seq_along(shape)), drop = FALSE]
      held <- array(values, dim = shape)
      held[places] <- values
      return(held)
    }
    # An array of one value is kept as one (array(x, 1)), told from a scalar, as the apply keeps it (.computed_record).
    return(if (identical(shape, 1L)) array(values, dim = 1L) else values)
  }
  lapply(value, expected_value)
}

# A sparse matrix of expected.json ({$sparse: "csr", shape, indptr, indices, data}) as a dense matrix.
expected_sparse <- function(value) {
  shape <- as.integer(unlist(value$shape))
  indptr <- as.integer(unlist(value$indptr))
  dense <- matrix(0, shape[[1L]], shape[[2L]])
  rows <- rep(seq_len(shape[[1L]]), diff(indptr))
  dense[cbind(rows, as.integer(unlist(value$indices)) + 1L)] <- as.double(unlist(value$data))
  dense
}

# A column of expected.json (its values, null where a row holds none) as R
# writes it: NA there, the values by their dtype, labels as a factor.
expected_column <- function(element) {
  if (!is.null(element$categories)) {
    categories <- unlist(element$categories)
    codes <- as.integer(unlist(element$codes))
    return(factor(categories[ifelse(codes < 0L, NA, codes + 1L)], levels = categories))
  }
  values <- element$values
  missing <- vapply(values, is.null, logical(1L))
  kind <- element$encoding %||% element$dtype
  out <- switch(kind,
    bool = , `nullable-boolean` = rep(NA, length(values)),
    int32 = , `nullable-integer` = rep(NA_integer_, length(values)),
    rep(NA_real_, length(values))
  )
  out[!missing] <- unlist(values[!missing])
  out
}

# Rows of expected.json (a list of rows, null for a row of no values) as a
# matrix, NaN for a row of none and for a null value.
expected_rows <- function(rows, width) {
  out <- matrix(NaN, length(rows), width)
  for (at in seq_along(rows)) {
    if (is.null(rows[[at]])) next
    out[at, ] <- vapply(rows[[at]], function(value) if (is.null(value)) NaN else as.double(value), 0)
  }
  out
}

# An analysis's record of expected.json (uns['rank_genes_groups'],
# uns['enrichment']) as R holds one: a record array a data frame, one column a
# group; a data frame one named by its rows; every other part itself. A number
# there is none of (null) is NaN.
expected_analysis <- function(record) {
  column <- function(item) unlist(lapply(item$values, function(value) if (is.null(value)) NaN else value))
  frame <- function(columns, row_names = NULL) {
    out <- data.frame(stats::setNames(lapply(columns, column), vapply(columns, function(item) item$name, "")), check.names = FALSE)
    if (!is.null(row_names)) rownames(out) <- unlist(row_names)
    out
  }
  lapply(record, function(part) {
    if (!is.null(part[["$records"]])) return(frame(part[["$records"]]$fields))
    if (!is.null(part[["$frame"]])) return(frame(part[["$frame"]]$columns, part[["$frame"]]$index))
    part
  })
}

# Numbers as float32 holds them: a session's field values and a viewer's
# copies are float32, which R widens without change.
round_trip_float32 <- function(values) {
  out <- readBin(writeBin(as.double(values), raw(), size = 4L, endian = "little"), "double", n = length(values), size = 4L, endian = "little")
  out[is.na(values)] <- NA_real_
  out
}

# --- Where an element is in an R object ------------------------------------------------

# An element's path (`rna:obs/total_counts`) as list(slot, key, modality).
round_trip_element <- function(path) {
  modality <- NULL
  if (grepl("^[^/]+:", path)) {
    modality <- sub(":.*$", "", path)
    path <- sub("^[^:]+:", "", path)
  }
  list(slot = sub("/.*$", "", path), key = sub("^[^/]+/", "", path), modality = modality)
}

# The value an R object holds for the element at `path` in its R home (the
# structure table's rHomes: meta.data or colData, the feature metadata,
# reductions or reducedDims, their loadings and standard deviations, graphs
# or colPairs, misc or metadata), found by the name cellucid gives it there;
# NULL when the object holds none. `structure` names a computed element's
# structure, NULL for the object's own.
round_trip_held <- function(object, path, structure = NULL) {
  element <- c(round_trip_element(path), list(structure = structure))
  seurat <- methods::is(object, "Seurat")
  latent <- NULL
  if ((element$slot == "varm" && !identical(structure, "varm.table")) || identical(structure, "uns.decomposition")) {
    latent <- cellucid:::.computed_place(object, list(slot = "obsm", key = round_trip_components(object, path), modality = element$modality,
                                                      structure = "obsm.latent"))
  }
  place <- cellucid:::.computed_place(object, element, latent)
  if (!is.null(place$reason)) return(NULL)
  held <- cellucid:::.computed_held(object, place)
  if (is.null(held) || !held$exact) return(NULL)
  name <- held$name
  frame_of <- function(frame) {
    switch(frame$where,
      seurat = object[[frame$name]][[]],
      main = SummarizedExperiment::rowData(object),
      altexp = SummarizedExperiment::rowData(SingleCellExperiment::altExp(object, frame$name))
    )
  }
  switch(place$at,
    obs = (if (seurat) methods::slot(object, "meta.data") else SummarizedExperiment::colData(object))[[name]],
    feature = {
      values <- frame_of(place$frame)[[name]]
      if (!is.null(values) && is.null(dim(values))) names(values) <- place$frame$rows
      values
    },
    reduction = {
      if (seurat) {
        reduction <- methods::slot(object, "reductions")[[name]]
        structure(methods::slot(reduction, "cell.embeddings"), columns = methods::slot(reduction, "misc")$columns)
      } else {
        embedding <- SingleCellExperiment::reducedDim(object, name)
        if (is.data.frame(embedding)) embedding <- structure(as.matrix(embedding), columns = colnames(embedding))
        embedding
      }
    },
    loadings = if (seurat) methods::slot(methods::slot(object, "reductions")[[name]], "feature.loadings") else
      attr(SingleCellExperiment::reducedDim(object, name), "rotation", exact = TRUE),
    layer = if (seurat) SeuratObject::LayerData(object[[place$frame$name]], name) else
      SummarizedExperiment::assay(cellucid:::.object_experiment(object, place$frame), name),
    graph = if (seurat) methods::slot(object, "graphs")[[name]] else SingleCellExperiment::colPair(object, name, asSparse = TRUE),
    record = ,
    decomposition = {
      value <- if (seurat) methods::slot(object, "misc")[[name]] else S4Vectors::metadata(object)[[name]]
      if (identical(place$at, "decomposition") && !is.null(value)) {
        reduction <- if (seurat) methods::slot(object, "reductions")[[place$reduction]] else SingleCellExperiment::reducedDim(object, place$reduction)
        attr(value, "spread") <- if (seurat) list(stdev = methods::slot(reduction, "stdev")) else
          list(percentVar = attr(reduction, "percentVar", exact = TRUE))
      }
      value
    }
  )
}

# --- An element against the golden -----------------------------------------------------

# "" when `actual` is `wanted`, else a sentence naming the element.
round_trip_differs <- function(name, actual, wanted, source = "the golden") {
  same <- isTRUE(all.equal(actual, wanted, tolerance = 0, check.attributes = FALSE)) &&
    identical(typeof(actual), typeof(wanted))
  if (same) return("")
  shown <- function(value) substr(paste(utils::capture.output(utils::str(value, vec.len = 4)), collapse = " "), 1L, 200L)
  paste0(name, ": ", shown(actual), " where ", source, " holds ", shown(wanted))
}

# A categorical column (a factor) against categories and each cell's code.
round_trip_labels <- function(name, column, categories, codes) {
  if (!is.factor(column)) return(paste0(name, ": not a factor"))
  labels <- ifelse(codes < 0L, NA_character_, categories[pmax(codes, 0L) + 1L])
  round_trip_differs(name, list(levels(column), as.character(column)), list(as.character(categories), labels))
}

# A graph of the object against the session's own (every entry, by the
# result's cells) and the golden's fingerprint of it.
round_trip_graph <- function(name, graph, want, carried, n) {
  if (is.null(graph) || !methods::is(graph, "sparseMatrix")) return(paste0(name, ": not a sparse matrix"))
  graph <- methods::as(methods::as(methods::as(graph, "CsparseMatrix"), "generalMatrix"), "dMatrix")
  failures <- character()
  if (!identical(dim(graph), as.integer(unlist(want$shape)))) failures <- c(failures, paste("shape", paste(dim(graph), collapse = "x")))
  if (length(graph@x) != want$nnz) failures <- c(failures, paste("nnz", length(graph@x)))
  rows <- methods::as(graph, "RsparseMatrix")
  if (!identical(as.integer(rows@p), as.integer(unlist(want$indptr)))) failures <- c(failures, "indptr")
  if (sum(as.numeric(rows@j)) != as.numeric(want$index_sum)) failures <- c(failures, "index sum")
  # Every entry against the session's own: its rows and columns placed on the result's cells.
  if (!is.null(carried)) {
    parts <- carried$element$parts
    shape <- as.integer(unlist(carried$element$literals$shape))
    at <- if (is.null(carried$cells)) seq_len(n) else as.integer(carried$cells) + 1L
    indptr <- as.vector(parts$indptr)
    line <- rep(seq_len(shape[[1L]]), diff(indptr))
    other <- as.vector(parts$indices) + 1L
    by_row <- identical(carried$element$literals$format, "csr")
    wanted <- Matrix::sparseMatrix(i = at[if (by_row) line else other], j = at[if (by_row) other else line],
                                   x = as.double(as.vector(parts$data)), dims = c(n, n))
    if (!isTRUE(all.equal(as.matrix(graph), as.matrix(wanted), tolerance = 0, check.attributes = FALSE))) {
      failures <- c(failures, "entries differ from the session's")
    }
  }
  if (length(failures) == 0L) "" else paste0(name, ": ", paste(failures, collapse = ", "))
}

# Counts without their ambient RNA (genes x cells) against the golden's reading of them: how many, their sum, and
# every one of some cells.
round_trip_layer <- function(name, value, want) {
  layer <- methods::as(methods::as(methods::as(value, "CsparseMatrix"), "generalMatrix"), "dMatrix")
  failures <- character()
  if (!identical(rev(dim(layer)), as.integer(unlist(want$shape)))) failures <- c(failures, paste("shape", paste(rev(dim(layer)), collapse = "x")))
  if (length(layer@x) != want$nnz) failures <- c(failures, paste("nnz", length(layer@x)))
  if (!isTRUE(all.equal(sum(layer@x), as.double(want$data_sum), tolerance = 1e-9))) failures <- c(failures, paste("sum", sum(layer@x)))
  for (cell in names(want$rows)) {
    take <- seq.int(layer@p[[as.integer(cell) + 1L]] + 1L, length.out = diff(layer@p)[[as.integer(cell) + 1L]])
    row <- want$rows[[cell]]
    if (!identical(layer@i[take], as.integer(unlist(row$indices))) || !identical(layer@x[take], as.double(unlist(row$data)))) {
      failures <- c(failures, paste("cell", cell))
    }
  }
  if (length(failures) == 0L) "" else paste0(name, ": ", paste(failures, collapse = ", "))
}

# The obsm key of the components whose loadings, or whose record, the element `path` is: those of the result that
# wrote it, as the object records its results; X_pca for loadings the object holds of its own.
round_trip_components <- function(object, path) {
  records <- Filter(function(record) path %in% unlist(record$keys), cellucid::cellucid_computed_applied(object))
  if (length(records) == 0L) return("X_pca")
  elements <- lapply(unlist(records[[length(records)]]$keys), round_trip_element)
  Filter(function(element) identical(element$slot, "obsm"), elements)[[1L]]$key
}

# The session's own element `key` of the result `id`, with the cells it was computed on.
round_trip_carried <- function(golden, id, key) {
  result <- golden$session$computed[[id]]
  if (is.null(result) || is.null(result$elements[[key]])) return(NULL)
  list(element = result$elements[[key]], cells = result$cells)
}

# The result an element is held under at the end of the case: the expectation's, else the last the golden records it under.
round_trip_result_of <- function(golden, held) {
  if (!is.null(held$result)) return(held$result)
  records <- Filter(function(record) held$key %in% unlist(record$keys), golden$expected$computed$record)
  if (length(records) == 0L) return(NULL)
  records[[length(records)]]$id
}

# The golden's values of the cells of the modality of `name` (a vector, or a matrix of rows of cells) on the `n` cells
# the object holds: NA for a cell the modality did not measure.
round_trip_on_cells <- function(name, wanted, n, golden) {
  modality <- round_trip_element(name)$modality
  if (is.null(modality) || NROW(wanted) == n) return(wanted)
  dataset <- golden$expected$dataset
  at <- match(unlist(dataset$obs_names), unlist(dataset$mod[[modality]]$obs_names))
  if (is.matrix(wanted)) wanted[at, , drop = FALSE] else wanted[at]
}

# A computed element against computed.elements of the golden's expected file.
round_trip_computed <- function(object, name, held, golden) {
  want <- golden$expected$computed$elements[[held$key]] %||% golden$expected$computed$replaced[[1L]][[held$key]]
  if (is.null(want)) return(paste0(name, ": the golden holds no such computed element"))
  structure <- held$structure
  value <- round_trip_held(object, name, structure)
  if (is.null(value)) return(paste0(name, ": absent"))
  n <- golden$expected$dataset$n_obs
  if (!is.null(want$categories)) {
    codes <- round_trip_on_cells(name, as.integer(unlist(want$codes)), length(value), golden)
    return(round_trip_labels(name, value, unlist(held$categories %||% want$categories), codes))
  }
  if (!is.null(want$encoding) || !is.null(want$dtype)) {
    wanted <- expected_column(want)
    if (identical(round_trip_element(name)$slot, "obs")) wanted <- round_trip_on_cells(name, wanted, length(value), golden)
    return(round_trip_differs(name, unname(if (is.factor(value)) as.character(value) else value), wanted))
  }
  if (!is.null(want$table)) {
    # A table of rows of its own: its columns in their order; a labeling's categories by the names an apply gave them.
    wanted <- lapply(want$table, expected_column)
    names(wanted) <- vapply(want$table, function(column) column$name, "")
    for (labels in unlist(want$labels)) {
      renamed <- wanted[[labels]] %in% names(held$names)
      wanted[[labels]][renamed] <- unlist(held$names)[wanted[[labels]][renamed]]
    }
    return(round_trip_differs(name, as.list(value), wanted))
  }
  if (!is.null(want$of)) return(round_trip_layer(name, value, want))
  if (!is.null(want$nnz)) {
    return(round_trip_graph(name, value, want, round_trip_carried(golden, round_trip_result_of(golden, held), held$key), n))
  }
  if (identical(structure, "varm.loadings")) {
    rows <- expected_rows(want$rows, as.integer(unlist(want$shape))[[2L]])
    genes <- unlist(golden$expected$dataset$var_names %||% golden$expected$dataset$mod[[round_trip_element(name)$modality]]$var_names)
    used <- rowSums(rows != 0) > 0
    return(round_trip_differs(name, list(rownames(value), unname(as.matrix(value))), list(genes[used], rows[used, , drop = FALSE])))
  }
  if (!is.null(want$rows)) {
    width <- as.integer(unlist(want$shape))[[2L]]
    wanted <- expected_rows(want$rows, width)
    if (!is.null(want$columns)) {
      columns <- if (identical(structure, "varm.table")) colnames(value) else attr(value, "columns", exact = TRUE) %||% colnames(value)
      if (!identical(as.character(columns), as.character(unlist(want$columns)))) {
        return(paste0(name, ": columns ", paste(columns, collapse = ", ")))
      }
    }
    # A layer holds its cells as columns.
    value <- if (identical(structure, "layers.normalized")) t(as.matrix(value)) else as.matrix(value)
    if (round_trip_element(name)$slot %in% c("obsm", "layers")) wanted <- round_trip_on_cells(name, wanted, nrow(value), golden)
    return(round_trip_differs(name, unname(value), wanted))
  }
  if (identical(structure, "uns.cells")) return(round_trip_differs(name, as.vector(value), unlist(want$value)))
  if (identical(structure, "uns.abstraction")) {
    failures <- character()
    if (!setequal(names(value), names(want$value))) failures <- c(failures, paste("parts", paste(names(value), collapse = ", ")))
    for (part in intersect(names(want$value), names(value))) {
      wanted <- want$value[[part]]
      why <- if (is.list(wanted) && !is.null(wanted$`$sparse`)) {
        if (!methods::is(value[[part]], "sparseMatrix")) paste(part, "not sparse") else round_trip_differs(part, as.matrix(value[[part]]), expected_sparse(wanted))
      } else {
        round_trip_differs(part, value[[part]], expected_value(wanted))
      }
      if (nzchar(why)) failures <- c(failures, why)
    }
    return(if (length(failures) == 0L) "" else paste0(name, ": ", paste(failures, collapse = "; ")))
  }
  record <- value
  spread <- attr(record, "spread", exact = TRUE)
  attr(record, "spread") <- NULL
  why <- round_trip_differs(name, record, expected_value(want$value))
  if (nzchar(why) || is.null(spread)) return(why)
  # A decomposition's variance on its reduction: Seurat's stdev, a reducedDim's percentVar.
  variance <- expected_value(want$value)
  round_trip_differs(paste0(name, " (on its reduction)"), unname(unlist(spread)),
                     if (!is.null(spread$stdev)) sqrt(variance$variance) else 100 * variance$variance_ratio)
}

# The session's states at each entry of the golden through the case's last,
# the latest first: a highlight group or a field an earlier entry wrote stays
# on the object when a later step no longer holds it.
round_trip_states <- function(golden, entry_name) {
  through <- match(entry_name, names(golden$entries))
  lapply(rev(golden$entries[seq_len(through)]), function(entry) {
    cellucid_step_state(cellucid_history(golden$session, entry$expect[[1L]]), entry$expect[[3L]])
  })
}

# A highlight group's or user field's column against the session's own value
# (`row`: the column the plan names it by), in the latest state that holds it.
round_trip_domain <- function(object, name, held, golden, states, n) {
  value <- round_trip_held(object, name)
  if (is.null(value)) return(paste0(name, ": absent"))
  if (identical(held$kind, "gene-set")) {
    at <- as.integer(sub(".*\\[(\\d+)\\].*", "\\1", held$from)) + 1L
    column <- Filter(function(each) identical(each$name, round_trip_element(name)$key), golden$expected$apply$sequence[[at]]$var_columns)
    if (length(column) == 0L) return("")
    return(round_trip_differs(name, unname(value), unlist(column[[1L]]$values), "the session"))
  }
  if (identical(held$kind, "analysis-result")) {
    return(round_trip_differs(name, value, expected_analysis(golden$expected$apply$analyses[[held$key]]), "the session"))
  }
  if (identical(held$kind, "highlight")) {
    for (page in unlist(lapply(states, function(state) state$highlights$pages), recursive = FALSE)) {
      for (group in page$groups) {
        if (!identical(cellucid:::.highlight_column(page$name, page$id, group$label, group$id), held$row)) next
        wanted <- rep(FALSE, n)
        wanted[as.integer(unlist(group$cells)) + 1L] <- TRUE
        return(round_trip_differs(name, as.logical(value), wanted, "the session"))
      }
    }
    return(paste0(name, ": the session holds no such group"))
  }
  fields <- Filter(function(field) !isTRUE(field$deleted) && identical(field$key, held$row),
                   unlist(lapply(states, function(state) state[["field-overlays"]]$userFields), recursive = FALSE))
  if (length(fields) == 0L) return(paste0(name, ": the session holds no such field"))
  field <- fields[[1L]]
  if (identical(field$kind, "category")) {
    part <- cellucid:::.session_column_part(field$codes, names(cellucid:::.session_code_types), n, "codes")
    codes <- rep(-1L, n)
    at <- if (is.null(part$cells)) seq_len(n) else as.integer(part$cells) + 1L
    placed <- as.integer(part$values)
    placed[placed == cellucid:::.session_code_types[[part$type]]] <- -1L
    codes[at] <- placed
    return(round_trip_labels(name, value, vapply(field$categories, cellucid:::.category_label, ""), codes))
  }
  part <- cellucid:::.session_column_part(field$values, "Float32Array", n, "values")
  wanted <- rep(NA_real_, n)
  wanted[if (is.null(part$cells)) seq_len(n) else as.integer(part$cells) + 1L] <- as.double(part$values)
  wanted[is.nan(wanted)] <- NA_real_
  round_trip_differs(name, round_trip_float32(value), round_trip_float32(wanted), "the session")
}

# An element of the dataset's own (renamed, relabelled as the applies left it) against the golden's dataset.
round_trip_own <- function(object, name, held, golden) {
  dataset <- golden$expected$dataset
  value <- round_trip_held(object, name)
  if (is.null(value)) return(paste0(name, ": absent"))
  element <- round_trip_element(held$key)
  if (!identical(held$from, "dataset")) {
    # A column an apply wrote as the object then holds it (the categoricals golden's own).
    at <- as.integer(sub(".*\\[(\\d+)\\].*", "\\1", held$from)) + 1L
    want <- golden$expected$apply$sequence[[at]]$obs[[element$key]]
    return(round_trip_labels(name, value, unlist(want$categories), as.integer(unlist(want$codes))))
  }
  switch(element$slot,
    obs = {
      own <- dataset$obs[[element$key]]
      round_trip_labels(name, value, unlist(held$categories %||% own$categories), as.integer(unlist(own$codes)))
    },
    var = round_trip_differs(name, as.character(unname(value)), as.character(unlist(dataset$var[[element$key]]))),
    obsm = {
      wanted <- do.call(rbind, lapply(dataset$obsm[[element$key]], function(row) as.double(unlist(row))))
      round_trip_differs(name, round_trip_float32(unname(as.matrix(value))), round_trip_float32(wanted))
    },
    ""
  )
}

# Each element the expectation names, against the golden, and each it took
# off, absent; the record of computed results names each computed element
# under its result; the first apply's record is the golden's. Answers
# failures by element: c(<path> = <why>).
round_trip_object_failures <- function(object, kase, expectation, golden) {
  failures <- character()
  fail <- function(name, why) if (nzchar(why)) failures[[name]] <<- why
  n <- golden$expected$dataset$n_obs
  cells <- if (methods::is(object, "Seurat")) colnames(object) else colnames(object)
  if (!identical(as.character(cells), as.character(unlist(golden$expected$dataset$obs_names)))) fail("obs_names", "obs_names: not the golden's cells in its order")
  states <- round_trip_states(golden, expectation$through)
  for (name in names(expectation$elements)) {
    held <- expectation$elements[[name]]
    why <- tryCatch(switch(held$content,
      own = round_trip_own(object, name, held, golden),
      computed = round_trip_computed(object, name, held, golden),
      domain = round_trip_domain(object, name, held, golden, states, n),
      record = if (length(cellucid:::.object_record(object)) > 0L) "" else paste0(name, ": absent"),
      paste0(name, ": no comparison for ", held$content)
    ), error = function(error) paste0(name, ": ", conditionMessage(error)))
    fail(name, why)
  }
  for (name in names(expectation$absent)) {
    held <- expectation$absent[[name]]
    present <- tryCatch(!is.null(round_trip_held(object, name, held$structure)), error = function(error) FALSE)
    if (present) fail(name, paste0(name, ": still here after the apply took it off (", held$gone, if (!is.null(held$to)) paste0(" to ", held$to), ")"))
  }
  # The record of computed results names every computed element held, under its result, and no other.
  record <- cellucid_computed_applied(object)
  keys <- stats::setNames(lapply(record, function(entry) unlist(entry$keys)), vapply(record, function(entry) entry$id, ""))
  for (id in names(keys)) {
    for (key in keys[[id]]) {
      if (is.null(expectation$elements[[key]])) fail(key, paste0(key, ": cellucid$computed names it under ", id, ", yet the case holds no such element"))
    }
  }
  for (name in names(expectation$elements)) {
    held <- expectation$elements[[name]]
    if (!identical(held$content, "computed") || name %in% names(failures)) next
    if (!name %in% keys[[round_trip_result_of(golden, held) %||% ""]]) {
      fail(name, paste0(name, ": held, yet cellucid$computed does not name it under its result"))
    }
  }
  # The first apply that wrote is recorded as the golden says it, by this package.
  provenance <- golden$expected$apply$provenance
  if (!is.null(provenance) && length(kase$steps) == 1L) {
    first <- cellucid_history_applied(object)[[1L]]
    first$renamed <- lapply(first$renamed, function(entry) {
      entry["column"] <- list(entry$column)
      entry
    })
    for (key in names(provenance)) {
      if (!identical(as_json_value(first[[key]]), provenance[[key]])) fail(paste0("provenance.", key), paste0("history_applied's first apply: ", key, " differs from the golden's"))
    }
    if (!identical(first$package, "r")) fail("provenance.package", paste0("history_applied's first apply is by ", first$package, ", not r"))
  }
  failures
}

# --- Seurat's own calls on the object --------------------------------------------------

# A call this machine cannot make (a tool it lacks): the call is not run, so
# it neither passes nor fails, and the case says so (round_trip_held_open).
round_trip_not_run <- function(why) {
  stop(structure(class = c("round_trip_not_run", "error", "condition"), list(message = why, call = NULL)))
}

# Each Seurat call the structure table names for an element the case holds
# (consumers.seurat), run on the object: list(failures, not_run), each by
# element. A call this driver does not know fails, so a structure that gains
# one is run here too.
round_trip_seurat_calls <- function(object, expectation, structures) {
  failures <- character()
  not_run <- character()
  calls <- list(
    `FetchData(vars=)` = function(name, element) SeuratObject::FetchData(object, vars = name),
    `FetchData(layer=)` = function(name, element) {
      assay <- object[[element$modality %||% SeuratObject::DefaultAssay(object)]]
      SeuratObject::FetchData(object, vars = paste0(SeuratObject::Key(assay), rownames(assay)[[1L]]), layer = name)
    },
    `DimPlot(group.by=)` = function(name, element) Seurat::DimPlot(object, group.by = name, reduction = round_trip_any_reduction(object)),
    `FeaturePlot(features=)` = function(name, element) Seurat::FeaturePlot(object, features = name, reduction = round_trip_any_reduction(object)),
    `assay[[]]` = function(name, element) {
      assay <- element$modality %||% SeuratObject::DefaultAssay(object)
      if (!element$key %in% names(object[[assay]][[]])) stop("the assay's feature metadata has no ", element$key)
    },
    `VariableFeatures()` = function(name, element) {
      if (length(SeuratObject::VariableFeatures(object[[element$modality %||% SeuratObject::DefaultAssay(object)]])) == 0L) stop("no variable features")
    },
    `Embeddings(reduction=)` = function(name, element) SeuratObject::Embeddings(object, reduction = name),
    `DimPlot(reduction=)` = function(name, element) Seurat::DimPlot(object, reduction = name),
    `FindNeighbors(reduction=)` = function(name, element) {
      Seurat::FindNeighbors(object, reduction = name, dims = seq_len(min(5L, ncol(SeuratObject::Embeddings(object, name)))), verbose = FALSE)
    },
    `Loadings(reduction=)` = function(name, element) SeuratObject::Loadings(object, reduction = name),
    `Stdev(reduction=)` = function(name, element) SeuratObject::Stdev(object, reduction = name),
    `FindClusters(graph.name=)` = function(name, element) Seurat::FindClusters(object, graph.name = name, verbose = FALSE),
    `RunUMAP(graph=)` = function(name, element) {
      # Seurat runs UMAP on a graph through Python's umap-learn only: not run where no Python with it is found.
      why <- round_trip_umap_python()
      if (nzchar(why)) round_trip_not_run(why)
      Seurat::RunUMAP(object, graph = name, umap.method = "umap-learn", verbose = FALSE)
    },
    `Graphs()` = function(name, element) if (!name %in% SeuratObject::Graphs(object)) stop("Graphs() does not name it"),
    `Misc(slot=)` = function(name, element) if (is.null(SeuratObject::Misc(object, slot = name))) stop("Misc() holds none")
  )
  for (path in names(expectation$elements)) {
    held <- expectation$elements[[path]]
    if (is.null(held$structure)) next
    element <- round_trip_element(path)
    for (consumer in structures$structures[[held$structure]]$consumers$seurat) {
      run <- calls[[consumer$call]]
      if (is.null(run)) {
        failures[[path]] <- paste0(path, ": this driver runs no Seurat call ", consumer$call)
        next
      }
      name <- round_trip_seurat_name(object, path, held$structure, consumer$call)
      ran <- tryCatch({
        drawn <- suppressWarnings(suppressMessages(run(name, element)))
        if (methods::is(drawn, "ggplot")) suppressWarnings(suppressMessages(ggplot2::ggplot_build(drawn)))
        ""
      }, round_trip_not_run = function(skipped) {
        not_run[[path]] <<- paste0(path, ": ", consumer$call, " not run (", conditionMessage(skipped), ")")
        ""
      }, error = function(error) paste0(path, ": ", consumer$call, " on ", name, ": ", conditionMessage(error)))
      if (nzchar(ran)) failures[[path]] <- ran
    }
  }
  list(failures = failures, not_run = not_run)
}

# Whether reticulate runs a Python with umap-learn (CELLUCID_UMAP_PYTHON, else
# CELLUCID_PYTHON, else python3), looked for once a run: "" when
# it does, else why not. Never reticulate's own choice: it would download an
# interpreter of its own.
round_trip_umap <- new.env()
round_trip_umap_python <- function() {
  if (is.null(round_trip_umap$why)) {
    python <- optional_python("import umap, sklearn, scipy, numpy", c("CELLUCID_UMAP_PYTHON", "CELLUCID_PYTHON"), "umap-learn")
    round_trip_umap$why <- if (is.null(python)) {
      "no Python with umap-learn: set CELLUCID_UMAP_PYTHON"
    } else if (!requireNamespace("reticulate", quietly = TRUE)) {
      "reticulate is not installed"
    } else {
      reticulate::use_python(python, required = TRUE)
      ""
    }
  }
  round_trip_umap$why
}

# The name Seurat knows an element by for `call`: a meta.data column, a reduction, a graph, a misc key.
round_trip_seurat_name <- function(object, path, structure, call) {
  element <- round_trip_element(path)
  if (element$slot %in% c("obsm", "obsp", "uns") || identical(structure, "varm.loadings")) {
    of_components <- identical(structure, "varm.loadings") || identical(call, "Stdev(reduction=)")
    key <- if (of_components) round_trip_components(object, path) else element$key
    slot <- if (of_components) "obsm" else element$slot
    place <- cellucid:::.computed_place(object, list(slot = slot, key = key, modality = element$modality, structure = structure))
    held <- cellucid:::.computed_held(object, place)
    return(held$name %||% place$name)
  }
  cellucid:::.computed_place(object, c(element, list(structure = structure)))$name %||% element$key
}

# A reduction of the object's to draw cells at.
round_trip_any_reduction <- function(object) names(methods::slot(object, "reductions"))[[1L]]

# --- The prepared store, read back by anndataR ------------------------------------------

# The store cellucid_prepare() wrote of `object`, read by anndataR as a person
# in R reads it, against the case's prepared expectation: each element the
# dataset holds (the golden dataset's values, the cells in the store's order,
# which obs/cellucid_original_position gives), each prepare adds, the
# dataset's record, the dtypes and encodings the store declares (the
# canonical dump's rows), each element prepare leaves out absent; then the
# read AnnData made a SingleCellExperiment and a Seurat object, each valid,
# with every obs column and obsm matrix in its home. Answers the failures by
# element, c(<path> = <why>), and the calls not run, likewise.
round_trip_prepared_failures <- function(written, object, input, kase, table, expectation) {
  failures <- character()
  fail <- function(name, why) if (nzchar(why)) failures[[name]] <<- why
  dropped <- character()
  adata <- withCallingHandlers(anndataR::read_zarr(written, as = "InMemoryAnnData"), warning = function(warning) {
    dropped <<- c(dropped, conditionMessage(warning))
    invokeRestart("muffleWarning")
  })
  dump <- round_trip_dump_path(written)
  rows <- stats::setNames(dump, vapply(dump, function(row) row$path, ""))
  dataset <- round_trip_golden(table, input$dataset)$expected$dataset
  position <- adata$obs[["cellucid_original_position"]]
  order <- if (is.null(position)) NULL else as.integer(position) + 1L
  for (name in names(expectation$elements)) {
    held <- expectation$elements[[name]]
    why <- tryCatch(switch(held$content,
      own = round_trip_prepared_own(adata, object, name, held, dataset, order),
      prepared = round_trip_prepared_added(adata, name, held, dataset),
      record = if (identical(adata$uns$cellucid$id, kase$input)) "" else paste0(name, ": the record's id is not ", kase$input),
      paste0(name, ": no comparison for ", held$content)
    ), error = function(error) paste0(name, ": ", conditionMessage(error)))
    row <- rows[[name]]
    if (!nzchar(why) && is.null(row)) why <- paste0(name, ": not read")
    if (!nzchar(why) && !is.null(held$dtype) && !identical(row$dtype, held$dtype)) why <- paste0(name, ": ", row$dtype, ", not ", held$dtype)
    if (!nzchar(why) && !is.null(held$encoding) && !identical(row$encoding, held$encoding)) why <- paste0(name, ": ", row$encoding, ", not ", held$encoding)
    # Integer categories stay numbers (a categorical's dump dtype is its categories').
    numbers <- startsWith(name, "obs/") && any(vapply(dataset$obs[[sub("^obs/", "", name)]]$categories %||% list(), is.numeric, TRUE))
    if (!nzchar(why) && numbers && identical(row$dtype, "str")) why <- paste0(name, ": categories written as text, the dataset's are numbers")
    # A gene-major X is a CSC matrix of cells by genes (or a dense one).
    if (!nzchar(why) && identical(held$major, "gene") && identical(row$encoding, "csr_matrix")) why <- paste0(name, ": cell-major")
    fail(name, why)
  }
  for (name in names(expectation$absent)) {
    if (!is.null(rows[[name]]) || any(startsWith(names(rows), paste0(name, "/")))) fail(name, paste0(name, ": written, yet prepare leaves it out"))
  }
  if (length(failures) > 0L && length(dropped) > 0L) {
    failures[["anndataR"]] <- paste0("anndataR: ", paste(unique(gsub("\\s+", " ", dropped)), collapse = "; "))
  }
  converted <- round_trip_converted_failures(adata)
  list(failures = c(failures, converted$failures), not_run = converted$not_run)
}

# An element the dataset holds, as the store holds it, against the golden dataset (or the object, for a graph and its record).
round_trip_prepared_own <- function(adata, object, name, held, dataset, order) {
  element <- round_trip_element(held$key)
  needs_order <- element$slot %in% c("X", "obs", "obsm", "obsp") || identical(name, "obs_names")
  if (needs_order && is.null(order)) return(paste0(name, ": no obs/cellucid_original_position to place the cells by"))
  if (identical(held$key, "obs_names")) return(round_trip_differs(name, as.character(adata$obs_names), as.character(unlist(dataset$obs_names))[order]))
  if (identical(held$key, "var_names")) return(round_trip_differs(name, as.character(adata$var_names), as.character(unlist(dataset$var_names))))
  if (identical(held$key, "X")) {
    if (is.null(adata$X)) return(paste0(name, ": absent"))
    wanted <- expected_sparse(dataset$X)[order, , drop = FALSE]
    return(round_trip_differs(name, unname(as.matrix(adata$X)) + 0, unname(wanted) + 0))
  }
  switch(element$slot,
    obs = {
      column <- adata$obs[[element$key]]
      if (is.null(column)) return(paste0(name, ": absent"))
      own <- dataset$obs[[element$key]]
      categories <- unlist(own$categories)
      round_trip_labels(name, column, categories, as.integer(unlist(own$codes))[order])
    },
    var = round_trip_differs(name, as.character(unname(adata$var[[element$key]])), as.character(unlist(dataset$var[[element$key]]))),
    obsm = {
      value <- adata$obsm[[element$key]]
      if (is.null(value)) return(paste0(name, ": absent"))
      wanted <- do.call(rbind, lapply(dataset$obsm[[element$key]], function(row) as.double(unlist(row))))[order, , drop = FALSE]
      round_trip_differs(name, round_trip_float32(unname(as.matrix(value))), round_trip_float32(wanted))
    },
    obsp = {
      value <- adata$obsp[[element$key]]
      if (is.null(value)) return(paste0(name, ": absent"))
      graph <- round_trip_object_graph(object, element$key)
      back <- integer(length(order))
      back[order] <- seq_along(order)
      round_trip_differs(name, unname(as.matrix(value))[back, back] + 0, unname(as.matrix(graph)) + 0)
    },
    uns = {
      value <- adata$uns[[element$key]]
      if (is.null(value)) return(paste0(name, ": absent"))
      round_trip_differs(name, as_json_value(value), as_json_value(round_trip_object_misc(object)[[element$key]]), "the object")
    },
    paste0(name, ": no comparison for ", element$slot)
  )
}

# What prepare adds: each cell's position in the input, the cells' totals of X, the dataset's title.
round_trip_prepared_added <- function(adata, name, held, dataset) {
  if (identical(name, "uns/title")) {
    title <- adata$uns$title
    return(if (is.character(title) && length(title) == 1L && nzchar(title)) "" else paste0(name, ": not one text"))
  }
  element <- round_trip_element(name)
  value <- adata$obs[[element$key]]
  if (is.null(value)) return(paste0(name, ": absent"))
  if (identical(element$key, "cellucid_original_position")) {
    return(if (identical(sort(as.integer(value)), seq_len(dataset$n_obs) - 1L)) "" else paste0(name, ": not each cell's position once"))
  }
  if (identical(held$sums, "X")) {
    if (is.null(adata$X)) return(paste0(name, ": no X to sum"))
    return(round_trip_differs(name, as.double(unname(value)), as.double(Matrix::rowSums(adata$X)), "the sums of X"))
  }
  paste0(name, ": no comparison for ", element$key)
}

# The object's graph `key` (colPairs, graphs), and its uns-like record (metadata, misc).
round_trip_object_graph <- function(object, key) {
  if (methods::is(object, "Seurat")) return(object[[SeuratObject::Graphs(object)[[1L]]]])
  SingleCellExperiment::colPair(object, key, asSparse = TRUE)
}
round_trip_object_misc <- function(object) if (methods::is(object, "Seurat")) SeuratObject::Misc(object) else S4Vectors::metadata(object)

# The read AnnData made a SingleCellExperiment and a Seurat object by
# anndataR: each valid, every obs column in colData and meta.data, every
# obsm matrix a reduced dimension and a reduction of the same values.
# anndataR makes a Seurat object through Seurat: where Seurat is not
# installed (beside SeuratObject 4, which no current Seurat accepts), that
# conversion is not run. Answers list(failures, not_run), each by check.
round_trip_converted_failures <- function(adata) {
  failures <- character()
  not_run <- character()
  embeddings <- lapply(adata$obsm, function(value) unname(as.matrix(value)))
  for (kind in c("SingleCellExperiment", "Seurat")) {
    if (identical(kind, "Seurat") && !requireNamespace("Seurat", quietly = TRUE)) {
      not_run[["as:Seurat"]] <- "as:Seurat: anndataR's as_Seurat() not run (Seurat is not installed)"
      next
    }
    why <- tryCatch({
      made <- suppressWarnings(suppressMessages(if (identical(kind, "Seurat")) adata$as_Seurat() else adata$as_SingleCellExperiment()))
      methods::validObject(made)
      frame <- if (identical(kind, "Seurat")) made[[]] else as.data.frame(SummarizedExperiment::colData(made))
      held <- if (identical(kind, "Seurat")) lapply(made@reductions, function(reduction) unname(SeuratObject::Embeddings(reduction))) else
        lapply(SingleCellExperiment::reducedDims(made), function(value) unname(as.matrix(value)))
      lost <- c(setdiff(names(adata$obs), names(frame)),
                names(embeddings)[!vapply(embeddings, function(value) any(vapply(held, function(other) isTRUE(all.equal(other, value, check.attributes = FALSE)), TRUE)), TRUE)])
      for (column in intersect(names(adata$obs), names(frame))) {
        if (!identical(as.character(frame[[column]]), as.character(adata$obs[[column]]))) lost <- c(lost, column)
      }
      if (length(lost) == 0L) "" else paste("not in its home:", paste(lost, collapse = ", "))
    }, error = function(error) conditionMessage(error))
    if (nzchar(why)) failures[[paste0("as:", kind)]] <- paste0("anndataR's ", kind, ": ", why)
  }
  list(failures = failures, not_run = not_run)
}

# --- Open defects ----------------------------------------------------------------------

# A case's open marks for `reader`, held against its failures: each element
# or check a mark names must have failed, and is taken off; one that passed is
# an unrecorded fix. An element with a call that was not run (`not_run`, by
# element) neither holds nor drops its mark: its failures stay failures, and
# the mark is left undecided. Answers the failures left, the fixes found, and
# what was not run.
round_trip_held_open <- function(kase, reader, failures, not_run = character()) {
  fixed <- character()
  for (mark in Filter(function(mark) identical(mark$reader, reader), kase$open %||% list())) {
    named <- c(unlist(mark$elements), if (!is.null(mark$check)) paste0("check:", mark$check))
    for (name in named) {
      if (name %in% names(not_run)) {
        not_run[[name]] <- paste0(not_run[[name]], ", so its mark ", mark$entry, " is neither held nor dropped")
      } else if (name %in% names(failures)) {
        failures <- failures[names(failures) != name]
      } else {
        fixed <- c(fixed, paste0(name, " (open ", mark$entry, ") passes: drop the mark"))
      }
    }
  }
  list(failures = failures, fixed = fixed, not_run = unname(not_run))
}

# What holds an open mark back, or a failure left, fails the case, naming
# each. Answers what was not run, for the case to skip with once every reader
# is checked.
expect_round_trip <- function(kase, reader, failures, not_run = character()) {
  held <- round_trip_held_open(kase, reader, failures, not_run)
  left <- c(unname(held$failures), held$fixed)
  testthat::expect(length(left) == 0L, paste0(kase$id, " (", reader, "):\n", paste(utils::head(left, 40L), collapse = "\n"),
                                            if (length(left) > 40L) paste0("\n... and ", length(left) - 40L, " more")))
  if (length(held$not_run) == 0L) character() else paste0(reader, ": ", held$not_run)
}

# --- The checks a mark names -----------------------------------------------------------

# report-size: what an apply leaves on the object holds no earlier apply's
# object. The last entry applied once more to the object, and to the object
# with its report taken off, weighs the same.
round_trip_report_size <- function(object, golden, entry) {
  apply_once <- function(data) {
    cellucid_apply_session(data, golden$session, history = entry$history, branch = entry$branch, step = entry$step,
                           dry_run = FALSE, overwrite = isTRUE(entry$overwrite))
  }
  bare <- object
  attr(bare, "cellucid_apply_report") <- NULL
  carried <- length(serialize(apply_once(object), NULL))
  alone <- length(serialize(apply_once(bare), NULL))
  if (carried == alone) return("")
  paste0("the object after one more apply weighs ", carried, " bytes, and ", alone, " when it took that apply without its earlier report")
}
