# The computed results of a step, applied to an R object (R/session-apply.R
# plans and writes them with the rest of the step).
#
# A session's "computed" state value names the results of the computations
# its dataset was shown with (a clustering, an embedding, a neighbor graph,
# an uns record), each by the recipe it was computed from; the session file
# carries their values beside its history when it was saved with them
# (session$computed, R/session-file.R). Applying a step writes each element
# the file carries into the object by its structure, never by its method:
# inst/computed_structures.json (the web app's app/compute/structures.js,
# shipped with the package) says for each structure where it is in an
# AnnData (slot), how it is encoded and what a cell outside the cells it was
# computed on holds (outside). A method added to the web app needs nothing
# here unless it writes a structure the table does not have. No method is
# computed here: a result the file holds as its recipe only is reported as
# not applied, with how to get its values. The same rows have two other
# writers: cellucid-python's anndata_session/_computed.py and the web app's
# "Save AnnData with this state..." (app/history/exports/anndata-copy.js),
# compared with the shared golden history's expected plans.
#
# Where an element goes in an R object is where R/dataset-from.R reads that
# slot from, so the object shows again as the session showed it:
#
# | slot | Seurat                                  | SingleCellExperiment            |
# | ---- | --------------------------------------- | ------------------------------- |
# | obs  | meta.data column (a factor)             | colData column (a factor)       |
# | obsm | reductions$<name> (key X_<name>)        | reducedDim(x, "<name>")         |
# | obsp | graphs$<key> (a Graph)                  | colPair(x, "<key>")             |
# | uns  | misc$<key>                              | metadata(x)$<key>               |
#
# A SummarizedExperiment and a data frame hold cell columns and a record, and
# no embedding or graph: those elements are not applied there, and their rows
# say so. A cell outside the cells a result was computed on is NA in a
# column, a row of NaN in an embedding, and has no edge in a graph.
#
# The computed results an object holds are recorded in its cellucid record
# (misc$cellucid$computed, metadata(x)$cellucid$computed): a list, each
# list(id, method, recipe, keys), keys the elements held as "slot/key"
# (cellucid_computed_applied() reads it; uns['cellucid']['computed'] of an
# AnnData).

# The method of a result nobody computed: an embedding or a graph a notebook
# pushed (the web app's PUSHED_METHOD).
.computed_pushed_method <- "pushed"

# Why an element is not written when the file holds its recipe only, by its
# role, with how to get its values, and for an array a notebook pushed (the
# web app's and cellucid-python's words).
.computed_recipe_only_notes <- c(
  final = paste0(
    "Only its recipe is here, not its values. Cellucid computes it again when its values are first needed ",
    "(Analysis \u203a Computed \u203a Make); then save the session with its values (Share \u203a Results: Include), or save the AnnData again."
  ),
  intermediate = paste0(
    "Only its recipe is here, not its values. Cellucid computes it again when its values are first needed ",
    "(Analysis \u203a Computed \u203a Make); then save the session with its values (Share \u203a Intermediates: Include), or save the AnnData again."
  ),
  pushed = "Only its record is here, not its values: a notebook pushed it, and nothing computes it. Push it again, then save the session or the AnnData again."
)
.computed_replaced_note <- "Written by an earlier apply from another computation; replaced."

.computed_state <- new.env(parent = emptyenv())

# What each kind of computed element is (inst/computed_structures.json, the
# web app's STRUCTURES): for each structure its slot, its encoding
# (anndata's own encoding-type) and what a cell outside the scope holds.
.computed_structures <- function() {
  if (is.null(.computed_state$structures)) {
    path <- system.file("computed_structures.json", package = "cellucid", mustWork = TRUE)
    document <- jsonlite::read_json(path, simplifyVector = FALSE)
    if (!identical(document$schema, 1L) || !is.list(document$structures)) {
      .abort("computed_structures.json is not the structure table this version reads (schema 1).")
    }
    .computed_state$structures <- document
  }
  .computed_state$structures
}

# What writes each encoding of the structure table, with the rule for a cell
# outside the scope it writes by: a structure of another encoding or rule is
# one this version does not write.
.computed_writers <- c(`categorical/missing` = "column", `array/nan` = "rows", `csr_matrix/no-edge` = "graph", `dict/` = "record")

.computed_writer_of <- function(structure) {
  entry <- .computed_structures()$structures[[structure]]
  if (is.null(entry)) {
    .abort("This session holds a computed element of the structure '", structure, "', which this version of cellucid does not know; update the package.")
  }
  writer <- .computed_writers[paste0(entry$encoding, "/", entry$outside %||% "")]
  if (is.na(writer)) .abort("This version of cellucid does not write the structure '", structure, "' (", entry$encoding, "); update the package.")
  unname(writer)
}

# A computed element as an AnnData names it: obsm['X_umap'].
.computed_element_words <- function(slot, key, modality = NULL) {
  if (is.null(modality)) paste0(slot, "['", key, "']") else paste0("mod['", modality, "'].", slot, "['", key, "']")
}
.computed_taken_note <- function(slot, key, modality = NULL) {
  paste0("The object already has ", .computed_element_words(slot, key, modality), " that Cellucid did not write; it is never replaced.")
}
.computed_owned_note <- function(slot, key, modality = NULL) {
  paste0("An earlier apply wrote ", .computed_element_words(slot, key, modality), " from another computation; overwrite replaces it.")
}
.computed_no_place_note <- function(slot, kind) {
  paste0("A ", kind, " holds no ", if (identical(slot, "obsm")) "embedding" else "neighbor graph",
         ": apply the session to a Seurat object or a SingleCellExperiment to write it.")
}

cellucid_computed_applied <- function(data) {
  entries <- .object_record(data)$computed
  if (is.null(entries)) return(list())
  if (!is.list(entries) || !is.null(names(entries))) .abort("The object's cellucid$computed must be a list of computed results.")
  for (at in seq_along(entries)) {
    tryCatch(.history_check_record("AppliedComputed", .computed_record_json(entries[[at]]), paste0("computed[", at - 1L, "]")),
             cellucid_history_model_error = function(error) {
               .abort("The object's cellucid$computed is not as an apply writes it: ", conditionMessage(error), ".")
             })
  }
  entries
}

# An entry of the record as the model checks it (its keys a JSON list).
.computed_record_json <- function(entry) {
  if (is.list(entry) && !is.null(entry$keys)) entry$keys <- as.list(entry$keys)
  entry
}

# The name of the reduction (Seurat) or reducedDim an obsm key is: the key
# without the X_ the viewer reads it with (R/dataset-from.R).
.computed_embedding_name <- function(key) sub("^X_", "", key)

# Whether the object holds an element under that key, where the slot is kept.
.computed_holds <- function(data, slot, key) {
  kind <- .object_kind(data)
  switch(slot,
    obs = key %in% .object_column_names(data),
    obsm = switch(kind,
      seurat = .computed_embedding_name(key) %in% names(methods::slot(data, "reductions")),
      se = methods::is(data, "SingleCellExperiment") && .computed_embedding_name(key) %in% SingleCellExperiment::reducedDimNames(data),
      FALSE),
    obsp = switch(kind,
      seurat = key %in% names(methods::slot(data, "graphs")),
      se = methods::is(data, "SingleCellExperiment") && key %in% SingleCellExperiment::colPairNames(data),
      FALSE),
    uns = !is.null(.object_uns(data, key)),
    FALSE
  )
}

# Whether the object has a place for a slot at all.
.computed_has_place <- function(data, slot) {
  if (slot %in% c("obs", "uns")) return(TRUE)
  if (!slot %in% c("obsm", "obsp")) return(FALSE)
  kind <- .object_kind(data)
  identical(kind, "seurat") || (identical(kind, "se") && methods::is(data, "SingleCellExperiment"))
}

# The object's row (1-based) of each scope row; NULL when the element's rows
# are the object's, in order.
.computed_scope_rows <- function(cells, n, rows, what) {
  if (is.null(cells)) {
    if (rows != n) .abort("This session's ", what, " holds ", rows, " ", .plural(rows, "row"), " for the ", n, " the object has.")
    return(NULL)
  }
  if (rows != length(cells)) {
    .abort("This session's ", what, " holds ", rows, " ", .plural(rows, "row"), " for the ", length(cells), " ",
           .plural(length(cells), "cell"), " it was computed on.")
  }
  if (length(cells) > 0L && cells[[length(cells)]] >= n) .abort("This session's ", what, " was computed on a cell the object does not have.")
  cells + 1
}

# A column over every cell: a factor with NA where a cell has no category.
.computed_column <- function(element, cells, n, what) {
  literals <- element$literals
  if (!identical(literals$kind, "categorical")) .abort("This version of cellucid does not write a ", literals$kind, " column (", what, ").")
  codes <- as.vector(element$parts$codes)
  rows <- .computed_scope_rows(cells, n, length(codes), what)
  categories <- as.character(unlist(literals$categories))
  placed <- rep(NA_integer_, n)
  placed[if (is.null(rows)) seq_len(n) else rows] <- ifelse(codes < 0, NA_integer_, as.integer(codes) + 1L)
  factor(categories[placed], levels = categories, ordered = isTRUE(literals$ordered))
}

# A dense array of rows over every cell: NaN at a cell outside the scope.
.computed_rows <- function(element, cells, n, what) {
  shape <- as.integer(unlist(element$literals$shape))
  values <- matrix(as.double(as.vector(element$parts$values)), nrow = shape[[1L]], ncol = shape[[2L]], byrow = TRUE)
  rows <- .computed_scope_rows(cells, n, shape[[1L]], what)
  if (is.null(rows)) return(values)
  out <- matrix(NaN, nrow = n, ncol = shape[[2L]])
  out[rows, ] <- values
  out
}

# A sparse matrix is a Matrix object, as the objects that hold one keep it.
.computed_need_matrix <- function(what) {
  if (!requireNamespace("Matrix", quietly = TRUE)) {
    .abort("The Matrix package is required to write this session's ", what, ".")
  }
}

# A cells x cells matrix over every cell (dgCMatrix): a cell outside the
# scope has an empty row and an empty column.
.computed_graph <- function(element, cells, n, what) {
  .computed_need_matrix(what)
  literals <- element$literals
  shape <- as.integer(unlist(literals$shape))
  if (shape[[1L]] != shape[[2L]]) .abort("This session's ", what, " is not a cells by cells matrix.")
  rows <- .computed_scope_rows(cells, n, shape[[1L]], what)
  at <- if (is.null(rows)) seq_len(n) else rows
  indptr <- as.vector(element$parts$indptr)
  line <- rep(seq_len(shape[[1L]]), diff(indptr))
  other <- as.vector(element$parts$indices) + 1L
  by_row <- identical(literals$format, "csr")
  Matrix::sparseMatrix(
    i = at[if (by_row) line else other], j = at[if (by_row) other else line], x = as.double(as.vector(element$parts$data)),
    dims = c(n, n)
  )
}

# An uns record as an R list: its JSON, an array inside it ({$part, shape})
# as a vector or a matrix, a sparse matrix ({$sparse, format, shape}) as a
# dgCMatrix.
.computed_record <- function(value, parts) {
  if (!is.list(value)) return(value)
  if (.is_json_string(value[["$part"]])) {
    shape <- as.integer(unlist(value$shape))
    values <- as.vector(parts[[value[["$part"]]]])
    return(if (length(shape) == 2L) matrix(values, nrow = shape[[1L]], ncol = shape[[2L]], byrow = TRUE) else values)
  }
  if (.is_json_string(value[["$sparse"]])) {
    .computed_need_matrix("record")
    prefix <- paste0(value[["$sparse"]], "/")
    shape <- as.integer(unlist(value$shape))
    indptr <- as.vector(parts[[paste0(prefix, "indptr")]])
    line <- rep(seq_len(length(indptr) - 1L), diff(indptr))
    other <- as.vector(parts[[paste0(prefix, "indices")]]) + 1L
    by_row <- identical(value$format, "csr")
    return(Matrix::sparseMatrix(i = if (by_row) line else other, j = if (by_row) other else line,
                                x = as.double(as.vector(parts[[paste0(prefix, "data")]])), dims = shape))
  }
  lapply(value, .computed_record, parts = parts)
}

# One row an element of every computed result a step mounts, in the value's
# order, and what applying them writes: list(rows, writes, obs, record).
# `writes`: each list(slot, key, value) on the object's rows; `obs`: the cell
# columns among them, by key (what the labels of the step are planned
# against); `record`: what the object's cellucid$computed becomes, or NULL
# when it stays as it is.
.computed_plan <- function(value, data, carried, overwrite) {
  earlier <- cellucid_computed_applied(data)
  owner <- list()
  for (entry in earlier) for (name in unlist(entry$keys)) owner[[name]] <- entry$id
  n <- length(.object_cells(data))
  kind <- .object_kind(data)
  rows <- list()
  writes <- list()
  obs <- list()
  wrote <- list()
  for (result in value$results) {
    held_result <- carried[[result$id]]
    per_cell <- result$recipe$scope$n
    for (element in result$elements) {
      slot <- element$slot
      key <- element$key
      name <- .computed_element_name(slot, key, element$modality)
      row <- function(status, note = NA_character_) {
        cells <- if (slot %in% c("obs", "obsm", "obsp") && is.numeric(per_cell)) as.integer(per_cell) else NA_integer_
        .apply_row("computed", "computed", name, status, cells = cells, note = note)
      }
      held <- .computed_holds(data, slot, key)
      by <- owner[[name]]
      has_values <- !is.null(held_result) && !is.null(held_result$elements)
      if (held && identical(by, result$id)) {
        rows[[length(rows) + 1L]] <- row("unchanged")
      } else if (held && is.null(by)) {
        rows[[length(rows) + 1L]] <- row("not-applied", .computed_taken_note(slot, key, element$modality))
      } else if (!has_values) {
        rows[[length(rows) + 1L]] <- row("not-applied", .computed_recipe_only_notes[[
          if (identical(result$method, .computed_pushed_method)) "pushed" else if (identical(element$role, "intermediate")) "intermediate" else "final"
        ]])
      } else if (!is.null(element$modality) || !.computed_has_place(data, slot)) {
        rows[[length(rows) + 1L]] <- row("not-applied", if (!is.null(element$modality)) {
          paste0(.computed_element_words(slot, key, element$modality), " is an element of one modality, which this version of cellucid does not write into an R object.")
        } else {
          .computed_no_place_note(slot, if (identical(kind, "data.frame")) "data frame" else "SummarizedExperiment")
        })
      } else if (held && !overwrite) {
        rows[[length(rows) + 1L]] <- row("not-applied", .computed_owned_note(slot, key))
      } else {
        values <- held_result$elements[[name]]
        if (is.null(values)) .abort("This session carries the computed result ", substr(result$id, 1L, 12L), "... without its ", .computed_element_words(slot, key), ".")
        what <- .computed_element_words(slot, key)
        made <- switch(.computed_writer_of(element$structure),
          column = .computed_column(values, held_result$cells, n, what),
          rows = .computed_rows(values, held_result$cells, n, what),
          graph = .computed_graph(values, held_result$cells, n, what),
          record = .computed_record(values$literals$value, values$parts)
        )
        writes[[length(writes) + 1L]] <- list(slot = slot, key = key, value = made)
        if (identical(slot, "obs")) obs[[key]] <- made
        entry <- wrote[[result$id]] %||% list(method = result$method, recipe = result$recipe, keys = character())
        entry$keys <- c(entry$keys, name)
        wrote[[result$id]] <- entry
        rows[[length(rows) + 1L]] <- if (held) row("replace", .computed_replaced_note) else row("write")
      }
    }
  }
  if (length(wrote) == 0L) return(list(rows = rows, writes = writes, obs = obs, record = NULL))
  # The record: each earlier result with the keys it still holds, then what this apply wrote.
  taken <- unlist(lapply(wrote, function(entry) entry$keys), use.names = FALSE)
  entries <- list()
  for (entry in earlier) {
    kept <- setdiff(unlist(entry$keys), taken)
    again <- wrote[[entry$id]]
    if (!is.null(again)) {
      entries[[length(entries) + 1L]] <- list(id = entry$id, method = again$method, recipe = again$recipe, keys = c(kept, again$keys))
      wrote[[entry$id]] <- NULL
    } else if (length(kept) > 0L) {
      entry$keys <- kept
      entries[[length(entries) + 1L]] <- entry
    }
  }
  for (id in names(wrote)) entries[[length(entries) + 1L]] <- c(list(id = id), wrote[[id]])
  list(rows = rows, writes = writes, obs = obs, record = entries)
}

# Write the computed elements of a plan into the object: a cell column after
# the object's own (a replaced one in its place), an embedding as a reduction
# or a reducedDim, a graph as a Graph or a colPair, a record where the object
# keeps what an AnnData keeps in uns.
.object_with_computed <- function(data, writes) {
  kind <- .object_kind(data)
  cells <- .object_cells(data)
  for (write in writes) {
    value <- write$value
    if (identical(write$slot, "obs")) {
      data <- .object_with_columns(data, list(list(name = write$key, values = value, colors = NULL)))
    } else if (identical(write$slot, "uns")) {
      data <- .object_with_uns(data, stats::setNames(list(value), write$key))
    } else if (identical(write$slot, "obsm")) {
      name <- .computed_embedding_name(write$key)
      if (identical(kind, "seurat")) {
        rownames(value) <- cells
        # Seurat names a reduction's columns by its key, letters and digits then "_".
        prefix <- paste0(gsub("[^[:alnum:]]", "", name), "_")
        colnames(value) <- paste0(prefix, seq_len(ncol(value)))
        reductions <- methods::slot(data, "reductions")
        reductions[[name]] <- suppressWarnings(SeuratObject::CreateDimReducObject(
          embeddings = value, key = prefix, assay = methods::slot(data, "active.assay")
        ))
        methods::slot(data, "reductions") <- reductions
      } else {
        rownames(value) <- cells
        SingleCellExperiment::reducedDim(data, name) <- value
      }
    } else if (identical(write$slot, "obsp")) {
      if (identical(kind, "seurat")) {
        dimnames(value) <- list(cells, cells)
        graph <- SeuratObject::as.Graph(value)
        methods::slot(graph, "assay.used") <- methods::slot(data, "active.assay")
        graphs <- methods::slot(data, "graphs")
        graphs[[write$key]] <- graph
        methods::slot(data, "graphs") <- graphs
      } else {
        SingleCellExperiment::colPair(data, write$key) <- value
      }
    }
  }
  data
}

# A session's data mapping without the keys its own computed results present
# (manifest.computed): an embedding, the neighbor graph, the latent space and
# a vector field found there are the session's own, written by the apply,
# and are not asked of the dataset (the web app's verifySessionFingerprint).
.mapping_without_computed <- function(mapping, carried) {
  made <- list(obsm = character(), obsp = character())
  for (result in carried$results) {
    for (element in result$elements) if (element$slot %in% names(made)) made[[element$slot]] <- c(made[[element$slot]], element$key)
  }
  if (length(made$obsm) == 0L && length(made$obsp) == 0L) return(mapping)
  own <- function(ref) !is.null(ref) && ref$key %in% made$obsm
  mapping$embeddings$enabled <- Filter(function(ref) !own(ref), mapping$embeddings$enabled)
  for (slot in names(mapping$embeddings$defaults)) {
    if (own(mapping$embeddings$defaults[[slot]])) mapping$embeddings$defaults[slot] <- list(NULL)
  }
  if (!is.null(mapping$knn) && mapping$knn %in% made$obsp) mapping["knn"] <- list(NULL)
  if (!is.null(mapping$latent) && mapping$latent %in% made$obsm) mapping["latent"] <- list(NULL)
  mapping$vectorFields <- Filter(function(binding) !binding$key %in% made$obsm && !own(binding$embedding), mapping$vectorFields)
  mapping
}

# The cell columns the results of a "computed" value present.
.computed_obs_keys <- function(value) {
  keys <- character()
  for (result in value$results) for (element in result$elements) if (identical(element$slot, "obs") && is.null(element$modality)) keys <- c(keys, element$key)
  keys
}
