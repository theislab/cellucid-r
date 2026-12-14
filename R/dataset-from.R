# What an R single-cell object holds, as the components of the dataset plan
# (dataset-plan.R): cellucid_prepare(data = ), cellucid_view() and
# cellucid_serve() read an object through this one extraction. The mapping is
# the web app's for the same object saved with saveRDS() (the transcoders in
# data/anndata/transcode/seurat.js and sce.js), so the obs columns, the obsm
# keys and the modality names agree whichever way the object reaches the
# viewer:
#
# | Seurat                              | SingleCellExperiment / SE          | becomes                       |
# | ----------------------------------- | ---------------------------------- | ----------------------------- |
# | meta.data, active.ident             | colData, sizeFactors               | obs (active_ident, size_factor) |
# | meta.data <key>_<assay>             | colData <key>_<experiment>         | that modality's obs['<key>'], when several are written (.modality_columns) |
# | reductions$<r>@cell.embeddings      | reducedDims (scater's names)       | obsm['X_<name>']              |
# | each assay, the active one first    | the main experiment, then altExps  | one modality each             |
# | assay data (else counts)            | logcounts (else counts, else first) | X                            |
# | meta.features / Assay5 meta.data    | rowData                            | var                           |
# | var.features                        |                                    | var['highly_variable']        |
# | graphs (<active>_snn first)         | colPairs (connectivities first)    | obsp['connectivities']        |
# | misc$cellucid                       | metadata(x)$cellucid               | dataset identity and defaults |
#
# A reduction <name> is obsm['X_<name>'], its case kept, but for the
# reducedDims scater names otherwise (PCA, UMAP, TSNE, DiffusionMap are
# X_pca, X_umap, X_tsne, X_diffmap): inst/reduced_dim_names.json, the web
# app's table, which the session apply writes by too
# (.computed_reduction_name); a reduction already named X_<name> (as
# zellkonverter names an AnnData's obsm) is that key. A key without X_
# (scanvi, DM_EigenVectors) is written as the reduction of its own name,
# which read alone is X_<name>; it is read under its key when the object's
# record says an apply wrote it (.recorded_reduction_keys: DM_EigenVectors
# stays DM_EigenVectors), and when a session applied to the object names
# it (.named_reduction_keys: a session saved on the file names scanvi), so
# an object made from a file shows that file's keys to its session. The
# reading rule is inst/reduced_dim_names.json's `keys` cases, which the web
# app's reader runs too. A reduction whose columns carry a table's names (a
# reducedDim's colnames, a Seurat reduction's misc$columns) is read as an
# obsm data frame of those columns.
#
# Seurat v5 split layers (counts.1, data.ctrl) are joined first, on a copy;
# the caller's object is never changed. A Cellucid-ready AnnData holds one
# matrix per modality (its layers group is empty, the shared contract), so
# counts beside data, and further assays, are not read. Matrices kept outside
# R's memory (BPCells, HDF5Array and other DelayedArray backends) stay there:
# they are read block by block as they are written or served
# (backed-matrix.R), never whole. scale.data is not read: it is dense, holds
# only the variable genes, and is derived from data.
#
# SeuratObject, SingleCellExperiment and SummarizedExperiment are suggested,
# not imported: each is loaded only when an object of its class arrives.

# `keys`: the obsm keys a session applied to the object names
# (.named_reduction_keys), which its reductions are read under.
.dataset_from <- function(data, keys = character()) {
  classes <- class(data)
  package <- attr(classes, "package")
  if (inherits(data, "seurat") && !inherits(data, "Seurat")) {
    .abort(
      "data is a Seurat v2 object (class 'seurat'), which Cellucid does not read. ",
      "Update it first: data <- SeuratObject::UpdateSeuratObject(data)."
    )
  }
  if (!is.null(package) && !identical(package, "methods") && !identical(package, ".GlobalEnv")) {
    .require_object_package(package, classes[[1L]])
  }
  if (methods::is(data, "Seurat")) {
    return(.dataset_from_seurat(data, keys))
  }
  if (methods::is(data, "SummarizedExperiment")) {
    return(.dataset_from_experiment(data, keys))
  }
  .abort(
    "data must be a Seurat, SingleCellExperiment or SummarizedExperiment object; ",
    "got ", .describe_class(data), ". Pass matrices and data frames as the ",
    "other arguments instead (embeddings, obs, gene_expression, ...)."
  )
}

.describe_class <- function(x) {
  package <- attr(class(x), "package")
  paste0("a ", class(x)[[1L]], if (!is.null(package)) paste0(" (", package, ")"), " object")
}

.require_object_package <- function(package, class_name) {
  if (!requireNamespace(package, quietly = TRUE)) {
    install <- if (package %in% c("SingleCellExperiment", "SummarizedExperiment", "S4Vectors", "DelayedArray", "HDF5Array")) {
      paste0("BiocManager::install(\"", package, "\")")
    } else if (identical(package, "BPCells")) {
      "install.packages(\"BPCells\", repos = c(\"https://bnprks.r-universe.dev\", getOption(\"repos\")))"
    } else {
      paste0("install.packages(\"", package, "\")")
    }
    .abort(
      "data is a ", class_name, " object from the ", package, " package, which is ",
      "not installed, so it cannot be read. Install it with ", install, "."
    )
  }
  invisible(TRUE)
}

# --- Shared rules -------------------------------------------------------------

# A data frame of the columns Cellucid stores (factor, character, logical,
# integer, double; an Rle expanded), and a note naming every other column:
# of the argument `component`, each column `<place>$<name>` in the object,
# and the frame called `what` in the sentence.
.storable_columns <- function(frame, what, place, component) {
  keep <- list()
  skipped <- character()
  for (name in names(frame)) {
    column <- frame[[name]]
    if (methods::is(column, "Rle")) column <- as.vector(column)
    storable <- is.null(dim(column)) && (
      is.factor(column) ||
        (!is.object(column) && (is.character(column) || is.logical(column) ||
          is.integer(column) || is.double(column)))
    )
    if (!storable || !nzchar(name)) {
      skipped <- c(skipped, name)
      next
    }
    keep[[name]] <- column
  }
  # The columns kept as they are. as.data.frame() would pass them to
  # data.frame() as named arguments, and an argument's name is a symbol, which
  # an R session that is not UTF-8 (Windows R before 4.2) makes native: a
  # column named in Greek would become "<U+03B1>", and then be refused as a
  # path.
  out <- if (length(keep) == 0L) {
    data.frame(row = seq_len(nrow(frame)))[, 0L, drop = FALSE]
  } else {
    structure(keep, class = "data.frame", row.names = .set_row_names(nrow(frame)))
  }
  notes <- if (length(skipped) > 0L) {
    list(.note(
      component, "no-encoding", paste0(place, "$", skipped),
      what, ": not stored, no AnnData encoding Cellucid writes: ",
      .format_value_list(skipped), " (convert them to character or numbers to keep them)."
    ))
  }
  list(frame = out, notes = notes)
}

# A matrix as the plan reads it: a base matrix, a Matrix sparse matrix, or one
# held outside R's memory (BPCells, a DelayedArray backend such as
# HDF5Array), which stays where it is and is read block by block when it is
# written or served (backed-matrix.R). Anything else is refused.
.readable_matrix <- function(matrix, where) {
  if (is.matrix(matrix) || inherits(matrix, "Matrix") || !is.null(.backed_package(matrix))) {
    return(matrix)
  }
  .abort(
    where, " is ", .describe_class(matrix), ", which Cellucid does not read. ",
    "Convert it to a dgCMatrix first: as(x, \"dgCMatrix\")."
  )
}

# A reducedDim's values as a matrix. A LinearEmbeddingMatrix (the class
# SingleCellExperiment keeps a factor analysis in, and anndataR makes of
# obsm['X_pca'] with varm['PCs']) is its sample factors, its feature
# loadings the matrix's "rotation", as scater keeps a PCA's.
.reduced_dim_matrix <- function(value) {
  if (!methods::is(value, "LinearEmbeddingMatrix")) return(value)
  matrix <- SingleCellExperiment::sampleFactors(value)
  loadings <- SingleCellExperiment::featureLoadings(value)
  if (length(loadings) > 0L) attr(matrix, "rotation") <- loadings
  matrix
}

# The reducedDim name scater gives each obsm key it names its own way
# (inst/reduced_dim_names.json: the web app's SCATER_REDUCED_DIMS in
# data/anndata/transcode/sce.js), a character vector named by key.
.reduced_dim_names <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) {
      document <- .read_json_file(system.file("reduced_dim_names.json", package = "cellucid", mustWork = TRUE))
      if (!identical(document$schema, 1L) || !is.list(document$names) || length(document$names) == 0L) {
        .abort("reduced_dim_names.json is not the table of scater's names this version reads (schema 1); update the package.")
      }
      cached <<- vapply(document$names, function(name) name, "")
    }
    cached
  }
})

# The obsm key each reduction `names` of an object of `kind` ("seurat",
# "sce") is read as: the key `recorded` names for it (the object's record,
# .recorded_reduction_keys: DM_EigenVectors stays DM_EigenVectors; a
# session's, .named_reduction_keys: scanvi stays scanvi), else scanpy's key
# for a reducedDim scater names, else the name itself when it is already a
# key (X_umap), else X_<name>.
.reduction_obsm_keys <- function(names, kind, recorded = character()) {
  names <- as.character(names)
  keys <- names
  bare <- !startsWith(names, .embedding_key_prefix)
  keys[bare] <- paste0(.embedding_key_prefix, names[bare])
  if (identical(kind, "sce")) {
    scater <- .reduced_dim_names()
    at <- match(names, scater)
    keys[!is.na(at)] <- names(scater)[at[!is.na(at)]]
  }
  at <- match(names, names(recorded))
  keys[!is.na(at)] <- unname(recorded[at[!is.na(at)]])
  keys
}

# The obsm key of each reduction an apply wrote, by the name it wrote it
# under (R/session-computed.R .computed_place): the object's record of the
# computed results it holds (misc$cellucid$computed,
# metadata(x)$cellucid$computed) lists each as "obsm/<key>", a modality's as
# "<modality>:obsm/<key>". The dataset's own and the default modality's are
# written under the key's reduction name, and read back as the key; another
# modality's is written as <name>_<modality> and read by the prefix rule.
# A named character vector, key by reduction name.
.recorded_reduction_keys <- function(data, kind) {
  record <- .object_record(data)$computed
  default <- .computed_modalities(data)$default
  out <- character()
  for (entry in record) {
    if (!is.list(entry)) next
    for (name in as.character(unlist(entry$keys))) {
      parts <- regmatches(name, regexec("^(?:(.*):)?obsm/(.+)$", name, perl = TRUE))[[1L]]
      if (length(parts) == 0L || (nzchar(parts[[2L]]) && !identical(parts[[2L]], default))) next
      out[[.computed_reduction_name(parts[[3L]], kind)]] <- parts[[3L]]
    }
  }
  out
}

# The reductions a session's obsm `keys` name, as `recorded` holds them
# (key by reduction name): each key is the reduction it is written as
# (.computed_reduction_name: scanvi is scanvi, X_umap umap or UMAP), so
# the object an apply is given holds a file's scanvi as the reduction
# scanvi, which read alone is X_scanvi. A key is listed only when that
# reduction is read alone as another key the session does not name, so a
# key the reduction is read as wins: a session naming both X_scanvi and
# scanvi finds X_scanvi there, and scanvi absent.
.named_reduction_keys <- function(keys, kind) {
  keys <- unique(as.character(keys))
  names <- vapply(keys, .computed_reduction_name, "", kind = kind, USE.NAMES = FALSE)
  alone <- .reduction_obsm_keys(names, kind)
  listed <- which(alone != keys & !alone %in% keys)
  listed <- listed[!duplicated(names[listed])]
  stats::setNames(keys[listed], names[listed])
}

# Whether a reducedDim's column names say only each column's place: none,
# or one text followed by 1..k or 0..k-1 (PC1, UMAP_1, tSNE1, DC1, V1). Any
# other names are a table's, read as a data frame (a fate table written by
# an apply: Alpha, Beta). inst/reduced_dim_names.json holds the cases the web
# app's reader (data/anndata/transcode/sce.js) runs too.
.positional_column_names <- function(names) {
  if (is.null(names) || length(names) == 0L) return(TRUE)
  names <- as.character(names)
  prefix <- sub("[0-9]+$", "", names[[1L]])
  identical(names, paste0(prefix, seq_along(names))) || identical(names, paste0(prefix, seq_along(names) - 1L))
}

# The obsm embeddings of the reductions of an object of `kind` ("seurat",
# "sce"): each matrix's rows placed in the dataset's cell order by name; one
# that covers other cells is left out and named, and so is one read as a key
# an earlier one is read as (scater's UMAP beside a umap), as the web app
# reads it. `what` names a reduction in a sentence, `place` where the object
# keeps them (reductions, reducedDims).
.place_embeddings <- function(embeddings, cells, what, place, kind, recorded = character()) {
  out <- list()
  notes <- list()
  # The name each key placed so far was read from.
  read_from <- character()
  keys <- .reduction_obsm_keys(names(embeddings), kind, recorded)
  for (index in seq_along(embeddings)) {
    name <- names(embeddings)[[index]]
    key <- keys[[index]]
    element <- paste0(place, "$", name)
    if (key %in% names(read_from)) {
      notes <- c(notes, list(.note(
        "embeddings", "key-read-twice", element,
        what, " '", name, "' is read as obsm['", key, "'], as ", what, " '", read_from[[key]], "' is, and was not read."
      )))
      next
    }
    matrix <- embeddings[[name]]
    # A table (a data frame of numbers by column name) is placed as a matrix and read as a frame.
    table <- is.data.frame(matrix)
    if (table) matrix <- as.matrix(matrix)
    matrix <- .readable_matrix(matrix, paste0(what, " '", name, "'"))
    # An embedding is a few columns a cell, read whole.
    if (!is.matrix(matrix)) matrix <- as.matrix(matrix)
    if (length(dim(matrix)) != 2L || ncol(matrix) == 0L || !is.numeric(matrix)) {
      notes <- c(notes, list(.note(
        "embeddings", "not-coordinates", element, what, " '", name, "' holds no numeric coordinates and was not read."
      )))
      next
    }
    rows <- if (is.null(rownames(matrix))) {
      if (nrow(matrix) == length(cells)) seq_along(cells) else NULL
    } else {
      match(cells, rownames(matrix))
    }
    if (is.null(rows) || anyNA(rows)) {
      notes <- c(notes, list(.note(
        "embeddings", "other-cells", element,
        what, " '", name, "' covers ", nrow(matrix), " of the ", length(cells), " ",
        .plural(length(cells), "cell"), " and was not read: an embedding has a position for every cell."
      )))
      next
    }
    matrix <- matrix[rows, , drop = FALSE]
    rownames(matrix) <- cells
    problem <- tryCatch({
      .validate_element_key(key, "Embedding")
      NULL
    }, error = conditionMessage)
    if (!is.null(problem)) {
      notes <- c(notes, list(.note("embeddings", "not-a-store-key", element, problem)))
      next
    }
    out[[key]] <- if (table) .numeric_frame(matrix) else matrix
    read_from[[key]] <- name
  }
  list(embeddings = out, notes = notes)
}

# A matrix of numbers as a data frame of its columns, their names kept as
# they are (data.frame() would make them syntactic).
.numeric_frame <- function(matrix) {
  columns <- lapply(seq_len(ncol(matrix)), function(at) unname(matrix[, at]))
  structure(stats::setNames(columns, colnames(matrix)), class = "data.frame", row.names = rownames(matrix))
}

# A reduction's embedding as it is read: a data frame when its columns carry
# a table's names (`columns`: Seurat keeps them in the reduction's misc,
# a reducedDim in its colnames, .positional_column_names), else the matrix.
.reduction_embedding <- function(matrix, columns) {
  if (is.null(columns) || length(columns) != ncol(matrix) || .positional_column_names(columns)) return(matrix)
  matrix <- as.matrix(matrix)
  colnames(matrix) <- columns
  .numeric_frame(matrix)
}

# The neighbor graph: the first of `graphs` (the candidates, in the order
# given) that is a cells x cells matrix over the dataset's cells, exactly
# symmetric once its diagonal is removed. Each candidate passed over is named,
# and so is every other graph of `every` (the names of all the object's
# graphs), not read: one graph is written. `what` names a graph in a
# sentence, `place` where the object keeps them (graphs, colPairs).
.choose_graph <- function(graphs, every, cells, what, place) {
  notes <- list()
  passed <- character()
  chosen <- NULL
  pass <- function(name, reason, ...) {
    notes <<- c(notes, list(.note("connectivities", reason, paste0(place, "$", name), what, " '", name, "' ", ...)))
    passed <<- c(passed, name)
  }
  for (name in names(graphs)) {
    graph <- graphs[[name]]
    if (!inherits(graph, "Matrix") && !is.matrix(graph)) next
    if (nrow(graph) != length(cells) || ncol(graph) != length(cells)) {
      pass(name, "other-cells", "is not ", length(cells), " x ", length(cells), " and was not read.")
      next
    }
    if (!is.null(rownames(graph)) && !identical(as.character(rownames(graph)), as.character(cells))) {
      order <- match(cells, rownames(graph))
      if (anyNA(order)) {
        pass(name, "other-cells", "names other cells and was not read.")
        next
      }
      graph <- graph[order, order, drop = FALSE]
    }
    graph <- methods::as(methods::as(methods::as(graph, "dMatrix"), "generalMatrix"), "CsparseMatrix")
    Matrix::diag(graph) <- 0
    graph <- Matrix::drop0(graph)
    dimnames(graph) <- NULL
    if (!isTRUE(Matrix::isSymmetric(graph, tol = 0))) {
      pass(name, "not-symmetric", "is not symmetric and was not read: the viewer draws an undirected neighbor graph.")
      next
    }
    chosen <- list(graph = graph, name = name)
    break
  }
  other <- setdiff(every, c(passed, chosen$name))
  if (length(other) > 0L) {
    notes <- c(notes, list(.note(
      "connectivities", "one-graph", paste0(place, "$", other),
      what, " ", paste0("'", other, "'", collapse = ", "), " not read: ",
      if (is.null(chosen)) {
        "the viewer draws one undirected neighbor graph, one named connectivities or a shared-nearest-neighbor one."
      } else {
        paste0("cellucid_prepare() writes one neighbor graph, ", what, " '", chosen$name, "', as obsp['connectivities'].")
      }
    )))
  }
  list(graph = chosen$graph, name = chosen$name, notes = notes)
}

# The identity and launch defaults an object declares in its own record
# (Seurat misc$cellucid, SingleCellExperiment metadata(x)$cellucid), shaped
# as uns['cellucid'] is: id, name, description, citation (text, url), source
# (name, url) and defaults (embedding1d/2d/3d, modality, geneIdColumn,
# latentKey, vectorFieldDefault, obsKeys, normalizeEmbeddings,
# centroidMinPoints). The web app reads the same record when the object is
# opened from an .rds file.
.declared_components <- function(record, where) {
  if (is.null(record)) {
    return(list(components = list(), notes = list()))
  }
  if (!is.list(record)) {
    .abort(where, " must be a list such as list(id = \"my-study\", name = \"My study\").")
  }
  scalar <- function(value) if (is.null(value)) NULL else unlist(value, use.names = FALSE)
  # No one argument replaces the record, so its notes go with none (NA).
  notes <- list()
  # citation and source are list(text = , url = ) and list(name = , url = );
  # any other value is named and not read (cellucid-python reads only those).
  member <- function(value, name) if (is.list(value)) value[[name]] else NULL
  for (key in c("citation", "source")) {
    if (!is.null(record[[key]]) && !is.list(record[[key]])) {
      notes <- c(notes, list(.note(
        NA_character_, "not-the-record-form", paste0(where, "$", key),
        where, "$", key, ": not read, it must be ",
        if (key == "citation") "list(text = , url = )" else "list(name = , url = )", "."
      )))
    }
  }
  out <- list(
    dataset_id = scalar(record$id),
    dataset_name = scalar(record$name),
    dataset_description = scalar(record$description),
    citation_text = scalar(member(record$citation, "text")),
    citation_url = scalar(member(record$citation, "url")),
    source_name = scalar(member(record$source, "name")),
    source_url = scalar(member(record$source, "url"))
  )
  defaults <- record$defaults
  if (!is.null(defaults)) {
    slots <- list()
    for (slot in c("1d", "2d", "3d")) {
      spec <- defaults[[paste0("embedding", slot)]]
      if (is.null(spec)) next
      slots[[slot]] <- if (is.list(spec)) {
        list(key = scalar(spec$key), columns = as.integer(unlist(spec$columns)) + 1L)
      } else {
        scalar(spec)
      }
    }
    if (length(slots) > 0L) out$embedding_defaults <- slots
    out$latent_key <- scalar(defaults$latentKey)
    out$obs_keys <- if (!is.null(defaults$obsKeys)) as.character(unlist(defaults$obsKeys))
    out$var_gene_id_column <- scalar(defaults$geneIdColumn)
    out$vector_field_default <- scalar(defaults$vectorFieldDefault)
    out$modality <- scalar(defaults$modality)
    out$normalize_embeddings <- scalar(defaults$normalizeEmbeddings)
    out$centroid_min_points <- scalar(defaults$centroidMinPoints)
    # knn and expression are launch defaults too, which cellucid_prepare()
    # writes for no file (it stores X and obsp['connectivities'], the ones the
    # viewer opens with): left out, as cellucid-python's prepare() leaves them.
    unknown <- setdiff(names(defaults), c(
      paste0("embedding", c("1d", "2d", "3d")), "latentKey", "obsKeys", "geneIdColumn",
      "vectorFieldDefault", "modality", "normalizeEmbeddings", "centroidMinPoints",
      "knn", "expression"
    ))
    if (length(unknown) > 0L) {
      notes <- c(notes, list(.note(
        NA_character_, "not-a-record-part", paste0(where, "$defaults$", unknown),
        where, "$defaults: not written, no such launch default: ", .format_value_list(unknown), "."
      )))
    }
  }
  # The caller's column of the cells' totals (over all genes, or over the
  # source's gene panel) stays named (total_counts =, with what it covers,
  # total_counts_over =); totals over the stored genes are summed again.
  totals <- record$totalCounts
  if (is.list(totals)) {
    named_over <- function(entry) is.list(entry) && isTRUE(scalar(entry$over) %in% .total_counts_over_named)
    if (!is.null(totals$field)) {
      if (named_over(totals)) {
        out$total_counts <- scalar(totals$field)
        if (identical(scalar(totals$over), .total_counts_over_panel)) out$total_counts_over <- .total_counts_over_panel
      }
    } else {
      kept <- Filter(named_over, totals)
      if (length(kept) > 0L) {
        out$total_counts <- vapply(kept, function(entry) scalar(entry$field), character(1L))
        panel <- names(Filter(function(entry) identical(scalar(entry$over), .total_counts_over_panel), kept))
        if (length(panel) > 0L) out$total_counts_over <- stats::setNames(rep(.total_counts_over_panel, length(panel)), panel)
      }
    }
  }
  list(components = Filter(Negate(is.null), out), notes = notes)
}

# --- Seurat --------------------------------------------------------------------

.dataset_from_seurat <- function(object, keys = character()) {
  version <- tryCatch(as.character(methods::slot(object, "version")), error = function(error) NA_character_)
  if (is.na(version) || utils::compareVersion(version, "3.0.0") < 0) {
    .abort(
      "This Seurat object was made by Seurat ", if (is.na(version)) "before 3.0" else version,
      ", which Cellucid does not read. Update it first: ",
      "data <- SeuratObject::UpdateSeuratObject(data)."
    )
  }
  assays <- methods::slot(object, "assays")
  v5 <- vapply(assays, function(assay) methods::.hasSlot(assay, "layers"), logical(1L))
  if (any(v5) && utils::packageVersion("SeuratObject") < "5.0.0") {
    .abort(
      "This Seurat object has Seurat v5 assays (", .format_value_list(names(assays)[v5]),
      "), which SeuratObject ", as.character(utils::packageVersion("SeuratObject")),
      " cannot read. Install SeuratObject 5 or later: install.packages(\"SeuratObject\")."
    )
  }
  meta <- methods::slot(object, "meta.data")
  cells <- rownames(meta)
  if (is.null(cells) || length(cells) == 0L) cells <- colnames(object)
  notes <- list()

  stored <- .storable_columns(meta, "Seurat meta.data", "meta.data", "obs")
  obs <- stored$frame
  rownames(obs) <- cells
  notes <- c(notes, stored$notes)
  ident <- methods::slot(object, "active.ident")
  if (length(ident) == length(cells) && !"active_ident" %in% names(obs)) {
    if (!is.null(names(ident))) ident <- ident[cells]
    obs$active_ident <- unname(ident)
  }

  embeddings <- list()
  for (name in names(methods::slot(object, "reductions"))) {
    reduction <- methods::slot(object, "reductions")[[name]]
    # A table's column names are the reduction's misc$columns (Seurat names its columns by its key).
    columns <- tryCatch(methods::slot(reduction, "misc")[["columns"]], error = function(error) NULL)
    embeddings[[name]] <- .reduction_embedding(methods::slot(reduction, "cell.embeddings"), if (is.character(columns)) columns)
  }
  placed <- .place_embeddings(embeddings, cells, "Seurat reduction", "reductions", "seurat",
                              c(.recorded_reduction_keys(object, "seurat"), .named_reduction_keys(keys, "seurat")))
  notes <- c(notes, placed$notes)

  active <- as.character(methods::slot(object, "active.assay"))
  order <- c(intersect(active, names(assays)), setdiff(names(assays), active))
  modalities <- list()
  for (name in order) {
    read <- .seurat_assay(assays[[name]], name, cells)
    notes <- c(notes, read$notes)
    if (!is.null(read$modality)) modalities[[name]] <- read$modality
  }

  graphs <- methods::slot(object, "graphs")
  # The graphs the viewer's default rule would open with, in its order
  # (.graph_candidates: connectivities, <active>_snn, any other *_snn); the
  # first that is a cells x cells symmetric matrix is written.
  candidates <- .graph_candidates(names(graphs), active)
  chosen <- .choose_graph(graphs[candidates], names(graphs), cells, "Seurat graph", "graphs")
  notes <- c(notes, chosen$notes)

  misc <- tryCatch(methods::slot(object, "misc"), error = function(error) list())
  # [[ ]], never $: $ matches a partial name (misc$cellucid would read
  # misc$cellucid_highlight__..._colors when there is no cellucid record).
  declared <- .declared_components(misc[["cellucid"]], "misc$cellucid")
  notes <- c(notes, declared$notes)
  components <- declared$components
  project <- tryCatch(as.character(methods::slot(object, "project.name")), error = function(error) "")
  if (is.null(components$dataset_name) && length(project) == 1L && nzchar(project) &&
      !identical(project, "SeuratProject")) {
    components$dataset_name <- project
  }
  components$embeddings <- placed$embeddings
  components$obs <- obs
  # Seurat's own counts of each assay (nCount_RNA) stay the dataset's (.modality_columns).
  components$object_level <- function(column) grepl("^n(Count|Feature)_.", column)
  # Scanpy's colors of its columns, kept in misc as uns['<column>_colors'].
  components$obs_colors <- .held_obs_colors(function(key) misc[[key]], names(obs))
  components$connectivities <- chosen$graph
  # Scanpy's record of the graph, kept in misc as uns['neighbors'] (the
  # session apply writes it there).
  record <- .held_neighbors(misc, chosen$name, "misc")
  notes <- c(notes, record$notes)
  components$neighbors <- record$component
  components$modalities <- modalities
  components$notes <- lapply(notes, .note_prefixed, "From the Seurat object: ")
  components$kind <- "Seurat"
  components
}

# One Seurat assay as a modality: its expression (data, else counts), its var
# and its cells. The store holds one matrix per modality: the layers not
# written (counts beside data, scale.data, any other) are named in a note, as
# cellucid-python names the layers and raw of an AnnData it does not write.
.seurat_assay <- function(assay, name, cells) {
  where <- paste0("assays$", name)
  notes <- list()
  layers_not_read <- function(other) {
    .note("gene_expression", "one-matrix", paste0(where, "$", other), where, " layers not read: ", .format_value_list(other), ".")
  }
  if (methods::.hasSlot(assay, "layers")) {
    layer_names <- names(methods::slot(assay, "layers"))
    split <- grepl("^(counts|data)\\.", layer_names)
    if (any(split)) {
      # JoinLayers() returns a new assay; the caller's object is untouched.
      # It exists from SeuratObject 5, which a v5 assay implies (checked in
      # .dataset_from_seurat()); it is looked up when called, so R CMD check
      # with SeuratObject 4 installed does not report it missing.
      assay <- getExportedValue("SeuratObject", "JoinLayers")(assay)
      layer_names <- names(methods::slot(assay, "layers"))
    }
    # The layer as stored, named by the assay's own record of its cells and
    # features (LayerData() would subset it, which copies it).
    layer <- function(kind) {
      if (!kind %in% layer_names) return(NULL)
      matrix <- .readable_matrix(methods::slot(assay, "layers")[[kind]], paste0(where, " layer ", kind))
      dimnames(matrix) <- list(
        SeuratObject::Features(assay, layer = kind),
        SeuratObject::Cells(assay, layer = kind)
      )
      matrix
    }
    data <- layer("data")
    # counts is read only when there is no data: the store holds one matrix
    # per modality.
    counts <- if (is.null(data)) layer("counts")
    other <- setdiff(layer_names, if (is.null(data)) "counts" else "data")
    if (length(other) > 0L) notes <- c(notes, list(layers_not_read(other)))
    features <- rownames(if (!is.null(data)) data else counts)
    meta <- methods::slot(assay, "meta.data")
    var_frame <- if (nrow(meta) == length(SeuratObject::Features(assay))) {
      rownames(meta) <- SeuratObject::Features(assay)
      meta[features, , drop = FALSE]
    } else {
      data.frame(row = seq_along(features))[, 0L, drop = FALSE]
    }
    variable <- tryCatch(SeuratObject::VariableFeatures(assay), error = function(error) {
      notes <<- c(notes, list(.note(
        "var", "read-failed", paste0(where, "$var.features"),
        where, " variable features were not read (", conditionMessage(error), "); var has no highly_variable column."
      )))
      character()
    })
  } else {
    present <- function(matrix) !is.null(matrix) && length(dim(matrix)) == 2L && all(dim(matrix) > 0L)
    data <- methods::slot(assay, "data")
    counts <- if (methods::.hasSlot(assay, "counts")) methods::slot(assay, "counts") else NULL
    if (!present(data)) data <- NULL
    if (!present(counts)) counts <- NULL
    scaled <- if (methods::.hasSlot(assay, "scale.data")) methods::slot(assay, "scale.data")
    other <- c(if (!is.null(data) && !is.null(counts)) "counts", if (present(scaled)) "scale.data")
    if (length(other) > 0L) notes <- c(notes, list(layers_not_read(other)))
    features <- rownames(if (!is.null(data)) data else counts)
    meta <- methods::slot(assay, "meta.features")
    var_frame <- if (nrow(meta) == length(features)) {
      meta[features, , drop = FALSE]
    } else {
      data.frame(row = seq_along(features))[, 0L, drop = FALSE]
    }
    variable <- methods::slot(assay, "var.features")
  }
  primary <- if (!is.null(data)) data else counts
  if (is.null(primary)) {
    return(list(modality = NULL, notes = list(.note(
      "gene_expression", "no-matrix", where, where, " has neither data nor counts and was not read."
    ))))
  }
  stored <- .storable_columns(var_frame, paste0(where, " feature metadata"), paste0(where, "$meta.features"), "var")
  var <- stored$frame
  notes <- c(notes, stored$notes)
  rownames(var) <- features
  if (!"highly_variable" %in% names(var) && length(variable) > 0L) {
    var$highly_variable <- features %in% variable
  }
  assay_cells <- colnames(primary)
  list(
    modality = list(
      name = name,
      gene_expression = .feature_major(primary),
      var = var,
      cells = if (identical(as.character(assay_cells), as.character(cells))) NULL else assay_cells
    ),
    notes = notes
  )
}

# --- SingleCellExperiment and SummarizedExperiment -------------------------------

.dataset_from_experiment <- function(object, keys = character()) {
  is_sce <- methods::is(object, "SingleCellExperiment")
  if (is_sce) {
    .require_object_package("SingleCellExperiment", "SingleCellExperiment")
    version <- tryCatch(object@int_metadata$version, error = function(error) NULL)
    if (is.null(version) || !methods::.hasSlot(object, "int_colData") ||
        utils::compareVersion(as.character(version), "1.7.1") < 0) {
      .abort(
        "This SingleCellExperiment was made by SingleCellExperiment ",
        if (is.null(version)) "before 1.8" else as.character(version),
        ", which Cellucid does not read. Update it first: data <- updateObject(data)."
      )
    }
  }
  .require_object_package("SummarizedExperiment", "SummarizedExperiment")
  kind <- if (is_sce) "SingleCellExperiment" else "SummarizedExperiment"
  cells <- colnames(object)
  if (is.null(cells)) cells <- as.character(seq_len(ncol(object)) - 1L)
  notes <- list()
  if (anyDuplicated(cells)) {
    # Made unique as anndata's obs_names_make_unique() does (cellucid-python's
    # resolve_obs): every part of the object follows its columns, so they are
    # renamed in place, and the assays and embeddings keep their cells.
    unique_names <- .make_unique_names(as.character(cells))
    .say_note(.names_made_unique_note("obs", unique_names$renamed, "Cell names"))
    cells <- unique_names$names
    colnames(object) <- cells
  }

  col_data <- SummarizedExperiment::colData(object)
  frame <- if (ncol(col_data) == 0L) {
    data.frame(row = seq_len(ncol(object)))[, 0L, drop = FALSE]
  } else {
    structure(
      lapply(stats::setNames(nm = names(col_data)), function(name) col_data[[name]]),
      class = "data.frame", row.names = .set_row_names(ncol(object))
    )
  }
  stored <- .storable_columns(frame, paste0(kind, " colData"), "colData", "obs")
  obs <- stored$frame
  notes <- c(notes, stored$notes)
  rownames(obs) <- cells

  embeddings <- list()
  if (is_sce) {
    factors <- SingleCellExperiment::sizeFactors(object)
    if (!is.null(factors) && !any(c("size_factor", "sizeFactor") %in% names(obs))) {
      obs$size_factor <- as.double(factors)
    }
    embeddings <- lapply(as.list(SingleCellExperiment::reducedDims(object)), function(matrix) {
      matrix <- .reduced_dim_matrix(matrix)
      if (is.matrix(matrix)) .reduction_embedding(matrix, colnames(matrix)) else matrix
    })
  }
  placed <- .place_embeddings(embeddings, cells, "reducedDim", "reducedDims", "sce",
                              if (is_sce) c(.recorded_reduction_keys(object, "sce"), .named_reduction_keys(keys, "sce")) else character())
  notes <- c(notes, placed$notes)

  main <- if (is_sce) {
    name <- tryCatch(SingleCellExperiment::mainExpName(object), error = function(error) NULL)
    if (is.null(name) || is.na(name) || !nzchar(name)) "main" else name
  } else {
    "main"
  }
  modalities <- list()
  read <- .experiment_modality(object, main, cells, kind, "")
  notes <- c(notes, read$notes)
  if (!is.null(read$modality)) modalities[[main]] <- read$modality
  if (is_sce) {
    for (name in SingleCellExperiment::altExpNames(object)) {
      read <- .experiment_modality(
        SingleCellExperiment::altExp(object, name), name, cells, paste0("altExp '", name, "'"), paste0("altExps$", name, "$")
      )
      notes <- c(notes, read$notes)
      if (!is.null(read$modality)) modalities[[name]] <- read$modality
    }
  }

  graph <- list(graph = NULL, notes = list())
  if (is_sce) {
    pair_names <- SingleCellExperiment::colPairNames(object)
    # The colPairs the viewer's default rule would open with, in its order (.graph_candidates).
    preferred <- .graph_candidates(pair_names)
    pairs <- lapply(stats::setNames(nm = preferred), function(name) {
      SingleCellExperiment::colPair(object, name, asSparse = TRUE)
    })
    graph <- .choose_graph(pairs, pair_names, cells, "colPair", "colPairs")
    notes <- c(notes, graph$notes)
  }

  declared <- .declared_components(S4Vectors::metadata(object)[["cellucid"]], "metadata(x)$cellucid")
  notes <- c(notes, declared$notes)
  components <- declared$components
  components$embeddings <- placed$embeddings
  components$obs <- obs
  components$object_level <- function(column) FALSE
  # Scanpy's colors of its columns, kept in metadata(x) as uns['<column>_colors']
  # (zellkonverter carries uns there).
  components$obs_colors <- .held_obs_colors(function(key) S4Vectors::metadata(object)[[key]], names(obs))
  components$connectivities <- graph$graph
  # Scanpy's record of the graph, kept in metadata(x) as uns['neighbors']
  # (zellkonverter carries uns there, and the session apply writes it there).
  record <- .held_neighbors(S4Vectors::metadata(object), graph$name, "metadata(x)")
  notes <- c(notes, record$notes)
  components$neighbors <- record$component
  components$modalities <- modalities
  components$notes <- lapply(notes, .note_prefixed, paste0("From the ", kind, ": "))
  components$kind <- kind
  components
}

# One experiment (the main one or an alternative one) as a modality: logcounts
# (else counts, else the first assay) as X; the store holds one matrix per
# modality, so the other assays are not read, and are named. `what` names the
# experiment in a sentence, `at` where it is in the object ("" for the main
# one, "altExps$<name>$").
.experiment_modality <- function(experiment, name, cells, what, at) {
  assay_names <- SummarizedExperiment::assayNames(experiment)
  n_assays <- length(SummarizedExperiment::assays(experiment))
  if (n_assays == 0L) {
    return(list(modality = NULL, notes = list(.note(
      "gene_expression", "no-matrix", paste0(at, "assays"), what, " has no assay and was not read."
    ))))
  }
  if (is.null(assay_names) || any(!nzchar(assay_names))) {
    return(list(modality = NULL, notes = list(.note(
      "gene_expression", "unnamed-assays", paste0(at, "assays"),
      what, " has unnamed assays and was not read; name them with assayNames()."
    ))))
  }
  primary <- if ("logcounts" %in% assay_names) {
    "logcounts"
  } else if ("counts" %in% assay_names) {
    "counts"
  } else {
    assay_names[[1L]]
  }
  notes <- list()
  other <- setdiff(assay_names, primary)
  if (length(other) > 0L) {
    notes <- c(notes, list(.note(
      "gene_expression", "one-matrix", paste0(at, "assays$", other),
      what, " assays not read: ", .format_value_list(other), " (one matrix is written, '", primary, "')."
    )))
  }
  read <- function(assay_name) {
    matrix <- SummarizedExperiment::assay(experiment, assay_name, withDimnames = TRUE)
    .readable_matrix(matrix, paste0(what, " assay '", assay_name, "'"))
  }
  row_data <- SummarizedExperiment::rowData(experiment)
  frame <- if (ncol(row_data) == 0L) {
    data.frame(row = seq_len(nrow(experiment)))[, 0L, drop = FALSE]
  } else {
    structure(
      lapply(stats::setNames(nm = names(row_data)), function(column) row_data[[column]]),
      class = "data.frame", row.names = .set_row_names(nrow(experiment))
    )
  }
  stored <- .storable_columns(frame, paste0(what, " rowData"), paste0(at, "rowData"), "var")
  var <- stored$frame
  features <- rownames(experiment)
  if (!is.null(features)) rownames(var) <- features
  experiment_cells <- colnames(experiment)
  list(
    modality = list(
      name = name,
      gene_expression = .feature_major(read(primary)),
      var = var,
      cells = if (is.null(experiment_cells) || identical(as.character(experiment_cells), as.character(cells))) {
        NULL
      } else {
        experiment_cells
      }
    ),
    notes = c(notes, stored$notes)
  )
}

# An object of several modalities keeps a modality's own cell columns as
# <key>_<modality> (the session apply's naming, .computed_place): each is that
# modality's obs['<key>'] (the longest modality name a column ends with), as
# the web app reads the object (transcode/r-homes.js modalityColumns). An
# object of one modality keeps every column the dataset's; `object_level`
# names columns kept the dataset's whatever their name. Returns the dataset's
# columns and, by modality, a frame of its columns over every cell.
.modality_columns <- function(obs, modalities, object_level = function(column) FALSE) {
  by_modality <- list()
  if (length(modalities) < 2L || ncol(obs) == 0L) return(list(obs = obs, by_modality = by_modality))
  longest_first <- modalities[order(-nchar(modalities))]
  keep <- rep(TRUE, ncol(obs))
  for (index in seq_along(obs)) {
    column <- names(obs)[[index]]
    if (object_level(column)) next
    suffixes <- paste0("_", longest_first)
    owner <- which(nchar(column) > nchar(suffixes) & endsWith(column, suffixes))
    if (length(owner) == 0L) next
    modality <- longest_first[[owner[[1L]]]]
    key <- substr(column, 1L, nchar(column) - nchar(modality) - 1L)
    frame <- by_modality[[modality]]
    if (is.null(frame)) frame <- data.frame(row.names = rownames(obs))
    frame[[key]] <- obs[[index]]
    by_modality[[modality]] <- frame
    keep[[index]] <- FALSE
  }
  list(obs = obs[, keep, drop = FALSE], by_modality = by_modality)
}
