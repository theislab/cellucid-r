# What an R single-cell object holds, as the components of the dataset plan
# (dataset-plan.R): cellucid_prepare(data = ), cellucid_view() and
# cellucid_serve() read an object through this one extraction. The mapping is
# the web app's for the same object saved with saveRDS() (the transcoders in
# data/anndata/transcode/seurat.js, sce.js and r-bare-matrix.js), so the obs
# columns, the obsm keys and the modality names agree whichever way the object
# reaches the viewer:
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
# | images                              | spatialCoords, imgData             | obsm['spatial'], uns['spatial'] (tissue-images.R) |
# | misc$cellucid                       | metadata(x)$cellucid               | dataset identity and defaults |
#
# A reduction <name> is obsm['X_<name>'], its case kept, but for scater's
# names (PCA, UMAP, TSNE, DiffusionMap are X_pca, X_umap, X_tsne, X_diffmap),
# a reducedDim's or, as as.Seurat() keeps them, a Seurat reduction's:
# inst/reduced_dim_names.json, the web app's table, which the session apply
# writes a SingleCellExperiment's by too (.computed_reduction_name); a
# reduction already named X_<name> (as zellkonverter names an AnnData's obsm)
# is that key. A key without X_
# (scanvi, DM_EigenVectors) is written as the reduction of its own name,
# which read alone is X_<name>; it is read under its key when the object's
# record says an apply wrote it (.recorded_reduction_keys: DM_EigenVectors
# stays DM_EigenVectors), and when a session applied to the object names
# it (.named_reduction_keys: a session saved on the file names scanvi), so
# an object made from a file shows that file's keys to its session. The
# reading rule is inst/reduced_dim_names.json's `keys` cases, which the web
# app's reader runs too. A reduction that is a table is read as an obsm data
# frame of its columns: a Seurat reduction with misc$columns, a reducedDim
# the object's record says is one (.recorded_tables), and one the record does
# not list whose colnames are a table's (.positional_column_names).
#
# Seurat v5 split layers (counts.1, data.ctrl) are joined first, on a copy;
# the caller's object is never changed. One matrix of a modality is its X;
# further assays, and counts beside data, are read as layers = names them, and
# those counts for a viewer without being asked (layers.R). Matrices kept
# outside R's memory (BPCells, HDF5Array and other DelayedArray backends) stay
# there: they are read block by block as they are written or served
# (backed-matrix.R), never whole. scale.data is not read: it is dense, holds
# only the variable genes, and is derived from data.
#
# A matrix given alone is X: its rows the genes, its columns the cells, as
# these objects hold one (.dataset_from_matrix).
#
# SeuratObject, SingleCellExperiment and SummarizedExperiment are suggested,
# not imported: each is loaded only when an object of its class arrives.

# `keys`: the obsm keys a session applied to the object names
# (.named_reduction_keys), which its reductions are read under. `layers`: as
# cellucid_prepare() was given it (layers.R); a modality says which layers it can
# be asked for (`held`) and reads one when asked (`layer`), and its note names
# those left out. `alone`: the one modality written, of an object that may hold
# several; its graph and its record are then those the viewer opens the file with.
# `live`: the data are a viewer's, not a file's to be written.
.dataset_from <- function(data, keys = character(), layers = NULL, alone = NULL, live = FALSE) {
  classes <- class(data)
  package <- attr(classes, "package")
  if (inherits(data, "seurat") && !inherits(data, "Seurat")) {
    .argument_refused(
      "argument-data-version",
      "data is a Seurat v2 object (class 'seurat'), which Cellucid does not read. ",
      "Update it first: data <- SeuratObject::UpdateSeuratObject(data)."
    )
  }
  if (!is.null(package) && !identical(package, "methods") && !identical(package, ".GlobalEnv")) {
    .require_object_package(package, classes[[1L]])
  }
  if (methods::is(data, "Seurat")) {
    return(.dataset_from_seurat(data, keys, layers, alone, live))
  }
  if (methods::is(data, "SummarizedExperiment")) {
    return(.dataset_from_experiment(data, keys, layers, alone, live))
  }
  if (is.data.frame(data)) {
    .argument_refused(
      "argument-data-type",
      "data is a data frame. If it holds counts, genes in rows, pass data = as.matrix(data); ",
      "a data frame of the cells is obs."
    )
  }
  if (is.list(data) && !is.object(data)) {
    .argument_refused(
      "argument-data-type",
      "data is a list of ", length(data), " ", .plural(length(data), "object"), ". Pass one of them, as data[[1]]."
    )
  }
  if (length(dim(data)) == 2L) {
    return(.dataset_from_matrix(.readable_matrix(data, "data")))
  }
  .argument_refused(
    "argument-data-type",
    "data must be a Seurat, SingleCellExperiment or SummarizedExperiment object, or a matrix of genes x cells; ",
    "got ", .describe_class(data), "."
  )
}

# A matrix of genes x cells given alone, as the web app reads one saved with
# saveRDS() (r-bare-matrix.js): X, its row names the genes, its column names
# the cells (else their numbers from 0), nothing else.
.dataset_from_matrix <- function(matrix) {
  if (is.null(rownames(matrix))) {
    .argument_refused(
      "argument-gene-names-missing",
      "data is a matrix without row names, so nothing names its genes (its rows are the genes, its columns the cells). ",
      "Name them first: rownames(data) <- genes."
    )
  }
  cells <- colnames(matrix)
  if (is.null(cells)) cells <- as.character(seq_len(ncol(matrix)) - 1L)
  if (anyDuplicated(cells)) {
    unique_names <- .make_unique_names(as.character(cells))
    .say_note(.names_made_unique_note("obs", unique_names$renamed, "Cell names"))
    cells <- unique_names$names
  }
  colnames(matrix) <- cells
  obs <- data.frame(row = seq_along(cells))[, 0L, drop = FALSE]
  rownames(obs) <- cells
  list(
    embeddings = list(),
    obs = obs,
    object_level = function(column) FALSE,
    modalities = list(main = list(name = "main", gene_expression = .feature_major(matrix), var = NULL, cells = NULL)),
    notes = list(),
    kind = "matrix"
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
    .argument_refused(
      "argument-package-missing",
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
  kept <- character()
  skipped <- character()
  # By place: a name two columns have would read the first of them twice, and
  # the plan refuses it (.require_distinct_element_keys).
  for (at in seq_len(ncol(frame))) {
    name <- names(frame)[[at]]
    column <- frame[[at]]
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
    keep[[length(keep) + 1L]] <- column
    kept <- c(kept, name)
  }
  # The columns kept as they are. as.data.frame() would pass them to
  # data.frame() as named arguments, and an argument's name is a symbol, which
  # an R session that is not UTF-8 (Windows R before 4.2) makes native: a
  # column named in Greek would become "<U+03B1>", and then be refused as a
  # path.
  out <- if (length(keep) == 0L) {
    data.frame(row = seq_len(nrow(frame)))[, 0L, drop = FALSE]
  } else {
    structure(stats::setNames(keep, kept), class = "data.frame", row.names = .set_row_names(nrow(frame)))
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
  .argument_refused(
    "argument-expression-type",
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

# The obsm key each reduction or reducedDim of `names` is read as: the key
# `recorded` names for it (the object's record, .recorded_reduction_keys:
# DM_EigenVectors stays DM_EigenVectors; a session's, .named_reduction_keys:
# scanvi stays scanvi), else scanpy's key for a name of scater's, else the
# name itself when it is already a key (X_umap), else X_<name>.
.reduction_obsm_keys <- function(names, recorded = character()) {
  names <- as.character(names)
  keys <- names
  bare <- !startsWith(names, .embedding_key_prefix)
  keys[bare] <- paste0(.embedding_key_prefix, names[bare])
  scater <- .reduced_dim_names()
  at <- match(names, scater)
  keys[!is.na(at)] <- names(scater)[at[!is.na(at)]]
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
# A named character vector, key by reduction name. `default`: the object's
# default modality (.computed_modalities).
.recorded_reduction_keys <- function(data, kind, default = .computed_modalities(data)$default) {
  out <- character()
  for (element in .recorded_obsm(data)) {
    if (is.null(element$modality) || identical(element$modality, default)) out[[.computed_reduction_name(element$key, kind)]] <- element$key
  }
  out
}

# Each obsm element the object's record of computed results lists:
# list(slot, key, modality, table), `table` whether the record says it is one
# (`tables`), whose columns' names are kept whatever they say.
.recorded_obsm <- function(data) {
  out <- list()
  for (entry in .object_record(data)$computed) {
    if (!is.list(entry)) next
    tables <- as.character(unlist(entry$tables))
    for (name in as.character(unlist(entry$keys))) {
      element <- .computed_element_of_name(name)
      if (identical(element$slot, "obsm")) out[[length(out) + 1L]] <- c(element, table = name %in% tables)
    }
  }
  out
}

# Whether each reducedDim `names` is a table by the object's record: the one
# read as a table's key (.reduction_obsm_keys), or, of a modality other than
# the default one, the one written for it (<name>_<modality>, .computed_place).
.recorded_tables <- function(data, names, default = .computed_modalities(data)$default) {
  keys <- .reduction_obsm_keys(names, .recorded_reduction_keys(data, "sce", default))
  of <- logical(length(names))
  for (element in Filter(function(element) element$table, .recorded_obsm(data))) {
    of <- of | if (is.null(element$modality) || identical(element$modality, default)) {
      keys == element$key
    } else {
      names == paste0(.computed_reduction_name(element$key, "sce"), "_", element$modality)
    }
  }
  of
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
  alone <- .reduction_obsm_keys(names)
  listed <- which(alone != keys & !alone %in% keys)
  listed <- listed[!duplicated(names[listed])]
  stats::setNames(keys[listed], names[listed])
}

# Whether a reducedDim's column names say only each column's place: none,
# or one text followed by 1..k or 0..k-1 (PC1, UMAP_1, tSNE1, DC1, V1). Any
# other names are a table's, read as a data frame (Alpha, Beta): the rule for
# one no record of computed results lists (.recorded_tables).
# inst/reduced_dim_names.json holds the cases the web app's reader
# (data/anndata/transcode/sce.js) runs too.
.positional_column_names <- function(names) {
  if (is.null(names) || length(names) == 0L) return(TRUE)
  names <- as.character(names)
  prefix <- sub("[0-9]+$", "", names[[1L]])
  identical(names, paste0(prefix, seq_along(names))) || identical(names, paste0(prefix, seq_along(names) - 1L))
}

# The obsm embeddings of an object's reductions: each matrix's rows placed in
# the dataset's cell order by name, NA for a cell it has no row of (one
# computed on some of the cells); one that names none of the cells is left out
# and named, and so is one read as a key an earlier one is read as (scater's
# UMAP beside a umap), as the web app reads it, and one that has no cell with a
# value in every column. `what` names a reduction in a sentence, `place` where
# the object keeps them (reductions, reducedDims). `tables` of what it returns:
# the keys of the tables, whose columns keep their names
# (.resolve_embeddings()).
.place_embeddings <- function(embeddings, cells, what, place, recorded = character()) {
  out <- list()
  notes <- list()
  # The name each key placed so far was read from.
  read_from <- character()
  keys <- .reduction_obsm_keys(names(embeddings), recorded)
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
    if (is.null(rows) || (length(rows) > 0L && all(is.na(rows)))) {
      notes <- c(notes, list(.note(
        "embeddings", "other-cells", element,
        what, " '", name, "' has ", nrow(matrix), " ", .plural(nrow(matrix), "row"), " for ", length(cells), " ",
        .plural(length(cells), "cell"), if (is.null(rows)) " and does not name them" else " and names none of them", ", and was not read."
      )))
      next
    }
    matrix <- matrix[rows, , drop = FALSE]
    rownames(matrix) <- cells
    if (nrow(matrix) > 0L && !any(rowSums(!is.finite(matrix)) == 0L)) {
      notes <- c(notes, list(.note(
        "embeddings", "not-coordinates", element, what, " '", name, "' has no cell with a value in every column and was not read."
      )))
      next
    }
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
  list(embeddings = out, tables = names(Filter(is.data.frame, out)), notes = notes)
}

# A matrix of numbers as a data frame of its columns, their names kept as
# they are (data.frame() would make them syntactic).
.numeric_frame <- function(matrix) {
  columns <- lapply(seq_len(ncol(matrix)), function(at) unname(matrix[, at]))
  structure(stats::setNames(columns, colnames(matrix)), class = "data.frame", row.names = rownames(matrix))
}

# A reduction's embedding as it is read: a data frame of its `columns` when it
# is a table (`table`: Seurat keeps the names of one in the reduction's misc,
# and only of one; the object's record says which reducedDims are) or they
# are a table's names (.positional_column_names), else a matrix.
.reduction_embedding <- function(matrix, columns, table) {
  if (is.null(columns) || length(columns) != ncol(matrix) || (!table && .positional_column_names(columns))) {
    return(if (is.data.frame(matrix)) as.matrix(matrix) else matrix)
  }
  matrix <- as.matrix(matrix)
  colnames(matrix) <- columns
  .numeric_frame(matrix)
}

# The neighbor graph: the first of `graphs` (the candidates, in the order
# given) that is a cells x cells matrix over the dataset's cells, exactly
# symmetric once its diagonal is removed. Each candidate passed over is named,
# and so is every other graph of `every` (the names of all the object's
# graphs), not read: one graph is written. `what` names a graph in a
# sentence, `place` where the object keeps them (graphs, colPairs), `as` where
# the one chosen is written.
.choose_graph <- function(graphs, every, cells, what, place, as = "obsp['connectivities']") {
  notes <- list()
  passed <- character()
  chosen <- NULL
  pass <- function(name, reason, ...) {
    notes <<- c(notes, list(.note("connectivities", reason, paste0(place, "$", name), what, " '", name, "' ", ...)))
    passed <<- c(passed, name)
  }
  for (name in names(graphs)) {
    graph <- graphs[[name]]
    if (!inherits(graph, "Matrix") && !.is_base_numeric_matrix(graph)) next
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
    graph <- .as_dgcmatrix(graph)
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
        paste0("cellucid_prepare() writes one neighbor graph, ", what, " '", chosen$name, "', as ", as, ".")
      }
    )))
  }
  list(graph = chosen$graph, name = chosen$name, notes = notes)
}

# --- Seurat --------------------------------------------------------------------

.dataset_from_seurat <- function(object, keys = character(), layers = NULL, alone = NULL, live = FALSE) {
  version <- tryCatch(as.character(methods::slot(object, "version")), error = function(error) NA_character_)
  if (is.na(version) || utils::compareVersion(version, "3.0.0") < 0) {
    .argument_refused(
      "argument-data-version",
      "This Seurat object was made by Seurat ", if (is.na(version)) "before 3.0" else version,
      ", which Cellucid does not read. Update it first: ",
      "data <- SeuratObject::UpdateSeuratObject(data)."
    )
  }
  assays <- .seurat_assays(object)
  v5 <- vapply(assays, function(assay) methods::.hasSlot(assay, "layers"), logical(1L))
  if (any(v5) && utils::packageVersion("SeuratObject") < "5.0.0") {
    .argument_refused(
      "argument-package-missing",
      "This Seurat object has Seurat v5 assays (", .format_value_list(names(assays)[v5]),
      "), which SeuratObject ", as.character(utils::packageVersion("SeuratObject")),
      " cannot read. Install SeuratObject 5 or later: install.packages(\"SeuratObject\")."
    )
  }
  active <- as.character(methods::slot(object, "active.assay"))
  cells <- .object_cells(object)
  notes <- list()

  stored <- .storable_columns(.object_cell_table(object), "Seurat meta.data", "meta.data", "obs")
  obs <- stored$frame
  rownames(obs) <- cells
  notes <- c(notes, stored$notes)

  modalities <- list()
  assay_notes <- list()
  for (name in names(assays)) {
    read <- .seurat_assay(assays[[name]], name, cells, .layers_asked(layers, name, live))
    assay_notes <- c(assay_notes, read$notes)
    if (!is.null(read$modality)) modalities[[name]] <- read$modality
  }
  modalities <- .assays_as_layers(modalities)
  # An assay of a part of the cells (SketchData()'s) is a modality of its own cells.
  partial <- Filter(function(modality) !is.null(modality$cells) && length(modality$cells) < length(cells), modalities)

  embeddings <- list()
  for (name in names(methods::slot(object, "reductions"))) {
    reduction <- methods::slot(object, "reductions")[[name]]
    # A table's column names are the reduction's misc$columns (Seurat names its columns by its key).
    columns <- tryCatch(methods::slot(reduction, "misc")[["columns"]], error = function(error) NULL)
    embeddings[[name]] <- .reduction_embedding(methods::slot(reduction, "cell.embeddings"), if (is.character(columns)) columns, table = TRUE)
  }
  recorded <- c(.recorded_reduction_keys(object, "seurat"), .named_reduction_keys(keys, "seurat"))
  owner <- vapply(names(embeddings), function(name) {
    reduction <- methods::slot(object, "reductions")[[name]]
    .partial_assay_of(reduction, rownames(methods::slot(reduction, "cell.embeddings")), partial)
  }, character(1L))
  placed <- .place_embeddings(embeddings[is.na(owner)], cells, "Seurat reduction", "reductions", recorded)
  notes <- c(notes, placed$notes)
  for (name in unique(owner[!is.na(owner)])) {
    own <- .place_embeddings(embeddings[owner %in% name], partial[[name]]$cells, "Seurat reduction", "reductions", recorded)
    notes <- c(notes, own$notes)
    modalities[[name]]$embeddings <- own$embeddings
    modalities[[name]]$embedding_tables <- own$tables
  }
  tissue <- .seurat_tissue(object, cells)
  notes <- c(notes, tissue$notes)
  placed$embeddings <- .place_tissue(placed$embeddings, tissue$positions, names(modalities))
  notes <- c(notes, assay_notes)

  graphs <- methods::slot(object, "graphs")
  # The graphs the viewer's default rule would open with, in its order
  # (.graph_candidates: connectivities, that of the assay it opens on -- the
  # one written `alone`, else the active one --, any other *_snn); the
  # first that is a cells x cells symmetric matrix is written.
  owner <- vapply(names(graphs), function(name) .partial_assay_of(graphs[[name]], rownames(graphs[[name]]), partial), character(1L))
  whole <- names(graphs)[is.na(owner)]
  opened <- if (isTRUE(alone %in% names(assays))) alone else active
  chosen <- .choose_graph(graphs[.graph_candidates(whole, opened)], whole, cells, "Seurat graph", "graphs")
  notes <- c(notes, chosen$notes)
  for (name in unique(owner[!is.na(owner)])) {
    of <- names(graphs)[owner %in% name]
    own <- .choose_graph(graphs[.graph_candidates(of, name)], of, partial[[name]]$cells, "Seurat graph", "graphs",
                         as = paste0("mod/", name, "/obsp['connectivities']"))
    notes <- c(notes, own$notes)
    modalities[[name]]$connectivities <- own$graph
  }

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
  components$embedding_tables <- placed$tables
  components$obs <- obs
  components$obs_called <- "data@meta.data"
  # Seurat's own counts of each assay (nCount_RNA) stay the dataset's (.modality_columns).
  components$object_level <- function(column) grepl("^n(Count|Feature)_.", column)
  components$recorded <- list(at = "misc$cellucid", held = names(declared$components))
  # Scanpy's colors of its columns, kept in misc as uns['<column>_colors'].
  components$obs_colors <- .held_obs_colors(function(key) misc[[key]], names(obs))
  # The names of an array's columns, kept in misc as uns' lists are.
  components$column_names <- .held_column_names(placed$embeddings, function(key) misc[[key]])
  components$connectivities <- chosen$graph
  # Scanpy's record of the graph, kept in misc as uns['neighbors'] (the
  # session apply writes it there).
  record <- .held_neighbors(misc, chosen$name, "misc")
  notes <- c(notes, record$notes)
  components$neighbors <- record$component
  components$spatial <- if (is.null(tissue$component)) .held_tissue(misc[["spatial"]], "misc$spatial") else tissue$component
  components$modalities <- modalities
  components$notes <- lapply(notes, .note_prefixed, "From the Seurat object: ")
  components$kind <- "Seurat"
  components
}

# The modalities, each also asked for a layer by another assay's name: the
# tools that count spliced and unspliced reads give Seurat an assay of each, of
# the genes and cells of the first. An assay's own layer is the one read of a
# name both have, and of another assay its counts, else its data.
.assays_as_layers <- function(modalities) {
  sources <- modalities
  lapply(modalities, function(modality) {
    others <- setdiff(names(sources), c(modality$name, modality$held))
    own <- modality$layer
    beside <- list(features = rownames(modality$var), cells = colnames(modality$gene_expression$matrix))
    modality$layer <- function(name) {
      if (!name %in% others) return(own(name))
      source <- sources[[name]]
      kind <- if ("counts" %in% source$held) "counts" else "data"
      .layer_beside(source$layer(kind), beside$features, beside$cells, paste0("assays$", name, " layer ", kind))
    }
    modality$held <- c(modality$held, others)
    modality
  })
}

# The assays of a Seurat object, the active one first.
.seurat_assays <- function(object) {
  assays <- methods::slot(object, "assays")
  active <- as.character(methods::slot(object, "active.assay"))
  assays[c(intersect(active, names(assays)), setdiff(names(assays), active))]
}

# A Seurat object's cell table as the viewer shows it: meta.data, and the
# identities (Idents()) as the column active_ident where it has none of that
# name.
.seurat_cell_table <- function(object) {
  table <- methods::slot(object, "meta.data")
  ident <- methods::slot(object, "active.ident")
  if (length(ident) != nrow(table) || "active_ident" %in% names(table)) return(table)
  # As a list: a column assigned to a data frame renames two of one name.
  columns <- c(as.list(table), list(active_ident = unname(ident[.seurat_ident_order(object)])))
  structure(columns, class = "data.frame", row.names = attr(table, "row.names"))
}

# Where the identity of each cell stands: by its name, in the order of the
# cells where the identities do not name them.
.seurat_ident_order <- function(object) {
  at <- match(.object_cells(object), names(methods::slot(object, "active.ident")))
  if (anyNA(at)) seq_along(at) else at
}

# The object with `table`, its cell table (.seurat_cell_table) changed, written
# back. active_ident stands for the identities on the way back too: they take
# its values, so that Idents() has the names a person gave there, and
# meta.data holds no copy. `identities`: the name that column has in `table`;
# renamed, it is a column of meta.data too, of the same labels.
.seurat_with_cell_table <- function(object, table, identities) {
  made <- setdiff(names(.seurat_cell_table(object)), names(methods::slot(object, "meta.data")))
  if ("active_ident" %in% made && is.factor(table[[identities]])) {
    values <- table[[identities]][order(.seurat_ident_order(object))]
    methods::slot(object, "active.ident") <- stats::setNames(values, names(methods::slot(object, "active.ident")))
    if (identical(identities, "active_ident")) table[["active_ident"]] <- NULL
  }
  methods::slot(object, "meta.data") <- table
  object
}

# The names of a Seurat object's cells: its cell table's row names, which hold
# every cell where an assay holds a part of them (a sketch), when they name a
# cell of an assay. A table written over with other row names (1, 2, or a
# sample's own) keeps the cells' order and not their names: those are the
# first assay's that has as many cells. `assays`: the active one first. The web
# app's rule (seuratCells(), data/anndata/transcode/seurat.js).
.seurat_cells <- function(meta, assays) {
  named <- rownames(meta)
  held <- lapply(assays, colnames)
  if (length(named) > 0L && any(vapply(held, function(cells) any(cells %in% named), logical(1L)))) return(named)
  as_many <- lengths(held) == nrow(meta)
  if (any(as_many)) held[[which(as_many)[[1L]]]] else if (length(named) > 0L) named else held[[1L]]
}

# The assay of a part of the cells (`partial`, modalities by name) that a
# reduction or a graph was computed on: the one it names (assay.used), where
# its `rows` are cells of it. NA for one of every cell, which is the
# dataset's; the web app reads an .rds by the same rule
# (data/anndata/transcode/seurat.js).
.partial_assay_of <- function(part, rows, partial) {
  used <- tryCatch(as.character(methods::slot(part, "assay.used")), error = function(error) character())
  if (length(used) != 1L || !used %in% names(partial) || is.null(rows) || !all(rows %in% partial[[used]]$cells)) {
    return(NA_character_)
  }
  used
}

# One Seurat assay as a modality: its expression (data, else counts), its var
# and its cells. The store holds one matrix per modality: the layers not
# written (counts beside data, scale.data, any other but those `asked` for) are
# named in a note, as cellucid-python names the layers and raw of an AnnData it
# does not write.
.seurat_assay <- function(assay, name, cells, asked = character()) {
  where <- paste0("assays$", name)
  notes <- list()
  # The note of the layers `held` neither written as X (`written`) nor asked for: none or one. `split`: the assay holds a
  # layer in pieces (counts.1, counts.2), which GetAssayData() refuses until they are joined.
  layers_not_read <- function(held, written, split = FALSE) {
    other <- setdiff(held, c(written, asked))
    if (length(other) == 0L) return(list())
    object <- if (split) paste0("SeuratObject::JoinLayers(data, assay = ", .r_string(name), ")") else "data"
    list(.note(
      "gene_expression", "one-matrix", paste0(where, "$", other),
      where, " layers not read: ", .format_value_list(other), " ('", written, "' is written as X; to write a layer beside it: ",
      "modalities = ", deparse(name), ", layers = ", deparse(other[[1L]]), "; in its place: ",
      "modalities = ", .r_string(name), ", gene_expression = Matrix::t(SeuratObject::GetAssayData(", object, ", ", .r_string(other[[1L]]), ", assay = ", .r_string(name), ")))."
    ))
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
    written <- if (is.null(data)) "counts" else "data"
    held <- layer_names
    notes <- c(notes, layers_not_read(held, written, any(split)))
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
    held <- Filter(function(kind) methods::.hasSlot(assay, kind) && present(methods::slot(assay, kind)), c("counts", "data", "scale.data"))
    layer <- function(kind) .readable_matrix(methods::slot(assay, kind), paste0(where, " layer ", kind))
    notes <- c(notes, layers_not_read(held, if (is.null(data)) "counts" else "data"))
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
      cells = if (identical(as.character(assay_cells), as.character(cells))) NULL else assay_cells,
      held = held,
      counts_beside = !is.null(data) && "counts" %in% held,
      layer = function(kind) .layer_beside(layer(kind), features, assay_cells, paste0(where, " layer ", kind))
    ),
    notes = notes
  )
}

# --- SingleCellExperiment and SummarizedExperiment -------------------------------

.dataset_from_experiment <- function(object, keys = character(), layers = NULL, alone = NULL, live = FALSE) {
  is_sce <- methods::is(object, "SingleCellExperiment")
  if (is_sce) {
    .require_object_package("SingleCellExperiment", "SingleCellExperiment")
    version <- tryCatch(object@int_metadata$version, error = function(error) NULL)
    if (is.null(version) || !methods::.hasSlot(object, "int_colData") ||
        utils::compareVersion(as.character(version), "1.7.1") < 0) {
      .argument_refused(
        "argument-data-version",
        "This SingleCellExperiment was made by SingleCellExperiment ",
        if (is.null(version)) "before 1.8" else as.character(version),
        ", which Cellucid does not read. Update it first: data <- updateObject(data)."
      )
    }
  }
  .require_object_package("SummarizedExperiment", "SummarizedExperiment")
  kind <- if (is_sce) "SingleCellExperiment" else "SummarizedExperiment"
  cells <- .object_cells(object)
  notes <- list()
  if (anyDuplicated(cells)) {
    # Made unique as anndata's obs_names_make_unique() does (cellucid-python's
    # resolve_obs): every part of the object follows its columns, so they are
    # renamed in place, and the assays and embeddings keep their cells.
    unique_names <- .make_unique_names(cells)
    .say_note(.names_made_unique_note("obs", unique_names$renamed, "Cell names"))
    cells <- unique_names$names
    colnames(object) <- cells
  }

  stored <- .storable_columns(SummarizedExperiment::colData(object), paste0(kind, " colData"), "colData", "obs")
  obs <- stored$frame
  notes <- c(notes, stored$notes)
  rownames(obs) <- cells

  embeddings <- list()
  if (is_sce) {
    factors <- SingleCellExperiment::sizeFactors(object)
    if (!is.null(factors) && !any(c("size_factor", "sizeFactor") %in% names(obs))) {
      obs$size_factor <- as.double(factors)
    }
    embeddings <- as.list(SingleCellExperiment::reducedDims(object))
    embeddings <- Map(function(matrix, table) {
      matrix <- .reduced_dim_matrix(matrix)
      if (is.matrix(matrix) || is.data.frame(matrix)) .reduction_embedding(matrix, colnames(matrix), table) else matrix
    }, embeddings, .recorded_tables(object, names(embeddings)))
  }
  placed <- .place_embeddings(embeddings, cells, "reducedDim", "reducedDims",
                              if (is_sce) c(.recorded_reduction_keys(object, "sce"), .named_reduction_keys(keys, "sce")) else character())
  notes <- c(notes, placed$notes)
  tissue <- if (is_sce) .experiment_tissue(object, cells)
  notes <- c(notes, tissue$notes)

  main <- if (is_sce) {
    name <- tryCatch(SingleCellExperiment::mainExpName(object), error = function(error) NULL)
    if (is.null(name) || is.na(name) || !nzchar(name)) "main" else name
  } else {
    "main"
  }
  modalities <- list()
  record <- S4Vectors::metadata(object)[["cellucid"]]
  read <- .experiment_modality(object, main, cells, kind, "", .layers_asked(layers, main, live))
  notes <- c(notes, read$notes)
  if (!is.null(read$modality)) modalities[[main]] <- read$modality
  if (is_sce) {
    for (name in SingleCellExperiment::altExpNames(object)) {
      experiment <- SingleCellExperiment::altExp(object, name)
      read <- .experiment_modality(
        experiment, name, cells, paste0("altExp '", name, "'"), paste0("altExps$", name, "$"), .layers_asked(layers, name, live)
      )
      notes <- c(notes, read$notes, .experiment_cells_not_read(experiment, name, record_read = is.null(record) && identical(name, alone)))
      if (!is.null(read$modality)) modalities[[name]] <- read$modality
    }
  }
  placed$embeddings <- .place_tissue(placed$embeddings, tissue$positions, names(modalities))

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

  at <- "metadata(x)$cellucid"
  if (is.null(record) && is_sce && isTRUE(alone %in% SingleCellExperiment::altExpNames(object))) {
    # The object has none, and an alternative experiment written alone gives its own, whose names are its own.
    at <- paste0("altExps$", alone, "$metadata$cellucid")
    record <- .record_of_modality(S4Vectors::metadata(SingleCellExperiment::altExp(object, alone))[["cellucid"]], alone)
  }
  declared <- .declared_components(record, at)
  notes <- c(notes, declared$notes)
  components <- declared$components
  components$recorded <- list(at = at, held = names(declared$components))
  components$embeddings <- placed$embeddings
  components$embedding_tables <- placed$tables
  # The names of an array's columns, kept in metadata(x) as uns' lists are.
  components$column_names <- .held_column_names(placed$embeddings, function(key) S4Vectors::metadata(object)[[key]])
  components$obs <- obs
  components$obs_called <- "SummarizedExperiment::colData(data)"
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
  components$spatial <- if (is.null(tissue$component)) .held_tissue(S4Vectors::metadata(object)[["spatial"]], "metadata(x)$spatial") else tissue$component
  components$modalities <- modalities
  components$notes <- lapply(notes, .note_prefixed, paste0("From the ", kind, ": "))
  components$kind <- kind
  components
}

# The notes naming what an alternative experiment, an object of its own, keeps
# of the cells: its colData, reducedDims and colPairs. The cells' columns,
# reductions and graph are the object's own, where the session apply writes a
# modality's too (<key>_<experiment>, .modality_column), so those are read there.
# A file has one record, the object's (`record_read`: it has none, and this one's is read).
.experiment_cells_not_read <- function(experiment, name, record_read = FALSE) {
  held <- list(obs = list("colData", names(SummarizedExperiment::colData(experiment))))
  if (methods::is(experiment, "SingleCellExperiment")) {
    held$embeddings <- list("reducedDims", SingleCellExperiment::reducedDimNames(experiment))
    held$connectivities <- list("colPairs", SingleCellExperiment::colPairNames(experiment))
  }
  altexp <- paste0("SingleCellExperiment::altExp(data, ", .r_string(name), ")")
  record <- if (!record_read) intersect(.record_once, names(S4Vectors::metadata(experiment)[["cellucid"]]))
  at <- paste0("altExps$", name, "$metadata$cellucid")
  c(if (length(record) > 0L) list(.note(
    NA_character_, "of-a-modality", paste0(at, "$", record),
    at, " not written (", paste(record, collapse = ", "), "): the file has one record, metadata(x)$cellucid."
  )), lapply(Filter(function(component) length(held[[component]][[2L]]) > 0L, names(held)), function(component) {
    part <- held[[component]][[1L]]
    names <- held[[component]][[2L]]
    at <- paste0("altExps$", name, "$", part)
    first <- .r_string(names[[1L]])
    to <- .r_string(paste0(names[[1L]], "_", name))
    .note(
      component, "of-a-modality", paste0(at, "$", names),
      at, " not read: ", .format_value_list(names), " (the object's own are written", switch(
        part,
        colData = paste0("; to write one with them: data[[", to, "]] <- ", altexp, "[[", first, "]]"),
        reducedDims = paste0(
          "; to write one with them: SingleCellExperiment::reducedDim(data, ", to, ") <- ",
          "SingleCellExperiment::reducedDim(", altexp, ", ", first, ")"
        ),
        ""
      ), ")."
    )
  }))
}

# One experiment (the main one or an alternative one) as a modality: logcounts
# (else counts, else the first assay) as X; the store holds one matrix per
# modality, and the assays `asked` for beside it: the others are not read, and
# are named. `what` names the experiment in a sentence, `at` where it is in the
# object ("" for the main one, "altExps$<name>$").
.experiment_modality <- function(experiment, name, cells, what, at, asked = character()) {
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
  other <- setdiff(assay_names, c(primary, asked))
  if (length(other) > 0L) {
    notes <- c(notes, list(.note(
      "gene_expression", "one-matrix", paste0(at, "assays$", other),
      what, " assays not read: ", .format_value_list(other), " ('", primary, "' is written as X; to write an assay beside it: ",
      "modalities = ", deparse(name), ", layers = ", deparse(other[[1L]]), "; in its place: ",
      "modalities = ", .r_string(name), ", gene_expression = Matrix::t(SummarizedExperiment::assay(",
      if (nzchar(at)) paste0("SingleCellExperiment::altExp(data, ", .r_string(name), ")") else "data", ", ", .r_string(other[[1L]]), ")))."
    )))
  }
  read <- function(assay_name) {
    matrix <- SummarizedExperiment::assay(experiment, assay_name, withDimnames = TRUE)
    .readable_matrix(matrix, paste0(what, " assay '", assay_name, "'"))
  }
  stored <- .storable_columns(SummarizedExperiment::rowData(experiment), paste0(what, " rowData"), paste0(at, "rowData"), "var")
  var <- stored$frame
  # rowData's frame takes the rownames as its row names, which a data.frame
  # holds once each. Bioconductor allows a name twice (10x symbols), and so does
  # an AnnData's var index: those stay the matrix's row names, which name the
  # genes, as cellucid-python reads such var names (made unique where a gene is
  # named: prepare's index, the session's gene names).
  features <- rownames(experiment)
  if (!is.null(features) && !anyDuplicated(features)) rownames(var) <- features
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
      },
      held = assay_names,
      counts_beside = primary == "logcounts" && "counts" %in% assay_names,
      layer = read
    ),
    notes = c(notes, stored$notes)
  )
}

# An object of several modalities keeps a modality's own cell columns as
# <key>_<modality> (the session apply's naming, .computed_place): each is that
# modality's obs['<key>'] (the longest modality name a column ends with), as
# the web app reads the object (transcode/r-homes.js modalityColumns). An
# object of one modality keeps every column the dataset's; `object_level`
# names columns kept the dataset's whatever their name.
#
# Whose a column named `column` is, list(modality, key), or NULL for the
# dataset's; `rule`, list(modalities, object_level), of an object shown as
# several modalities, NULL of any other.
.modality_column <- function(column, rule) {
  if (is.null(rule) || rule$object_level(column)) return(NULL)
  longest_first <- rule$modalities[order(-nchar(rule$modalities))]
  suffixes <- paste0("_", longest_first)
  owner <- which(nchar(column) > nchar(suffixes) & endsWith(column, suffixes))
  if (length(owner) == 0L) return(NULL)
  modality <- longest_first[[owner[[1L]]]]
  list(modality = modality, key = substr(column, 1L, nchar(column) - nchar(modality) - 1L))
}

# The name the viewer shows a cell column by, its key in the modality whose it
# is (NULL: the dataset's); and the key there of a column by its name shown,
# NULL for one of another's. Every name is one of the dataset, whose records
# name a modality's column as the viewer does.
.shown_name <- function(key, modality = NULL) if (is.null(modality)) key else paste0(modality, ":", key)
.own_name <- function(shown, modality = NULL) {
  prefix <- if (is.null(modality)) "" else .shown_name("", modality)
  if (startsWith(shown, prefix)) substring(shown, nchar(prefix) + 1L)
}

# The dataset's columns and, by modality, a frame of its columns over every cell.
.modality_columns <- function(obs, rule) {
  owners <- lapply(names(obs), .modality_column, rule = rule)
  modality <- vapply(owners, function(of) of$modality %||% NA_character_, "")
  # By place, as a list: `[` and `[[<-` of a data frame rename two columns of one name.
  columns <- function(at, names) {
    structure(stats::setNames(as.list(obs)[at], names), class = "data.frame", row.names = attr(obs, "row.names"))
  }
  of_modality <- function(name) {
    at <- which(modality == name)
    columns(at, vapply(owners[at], function(of) of$key, ""))
  }
  shared <- which(is.na(modality))
  list(obs = columns(shared, names(obs)[shared]), by_modality = lapply(stats::setNames(nm = unique(modality[!is.na(modality)])), of_modality))
}
