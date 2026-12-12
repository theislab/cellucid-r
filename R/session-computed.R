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
# AnnData (slot), the form it takes there and the axis its rows are on (form,
# axis), how it is encoded and what a cell outside the cells it was computed
# on holds (outside). Each element is written by its form and axis: a method
# added to the web app needs nothing here unless it writes a structure of a
# pair this file does not write. No method is
# computed here: a result the file holds as its recipe only is reported as
# not applied, with how to get its values. The same rows have two other
# writers: cellucid-python's anndata_session/_computed.py and the web app's
# "Save AnnData with this state..." (app/history/exports/anndata-copy.js),
# compared with the shared golden history's expected plans.
#
# Where an element goes in an R object (.computed_place) is its home in the
# shared structure table (inst/computed_structures.json, each structure's
# `r`), which the web app's readers of an .rds read every element back from
# (transcode/r-homes.js), so the object opened there shows as the session
# showed it. R/dataset-from.R reads back the slots a Cellucid-ready AnnData
# holds (obs, var, obsm, the neighbor graph, its uns['neighbors'] and the
# colors): cellucid_prepare() and cellucid_view() write that store, as
# cellucid-python's prepare() does, and leave the other uns records and gene
# tables in the object. An R object has one cell frame: a modality's per-cell
# element is a column of it named <key>_<modality> (Seurat's own nCount_RNA
# convention), and a modality's reduction or record other than the default
# modality's (the active assay, the main experiment) is <name>_<modality>.
#
# | element                   | Seurat                                   | SingleCellExperiment                    |
# | ------------------------- | ---------------------------------------- | --------------------------------------- |
# | obs                       | meta.data column                         | colData column                          |
# | var (a modality's genes)  | the assay's feature metadata column      | rowData of the experiment (an altExp's) |
# | var.selection             | also VariableFeatures(), when the assay has none of its own | (rowData only)        |
# | obsm                      | reductions$<name> (key X_<name>)         | reducedDim(x, "<name>"), scater's names |
# | varm.loadings (with obsm) | the reduction's feature.loadings         | attr(reducedDim, "rotation")            |
# | obsp                      | graphs$<key> (a Graph)                   | colPair(x, "<key>")                     |
# | uns                       | misc$<key>                               | metadata(x)$<key>                       |
# | uns.decomposition         | misc$<key>, the reduction's stdev        | metadata(x)$<key>, attr "percentVar"    |
# | obsm.table (a frame)      | reductions$<name>, its columns' names in | reducedDim(x, "<name>"), colnames the   |
# |                           | the reduction's misc$columns             | frame's columns                         |
# | varm.table (a frame)      | misc$<key>, genes x columns, dimnames    | rowData's matrix column <key>           |
# | uns.cell                  | misc$<key>: the cell's row, from 0       | metadata(x)$<key>                       |
# | uns.cells                 | misc$<key>: the cells' names             | metadata(x)$<key>                       |
#
# A reduction is named as each package names its own: Seurat's in lower case
# (X_pca is pca, X_umap umap), a SingleCellExperiment's as scater names them
# (X_pca is PCA, X_umap UMAP, X_tsne TSNE, X_diffmap DiffusionMap:
# inst/reduced_dim_names.json, which R/dataset-from.R reads them back by); any
# other key is its name without X_. A key without X_ (DM_EigenVectors) is read
# back under itself by the object's record of what an apply wrote
# (.recorded_reduction_keys). Seurat names an embedding's columns by its key
# (DM_1, DM_2), so a frame's own column names go in the reduction's misc,
# where R/dataset-from.R and the web app read them back as a frame's.
#
# A cell (uns.cell, scanpy's iroot) is written as its row among the object's
# cells counted from 0, scanpy's value (cellucid_prepare() leaves it in the
# object, as it does the other uns records); cells
# (uns.cells, Palantir's waypoints) as the object's names of them. A session
# names cells by original position, and the object holds them in that order
# (an object in a stored order is refused first), so the row is the position.
#
# A graph of groups and each group's size (uns.abstraction, uns.sizes: a
# structure that follows its labeling) is written only where the grouping
# column, as this apply leaves the object, holds the categories the result
# was computed by, in order, a category the session renames counting as itself
# (.computed_follow; the web app's followLabelings, by the one rule its PAGA
# overlay draws by); one the object holds from its result already is taken off
# it ("remove", with why) by the apply that changes its grouping. Loadings are the rows of the genes a method used (a gene it did not use
# holds zeros, and is not a row), as RunPCA and runPCA keep them; stdev is
# the square root of each component's variance, percentVar 100 times its
# share of the variance. A SummarizedExperiment holds cell columns, gene
# columns and records, and no embedding or graph; a data frame cell columns
# and records. R has no raw matrix, so an element on raw's genes (raw.var,
# raw.varm) is not applied. Those rows, and a modality the object does not
# have, say why. A cell outside the cells a result was computed on is NA in a
# column (NaN stays NaN in a column of numbers), a row of NaN in an
# embedding, and has no edge in a graph.
#
# A key is held when the object has an element of that name where the
# element goes, letter case folded (as on a file system): held in another
# letter case, it is never written over and its row says so. An element
# written with another (a structure's `with`: PCA's loadings and its record
# go with its scores) is not applied when that one is not.
#
# The computed results an object holds are recorded in its cellucid record
# (misc$cellucid$computed, metadata(x)$cellucid$computed): a list, each
# list(id, method, recipe, keys), keys the elements held as "slot/key" or
# "<modality>:slot/key" (cellucid_computed_applied() reads it;
# uns['cellucid']['computed'] of an AnnData).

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

# The version of inst/computed_structures.json this package reads: each
# structure with its own form (a slot takes several) and follows, and
# scanpy's records that name an obs column (groupings, R/groupings.R).
.computed_structures_schema <- 4L

# What each kind of computed element is (inst/computed_structures.json, the
# web app's STRUCTURES): for each structure its slot, the form it takes
# there (a slot takes several: obsm an array or a frame, uns a value, a cell
# or cells) and the axis of that slot, its encoding (anndata's own
# encoding-type), what a cell outside the scope holds, what a gene the
# method did not use holds, the structure it is written with, and what its
# values are by besides its rows (follows: "labeling", the categories of
# the grouping its result read).
.computed_structures <- function() {
  if (is.null(.computed_state$structures)) {
    path <- system.file("computed_structures.json", package = "cellucid", mustWork = TRUE)
    document <- jsonlite::read_json(path, simplifyVector = FALSE)
    if (!identical(document$schema, .computed_structures_schema) || !is.list(document$structures)) {
      .abort("computed_structures.json is not the structure table this version reads (schema ", .computed_structures_schema, "); update the package.")
    }
    .computed_state$structures <- document
  }
  .computed_state$structures
}

# What writes each form and axis of the structure table ("<form>/<axis>"):
# a column of the cells, a column of the genes, a dense array of rows of the
# cells or of the genes, a graph of the cells, a record. A structure of
# another pair is one this version does not write.
.computed_writers <- c(
  `column/cells` = "column", `column/genes` = "column", `array/cells` = "rows", `array/genes` = "rows",
  `frame/cells` = "frame", `frame/genes` = "frame", `sparse/cells` = "graph", `value/` = "record",
  `cell/` = "cell", `cells/` = "cells"
)

.computed_structure <- function(structure) {
  entry <- .computed_structures()$structures[[structure]]
  if (is.null(entry)) {
    .abort("This session holds a computed element of the structure '", structure, "', which this version of cellucid does not know; update the package.")
  }
  entry
}

.computed_writer_of <- function(structure) {
  entry <- .computed_structure(structure)
  writer <- .computed_writers[paste0(entry$form, "/", entry$axis %||% "")]
  if (is.na(writer)) .abort("This version of cellucid does not write the structure '", structure, "' (", entry$form, " on ", entry$axis %||% "nothing", "); update the package.")
  unname(writer)
}

# A computed element as an AnnData names it: obsm['X_umap'], mod['rna'].var['highly_variable'].
.computed_element_words <- function(slot, key, modality = NULL) {
  if (is.null(modality)) paste0(slot, "['", key, "']") else paste0("mod['", modality, "'].", slot, "['", key, "']")
}
.computed_taken_note <- function(words) {
  paste0("The object already has ", words, " that Cellucid did not write; it is never replaced.")
}
.computed_folded_note <- function(held, words) {
  paste0("The object has ", held, ", which differs only in letter case from ", words, "; it is never replaced.")
}
.computed_with_note <- function(words) paste0("Written with ", words, ", which is not applied.")
.computed_owned_note <- function(words) {
  paste0("An earlier apply wrote ", words, " from another computation; overwrite replaces it.")
}
.computed_no_place_note <- function(slot, kind, structure = NULL) {
  what <- switch(slot, obsm = "embedding", obsp = "neighbor graph", varm = if (identical(structure, "varm.loadings")) "loadings" else "genes", "genes")
  paste0("A ", kind, " holds no ", what, ": apply the session to a Seurat object or a SingleCellExperiment to write ",
         if (identical(what, "loadings")) "them" else "it", ".")
}
.computed_no_modality_note <- function(words, modality) {
  paste0(words, " is an element of the modality '", modality, "', which this object does not have; ",
         "apply the session to the MuData (or the object) it was made on.")
}
.computed_no_raw_note <- function(words) {
  paste0(words, " is on the genes of the raw matrix, which an R object does not have; apply the session to the AnnData it was made on.")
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

# An entry of the record as the model checks it (its keys, and each
# follower's categories, a JSON list).
.computed_record_json <- function(entry) {
  if (!is.list(entry)) return(entry)
  if (!is.null(entry[["keys"]])) entry[["keys"]] <- as.list(entry[["keys"]])
  if (is.list(entry[["follows"]])) {
    entry[["follows"]] <- lapply(entry[["follows"]], function(follower) {
      if (is.list(follower) && !is.null(follower[["categories"]])) follower[["categories"]] <- as.list(follower[["categories"]])
      follower
    })
  }
  entry
}

# --- Where an element goes -------------------------------------------------------------

# The name a reduction (Seurat) or reducedDim (SingleCellExperiment) of obsm
# `key` is written under: scater's for the keys a SingleCellExperiment names
# its own way (.reduced_dim_names(), the table R/dataset-from.R reads them
# back by), else the key without the X_ the viewer reads it with.
.computed_reduction_name <- function(key, kind) {
  if (identical(kind, "sce")) {
    scater <- .reduced_dim_names()
    if (key %in% names(scater)) return(scater[[key]])
  }
  sub("^X_", "", key)
}

# The modalities of an object, by name, and its default one (what an element
# of no modality is of): a Seurat object's assays (the active one), a
# SummarizedExperiment's main experiment (its mainExpName, else "main") and a
# SingleCellExperiment's altExps; a data frame has none.
.computed_modalities <- function(data) {
  switch(.object_kind(data),
    seurat = list(names = names(methods::slot(data, "assays")), default = as.character(methods::slot(data, "active.assay"))),
    se = {
      sce <- methods::is(data, "SingleCellExperiment")
      main <- if (sce) tryCatch(SingleCellExperiment::mainExpName(data), error = function(error) NULL)
      if (is.null(main) || is.na(main) || !nzchar(main)) main <- "main"
      list(names = c(main, if (sce) SingleCellExperiment::altExpNames(data)), default = main)
    },
    list(names = character(), default = NULL)
  )
}

# The feature metadata of a modality's genes, as the part of the object that
# holds it: "seurat" (the assay of that name: meta.features, an Assay5's
# meta.data), "main" (rowData of the experiment) or "altexp" (rowData of
# altExp(x, name)); `rows` its genes (the feature names), `columns` its own
# columns. NULL when the object has no such feature frame.
.object_feature_frame <- function(data, name) {
  kind <- .object_kind(data)
  if (identical(kind, "seurat")) {
    if (!name %in% names(methods::slot(data, "assays"))) return(NULL)
    assay <- data[[name]]
    return(list(where = "seurat", name = name, rows = rownames(assay), columns = names(assay[[]])))
  }
  if (!identical(kind, "se")) return(NULL)
  modalities <- .computed_modalities(data)
  if (!name %in% modalities$names) return(NULL)
  alt <- !identical(name, modalities$default)
  experiment <- if (alt) SingleCellExperiment::altExp(data, name) else data
  list(where = if (alt) "altexp" else "main", name = name, rows = rownames(experiment),
       columns = names(SummarizedExperiment::rowData(experiment)))
}

# The keys the object keeps where an AnnData keeps uns.
.object_uns_keys <- function(data) {
  switch(.object_kind(data),
    seurat = names(methods::slot(data, "misc")),
    se = names(S4Vectors::metadata(data)),
    data.frame = setdiff(names(attributes(data)), c("names", "row.names", "class"))
  )
}

# The reductions (Seurat) or reducedDims an object holds, by name.
.object_reduction_names <- function(data) {
  switch(.object_kind(data),
    seurat = names(methods::slot(data, "reductions")),
    se = if (methods::is(data, "SingleCellExperiment")) SingleCellExperiment::reducedDimNames(data) else character(),
    character()
  )
}

# Where `element` goes in `data`: list(at, name, names, words, ...), `at`
# the kind of place ("obs" a cell column, "feature" a gene column, "reduction",
# "loadings" and "decomposition" of a reduction `reduction`, "graph",
# "record"), `name` the element's name there, `names` the names already
# there (what the element is held under, folded), `words` the AnnData words
# of a name there; or list(reason) when the object has no place for it.
# `latent`: the place of the element of its result it is written with.
.computed_place <- function(data, element, latent = NULL) {
  kind <- .object_kind(data)
  slot <- element$slot
  key <- element$key
  modality <- element$modality
  words <- .computed_element_words(slot, key, modality)
  kind_words <- switch(kind, data.frame = "data frame", se = if (methods::is(data, "SingleCellExperiment")) "SingleCellExperiment" else "SummarizedExperiment", "Seurat object")
  modalities <- .computed_modalities(data)
  if (slot %in% c("raw.var", "raw.varm")) return(list(reason = .computed_no_raw_note(words)))
  if (!is.null(modality) && !modality %in% modalities$names) {
    return(list(reason = .computed_no_modality_note(words, modality)))
  }
  # A modality's reduction or record other than the default modality's is named after it.
  suffixed <- function(name) if (is.null(modality) || identical(modality, modalities$default)) name else paste0(name, "_", modality)
  holds_reductions <- identical(kind, "seurat") || methods::is(data, "SingleCellExperiment")
  switch(slot,
    obs = {
      name <- if (is.null(modality)) key else paste0(key, "_", modality)
      list(at = "obs", name = name, names = .object_column_names(data), words = function(held) paste0("obs['", held, "']"))
    },
    var = {
      frame <- .object_feature_frame(data, modality %||% modalities$default %||% "")
      if (is.null(frame)) return(list(reason = .computed_no_place_note(slot, kind_words)))
      list(at = "feature", name = key, names = frame$columns, frame = frame,
           words = function(held) .computed_element_words("var", held, modality))
    },
    obsm = {
      if (!holds_reductions) return(list(reason = .computed_no_place_note(slot, kind_words)))
      reductions <- if (identical(kind, "seurat")) "seurat" else "sce"
      name <- suffixed(.computed_reduction_name(key, reductions))
      # The key the viewer reads a reduction under (R/dataset-from.R) is the element's too, for the default modality.
      read_as <- if (is.null(modality) || identical(modality, modalities$default)) key
      names <- .object_reduction_names(data)
      recorded <- .recorded_reduction_keys(data, reductions)
      list(at = "reduction", name = name, names = names, read_as = read_as, read_keys = .reduction_obsm_keys(names, reductions, recorded),
           assay = modality %||% modalities$default,
           words = function(held) paste0("obsm['", .reduction_obsm_keys(held, reductions, recorded), "']"))
    },
    varm = {
      frame <- .object_feature_frame(data, modality %||% modalities$default %||% "")
      if (identical(.computed_structure(element$structure)$form, "frame")) {
        # A table by gene: a matrix column of rowData, or (Seurat's feature metadata holds no matrix) misc.
        if (is.null(frame)) return(list(reason = .computed_no_place_note(slot, kind_words, element$structure)))
        if (identical(kind, "seurat")) {
          return(list(at = "record", name = suffixed(key), names = .object_uns_keys(data), frame = frame,
                      words = function(held) paste0("uns['", held, "']")))
        }
        return(list(at = "feature", name = key, names = frame$columns, frame = frame,
                    words = function(held) .computed_element_words("varm", held, modality)))
      }
      if (!holds_reductions) return(list(reason = .computed_no_place_note(slot, kind_words, element$structure)))
      if (is.null(latent) || !is.null(latent$reason) || is.null(frame)) return(list(reason = .computed_no_place_note(slot, kind_words, element$structure)))
      list(at = "loadings", name = latent$name, frame = frame, words = function(held) words)
    },
    obsp = {
      if (!holds_reductions) return(list(reason = .computed_no_place_note(slot, kind_words)))
      names <- if (identical(kind, "seurat")) names(methods::slot(data, "graphs")) else SingleCellExperiment::colPairNames(data)
      list(at = "graph", name = key, names = names, words = function(held) paste0("obsp['", held, "']"))
    },
    uns = {
      if (identical(kind, "data.frame") && !is.null(modality)) return(list(reason = .computed_no_modality_note(words, modality)))
      place <- list(at = "record", name = suffixed(key), names = .object_uns_keys(data), words = function(held) paste0("uns['", held, "']"))
      # An element the record names (no structure: .computed_follow) is a record.
      joined <- if (!is.null(element$structure)) .computed_structure(element$structure)$with
      if (identical(joined, "obsm.latent") && !is.null(latent) && is.null(latent$reason)) {
        place$at <- "decomposition"
        place$reduction <- latent$name
      }
      place
    },
    list(reason = paste0(words, " is in a slot this version of cellucid does not write."))
  )
}

# What the object holds where `place` is: list(name, exact) -- the name it is
# held under, and whether that is the element's own spelling -- or NULL.
.computed_held <- function(data, place) {
  if (identical(place$at, "loadings")) {
    return(if (.object_has_loadings(data, place$name)) list(name = place$name, exact = TRUE))
  }
  names <- place$names
  if (place$name %in% names) return(list(name = place$name, exact = TRUE))
  if (identical(place$at, "reduction") && !is.null(place$read_as)) {
    # A reduction the viewer reads as the key itself (umap for X_umap) is the element's, as the one it is written under is.
    read <- names[place$read_keys == place$read_as]
    if (length(read) > 0L) return(list(name = read[[1L]], exact = TRUE))
    folded <- names[tolower(names) == tolower(place$name) | tolower(place$read_keys) == tolower(place$read_as)]
  } else {
    folded <- names[tolower(names) == tolower(place$name)]
  }
  if (length(folded) > 0L) list(name = folded[[1L]], exact = FALSE)
}

# Whether the reduction `name` has loadings.
.object_has_loadings <- function(data, name) {
  if (!name %in% .object_reduction_names(data)) return(FALSE)
  if (identical(.object_kind(data), "seurat")) {
    return(nrow(methods::slot(methods::slot(data, "reductions")[[name]], "feature.loadings")) > 0L)
  }
  !is.null(attr(.reduced_dim_matrix(SingleCellExperiment::reducedDim(data, name)), "rotation", exact = TRUE))
}

# --- The values -----------------------------------------------------------------------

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

# The typed arrays R holds as integers (R/session-file.R .decode_typed_values);
# a Uint32Array and the floats are doubles.
.computed_integer_types <- c("Int8Array", "Uint8Array", "Uint8ClampedArray", "Int16Array", "Uint16Array", "Int32Array")

# A column over `n` rows (the object's cells, `cells` the scope's; or a
# modality's genes, `cells` NULL), by its kind: a factor (NA where a row has
# no category), numbers (integers for an integer array, else doubles; NA
# outside the scope, a stored NaN stays NaN), booleans (logical, NA
# outside), and a nullable column's masked rows NA (its mask: 1 where a row
# holds no value).
.computed_column <- function(element, cells, n, what) {
  literals <- element$literals
  parts <- element$parts
  values <- switch(literals$kind,
    categorical = {
      codes <- as.vector(parts$codes)
      ifelse(codes < 0, NA_integer_, as.integer(codes) + 1L)
    },
    numbers = if (attr(parts$values, "cellucid_array", exact = TRUE) %in% .computed_integer_types) as.integer(parts$values) else as.double(parts$values),
    booleans = as.vector(parts$values) != 0,
    `nullable-integer` = ,
    `nullable-boolean` = {
      mask <- as.vector(parts$mask)
      if (length(mask) != length(parts$values)) .abort("This session's ", what, " has a mask as long as its values.")
      out <- if (identical(literals$kind, "nullable-boolean")) as.vector(parts$values) != 0 else as.integer(parts$values)
      out[mask != 0] <- NA
      out
    },
    .abort("This version of cellucid does not write a ", literals$kind, " column (", what, "); update the package.")
  )
  rows <- .computed_scope_rows(cells, n, length(values), what)
  placed <- if (is.null(rows)) values else {
    out <- rep(values[0L][NA_integer_], n)
    out[rows] <- values
    out
  }
  if (!identical(literals$kind, "categorical")) return(placed)
  categories <- as.character(unlist(literals$categories))
  factor(categories[placed], levels = categories, ordered = isTRUE(literals$ordered))
}

# A dense array of rows over `n` rows (cells, NaN at a cell outside the
# scope; or genes, `cells` NULL).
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

# A data frame of numbers as a matrix over `n` rows whose columns are named
# as the frame's (cells, NaN outside the scope; or genes, `cells` NULL).
.computed_frame <- function(element, cells, n, what) {
  literals <- element$literals
  shape <- as.integer(unlist(literals$shape))
  columns <- as.character(unlist(literals$columns))
  .computed_frame_columns(columns, shape[[2L]], what)
  values <- .computed_rows(element, cells, n, what)
  colnames(values) <- columns
  values
}

# A frame's column names, checked as a frame's columns are where they are
# kept: one each, each a name a store can hold, none the index's, none twice
# in another letter case. A session file made elsewhere is refused here, as
# its defect: nothing is renamed.
.computed_frame_columns <- function(columns, width, what) {
  if (length(columns) != width) .abort("This session's ", what, " names ", length(columns), " of its ", width, " ", .plural(width, "column"), ".")
  label <- paste0("This session's ", what, ": a column")
  for (column in columns) .validate_element_key(column, label)
  if ("_index" %in% columns) .abort(label, " is named '_index', the name of its index.")
  .require_distinct_element_keys(columns, paste0("This session's ", what, ": a column"))
  invisible(columns)
}

# A cell (its original position) as its row among the object's `n` cells,
# from 0, as scanpy's iroot is.
.computed_cell <- function(element, n, what) {
  position <- element$literals$cell
  if (!is.numeric(position) || length(position) != 1L || is.na(position) || position < 0 || position != round(position)) {
    .abort("This session's ", what, " names no cell.")
  }
  if (position >= n) .abort("This session's ", what, " names a cell the object does not have.")
  as.integer(position)
}

# Cells (their original positions) as the object's names of them.
.computed_cells <- function(element, names, what) {
  positions <- as.double(as.vector(element$parts$values))
  outside <- sum(positions >= length(names))
  if (outside > 0L) .abort("This session's ", what, " names ", outside, " ", .plural(outside, "cell"), " the object does not have.")
  as.character(names[positions + 1])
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
# dgRMatrix (csr) or a dgCMatrix (csc). R holds no scalar apart from a
# vector of one, so an array of one value keeps its dim (array(x, 1)): a
# reader tells it from a scalar, as reticulate and the web app's reader of
# an R object (transcode/r-uns.js) do.
.computed_record <- function(value, parts) {
  if (!is.list(value)) return(value)
  if (.is_json_string(value[["$part"]])) {
    shape <- as.integer(unlist(value$shape))
    values <- as.vector(parts[[value[["$part"]]]])
    if (length(shape) == 2L) return(matrix(values, nrow = shape[[1L]], ncol = shape[[2L]], byrow = TRUE))
    return(if (identical(shape, 1L)) array(values, dim = 1L) else values)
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
                                x = as.double(as.vector(parts[[paste0(prefix, "data")]])), dims = shape,
                                repr = if (by_row) "R" else "C"))
  }
  lapply(value, .computed_record, parts = parts)
}

# The value an element is written as at `place`: a cell column, a gene
# column (named by the frame's genes), an embedding, a table of the cells
# (its columns named) or of the genes (named by gene), loadings (the rows of
# the genes the method used, named), a graph, a record, a cell's row, cells'
# names. `object_cells`: the object's cell names.
.computed_value <- function(element, values, cells, place, object_cells, what) {
  n <- length(object_cells)
  switch(.computed_writer_of(element$structure),
    column = if (identical(place$at, "feature")) {
      .computed_column(values, NULL, length(place$frame$rows), what)
    } else {
      .computed_column(values, cells, n, what)
    },
    frame = if (identical(.computed_structure(element$structure)$axis, "genes")) {
      table <- .computed_frame(values, NULL, length(place$frame$rows), what)
      rownames(table) <- place$frame$rows
      table
    } else {
      .computed_frame(values, cells, n, what)
    },
    cell = .computed_cell(values, n, what),
    cells = .computed_cells(values, object_cells, what),
    rows = if (identical(place$at, "loadings")) {
      loadings <- .computed_rows(values, NULL, length(place$frame$rows), what)
      rownames(loadings) <- place$frame$rows
      loadings[rowSums(loadings != 0) > 0L, , drop = FALSE]
    } else {
      .computed_rows(values, cells, n, what)
    },
    graph = .computed_graph(values, cells, n, what),
    record = .computed_record(values$literals$value, values$parts)
  )
}

# --- The plan -------------------------------------------------------------------------

# Each element of every computed result a step mounts, in the value's order,
# with its status and note decided on its own, then by the `with` rule over
# its result's, and the value it is written as when it is written: a list,
# one list(result, entries) a result, each entry list(element, words, name,
# place, status, note, value). The `follows` rule needs the labels plan, and
# is decided after it (.computed_follow), and the rows last (.computed_plan_rows).
# `renamed`: the obs columns the step renames, each old name naming its new
# one. A column of the result the step renames, which the object holds under
# its new name from that result already (an earlier apply renamed it, and its
# record with it), is there already.
.computed_decide <- function(value, data, carried, overwrite, renamed = character()) {
  earlier <- cellucid_computed_applied(data)
  owner <- list()
  for (entry in earlier) for (name in unlist(entry$keys)) owner[[name]] <- entry$id
  object_cells <- .object_cells(data)
  held_renamed <- function(element, place, id) {
    if (!identical(element$slot, "obs") || !is.null(element$modality) || !element$key %in% names(renamed)) return(FALSE)
    now <- renamed[[element$key]]
    identical(owner[[.computed_element_name("obs", now)]], id) && now %in% place$names
  }
  lapply(value$results, function(result) {
    held_result <- carried[[result$id]]
    has_values <- !is.null(held_result) && !is.null(held_result$elements)
    structures <- vapply(result$elements, function(element) element$structure, "")
    latent_at <- match("obsm.latent", structures)
    latent_place <- if (!is.na(latent_at)) .computed_place(data, result$elements[[latent_at]])
    # Each element's status on its own, then the `with` rule over the result's.
    decided <- lapply(result$elements, function(element) {
      words <- .computed_element_words(element$slot, element$key, element$modality)
      name <- .computed_element_name(element$slot, element$key, element$modality)
      place <- .computed_place(data, element, latent_place)
      held <- if (is.null(place$reason)) .computed_held(data, place)
      by <- owner[[name]]
      status <- "write"
      note <- NA_character_
      if (is.null(held) && is.null(place$reason) && held_renamed(element, place, result$id)) {
        status <- "unchanged"
      } else if (!is.null(held) && !held$exact) {
        status <- "not-applied"
        note <- .computed_folded_note(place$words(held$name), words)
      } else if (!is.null(held) && identical(by, result$id)) {
        status <- "unchanged"
      } else if (!is.null(held) && is.null(by)) {
        status <- "not-applied"
        note <- .computed_taken_note(words)
      } else if (!has_values) {
        status <- "not-applied"
        note <- .computed_recipe_only_notes[[
          if (identical(result$method, .computed_pushed_method)) "pushed" else if (identical(element$role, "intermediate")) "intermediate" else "final"
        ]]
      } else if (!is.null(place$reason)) {
        status <- "not-applied"
        note <- place$reason
      } else if (!is.null(held) && overwrite) {
        status <- "replace"
        note <- .computed_replaced_note
      } else if (!is.null(held)) {
        status <- "not-applied"
        note <- .computed_owned_note(words)
      }
      list(element = element, words = words, name = name, place = place, status = status, note = note)
    })
    for (at in seq_along(decided)) {
      joined <- .computed_structure(decided[[at]]$element$structure)$with
      if (is.null(joined) || identical(decided[[at]]$status, "not-applied")) next
      latent <- Filter(function(other) identical(other$element$structure, joined), decided)
      if (length(latent) > 0L && identical(latent[[1L]]$status, "not-applied")) {
        decided[[at]]$status <- "not-applied"
        decided[[at]]$note <- .computed_with_note(latent[[1L]]$words)
      }
    }
    # The value of each element written, made once (a frame's columns checked as the session's defect).
    for (at in seq_along(decided)) {
      entry <- decided[[at]]
      if (!entry$status %in% c("write", "replace")) next
      values <- held_result$elements[[entry$name]]
      if (is.null(values)) .abort("This session carries the computed result ", substr(result$id, 1L, 12L), "... without its ", entry$words, ".")
      decided[[at]]$value <- .computed_value(entry$element, values, held_result$cells, entry$place, object_cells, entry$words)
    }
    list(result = result, entries = decided)
  })
}

# The written elements of a decided plan that are cell columns: what the
# rest of the step (its labels) is planned against.
.computed_obs_writes <- function(decided) {
  writes <- list()
  for (each in decided) for (entry in each$entries) {
    if (entry$status %in% c("write", "replace") && identical(entry$place$at, "obs")) {
      writes[[length(writes) + 1L]] <- list(element = entry$element, place = entry$place, value = entry$value, status = entry$status)
    }
  }
  writes
}

# By the obs column the object holds now, each label an earlier apply gave a
# category, naming the category it was before any apply renamed it: the
# renames earlier applies recorded (history_applied's renamed, oldest first),
# each column followed through the applies that renamed it. A category
# renamed counts as itself (.computed_follow), whatever step renamed it.
.computed_earlier_labels <- function(earlier) {
  by_column <- list()
  for (entry in earlier) {
    if (identical(entry$kind, "column")) {
      moved <- by_column[[entry$from]]
      by_column[[entry$from]] <- NULL
      if (!is.null(moved)) by_column[[entry$to]] <- moved
    } else if (identical(entry$kind, "category")) {
      labels <- by_column[[entry$column]] %||% character()
      labels[[entry$to]] <- if (entry$from %in% names(labels)) labels[[entry$from]] else entry$from
      by_column[[entry$column]] <- labels
    }
  }
  by_column
}

# The element a name stands for (.computed_element_name's slot/key, a
# modality's <modality>:slot/key) as list(slot, key, modality): a ":" after
# the first "/" is the key's own. NULL for a name that is no element.
.computed_element_of_name <- function(name) {
  slash <- regexpr("/", name, fixed = TRUE)[[1L]]
  colon <- regexpr(":", name, fixed = TRUE)[[1L]]
  if (slash < 0L) return(NULL)
  modality <- if (colon > 0L && colon < slash) substr(name, 1L, colon - 1L)
  rest <- if (is.null(modality)) name else substr(name, colon + 1L, nchar(name))
  at <- regexpr("/", rest, fixed = TRUE)[[1L]]
  slot <- substr(rest, 1L, at - 1L)
  key <- substr(rest, at + 1L, nchar(rest))
  if (!nzchar(slot) || !nzchar(key)) return(NULL)
  list(slot = slot, key = key, modality = modality)
}

# The `follows` rule: an element by the categories of the labeling its
# result read (a structure whose follows is "labeling": a graph of groups,
# each group's size) is written only where that column, as this apply leaves
# the object, holds exactly the categories the element records (about's
# groups and categories), in order, a category the session renames counting as
# itself: in this apply, or in an earlier one, whose label the column holds
# now (.computed_earlier_labels). Otherwise it is not applied, with why: the
# grouping is a computed column this apply does not write, the object has no
# such column, or its categories are others (merged, added, dropped,
# reordered, another column under the key). One the object holds already is
# held to the same rule against the column as the apply leaves it (the
# object's own, where the grouping is not applied), whether or not the step
# mounts its result: one of a result the step mounts (unchanged) by the
# labeling the result records, and every other the object's record lists
# (cellucid$computed, each entry's follows: a result the step no longer
# mounts, or one held under a key another result of the step is not applied
# to) by the labeling the record keeps. The apply that replaces or relabels
# that column takes it off the object ("remove"), with the same why.
# A modality's element is by its modality's column (<key>_<modality>
# in the object's one cell frame), which an apply never relabels: held to its
# categories as computed or stored.
# `planned`: the object with the computed cell columns written; `labels`:
# the labels plan over it (.apply_plan_labels); `earlier`: the renames earlier
# applies recorded, oldest first. Returns `decided` with, when the record
# lists elements no result of the step decides that no longer follow their
# grouping, one more list(result = NULL, entries) of them, each to "remove".
.computed_follow <- function(decided, planned, labels, earlier) {
  entries <- unlist(lapply(decided, function(each) each$entries), recursive = FALSE)
  present <- .object_column_names(planned)
  table <- .object_cell_table(planned)
  renamed_to <- stats::setNames(names(labels$rename), unname(labels$rename))
  # A name an earlier apply renamed, to the column the object holds by it now.
  held_as <- .column_names_after(present, character(), earlier)
  restored <- .computed_earlier_labels(earlier)
  # Why an element by `groups`' `categories` does not follow the column as this apply leaves it, or NULL when it does.
  # `held_already`: the object holds it (its grouping, where not applied, is the object's own column).
  unfollowed_note <- function(key, groups, categories, modality, held_already, words) {
    if (!.is_json_string(groups) || !is.list(categories) && !is.character(categories)) {
      .abort("This session's ", words, " is by the categories of a labeling, and does not say which (its about's groups and categories).")
    }
    recorded <- vapply(categories, .category_label, "", USE.NAMES = FALSE)
    column_words <- .computed_element_words("obs", groups, modality)
    grouping <- Filter(function(entry) {
      identical(entry$element$slot, "obs") && identical(entry$element$key, groups) && identical(entry$element$modality, modality)
    }, entries)
    if (!held_already && length(grouping) > 0L && identical(grouping[[1L]]$status, "not-applied")) {
      return(.computed_grouping_not_applied_note(column_words))
    }
    if (!is.null(modality)) {
      # The modality's column, as this apply writes it or as stored, holds the categories recorded, in order.
      column <- paste0(groups, "_", modality)
      if (!column %in% present) return(.computed_grouping_absent_note(column_words))
      return(.computed_unaligned_note(key, groups, length(recorded), recorded, .computed_category_labels(table[[column]])))
    }
    # The column the key names in the object before the apply: held under it, renamed to it by this apply, or
    # renamed from it by an earlier one. A rename takes the element along with it.
    source <- if (groups %in% present) {
      groups
    } else if (groups %in% names(renamed_to)) {
      renamed_to[[groups]]
    } else if (groups %in% names(held_as)) {
      held_as[[groups]]
    }
    if (is.null(source)) return(.computed_grouping_absent_note(column_words))
    held <- .computed_category_labels(table[[source]])
    if (is.null(held)) return(.computed_unaligned_note(key, groups, length(recorded), NULL, NULL))
    # A category an earlier apply renamed is the one it was renamed from.
    before <- restored[[source]]
    if (!is.null(before)) held <- ifelse(held %in% names(before), unname(before[held]), held)
    # A category renamed counts as itself; categories merged by the apply are fewer, and say so.
    relabeled <- .computed_category_labels(labels$replaced[[source]])
    if (!is.null(relabeled) && length(relabeled) != length(held)) held <- relabeled
    .computed_unaligned_note(key, groups, length(recorded), recorded, held)
  }
  # The elements a result of the step holds to its labeling here: the record's labeling of them is not asked.
  examined <- character()
  for (r in seq_along(decided)) for (at in seq_along(decided[[r]]$entries)) {
    entry <- decided[[r]]$entries[[at]]
    element <- entry$element
    if (!identical(.computed_structure(element$structure)$follows, "labeling") || !entry$status %in% .computed_followed_statuses) next
    examined <- c(examined, entry$name)
    held_already <- identical(entry$status, "unchanged")
    note <- unfollowed_note(element$key, element$about$groups, element$about$categories, element$modality, held_already, entry$words)
    if (!is.null(note)) {
      decided[[r]]$entries[[at]]$status <- if (held_already) "remove" else "not-applied"
      decided[[r]]$entries[[at]]$note <- note
    }
  }
  # Every other element the object's record lists by a labeling, by the labeling the record keeps with it.
  by_name <- list()
  for (each in decided) for (entry in each$entries) by_name[[entry$name]] <- entry
  followers <- list()
  for (applied in cellucid_computed_applied(planned)) for (follower in applied$follows) {
    name <- follower$key
    other <- by_name[[name]]
    if (name %in% examined || !is.null(other) && !identical(other$status, "not-applied")) next
    ref <- .computed_element_of_name(name)
    if (is.null(ref)) next
    element <- list(slot = ref$slot, key = ref$key, modality = ref$modality)
    place <- .computed_place(planned, element)
    held <- if (is.null(place$reason)) .computed_held(planned, place)
    if (is.null(held) || !held$exact) next
    words <- .computed_element_words(ref$slot, ref$key, ref$modality)
    note <- unfollowed_note(ref$key, follower$groups, follower$categories, ref$modality, TRUE, words)
    if (!is.null(note)) {
      followers[[length(followers) + 1L]] <- list(element = element, words = words, name = name, place = place, status = "remove", note = note)
    }
  }
  if (length(followers) > 0L) decided[[length(decided) + 1L]] <- list(result = NULL, entries = followers)
  decided
}

# The statuses of an element the `follows` rule holds to its grouping: one the
# apply writes, and one the object holds.
.computed_followed_statuses <- c("write", "replace", "unchanged")

# A column's categories as text, in order, as the viewer shows them; NULL
# for a column of numbers.
.computed_category_labels <- function(values) {
  if (is.null(values)) return(NULL)
  labels <- .apply_labels_of(values)
  if (is.null(labels)) return(NULL)
  vapply(as.list(labels), .category_label, "", USE.NAMES = FALSE)
}

.computed_grouping_not_applied_note <- function(words) paste0("Computed by the groups of ", words, ", which is not applied.")
.computed_grouping_absent_note <- function(words) paste0("Computed by the groups of ", words, ", which this object does not have.")

# Why an element by a labeling's groups is not by the categories a column
# holds now (the web app's pagaAligned, data/anndata/paga-record.js), or NULL
# when it is: every structure that follows its labeling is held to it (a
# dendrogram as a graph of groups), so its words name no method (the web
# app's COMPUTE_AGAIN). `categories`: the column's, NULL when it holds no
# categories.
.computed_unaligned_note <- function(key, groups, n, recorded, categories) {
  column <- paste0("obs['", groups, "']")
  if (is.null(categories)) return(paste0("uns['", key, "'] is by the groups of ", column, ", which this dataset does not hold as categories."))
  again <- "Compute it again on the column as it is now."
  if (length(recorded) != length(categories)) {
    return(paste0("Computed by the ", .format_count(length(recorded)), " ", .plural(length(recorded), "group"), " ", column,
                  " had; it now has ", length(categories), ". ", again))
  }
  if (identical(recorded, categories)) return(NULL)
  paste0("Computed by the groups ", column, " had; its categories changed since. ", again)
}

# The rows of a decided plan, the elements it writes and takes off the object,
# and what the object's record of computed results becomes: list(rows,
# writes, removes, record). `writes`: each list(element, place, value, status)
# on the object's rows; `removes`: each list(element, name, place) the `follows`
# rule takes off it; `record`: what the object's cellucid$computed becomes
# (each earlier entry with the keys it still holds, then what this apply
# wrote), or NULL when it stays as it is. Each entry's follows keeps the
# labeling of every element of it the object holds by one (a structure whose
# follows is "labeling"), as the element's result records it: what a later
# apply holds the element to, whether or not its step mounts the result
# (.computed_follow). A column renamed is named by its name in the object
# once the apply is made (`names_after`, each old name naming its new one:
# .column_names_after), as the object holds it: an obs column's key, the
# labeling an element follows (groups), and the key scanpy names a record by
# its column (dendrogram_<column>, <column>_sizes), which the apply moves
# (one moved onto a key another entry lists takes that key off it).
.computed_plan_rows <- function(decided, data, names_after = character()) {
  earlier <- cellucid_computed_applied(data)
  rows <- list()
  writes <- list()
  removes <- list()
  wrote <- list()
  for (each in decided) {
    result <- each$result
    per_row <- result$recipe$scope$n
    for (entry in each$entries) {
      element <- entry$element
      on_axis <- !is.null(element$structure) && !is.null(.computed_structure(element$structure)$axis)
      rows[[length(rows) + 1L]] <- .apply_row("computed", "computed", entry$name, entry$status,
                                              cells = if (on_axis && is.numeric(per_row)) as.integer(per_row) else NA_integer_,
                                              note = entry$note)
      if (identical(entry$status, "remove")) removes[[length(removes) + 1L]] <- list(element = element, name = entry$name, place = entry$place)
      if (!entry$status %in% c("write", "replace")) next
      writes[[length(writes) + 1L]] <- list(element = element, place = entry$place, value = entry$value, status = entry$status)
      record <- wrote[[result$id]] %||% list(method = result$method, recipe = result$recipe, keys = character(), follows = list())
      record$keys <- c(record$keys, entry$name)
      if (identical(.computed_structure(element$structure)$follows, "labeling")) {
        record$follows[[length(record$follows) + 1L]] <- list(
          key = entry$name, groups = element$about$groups,
          categories = vapply(element$about$categories, .category_label, "", USE.NAMES = FALSE)
        )
      }
      wrote[[result$id]] <- record
    }
  }
  # A key as the object holds it once the apply's renames are made.
  renamed_key <- function(name) {
    ref <- .computed_element_of_name(name)
    if (is.null(ref) || !is.null(ref$modality)) return(name)
    to <- if (identical(ref$slot, "obs") && ref$key %in% names(names_after)) {
      names_after[[ref$key]]
    } else if (identical(ref$slot, "uns")) {
      .moved_grouping_key(ref$key, names_after)
    }
    if (is.null(to)) name else .computed_element_name(ref$slot, to)
  }
  # A labeling an element follows, as the object names it once the apply is made (a modality's never).
  renamed_follower <- function(follower) {
    ref <- .computed_element_of_name(follower$key)
    if (!is.null(ref) && is.null(ref$modality) && follower$groups %in% names(names_after)) follower$groups <- names_after[[follower$groups]]
    follower
  }
  renames <- any(vapply(earlier, function(entry) {
    any(vapply(unlist(entry$keys), function(name) !identical(renamed_key(name), name), TRUE)) ||
      any(vapply(entry$follows, function(follower) !identical(renamed_follower(follower), follower), TRUE))
  }, TRUE))
  if (length(wrote) == 0L && length(removes) == 0L && !renames) return(list(rows = rows, writes = writes, removes = removes, record = NULL))
  # The record: each earlier result with the keys it still holds, then what this apply wrote.
  taken <- c(unlist(lapply(wrote, function(entry) entry$keys), use.names = FALSE), vapply(removes, function(remove) remove$name, ""))
  entries <- list()
  for (entry in earlier) {
    kept <- setdiff(unlist(entry$keys), taken)
    follows <- Filter(function(follower) !follower$key %in% taken, entry$follows)
    again <- wrote[[entry$id]]
    if (!is.null(again)) {
      entries[[length(entries) + 1L]] <- list(id = entry$id, method = again$method, recipe = again$recipe, keys = c(kept, again$keys),
                                              follows = c(follows, again$follows))
      wrote[[entry$id]] <- NULL
    } else if (length(kept) > 0L) {
      entry$keys <- kept
      entry$follows <- follows
      entries[[length(entries) + 1L]] <- entry
    }
  }
  for (id in names(wrote)) entries[[length(entries) + 1L]] <- c(list(id = id), wrote[[id]])
  # A key moved onto another the record lists replaces it there, as the apply writes it.
  all_keys <- unlist(lapply(entries, function(entry) unlist(entry$keys)), use.names = FALSE)
  moved_onto <- unique(vapply(Filter(function(name) !identical(renamed_key(name), name), all_keys), renamed_key, "", USE.NAMES = FALSE))
  entries <- lapply(entries, function(entry) {
    kept <- Filter(function(name) !identical(renamed_key(name), name) || !name %in% moved_onto, unlist(entry$keys))
    entry$follows <- lapply(Filter(function(follower) follower$key %in% kept, entry$follows), function(follower) {
      follower <- renamed_follower(follower)
      follower$key <- renamed_key(follower$key)
      follower
    })
    entry$keys <- vapply(kept, renamed_key, "", USE.NAMES = FALSE)
    entry
  })
  entries <- Filter(function(entry) length(entry$keys) > 0L, entries)
  list(rows = rows, writes = writes, removes = removes, record = entries)
}

# Take the elements a plan removes off the object: each a record where the
# object keeps what an AnnData keeps in uns (the only slot a structure that
# follows its labeling is in).
.object_without_computed <- function(data, removes) {
  for (remove in removes) {
    stopifnot(identical(remove$place$at, "record"))
    data <- .object_with_uns(data, stats::setNames(list(NULL), remove$place$name))
  }
  data
}

# --- Writing ------------------------------------------------------------------------

# The order places are written in: a reduction before its loadings and its
# record's stdev or percentVar.
.computed_write_order <- c("obs", "feature", "reduction", "graph", "record", "loadings", "decomposition")

# Write the computed elements of a plan into the object: a cell column after
# the object's own (a replaced one in its place), a gene column into its
# modality's feature metadata, an embedding as a reduction or a reducedDim
# with its loadings, a graph as a Graph or a colPair, a record where the
# object keeps what an AnnData keeps in uns.
.object_with_computed <- function(data, writes) {
  cells <- .object_cells(data)
  at <- vapply(writes, function(write) write$place$at, "")
  for (write in writes[order(match(at, .computed_write_order))]) {
    place <- write$place
    value <- write$value
    data <- switch(place$at,
      obs = .object_with_columns(data, list(list(name = place$name, values = value, colors = NULL))),
      feature = .object_with_gene_column(data, place, value, identical(write$element$structure, "var.selection")),
      reduction = .object_with_reduction(data, place, value, cells),
      loadings = .object_with_loadings(data, place$name, value),
      graph = .object_with_graph(data, place$name, value, cells),
      record = .object_with_uns(data, stats::setNames(list(value), place$name)),
      decomposition = {
        data <- .object_with_uns(data, stats::setNames(list(value), place$name))
        .object_with_variance(data, place$reduction, value)
      }
    )
  }
  data
}

# A gene column in a modality's feature metadata, by gene. A selection of
# genes (var.selection) is also a Seurat assay's variable features when the
# assay holds none of its own: none, or those this column marked before it
# is replaced.
.object_with_gene_column <- function(data, place, values, selection) {
  frame <- place$frame
  if (identical(frame$where, "seurat")) {
    assay <- data[[frame$name]]
    marked <- if (place$name %in% names(assay[[]])) frame$rows[assay[[]][[place$name]] %in% TRUE]
    own <- SeuratObject::VariableFeatures(assay)
    assay[[place$name]] <- stats::setNames(values, frame$rows)
    if (selection && (length(own) == 0L || setequal(own, marked))) SeuratObject::VariableFeatures(assay) <- frame$rows[values %in% TRUE]
    data[[frame$name]] <- assay
    return(data)
  }
  write <- function(experiment) {
    table <- SummarizedExperiment::rowData(experiment)
    table[[place$name]] <- values
    SummarizedExperiment::rowData(experiment) <- table
    experiment
  }
  if (identical(frame$where, "main")) return(write(data))
  SingleCellExperiment::altExp(data, frame$name) <- write(SingleCellExperiment::altExp(data, frame$name))
  data
}

.object_with_reduction <- function(data, place, value, cells) {
  rownames(value) <- cells
  if (!identical(.object_kind(data), "seurat")) {
    SingleCellExperiment::reducedDim(data, place$name) <- value
    return(data)
  }
  # Seurat names a reduction's columns by its key, letters and digits then
  # "_"; a frame's own column names are kept in the reduction's misc.
  columns <- colnames(value)
  prefix <- paste0(gsub("[^[:alnum:]]", "", place$name), "_")
  colnames(value) <- paste0(prefix, seq_len(ncol(value)))
  reductions <- methods::slot(data, "reductions")
  reductions[[place$name]] <- suppressWarnings(SeuratObject::CreateDimReducObject(
    embeddings = value, key = prefix, assay = place$assay, misc = if (is.null(columns)) list() else list(columns = columns)
  ))
  methods::slot(data, "reductions") <- reductions
  data
}

# Loadings of the reduction `name`: a Seurat reduction's feature.loadings
# (its columns named as its embeddings' are), a reducedDim's "rotation".
.object_with_loadings <- function(data, name, loadings) {
  if (!identical(.object_kind(data), "seurat")) {
    embedding <- SingleCellExperiment::reducedDim(data, name, withDimnames = FALSE)
    attr(embedding, "rotation") <- loadings
    SingleCellExperiment::reducedDim(data, name, withDimnames = FALSE) <- embedding
    return(data)
  }
  reductions <- methods::slot(data, "reductions")
  reduction <- reductions[[name]]
  colnames(loadings) <- colnames(methods::slot(reduction, "cell.embeddings"))
  methods::slot(reduction, "feature.loadings") <- loadings
  reductions[[name]] <- reduction
  methods::slot(data, "reductions") <- reductions
  data
}

# A decomposition's variance on its reduction: a Seurat reduction's stdev
# (the square root of each component's variance), a reducedDim's
# "percentVar" (100 times each one's share of the variance).
.object_with_variance <- function(data, name, record) {
  if (!identical(.object_kind(data), "seurat")) {
    embedding <- SingleCellExperiment::reducedDim(data, name, withDimnames = FALSE)
    attr(embedding, "percentVar") <- 100 * as.double(record$variance_ratio)
    SingleCellExperiment::reducedDim(data, name, withDimnames = FALSE) <- embedding
    return(data)
  }
  reductions <- methods::slot(data, "reductions")
  reduction <- reductions[[name]]
  methods::slot(reduction, "stdev") <- sqrt(as.double(record$variance))
  reductions[[name]] <- reduction
  methods::slot(data, "reductions") <- reductions
  data
}

.object_with_graph <- function(data, name, value, cells) {
  if (!identical(.object_kind(data), "seurat")) {
    SingleCellExperiment::colPair(data, name) <- value
    return(data)
  }
  dimnames(value) <- list(cells, cells)
  graph <- SeuratObject::as.Graph(value)
  methods::slot(graph, "assay.used") <- methods::slot(data, "active.assay")
  graphs <- methods::slot(data, "graphs")
  graphs[[name]] <- graph
  methods::slot(data, "graphs") <- graphs
  data
}

# --- The data mapping ---------------------------------------------------------------

# The name the viewer gives an element (the web app's pageKey): a modality's
# cell column or embedding is the dataset's under <modality>:<key>; any
# other element is itself.
.computed_page_key <- function(element) {
  if (!is.null(element$modality) && element$slot %in% c("obs", "obsm")) paste0(element$modality, ":", element$key) else element$key
}

# A session's data mapping without the keys its own computed results present
# (manifest.computed): an embedding, the neighbor graph, the latent space, a
# vector field and the highly variable genes found there are the session's
# own, written by the apply, and are not asked of the dataset (the web app's
# verifySessionFingerprint). An element is found by the name the viewer
# gives it, and a gene column only on the gene axis and modality of the
# matrix the mapping reads.
.mapping_without_computed <- function(mapping, carried) {
  made <- list(obsm = character(), obsp = character(), genes = character())
  gene_slot <- if (is.null(mapping$expression)) NULL else if (identical(.matrix_ref(mapping$expression)$slot, "raw")) "raw.var" else "var"
  for (result in carried$results) {
    for (element in result$elements) {
      if (element$slot %in% c("obsm", "obsp")) made[[element$slot]] <- c(made[[element$slot]], .computed_page_key(element))
      if (identical(element$slot, gene_slot) && identical(element$modality, mapping$modality)) made$genes <- c(made$genes, element$key)
    }
  }
  if (length(unlist(made)) == 0L) return(mapping)
  own <- function(ref) !is.null(ref) && ref$key %in% made$obsm
  mapping$embeddings$enabled <- Filter(function(ref) !own(ref), mapping$embeddings$enabled)
  for (slot in names(mapping$embeddings$defaults)) {
    if (own(mapping$embeddings$defaults[[slot]])) mapping$embeddings$defaults[slot] <- list(NULL)
  }
  if (!is.null(mapping$knn) && mapping$knn %in% made$obsp) mapping["knn"] <- list(NULL)
  if (!is.null(mapping$latent) && mapping$latent %in% made$obsm) mapping["latent"] <- list(NULL)
  if (!is.null(mapping$highlyVariable) && mapping$highlyVariable %in% made$genes) mapping["highlyVariable"] <- list(NULL)
  mapping$vectorFields <- Filter(function(binding) !binding$key %in% made$obsm && !own(binding$embedding), mapping$vectorFields)
  mapping
}

# The obsm elements the results of a "computed" value present, as entries of
# the obsm column name rule (R/obsm-fields.R), by the name the viewer gives
# them: an array's width and a frame's columns, as each element's about
# says.
.computed_obsm_entries <- function(value) {
  entries <- list()
  for (result in value$results) for (element in result$elements) {
    if (!identical(element$slot, "obsm")) next
    about <- element$about
    key <- .computed_page_key(element)
    entries[[length(entries) + 1L]] <- if (!is.null(about$columns)) {
      list(key = key, kind = "frame", columns = as.character(unlist(about$columns)))
    } else {
      shape <- as.integer(unlist(about$shape))
      list(key = key, kind = "array", width = if (length(shape) >= 2L) shape[[2L]] else if (length(shape) == 1L) 1L else 0L)
    }
  }
  entries
}

# The cell columns the results of a "computed" value present, by the name
# the viewer gives them.
.computed_obs_keys <- function(value) {
  keys <- character()
  for (result in value$results) for (element in result$elements) if (identical(element$slot, "obs")) keys <- c(keys, .computed_page_key(element))
  keys
}
