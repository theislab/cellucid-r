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
# modality's (the active assay, the main experiment) is <name>_<modality>
# (.modality_record_name).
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
# | uns.table                 | misc$<key>, a data.frame                 | metadata(x)$<key>, a data.frame         |
# | layers                    | the assay's layer <key> (an Assay5)      | assay(x, "<key>") (an altExp's)         |
#
# Counts without their ambient RNA (layers.corrected) are no values in a
# session: only which matrix they are made from (AnnData's X, or a layer) and
# the elements of their result that say how: each cell's share, its cluster,
# and the ratio of the ambient profile to the cluster's own at each gene. They
# are made here from the object's own counts when the step is written,
# count / (1 + ratio * share / (1 - share)), rounded to float32 once: the web
# app's arithmetic (numerics/corrected-counts.js) and cellucid-python's. A
# cell with no share or no cluster keeps its counts. X is the object's counts
# (a run reads whole numbers alone, and data or logcounts hold none); an
# object without the matrix, or that holds no counts in it, has no such layer
# written, and its row says why.
#
# Proteins normalized by dsb (layers.normalized) are made the same way, of
# each protein's mean, spread and slope and each cell's noise:
# (log(count + 10) - mean) / sd - slope * noise, rounded to float32 once
# (numerics/dsb-values.js). A count of 0 has a value too, so the layer is a
# dense matrix; a cell with no noise estimated, one outside the result's
# cells and a protein with no background have none (NaN).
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
# it ("remove", with why) by the apply that changes its grouping. A table that
# names the groups in its text (uns.table: the sender and the receiver of an
# interaction) has them as the column does once the apply is made, one the
# object holds already too. One by a field
# of the person's own (its result notes which, `own`: made from highlight
# pages, by merging or duplicating, or pushed from a notebook) is by the
# column this apply writes of that field: written while the field's groups hold
# the cells they held at the run, under the names the field and its categories
# have now, and not applied where the field is not, or a category was merged
# or deleted since. Loadings are the rows of the genes a method used (a gene it did not use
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
# list(id, code, method, recipe, keys, tables, follows), keys the elements held as "slot/key" or
# "<modality>:slot/key" (cellucid_computed_applied() reads it;
# uns['cellucid']['computed'] of an AnnData), tables those of them that are
# tables (a structure encoded as a data frame): an R object holds one of the
# cells or the genes as a matrix, whose colnames "1" and "2" alone could be
# two clusters or two places.

# The method of a result nobody computed: an embedding or a graph a notebook
# pushed (the web app's PUSHED_METHOD).
.computed_pushed_method <- "pushed"

# Why an element is not written when the file holds its recipe only, by its
# role, with how to get its values, and for an array a notebook pushed (the
# web app's and cellucid-python's words).
.computed_recipe_only_notes <- c(
  final = paste0(
    "Only its recipe is here, not its values. Cellucid computes it again when its values are first needed ",
    "(Analysis \u203a Computed \u203a Make); then save the session with its values (Save\u2026 \u203a Results: Include), or save the AnnData again."
  ),
  intermediate = paste0(
    "Only its recipe is here, not its values. Cellucid computes it again when its values are first needed ",
    "(Analysis \u203a Computed \u203a Make); then save the session with its values (Save\u2026 \u203a Intermediates: Include), or save the AnnData again."
  ),
  pushed = "Only its record is here, not its values: a notebook pushed it, and nothing computes it. Push it again, then save the session or the AnnData again."
)
.computed_replaced_note <- "Written by an earlier apply from another computation; replaced."
# Values stored by gene on an object whose genes are others, or in another order, than those they were computed for.
.computed_other_genes_note <- "Computed for other genes than this object has here, or for them in another order. Compute it again on this object."

.computed_state <- new.env(parent = emptyenv())

# The version of inst/computed_structures.json this package reads: each
# structure with its own form (a slot takes several) and follows, and the
# records that name an obs column (groupings, R/groupings.R).
.computed_structures_schema <- 5L

# What each kind of computed element is (inst/computed_structures.json, the
# web app's STRUCTURES): for each structure its slot, the form it takes
# there (a slot takes several: obsm an array or a frame, uns a value, a table,
# a cell or cells) and the axis of that slot, its encoding (anndata's own
# encoding-type), what a cell outside the scope holds, what a gene the
# method did not use holds, the structure it is written with, and what its
# values are by besides its rows (follows: "labeling", the categories of
# the grouping its result read).
.computed_structures <- function() {
  if (is.null(.computed_state$structures)) {
    path <- system.file("computed_structures.json", package = "cellucid", mustWork = TRUE)
    document <- jsonlite::read_json(path, simplifyVector = FALSE)
    if (!identical(document$schema, .computed_structures_schema) || !is.list(document$structures)) {
      .round_trip_refused("apply-package-table",
                          "computed_structures.json is not the structure table this version reads (schema ", .computed_structures_schema, "); update the package.")
    }
    .computed_state$structures <- document
  }
  .computed_state$structures
}

# What writes each form and axis of the structure table ("<form>/<axis>"):
# a column of the cells, a column of the genes, a dense array of rows of the
# cells or of the genes, a graph of the cells, a record, a table of rows of its
# own, a cell, cells. A structure of
# another pair is one this version does not write.
.computed_writers <- c(
  `column/cells` = "column", `column/genes` = "column", `array/cells` = "rows", `array/genes` = "rows",
  `frame/cells` = "frame", `frame/genes` = "frame", `sparse/cells` = "graph", `value/` = "record",
  `table/` = "table",
  `cell/` = "cell", `cells/` = "cells", `matrix/` = "made"
)

.computed_structure <- function(structure) {
  entry <- .computed_structures()$structures[[structure]]
  if (is.null(entry)) {
    .round_trip_refused("apply-structure-unknown",
                        "This session holds a computed element of the structure '", structure, "', which this version of cellucid does not know; update the package.")
  }
  entry
}

.computed_writer_of <- function(structure) {
  entry <- .computed_structure(structure)
  writer <- .computed_writers[paste0(entry$form, "/", entry$axis %||% "")]
  if (is.na(writer)) .round_trip_refused("apply-structure-unwritten",
                                         "This version of cellucid does not write the structure '", structure, "' (", entry$form, " on ", entry$axis %||% "nothing", "); update the package.")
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
  what <- switch(slot, obsm = "embedding", obsp = "neighbor graph", layers = "layer of counts", varm = if (identical(structure, "varm.loadings")) "loadings" else "genes", "genes")
  paste0("A ", kind, " holds no ", what, ": apply the session to a Seurat object or a SingleCellExperiment to write ",
         if (identical(what, "loadings")) "them" else "it", ".")
}
# An Assay is converted to an Assay5, a class only SeuratObject 5 has.
.computed_no_layer_note <- function(assay, class) {
  convert <- paste0("data[[", deparse(assay), "]] <- as(data[[", deparse(assay), "]], \"Assay5\")")
  paste0("The assay ", assay, " is of Seurat's class ", class, ", which holds no layer of another name than its own.",
         if (identical(class, "Assay")) {
           if (utils::packageVersion("SeuratObject") >= "5.0.0") {
             paste0(" Convert it first: ", convert, ".")
           } else {
             paste0(" SeuratObject 5 has a class that does. Install it (install.packages(\"SeuratObject\")), then, in a new session, convert the assay: ", convert, ".")
           }
         })
}
.computed_base_absent_note <- function(words) paste0("It is made from ", words, ", which this object does not have.")
.computed_base_not_counts_note <- function(words) paste0("It is made from the counts in ", words, ", which holds other values in this object.")
.computed_no_modality_note <- function(words, modality) {
  paste0(words, " is an element of the modality '", modality, "', which this object does not have; ",
         "apply the session to the MuData (or the object) it was made on.")
}
.computed_no_raw_note <- function(words) {
  paste0(words, " is on the genes of the raw matrix, which an R object does not have; apply the session to the AnnData it was made on.")
}

cellucid_computed_applied <- function(data) .applied_records(data, "computed", "AppliedComputed", .computed_record_json)

# An entry of the record as the model checks it (its keys, its tables, and
# each follower's categories and columns, a JSON list).
.computed_record_json <- function(entry) {
  if (!is.list(entry)) return(entry)
  for (member in intersect(c("keys", "tables"), names(entry))) entry[[member]] <- as.list(entry[[member]])
  if (is.list(entry[["follows"]])) {
    entry[["follows"]] <- lapply(entry[["follows"]], function(follower) {
      if (is.list(follower)) for (member in intersect(c("categories", "columns"), names(follower))) follower[[member]] <- as.list(follower[[member]])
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
# SingleCellExperiment's altExps; a data frame has none. Each of
# SingleCellExperiment's getters updates and validates the whole object first,
# so a caller that places many elements reads them once and passes them on
# (`modalities` of .computed_place, .object_feature_frame).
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

# The name of a modality's reduction or record in the object: another
# modality's than the default one's is named after it.
.modality_record_name <- function(name, modality, default) {
  if (is.null(modality) || identical(modality, default)) name else paste0(name, "_", modality)
}

# The records of a modality's own that the object keeps where it keeps uns, by
# their names there: the elements its record of computed results lists, and
# those of `writes` (each with its element). Every other record is the
# dataset's.
.modality_records <- function(data, writes = list()) {
  listed <- lapply(unlist(lapply(cellucid_computed_applied(data), function(entry) entry$keys)), .computed_element_of_name)
  elements <- Filter(function(element) identical(element$slot, "uns") && !is.null(element$modality),
                     c(listed, lapply(writes, function(write) write$element)))
  if (length(elements) == 0L) return(list())
  default <- .computed_modalities(data)$default
  stats::setNames(elements, vapply(elements, function(element) .modality_record_name(element$key, element$modality, default), ""))
}

# The feature metadata of a modality's genes, as the part of the object that
# holds it: "seurat" (the assay of that name: meta.features, an Assay5's
# meta.data), "main" (rowData of the experiment) or "altexp" (rowData of
# altExp(x, name)); `rows` its genes (the feature names), `columns` its own
# columns. NULL when the object has no such feature frame.
.object_feature_frame <- function(data, name, modalities = .computed_modalities(data)) {
  kind <- .object_kind(data)
  if (identical(kind, "seurat")) {
    if (!name %in% names(methods::slot(data, "assays"))) return(NULL)
    assay <- data[[name]]
    return(list(where = "seurat", name = name, rows = rownames(assay), columns = names(assay[[]])))
  }
  if (!identical(kind, "se")) return(NULL)
  if (!name %in% modalities$names) return(NULL)
  alt <- !identical(name, modalities$default)
  experiment <- if (alt) SingleCellExperiment::altExp(data, name) else data
  list(where = if (alt) "altexp" else "main", name = name, rows = rownames(experiment),
       columns = names(SummarizedExperiment::rowData(experiment)))
}

# The experiment a feature frame of a SummarizedExperiment is of: the object, or its altExp.
.object_experiment <- function(data, frame) {
  if (identical(frame$where, "altexp")) SingleCellExperiment::altExp(data, frame$name) else data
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
# "record", "layer" a matrix of the cells and the genes), `name` the element's name there, `names` the names already
# there (what the element is held under, folded), `words` the AnnData words
# of a name there; or list(reason) when the object has no place for it.
# `latent`: the place of the element of its result it is written with;
# `modalities`: the object's (.computed_modalities).
.computed_place <- function(data, element, latent = NULL, modalities = .computed_modalities(data)) {
  kind <- .object_kind(data)
  slot <- element$slot
  key <- element$key
  modality <- element$modality
  words <- .computed_element_words(slot, key, modality)
  kind_words <- switch(kind, data.frame = "data frame", se = if (methods::is(data, "SingleCellExperiment")) "SingleCellExperiment" else "SummarizedExperiment", "Seurat object")
  if (slot %in% c("raw.var", "raw.varm")) return(list(reason = .computed_no_raw_note(words)))
  # A value a protein of a table the object keeps beside its genes (R/feature-tables.R).
  if (!is.null(element$table)) return(list(reason = .computed_table_axis_note(words, element$table)))
  if (!is.null(modality) && !modality %in% modalities$names) {
    return(list(reason = .computed_no_modality_note(words, modality)))
  }
  suffixed <- function(name) .modality_record_name(name, modality, modalities$default)
  holds_reductions <- identical(kind, "seurat") || methods::is(data, "SingleCellExperiment")
  switch(slot,
    obs = {
      name <- if (is.null(modality)) key else paste0(key, "_", modality)
      list(at = "obs", name = name, names = .object_column_names(data), words = function(held) paste0("obs['", held, "']"))
    },
    var = {
      frame <- .object_feature_frame(data, modality %||% modalities$default %||% "", modalities)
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
      recorded <- .recorded_reduction_keys(data, reductions, modalities$default)
      list(at = "reduction", name = name, names = names, read_as = read_as, read_keys = .reduction_obsm_keys(names, recorded),
           assay = modality %||% modalities$default,
           words = function(held) paste0("obsm['", .reduction_obsm_keys(held, recorded), "']"))
    },
    varm = {
      frame <- .object_feature_frame(data, modality %||% modalities$default %||% "", modalities)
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
    layers = {
      frame <- .object_feature_frame(data, modality %||% modalities$default %||% "", modalities)
      if (is.null(frame)) return(list(reason = .computed_no_place_note(slot, kind_words)))
      if (identical(frame$where, "seurat")) {
        assay <- data[[frame$name]]
        if (!methods::.hasSlot(assay, "layers")) return(list(reason = .computed_no_layer_note(frame$name, class(assay)[[1L]])))
        names <- names(methods::slot(assay, "layers"))
      } else {
        names <- SummarizedExperiment::assayNames(.object_experiment(data, frame))
      }
      list(at = "layer", name = key, names = names, frame = frame, words = function(held) .computed_element_words("layers", held, modality))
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
    if (rows != n) .round_trip_refused("object-column-length",
                                       "This session's ", what, " holds ", rows, " ", .plural(rows, "row"), " for the ", n, " the object has.")
    return(NULL)
  }
  if (rows != length(cells)) {
    .round_trip_refused("object-column-length", "This session's ", what, " holds ", rows, " ", .plural(rows, "row"), " for the ", length(cells), " ",
                        .plural(length(cells), "cell"), " it was computed on.")
  }
  if (length(cells) > 0L && cells[[length(cells)]] >= n) .round_trip_refused("apply-cell-outside",
                                                                             "This session's ", what, " was computed on a cell the object does not have.")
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
      if (length(mask) != length(parts$values)) .round_trip_refused("apply-computed-mask",
                                                                    "This session's ", what, " has a mask as long as its values.")
      out <- if (identical(literals$kind, "nullable-boolean")) as.vector(parts$values) != 0 else as.integer(parts$values)
      out[mask != 0] <- NA
      out
    },
    .round_trip_refused("apply-structure-unwritten",
                        "This version of cellucid does not write a ", literals$kind, " column (", what, "); update the package.")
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
    .round_trip_refused("apply-matrix-package", "The Matrix package is required to write this session's ", what, ".")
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
  if (length(columns) != width) .round_trip_refused("apply-computed-column-count",
                                                    "This session's ", what, " names ", length(columns), " of its ", width, " ", .plural(width, "column"), ".")
  label <- paste0("This session's ", what, ": a column")
  if ("_index" %in% columns) .round_trip_refused("apply-computed-column-index", label, " is named '_index', the name of its index.")
  tryCatch({
    for (column in columns) .validate_element_key(column, label)
    .require_distinct_element_keys(columns, label)
  }, error = function(error) .round_trip_refused("apply-computed-column-name", conditionMessage(error)))
  invisible(columns)
}

# A cell (its original position) as its row among the object's `n` cells,
# from 0, as scanpy's iroot is.
.computed_cell <- function(element, n, what) {
  position <- element$literals$cell
  if (!is.numeric(position) || length(position) != 1L || is.na(position) || position < 0 || position != round(position)) {
    .round_trip_refused("apply-computed-no-cell", "This session's ", what, " names no cell.")
  }
  if (position >= n) .round_trip_refused("apply-cell-outside", "This session's ", what, " names a cell the object does not have.")
  as.integer(position)
}

# Cells (their original positions) as the object's names of them.
.computed_cells <- function(element, names, what) {
  positions <- as.double(as.vector(element$parts$values))
  outside <- sum(positions >= length(names))
  if (outside > 0L) .round_trip_refused("apply-cell-outside",
                                        "This session's ", what, " names ", outside, " ", .plural(outside, "cell"), " the object does not have.")
  as.character(names[positions + 1])
}

# A cells x cells matrix over every cell (dgCMatrix): a cell outside the
# scope has an empty row and an empty column.
.computed_graph <- function(element, cells, n, what) {
  .computed_need_matrix(what)
  literals <- element$literals
  shape <- as.integer(unlist(literals$shape))
  if (shape[[1L]] != shape[[2L]]) .round_trip_refused("apply-computed-graph-shape", "This session's ", what, " is not a cells by cells matrix.")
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

# A table of rows of its own as a data.frame: each column its numbers, or its
# text a row (the text its code names: a text of the column, or a category of
# the labeling the table is by, under the name the run read it). A file whose
# codes name no text, or whose columns are not of one length, is refused as
# its defect.
.computed_table <- function(element, what) {
  given <- element$literals$columns
  names <- vapply(given, function(column) column$name, "")
  .computed_frame_columns(names, length(given), what)
  rows <- if (length(given) > 0L) length(element$parts[[names[[1L]]]]) else 0L
  columns <- lapply(given, function(column) {
    values <- as.vector(element$parts[[column$name]])
    if (length(values) != rows) {
      .round_trip_refused("apply-computed-table-rows", "This session's ", what, " holds ", length(values), " ", .plural(length(values), "row"),
                          " in its column '", column$name, "' and ", rows, " in its first.")
    }
    if (identical(column$kind, "numbers")) return(values)
    texts <- if (identical(column$kind, "labels")) element$literals$labeling$categories else column$texts
    texts <- vapply(texts, .category_label, "", USE.NAMES = FALSE)
    if (any(values < 0 | values >= length(texts))) {
      .round_trip_refused("apply-computed-table-text", "This session's ", what, " names a text its column '", column$name, "' does not hold.")
    }
    texts[values + 1L]
  })
  structure(stats::setNames(columns, names), class = "data.frame", row.names = .set_row_names(rows))
}

# `table` with its columns that name categories (`change`: list(columns,
# names), each category's name in them naming the one it has from now on, every
# one at once: two may change places) naming them anew, however each holds its
# text (one a person made a factor stays one).
.renamed_table <- function(table, change) {
  rename <- function(texts) {
    named <- texts %in% names(change$names)
    texts[named] <- unname(change$names[texts[named]])
    texts
  }
  for (column in intersect(change$columns, names(table))) {
    if (is.factor(table[[column]])) {
      levels(table[[column]]) <- rename(levels(table[[column]]))
    } else {
      table[[column]] <- rename(table[[column]])
    }
  }
  table
}

# The matrix of the object a layer is made from, `of` a session's word for it
# (AnnData's X, or a layer): list(matrix, cells, genes), genes x cells (a
# matrix or a dgCMatrix, an assay's with its names), with the row of the object
# each column is and the gene of `frame` each row is; or
# list(reason) when the object has no such matrix or it holds no counts. X is
# the object's counts, else the one matrix it has where the viewer reads X
# (data, logcounts, a SummarizedExperiment's first assay). Split layers
# (counts.1, counts.2) are joined, in the copy read here.
.computed_base <- function(data, frame, of, modality) {
  words <- if (identical(of$slot, "layers")) .computed_element_words("layers", of$key, modality) else
    if (is.null(modality)) "X" else paste0("mod['", modality, "'].X")
  first_of <- function(names, held) Filter(function(name) name %in% held, names)
  if (identical(frame$where, "seurat")) {
    assay <- data[[frame$name]]
    held <- names(methods::slot(assay, "layers"))
    wanted <- if (identical(of$slot, "layers")) of$key else c("counts", "data")
    split <- Filter(function(name) !name %in% held && any(startsWith(held, paste0(name, "."))), wanted)
    # Looked up when called: SeuratObject has it from the version an Assay5 is of.
    if (length(split) > 0L) assay <- getExportedValue("SeuratObject", "JoinLayers")(assay, layers = split[[1L]])
    name <- first_of(wanted, names(methods::slot(assay, "layers")))
    if (length(name) == 0L) return(list(reason = .computed_base_absent_note(words)))
    matrix <- methods::slot(assay, "layers")[[name[[1L]]]]
    cells <- match(SeuratObject::Cells(assay, layer = name[[1L]]), .object_cells(data))
    genes <- match(SeuratObject::Features(assay, layer = name[[1L]]), frame$rows)
  } else {
    experiment <- .object_experiment(data, frame)
    held <- SummarizedExperiment::assayNames(experiment)
    name <- first_of(if (identical(of$slot, "layers")) of$key else c("counts", "logcounts", held[seq_len(min(1L, length(held)))]), held)
    if (length(name) == 0L) return(list(reason = .computed_base_absent_note(words)))
    matrix <- SummarizedExperiment::assay(experiment, name[[1L]], withDimnames = FALSE)
    cells <- seq_len(ncol(matrix))
    genes <- seq_len(nrow(matrix))
  }
  if (!is.matrix(matrix)) {
    .computed_need_matrix(words)
    # One kept outside the session's memory (a DelayedArray, BPCells) is read whole, as the layer made of it is held.
    matrix <- methods::as(if (methods::is(matrix, "Matrix")) methods::as(methods::as(matrix, "CsparseMatrix"), "generalMatrix") else matrix, "dgCMatrix")
  }
  values <- if (is.matrix(matrix)) matrix else methods::slot(matrix, "x")
  if (!is.numeric(values) || !.computed_holds_counts(values)) return(list(reason = .computed_base_not_counts_note(words)))
  if (identical(frame$where, "seurat")) dimnames(matrix) <- list(frame$rows[genes], .object_cells(data)[cells])
  list(matrix = matrix, cells = cells, genes = genes)
}

# How many values of a matrix are corrected, normalized or looked at, at once.
.computed_layer_block <- 4194304

# Whether every value is a whole number, none below 0.
.computed_holds_counts <- function(values) {
  for (start in seq(1, max(1, length(values)), by = .computed_layer_block)) {
    part <- values[seq.int(start, length.out = min(.computed_layer_block, length(values) - start + 1))]
    if (anyNA(part) || any(part < 0) || any(part != floor(part))) return(FALSE)
  }
  TRUE
}

# What dsb adds to a count before its logarithm.
.computed_dsb_pseudocount <- 10

# The matrix a session says how to make of the counts of `base`
# (.computed_base): normalized by dsb where it names a noise, else without the
# ambient RNA.
.computed_made <- function(base, held_result, by, modality, n_cells, n_genes, what) {
  (if (is.null(by$noise)) .computed_corrected else .computed_normalized)(base, held_result, by, modality, n_cells, n_genes, what)
}

# The element `by` names of the result a matrix is made by, its values as numbers.
.computed_made_by <- function(held_result, slot, key, modality, what) {
  held_result$elements[[.computed_element_name(slot, key, modality)]] %||%
    .round_trip_refused("apply-computed-values-missing", "This session carries ", what, " without what it is made by.")
}

# The counts of `base` normalized by dsb: a dense matrix, proteins x cells,
# made some cells at a time.
.computed_normalized <- function(base, held_result, by, modality, n_cells, n_genes, what) {
  background <- lapply(by[c("mean", "sd", "slope")], function(key) {
    as.double(.computed_column(.computed_made_by(held_result, "var", key, modality, what), NULL, n_genes, what))[base$genes]
  })
  noise <- as.double(.computed_column(.computed_made_by(held_result, "obs", by$noise, modality, what), held_result$cells, n_cells, what))[base$cells]
  counts <- base$matrix
  out <- array(NaN, dim(counts), dimnames(counts))
  band <- max(1L, .computed_layer_block %/% max(1L, nrow(counts)))
  for (start in seq(1L, max(1L, ncol(counts)), by = band)) {
    cells <- seq.int(start, length.out = min(band, ncol(counts) - start + 1L))
    part <- as.matrix(counts[, cells, drop = FALSE])
    # Column by column: each protein's background is taken down the rows.
    out[, cells] <- .as_float32((log(part + .computed_dsb_pseudocount) - background$mean) / background$sd - outer(background$slope, noise[cells]))
  }
  out
}

# The largest share below 1 a float32 holds: what a share of 1 is read as, so that no count becomes 0.
.computed_largest_share <- 1 - 2^-24

# The counts of `base` (.computed_base) without their ambient RNA, by the
# elements of the session's result that `by` names: each count over 1 and its
# ratio times its cell's odds, share / (1 - share). A cell with no share or no
# cluster, one outside the result's cells, and a gene with no ratio keep their
# counts.
.computed_corrected <- function(base, held_result, by, modality, n_cells, n_genes, what) {
  part <- function(slot, key) .computed_made_by(held_result, slot, key, modality, what)
  shares <- as.double(as.vector(part("obs", by$share)$parts$values))
  codes <- as.integer(as.vector(part("obs", by$groups)$parts$codes))
  ratio <- part("varm", by$ratio)
  ratios <- .computed_rows(ratio, NULL, n_genes, what)
  shares <- pmin(ifelse(is.na(shares) | shares <= 0 | codes < 0L, 0, shares), .computed_largest_share)
  rows <- .computed_scope_rows(held_result$cells, n_cells, length(shares), what) %||% seq_len(n_cells)
  odds <- numeric(n_cells)
  odds[rows] <- shares / (1 - shares)
  column <- rep(1L, n_cells)
  column[rows] <- pmax(codes, 0L) + 1L
  # Of each column of the matrix; of each of its rows, the gene's row of the ratios.
  odds <- odds[base$cells]
  column <- column[base$cells]
  matrix <- base$matrix
  dense <- is.matrix(matrix)
  if (dense) storage.mode(matrix) <- "double"
  pointers <- if (dense) seq(0, by = nrow(matrix), length.out = ncol(matrix) + 1L) else methods::slot(matrix, "p")
  values <- if (dense) as.vector(matrix) else methods::slot(matrix, "x")
  at <- 1L
  while (at <= ncol(matrix)) {
    # The cells that begin within a block's values, one at least.
    end <- max(at, findInterval(pointers[[at]] + .computed_layer_block, pointers) - 1L)
    end <- min(end, ncol(matrix))
    take <- seq.int(pointers[[at]] + 1, length.out = pointers[[end + 1L]] - pointers[[at]])
    if (length(take) > 0L) {
      cell <- rep.int(at:end, diff(pointers[at:(end + 1L)]))
      gene <- if (dense) rep.int(seq_len(nrow(matrix)), end - at + 1L) else methods::slot(matrix, "i")[take] + 1L
      by_gene <- ratios[cbind(base$genes[gene], column[cell])]
      kept <- .as_float32(values[take])
      made <- .as_float32(kept / (1 + by_gene * odds[cell]))
      values[take] <- ifelse(odds[cell] == 0 | is.na(by_gene), kept, made)
    }
    at <- end + 1L
  }
  if (dense) return(array(values, dim(matrix), dimnames(matrix)))
  methods::slot(matrix, "x") <- values
  matrix
}

# An uns record as an R list: its JSON, an array inside it ({$part, shape})
# as a vector, a matrix or an array of its shape, a sparse matrix
# ({$sparse, format, shape}) as a dgRMatrix (csr) or a dgCMatrix (csc). R
# holds no scalar apart from a vector of one, so an array of one value keeps
# its dim (array(x, 1)): a reader tells it from a scalar, as reticulate and
# the web app's reader of an R object (transcode/r-uns.js) do.
.computed_record <- function(value, parts) {
  if (!is.list(value)) return(value)
  if (.is_json_string(value[["$part"]])) {
    shape <- as.integer(unlist(value$shape))
    values <- as.vector(parts[[value[["$part"]]]])
    # Its last axis is the one that runs fastest, R's its first.
    if (length(shape) > 1L) return(aperm(array(values, dim = rev(shape))))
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
# the genes the method used, named), a graph, a record, a table of rows of its
# own, a cell's row, cells' names. `object_cells`: the object's cell names.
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
    record = .computed_record(values$literals$value, values$parts),
    table = .computed_table(values, what)
  )
}

# --- The plan -------------------------------------------------------------------------

# Each element of every computed result a step mounts, in the value's order,
# with its status and note decided on its own, then by the `with` rule over
# its result's, and the value it is written as when it is written: a list,
# one list(result, code, entries) a result (`code`: that behind the values written), each entry list(element, words, name,
# place, status, note, value or kept). The `follows` rule needs the labels plan, and
# is decided after it (.computed_follow), and the rows last (.computed_plan_rows).
# `earlier`: each earlier name of an obs column with the one it has now
# (.earlier_names), as the viewer shows them; `field_keys`: the name each field of the person's own has
# at the step, by its id. An element named by a column an earlier apply
# renamed, or by a field of the person's own renamed since the run (the column
# itself, or a record scanpy keys by it: .moved_grouping_key), which the object
# holds under its new name from that result, is there already (the entry's
# `held_key`: where), whatever has the old name now. An element is there
# already where the object's record names it of the values this apply would
# write: of this result by the same code (each list's `code`), since a mend of
# a method changes the values and not the id.
.computed_decide <- function(value, data, carried, overwrite, earlier = list(from = character(), to = character()), field_keys = character()) {
  owner <- list()
  for (entry in cellucid_computed_applied(data)) for (name in unlist(entry$keys)) owner[[name]] <- .computed_values_name(entry$id, entry$code)
  object_cells <- .object_cells(data)
  delayedAssign("modalities", .computed_modalities(data))
  # The digest of the genes a place is on, made once an assay or experiment.
  digests <- list()
  genes_of <- function(frame) {
    if (is.null(digests[[frame$name]])) digests[[frame$name]] <<- .gene_order_digest(frame$rows)
    digests[[frame$name]]
  }
  # The key the object holds an element of the values named `named` under where what names it is called otherwise now, or
  # NULL: `own`, the fields of the person's own renamed since the run (old name naming the new one).
  held_renamed <- function(element, place, named, own) {
    if (!element$slot %in% c("obs", "uns")) return(NULL)
    modality <- element$modality
    record <- identical(element$slot, "uns")
    if (!record || !is.null(modality)) own <- character()
    now <- unlist(Map(function(was, to) {
      was <- .own_name(was, modality)
      to <- .own_name(to, modality)
      if (is.null(was) || is.null(to)) return(NULL)
      if (record) .moved_grouping_key(element$key, stats::setNames(to, was)) else if (identical(was, element$key)) to
    }, c(earlier$from, names(own)), c(earlier$to, unname(own))))
    for (key in now) {
      element$key <- key
      if (identical(owner[[.computed_element_name(element$slot, key, modality)]], named) &&
        .computed_place(data, element, modalities = modalities)$name %in% place$names) return(key)
    }
    NULL
  }
  lapply(value$results, function(result) {
    held_result <- .computed_carried_of(result, carried)
    code <- held_result$code %||% result$code
    named <- .computed_values_name(result$id, code)
    own <- character()
    for (role in names(result$own)) {
      was <- .computed_input_key(result, role)
      field <- result$own[[role]]$field
      if (field %in% names(field_keys) && !identical(field_keys[[field]], was)) own[[was]] <- field_keys[[field]]
    }
    has_values <- !is.null(held_result) && !is.null(held_result$elements)
    structures <- vapply(result$elements, function(element) element$structure, "")
    latent_at <- match("obsm.latent", structures)
    latent_place <- if (!is.na(latent_at)) .computed_place(data, result$elements[[latent_at]], modalities = modalities)
    # Each element's status on its own, then the `with` rule over the result's.
    decided <- lapply(result$elements, function(element) {
      words <- .computed_element_words(element$slot, element$key, element$modality)
      name <- .computed_element_name(element$slot, element$key, element$modality)
      place <- .computed_place(data, element, latent_place, modalities)
      held <- if (is.null(place$reason)) .computed_held(data, place)
      by <- owner[[name]]
      held_here <- !is.null(held) && held$exact && identical(by, named)
      held_key <- if (!held_here && is.null(place$reason)) held_renamed(element, place, named, own)
      status <- "write"
      note <- NA_character_
      if (!is.null(held_key)) {
        status <- "unchanged"
      } else if (!is.null(held) && !held$exact) {
        status <- "not-applied"
        note <- .computed_folded_note(place$words(held$name), words)
      } else if (!is.null(held) && identical(by, named)) {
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
      } else if (!is.null(genes <- held_result$elements[[name]]$genes) && !identical(genes, genes_of(place$frame))) {
        status <- "not-applied"
        note <- .computed_other_genes_note
      } else if (!is.null(held) && overwrite) {
        status <- "replace"
        note <- .computed_replaced_note
      } else if (!is.null(held)) {
        status <- "not-applied"
        note <- .computed_owned_note(words)
      }
      list(element = element, words = words, name = name, place = place, status = status, note = note, held_key = held_key)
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
    values_of <- function(entry) {
      held_result$elements[[entry$name]] %||% .round_trip_refused(
        "apply-computed-values-missing", "This session carries the computed result ", substr(result$id, 1L, 12L), "... without its ", entry$words, "."
      )
    }
    decided <- lapply(decided, function(entry) {
      if (!entry$status %in% c("write", "replace")) return(entry)
      if (!identical(.computed_writer_of(entry$element$structure), "made")) {
        entry$value <- .computed_value(entry$element, values_of(entry), held_result$cells, entry$place, object_cells, entry$words)
        return(entry)
      }
      # As large as the object's own matrix: made when it is written.
      by <- values_of(entry)$literals$matrix
      base <- .computed_base(data, entry$place$frame, by$of, entry$element$modality)
      if (is.null(base$reason)) {
        entry$value <- function() {
          .computed_made(base, held_result, by, entry$element$modality, length(object_cells), length(entry$place$frame$rows), entry$words)
        }
      } else {
        entry[c("status", "note")] <- list("not-applied", base$reason)
      }
      entry
    })
    list(result = result, code = code, entries = decided)
  })
}

# Whether a result of the step made the field of the cells the object calls
# `key` (.session_names()'s `held`): a cell column, or a column of an obsm
# element (X_diffmap[1]).
.is_computed_field <- function(decided, key) {
  made <- list(results = lapply(decided, function(each) each$result))
  key %in% .computed_obs_keys(made) || !is.null(.parse_obsm_column_key(key, .computed_obsm_entries(made)))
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

# Whether a column of numbered clusters is, once the apply is made, of the
# clusters a result read (`of`: the digest of their values, which the session
# notes; NULL for a column of names, and where it was known nowhere; the web
# app's clustersAfter). Another run gives its clusters the same numbers, so the
# names never say it. list(read, held), each a function of a column's name and
# `of` that gives why the column is of others, or NULL.
# read: of what the apply would write, by the column the session calls so. The
#   clusters the apply does not write are none the object holds: a column of
#   that name there is its own.
# held: of what the object holds, by the column its record calls so: that one
#   was of these clusters, and shows others only where this apply writes them.
# `planned`: the object's columns with the computed ones written
# (.shown_columns); `rename`: the columns the apply renames; `names_after`: the
# names the object's records are held to; `column_of`: the column the object
# holds that the session calls so.
.clusters_after <- function(decided, planned, rename, names_after, column_of) {
  # The step's computed columns, by the name the session has for each, and by the one the object has once the apply is made.
  called <- list()
  after <- list()
  for (entry in unlist(lapply(decided, function(each) each$entries), recursive = FALSE)) {
    element <- entry$element
    if (!identical(element$slot, "obs")) next
    name <- .shown_name(element$key, element$modality)
    now <- if (!is.null(entry$held_key)) .shown_name(entry$held_key, element$modality) else if (name %in% names(rename)) rename[[name]] else name
    if (is.null(called[[name]])) called[[name]] <- entry
    if (is.null(after[[now]])) after[[now]] <- entry
  }
  words <- function(column) {
    entry <- called[[column]]
    modality <- if (is.null(entry)) planned$modality(column) else entry$element$modality
    .computed_element_words("obs", .own_name(column, modality) %||% column, modality)
  }
  others <- function(entry, column, of) if (!entry$element$digest %in% c("", of)) .computed_grouping_changed_note(words(column))
  written <- function(entry) !is.null(entry) && !identical(entry$status, "not-applied")
  list(
    read = function(column, of) {
      if (!is.character(of)) return(NULL)
      entry <- called[[column]]
      if (written(entry)) return(others(entry, column, of))
      if (!is.null(column_of(column))) .computed_grouping_not_applied_note(words(column))
    },
    held = function(column, of) {
      if (!is.character(of)) return(NULL)
      now <- if (column %in% names(names_after)) names_after[[column]] else column
      if (written(after[[now]])) others(after[[now]], now, of)
    }
  )
}

# The digest of the numbered clusters a result read of the column its recipe
# names `groups` (its `clusters`, by the input's role); NULL where it read
# categories with names of their own, or where which clusters is known nowhere.
.computed_clusters_of <- function(result, groups) {
  for (role in names(result$clusters)) if (identical(.computed_input_key(result, role), groups)) return(result$clusters[[role]]$of)
  NULL
}

# The `follows` rule: an element by the categories of the labeling its
# result read (a structure whose follows is "labeling": a graph of groups,
# each group's size, a table that names them) is written only where that column, as this apply leaves
# the object, holds exactly the categories the element records (about's
# groups and categories), in order, a category the session renames counting as
# itself: in this apply, or in an earlier one, whose label the column holds
# now (.category_lists). Otherwise it is not applied, with why: the
# grouping is a computed column this apply does not write, the object has no
# such column, its categories are others (merged, added, dropped,
# reordered, another column under the key), or its numbered clusters are
# another run's (`clusters`, .clusters_after), which a record that names the
# column and no categories is held to as well. One the object holds already is
# held to the same rule against the column as the apply leaves it (the
# object's own, where the grouping is not applied), whether or not the step
# mounts its result: one of a result the step mounts (unchanged) by the
# labeling the result records, and every other the object's record lists
# (cellucid$computed, each entry's follows: a result the step no longer
# mounts, or one held under a key another result of the step is not applied
# to) by the labeling the record keeps. The apply that replaces or relabels
# that column takes it off the object ("remove"), with the same why.
# A modality's element is by its modality's column.
# An element by a field of the person's own (`own`, by the input's role in its
# result) that this apply writes is by that field's column as the apply leaves
# it: written where the apply writes or holds the field, while its codes on the
# run's cells are those the run read, since a field's categories say what they
# are called now and not what they were. It then names the column and its
# categories as the field does (`names_after`). One the object holds already is
# by the column the object's record says, which this apply may write over from
# the field: it stays while each cell keeps its group.
# `planned`: the columns of the object with the computed ones written
# (.shown_columns); `labels`: the labels plan over them (.apply_plan_labels); `applied`: the records of the
# earlier applies, oldest first; `carried`: the session's results (the
# cells each was computed on); `fields`: each field of the person's own, by its
# id, as the apply leaves it: list(key, status, values) (its column, what the
# apply does with it, and a categorical one's factor, else NULL); `replaced`:
# the columns this apply writes over ones the object holds, by name;
# `names_after`: the names the object's records are held to
# (.computed_plan_rows); `column_of`: the column the object holds that the
# session calls so (.session_column_of; an element the object holds is by the
# one its record calls so, .record_column_of). Returns list(decided, relabeled,
# tables): `decided` with, when the record lists elements no result of the step
# decides that no longer follow their grouping, one more
# list(result = NULL, entries) of them, each to "remove"; by element, the
# categories the column of one that stays has from now on; and by element too,
# what of a table that stays is named anew
# (.renamed_table), its text calling a category otherwise than its column will.
# A table written has its categories' new names in its value.
.computed_follow <- function(decided, planned, labels, applied, carried = list(), fields = list(), replaced = list(), names_after = character(),
                             column_of = identity, clusters) {
  relabeled_to <- list()
  tables <- list()
  # By element that follows a column the apply may relabel: its categories' names in the object now, and once the
  # apply is made, each in order.
  named <- list()
  # What to name anew in the text of a table that follows its column, whose `columns` name categories as `held_names`
  # does (NULL: as the object's column does now); NULL where nothing is.
  table_names <- function(name, columns, held_names = NULL) {
    if (length(columns) == 0L || is.null(named[[name]])) return(NULL)
    before <- held_names %||% named[[name]]$before
    changed <- before != named[[name]]$after
    if (any(changed)) list(columns = as.character(unlist(columns)), names = stats::setNames(named[[name]]$after[changed], before[changed]))
  }
  entries <- unlist(lapply(decided, function(each) each$entries), recursive = FALSE)
  table <- planned$table
  recorded_of <- .record_column_of(planned$names, applied)
  # Why an element by `groups`' `categories` does not follow the column as this apply leaves it, or NULL when it does.
  # `of`: which clusters they are, of numbered ones; `held_already`: the object holds it (its grouping, where not
  # applied, is the object's own column); `source_of`: the column the object holds that `groups` is, by the names the
  # viewer shows.
  unfollowed_note <- function(key, groups, categories, of, modality, held_already, words, source_of) {
    if (!.is_json_string(groups) || !is.list(categories) && !is.character(categories)) {
      .round_trip_refused("copy-labeling-unnamed",
                          "This session's ", words, " is by the categories of a labeling, and does not say which (its about's groups and categories).")
    }
    recorded <- vapply(categories, .category_label, "", USE.NAMES = FALSE)
    name <- .computed_element_name("uns", key, modality)
    column_words <- .computed_element_words("obs", groups, modality)
    grouping <- Filter(function(entry) {
      identical(entry$element$slot, "obs") && identical(entry$element$key, groups) && identical(entry$element$modality, modality)
    }, entries)
    if (!held_already && length(grouping) > 0L && identical(grouping[[1L]]$status, "not-applied")) {
      return(.computed_grouping_not_applied_note(column_words))
    }
    others <- clusters[[if (held_already) "held" else "read"]](.shown_name(groups, modality), of)
    if (!is.null(others)) return(others)
    source <- source_of(.shown_name(groups, modality))
    if (is.null(source)) return(.computed_grouping_absent_note(column_words))
    held <- .computed_category_labels(table[[source]])
    if (is.null(held)) return(.computed_unaligned_note(key, groups, length(recorded), NULL, NULL))
    # A category renamed counts as itself: the ones recorded are what the column's were called now or before an
    # earlier apply.
    now <- held
    lists <- .category_lists(source, now, applied)
    held <- c(Filter(function(listed) identical(listed, recorded), lists), lists[length(lists)])[[1L]]
    over <- if (!source %in% names(labels$rename)) replaced[[source]]
    if (!is.null(over)) {
      # A field of the person's own, written over what an earlier apply wrote of it.
      written <- .computed_category_labels(over)
      if (is.null(.computed_unaligned_note(key, groups, length(recorded), recorded, held)) && .same_groups(table[[source]], over)) {
        relabeled_to[[name]] <<- written
        named[[name]] <<- list(before = now, after = written)
        return(NULL)
      }
      return(.computed_unaligned_note(key, groups, length(recorded), recorded, written) %||% .computed_grouping_changed_note(column_words))
    }
    # A category renamed counts as itself; categories merged by the apply are fewer, and say so.
    relabeled <- .computed_category_labels(labels$replaced[[source]])
    if (!is.null(relabeled) && length(relabeled) != length(held)) {
      held <- relabeled
    } else {
      named[[name]] <<- list(before = now, after = relabeled %||% now)
    }
    .computed_unaligned_note(key, groups, length(recorded), recorded, held)
  }
  # Why an element this apply writes does not follow the field of the person's own it is by, the result's input `role`
  # (`note`); or by which categories it is (`labeling`).
  own_followed <- function(element, result, role) {
    now <- fields[[result$own[[role]]$field]]
    groups <- element$about$groups
    name <- if (is.null(now)) groups else now$key
    column_words <- .computed_element_words("obs", name)
    if (is.null(now) || identical(now$status, "not-applied") || is.null(now$values)) return(list(note = .computed_grouping_not_applied_note(column_words)))
    shown <- .computed_own_categories_now(result, role, fields, carried)
    if (is.null(shown)) {
      recorded <- vapply(element$about$categories, .category_label, "", USE.NAMES = FALSE)
      return(list(note = .computed_unaligned_note(element$key, name, length(recorded), recorded, .computed_category_labels(now$values)) %||%
                    .computed_grouping_changed_note(column_words)))
    }
    if (!identical(name, groups) && !(groups %in% names(names_after) && identical(names_after[[groups]], name))) {
      return(list(note = .computed_grouping_name_note(column_words, groups)))
    }
    named[[.computed_element_name("uns", element$key)]] <<- list(before = shown, after = shown)
    list(labeling = list(groups = groups, categories = shown))
  }
  # A record that names a column by the session's name for it, which another column of the object has from now on, would
  # be read as computed by that one.
  for (r in seq_along(decided)) {
    result <- decided[[r]]$result
    for (read in result$recipe$inputs) {
      if (!identical(read$slot, "obs") || is.null(read$key) || read$role %in% names(result$own)) next
      called <- .shown_name(read$key, read$modality)
      source <- column_of(called)
      if (is.null(source)) next
      after <- if (source %in% names(labels$rename)) labels$rename[[source]] else source
      if (identical(if (called %in% names(names_after)) names_after[[called]] else called, after)) next
      for (at in seq_along(decided[[r]]$entries)) {
        entry <- decided[[r]]$entries[[at]]
        element <- entry$element
        if (!entry$status %in% c("write", "replace") || !identical(element$slot, "uns")) next
        if (!identical(.computed_structure(element$structure)$follows, "labeling") && !element$structure %in% .naming_structures) next
        decided[[r]]$entries[[at]]$status <- "not-applied"
        decided[[r]]$entries[[at]]$note <- .computed_grouping_name_note(.computed_element_words("obs", after), called)
      }
      break
    }
  }
  # A record that names a column of numbered clusters, and not their categories, is held to the clusters alone. One of
  # the clusters its own result made is by those it wrote.
  for (r in seq_along(decided)) {
    result <- decided[[r]]$result
    obs <- Filter(function(entry) identical(entry$element$slot, "obs"), decided[[r]]$entries)
    made <- vapply(obs, function(entry) .shown_name(entry$element$key, entry$element$modality), "")
    numbered <- Filter(function(read) {
      identical(read$slot, "obs") && read$role %in% names(result$clusters) && !.shown_name(read$key, read$modality) %in% made
    }, result$recipe$inputs)
    for (at in seq_along(decided[[r]]$entries)) {
      entry <- decided[[r]]$entries[[at]]
      structure <- entry$element$structure
      if (length(numbered) == 0L || !entry$status %in% .computed_followed_statuses || !structure %in% .naming_structures ||
            identical(.computed_structure(structure)$follows, "labeling")) next
      held_already <- identical(entry$status, "unchanged")
      told <- clusters[[if (held_already) "held" else "read"]]
      note <- unlist(lapply(numbered, function(read) told(.shown_name(read$key, read$modality), result$clusters[[read$role]]$of)))
      if (is.null(note)) next
      entry$status <- if (held_already) "remove" else "not-applied"
      entry$note <- note[[1L]]
      if (!is.null(entry$held_key)) {
        # Taken off from where it is held.
        entry$element$key <- entry$held_key
        entry$name <- .computed_element_name("uns", entry$held_key, entry$element$modality)
        entry$place <- .computed_place(planned$data, entry$element, modalities = .computed_modalities(planned$data))
      }
      decided[[r]]$entries[[at]] <- entry
    }
  }
  # The elements a result of the step holds to its labeling here: the record's labeling of them is not asked.
  examined <- character()
  for (r in seq_along(decided)) for (at in seq_along(decided[[r]]$entries)) {
    entry <- decided[[r]]$entries[[at]]
    element <- entry$element
    if (!identical(.computed_structure(element$structure)$follows, "labeling") || !entry$status %in% .computed_followed_statuses) next
    held_already <- identical(entry$status, "unchanged")
    own <- if (is.null(element$modality)) .computed_own_role(decided[[r]]$result, element$about$groups)
    # By a field of the person's own, or by a column renamed since, and in the object already: held to what the
    # object's record says of it, below.
    if (held_already && (!is.null(own) || !is.null(entry$held_key))) next
    examined <- c(examined, entry$name)
    if (is.null(own)) {
      of <- .computed_clusters_of(decided[[r]]$result, element$about$groups)
      note <- unfollowed_note(element$key, element$about$groups, element$about$categories, of, element$modality, held_already, entry$words, column_of)
    } else {
      followed <- own_followed(element, decided[[r]]$result, own)
      decided[[r]]$entries[[at]]$labeling <- followed$labeling
      note <- followed$note
    }
    if (!is.null(note)) {
      decided[[r]]$entries[[at]]$status <- if (held_already) "remove" else "not-applied"
      decided[[r]]$entries[[at]]$note <- note
    } else {
      # A table written has the names its result recorded, one the object holds those its column has there.
      recorded <- if (!held_already) vapply(element$about$categories, .category_label, "", USE.NAMES = FALSE)
      change <- table_names(entry$name, element$about$labels, recorded)
      if (!is.null(change) && held_already) {
        tables[[entry$name]] <- change
      } else if (!is.null(change)) {
        decided[[r]]$entries[[at]]$value <- .renamed_table(entry$value, change)
      }
    }
  }
  # Every other element the object's record lists by a labeling, by the labeling the record keeps with it.
  by_name <- list()
  for (r in seq_along(decided)) for (at in seq_along(decided[[r]]$entries)) {
    entry <- decided[[r]]$entries[[at]]
    by_name[[if (is.null(entry$held_key)) entry$name else .computed_element_name(entry$element$slot, entry$held_key)]] <- c(r, at)
  }
  followers <- list()
  delayedAssign("modalities", .computed_modalities(planned$data))
  for (listed in cellucid_computed_applied(planned$data)) for (follower in listed$follows) {
    name <- follower$key
    other <- by_name[[name]]
    other_status <- if (!is.null(other)) decided[[other[[1L]]]]$entries[[other[[2L]]]]$status
    if (name %in% examined || !is.null(other) && !other_status %in% c("not-applied", "unchanged")) next
    ref <- .computed_element_of_name(name)
    if (is.null(ref)) next
    element <- list(slot = ref$slot, key = ref$key, modality = ref$modality)
    place <- .computed_place(planned$data, element, modalities = modalities)
    held <- if (is.null(place$reason)) .computed_held(planned$data, place)
    if (is.null(held) || !held$exact) next
    words <- .computed_element_words(ref$slot, ref$key, ref$modality)
    note <- unfollowed_note(ref$key, follower$groups, follower$categories, follower$of, ref$modality, TRUE, words, recorded_of)
    if (is.null(note)) {
      change <- table_names(name, follower$columns)
      if (!is.null(change)) tables[[name]] <- change
      next
    }
    # Taken off from where it is held.
    removed <- list(element = element, words = words, name = name, place = place, status = "remove", note = note)
    if (identical(other_status, "unchanged")) {
      decided[[other[[1L]]]]$entries[[other[[2L]]]] <- removed
    } else {
      followers[[length(followers) + 1L]] <- removed
    }
  }
  if (length(followers) > 0L) decided[[length(decided) + 1L]] <- list(result = NULL, entries = followers)
  list(decided = decided, relabeled = relabeled_to, tables = tables)
}

# The digest a result notes of the groups of a field of the person's own
# (`own`'s values): of the code of each cell it was computed on, -1 for none,
# as 32-bit integers (the web app's own-fields.js readOwn).
.computed_own_codes_digest <- function(values, cells) {
  codes <- as.integer(values) - 1L
  codes[is.na(codes)] <- -1L
  if (!is.null(cells)) codes <- codes[cells + 1]
  .native_sha256(writeBin(codes, raw(), size = 4L, endian = "little"))
}

# The key a result's recipe gives the input it reads as `role`.
.computed_input_key <- function(result, role) Filter(function(input) identical(input$role, role), result$recipe$inputs)[[1L]]$key

# The input of a result that is a field of the person's own whose categories
# it calls `groups`; NULL where they are a column's.
.computed_own_role <- function(result, groups) {
  for (role in names(result$own)) if (identical(.computed_input_key(result, role), groups)) return(role)
  NULL
}

# What the categories of the field of the person's own a result read as `role`
# are called at the step, by the codes the run read; NULL where the apply has
# no values of the field, or it says something else of the run's cells.
.computed_own_categories_now <- function(result, role, fields, carried) {
  now <- fields[[result$own[[role]]$field]]
  if (is.null(now$values)) return(NULL)
  cells <- .computed_carried_of(result, carried)$cells
  if (!identical(.computed_own_codes_digest(now$values, cells), result$own[[role]]$values)) return(NULL)
  .computed_category_labels(now$values)
}

# The name each field of the person's own that a written element calls by the
# name it had at the run has now, as .column_names_after says a renamed
# column's: what the elements computed by it are held to. None where another
# column has the old name (`held`: the cell columns the object holds once the
# apply is made), or another of the names is by it already (`names_after`):
# then nothing says which of the two a record means.
.computed_own_names_after <- function(decided, fields, names_after, held) {
  own <- character()
  for (each in decided) {
    if (!any(vapply(each$entries, function(entry) entry$status %in% c("write", "replace"), TRUE))) next
    for (role in names(each$result$own)) {
      was <- .computed_input_key(each$result, role)
      now <- fields[[each$result$own[[role]]$field]]
      if (is.null(now) || identical(now$status, "not-applied") || identical(now$key, was)) next
      if (!was %in% c(held, names(names_after), names(own))) own[[was]] <- now$key
    }
  }
  own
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
.computed_again_note <- "Compute it again on the column as it is now."
.computed_grouping_changed_note <- function(words) paste0("Computed by the groups of ", words, ", which are of other cells now. ", .computed_again_note)
.computed_grouping_name_note <- function(words, was) {
  paste0("Computed by the groups of ", words, ", then called \"", was, "\", a name another field has had since. ", .computed_again_note)
}

# Why an element by a labeling's groups is not by the categories a column
# holds now (the web app's pagaAligned, data/anndata/paga-record.js), or NULL
# when it is: every structure that follows its labeling is held to it (a
# dendrogram as a graph of groups), so its words name no method (the web
# app's COMPUTE_AGAIN). `categories`: the column's, NULL when it holds no
# categories.
.computed_unaligned_note <- function(key, groups, n, recorded, categories) {
  column <- paste0("obs['", groups, "']")
  if (is.null(categories)) return(paste0("uns['", key, "'] is by the groups of ", column, ", which this dataset does not hold as categories."))
  if (length(recorded) != length(categories)) {
    return(paste0("Computed by the ", .format_count(length(recorded)), " ", .plural(length(recorded), "group"), " ", column,
                  " had; it now has ", length(categories), ". ", .computed_again_note))
  }
  if (identical(recorded, categories)) return(NULL)
  paste0("Computed by the groups ", column, " had; its categories changed since. ", .computed_again_note)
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
# (.computed_follow). One the object keeps whose column's categories are called
# otherwise from now on is by those (`relabeled`, by element). A column renamed
# is named by its name in the object once the apply is made (`names_after`, each
# old name naming its new one: .column_names_after, .computed_own_names_after), as the object holds it: an obs column's key, the
# labeling an element follows (groups), and the key scanpy names a record by
# its column (dendrogram_<column>, <column>_sizes), which the apply moves
# (one moved onto a key another entry lists takes that key off it). The names
# are those the viewer shows; a modality's elements name its columns by their
# keys there (.grouping_names_within).
.computed_plan_rows <- function(decided, data, names_after = character(), relabeled = list()) {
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
      own <- .computed_values_name(result$id, each$code)
      record <- wrote[[own]] %||% list(id = result$id, code = each$code, method = result$method, recipe = result$recipe, keys = character(), tables = character(), follows = list())
      record$keys <- c(record$keys, entry$name)
      if (identical(.computed_structure(element$structure)$encoding, "dataframe")) record$tables <- c(record$tables, entry$name)
      if (identical(.computed_structure(element$structure)$follows, "labeling")) {
        labeling <- entry$labeling %||% element$about
        follower <- list(
          key = entry$name, groups = labeling$groups,
          categories = vapply(labeling$categories, .category_label, "", USE.NAMES = FALSE)
        )
        # A table names its categories in columns of its own, which its result says (`labels`).
        if (!is.null(element$about$labels)) follower$columns <- as.character(unlist(element$about$labels))
        # Which clusters they are, of numbered ones: another run has others under the same numbers.
        follower$of <- .computed_clusters_of(result, labeling$groups)
        record$follows[[length(record$follows) + 1L]] <- follower
      }
      wrote[[own]] <- record
    }
  }
  # The new names of columns as the records of the dataset, or of a modality, name them.
  columns_of <- function(modality) .grouping_names_within(.grouping_names(names_after), modality)$columns
  # A key as the object holds it once the apply's renames are made.
  renamed_key <- function(name) {
    ref <- .computed_element_of_name(name)
    if (is.null(ref) || !ref$slot %in% c("obs", "uns")) return(name)
    columns <- columns_of(ref$modality)
    to <- if (identical(ref$slot, "uns")) .moved_grouping_key(ref$key, columns) else if (ref$key %in% names(columns)) columns[[ref$key]]
    if (is.null(to)) name else .computed_element_name(ref$slot, to, ref$modality)
  }
  # A labeling an element follows, as the object names it once the apply is made.
  renamed_follower <- function(follower) {
    ref <- .computed_element_of_name(follower$key)
    columns <- if (!is.null(ref)) columns_of(ref$modality)
    if (follower$groups %in% names(columns)) follower$groups <- columns[[follower$groups]]
    follower
  }
  renames <- any(vapply(earlier, function(entry) {
    any(vapply(unlist(entry$keys), function(name) !identical(renamed_key(name), name), TRUE)) ||
      any(vapply(entry$follows, function(follower) !identical(renamed_follower(follower), follower), TRUE))
  }, TRUE))
  if (length(wrote) == 0L && length(removes) == 0L && length(relabeled) == 0L && !renames) return(list(rows = rows, writes = writes, removes = removes, record = NULL))
  # The record: each earlier result with the keys it still holds, then what this apply wrote.
  taken <- c(unlist(lapply(wrote, function(entry) entry$keys), use.names = FALSE), vapply(removes, function(remove) remove$name, ""))
  entries <- list()
  for (entry in earlier) {
    kept <- setdiff(unlist(entry$keys), taken)
    tables <- setdiff(as.character(unlist(entry$tables)), taken)
    follows <- lapply(Filter(function(follower) !follower$key %in% taken, entry$follows), function(follower) {
      follower$categories <- relabeled[[follower$key]] %||% follower$categories
      follower
    })
    own <- .computed_values_name(entry$id, entry$code)
    again <- wrote[[own]]
    if (!is.null(again)) {
      again$keys <- c(kept, again$keys)
      again$tables <- c(tables, again$tables)
      again$follows <- c(follows, again$follows)
      entries[[length(entries) + 1L]] <- again
      wrote[[own]] <- NULL
    } else if (length(kept) > 0L) {
      entry$keys <- kept
      entry$tables <- tables
      entry$follows <- follows
      entries[[length(entries) + 1L]] <- entry
    }
  }
  entries <- c(entries, unname(wrote))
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
    entry$tables <- vapply(intersect(as.character(unlist(entry$tables)), kept), renamed_key, "", USE.NAMES = FALSE)
    entry$keys <- vapply(kept, renamed_key, "", USE.NAMES = FALSE)
    entry
  })
  entries <- Filter(function(entry) length(entry$keys) > 0L, entries)
  list(rows = rows, writes = writes, removes = removes, record = entries)
}

# Name the categories of each table of `tables` (by its element's name,
# .computed_follow) as its column does now. A value there that is no
# data.frame, as a person may have made of one, is theirs.
.object_with_table_names <- function(data, tables) {
  for (name in names(tables)) {
    ref <- .computed_element_of_name(name)
    key <- .modality_record_name(ref$key, ref$modality, .computed_modalities(data)$default)
    table <- .object_uns(data, key)
    if (is.data.frame(table)) data <- .object_with_uns(data, stats::setNames(list(.renamed_table(table, tables[[name]])), key))
  }
  data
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
.computed_write_order <- c("obs", "feature", "layer", "reduction", "graph", "record", "loadings", "decomposition")

# Write the computed elements of a plan into the object: a cell column after
# the object's own (a replaced one in its place), a gene column into its
# modality's feature metadata, an embedding as a reduction or a reducedDim
# with its loadings, a graph as a Graph or a colPair, a record where the
# object keeps what an AnnData keeps in uns, a layer (made here, `value` what
# makes it) as a layer of its Assay5 or an assay of its experiment.
.object_with_computed <- function(data, writes) {
  cells <- .object_cells(data)
  at <- vapply(writes, function(write) write$place$at, "")
  for (write in writes[order(match(at, .computed_write_order))]) {
    place <- write$place
    value <- write$value
    data <- switch(place$at,
      obs = .object_with_columns(data, list(list(name = place$name, values = value, colors = NULL))),
      feature = .object_with_gene_column(data, place, value, identical(write$element$structure, "var.selection")),
      layer = .object_with_layer(data, place, value()),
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

# A matrix of the cells and the genes beside a modality's own: a layer of its
# Assay5, on the cells and the genes it names (those of the layer it is made
# from), or an assay of its experiment.
.object_with_layer <- function(data, place, matrix) {
  frame <- place$frame
  if (identical(frame$where, "seurat")) {
    # Looked up when called: SeuratObject has it from the version an Assay5 is of.
    set <- getExportedValue("SeuratObject", "LayerData<-")
    data[[frame$name]] <- set(data[[frame$name]], layer = place$name, value = matrix)
    return(data)
  }
  experiment <- .object_experiment(data, frame)
  SummarizedExperiment::assay(experiment, place$name, withDimnames = FALSE) <- matrix
  if (identical(frame$where, "main")) return(experiment)
  SingleCellExperiment::altExp(data, frame$name) <- experiment
  data
}

.object_with_reduction <- function(data, place, value, cells) {
  if (!identical(.object_kind(data), "seurat")) {
    rownames(value) <- colnames(data)
    SingleCellExperiment::reducedDim(data, place$name) <- value
    return(data)
  }
  rownames(value) <- cells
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
  if (element$slot %in% c("obs", "obsm")) .shown_name(element$key, element$modality) else element$key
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
