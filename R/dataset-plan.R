# The dataset plan: every component checked, and the function that puts the
# whole store into a store backend. cellucid_prepare() writes it to a folder
# or a ZIP file; cellucid_view() and cellucid_serve() hold it in memory and
# serve it (zarr-store.R). One plan for both is what makes the served store
# the same bytes as the prepared one.
#
# A dataset of one feature space is a Cellucid-ready AnnData. A dataset of
# several (Seurat assays, a SingleCellExperiment's alternative experiments) is
# a Cellucid-ready MuData: the cells' obs, obsm, obsp and uns['cellucid'] at
# the root, and each modality an AnnData under mod/<name> (mudata.R).

# The components the plan is made from: what `data` holds (dataset-from.R),
# with every argument the caller gave in its place. `given` is a named list
# of the caller's arguments, NULL where not given. The arguments that
# describe genes -- gene_expression, var and gene_identifiers --
# replace an object's only feature space, and are refused for an object of
# several (each has its own genes); var_gene_id_column and modality then name
# a column of, and the modality, the viewer opens with. `keys`: the obsm keys
# a session applied to `data` names, which its reductions are read under
# (dataset-from.R).
.dataset_components <- function(data, given, keys = character()) {
  if (!is.null(given$obs_colors)) given$obs_colors <- .require_obs_colors(given$obs_colors)
  if (!is.null(given$neighbors)) given$neighbors <- .require_neighbors(given$neighbors)
  if (is.null(data)) {
    if (!is.null(given$modalities)) {
      .abort("modalities chooses among the modalities of data, and no data was supplied.")
    }
    components <- given[setdiff(names(given), c("gene_expression", "var", "modalities"))]
    components$modalities <- list(list(
      name = NULL,
      gene_expression = given$gene_expression,
      var = given$var,
      cells = NULL
    ))
    components$notes <- list()
    return(components)
  }
  components <- .dataset_from(data, keys)
  # The object's cells, which every component given in place of its own has.
  components$data_cells <- nrow(components$obs)
  # A column named here replaces the data's, and what the data said its
  # column covers goes with that column.
  if (!is.null(given$total_counts) && is.null(given$total_counts_over)) components$total_counts_over <- NULL
  # A graph given here replaces the data's, and the data's record of how its
  # own graph was made does not describe it.
  if (!is.null(given$connectivities) && is.null(given$neighbors)) components$neighbors <- NULL
  for (name in setdiff(names(given), c("gene_expression", "var", "modalities"))) {
    if (!is.null(given[[name]])) components[[name]] <- given[[name]]
  }
  # What the data does not write of a component an argument replaces is not
  # said: the argument's value is written in its place (the graph's record
  # goes with the graph).
  replaced <- names(Filter(Negate(is.null), given))
  if ("connectivities" %in% replaced) replaced <- c(replaced, "neighbors")
  components$notes <- .notes_kept(components$notes, replaced)
  modalities <- components$modalities
  if (!is.null(given$modalities)) {
    .validate_character_vector(given$modalities, "modalities")
    if (length(given$modalities) == 0L || anyDuplicated(given$modalities)) {
      .abort("modalities must name at least one modality of data, each once.")
    }
    unknown <- setdiff(given$modalities, names(modalities))
    if (length(unknown) > 0L) {
      .abort(
        "modalities names ", .format_value_list(unknown), ", which data does not hold. ",
        "Its modalities: ", .format_value_list(names(modalities)), "."
      )
    }
    modalities <- modalities[given$modalities]
  }
  if (length(modalities) == 0L) {
    .abort("data holds no expression matrix Cellucid reads.")
  }
  gene_arguments <- c("gene_expression", "var", "gene_identifiers")
  given_genes <- gene_arguments[!vapply(given[gene_arguments], is.null, logical(1L))]
  if (length(modalities) > 1L && length(given_genes) > 0L) {
    # Each modality has its own genes: change the object's assay first, or
    # write one modality (cellucid-python refuses them with a MuData too).
    .abort(
      .format_value_list(given_genes), " describe the genes of one feature space, and data ",
      "holds several (", .format_value_list(names(modalities)), "). Change the assay in ",
      "the object first, or write one modality with modalities = \"", names(modalities)[[1L]], "\"."
    )
  }
  if (length(modalities) == 1L) {
    for (name in c("gene_expression", "var")) {
      if (!is.null(given[[name]])) modalities[[1L]][[name]] <- given[[name]]
    }
    if (!is.null(given$gene_expression)) {
      # A new matrix has other genes than the object's var describes.
      if (is.null(given$var)) modalities[[1L]]["var"] <- list(NULL)
      modalities[[1L]]$cells <- NULL
    }
  }
  # Of several modalities of an R object written, each takes its own columns of the object's obs.
  if (length(modalities) > 1L && is.null(given[["obs"]]) && is.function(components$object_level)) {
    split <- .modality_columns(components$obs, names(modalities), components$object_level)
    components$obs <- split$obs
    components[["obs_by_modality"]] <- split$by_modality
  }
  components$object_level <- NULL
  if (length(modalities) == 1L) {
    # One feature space is an AnnData, whatever the object called it; the
    # name is kept to say which one a message is about.
    modalities[[1L]]$source <- modalities[[1L]]$name
    modalities[[1L]]$name <- NULL
  }
  components$modalities <- unname(modalities)
  components
}

# The modality the viewer opens with: the one named, else the shared rule.
.launch_modality <- function(names, modality) {
  if (length(names) == 1L) {
    return(1L)
  }
  chosen <- if (is.null(modality)) .default_modality(names) else modality
  if (!is.character(chosen) || length(chosen) != 1L || !chosen %in% names) {
    .abort(
      "modality must name one of the modalities: ",
      .format_value_list(names), "."
    )
  }
  match(chosen, names)
}

# The names a gene-expression modality goes by, lower-cased: MuData's rna,
# Cell Ranger's Gene Expression, Seurat's RNA and SCT, GEX.
.gene_expression_modalities <- c("rna", "gex", "gene expression", "gene_expression", "sct")

# The modality a dataset opens with, of its modalities in stored order: the
# first whose name is a gene-expression name (any letter case), else the
# first. The web app (defaultModality in data/data-mapping.js) and
# cellucid-python (default_modality) apply the same rule, which the shared
# data-mapping conformance fixture pins (defaultModality). A Seurat object's
# active assay is listed first, a SingleCellExperiment's main experiment.
.default_modality <- function(names) {
  if (length(names) == 0L) {
    return(NULL)
  }
  gene <- which(tolower(names) %in% .gene_expression_modalities)
  names[[if (length(gene) > 0L) gene[[1L]] else 1L]]
}

# --- Scanpy's colors of obs columns (uns['<column>_colors']) ---------------
# The obs_colors component, one rule with cellucid-python's prepare()
# (prepare_data/_inputs.py written_obs_colors): each categorical obs column
# written keeps the colors its source holds for it (.colors_key,
# .text_colors in round-trip.R), as Scanpy keeps them; a column not written
# has none. `explicit`: given as obs_colors = (an entry that cannot be written
# is refused) rather than held by `data` (left out, saying why).
.obs_colors_component <- function(colors, explicit) {
  structure(list(colors = colors, explicit = explicit), class = "cellucid_obs_colors")
}

# What an object holds for `columns`, read with `held(key)` from where it
# keeps uns (Seurat misc, metadata(x)).
.held_obs_colors <- function(held, columns) {
  colors <- list()
  for (column in columns) {
    value <- held(.colors_key(column))
    if (!is.null(value)) colors[[column]] <- value
  }
  .obs_colors_component(colors, explicit = FALSE)
}

# obs_colors = as given: a named list of obs column to its colors.
.require_obs_colors <- function(value) {
  named <- is.list(value) && !is.data.frame(value) &&
    (length(value) == 0L || (!is.null(names(value)) && all(nzchar(names(value))) && !anyDuplicated(names(value))))
  if (!named) {
    .abort(
      "obs_colors must be a named list of obs column to its colors, ",
      "list(cell_type = c(\"#1f77b4\", ...)), each column once."
    )
  }
  for (name in names(value)) {
    if (is.null(.text_colors(value[[name]]))) {
      .abort(
        "obs_colors$", name, " must be a character vector of colors, one a category in the ",
        "column's order (Scanpy's uns['", name, "_colors']), without NA."
      )
    }
  }
  .obs_colors_component(value, explicit = TRUE)
}

# How many categories a column is written with (.ad_column): a factor's
# levels but NA, a character column's distinct values when one repeats or is
# missing; NULL for a column not written as a categorical.
.written_category_count <- function(values) {
  if (is.factor(values)) return(sum(!is.na(levels(values))))
  if (is.character(values) && !is.object(values) && is.null(dim(values)) && (anyNA(values) || anyDuplicated(values))) {
    return(length(unique(values[!is.na(values)])))
  }
  NULL
}

# A color as the viewer reads one from a file (utils/hex-color.js): #rgb,
# #rrggbb or #rrggbbaa, either case. cellucid-python's _inputs._HEX_COLOR.
.hex_file_color <- "^#([0-9a-fA-F]{3}|[0-9a-fA-F]{6}|[0-9a-fA-F]{8})$"

# The uns colors written for `obs` (the columns as written): for each
# categorical column whose colors are hex text with at least one a category
# (Scanpy's own condition for using them), as held (a longer list is kept:
# Scanpy colors with its first ones).
.written_obs_colors <- function(component, obs) {
  out <- list()
  if (is.null(component)) return(out)
  for (key in names(component$colors)) {
    if (!key %in% names(obs)) {
      if (isTRUE(component$explicit)) {
        .abort("obs_colors names '", key, "', which is no obs column written: ", .format_value_list(names(obs)), ".")
      }
      next
    }
    colors <- .text_colors(component$colors[[key]])
    count <- .written_category_count(obs[[key]])
    # Why they cannot be written: its code and its sentence.
    why <- if (is.null(colors)) {
      list("colors-not-text", "the colors are not text (Scanpy's form).")
    } else if (is.null(count)) {
      list("colors-not-categorical", paste0("'", key, "' is not written as a categorical, and colors go with categories."))
    } else if (length(colors) < count) {
      list("too-few-colors", paste0(
        length(colors), " ", .plural(length(colors), "color", "colors"), " for the ", count, " ",
        .plural(count, "category", "categories"), " of '", key,
        "'; Scanpy's form is one a category, in category order."
      ))
    } else if (!all(grepl(.hex_file_color, colors[seq_len(count)]))) {
      # The viewer opens a column in its colors only when each category's is
      # hex (palettes.js scanpyCategoryPalette), as Scanpy writes them.
      unread <- colors[seq_len(count)][!grepl(.hex_file_color, colors[seq_len(count)])][[1L]]
      list("color-not-hex", paste0(
        "\"", unread, "\" is not a hex color (#rrggbb, #rgb or #rrggbbaa), and the viewer opens a column in ",
        "its colors only when each category's is one, as Scanpy writes them (grDevices::col2rgb() reads a ",
        "named color, grDevices::rgb() writes it as hex)."
      ))
    }
    if (!is.null(why)) {
      if (isTRUE(component$explicit)) .abort("obs_colors$", key, ": ", why[[2L]])
      element <- paste0("uns['", .colors_key(key), "']")
      .say_note(.note("obs_colors", why[[1L]], element, element, " not written: ", why[[2L]]))
      next
    }
    out[[.colors_key(key)]] <- .uns_strings(colors)
  }
  out
}

# --- Scanpy's record of the neighbor graph (uns['neighbors']) --------------
# The neighbors component, one rule with cellucid-python's prepare()
# (prepare_data/_data.py graph_record, neighbors_record): the record of the
# graph written goes with it as uns['neighbors'], which Scanpy's graph tools
# (tl.umap, tl.diffmap, Neighbors) and the viewer read the graph through.
# `explicit`: given as neighbors = (an entry that cannot be written is
# refused) rather than held by `data` (left out, saying why).
.neighbors_component <- function(record, explicit) {
  structure(list(record = record, explicit = explicit), class = "cellucid_neighbors")
}

# A named list (a dict of uns), or an empty one.
.is_uns_dict <- function(value) {
  is.list(value) && !is.data.frame(value) && !is.object(value) &&
    (length(value) == 0L || (!is.null(names(value)) && all(nzchar(names(value)))))
}

# The obsp key of the graph the entry `key` of an object's uns-like records
# is Scanpy's neighbors record of: its connectivities_key; 'connectivities'
# for a 'neighbors' entry naming none (Scanpy's rule); NA for no record.
.recorded_graph <- function(key, record) {
  if (!.is_uns_dict(record)) return(NA_character_)
  named <- record[["connectivities_key"]]
  if (is.character(named) && length(named) == 1L && !is.na(named)) return(named)
  if (identical(key, "neighbors") && !"connectivities_key" %in% names(record)) return("connectivities")
  NA_character_
}

# The record of the graph `graph` (its key in the object) among `records`,
# where the object keeps uns (Seurat misc, metadata(x); `where` names it):
# the entry whose connectivities_key names the graph, 'neighbors' first;
# none when no entry names it (nothing then says how the graph was made, and
# no record is written). Returns the component (NULL for none) and the notes
# naming the records of graphs not written.
.held_neighbors <- function(records, graph, where) {
  keys <- names(records)
  if (is.null(keys)) keys <- character()
  named <- vapply(keys, function(key) .recorded_graph(key, records[[key]]), character(1L), USE.NAMES = FALSE)
  keys <- keys[!is.na(named)]
  named <- named[!is.na(named)]
  chosen <- NULL
  if (!is.null(graph)) {
    naming <- keys[named == graph]
    chosen <- if ("neighbors" %in% naming) "neighbors" else if (length(naming) > 0L) naming[[1L]]
  }
  others <- keys != if (is.null(chosen)) "" else chosen
  notes <- if (any(others)) {
    list(.note(
      "neighbors", "record-of-unwritten-graph", paste0(where, "$", keys[others]),
      paste0(where, "$", keys[others], " (of obsp['", named[others], "'])", collapse = ", "),
      " not written: the neighbors record of a graph cellucid_prepare() does not write (it writes one graph, and its record)."
    ))
  }
  list(
    component = if (!is.null(chosen)) .neighbors_component(records[[chosen]], explicit = FALSE),
    notes = notes
  )
}

# neighbors = as given: Scanpy's record, a named list.
.require_neighbors <- function(value) .neighbors_component(value, explicit = TRUE)

# An uns value as the store writes it (.ad_uns_value): a named list is a
# dict; a character, integer or double vector of length one is a scalar and
# a longer one, or one with a dim of one extent (array(x, 1), how an array of
# one value is kept: R holds no scalar apart from a vector of one), an array;
# a single TRUE or FALSE a boolean. What no encoding the store writes holds
# (NA, NULL, a factor, a function, a longer logical) is left out and its
# label returned in `unwritable`.
.uns_values <- function(value, label) {
  if (inherits(value, "cellucid_uns_leaf")) return(list(value = value, unwritable = character()))
  if (.is_uns_dict(value)) {
    out <- structure(list(), names = character())
    unwritable <- character()
    for (name in names(value)) {
      converted <- .uns_values(value[[name]], paste0(label, "$", name))
      unwritable <- c(unwritable, converted$unwritable)
      if (!is.null(converted$value)) out[[name]] <- converted$value
    }
    return(list(value = out, unwritable = unwritable))
  }
  scalar <- length(value) == 1L && is.null(dim(value))
  leaf <- if (is.object(value) || length(dim(value)) > 1L) {
    NULL
  } else if (is.character(value) && !anyNA(value)) {
    if (scalar) .uns_string(value) else .uns_strings(as.vector(value))
  } else if (is.integer(value) && !anyNA(value)) {
    if (scalar) .uns_integer(value) else .uns_integers(as.vector(value))
  } else if (is.double(value) && all(!is.na(value) | is.nan(value))) {
    if (scalar) .uns_number(value) else .uns_numbers(as.vector(value))
  } else if (is.logical(value) && length(value) == 1L && !is.na(value)) {
    .uns_boolean(value)
  }
  list(value = leaf, unwritable = if (is.null(leaf)) label else character())
}

# uns['neighbors'] as written for the graph written: connectivities_key names
# obsp['connectivities']; params (use_rep, n_neighbors, method, metric, ...)
# as the source has them, none added (a record without params is written
# without them); distances_key left out with the distances (one graph is
# written). An entry the store cannot write and parts of no Scanpy record
# are left out, a note saying so for each of the two, or refused when given
# as neighbors = .
.written_neighbors <- function(component, has_graph) {
  if (is.null(component)) return(list())
  explicit <- isTRUE(component$explicit)
  label <- if (explicit) "neighbors" else "uns['neighbors']"
  if (!has_graph) {
    .abort("neighbors is the record of how connectivities was made, and no connectivities was supplied.")
  }
  record <- component$record
  if (!.is_uns_dict(record)) {
    .abort(label, " must be a named list, Scanpy's neighbors record (uns['neighbors']); got ", .describe_class(record), ".")
  }
  written <- list(connectivities_key = .uns_string("connectivities"))
  unwritable <- character()
  if ("params" %in% names(record)) {
    if (!.is_uns_dict(record[["params"]])) {
      .abort(label, "$params must be a named list, got ", .describe_class(record[["params"]]), ".")
    }
    converted <- .uns_values(record[["params"]], paste0(label, "$params"))
    written$params <- converted$value
    unwritable <- converted$unwritable
  }
  other <- setdiff(names(record), c("connectivities_key", "distances_key", "params"))
  parts <- if (length(other) > 0L) paste0(label, "$", other) else character()
  left <- c(unwritable, parts)
  if (length(left) > 0L && explicit) {
    .abort(
      left[[1L]], " cannot be written: a neighbors record holds connectivities_key, distances_key and params, ",
      "and params hold texts, numbers, single booleans, vectors of texts or numbers and named lists."
    )
  }
  if (length(unwritable) > 0L) {
    .say_note(.note("neighbors", "no-stored-value", unwritable, paste(unwritable, collapse = ", "), " not written: no value an AnnData stores."))
  }
  if (length(parts) > 0L) {
    .say_note(.note(
      "neighbors", "not-a-record-part", parts,
      paste(parts, collapse = ", "), " not written: no part of Scanpy's neighbors record the file holds."
    ))
  }
  list(neighbors = written)
}

# --- The plan ----------------------------------------------------------------

.plan_dataset <- function(components) {
  for (note in components$notes) .say_note(note)
  .require_identity(components)
  dataset_id <- .validate_dataset_id(components$dataset_id)
  dataset_name <- .validate_dataset_name(components$dataset_name)
  dataset_description <- if (!is.null(components$dataset_description)) .validate_prose_text(
    components$dataset_description, "dataset_description", allow_empty = TRUE
  )
  citation <- .validate_linked_text(
    components$citation_text, components$citation_url, "citation_text", "citation_url", "text"
  )
  source <- .validate_linked_text(
    components$source_name, components$source_url, "source_name", "source_url", "name"
  )

  # --- obsm: the embeddings -------------------------------------------------
  resolved <- .resolve_embeddings(components$embeddings)
  matrices <- resolved$matrices
  tables <- resolved$tables
  obs <- components[["obs"]]
  if (!is.null(obs) && !is.data.frame(obs)) {
    .abort("obs must be a data.frame with one row per cell.")
  }

  # --- The feature spaces -------------------------------------------------
  modalities <- components$modalities
  multimodal <- length(modalities) > 1L
  names <- vapply(modalities, function(modality) {
    if (is.null(modality$name)) "" else modality$name
  }, character(1L))
  if (multimodal) {
    for (name in names) .validate_element_key(name, "Modality")
    .require_distinct_element_keys(names, "Modality")
  }
  launch <- if (multimodal) .launch_modality(names, components$modality) else 1L
  if (!multimodal && !is.null(components$modality)) {
    .abort(
      "modality names a modality, and the data has one feature space, ",
      "which is written as an AnnData with no modalities."
    )
  }
  spaces <- vector("list", length(modalities))
  for (index in seq_along(modalities)) {
    is_launch <- index == launch
    spaces[[index]] <- .resolve_feature_space(
      modalities[[index]],
      label = if (multimodal) paste0("modality '", names[[index]], "'") else NULL,
      gene_identifiers = if (is_launch) components$gene_identifiers else NULL,
      var_gene_id_column = if (is_launch) components$var_gene_id_column else NULL
    )
  }
  if (!is.null(spaces[[launch]]$unused) && length(modalities) > 0L) {
    supplied <- spaces[[launch]]$unused
    .abort(
      supplied, " describes the genes of gene_expression, and no gene_expression was supplied."
    )
  }

  # --- The cells: the first component that names them (a dataset needs no
  # embedding) ---------------------------------------------------------------
  every_cell <- Filter(function(space) is.null(space$cells) && !is.null(space$expression), spaces)
  cells <- .cells_of(list(
    resolved$cells,
    if (!is.null(obs)) .cells(nrow(obs), "obs"),
    if (length(every_cell) > 0L) {
      .cells(.expression_dims(every_cell[[1L]]$expression)[[1L]], if (is.null(every_cell[[1L]]$label)) "gene_expression" else every_cell[[1L]]$label)
    },
    if (!is.null(components$data_cells)) .cells(components$data_cells, "data")
  ))
  n_cells <- cells$count
  if (length(matrices) == 0L) {
    for (name in c("latent_key", "embedding_defaults")) {
      if (length(components[[name]]) > 0L) .abort(name, " names an embedding, and there is none.")
    }
  }
  vectors <- .resolve_vector_fields(components$vector_fields, matrices, n_cells)
  if (is.null(obs)) {
    obs <- data.frame(row = seq_len(n_cells))[, 0L, drop = FALSE]
  }
  .validate_frame_columns(obs, "obs column")

  if (multimodal) {
    taken <- intersect(tolower(names), tolower(c(names(matrices), names(vectors$arrays))))
    if (length(taken) > 0L) {
      .abort(
        "The obsm key '", taken[[1L]], "' is also a modality's name, under which MuData ",
        "keeps the modality's mask of measured cells. Rename the embedding."
      )
    }
  }

  # --- Cell names -----------------------------------------------------------
  whole <- Filter(function(space) is.null(space$cells), spaces)
  cell_sources <- c(
    list(obs = .supplied_row_names(obs)),
    if (length(whole) > 0L && !is.null(whole[[1L]]$expression)) {
      list(gene_expression = .expression_cell_names(whole[[1L]]$expression))
    },
    if (length(matrices) > 0L) {
      `names<-`(
        lapply(matrices, rownames),
        paste0("embedding '", names(matrices), "'")
      )
    }
  )
  obs_index <- .resolve_cell_names(cell_sources, n_cells)
  for (index in seq_along(spaces)) {
    spaces[[index]] <- .place_feature_space(spaces[[index]], obs_index, cells, names[[index]])
  }
  if (!multimodal) {
    # An AnnData's X has one row per cell, in the cells' order: MuData's
    # obsmap places a modality's rows, an AnnData has none.
    spaces[[1L]] <- .align_single_space(spaces[[1L]], n_cells)
  }

  # --- Each cell's total count (R/total-counts.R) -----------------------------
  # Of the rows as written (the genes kept), in the cells' order, before the
  # priority order moves them with every other per-cell element.
  named_totals <- .total_counts_argument(components$total_counts, if (multimodal) names)
  if (multimodal) {
    over <- .total_counts_over_by_modality(components$total_counts_over, named_totals)
    totals <- .modality_total_counts(spaces, names, named_totals, obs, obs_index, over)
    spaces <- totals$spaces
    total_counts <- if (length(totals$records) > 0L) totals$records
  } else {
    expression <- spaces[[1L]]$expression
    over <- .total_counts_over_argument(components$total_counts_over, named = !is.null(named_totals))
    totals <- .with_total_counts(
      obs, .expression_row_totals(expression), named_totals,
      cell_names = obs_index, has_matrix = !is.null(expression), over = over
    )
    obs <- totals$obs
    total_counts <- totals$record
  }

  # --- obsp -----------------------------------------------------------------
  graph <- NULL
  if (!is.null(components$connectivities)) {
    graph <- .resolve_connectivities(components$connectivities, n_cells)
  }
  neighbors <- .written_neighbors(components$neighbors, has_graph = !is.null(graph))

  # --- Priority order (R/priority.R) ---------------------------------------
  # Every per-cell element in priority order before anything is derived from
  # it (the outlier quantiles), so the file holds what its rows give.
  priority <- .cell_priority(n_cells, components$priority_seed)
  # The cells by original position, which the viewer's positions name: the
  # cells' order as given (an object in a verified stored order was put back
  # in its original order first, .in_original_order()).
  cell_names <- obs_index
  if (!is.null(priority)) {
    rows <- priority$order
    matrices <- lapply(matrices, function(values) values[rows, , drop = FALSE])
    vectors$arrays <- lapply(vectors$arrays, function(values) values[rows, , drop = FALSE])
    obs <- .obs_in_priority(obs, priority)
    obs_index <- obs_index[rows]
    if (!is.null(graph)) graph <- .graph_in_priority(graph, priority)
    for (index in seq_along(spaces)) spaces[[index]] <- .space_in_priority(spaces[[index]], priority)
  }

  # A modality's own cell columns (dataset-from.R .modality_columns), over its
  # cells in their written order.
  if (multimodal) {
    for (index in seq_along(spaces)) {
      frame <- components[["obs_by_modality"]][[names[[index]]]]
      if (is.null(frame) || is.null(spaces[[index]]$obs_index)) next
      rows <- match(spaces[[index]]$obs_index, rownames(frame))
      frame <- frame[rows, , drop = FALSE]
      rownames(frame) <- NULL
      spaces[[index]][["obs"]] <- frame
    }
  }

  # --- uns['cellucid'] ------------------------------------------------------
  defaults <- .resolve_defaults(
    # A table (fates) is a field per column, never an embedding the file opens on or its latent space.
    matrices = matrices[setdiff(names(matrices), tables)],
    obs = obs,
    vectors = vectors,
    embedding_defaults = components$embedding_defaults,
    latent_key = components$latent_key,
    obs_keys = components$obs_keys,
    var_gene_id_column = components$var_gene_id_column,
    vector_field_default = components$vector_field_default,
    normalize_embeddings = components$normalize_embeddings,
    centroid_min_points = components$centroid_min_points,
    modality = if (multimodal && !is.null(components$modality)) names[[launch]]
  )
  cellucid <- list(schema = .uns_integer(1L), id = .uns_string(dataset_id), name = .uns_string(dataset_name))
  if (!is.null(dataset_description)) cellucid$description <- .uns_string(dataset_description)
  if (!is.null(citation)) cellucid$citation <- citation
  if (!is.null(source)) cellucid$source <- source
  if (length(defaults) > 0L) cellucid$defaults <- defaults
  if (!is.null(defaults[["latentKey"]])) {
    latent <- defaults[["latentKey"]]$value
    min_points <- defaults[["centroidMinPoints"]]$value
    if (is.null(min_points)) min_points <- .default_outlier_min_points
    cellucid$outlierQuantiles <- .stored_outlier_quantiles(obs, latent, matrices[[latent]], min_points)
  }
  if (!is.null(total_counts)) cellucid$totalCounts <- total_counts
  if (!is.null(priority)) cellucid$priority <- .priority_record(priority)
  uns <- c(list(title = .uns_string(dataset_name), cellucid = cellucid), neighbors, .written_obs_colors(components$obs_colors, obs))

  shared <- list(
    obs = obs, obs_index = obs_index, matrices = matrices, tables = tables, vectors = vectors,
    graph = graph, uns = uns
  )
  write <- if (multimodal) {
    function(store) .write_mudata(store, shared, spaces, names)
  } else {
    function(store) .write_anndata(store, shared, spaces[[1L]])
  }
  launch_space <- spaces[[launch]]
  list(
    write = write,
    kind = if (multimodal) "mudata-zarr" else "zarr",
    dataset_id = dataset_id,
    dataset_name = dataset_name,
    n_cells = n_cells,
    embedded = length(matrices) > 0L,
    obs_index = obs_index,
    cell_names = cell_names,
    n_genes = if (is.null(launch_space$expression)) 0L else length(launch_space$index),
    modalities = if (multimodal) names else NULL,
    launch_modality = if (multimodal) names[[launch]] else NULL
  )
}

# dataset_id and dataset_name, reported together when either is missing.
.require_identity <- function(components) {
  absent <- c(
    if (is.null(components$dataset_id)) "dataset_id",
    if (is.null(components$dataset_name)) "dataset_name"
  )
  if (length(absent) == 0L) {
    return(invisible(NULL))
  }
  .abort(
    paste(absent, collapse = " and "), if (length(absent) > 1L) " are" else " is",
    " required: ", .required_argument_guidance[[absent[[1L]]]], ". ",
    "An object can declare its own in misc$cellucid (Seurat) or ",
    "metadata(x)$cellucid (SingleCellExperiment): list(id = , name = )."
  )
}

# One feature space: its expression matrix (or none), the genes that name its
# columns and its var, checked against one another.
.resolve_feature_space <- function(modality, label, gene_identifiers, var_gene_id_column) {
  what <- function(name) if (is.null(label)) name else paste0(label, " ", name)
  if (is.null(modality$gene_expression)) {
    supplied <- c(
      var = !is.null(modality$var),
      gene_identifiers = !is.null(gene_identifiers),
      var_gene_id_column = !is.null(var_gene_id_column)
    )
    return(list(
      expression = NULL,
      var = data.frame(row = integer(0))[, 0L, drop = FALSE],
      index = character(0),
      cells = NULL,
      unused = if (any(supplied)) names(supplied)[supplied][[1L]]
    ))
  }
  expression <- .expression_input(modality$gene_expression, what("gene_expression"))
  genes <- .resolve_genes(expression, modality$var, var_gene_id_column, gene_identifiers)
  expression <- genes$expression
  # The dtype is decided on the genes stored, after gene_identifiers chose
  # them, as the Python writer decides it.
  list(
    expression = expression,
    dtype = .expression_value_dtype(expression),
    var = genes$var,
    index = genes$index,
    cells = modality$cells,
    label = label,
    source = modality$source
  )
}

# Where a modality's cells are among all cells: NULL when it holds every cell
# in the same order, else its rows' 1-based positions (MuData's obsmap).
.place_feature_space <- function(space, obs_index, cells, name) {
  if (is.null(space$expression)) {
    return(space)
  }
  n_cells <- cells$count
  n_rows <- .expression_dims(space$expression)[[1L]]
  if (is.null(space$cells)) {
    if (n_rows != n_cells) {
      .abort(
        if (is.null(space$label)) "gene_expression" else space$label, " has ", n_rows, " ",
        .plural(n_rows, "row", "rows"), ", but ", cells$source, " has ", n_cells, ". gene_expression is cells x genes; ",
        "transpose a genes x cells matrix with t()."
      )
    }
    space$obs_index <- obs_index
    space$positions <- NULL
    return(space)
  }
  positions <- match(space$cells, obs_index)
  if (anyNA(positions) || anyDuplicated(positions)) {
    .abort(
      "Modality '", name, "' names cells that are not the dataset's cells, ",
      "or one cell twice."
    )
  }
  if (length(positions) == n_cells && identical(positions, seq_len(n_cells))) {
    space$positions <- NULL
  } else {
    space$positions <- positions
  }
  space$obs_index <- obs_index[positions]
  space
}

# The one feature space of an AnnData, its rows in the dataset's cell order:
# an assay that holds every cell in another order is reordered (a copy of
# its matrix); one that holds only some of the cells is refused, since an
# AnnData's X has a row for every cell.
.align_single_space <- function(space, n_cells) {
  positions <- space$positions
  if (is.null(space$expression) || is.null(positions)) {
    return(space)
  }
  what <- if (!is.null(space$source)) paste0("Modality '", space$source, "'") else "gene_expression"
  if (length(positions) != n_cells) {
    .abort(
      what, " holds ", length(positions), " of the dataset's ", n_cells, " ", .plural(n_cells, "cell"), ", and one ",
      "feature space is written as an AnnData, whose X has a row for every cell. Keep only ",
      "those cells first (for a Seurat object: subset(data, cells = Cells(data[[\"",
      if (is.null(space$source)) "<assay>" else space$source, "\"]]))), or write it ",
      "beside an assay of every cell as a MuData (modalities = c(\"<assay>\", \"",
      if (is.null(space$source)) "<assay>" else space$source, "\"))."
    )
  }
  space$expression <- .expression_select_cells(space$expression, order(positions))
  space$positions <- NULL
  space$obs_index <- space$obs_index[order(positions)]
  space
}

# --- Writing -------------------------------------------------------------------

# The elements of one AnnData group at `prefix` ("" for the root): X, obs,
# var, obsm, obsp, varm, varp, layers (empty) and uns, in the order anndata writes
# them. `obs`, `obsm` and the graph are the shared cells' (the root of an
# AnnData), or none (a MuData modality, whose cells' annotations are the
# root's).
.write_anndata_group <- function(store, prefix, space, obs, obs_index, matrices, tables, vectors, graph, uns) {
  key <- function(...) .zarr_key(prefix, ...)
  if (!is.null(space$expression)) {
    .expression_put(store, key("X"), space$expression, space$dtype)
  }
  .ad_dataframe(store, key("obs"), obs, obs_index, "obs")
  .ad_dataframe(store, key("var"), space$var, space$index, "var")
  .ad_dict(store, key("obsm"))
  for (name in names(matrices)) {
    .ad_obsm(store, key("obsm", name), matrices[[name]], name %in% tables, obs_index)
  }
  for (name in names(vectors$arrays)) {
    .ad_dense(store, key("obsm", name), vectors$arrays[[name]])
  }
  .ad_dict(store, key("obsp"))
  if (!is.null(graph)) .ad_graph(store, key("obsp/connectivities"), graph)
  .ad_dict(store, key("varm"))
  # A sparse X in priority order: each gene's values below each prefix
  # level, one column per level (R/priority.R).
  if (!is.null(space$prefix_levels) && !is.null(space$expression)) {
    counts <- .expression_prefix_counts(space$expression, space$prefix_levels)
    if (!is.null(counts)) {
      .zarr_matrix(
        store, key("varm", .prefix_counts_key), counts, "<u4",
        .chunk_length(nrow(counts), .chunk_elements_whole), 1L, .encoding("array", "0.2.0")
      )
    }
  }
  .ad_dict(store, key("varp"))
  .ad_dict(store, key("layers"))
  .ad_uns_value(store, key("uns"), uns)
  invisible(NULL)
}

# One embedding of obsm: a float32 array, or a table (`table`) as a data
# frame of its columns by their names, indexed by the cells (`index`, in the
# store's order), each column float32 as an embedding's values are.
.ad_obsm <- function(store, path, matrix, table, index) {
  if (!table) return(.ad_dense(store, path, matrix))
  columns <- colnames(matrix)
  .zarr_group(store, path, .encoding("dataframe", "0.2.0", `_index` = "_index", `column-order` = I(columns)))
  .ad_string_array(store, .zarr_key(path, "_index"), index, .chunk_elements_cell)
  for (at in seq_along(columns)) {
    .ad_numeric_array(store, .zarr_key(path, columns[[at]]), unname(matrix[, at]), "<f4", .chunk_elements_cell)
  }
  invisible(NULL)
}

# The neighbor graph, obsp['connectivities'], as a csr_matrix: a symmetric
# dgCMatrix's column-compressed arrays are its row-compressed ones, written as
# they are, or a .graph_in_priority() one, both axes in priority order: its
# pointers counted once, when first needed (one integer a cell), and its
# indices and values made one chunk at a time from the graph as it is --
# row r is column order[r], its columns renumbered and sorted (src/chunks.c)
# -- each chunk made when it is written or read and then let go, as
# cellucid-python serves a graph. Nothing as large as the graph is held
# beside it.
.ad_graph <- function(store, path, graph) {
  if (!inherits(graph, "cellucid_graph_in_order")) {
    return(.ad_sparse(store, path, "csr_matrix", dim(graph), pointers = graph@p, indices = graph@i, values = graph@x))
  }
  matrix <- graph$matrix
  shape <- dim(matrix)
  order <- graph$order
  pointers <- .deferred(function() c(0L, cumsum(diff(matrix@p)[order])), length = shape[[1L]] + 1)
  index_size <- .zarr_item_size(.sparse_index_dtype("csr_matrix", shape))
  new_row <- graph$new_row - 1L
  column_order <- order - 1L
  part <- function(which) {
    structure(list(
      length = length(matrix@x),
      chunk = function(first, count, chunk_length, ...) {
        .native_renumbered_block(matrix, new_row, first - 1, first - 1 + count, index_size, "<f4",
                                 column_order = column_order, pointers = .realize(pointers),
                                 part = which, padded = chunk_length)
      }
    ), class = "cellucid_chunked")
  }
  .ad_sparse(store, path, "csr_matrix", shape, pointers = pointers, indices = part(1L), values = part(2L))
}

.write_anndata <- function(store, shared, space) {
  if (!is.null(space$expression) && .expression_dims(space$expression)[[1L]] != length(shared$obs_index)) {
    n_rows <- .expression_dims(space$expression)[[1L]]
    .abort("Internal error: X has ", n_rows, " ", .plural(n_rows, "row"), " for ",
           length(shared$obs_index), " ", .plural(length(shared$obs_index), "cell"), ".")
  }
  .zarr_group(store, "", .encoding("anndata", "0.1.0"))
  .write_anndata_group(
    store, "", space,
    obs = shared$obs, obs_index = shared$obs_index,
    matrices = shared$matrices, tables = shared$tables, vectors = shared$vectors,
    graph = shared$graph, uns = shared$uns
  )
}

# The genes: the expression matrix narrowed to gene_identifiers, and the var
# data frame and index that describe its columns. `expression` is an
# .expression_input().
.resolve_genes <- function(expression, var, var_gene_id_column, gene_identifiers) {
  n_genes <- .expression_dims(expression)[[2L]]
  if (is.null(var)) {
    var <- data.frame(row = seq_len(n_genes))[, 0L, drop = FALSE]
  } else if (!is.data.frame(var)) {
    .abort("var must be a data.frame with one row per gene.")
  }
  if (nrow(var) != n_genes) {
    .abort(
      "var has ", nrow(var), " ", .plural(nrow(var), "row", "rows"),
      ", but gene_expression has ", n_genes, " ", .plural(n_genes, "gene", "genes"),
      " (columns)."
    )
  }
  .validate_frame_columns(var, "var column")
  if (!is.null(var_gene_id_column)) {
    var_gene_id_column <- .validate_gene_name_source(var_gene_id_column, "var_gene_id_column")
  }

  row_names <- .supplied_row_names(var)
  column_names <- .expression_gene_names(expression)
  if (!is.null(row_names) && !is.null(column_names) && !identical(row_names, column_names)) {
    differs <- which(row_names != column_names)[[1L]]
    .abort(
      "rownames(var) and colnames(gene_expression) disagree at gene ", differs,
      " ('", row_names[[differs]], "' and '", column_names[[differs]], "'). ",
      "var must describe the columns of gene_expression in their order."
    )
  }
  index <- if (!is.null(row_names)) row_names else column_names
  if (is.null(index)) {
    if (is.null(var_gene_id_column)) {
      .abort(
        "The genes have no names: set rownames(var) or ",
        "colnames(gene_expression) to the gene identifiers, or pass ",
        "var_gene_id_column."
      )
    }
    index <- .resolve_gene_name_set(var, var_gene_id_column, "var_gene_id_column")$names
  }
  if (anyNA(index) || any(!nzchar(index))) {
    .abort("Gene names must not be missing or empty.")
  }
  unique_index <- .make_unique_names(as.character(index))
  if (length(unique_index$renamed) > 0L) {
    .say_note(.names_made_unique_note("var", unique_index$renamed, "Gene names"))
  }
  index <- unique_index$names
  rownames(var) <- index

  if (!is.null(gene_identifiers)) {
    default_names <- if (is.null(var_gene_id_column)) {
      index
    } else {
      .resolve_gene_name_set(var, var_gene_id_column, "var_gene_id_column")$names
    }
    .validate_character_vector(gene_identifiers, "gene_identifiers")
    if (anyDuplicated(gene_identifiers)) {
      .abort("gene_identifiers must not contain duplicate identifiers.")
    }
    positions <- match(gene_identifiers, default_names)
    missing_genes <- gene_identifiers[is.na(positions)]
    if (length(missing_genes) > 0L) {
      shown <- utils::head(missing_genes, 5L)
      remainder <- length(missing_genes) - length(shown)
      .abort(
        "gene_identifiers contains identifiers not found in var: ",
        .format_value_list(shown),
        if (remainder > 0L) paste0(" and ", remainder, " more") else "",
        ". Identifiers are matched against the gene names the viewer shows ",
        "(var_gene_id_column, or the var row names), after repeated names ",
        "were made unique."
      )
    }
    expression <- .expression_select_genes(expression, positions)
    var <- var[positions, , drop = FALSE]
    index <- index[positions]
  }
  if (!is.null(var_gene_id_column)) {
    # The column is stored as it is; the viewer fills its empty values from
    # the index and makes repeated names unique when it reads it, and this
    # says ahead of time what that will change.
    shown <- .resolve_gene_name_set(var, var_gene_id_column, "var_gene_id_column")
    note <- .unique_names_note(shown$filled_from_index, shown$renamed, var_gene_id_column)
    if (!is.null(note)) {
      .say_note(.note(
        "var_gene_id_column", "names-changed-when-read", paste0("var$", var_gene_id_column),
        "Gene names from var column '", var_gene_id_column, "': ", note
      ))
    }
  }
  rownames(var) <- NULL
  list(expression = expression, var = var, index = index)
}

# The launch defaults of uns['cellucid']['defaults']: only what the caller
# set, so every other choice stays the viewer's own. `modality` is the
# modality a multimodal dataset opens with, when modality named one.
.resolve_defaults <- function(
    matrices,
    obs,
    vectors,
    embedding_defaults,
    latent_key,
    obs_keys,
    var_gene_id_column,
    vector_field_default,
    normalize_embeddings,
    centroid_min_points,
    modality = NULL
) {
  defaults <- .resolve_embedding_defaults(embedding_defaults, matrices)
  if (!is.null(modality)) {
    defaults$modality <- .uns_string(modality)
  }
  if (!is.null(var_gene_id_column)) {
    defaults$geneIdColumn <- .uns_string(var_gene_id_column)
  }
  if (!is.null(latent_key)) {
    latent_key <- .validate_string(latent_key, "latent_key")
    if (!latent_key %in% names(matrices)) {
      .abort(
        "latent_key must name one of the embeddings: ",
        .format_value_list(names(matrices)), "."
      )
    }
    defaults$latentKey <- .uns_string(latent_key)
  }
  if (!is.null(vector_field_default)) {
    vector_field_default <- .validate_string(vector_field_default, "vector_field_default")
    if (length(vectors$fields) == 0L) {
      .abort("vector_field_default names a field, and no vector_fields were supplied.")
    }
    if (!vector_field_default %in% vectors$fields) {
      .abort(
        "vector_field_default must name one of vector_fields: ",
        .format_value_list(vectors$fields), "."
      )
    }
    # The overlay opens on a field only where the viewer shows one of its
    # embeddings as the file opens (the web app's defaultVectorBindings).
    named_slots <- lapply(
      defaults[startsWith(names(defaults), "embedding")],
      function(ref) if (is.null(ref$key)) ref$value else ref$key$value
    )
    shown <- .shown_embedding_keys(matrices, named_slots, latent_key)
    drawn <- unique(vapply(
      Filter(function(binding) binding$embedding %in% shown, vectors$bound),
      function(binding) binding$field,
      character(1L)
    ))
    if (!vector_field_default %in% drawn) {
      .abort(
        "vector_field_default names '", vector_field_default, "', and the viewer ",
        "shows none of its embeddings when the file opens, so it is not drawn. ",
        "Show one of them (embedding_defaults), or choose a field drawn on a ",
        "shown embedding: ", .format_value_list(sort(drawn)), "."
      )
    }
    defaults$vectorFieldDefault <- .uns_string(vector_field_default)
  }
  if (!is.null(obs_keys)) {
    .validate_character_vector(obs_keys, "obs_keys")
    if (length(obs_keys) == 0L) {
      .abort("obs_keys must name at least one obs column.")
    }
    if (anyDuplicated(obs_keys)) {
      .abort("obs_keys names '", obs_keys[duplicated(obs_keys)][[1L]], "' twice.")
    }
    absent <- setdiff(obs_keys, names(obs))
    if (length(absent) > 0L) {
      .abort(
        "obs_keys contain columns not in obs: ", .format_value_list(absent),
        ". Available columns: ", .format_value_list(names(obs)), "."
      )
    }
    defaults$obsKeys <- .uns_strings(obs_keys)
  }
  if (!is.null(normalize_embeddings)) {
    defaults$normalizeEmbeddings <- .uns_boolean(
      .validate_flag(normalize_embeddings, "normalize_embeddings")
    )
  }
  if (!is.null(centroid_min_points)) {
    defaults$centroidMinPoints <- .uns_integer(
      .validate_positive_integer(centroid_min_points, "centroid_min_points")
    )
  }
  order <- c(
    "embedding1d", "embedding2d", "embedding3d", "modality", "geneIdColumn", "latentKey",
    "vectorFieldDefault", "obsKeys", "normalizeEmbeddings", "centroidMinPoints"
  )
  defaults[intersect(order, names(defaults))]
}
