# An R object as the viewer showed it, for applying a session to it: the
# same extraction cellucid_view() serves (dataset-from.R, dataset-plan.R),
# so a session is checked against exactly what it was saved on -- the cells
# and their obs columns, the obsm embeddings (X_<reduction>), the neighbor
# graph, and each modality's genes and matrix. cellucid-python's
# anndata_session (AnnData, and MuDataSessionView for several modalities)
# checks a session against the same picture. `keys`: the obsm keys the
# session names (.session_obsm_keys), which the object's reductions are read
# under where a reduction is the one a key is written as (a session saved on
# a file names its scanvi, which the object made from it holds as the
# reduction scanvi, read alone as X_scanvi: dataset-from.R). `obs` holds every
# column by the name the viewer shows it, a modality's own as
# <modality>:<column>; `column_rule` says whose each is (dataset-from.R
# .modality_column; NULL: every one the dataset's). `modality`: the one the
# session's data mapping names, or NULL: with one, a table of proteins the
# object keeps beside its genes is a modality too (R/feature-tables.R).

.session_view <- function(data, extra, keys = character(), modality = NULL) {
  components <- .dataset_components(data, extra, keys, live = TRUE)
  obs <- components[["obs"]]
  cells <- rownames(obs)
  own <- components[["obs_by_modality"]]
  for (of in names(own)) for (key in names(own[[of]])) {
    name <- .shown_name(key, of)
    if (!name %in% names(obs)) obs[[name]] <- own[[of]][[key]]
  }
  obsm <- components$embeddings
  .require_embeddings_list(obsm)
  for (field in names(components$vector_fields)) {
    for (basis in names(components$vector_fields[[field]])) {
      obsm[[paste0(field, "_", sub("^X_", "", basis))]] <- components$vector_fields[[field]][[basis]]
    }
  }
  modalities <- components$modalities
  # A matrix given in place of the object's has a row for every cell, as the viewer was given it.
  rows <- if (!is.null(extra$gene_expression)) nrow(extra$gene_expression)
  if (!is.null(rows) && rows != length(cells)) {
    .argument_refused("argument-cells-count", "gene_expression has ", rows, " ", .plural(rows, "row", "rows"), ", but data has ",
                      length(cells), " ", .plural(length(cells), "cell", "cells"), ". gene_expression is cells x genes; ",
                      "transpose a genes x cells matrix with t().")
  }
  names(modalities) <- vapply(modalities, function(item) item$name %||% "", character(1L))
  view <- list(
    n_cells = length(cells),
    cells = cells,
    obs = obs,
    column_rule = components$column_rule,
    obsm = obsm,
    column_names = components$column_names,
    obsp = if (is.null(components$connectivities)) character() else "connectivities",
    modalities = modalities,
    modality_names = if (length(modalities) > 1L) names(modalities) else NULL,
    gene_identifiers = components$gene_identifiers
  )
  if (is.null(modality)) view else .view_with_tables(view)
}

# The cell columns of `data` by the names the viewer shows them (`rule`: the
# view's column_rule), which a session names them by, and every plan and
# record of an apply does (cellucid-python's ShownColumns): a modality's own,
# <key>_<modality> in the object's one cell frame, is <modality>:<key>. A
# column the object holds under such a name itself is the dataset's, and is the
# one read of the two.
#
# list(data, names, table and functions): `table`, the object's cell frame with
# the columns under the names shown; `names`, those, in its order;
# shown    (held): the name a column held under `held` is shown by.
# held     (name): the name the object holds the column shown as `name` under, or
#          would hold a new one under.
# modality (name): whose column it is; NULL for the dataset's.
# called   (key, name, new): what the column a session calls `key`, shown as
#          `name` now, is shown as once it is renamed `new`: a modality's stays
#          its modality's.
.shown_columns <- function(data, rule) {
  shown <- function(held) {
    of <- .modality_column(held, rule)
    if (is.null(of)) held else .shown_name(of$key, of$modality)
  }
  table <- .object_cell_table(data)
  own <- names(table)
  if (!is.null(rule)) {
    names <- vapply(own, shown, "", USE.NAMES = FALSE)
    read <- names == own | !names %in% own
    table <- table[, read, drop = FALSE]
    own <- own[read]
    names(table) <- names[read]
  }
  held <- function(name) {
    at <- match(name, names(table))
    if (!is.na(at)) return(own[[at]])
    for (modality in rule$modalities) {
      if (!startsWith(name, .shown_name("", modality))) next
      column <- paste0(substring(name, nchar(modality) + 2L), "_", modality)
      if (identical(shown(column), name)) return(column)
    }
    name
  }
  modality <- function(name) .modality_column(held(name), rule)$modality
  called <- function(key, name, new) {
    of <- modality(name)
    # One the session calls by a name of the dataset's was the dataset's, whatever the names it was given since end in.
    if (is.null(of) || is.null(.own_name(key, of))) return(shown(new))
    if (is.null(.own_name(new, of))) .shown_name(new, of) else new
  }
  list(data = data, names = names(table), table = table, shown = shown, held = held, modality = modality, called = called)
}

# Every obsm key a session names, as the file it was saved on holds it: the
# embeddings, vector fields and latent space of its data mapping (the
# fingerprint's, and the step's own), the embedding its cell order is
# digested on, and the element of each obsm column field its state uses or
# copies (scanvi of scanvi[3]: every split of the field key at a "[" before
# its final "]", R/obsm-fields.R). A name that is not a key of the file
# changes nothing: a reduction is read under a key only when the session
# names it.
.session_obsm_keys <- function(fingerprint, state) {
  keys <- character()
  item <- function(value, name) if (is.list(value)) value[[name]]
  add <- function(key) if (.is_json_string(key)) keys <<- c(keys, key)
  for (mapping in list(fingerprint$dataMapping, item(state, "mapping"))) {
    if (!is.list(mapping)) next
    embeddings <- item(mapping, "embeddings")
    for (ref in c(item(embeddings, "enabled"), unname(item(embeddings, "defaults")))) add(item(ref, "key"))
    for (binding in item(mapping, "vectorFields")) {
      add(item(binding, "key"))
      add(item(item(binding, "embedding"), "key"))
    }
    add(item(mapping, "latent"))
  }
  add(item(item(fingerprint$cellOrder, "embedding"), "key"))
  fields <- .apply_required_fields(state)$obs
  for (field in item(item(state, "field-overlays"), "userFields")) {
    source_key <- item(item(field, "sourceField"), "sourceKey")
    if (.is_json_string(source_key)) fields <- c(fields, source_key)
  }
  for (field in fields[endsWith(fields, "]")]) {
    at <- gregexpr("[", field, fixed = TRUE)[[1L]]
    at <- at[at > 1L]
    keys <- c(keys, substring(field, 1L, at - 1L))
  }
  unique(keys)
}

# The modality a mapping reads: the named one, or the one feature space.
.session_modality <- function(view, mapping) {
  if (is.null(view$modality_names)) view$modalities[[1L]] else view$modalities[[mapping[["modality"]]]]
}

# The matrix of a modality a mapping reads (`matrix`: X, or layer:<name>), as
# the view holds it: an object's genes x cells (.feature_major()), one given in
# its place cells x genes.
.modality_matrix <- function(modality, matrix = "X") {
  if (identical(matrix, "X")) modality$gene_expression else modality$layers[[substring(matrix, 7L)]]
}

# A modality's var index: var's row names, or the matrix's gene names where var
# has none (no var, or a gene named twice, which a data.frame's row names cannot
# hold); NULL without either.
.modality_gene_names <- function(modality) {
  held <- .modality_matrix(modality)
  .supplied_row_names(modality$var) %||% (if (inherits(held, "cellucid_feature_major")) rownames(held$matrix) else colnames(held))
}

# The name of every gene of the modality a mapping reads, one per row of its
# matrix (and var), named by the mapping's gene-name set and made unique by
# the shared rule, as the viewer named them.
.session_all_gene_names <- function(view, mapping) {
  modality <- .session_modality(view, mapping)
  var <- modality$var
  gene_names <- mapping[["geneNames"]]
  index <- .modality_gene_names(modality)
  # An empty name is its row's position, counted from 0 as the viewer counts.
  unnamed <- is.na(index) | !nzchar(index)
  index[unnamed] <- as.character(which(unnamed) - 1L)
  index <- .make_unique_names(index)$names
  if (identical(gene_names, "index")) return(index)
  # An empty value of a column takes the index's name.
  if (is.null(.supplied_row_names(var)) && length(index) > 0L) rownames(var) <- index
  .resolve_gene_name_set(var, substring(gene_names, 8L), "geneNames")$names
}

# The genes a mapping shows: every gene's name, narrowed to gene_identifiers
# when cellucid_view() was given them.
.session_gene_names <- function(view, mapping) {
  names <- .session_all_gene_names(view, mapping)
  if (!is.null(view$gene_identifiers)) names <- names[match(view$gene_identifiers, names)]
  names
}

# Every key a mapping names exists on the view, and every embedding's
# columns fit it (cellucid-python's require_mapping_matches_anndata).
.require_mapping_matches_view <- function(view, mapping) {
  problems <- character()
  refs <- c(
    lapply(seq_along(mapping$embeddings$enabled), function(position) {
      list(label = paste0("embeddings.enabled[", position - 1L, "]"), ref = mapping$embeddings$enabled[[position]])
    }),
    lapply(mapping$vectorFields, function(binding) {
      list(label = paste0("vectorFields embedding of '", binding$key, "'"), ref = binding$embedding)
    })
  )
  for (item in refs) {
    key <- item$ref$key
    array <- view$obsm[[key]]
    if (is.null(array)) {
      problems <- c(problems, paste0(item$label, " uses obsm['", key, "'], which this dataset does not have"))
      next
    }
    width <- if (is.null(dim(array))) 1L else ncol(array)
    columns <- item$ref$columns
    if (width < length(columns)) {
      problems <- c(problems, paste0(
        item$label, " uses obsm['", key, "']: A ", length(columns), "D embedding needs at least ",
        length(columns), " ", .plural(length(columns), "column"), "; this array has ", width
      ))
    } else if (any(columns >= width)) {
      problems <- c(problems, paste0(
        item$label, " uses obsm['", key, "']: Embedding column ", columns[columns >= width][[1L]],
        " does not exist; the array has columns 0 to ", width - 1L, "."
      ))
    }
  }
  for (binding in mapping$vectorFields) {
    if (is.null(view$obsm[[binding$key]])) {
      problems <- c(problems, paste0("vector field obsm['", binding$key, "'] is not in this dataset"))
    }
  }
  if (!is.null(mapping$knn) && !mapping$knn %in% view$obsp) {
    problems <- c(problems, paste0("knn uses obsp['", mapping$knn, "'], which this dataset does not have"))
  }
  if (!is.null(mapping$latent) && is.null(view$obsm[[mapping$latent]])) {
    problems <- c(problems, paste0("latent uses obsm['", mapping$latent, "'], which this dataset does not have"))
  }
  # An object's view holds one matrix per modality as X, its counts beside it and the layers it was asked for: no raw.
  missing_matrix <- function(matrix) {
    if (identical(matrix, "X")) return(NULL)
    if (identical(matrix, "raw")) return("raw")
    if (!substring(matrix, 7L) %in% names(.session_modality(view, mapping)$layers)) paste0("layers['", substring(matrix, 7L), "']")
  }
  if (!is.null(mapping$expression) && !is.null(missing_matrix(mapping$expression))) {
    problems <- c(problems, paste0("expression uses ", missing_matrix(mapping$expression), ", which this dataset does not have"))
  }
  var <- .session_modality(view, mapping)$var
  columns <- if (is.null(var)) character() else names(var)
  if (!identical(mapping$geneNames, "index") && !substring(mapping$geneNames, 8L) %in% columns) {
    problems <- c(problems, paste0("geneNames uses var column '", substring(mapping$geneNames, 8L), "', which this dataset does not have"))
  }
  # How the values of raw and of the layers are read (log1p) is the file's to say: no object holds them, and
  # nothing applied is read from them.
  hv <- mapping$highlyVariable
  if (!is.null(hv)) {
    if (!hv %in% columns) {
      problems <- c(problems, paste0("highlyVariable uses var column '", hv, "', which this dataset does not have"))
    } else if (!is.logical(var[[hv]])) {
      problems <- c(problems, paste0("highlyVariable uses var column '", hv, "', which is not a true/false column"))
    }
  }
  if (length(problems) > 0L) {
    .round_trip_refused("apply-mapping-missing", "The session's data mapping does not match this dataset: ", paste(problems, collapse = "; "), ".")
  }
  invisible(NULL)
}

# How many genes the mapping exposes (0 without an expression matrix).
.session_var_count <- function(view, mapping) {
  if (is.null(mapping$expression)) return(0L)
  length(.session_gene_names(view, mapping))
}

# One gene's values over every cell of the view: from the modality's matrix,
# NA where the modality did not measure a cell.
.session_gene_values <- function(view, mapping, gene) {
  modality <- .session_modality(view, mapping)
  if (!is.null(view$gene_identifiers)) gene <- match(view$gene_identifiers[[gene]], .session_all_gene_names(view, mapping))
  held <- .modality_matrix(modality, mapping$expression)
  # A matrix outside R's memory is read before it is numbers.
  values <- as.numeric(as.matrix(if (inherits(held, "cellucid_feature_major")) held$matrix[gene, , drop = FALSE] else held[, gene, drop = FALSE]))
  if (is.null(modality$cells)) return(values)
  placed <- rep(NA_real_, view$n_cells)
  placed[match(modality$cells, view$cells)] <- values
  placed
}
