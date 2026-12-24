# An object that keeps its surface proteins (or hashtags) as a reduction
# beside the genes, as the viewer shows it: a dataset of several modalities.
#
# The home of such counts in R is an assay or an alternative experiment, and
# an object with one is of several modalities already. An object converted
# from an AnnData may hold them as a reducedDim or a reduction instead
# (zellkonverter carries obsm there), and the web app presents that table as a
# modality of the dataset (data/anndata/views/feature-tables.js): the genes are
# rna, the table prot (hashtags hto). It is found by what it is named
# (R/modality-roles.R), of the obsm keys in alphabetical order, where its
# columns have names: its own, or the ones metadata(x) or misc keeps for them
# (R/obsm-fields.R).
#
# A session saved on such a dataset names what it made by that modality
# (rna:total_counts, prot:X_pca), and the object has one set of keys, so this
# is where each element goes, as cellucid-python's
# anndata_session/_feature_tables.py places it: one a cell, or a record, under
# <key>_<modality>, as every object of one set of keys holds a modality's
# (total_counts_rna, the reduction pca_prot); one a gene in the genes' own
# metadata, a matrix of them a layer or an assay of the genes. A value a protein
# has no place in a reduction, which holds values for cells alone: it is not
# applied, nor the proteins normalized, and the note says what holds it.

# The tables among the obsm elements of a view, by the modality each is shown
# as: list(key, values), a matrix of the cells by the features it names.
.feature_tables <- function(obsm, column_names) {
  tables <- list()
  for (role in names(.table_modalities)) {
    for (key in sort(as.character(names(obsm)), method = "radix")) {
      if (!identical(.table_role(key), role)) next
      value <- obsm[[key]]
      features <- if (is.data.frame(value)) names(value) else column_names[[key]]$names
      if (is.null(features)) next
      values <- as.matrix(value)
      colnames(values) <- features
      tables[[.table_modalities[[role]]]] <- list(key = key, values = values)
      break
    }
  }
  tables
}

# A view of one feature space with its tables as modalities beside its genes;
# the view itself when it has none. `tables`: the obsm key of each, by its
# modality.
.view_with_tables <- function(view) {
  tables <- .feature_tables(view$obsm, view$column_names)
  if (length(tables) == 0L || length(view$modalities) != 1L) return(view)
  held <- lapply(tables, function(table) table$key)
  view$obsm <- view$obsm[setdiff(names(view$obsm), unlist(held))]
  own <- Map(function(table, name) list(name = name, gene_expression = table$values, var = NULL, cells = NULL), tables, names(tables))
  view$modalities <- c(stats::setNames(view$modalities, .genes_modality), own)
  view$modality_names <- names(view$modalities)
  view$tables <- held
  view
}

# The feature of any modality a field <modality>:<feature> is (prot:CD3),
# shown beside the genes the data mapping names: list(view, mapping, index),
# what .session_gene_values() reads it by. NULL when the object has none of
# that name.
.session_feature <- function(view, name) {
  # The genes an object was shown by (gene_identifiers) are the mapped modality's.
  view$gene_identifiers <- NULL
  for (modality in view$modality_names) {
    feature <- .own_name(name, modality)
    if (is.null(feature)) next
    mapping <- list(modality = modality, expression = "X", geneNames = "index")
    index <- match(feature, .session_all_gene_names(view, mapping))
    if (!is.na(index)) return(list(view = view, mapping = mapping, index = index))
  }
  NULL
}

# The computed results a step mounts (`value`) and those the session carries,
# each element named where it goes in an object whose `view` shows tables as
# modalities (see the file's head): list(value, carried, held), `held` the
# object's name of a column of the cells the session calls by a key: a computed
# obs column's, one's of a computed obsm element (prot:X_pca[1]), or the key.
.computed_on_tables <- function(value, carried, view) {
  if (length(view$tables) == 0L) return(list(value = value, carried = carried, held = identity))
  names_held <- character()
  genes <- c("var", "varm", "layers", "raw.var", "raw.varm")
  placed <- function(slot, key, modality) {
    if (is.null(modality) || !modality %in% view$modality_names) return(list(slot = slot, key = key, modality = modality))
    if (!slot %in% genes) return(list(slot = slot, key = paste0(key, "_", modality), modality = NULL))
    if (identical(modality, .genes_modality)) return(list(slot = slot, key = key, modality = NULL))
    list(slot = slot, key = key, modality = modality, table = view$tables[[modality]])
  }
  value$results <- lapply(value$results, function(result) {
    result$elements <- lapply(result$elements, function(element) {
      at <- placed(element$slot, element$key, element$modality)
      if (is.null(at$modality)) names_held[[.shown_name(element$key, element$modality)]] <<- at$key
      element$modality <- NULL
      utils::modifyList(element, at[!vapply(at, is.null, TRUE)])
    })
    result
  })
  carried <- lapply(carried, function(held) {
    if (is.null(held$elements)) return(held)
    # What a matrix is made by, of the cells: its result's own columns, by what the object calls them.
    held$elements[] <- Map(function(element, name) {
      for (part in intersect(c("share", "groups", "noise"), names(element$literals$matrix))) {
        element$literals$matrix[[part]] <- placed("obs", element$literals$matrix[[part]], .computed_element_of_name(name)$modality)$key
      }
      element
    }, held$elements, names(held$elements))
    names(held$elements) <- vapply(names(held$elements), function(name) {
      ref <- .computed_element_of_name(name)
      at <- placed(ref$slot, ref$key, ref$modality)
      .computed_element_name(at$slot, at$key, at$modality)
    }, "", USE.NAMES = FALSE)
    held
  })
  held <- function(key) {
    if (is.null(key) || key %in% names(names_held)) return(if (!is.null(key)) names_held[[key]])
    of <- names(names_held)[startsWith(key, paste0(names(names_held), "[")) & endsWith(key, "]")]
    if (length(of) == 0L) key else paste0(names_held[[of[[1L]]]], substring(key, nchar(of[[1L]]) + 1L))
  }
  list(value = value, carried = carried, held = held)
}

.computed_table_axis_note <- function(words, table) {
  paste0(words, " is a value for each protein, and this object keeps its proteins as '", table, "', which holds values for cells alone. ",
         "Keep them as an assay or an alternative experiment (altExp) to hold it.")
}
