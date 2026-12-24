# The dataset's own record, uns['cellucid'], as cellucid_prepare() takes it:
# misc$cellucid of a Seurat object, metadata(x)$cellucid of a
# SingleCellExperiment. It fills the arguments the caller leaves out, and
# names columns and reductions as the object or the viewer does, which the
# file written may hold under another name, or not at all:
#
# - of one modality written as an AnnData, `ADT:leiden` is the object's column
#   leiden_ADT, and there is no modality to open on; of several, leiden_ADT is
#   `ADT:leiden` (.recorded_for);
# - what the record names and the file does not hold is left out, and a note
#   names it (.recorded_fits). The viewer opens a file by the same rule. So is
#   a column of the cells' totals that the matrix written does not bear out
#   (.recorded_totals): one of counts, where the values were normalized since.
#   What the caller names is refused instead.
#
# cellucid-python reads an object's record by the same rules
# (prepare_data/_record.py).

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
    .argument_refused("argument-cellucid-record", where, " must be a list such as list(id = \"my-study\", name = \"My study\").")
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

# The parts of a record a file has once.
.record_once <- c("id", "name", "description", "citation", "source", "defaults")

# The record of an alternative experiment (`modality`), each cell column and
# reduction it names called as the viewer shows that modality's (ADT:leiden).
.record_of_modality <- function(record, modality) {
  if (!is.list(record)) return(record)
  shown <- function(name) if (is.character(name)) .shown_name(name, modality) else name
  defaults <- record$defaults
  for (key in intersect(names(defaults), c("latentKey", paste0("embedding", c("1d", "2d", "3d"))))) {
    if (is.list(defaults[[key]]) && !is.null(defaults[[key]]$key)) defaults[[key]]$key <- shown(unlist(defaults[[key]]$key)) else {
      defaults[[key]] <- shown(unlist(defaults[[key]]))
    }
  }
  # Its gene-name column is one of its own genes.
  if (is.list(record$defaults)) record$defaults <- c(defaults[names(defaults) != "modality"], modality = modality)
  named <- unique(c(unlist(defaults$obsKeys), unlist(record$totalCounts$field)))
  named <- named[is.character(named)]
  .apply_rename_column_records(record, stats::setNames(as.list(vapply(named, shown, "")), named))
}

# The arguments a record fills that name a part of the file, by the launch
# default (or totalCounts) each is there.
.recorded_naming <- c(
  modality = "modality", embedding_defaults = "embedding", latent_key = "latentKey", vector_field_default = "vectorFieldDefault",
  obs_keys = "obsKeys", var_gene_id_column = "geneIdColumn", total_counts = "totalCounts"
)

# `components` with the names its record gives (components$recorded: `at`,
# where the record is, and `held`, the arguments it filled that the caller did
# not give) as a file of the modalities `written` has them. `columns`: the object's
# own cell columns; `rule`: whose each is in a file of several modalities
# (.modality_column), NULL where every one is the dataset's.
.recorded_for <- function(components, written, columns, rule) {
  held <- components$recorded$held
  every <- names(components$modalities)
  made_for <- if ("modality" %in% held) components[["modality"]] else .default_modality(every)
  opens <- if (!is.null(components[["modality"]]) && !"modality" %in% held) components[["modality"]] else if (made_for %in% written) made_for else .default_modality(written)
  # The gene-name column is one of the modality the viewer opens on: of another, it is that one's still.
  if ("var_gene_id_column" %in% held && !identical(made_for, opens)) {
    components$var_gene_id_column <- .shown_name(components$var_gene_id_column, made_for)
  }
  of_file <- function(names) {
    unique(vapply(names, function(name) {
      if (!name %in% columns) for (modality in every) {
        of <- .own_name(name, modality)
        if (!is.null(of) && paste0(of, "_", modality) %in% columns) name <- paste0(of, "_", modality)
      }
      of <- if (name %in% columns) .modality_column(name, rule)
      if (is.null(of)) name else .shown_name(of$key, of$modality)
    }, "", USE.NAMES = FALSE))
  }
  if ("obs_keys" %in% held) components$obs_keys <- of_file(components$obs_keys)
  if ("total_counts" %in% held) {
    totals <- components$total_counts
    over <- components$total_counts_over
    if (!is.null(names(totals))) {
      totals <- totals[names(totals) %in% written]
      if (length(names(over)) > 0L) over <- over[names(over) %in% names(totals)]
    }
    totals[] <- vapply(totals, of_file, "")
    # The one modality of an AnnData has the one column, by no name.
    if (length(written) == 1L) {
      totals <- unname(totals)
      over <- unname(over)
    }
    components["total_counts"] <- list(if (length(totals) > 0L) totals)
    if ("total_counts_over" %in% held) components["total_counts_over"] <- list(if (length(over) > 0L) over)
  }
  if (length(written) == 1L && "modality" %in% held) components["modality"] <- list(NULL)
  components
}

# `components` with what its record alone names in `argument` held to the
# file: `fits`, whether it holds each name (of the argument's names, in their
# order). What does not fit is left out and said.
.recorded_fits <- function(components, argument, fits) {
  value <- components[[argument]]
  if (!argument %in% components$recorded$held || is.null(value)) return(components)
  kept <- vapply(seq_along(value), fits, TRUE)
  if (all(kept)) return(components)
  key <- .recorded_naming[[argument]]
  if (argument == "embedding_defaults") {
    for (slot in names(value)[!kept]) .recorded_left(components, argument, paste0(key, slot), if (is.list(value[[slot]])) value[[slot]]$key else value[[slot]])
  } else {
    .recorded_left(components, argument, key, unlist(value[!kept], use.names = FALSE))
  }
  components[argument] <- list(if (any(kept)) value[kept])
  components
}

.recorded_left <- function(components, argument, key, names) {
  at <- components$recorded$at
  .say_note(.note(
    argument, "not-in-the-file", paste0(at, if (key != "totalCounts") "$defaults", "$", key),
    at, ": ", key, " left out, it names what the file does not hold: ", paste0("'", names, "'", collapse = ", "), "."
  ))
}

# The column of the cells' totals an object's record names, a modality's by its name, held to the file: `holds(column, modality)`.
.recorded_fits_totals <- function(components, holds) {
  totals <- components$total_counts
  components <- .recorded_fits(components, "total_counts", function(at) holds(totals[[at]], names(totals)[at]))
  kept <- components$total_counts
  if ("total_counts_over" %in% components$recorded$held && length(kept) < length(totals)) {
    over <- components$total_counts_over
    over <- over[names(over) %in% names(kept)]
    components["total_counts_over"] <- list(if (length(over) > 0L) over)
  }
  components
}

# `made(column)`: the cells' totals, checked against the matrix written
# (total-counts.R), `column` the one named for them (`modality`'s, of
# several). One the record alone names was true of the matrix it was made
# with. Where the one written refuses it (it was normalized since, or its
# cells or values changed), the totals are made(NULL), and a note says why and
# how to give them.
.recorded_totals <- function(components, column, modality, made) {
  recorded <- !is.null(column) && "total_counts" %in% components$recorded$held &&
    (is.null(components$total_counts_over) || "total_counts_over" %in% components$recorded$held)
  if (!recorded) return(made(column))
  tryCatch(made(column), cellucid_argument_error = function(error) {
    if (!startsWith(error$code, "argument-total-counts")) stop(error)
    at <- components$recorded$at
    .say_note(.note(
      "total_counts", "totals-of-other-values", paste0(at, "$totalCounts", if (!is.null(modality)) paste0("$", modality)),
      at, ": totalCounts left out, total_counts = ", if (is.null(modality)) deparse(column) else paste0("c(", modality, " = ", deparse(column), ")"),
      " does not fit the matrix written. ", conditionMessage(error)
    ))
    made(NULL)
  })
}

# What an object's record names, held to its embeddings and vector fields (`vectors`, .resolve_vector_fields()).
.recorded_fits_embeddings <- function(components, matrices, vectors) {
  components <- .recorded_fits(components, "embedding_defaults", function(at) {
    slot <- names(components$embedding_defaults)[[at]]
    spec <- components$embedding_defaults[[at]]
    key <- if (is.list(spec)) spec$key else spec
    columns <- if (is.list(spec) && is.numeric(spec$columns)) spec$columns else suppressWarnings(as.integer(substr(slot, 1L, 1L)))
    !is.character(key) || key %in% names(matrices) && all(columns <= ncol(matrices[[key]]))
  })
  components <- .recorded_fits(components, "latent_key", function(at) components$latent_key %in% names(matrices))
  .recorded_fits(components, "vector_field_default", function(at) {
    components$vector_field_default %in% .drawn_vector_fields(matrices, vectors, components$embedding_defaults, components$latent_key)
  })
}
