# cellucid_apply_session(): what applying one step of a saved history
# (session format 5, R/session-file.R) to the object it was saved on would
# change -- a plan, one row per change -- or the change made: its labels
# (renamed obs columns and categories), its user-defined fields, its gene sets
# and its highlight groups, written as cell metadata (Seurat meta.data,
# SingleCellExperiment and SummarizedExperiment colData, a data frame's
# columns), and a record of each apply in the object's cellucid record
# (Seurat misc$cellucid$history_applied, metadata(x)$cellucid$history_applied,
# a data frame's "cellucid" attribute). The same plan has two other writers,
# rule for rule, row for row: cellucid-python's
# apply_cellucid_session_to_anndata() (anndata_session/_apply.py, _labels.py,
# _fields.py, _highlights.py, _cells.py) and the web app's "Save AnnData with
# this state..." copy (app/history/exports/anndata-copy.js); the three are
# compared with one shared expected plan, the var columns each apply writes
# included (tests/testthat/fixtures/history_golden/history_golden.expected.json).
#
# - Rows, in domain order: computed (one row an element of every computed
#   result the step mounts -- a cell or gene column, an embedding, loadings,
#   a neighbor graph, an uns record -- written by its structure, never by its
#   method: R/session-computed.R; every row after it is planned against the
#   object with those elements written), field-overlays (renamed columns,
#   renamed or merged categories, deleted fields, user-defined fields),
#   gene-sets, highlights (one TRUE/FALSE column per group,
#   cellucid_highlight__<page>__<group> from the page's name and the group's
#   label), one analysis-result row per Marker genes and Enrichment result
#   the step shows, written as scanpy's uns['rank_genes_groups'] and as
#   uns['enrichment'] (R/session-analyses.R), and one presentation row per other domain whose value
#   at the step differs from the history's opening (filters, colors, views,
#   the camera, the analyses' settings and other results: how the data was
#   shown, never applied).
# - Statuses: write; unchanged (the object holds it already: applying again
#   changes nothing and says so); replace (a column, gene set, computed
#   element or analysis's record an earlier apply wrote, holding other
#   values, with overwrite = TRUE); remove (an element by a grouping an
#   earlier apply wrote, whose grouping column this apply changes:
#   .computed_follow); not-applied, with the reason (a column the person made
#   is never replaced).
# - The record of an apply (the history model's Provenance) holds the step's
#   expression values (expression: list(normalize, log1p, target, proteins),
#   the target list(rule, sum, cells), NULL when the session holds none): what
#   the person looked at the genes and the proteins in, recorded and never applied -- the object's
#   expression values stay as stored.
# - Gene sets go to the cellucid record's gene_sets by name (origin
#   "session") and, one TRUE/FALSE column each, to the feature metadata of
#   the gene axis the step's data mapping reads: the modality it reads (a
#   Seurat assay's meta.features or Assay5 meta.data; rowData of the main
#   experiment, or of the altExp of that name). The column is
#   cellucid_gene_set__<name> (the highlight columns' rule, "gene_set" when
#   nothing is left; _2, _3 on clashes among the step's sets, named in its
#   order), TRUE on each row whose gene, as the mapping names genes, the set
#   lists; genes the dataset lacks are left out, with a warning. Only a set
#   written or replaced gets its column: a new one after the frame's columns,
#   an earlier apply's (replace) in place; a column of that name beside a set
#   no apply wrote is the dataset's own, never replaced (a warning says so).
#   A mapping that reads no genes has no var to mark, and one that reads the
#   raw matrix's genes (raw.var) reads a matrix an R object does not have:
#   R's readers present one matrix per modality, so no session saved on an
#   R object reads raw, and a session saved on an AnnData that does is
#   applied as its computed raw.var elements are (R/session-computed.R):
#   the sets stay in the record (a warning says why). A set the step no
#   longer holds has no row: its record and its column stay. The var columns
#   are planned with the rest and are not rows of the plan.
# - Colors go with the columns (R/round-trip.R .colors_state), where the
#   object keeps what an AnnData keeps in uns, under Scanpy's name
#   <column>_colors: a categorical field written or replaced with the colors
#   it is shown in (.apply_shown_colors): in the view in focus at the step,
#   the color the person or an agent gave a category (the colors value), else
#   the color it opens with -- its palette (a field made from highlight
#   pages: its pages' colors), else Cellucid's own category colors by
#   position (R/category-colors.R); any other column written with none; a
#   renamed column's carried along; merged levels keeping their first level's
#   color. A dataset column recolored in the view in focus (a factor; its
#   name after the apply's renames, its levels after its relabels) takes the
#   colors it is shown in (.apply_column_colors): the color the person or an
#   agent gave a category, else the color it opens with -- the colors held
#   for it (.apply_opening_palette), a merged level taking its first source
#   level's, else Cellucid's own by position -- one column-colors row each
#   (domain colors), in the colors value's order, before the colors row. The
#   colors row stays not-applied (every other color is how the data was
#   shown), its note saying so when a field's or a column's colors went with
#   its column (.apply_colors_note).
# - A column is named as the viewer shows it, in the rows and in the record: a
#   modality's own, <key>_<modality> in the object, is <modality>:<key>
#   (R/session-view.R .shown_columns), and stays its modality's when renamed.
# - obs['cellucid_original_position'] (R/priority.R) is never written,
#   renamed or replaced: a plan that would is refused before anything is
#   written, dry runs included (an object in a verified stored order is
#   refused before that).
# - What is checked, only what the chosen step needs: the dataset (cell
#   count, the data mapping's keys and gene count, the cell order by the
#   embedding the session names; never the dataset's id, which one dataset
#   has as many of as ways to open it) and the fields the chosen step's state
#   uses.
#
# The state values read here are the web app's (app/state/domains/README.md
# and each module's header), each checked against its closed key set. A value
# names cells by original position; a step's state knows the cells the viewer
# had open then: a cell outside them is unknown, NA, never "not selected".

# The closed key sets of the state values a session is applied from.
.session_domain_keys <- list(
  cells = c("open", "genes"),
  overlays = c("renamedFields", "renamedCategories", "deletedFields", "userFields"),
  # There once a field's categories were given an order.
  overlays_optional = "categoryOrders",
  renamed_field = c("source", "key", "name"),
  renamed_category = c("source", "field", "category", "name"),
  category_order = c("source", "field", "categories"),
  # What a named category of numbered groups (a Leiden's cluster 3), an order
  # of them, or a named column of a numbered table (a gene program), also
  # holds: the digest of the values it was numbered in. Cellucid leaves out
  # what names clusters that came out different where it opens; here a column
  # is applied with the values the session carries, or not at all.
  groups = "of",
  deleted_field = c("source", "key", "purged"),
  user_field = c("id", "source", "kind", "key", "deleted", "purged", "createdAt", "sourceField", "operation"),
  user_category = c("categories", "codes", "groups", "sourcePages", "overlapStrategy", "overlapLabel",
                    "intersectionLabels", "uncoveredLabel", "palette"),
  user_category_optional = "order",
  user_values = "values",
  column = c("cells", "values"),
  source_field = c("sourceKey", "sourceIndex", "kind"),
  highlights = c("active", "pages"),
  page = c("id", "name", "color", "groups"),
  group = c("id", "type", "label", "enabled", "cells"),
  # What a group that follows a gene also holds (a range of the gene, a
  # category of a column cut from it): for how many of the open cells the
  # viewer had read the gene when it last brought the group up to date.
  known = "known",
  field_ref = c("source", "key"),
  range = c("min", "max"),
  gene_sets = "sets",
  gene_set = c("name", "description", "genes"),
  expression = c("normalize", "log1p", "target"),
  expression_target = c("rule", "sum", "cells")
)
# The fixed target's total (the web app's EXPRESSION_TARGET_SUM).
.session_fixed_target_sum <- 10000
# The values the proteins and hashtags of a CITE-seq dataset are shown in: as
# stored, their centered log ratio within each cell, or the layer dsb's values
# are in.
.session_protein_values <- c("raw", "clr", "dsb")
.session_overlap_strategies <- c("first", "last", "overlap-label", "intersections")
.session_group_types <- c("annotation", "box", "category", "combined", "knn", "lasso", "proximity", "range")
# A categorical field's code types: each one's largest value marks a cell
# with no category.
.session_code_types <- c(Uint8Array = 255, Uint16Array = 65535, Uint32Array = 4294967295)


# The arguments cellucid_view() was given that choose what is shown.
.session_view_arguments <- function(extra) {
  if (length(extra) > 0L && (is.null(names(extra)) || any(!nzchar(names(extra))))) {
    .round_trip_refused("apply-option-type", "The arguments after the session must be named: the ones cellucid_view() was given.")
  }
  unknown <- setdiff(names(extra), .view_plan_arguments)
  if (length(unknown) > 0L) {
    .round_trip_refused("apply-option-type", "cellucid_apply_session() takes the arguments cellucid_view() was given (",
                        .format_value_list(.view_plan_arguments), "); not ", .format_value_list(unknown), ".")
  }
  extra
}

# --- Exact checks on the state values read --------------------------------------

.session_refuse <- function(code, label, ...) .round_trip_refused(code, "This session's ", label, " ", ...)

.session_record <- function(value, label) {
  if (!.is_json_object(value)) .session_refuse("apply-value-record", label, "must be a record.")
  value
}

.session_list <- function(value, label) {
  if (!.is_json_array(value)) .session_refuse("apply-value-list", label, "must be a list.")
  value
}

.session_keys <- function(value, expected, label, optional = character()) {
  .session_record(value, label)
  missing <- sort(setdiff(expected, names(value)), method = "radix")
  unknown <- sort(setdiff(names(value), c(expected, optional)), method = "radix")
  if (length(missing) > 0L || length(unknown) > 0L || anyDuplicated(names(value))) {
    details <- c(if (length(missing) > 0L) paste0("missing ", paste(missing, collapse = ", ")),
                 if (length(unknown) > 0L) paste0("unknown ", paste(unknown, collapse = ", ")))
    .session_refuse("apply-value-keys", label, "has other fields than this version reads (", paste(details, collapse = "; "), ").")
  }
  value
}

.session_whole_number <- function(value, label) {
  if (is.logical(value) || !.is_safe_integer(value) || value < 0) {
    .session_refuse("apply-value-whole-number", label, "must be a non-negative integer.")
  }
  value
}

.session_bool <- function(value, label) {
  if (!is.logical(value) || length(value) != 1L || is.na(value)) .session_refuse("apply-value-boolean", label, "must be true or false.")
  value
}

.session_text <- function(value, label) {
  if (!.is_text(value)) .session_refuse("apply-value-text", label, "must be a non-empty text.")
  value
}

.session_optional_text <- function(value, label) if (is.null(value)) NULL else .session_text(value, label)

.session_source <- function(value, label) {
  if (!.is_json_string(value) || !value %in% c("obs", "var")) .session_refuse("apply-value-choice", label, "must be \"obs\" or \"var\".")
  value
}

# The name of a field as its object has it (data/field-key.js
# validateFieldKey): no control or zero-width character; a ':' is allowed (ATAC
# peaks), and white space at an end is part of it, so the column is found under
# the name it has.
.session_field_key <- function(value, label) {
  key <- .session_text(value, label)
  points <- .code_points(key)
  for (rule in list(
    list(points <= 0x1F | (points >= 0x7F & points <= 0x9F), "control"),
    list(points %in% c(0x200B, 0x2060, 0xFEFF), "zero-width")
  )) {
    if (any(rule[[1L]])) {
      .session_refuse("apply-field-name-character",
                      label, "cannot contain the ", rule[[2L]], " character U+", sprintf("%04X", points[rule[[1L]]][[1L]]), ".")
    }
  }
  key
}

# A name given to a field in the viewer (validateNewFieldKey): no white space at
# either end.
.session_new_field_key <- function(value, label) {
  key <- .session_field_key(value, label)
  if (!.is_trimmed_text(key)) .session_refuse("apply-field-name-space", label, "cannot have leading or trailing whitespace.")
  key
}

# A category label: a string, finite number, or boolean (validateCategoryLabel).
.session_category_primitive <- function(value, label) {
  ok <- length(value) == 1L && !is.list(value) && !is.na(value) &&
    (is.character(value) || is.logical(value) || (is.numeric(value) && is.finite(value)))
  if (!ok) .session_refuse("apply-category-label", label, "must be a string, finite number, or boolean.")
  value
}

# A category label's identity as JavaScript tells labels apart: 1 and "1"
# differ, 1 and 1.0 do not.
.session_category_identity <- function(value) {
  if (is.logical(value)) return(paste0("boolean:", if (value) "true" else "false"))
  if (is.character(value)) return(paste0("string:", value))
  paste0("number:", .js_numbers(as.double(value)))
}

# A category label's text, which names it: a rename, a merge or a recolor
# names the category whose label reads the same, whatever type the column
# holds it as (the history model's x-categoryLabels): JavaScript's String()
# of the value.
.category_label <- function(value) {
  if (is.logical(value)) return(if (value) "true" else "false")
  if (is.numeric(value)) return(.js_numbers(value))
  value
}

# A category's label text as a name in a list: prefixed, since a label may be
# the empty text and a list names no item "".
.category_label_key <- function(value) paste0("label:", .category_label(value))

.session_category_list <- function(value, label) {
  items <- .session_list(value, label)
  if (length(items) == 0L) .session_refuse("apply-categories-empty", label, "must list at least one category.")
  identities <- character()
  for (index in seq_along(items)) {
    exact <- .session_category_primitive(items[[index]], paste0(label, "[", index - 1L, "]"))
    identity <- .session_category_identity(exact)
    if (identity %in% identities) .session_refuse("apply-value-twice", label, "lists the category ", .format_value(exact), " twice.")
    identities <- c(identities, identity)
  }
  items
}

# A typed array of one of `types` (JavaScript type names), as a plain vector.
.session_typed <- function(value, types, label) {
  type <- attr(value, "cellucid_array")
  if (is.null(type) || !type %in% types) .session_refuse("apply-value-array", label, "must be a ", paste(sort(types), collapse = " or "), ".")
  list(type = type, data = as.vector(value))
}

# Cells by original position: an ascending Uint32Array, each below `n`.
.session_cell_list <- function(value, n, label) {
  cells <- .session_typed(value, "Uint32Array", label)$data
  if (length(cells) > 1L && is.unsorted(cells, strictly = TRUE)) .session_refuse("apply-cells-ascending",
                                                                                 label, "must list cells strictly ascending.")
  if (length(cells) > 0L && cells[[length(cells)]] >= n) {
    .session_refuse("apply-cell-outside",
                    label, "names the cell ", format(cells[[length(cells)]], scientific = FALSE), ", and the dataset has ", n, ".")
  }
  cells
}

# --- The cells a step knows ---------------------------------------------------------

# The cells (ascending 0-based original positions) a step's state knows; NULL
# for every cell: the session's own subsample (the manifest's kept cells),
# intersected with the subsample the `cells` domain says was open at the
# step, chosen again by the subsampling specification (R/subsample.R).
# `column_of`: the obs column of the object the session calls by a name
# (.session_names()'s).
.session_known_cells <- function(saved_on, cells_value, view, n, step, column_of) {
  label <- paste0("cells value at step ", step)
  value <- .session_keys(cells_value, .session_domain_keys$cells, label)
  saved <- saved_on$kept
  if (is.null(value$open)) return(saved)
  open <- value$open
  if (!.is_json_object(open) || "nObs" %in% names(open)) {
    .session_refuse("apply-cells-form", label, "names its open cells in a form this version does not read.")
  }
  spec <- .validate_subsample_spec(c(open, list(nObs = n)), paste("Session", label))
  same <- function(a, b) {
    a <- a[setdiff(names(a), "nObs")]
    b <- b[setdiff(names(b), "nObs")]
    identical(a[order(names(a))], b[order(names(b))])
  }
  if (!is.null(saved_on) && same(spec, saved_on$spec)) return(saved)
  chosen <- tryCatch(
    as.double(switch(spec$method,
      uniform = cellucid_subsample_cells(n, n_cells = spec$k, method = "uniform", seed = spec$seed),
      blocks = cellucid_subsample_cells(n, n_cells = spec$k, method = "blocks", seed = spec$seed, block_size = spec$blockSize),
      stratified = {
        field <- column_of(spec$field) %||% spec$field
        if (!field %in% names(view$obs)) .round_trip_refused("apply-field-missing", "obs has no column '", field, "'")
        cellucid_subsample_cells(n, n_cells = spec$k, method = "stratified", seed = spec$seed, groupby = view$obs[[field]],
                                 allocation = spec$allocation, min_per_group = spec$minPerCategory)
      },
      spatial = {
        basis <- view$obsm[[spec$embedding]]
        if (is.null(basis)) .round_trip_refused("apply-field-missing", "obsm has no key '", spec$embedding, "'")
        cellucid_subsample_cells(n, n_cells = spec$k, method = "spatial", seed = spec$seed, basis = as.matrix(basis),
                                 columns = spec$columns + 1, grid_size = spec$gridSize)
      }
    )) - 1,
    error = function(error) {
      .round_trip_refused("apply-cells-chosen-again",
                          "The step ", step, " was taken on a ", spec$method, " subsample of ", spec$k, " of the ", n, " ",
                          .plural(n, "cell"), ", which cannot be chosen again on this object (", conditionMessage(error), "). ",
                          "Apply a step taken on other cells, or the object the session was saved on.")
    }
  )
  chosen <- sort(chosen, method = "radix")
  if (is.null(saved)) chosen else intersect(saved, chosen)
}

# The renames and deletions of a field-overlays value, checked.
.session_label_entries <- function(overlays) {
  keys <- .session_domain_keys
  fields <- .session_list(overlays$renamedFields, "field-overlays value renamedFields")
  seen <- character()
  renamed_fields <- list()
  for (at in seq_along(fields)) {
    label <- paste0("field-overlays value renamedFields[", at - 1L, "]")
    entry <- .session_keys(fields[[at]], keys$renamed_field, label, optional = keys$groups)
    out <- list(source = .session_source(entry$source, paste0(label, ".source")),
                key = .session_field_key(entry$key, paste0(label, ".key")),
                name = .session_new_field_key(entry$name, paste0(label, ".name")))
    identity <- paste(out$source, out$key, sep = "\r")
    if (identity %in% seen) .round_trip_refused("apply-value-twice",
                                                "This session's field-overlays value renames the ", out$source, " field '", out$key, "' twice.")
    seen <- c(seen, identity)
    renamed_fields[[length(renamed_fields) + 1L]] <- out
  }
  categories <- .session_list(overlays$renamedCategories, "field-overlays value renamedCategories")
  seen <- character()
  renamed_categories <- list()
  for (at in seq_along(categories)) {
    label <- paste0("field-overlays value renamedCategories[", at - 1L, "]")
    entry <- .session_keys(categories[[at]], keys$renamed_category, label, optional = keys$groups)
    out <- list(source = .session_source(entry$source, paste0(label, ".source")),
                field = .session_field_key(entry$field, paste0(label, ".field")),
                category = .session_category_primitive(entry$category, paste0(label, ".category")),
                name = .session_category_primitive(entry$name, paste0(label, ".name")))
    identity <- paste(out$source, out$field, .session_category_identity(out$category), sep = "\r")
    if (identity %in% seen) {
      .round_trip_refused("apply-value-twice",
                          "This session's field-overlays value renames the category ", .format_value(out$category), " of '", out$field, "' twice.")
    }
    seen <- c(seen, identity)
    renamed_categories[[length(renamed_categories) + 1L]] <- out
  }
  deleted <- .session_list(overlays$deletedFields, "field-overlays value deletedFields")
  deleted_fields <- lapply(seq_along(deleted), function(at) {
    label <- paste0("field-overlays value deletedFields[", at - 1L, "]")
    entry <- .session_keys(deleted[[at]], keys$deleted_field, label)
    list(source = .session_source(entry$source, paste0(label, ".source")),
         key = .session_field_key(entry$key, paste0(label, ".key")),
         purged = .session_bool(entry$purged, paste0(label, ".purged")))
  })
  list(renamed_fields = renamed_fields, renamed_categories = renamed_categories, orders = .session_category_orders(overlays),
       deleted_fields = deleted_fields)
}

# Each field whose categories were given an order, with them in it: the
# dataset's fields, then the person's own.
.session_category_orders <- function(overlays) {
  labels_of <- function(value, label) {
    listed <- .session_list(value, label)
    labels <- lapply(seq_along(listed), function(at) .session_category_primitive(listed[[at]], paste0(label, "[", at - 1L, "]")))
    if (anyDuplicated(vapply(labels, .session_category_identity, "")) > 0L) {
      .round_trip_refused("apply-value-twice", "This session's ", label, " lists a category twice.")
    }
    labels
  }
  given <- if (is.null(overlays$categoryOrders)) list() else .session_list(overlays$categoryOrders, "field-overlays value categoryOrders")
  orders <- list()
  seen <- character()
  for (at in seq_along(given)) {
    label <- paste0("field-overlays value categoryOrders[", at - 1L, "]")
    entry <- .session_keys(given[[at]], .session_domain_keys$category_order, label, optional = .session_domain_keys$groups)
    source <- .session_source(entry$source, paste0(label, ".source"))
    field <- .session_field_key(entry$field, paste0(label, ".field"))
    identity <- paste(source, field, sep = "\r")
    if (identity %in% seen) {
      .round_trip_refused("apply-value-twice", "This session's field-overlays value orders the categories of '", field, "' twice.")
    }
    seen <- c(seen, identity)
    orders[[length(orders) + 1L]] <- list(field = field, categories = labels_of(entry$categories, paste0(label, ".categories")))
  }
  own <- .session_list(overlays$userFields, "field-overlays value userFields")
  for (at in seq_along(own)) {
    item <- own[[at]]
    if (!"order" %in% names(item) || !identical(item$deleted, FALSE)) next
    label <- paste0("field-overlays value userFields[", at - 1L, "]")
    orders[[length(orders) + 1L]] <- list(field = .session_field_key(item$key, paste0(label, ".key")),
                                          categories = labels_of(item$order, paste0(label, ".order")))
  }
  orders
}

# A categorical column with its levels called `labels`, by place (merged
# where two read alike, in the place of the first), and for each level after
# the place (1-based) of the first level before it was made from (its colors
# follow it).
.renamed_factor <- function(values, labels) {
  levels(values) <- labels
  list(values = values, sources = match(levels(values), labels))
}

# A text column with each of its values (`from`) called `to`, by place, all at
# once. A logical column with a label renamed is text: the others as the
# viewer names them ("false", "true").
.renamed_text <- function(values, from, to) {
  text <- if (is.logical(values)) ifelse(values, "true", "false") else values
  to[match(text, from)]
}

# The colors (R/round-trip.R .colors_state) the object's columns hold once
# its relabeled columns' values are replaced and its columns renamed:
# `sources` gives, for each relabeled factor, each level's first level
# before; a text column has none.
.relabel_colors <- function(data, replaced, renamed, sources) {
  colors <- .colors_state(data)
  table <- .object_cell_table(data)
  for (column in names(replaced)) {
    from <- sources[[column]]
    if (is.null(from)) {
      colors$put(column, NULL)
      next
    }
    before <- length(levels(table[[column]]))
    if (length(from) == before) next
    held <- .text_colors(colors$held(column))
    colors$put(column, if (is.null(held) || length(held) < before) NULL else held[from])
  }
  moved <- lapply(names(renamed), function(old) .text_colors(colors$held(old)))
  for (old in names(renamed)) colors$put(old, NULL)
  for (at in seq_along(renamed)) colors$put(renamed[[at]], moved[[at]])
  colors
}

# The object with its relabeled columns' values replaced and its columns
# renamed in place (all at once: two columns may swap names), their colors
# following them (.relabel_colors), and each dataset column the session
# recolored (`recolor`, by its name after the renames: .apply_column_colors)
# given the colors it is shown in.
.object_with_relabels <- function(data, replaced, renamed, sources, recolor) {
  if (length(replaced) == 0L && length(renamed) == 0L && length(recolor) == 0L) return(data)
  colors <- .relabel_colors(data, replaced, renamed, sources)
  for (name in names(recolor)) colors$put(name, recolor[[name]])
  write <- function(table) {
    for (column in names(replaced)) table[[column]] <- replaced[[column]]
    original <- names(table)
    columns <- original
    for (old in names(renamed)) columns[original == old] <- renamed[[old]]
    names(table) <- columns
    table
  }
  identities <- if ("active_ident" %in% names(renamed)) renamed[["active_ident"]] else "active_ident"
  .with_colors(.object_with_cell_table(data, write, identities), colors)
}

# The keys of the records that may name a column, as a function of the column:
# the dataset's and its modality's, those of the uns elements the apply brings
# (`brought`) among them.
.naming_keys <- function(data, columns, brought = list()) {
  records <- .modality_records(data)
  held <- .object_uns_keys(data)
  function(column) {
    of <- columns$modality(column)
    kept <- Filter(function(key) is.null(records[[key]]) || identical(records[[key]]$modality, of), held)
    result <- Filter(function(entry) is.null(entry$element$modality) || identical(entry$element$modality, of), brought)
    c(vapply(kept, function(key) records[[key]]$key %||% key, ""), vapply(result, function(entry) entry$element$key, ""))
  }
}

# A labels plan (.apply_plan_labels, over `columns`) by the names the object
# holds the columns under: list(replaced, sources, rename).
.labels_held <- function(labels, columns) {
  held <- function(names) vapply(names, columns$held, "", USE.NAMES = FALSE)
  by_held <- function(values) stats::setNames(values, held(names(values)))
  list(replaced = by_held(labels$replaced), sources = by_held(labels$sources), rename = by_held(stats::setNames(held(labels$rename), names(labels$rename))))
}

# --- User-defined fields --------------------------------------------------------------

# A per-cell column {cells, values}: its cells (NULL: every cell), its values
# and their type.
.session_column_part <- function(value, types, n, label) {
  column <- .session_keys(value, .session_domain_keys$column, label)
  cells <- if (is.null(column$cells)) NULL else .session_cell_list(column$cells, n, paste0(label, ".cells"))
  values <- .session_typed(column$values, types, paste0(label, ".values"))
  expected <- if (is.null(cells)) n else length(cells)
  held <- length(values$data)
  if (held != expected) {
    .session_refuse("object-column-length", label, "holds ", held, " ", .plural(held, "value"), " for ",
                    if (is.null(cells)) "every one of the dataset's" else "its", " ", expected, " ", .plural(expected, "cell"), ".")
  }
  list(cells = cells, values = values$data, type = values$type)
}

.session_source_field <- function(value, label) {
  record <- .session_record(value, label)
  if (!"sourceKey" %in% names(record) || length(setdiff(names(record), .session_domain_keys$source_field)) > 0L) {
    .session_refuse("apply-value-keys", label, "must name sourceKey, and may name sourceIndex and kind only.")
  }
  out <- list(sourceKey = .session_text(record$sourceKey, paste0(label, ".sourceKey")))
  if ("sourceIndex" %in% names(record)) {
    out$sourceIndex <- .session_whole_number(record$sourceIndex, paste0(label, ".sourceIndex"))
  }
  if ("kind" %in% names(record)) out$kind <- .session_text(record$kind, paste0(label, ".kind"))
  out
}

# Why a copy of a numeric field is not applied (cellucid-python's words): the dataset has no column of the name it
# copies; the object has no such gene, or has it at another place; the session reads its genes in no matrix the object
# has; the object holds something else than numbers under the name.
.copy_absent_note <- function(key) {
  paste0("It copies \"", key, "\", which is no column of the dataset here, and the session holds no numbers of it.")
}
.copy_gene_note <- function(key) paste0("It copies the gene \"", key, "\", which this object does not have where the session has it.")
.copy_unread_note <- function(key) paste0("It copies the gene \"", key, "\", and this object has no matrix the session reads genes in.")
.copy_not_numbers_note <- function(key) paste0("It copies \"", key, "\", which holds no numbers in this object.")

# The values of a copy that holds none, or why they are not to be had (a
# text): those of the dataset's column or gene it names, by the dataset's
# name of it. A column of the cells, or of an obsm element named by the obsm
# column name rule (X_pca[3]), is found by its key alone, as the viewer finds
# it (its sourceIndex is its place in the viewer's list of the cells' fields
# -- continuous columns first, then categorical ones, obsm columns, computed
# ones -- which no object holds, and is not compared), one an earlier apply
# renamed by its name now; never a field of the person's own, nor one a
# result of the step made (.is_computed_field()), which may have the same
# name: a copy of those holds its own values. A gene is named the way the
# session's mapping names it, at the place the session has it (which of two
# rows of one name is the second goes by their order), and read from the
# matrix the view reads.
.copied_values <- function(context, source, source_field) {
  key <- source_field$sourceKey
  view <- context$view
  if (identical(source, "obs")) {
    held <- context$names$held(key)
    if (.is_computed_field(context$decided, held)) return(.copy_absent_note(key))
    unread <- context$names$unread_note(key)
    if (!is.null(unread)) return(unread)
    name <- context$names$column_of(key) %||% held
    index <- which(names(view$obs) == name)
    named <- if (length(index) == 0L) .parse_obsm_column_key(name, .obsm_entries_of(view$obsm, view$column_names))
    if (is.null(named) && length(index) != 1L) return(.copy_absent_note(key))
    values <- if (is.null(named)) view$obs[[index]] else .obsm_column_values(view$obsm, named, view$column_names)
  } else {
    if (is.null(context$mapping$expression)) return(.copy_unread_note(key))
    index <- which(.session_gene_names(view, context$mapping) == key)
    feature <- if (length(index) == 0L) .session_feature(view, key)
    # A protein shown beside the genes (prot:CD3) is read from its own modality, whose list its index is no place in.
    if (!is.null(feature)) return(.continuous_values(.float32_values(.session_gene_values(feature$view, feature$mapping, feature$index))))
    if (length(index) != 1L || (source_field$sourceIndex %||% (index - 1L)) != index - 1L) return(.copy_gene_note(key))
    values <- .float32_values(.session_gene_values(view, context$mapping, index))
  }
  if (!is.numeric(values) || is.factor(values)) return(.copy_not_numbers_note(key))
  .continuous_values(values)
}

# A copy's values as the viewer holds the field it copies
# (data/continuous-values.js): an integer column -- R's integers, stored as
# <i4, wider than the 16 bits float32 holds every integer of -- exactly;
# numbers of any other kind (a double column, stored as <f8; a reduction,
# stored as float32) rounded to float32. cellucid-python's continuous_type().
.continuous_values <- function(values) {
  if (is.integer(values)) as.double(values) else .float32_values(values)
}

# Numbers rounded to float32, as a Float32Array holds them, NA (no value)
# kept apart from NaN.
.float32_values <- function(values) {
  out <- .as_float32(values)
  out[is.na(values) & !is.nan(values)] <- NA_real_
  out
}

# A column with every cell outside `known` (ascending 0-based positions;
# NULL: every cell) missing.
.without_unknown <- function(values, known, n) {
  if (is.null(known)) return(values)
  unknown <- rep(TRUE, n)
  unknown[known + 1] <- FALSE
  values[unknown] <- NA
  values
}

# Values over `cells` (0-based, NULL for every cell) placed among all `n`
# cells, NA elsewhere.
.placed_values <- function(values, cells, n) {
  if (is.null(cells)) return(values)
  out <- rep(NA_real_, n)
  out[cells + 1] <- values
  out
}

# What made a field. A cut's rule, its own ("cut") or the one a later edit of
# its categories keeps, says for how many of the open cells the viewer had
# read the gene cut (`of_gene`), and nothing of a numeric column.
.session_operation <- function(value, of_gene, label) {
  if (is.null(value)) return(invisible(NULL))
  record <- .session_record(value, label)
  if (!identical(.session_text(record$type, paste0(label, ".type")), "cut")) {
    if (!"cut" %in% names(record)) return(invisible(NULL))
    label <- paste0(label, ".cut")
    record <- .session_record(record[["cut"]], label)
  }
  if (of_gene) {
    .session_whole_number(record[["known"]], paste0(label, ".known"))
  } else if ("known" %in% names(record)) {
    .session_refuse("apply-value-keys", label, "holds known, which only a cut of a gene does.")
  }
  invisible(NULL)
}

.session_group_metadata <- function(group, label) {
  keys <- .session_domain_keys
  type <- group$type
  if (!.is_json_string(type) || !type %in% .session_group_types) {
    .session_refuse("apply-value-choice", paste0(label, ".type"), "is not a highlight tool this version reads.")
  }
  of_gene <- identical(type, "range") && is.list(group$field) && identical(group$field$source, "var")
  expected <- c(keys$group, if (identical(type, "category")) c("field", "category"), if (identical(type, "range")) c("field", "range"),
                if (of_gene) keys$known)
  .session_keys(group, expected, label, optional = if (identical(type, "category")) keys$known else character())
  if ("known" %in% names(group)) .session_whole_number(group$known, paste0(label, ".known"))
  metadata <- list(label = .session_text(group$label, paste0(label, ".label")), type = type,
                   enabled = .session_bool(group$enabled, paste0(label, ".enabled")))
  if (type %in% c("category", "range")) {
    field <- .session_keys(group$field, keys$field_ref, paste0(label, ".field"),
                           optional = if (identical(type, "category")) keys$groups)
    metadata$field <- list(source = .session_source(field$source, paste0(label, ".field.source")),
                           key = .session_field_key(field$key, paste0(label, ".field.key")))
  }
  if (identical(type, "category")) metadata$category <- .session_category_primitive(group$category, paste0(label, ".category"))
  if (identical(type, "range")) {
    bounds <- .session_keys(group$range, keys$range, paste0(label, ".range"))
    for (bound in c("min", "max")) {
      if (is.logical(bounds[[bound]]) || !.is_finite_number(bounds[[bound]])) {
        .session_refuse("apply-value-number", paste0(label, ".range.", bound), "must be a finite number.")
      }
    }
    if (bounds$min > bounds$max) .session_refuse("apply-range-reversed", paste0(label, ".range"), "has its min above its max.")
    metadata$range <- list(min = bounds$min, max = bounds$max)
  }
  metadata
}

# --- The words a plan uses (the same as cellucid-python's) --------------------------

.apply_presentation_note <- "Presentation: not applied to the object."
.apply_colors_note <- paste0(
  "The colors of the user fields written and of the dataset columns recolored go with their columns ",
  "(uns['<column>_colors']); every other color is how the data was shown: not applied to the object."
)
.apply_not_categorical_colors_note <- function(column) {
  paste0("The obs column \"", column, "\" is not categorical; Scanpy keeps colors for a categorical column only.")
}
.apply_missing_categories_note <- function(column, labels) {
  paste0("Not written: the ", .plural(length(labels), "color"), " of ", paste0("\"", labels, "\"", collapse = ", "),
         ", which the obs column \"", column, "\" does not have.")
}
.apply_gene_name_note <- "A gene's display name is recorded, never applied to the object."
.apply_gene_category_note <- "A gene has no categories."
.apply_order_note <- "The order categories are listed in is recorded, never applied to the object: its colors and records are read by its own."
.apply_deletion_note <- "A deletion is recorded, never applied to the object: the column stays."
.apply_deleted_note <- "Deleted in the session."
.apply_purged_note <- "Deleted for good in the session: it holds no values."
.apply_absent_note <- function(column) paste0("The object has no obs column \"", column, "\".")
.apply_taken_note <- function(column) paste0("The object already has an obs column \"", column, "\" that Cellucid did not write; it is never replaced.")
.apply_numbers_note <- function(column) paste0("The obs column \"", column, "\" holds numbers, not categories.")
.apply_no_category_note <- function(column, category) paste0("The obs column \"", column, "\" has no category \"", .category_label(category), "\".")
.apply_owned_note <- function(name, step) paste0("An earlier apply (step ", step, ") wrote \"", name, "\" with other values; overwrite replaces it.")
.apply_taken_set_note <- function(name) paste0("The object already has a gene set \"", name, "\" that no session wrote; it is never replaced.")
.apply_steps_only <- paste0(
  "This session was shared as its steps only, without the values they leave behind, so it cannot be applied to an object; ",
  "replay it in Cellucid on its dataset instead."
)
.apply_data_domains <- c("cells", "computed", "field-overlays", "gene-sets", "highlights")
# The data domains every session's state holds a value of (a session from
# before computations holds none of "computed": nothing was computed).
.apply_required_domains <- c("cells", "field-overlays", "gene-sets", "highlights")

# The expression values a step's state holds (its "expression" value), as the
# provenance records them (the history model's ExpressionValues):
# list(normalize, log1p, target, proteins), the target list(rule, sum, cells)
# -- the fixed 10,000 with no cells, or a median above 0 taken over a whole
# number of cells from 1 --, the proteins' values "raw" (a value that names none),
# "clr" or "dsb", or NULL when the session holds none. Recorded so a
# notebook knows what the person looked at the genes in; never applied (the
# object's values stay as stored).
.apply_expression_values <- function(value, step) {
  if (is.null(value)) return(NULL)
  label <- paste0("expression value at step ", step)
  .session_keys(value, .session_domain_keys$expression, label, optional = "proteins")
  proteins <- if ("proteins" %in% names(value)) value$proteins else .session_protein_values[[1L]]
  if (!any(vapply(.session_protein_values, identical, NA, proteins))) {
    .session_refuse("apply-expression-proteins", paste0(label, "'s proteins"), paste0("must be ", paste0("\"", .session_protein_values, "\"", collapse = " or "), "."))
  }
  list(normalize = .session_bool(value$normalize, paste0(label, "'s normalize")),
       log1p = .session_bool(value$log1p, paste0(label, "'s log1p")),
       target = .apply_expression_target(value$target, paste0(label, "'s target")),
       proteins = proteins)
}

# An expression value's target, checked: the fixed one, or a median.
.apply_expression_target <- function(value, label) {
  .session_keys(value, .session_domain_keys$expression_target, label)
  rule <- value$rule
  total <- value$sum
  cells <- value$cells
  number <- is.numeric(total) && length(total) == 1L && is.finite(total)
  if (identical(rule, "fixed")) {
    if (!number || total != .session_fixed_target_sum || !is.null(cells)) {
      .session_refuse("apply-expression-target", label, "is fixed: a sum of 10,000 and no cells.")
    }
  } else if (identical(rule, "median")) {
    if (!number) .session_refuse("apply-value-number", paste0(label, "'s sum"), "must be a finite number.")
    if (total <= 0) .session_refuse("apply-expression-target", paste0(label, "'s sum"), "must be above 0.")
    if (!is.numeric(cells) || length(cells) != 1L || !is.finite(cells) || cells != round(cells) || cells < 1) {
      .session_refuse("apply-expression-target", paste0(label, "'s cells"), "must be a whole number from 1.")
    }
  } else {
    .session_refuse("apply-expression-target", paste0(label, "'s rule"), "must be \"fixed\" or \"median\".")
  }
  list(rule = rule, sum = total, cells = cells)
}

.apply_row <- function(kind, domain, name, status, column = NA_character_, from = character(), cells = NA_integer_, note = NA_character_) {
  list(kind = kind, domain = domain, name = name, column = column, from = from, cells = cells, status = status, note = note)
}

# --- Choosing the step ---------------------------------------------------------------

# The history, branch and step an apply takes: the step asked for (on the
# branch asked for, when both are), a branch's tip, or the history's head on
# its active branch.
.apply_choose <- function(session, history, branch, step) {
  found <- cellucid_history(session, history)
  if (!is.null(step)) {
    chosen <- cellucid_step(found, step)
    if (is.null(branch)) return(list(history = found, branch = chosen$branch, step = chosen))
    on <- cellucid_branch(found, branch)
    path <- vapply(.history_path(found, on$tip), function(item) item$id, "")
    if (!chosen$id %in% path) {
      .round_trip_refused("history-step-off-branch",
                          "Step ", chosen$id, " is not on the branch \"", on$name, "\" (its path runs from the root to step ", on$tip,
                          "); it was made on \"", cellucid_branch(found, chosen$branch)$name, "\".")
    }
    return(list(history = found, branch = on$id, step = chosen))
  }
  if (!is.null(branch)) {
    on <- cellucid_branch(found, branch)
    return(list(history = found, branch = on$id, step = cellucid_step(found, on$tip)))
  }
  list(history = found, branch = found$active_branch, step = cellucid_step(found, found$head_id))
}

# --- The dataset the session was saved on --------------------------------------------

# The digests of the cells (data/cell-order-digest.js) are made in C
# (src/cell_digest.c): four words a cell, its original position first.

# The cell-order digest of some cells' stored embedding values: each cell's
# original position and its float32 values on up to three axes (an axis the
# embedding does not have is the zero word).
.apply_cell_order_digest <- function(values, positions = NULL) {
  values <- as.matrix(values)
  if (ncol(values) < 1L || ncol(values) > 3L) {
    .round_trip_refused("apply-order-digest-columns", "A cell-order digest is taken over 1, 2 or 3 columns.")
  }
  storage.mode(values) <- "double"
  .native_cell_digest(values, positions, values = TRUE)
}

# The cell-order digest of some cells' obs names, as stored (the names basis:
# a session saved while the data mapping enabled no embedding the file
# stores): each cell's original position and its name's hash (nameHash).
.apply_cell_order_name_digest <- function(names, positions = NULL) {
  .native_cell_digest(as.matrix(.native_name_hashes(as.character(names))), positions, values = FALSE)
}

# The digest of the names of an axis's genes in their order
# (data/anndata/var-axes.js, geneOrderDigest): what tells whether values kept
# a gene are of the genes an object has at those places. Names are taken as
# R's objects write them (HLA_A as HLA-A) and without what makes a repeated one
# unique (-1, .1).
.gene_order_digest <- function(names) {
  .apply_cell_order_name_digest(sub("([-.][0-9]+)+$", "", gsub("[_|]", "-", as.character(names))))
}

# The digest of an obs column over some cells, one value a cell
# (data/field-digest.js), read as `kind`: as a "category", the label each cell
# carries (the hash of its text; a cell with none has a word of its own),
# whatever the order of the categories; as "continuous", each value as
# float32, as the cell-order digest of one column. NULL for a column that is
# not of that kind.
.apply_field_digest <- function(values, kind, positions = NULL) {
  labels <- .apply_labels_of(values)
  if (identical(kind, "continuous")) return(if (is.null(labels)) .apply_cell_order_digest(as.double(values), positions))
  if (is.null(labels)) labels <- unique(values[!is.na(values)])
  codes <- match(if (is.factor(values)) as.character(values) else values, labels)
  hashes <- c(.native_name_hashes(vapply(as.list(labels), .category_label, "", USE.NAMES = FALSE)), 0)
  absent <- is.na(codes)
  codes[absent] <- length(hashes)
  .native_cell_digest(cbind(hashes[codes], as.double(absent)), positions, values = FALSE)
}

# The obs columns in which the object's cells carry other values than the
# session's did when it was saved (fieldsWithOtherValues), by the name the
# object shows each under (`columns`, .shown_columns()). A column an earlier
# apply renamed categories of holds the session's names now, and is not
# compared; nor is one of values the viewer reads as neither labels nor
# numbers here (a date).
.apply_other_values <- function(saved, columns, column_of, applied, kept) {
  relabeled <- unlist(lapply(applied, function(record) {
    lapply(record$renamed, function(entry) if (identical(entry$kind, "category")) entry$column)
  }))
  other <- character()
  for (entry in saved) {
    name <- column_of(entry$key)
    if (is.null(name) || name %in% relabeled) next
    values <- columns$table[[name]]
    if (is.null(.apply_labels_of(values)) && (is.object(values) || !is.numeric(values))) next
    if (!is.null(kept)) values <- values[kept + 1]
    if (!identical(.apply_field_digest(values, entry$kind, kept), entry$digest)) other <- c(other, name)
  }
  other
}

# What an apply says of .apply_other_values(), in the words Python and R both use.
.apply_other_values_words <- function(columns) {
  one <- length(columns) == 1L
  paste0("The obs ", .plural(length(columns), "column"), " ", paste0("\"", columns, "\"", collapse = ", "), if (one) " holds" else " hold",
         " other values here than when the session was saved. Highlights, fields and results made from ", if (one) "it" else "them",
         " are applied as they were saved.")
}

# The cell-order digest the session names, over the cells it was saved on: of
# the embedding it names, or of the cells' obs names when it names none (the
# names basis). A mismatch means the rows are other cells (or in another
# order), so every cell position the session holds would name the wrong cell;
# an object without that embedding cannot be compared, so it is refused too.
.apply_check_cell_order <- function(fingerprint, view, kept) {
  order <- fingerprint$cellOrder
  if (is.null(order$embedding)) {
    names <- if (is.null(kept)) view$cells else view$cells[kept + 1]
    digest <- .apply_cell_order_name_digest(names, kept)
    if (!identical(digest, order$digest)) {
      .round_trip_refused("apply-other-cell-order",
                          "This object's cells are not the cells the session was saved on, in the same order: the cell-order digest ",
                          "of its cell names is ", digest, ", and the session's is ", order$digest, ". Its cells are in another order, ",
                          "or its cell names differ from the file's (make.unique() renames them): put the cells in their original ",
                          "order and their names back, or apply the session to the object as read.")
    }
    return(invisible())
  }
  key <- order$embedding$key
  columns <- as.integer(unlist(order$embedding$columns))
  values <- if (is.null(view$obsm[[key]])) NULL else as.matrix(view$obsm[[key]])
  if (is.null(values) || max(columns) >= ncol(values)) {
    .round_trip_refused("apply-cell-order-missing",
                        "This object's cells cannot be confirmed to be the cells the session was saved on: the session tells them by obsm['",
                        key, "'] (columns ", paste(columns, collapse = ", "), "), which this object does not have. Put that embedding back ",
                        "as the file has it, or apply the session to the object it was saved on.")
  }
  rows <- if (is.null(kept)) values[, columns + 1L, drop = FALSE] else values[kept + 1, columns + 1L, drop = FALSE]
  digest <- .apply_cell_order_digest(rows, kept)
  if (!identical(digest, order$digest)) {
    .round_trip_refused("apply-other-cell-order",
                        "This object's cells are not the cells the session was saved on, in the same order: the cell-order digest of obsm['",
                        key, "'] (columns ", paste(columns, collapse = ", "), ") is ", digest, ", and the session's is ", order$digest,
                        ". Put the cells in their original order, or apply the session to the object it was saved on.")
  }
}

# The dataset fields a step's state uses (collectRequiredFields): every obs
# column and gene a view colors by or filters on, or a highlight group is
# bound to; fields the session made itself are not listed: a computed
# column, and a column of an obsm element a computation made (X_diffmap[1],
# by the obsm column name rule, R/obsm-fields.R).
.apply_required_fields <- function(state) {
  obs <- character()
  var <- character()
  add <- function(ref) {
    if (!.is_json_object(ref) || !.is_json_string(ref$key)) return()
    if (identical(ref$source, "obs")) obs <<- c(obs, ref$key)
    if (identical(ref$source, "var")) var <<- c(var, ref$key)
  }
  for (domain in c("filters", "colors")) for (view in state[[domain]]$views) for (entry in view) add(entry$field)
  for (ref in state[["active-field"]]$views) add(ref)
  # A highlight group names its field by key, the fields a person made among them.
  named <- function(ref) if (.is_json_object(ref)) paste0(ref$source, "\u0001", ref$key) else character()
  own <- vapply(state[["field-overlays"]]$userFields, named, "")
  for (page in state$highlights$pages) for (group in page$groups) if (!any(named(group$field) %in% own)) add(group$field)
  # A column a computation made is the session's own, as a field the person made is.
  obs <- setdiff(obs, .computed_obs_keys(state$computed))
  computed_obsm <- .computed_obsm_entries(state$computed)
  obs <- obs[!vapply(obs, function(key) !is.null(.parse_obsm_column_key(key, computed_obsm)), logical(1L))]
  order <- function(keys) {
    keys <- unique(keys)
    keys[.utf16_order(keys)]
  }
  list(obs = order(obs), var = order(var))
}

# A field the state uses is held when the object's obs has it, by its name or
# by the one earlier applies gave it (`place_of`, .session_names()'s), or when
# it names a column of one of the object's obsm elements by the obsm column
# name rule (R/obsm-fields.R). A gene is one the data mapping names, or a
# feature of another modality by both names (prot:CD3).
.apply_require_fields <- function(view, requires, mapping, step, place_of) {
  missing_obs <- setdiff(requires$obs, names(view$obs))
  missing_obs <- missing_obs[vapply(missing_obs, function(key) .name_unread(place_of(key)), TRUE)]
  entries <- .obsm_entries_of(view$obsm, view$column_names)
  missing_obs <- missing_obs[vapply(missing_obs, function(key) is.null(.parse_obsm_column_key(key, entries)), logical(1L))]
  missing_var <- if (length(requires$var) > 0L) setdiff(requires$var, .session_gene_names(view, mapping)) else character()
  missing_var <- missing_var[vapply(missing_var, function(key) is.null(.session_feature(view, key)), logical(1L))]
  if (length(missing_obs) == 0L && length(missing_var) == 0L) return(invisible(NULL))
  quote <- function(keys) paste0("'", keys, "'", collapse = ", ")
  parts <- c(
    if (length(missing_obs) > 0L) paste0("the obs column", if (length(missing_obs) > 1L) "s", " ", quote(missing_obs)),
    if (length(missing_var) > 0L) paste0("the gene", if (length(missing_var) > 1L) "s", " ", quote(missing_var))
  )
  .round_trip_refused("apply-field-missing",
                      "The state at step ", step, " uses ", paste(parts, collapse = " and "), ", which this dataset does not have.")
}

# --- What earlier applies wrote --------------------------------------------------------

cellucid_history_applied <- function(data) .applied_records(data, "history_applied", "Provenance", .provenance_json)

# An apply's record as the model checks it: the keys R's lists drop with a
# NULL put back.
.provenance_json <- function(entry) {
  if (!is.list(entry)) return(entry)
  if (is.list(entry[["renamed"]])) {
    entry[["renamed"]] <- lapply(entry[["renamed"]], function(renamed) {
      if (is.list(renamed)) renamed["column"] <- list(renamed[["column"]])
      renamed
    })
  }
  for (key in c("session_sha256", "expression", "session")) entry[key] <- list(entry[[key]])
  entry
}

.apply_same_column <- function(existing, planned) {
  strip <- function(values) {
    attributes(values) <- attributes(values)[intersect(names(attributes(values)), c("levels", "class"))]
    values
  }
  identical(strip(existing), strip(planned))
}

# --- Labels ------------------------------------------------------------------------------

.apply_labels_of <- function(values) {
  if (is.factor(values)) return(levels(values))
  if (is.character(values)) return(unique(values[!is.na(values)]))
  # A logical column's categories are false and true, as the viewer reads it.
  if (is.logical(values)) return(c(FALSE, TRUE)[c(FALSE, TRUE) %in% values])
  NULL
}

# The renames and deletions of a field-overlays value as rows against the
# object's cell columns (`columns`, .shown_columns), each name read as
# R/session-names.R says (`session`, .session_names()): a rename of what an
# earlier apply renamed is of what it is called now, and a name the person took
# back since is given back. `uns`: of a column, the keys of the records, the
# object's and the step's results', that may name its categories
# (.unheld_key_note()). `of_tables`: the keys of renamedFields that are columns
# of the computed tables, planned with those (R/session-tables.R).
#
# The order a field's categories are listed in is a row of its own, recorded and never applied.
#
# list(rows, rename, replaced, relabeled, sources, renamed): the plan's rows,
# in their order; the columns renamed (old name naming the new one); by their
# name before any rename, the columns rebuilt with renamed categories, what
# the categories of each are called after, by their places before (none where
# two become one), and each level's first level before; and the renames the
# apply records.
.apply_plan_labels <- function(overlays, columns, session, uns, of_tables = character()) {
  entries <- .session_label_entries(overlays)
  entries$renamed_fields <- Filter(function(entry) !identical(entry$source, "obs") || !entry$key %in% of_tables, entries$renamed_fields)
  table <- columns$table
  present <- session$present
  rows <- list()
  rename <- stats::setNames(character(), character())
  renamed <- list()
  add <- function(...) rows[[length(rows) + 1L]] <<- .apply_row(...)
  # Why a name of the history's reads as no column of the object.
  unread <- function(key) session$unread_note(key) %||% .apply_absent_note(key)
  # The row of a planned column name, the history's own name of it `key`; none where another says the same.
  column_row <- function(planned, key) {
    name <- planned$name
    if (identical(planned$status, "write")) {
      before <- present[[planned$place]]
      rename[[before]] <<- name
      renamed[[length(renamed) + 1L]] <<- list(kind = "column", column = NULL, from = before, to = name)
      add("column-renamed", "field-overlays", name, "write", from = before, note = .renamed_column_note())
    } else if (identical(planned$status, "unchanged")) {
      add("column-renamed", "field-overlays", name, "unchanged", from = key)
    } else if (!identical(planned$status, "said")) {
      add("column-renamed", "field-overlays", name, "not-applied", from = key,
          note = if (identical(planned$status, "taken")) .apply_taken_note(name) else unread(key))
    }
  }

  # Columns: every applicable rename at once (two swapped names apply).
  asked <- Filter(function(entry) identical(entry$source, "obs") && !identical(entry$name, entry$key) && !session$held(entry$key) %in% session$unapplied,
                  entries$renamed_fields)
  asked_keys <- vapply(asked, function(entry) entry$key, "")
  asked_names <- vapply(asked, function(entry) columns$called(entry$key, session$column_of(entry$key) %||% entry$key, entry$name), "")
  planned_names <- .plan_names(present, session$columns, list(from = vapply(asked_keys, session$held, "", USE.NAMES = FALSE), to = asked_names),
                               merges = FALSE, on_line = function(apply, place) session$on_line(apply, present[[place]]))
  for (entry in entries$renamed_fields) {
    key <- entry$key
    if (identical(entry$source, "var")) {
      add("column-renamed", "field-overlays", entry$name, "not-applied", from = key, note = .apply_gene_name_note)
    } else if (identical(entry$name, key)) {
      next
    } else if (session$held(key) %in% session$unapplied) {
      add("column-renamed", "field-overlays", entry$name, "not-applied", from = key, note = unread(key))
    } else {
      column_row(planned_names$entries[[match(key, asked_keys)]], key)
    }
  }
  for (planned in planned_names$back) column_row(planned, present[[planned$place]])

  # Categories, in the column each is in once the columns are renamed: what the step makes of those of each column of
  # the object, by its name there (NULL where it holds numbers).
  relabeling <- new.env(parent = emptyenv())
  category_fields <- vapply(entries$renamed_categories, function(entry) {
    (if (identical(entry$source, "obs")) session$column_of(entry$field)) %||% NA_character_
  }, "")
  relabeling_of <- function(before) {
    if (exists(before, envir = relabeling, inherits = FALSE)) return(relabeling[[before]])
    now <- .computed_category_labels(table[[before]])
    of <- NULL
    if (!is.null(now)) {
      at <- which(category_fields == before)
      renames <- list(from = vapply(entries$renamed_categories[at], function(entry) .category_label(entry$category), ""),
                      to = vapply(entries$renamed_categories[at], function(entry) .category_label(entry$name), ""))
      read <- session$categories(before, now, renames$from)
      plan <- .plan_names(now, read, renames, merges = TRUE, on_line = function(apply, place) session$on_line(apply, before))
      of <- list(before = before, after = if (before %in% names(rename)) rename[[before]] else before, values = table[[before]], now = now, at = at, read = read, plan = plan)
    }
    assign(before, of, envir = relabeling)
    of
  }
  # The row of a planned category name, the history's own name of it `category`; none where another says the same.
  # `shared`: another rename of the step takes the name too.
  category_row <- function(of, planned, category, shared) {
    status <- planned$status
    name <- planned$name
    joined <- name %in% of$plan$joined
    merged <- if (identical(status, "write")) joined else {
      shared || identical(status, "unchanged") && (joined || any(lengths(.names_called(of$read, planned$place)) > 1L))
    }
    kind <- if (merged) "categories-merged" else "categories-renamed"
    if (identical(status, "write")) {
      from <- of$now[[planned$place]]
      shown <- if (is.logical(of$values)) ifelse(of$values, "true", "false") else as.character(of$values)
      # As a record of scanpy's that keeps a group's name as a key is named after it (R/groupings.R).
      key <- if (length(of$plan$joined) > 0L) name else .portable_names(of$plan$after)[[planned$place]]
      add(kind, "field-overlays", name, "write", column = of$after, from = from, cells = sum(!is.na(of$values) & shown == from),
          note = if (identical(key, enc2utf8(name))) NA_character_ else .unheld_key_note(name, key, uns(of$before)))
    } else if (identical(status, "unchanged")) {
      add(kind, "field-overlays", name, "unchanged", column = of$after, from = category)
    } else if (!identical(status, "said")) {
      note <- switch(status,
        absent = .apply_no_category_note(of$after, category),
        several = .several_categories_note(of$after, category, of$now[planned$among]),
        together = .categories_together_note(of$after, planned$held),
        taken = .taken_category_note(of$after, category, name)
      )
      add(kind, "field-overlays", name, "not-applied", column = of$after, from = category, note = note)
    }
  }
  for (index in seq_along(entries$renamed_categories)) {
    entry <- entries$renamed_categories[[index]]
    category <- .category_label(entry$category)
    name <- .category_label(entry$name)
    before <- category_fields[[index]]
    if (identical(entry$source, "var")) {
      add("categories-renamed", "field-overlays", name, "not-applied", column = entry$field, from = category, note = .apply_gene_category_note)
      next
    }
    if (is.na(before)) {
      add("categories-renamed", "field-overlays", name, "not-applied", column = entry$field, from = category, note = unread(entry$field))
      next
    }
    of <- relabeling_of(before)
    if (is.null(of)) {
      after <- if (before %in% names(rename)) rename[[before]] else before
      add("categories-renamed", "field-overlays", name, "not-applied", column = after, from = category, note = .apply_numbers_note(after))
      next
    }
    shared <- sum(vapply(entries$renamed_categories[of$at], function(other) identical(.category_label(other$name), name), TRUE)) > 1L
    category_row(of, of$plan$entries[[match(index, of$at)]], category, shared)
  }
  for (before in present) {
    of <- if (before %in% session$relabeled) relabeling_of(before) else if (exists(before, envir = relabeling, inherits = FALSE)) relabeling[[before]]
    for (planned in of$plan$back) category_row(of, planned, of$now[[planned$place]], FALSE)
  }

  replaced <- list()
  sources <- list()
  relabeled <- list()
  for (before in unique(c(category_fields[!is.na(category_fields)], intersect(present, session$relabeled)))) {
    of <- relabeling[[before]]
    if (is.null(of) || identical(of$plan$after, of$now)) next
    after <- of$plan$after
    # The renames of one apply are made at once; one that others are made one with is listed too, as itself.
    for (at in which(after != of$now | of$now %in% of$plan$joined)) {
      renamed[[length(renamed) + 1L]] <- list(kind = "category", column = of$after, from = of$now[[at]], to = after[[at]])
    }
    relabeled[[before]] <- if (anyDuplicated(after) == 0L) after else character()
    if (is.factor(of$values)) {
      renamed_factor <- .renamed_factor(of$values, after)
      replaced[[before]] <- renamed_factor$values
      sources[[before]] <- renamed_factor$sources
    } else {
      replaced[[before]] <- .renamed_text(of$values, of$now, after)
    }
  }
  for (entry in entries$orders) {
    add("categories-ordered", "field-overlays", entry$field, "not-applied",
        from = vapply(entry$categories, .category_label, ""), note = .apply_order_note)
  }
  for (entry in entries$deleted_fields) add("field-deleted", "field-overlays", entry$key, "not-applied", note = .apply_deletion_note)
  list(rows = rows, rename = rename, replaced = replaced, relabeled = relabeled, sources = sources, renamed = renamed)
}

# The name each field of the person's own a field-overlays value holds has at its step, by the field's id.
.apply_field_keys <- function(overlays) {
  entries <- Filter(function(entry) is.list(entry) && .is_json_string(entry$id) && .is_json_string(entry$key), overlays$userFields)
  stats::setNames(vapply(entries, function(entry) entry$key, ""), vapply(entries, function(entry) entry$id, ""))
}

# The object's cellucid record (`record`) with each obs column `rename`
# renames (old name naming the new one) named by its new name in the records
# that name obs columns, so they name each column as the object holds it: the
# launch defaults' obsKeys (each in its place), each totalCounts record's
# field (an AnnData's one, a MuData's by modality), and the columns
# outlierQuantiles$fields and pulled keep a record of (each under its new
# name, its value as it is). The apply writes computed with the new names;
# history_applied is the log of each apply, what it wrote and what it renamed,
# kept as written. A record that names no renamed column is left as it is.
.apply_rename_column_records <- function(record, rename) {
  if (length(rename) == 0L) return(record)
  named <- function(name) .is_json_string(name) && name %in% names(rename)
  new_name <- function(name) if (named(name)) rename[[name]] else name
  by_column <- function(value) {
    if (!is.list(value) && !is.atomic(value) || is.null(names(value)) || !any(names(value) %in% names(rename))) return(value)
    names(value) <- vapply(names(value), new_name, "", USE.NAMES = FALSE)
    value
  }
  with_field <- function(value) {
    if (!is.list(value) || !named(value[["field"]])) return(value)
    value[["field"]] <- rename[[value[["field"]]]]
    value
  }
  defaults <- record[["defaults"]]
  keys <- if (is.list(defaults)) defaults[["obsKeys"]]
  texts <- unlist(keys)
  if (is.character(texts) && any(texts %in% names(rename))) {
    renamed <- vapply(texts, new_name, "", USE.NAMES = FALSE)
    defaults[["obsKeys"]] <- if (is.list(keys)) as.list(renamed) else renamed
    record[["defaults"]] <- defaults
  }
  quantiles <- record[["outlierQuantiles"]]
  if (is.list(quantiles) && !is.null(quantiles[["fields"]])) {
    quantiles[["fields"]] <- by_column(quantiles[["fields"]])
    record[["outlierQuantiles"]] <- quantiles
  }
  if (!is.null(record[["pulled"]])) record[["pulled"]] <- by_column(record[["pulled"]])
  totals <- record[["totalCounts"]]
  if (is.list(totals)) {
    # An AnnData's list(field, over), or a MuData's such record by modality.
    record[["totalCounts"]] <- if (!is.null(totals[["field"]])) with_field(totals) else {
      totals[] <- lapply(totals, with_field)
      totals
    }
  }
  record
}

# --- User-defined fields and highlights as candidate columns -----------------------------

# The colors a step shows (cellucid-python's anndata_session/_colors.py, by
# the same rule). The colors value (app/state/domains/colors.js) holds, per
# view (live first, then kept views), the fields whose colors differ from
# their opening colors; a categorical field's entry lists each category
# recolored ({category, color} by label). The views value names the view in
# focus (focus, its position; 0 is the live view). `colors` and `views` are
# the step's values (NULL when the session holds none: nothing recolored, the
# live view in focus).
#
# Each field the view in focus recolors categories of, in the value's order:
# list(source, key (NULL for a user field), user (its id, NULL for a dataset
# field), recolored: each category's label text, as a name
# (.category_label_key), to its "#rrggbb", labels: each such name to the
# category's label text).
.apply_focused_entries <- function(colors, views) {
  if (is.null(colors)) return(list())
  record <- .session_record(colors, "colors value")
  per_view <- .session_list(record[["views"]], "colors value views")
  focus <- 0
  if (!is.null(views)) {
    shown <- .session_record(views, "views value")
    focus <- shown[["focus"]]
    if (is.logical(focus) || !is.numeric(focus) || length(focus) != 1L || is.na(focus) || focus < 0 || focus != floor(focus)) {
      .session_refuse("copy-views-focus", "views value focus", "must be a non-negative whole number.")
    }
  }
  if (focus >= length(per_view)) {
    .session_refuse("copy-colors-focus-outside",
                    "colors value", "holds ", length(per_view), " ", .plural(length(per_view), "view"), ", and the view in focus is view ", focus, ".")
  }
  entries <- .session_list(per_view[[focus + 1]], paste0("colors value views[", focus, "]"))
  out <- list()
  for (position in seq_along(entries)) {
    label <- paste0("colors value views[", focus, "][", position - 1L, "]")
    entry <- .session_record(entries[[position]], label)
    field <- .session_record(entry[["field"]], paste0(label, ".field"))
    source <- .session_source(field[["source"]], paste0(label, ".field.source"))
    user <- field[["user"]]
    key <- field[["key"]]
    if (!is.null(user)) {
      if (!.is_text(user)) .session_refuse("copy-colors-field-unnamed", paste0(label, ".field.user"), "must be a non-empty text.")
    } else if (!.is_text(key)) {
      .session_refuse("copy-colors-field-unnamed", paste0(label, ".field.key"), "must be a non-empty text.")
    }
    if (!"colors" %in% names(entry)) next
    recolored <- list()
    labels <- character()
    pairs <- .session_list(entry[["colors"]], paste0(label, ".colors"))
    for (index in seq_along(pairs)) {
      at <- paste0(label, ".colors[", index - 1L, "]")
      pair <- .session_record(pairs[[index]], at)
      if (!setequal(names(pair), c("category", "color")) || length(pair) != 2L) .session_refuse("apply-value-keys",
                                                                                                at, "must name category and color only.")
      category <- .session_category_primitive(pair[["category"]], paste0(at, ".category"))
      color <- pair[["color"]]
      if (!.is_json_string(color) || !grepl("^#[0-9a-f]{6}$", color)) .session_refuse("copy-colors-value",
                                                                                      paste0(at, ".color"), "must be one #rrggbb color.")
      identity <- .category_label_key(category)
      recolored[[identity]] <- color
      labels[[identity]] <- .category_label(category)
    }
    out[[length(out) + 1L]] <- list(source = source, key = if (is.null(user)) key else NULL, user = user,
                                    recolored = recolored, labels = labels)
  }
  out
}

# The categories of user fields recolored in the view in focus, by
# "<source>\u0001<field id>": each category's label key to its "#rrggbb".
.apply_focused_recolors <- function(colors, views) {
  out <- list()
  for (entry in .apply_focused_entries(colors, views)) {
    if (!is.null(entry$user)) out[[paste0(entry$source, "\u0001", entry$user)]] <- entry$recolored
  }
  out
}

# The categories of the dataset's obs columns recolored in the view in focus,
# by the column's key as the dataset names it (a column renamed in the
# session keeps its key), in the value's order: each an entry of
# .apply_focused_entries. A gene's colors (a color map, a range) are never
# categories: not here.
.apply_focused_column_recolors <- function(colors, views) {
  out <- list()
  for (entry in .apply_focused_entries(colors, views)) {
    if (is.null(entry$user) && identical(entry$source, "obs") && length(entry$recolored) > 0L) out[[entry$key]] <- entry
  }
  out
}

# The colors a categorical user field's categories are shown in, one
# "#rrggbb" a category in its order: the view in focus's recolors, else its
# palette, else Cellucid's own colors by position.
.apply_shown_colors <- function(categories, palette, recolored) {
  opening <- if (is.null(palette)) .default_category_colors(length(categories)) else palette
  vapply(seq_along(categories), function(index) {
    given <- recolored[[.category_label_key(categories[[index]])]]
    if (is.null(given)) opening[[index]] else given
  }, "")
}

# A file's color as the viewer draws it: "#rrggbb" in lowercase (#rgb
# widened, the alpha of #rrggbbaa dropped).
.apply_drawn_color <- function(text) {
  digits <- substring(text, 2L)
  digits <- ifelse(nchar(digits) == 3L, gsub("(.)", "\\1\\1", digits), substring(digits, 1L, 6L))
  .lower(paste0("#", digits))
}

# The colors the `count` categories (factor levels) of a dataset column open
# with in the viewer from the colors held for it (`held`, its
# <column>_colors): the first `count`, as drawn, when there are that many and
# each is a hex color (R/dataset-plan.R .hex_file_color; palettes.js
# scanpyCategoryPalette); NULL otherwise, and the column opens in Cellucid's
# own colors by position.
.apply_opening_palette <- function(held, count) {
  colors <- .text_colors(held)
  if (is.null(colors) || count == 0L || length(colors) < count) return(NULL)
  first <- colors[seq_len(count)]
  if (!all(grepl(.hex_file_color, first))) return(NULL)
  .apply_drawn_color(first)
}

# Each dataset column the view in focus recolored categories of
# (.apply_focused_column_recolors, by the key the dataset names it), written
# with the colors it is shown in: each level, in the column's order once the
# apply's labels are applied, takes the color the person or an agent gave it,
# else the color it opens with -- the colors held for the column
# (.apply_opening_palette; a level merged by the apply takes its first source
# level's), else Cellucid's own colors by position. A row (column-colors,
# domain colors, in the colors value's order) is write when those differ
# from the colors the column holds after the apply's other changes,
# unchanged when they are the same, not-applied (with the reason) for a
# column the object lacks, a computed column of the session the apply does not
# write, a column that is not a factor (Scanpy
# keeps colors for a categorical column only), or one with none of the
# categories recolored. `columns`: the object's (.shown_columns), and `labels`
# the plan over them; `recolor`: the colors to write, by the column's name
# after the apply's renames. `column_of`: the column the object holds that the
# session calls so (.session_column_of); `unread_note`: why it is none, where
# its earlier names say it (.session_names()'s).
.apply_column_colors <- function(recolored, columns, labels, column_of, unread_note) {
  table <- columns$table
  held <- .labels_held(labels, columns)
  would_hold <- .relabel_colors(columns$data, held$replaced, held$rename, held$sources)
  rows <- list()
  recolor <- list()
  row <- function(name, status, note = NA_character_) .apply_row("column-colors", "colors", name, status, note = note)
  for (key in names(recolored)) {
    given <- recolored[[key]]
    why <- unread_note(key)
    before <- if (is.null(why)) column_of(key)
    if (is.null(before)) {
      rows[[length(rows) + 1L]] <- row(key, "not-applied", why %||% .apply_absent_note(key))
      next
    }
    after <- if (before %in% names(labels$rename)) labels$rename[[before]] else before
    values <- table[[before]]
    if (!is.factor(values)) {
      rows[[length(rows) + 1L]] <- row(after, "not-applied", .apply_not_categorical_colors_note(after))
      next
    }
    count <- nlevels(values)
    relabeled <- labels$replaced[[before]]
    categories <- if (is.null(relabeled)) levels(values) else levels(relabeled)
    sources <- if (is.null(labels$sources[[before]])) seq_len(count) else labels$sources[[before]]
    opening <- .apply_opening_palette(.object_uns(columns$data, .colors_key(columns$held(before))), count)
    if (is.null(opening)) opening <- .default_category_colors(count)
    identities <- vapply(categories, .category_label_key, "", USE.NAMES = FALSE)
    shown <- vapply(seq_along(categories), function(at) {
      color <- given$recolored[[identities[[at]]]]
      if (is.null(color)) opening[[sources[[at]]]] else color
    }, "")
    asked <- names(given$recolored)
    missing <- unname(given$labels[asked[!asked %in% identities]])
    note <- if (length(missing) > 0L) .apply_missing_categories_note(after, missing) else NA_character_
    if (length(missing) == length(asked)) {
      rows[[length(rows) + 1L]] <- row(after, "not-applied", note)
      next
    }
    if (identical(.text_colors(would_hold$held(columns$held(after))), shown)) {
      rows[[length(rows) + 1L]] <- row(after, "unchanged", note)
      next
    }
    recolor[[after]] <- shown
    rows[[length(rows) + 1L]] <- row(after, "write", note)
  }
  list(rows = rows, recolor = recolor)
}

# One candidate column per user-defined field the state holds, every field
# checked before any is built: its values (NULL when the session does not
# apply it: a field deleted or purged in it), the cells it labels.
.apply_user_fields <- function(context, fields) {
  keys <- .session_domain_keys
  n <- context$n
  ids <- character()
  out <- list()
  fields <- .session_list(fields, "field-overlays value userFields")
  for (position in seq_along(fields)) {
    label <- paste0("field-overlays value userFields[", position - 1L, "]")
    record <- .session_record(fields[[position]], label)
    kind <- record$kind
    if (!.is_json_string(kind) || !kind %in% c("category", "continuous")) .session_refuse("apply-value-choice",
                                                                                          paste0(label, ".kind"), "must be \"category\" or \"continuous\".")
    purged <- .session_bool(record$purged, paste0(label, ".purged"))
    copy_of <- identical(kind, "continuous") && !is.null(record$sourceField)
    own_categories <- !purged && identical(kind, "category")
    expected <- if (purged || copy_of) keys$user_field else if (own_categories) c(keys$user_field, keys$user_category) else c(keys$user_field, keys$user_values)
    field <- .session_keys(record, expected, label, if (own_categories) keys$user_category_optional else character())
    id <- .session_text(field$id, paste0(label, ".id"))
    if (id %in% ids) .round_trip_refused("apply-value-twice", "This session's field-overlays value holds the user field '", id, "' twice.")
    ids <- c(ids, id)
    source <- .session_source(field$source, paste0(label, ".source"))
    key <- .session_new_field_key(field$key, paste0(label, ".key"))
    deleted <- .session_bool(field$deleted, paste0(label, ".deleted"))
    if (purged && !deleted) .session_refuse("apply-purged-not-deleted", label, "is purged and not deleted.")
    created <- field$createdAt
    if (!is.null(created) && (is.logical(created) || !.is_finite_number(created) || created < 0)) {
      .session_refuse("apply-value-number", paste0(label, ".createdAt"), "must be a finite non-negative number or null.")
    }
    source_field <- if (is.null(field$sourceField)) NULL else .session_source_field(field$sourceField, paste0(label, ".sourceField"))
    .session_operation(field$operation, identical(source_field$kind, "gene-expression"), paste0(label, ".operation"))
    metadata <- list(kind = kind, field_id = id, key = key, source = source, deleted = deleted, source_field = source_field)
    what <- paste0("The user field '", key, "' (", id, ")")
    unapplied <- function(note) list(kind = "user-field", name = key, values = NULL, cells = NA_integer_, note = note, metadata = metadata)
    if (purged) {
      out[[length(out) + 1L]] <- unapplied(.apply_purged_note)
      next
    }
    colors <- NULL
    if (identical(kind, "category")) {
      categories <- .session_category_list(field$categories, paste0(label, ".categories"))
      # A digest of the cells of each category and of the cells of none: what
      # the viewer tells an out-of-date result by. Nothing of it is applied.
      groups <- .session_list(field$groups, paste0(label, ".groups"))
      if (length(groups) != length(categories) + 1L || !all(vapply(groups, .is_json_string, logical(1L)))) {
        .session_refuse("apply-value-list", paste0(label, ".groups"), "must be one text a category and one more.")
      }
      .session_list(field$sourcePages, paste0(label, ".sourcePages"))
      if (!.is_json_string(field$overlapStrategy) || !field$overlapStrategy %in% .session_overlap_strategies) {
        .session_refuse("apply-value-choice", paste0(label, ".overlapStrategy"), "is not one this version reads.")
      }
      .session_optional_text(field$overlapLabel, paste0(label, ".overlapLabel"))
      if (!is.null(field$intersectionLabels)) .session_record(field$intersectionLabels, paste0(label, ".intersectionLabels"))
      .session_optional_text(field$uncoveredLabel, paste0(label, ".uncoveredLabel"))
      # The colors its categories open with in the viewer (a field made from
      # highlight pages: its pages' colors), or null; written with the view
      # in focus's recolors (.apply_shown_colors).
      palette <- field$palette
      if (!is.null(palette) && (!is.list(palette) || length(palette) != length(categories) ||
        !all(vapply(palette, function(color) .is_json_string(color) && grepl("^#[0-9a-f]{6}$", color), logical(1L))))) {
        .session_refuse("apply-value-color", paste0(label, ".palette"), "must be null or one #rrggbb color a category.")
      }
      colors <- .apply_shown_colors(categories, if (is.null(palette)) NULL else vapply(palette, identity, ""),
                                    context$recolors[[paste0(source, "\u0001", id)]])
      part <- .session_column_part(field$codes, names(.session_code_types), n, paste0(label, ".codes"))
      missing <- .session_code_types[[part$type]]
      if (length(categories) > missing) .session_refuse("apply-code-type-small",
                                                        label, "has more categories than its code type (", part$type, ") can name.")
      invalid <- which(part$values >= length(categories) & part$values != missing)
      if (length(invalid) > 0L) {
        count <- length(categories)
        .session_refuse("object-column-code",
                        paste0(label, ".codes"), "holds the code ", format(part$values[[invalid[[1L]]]], scientific = FALSE),
                        ", and the field has ", count, " ", .plural(count, "category", "categories"), ".")
      }
      labels <- vapply(categories, .category_label, "")
      if (anyDuplicated(labels)) .round_trip_refused("apply-category-same-label",
                                                     what, " has categories that read as the same label in R: ", .format_value_list(unique(labels[duplicated(labels)])), ".")
      if (deleted) {
        out[[length(out) + 1L]] <- unapplied(.apply_deleted_note)
        next
      }
      codes <- as.double(part$values)
      codes[codes == missing] <- NA
      values <- factor(labels[.placed_values(codes, part$cells, n) + 1], levels = labels)
    } else if (copy_of) {
      if (deleted) {
        out[[length(out) + 1L]] <- unapplied(.apply_deleted_note)
        next
      }
      # Read once every field is checked, below.
      values <- NULL
    } else {
      part <- .session_column_part(field$values, c("Float32Array", "Float64Array"), n, paste0(label, ".values"))
      if (any(is.infinite(part$values))) .session_refuse("apply-value-infinite",
                                                         paste0(label, ".values"), "holds an infinity; a field holds finite values or NaN.")
      if (deleted) {
        out[[length(out) + 1L]] <- unapplied(.apply_deleted_note)
        next
      }
      numbers <- part$values
      numbers[is.nan(numbers)] <- NA
      values <- .placed_values(numbers, part$cells, n)
    }
    out[[length(out) + 1L]] <- list(kind = "user-field", name = key, values = values, cells = NA_integer_,
                                    note = NA_character_, metadata = metadata, colors = colors)
  }
  for (at in seq_along(out)) {
    each <- out[[at]]
    if (!is.na(each$note)) next
    values <- each$values %||% .copied_values(context, each$metadata$source, each$metadata$source_field)
    if (is.character(values)) {
      out[[at]]$note <- values
      next
    }
    out[[at]]$values <- .without_unknown(values, context$known, n)
    out[[at]]$cells <- as.integer(sum(!is.na(out[[at]]$values)))
  }
  out
}

# A name as part of a column name: each run of characters other than ASCII
# letters and digits one underscore, none at either end; `id` when nothing
# is left.
.apply_column_part <- function(text, id) {
  part <- gsub("^_+|_+$", "", gsub("[^A-Za-z0-9]+", "_", text, perl = TRUE))
  if (nzchar(part)) part else id
}

# A highlight group's column: cellucid_highlight__<page>__<group>, the one
# name every writer gives it (the history model's x-highlightColumns, the web
# app's highlightColumn); a pull may start it with another prefix
# (highlight_prefix).
.highlight_column <- function(page_name, page_id, label, group_id, prefix = "cellucid_highlight__") {
  paste0(prefix, .apply_column_part(page_name, page_id), "__", .apply_column_part(label, group_id))
}

.apply_unique_column <- function(name, taken) {
  candidate <- name
  number <- 2L
  while (candidate %in% taken) {
    candidate <- paste0(name, "_", number)
    number <- number + 1L
  }
  candidate
}

# One candidate TRUE/FALSE column per highlight group of every page, checked
# whole before any is built: cellucid_highlight__<page>__<group>, TRUE for its
# cells, NA for every cell the step does not know.
.apply_highlights <- function(context, value) {
  keys <- .session_domain_keys
  highlights <- .session_keys(value, keys$highlights, "highlights value")
  pages <- .session_list(highlights$pages, "highlights value pages")
  page_ids <- character()
  group_ids <- character()
  taken <- character()
  out <- list()
  for (page_index in seq_along(pages)) {
    page_label <- paste0("highlights value pages[", page_index - 1L, "]")
    page <- .session_keys(pages[[page_index]], keys$page, page_label)
    page_id <- .session_text(page$id, paste0(page_label, ".id"))
    if (page_id %in% page_ids) .round_trip_refused("apply-value-twice", "This session's highlights value holds the page '", page_id, "' twice.")
    page_ids <- c(page_ids, page_id)
    page_name <- .session_text(page$name, paste0(page_label, ".name"))
    color <- .session_text(page$color, paste0(page_label, ".color"))
    if (!grepl("^#[0-9A-Fa-f]{6}$", color)) .session_refuse("apply-value-color", paste0(page_label, ".color"), "must be a six-digit hex color.")
    groups <- .session_list(page$groups, paste0(page_label, ".groups"))
    for (group_index in seq_along(groups)) {
      group_label <- paste0(page_label, ".groups[", group_index - 1L, "]")
      group <- .session_record(groups[[group_index]], group_label)
      metadata <- .session_group_metadata(group, group_label)
      group_id <- .session_text(group$id, paste0(group_label, ".id"))
      if (group_id %in% group_ids) .round_trip_refused("apply-value-twice", "This session's highlights value holds the group '", group_id, "' twice.")
      group_ids <- c(group_ids, group_id)
      cells <- .session_cell_list(group$cells, context$n, paste0(group_label, ".cells"))
      name <- .apply_unique_column(.highlight_column(page_name, page_id, metadata$label, group_id), taken)
      taken <- c(taken, name)
      values <- .membership_column(cells, context$known, context$n)
      out[[length(out) + 1L]] <- list(
        kind = "highlight", name = name, values = values, cells = as.integer(sum(values, na.rm = TRUE)), note = NA_character_,
        metadata = c(list(kind = "highlight", group_id = group_id, page_id = page_id, page_name = page_name), metadata)
      )
    }
  }
  active <- highlights$active
  if (!is.null(active) && !(.is_json_string(active) && active %in% page_ids)) {
    .round_trip_refused("highlights-shown-page",
                        "This session's highlights value shows the page ", .format_value(active), ", which it does not hold.")
  }
  out
}

# The gene sets of a gene-sets value: list(name, description, genes) each.
.apply_read_gene_sets <- function(value) {
  record <- .session_keys(value, .session_domain_keys$gene_sets, "gene-sets value")
  sets <- .session_list(record$sets, "gene-sets value sets")
  lapply(seq_along(sets), function(index) {
    label <- paste0("gene-sets value sets[", index - 1L, "]")
    entry <- .session_keys(sets[[index]], .session_domain_keys$gene_set, label)
    name <- .session_text(entry$name, paste0(label, ".name"))
    if (!.is_json_string(entry$description)) .session_refuse("apply-value-text", paste0(label, ".description"), "must be a text.")
    genes <- .session_list(entry$genes, paste0(label, ".genes"))
    genes <- vapply(seq_along(genes), function(at) .session_text(genes[[at]], paste0(label, ".genes[", at - 1L, "]")), "")
    list(name = name, description = entry$description, genes = genes)
  })
}

# The gene sets the state holds: a row each, and the entries to write
# (cellucid$gene_sets, as cellucid_pull() keeps them; origin "session").
.apply_gene_sets <- function(sets, data, session, overwrite) {
  current <- .object_record(data)$gene_sets %||% list()
  rows <- list()
  writes <- list()
  for (entry in sets) {
    name <- entry$name
    genes <- entry$genes
    written <- list(genes = genes, description = entry$description, origin = "session", pulled_from = basename(session$path), id = name)
    held <- current[[name]]
    if (is.null(held)) {
      writes[[name]] <- written
      rows[[length(rows) + 1L]] <- .apply_row("gene-set", "gene-sets", name, "write")
      next
    }
    same <- is.list(held) && identical(as.character(unlist(held$genes)), genes) && identical(held$description, entry$description)
    owned <- is.list(held) && identical(held$origin, "session")
    if (same) {
      rows[[length(rows) + 1L]] <- .apply_row("gene-set", "gene-sets", name, "unchanged")
    } else if (!owned) {
      rows[[length(rows) + 1L]] <- .apply_row("gene-set", "gene-sets", name, "not-applied", note = .apply_taken_set_note(name))
    } else if (overwrite) {
      writes[[name]] <- written
      rows[[length(rows) + 1L]] <- .apply_row("gene-set", "gene-sets", name, "replace", note = "Written by an earlier apply; replaced.")
    } else {
      rows[[length(rows) + 1L]] <- .apply_row("gene-set", "gene-sets", name, "not-applied",
                                              note = paste0("An earlier apply wrote the gene set \"", name, "\" with other genes; overwrite replaces it."))
    }
  }
  list(rows = rows, writes = writes)
}

# --- Gene sets as feature-metadata columns ----------------------------------------------

.apply_gene_set_prefix <- "cellucid_gene_set__"
# Why the gene sets an apply writes have no columns, by what the step's data
# mapping reads (cellucid-python's and the web app's words where they have
# the case).
.apply_gene_sets_kept <- "The gene sets are kept in the 'cellucid' record's gene_sets only: "
.apply_gene_sets_record_only <- paste0(.apply_gene_sets_kept, "the data mapping reads no expression matrix, so they have no var columns.")
.apply_gene_sets_no_raw <- paste0(
  .apply_gene_sets_kept, "the data mapping reads the raw matrix's genes (raw.var), which an R object does not have; ",
  "apply the session to the AnnData it was made on."
)
.apply_gene_sets_given_matrix <- paste0(
  .apply_gene_sets_kept, "the data mapping reads the gene_expression given beside the object, whose genes have no feature ",
  "metadata in it."
)
.apply_gene_sets_of_table <- function(table) {
  paste0(.apply_gene_sets_kept, "the data mapping reads the proteins this object keeps as '", table, "', which holds values for cells alone.")
}
.apply_gene_sets_no_modality <- function(modality) {
  paste0(.apply_gene_sets_kept, "the data mapping reads the modality '", modality, "', which this object does not have.")
}
.apply_own_var_column_note <- function(name, column) {
  paste0("The gene set \"", name, "\" has no var column: the var column \"", column, "\" is the dataset's own.")
}
.apply_missing_genes_note <- function(name, missing) {
  count <- length(missing)
  paste0("The gene set \"", name, "\" names ", count, " ", .plural(count, "gene"), " the dataset does not have (",
         paste(utils::head(missing, 3L), collapse = ", "), if (count > 3L) ", \u2026", "), left out of its var column.")
}

# Each gene set's column, by gene-set name: cellucid_gene_set__<name> (the
# highlight columns' rule; "gene_set" when nothing of the name is left), _2,
# _3 on clashes, given to every set of the step in its order, so a set's
# column is the same whichever of them an apply writes (the web app's
# geneSetColumns).
.apply_gene_set_column_names <- function(sets) {
  taken <- character()
  out <- character()
  for (entry in sets) {
    column <- .apply_unique_column(paste0(.apply_gene_set_prefix, .apply_column_part(entry$name, "gene_set")), taken)
    taken <- c(taken, column)
    out[[entry$name]] <- column
  }
  out
}

# The feature metadata of the gene axis the step's data mapping reads, as
# the part of the object that holds it: `where` is "none" (a data frame of
# cells has no feature axis), "elsewhere" with the `note` that says why the
# sets have no columns (the mapping reads no genes; the raw matrix's, which
# an R object does not have; a matrix given beside the object; a modality
# the object does not have), "seurat" (the assay of that name:
# meta.features, an Assay5's meta.data), "main" (rowData of the experiment)
# or "altexp" (rowData of altExp(x, name)). The modality is the mapping's
# (.session_modality): a Seurat assay, or the main experiment (its
# mainExpName, else "main") or an altExp of a SingleCellExperiment, by name;
# one feature space is the only one. `genes` names each of the frame's rows
# as the mapping names genes (NA for a row the view does not show);
# `columns` are the frame's own columns.
.apply_feature_frame <- function(data, view, mapping, extra) {
  if (identical(.object_kind(data), "data.frame")) return(list(where = "none"))
  expression <- mapping$expression
  if (is.null(expression)) return(list(where = "elsewhere", note = .apply_gene_sets_record_only))
  if (identical(.matrix_ref(expression)$slot, "raw")) return(list(where = "elsewhere", note = .apply_gene_sets_no_raw))
  if (!is.null(extra$gene_expression)) return(list(where = "elsewhere", note = .apply_gene_sets_given_matrix))
  if (!is.null(view$modality_names) && !isTRUE(mapping[["modality"]] %in% view$modality_names)) {
    return(list(where = "elsewhere", note = .apply_gene_sets_no_modality(mapping[["modality"]])))
  }
  modality <- .session_modality(view, mapping)
  table <- view$tables[[mapping[["modality"]] %||% ""]]
  if (!is.null(table)) return(list(where = "elsewhere", note = .apply_gene_sets_of_table(table)))
  frame <- .object_feature_frame(data, modality$name %||% modality$source)
  genes <- .session_all_gene_names(view, mapping)
  # A Seurat view's rows are the assay's matrix rows; the frame's, every
  # feature of the assay. An experiment's view holds its rows in their order.
  if (identical(frame$where, "seurat")) genes <- genes[match(frame$rows, .modality_gene_names(modality))]
  list(where = frame$where, name = frame$name, columns = frame$columns, genes = genes)
}

# The column of each gene set the plan writes or replaces, and why any has
# none (warned when the plan is written).
.apply_gene_set_columns <- function(sets, gene_sets, frame) {
  out <- list(columns = list(), notes = character())
  if (length(gene_sets$writes) == 0L || identical(frame$where, "none")) return(out)
  if (identical(frame$where, "elsewhere")) {
    out$notes <- frame$note
    return(out)
  }
  column_of <- .apply_gene_set_column_names(sets)
  status_of <- vapply(gene_sets$rows, function(row) row$status, "")
  names(status_of) <- vapply(gene_sets$rows, function(row) row$name, "")
  for (name in names(gene_sets$writes)) {
    column <- column_of[[name]]
    if (column %in% frame$columns && !identical(status_of[[name]], "replace")) {
      out$notes <- c(out$notes, .apply_own_var_column_note(name, column))
      next
    }
    genes <- gene_sets$writes[[name]]$genes
    missing <- genes[!genes %in% frame$genes]
    if (length(missing) > 0L) out$notes <- c(out$notes, .apply_missing_genes_note(name, missing))
    out$columns[[length(out$columns) + 1L]] <- list(name = column, values = !is.na(frame$genes) & frame$genes %in% genes)
  }
  out
}

# The object with each gene-set column written to the feature metadata of
# `frame`: a column of its name replaced in place, a new one after the
# frame's columns.
.object_with_feature_columns <- function(data, frame, columns) {
  if (length(columns) == 0L) return(data)
  write <- function(table) {
    for (column in columns) table[[column$name]] <- column$values
    table
  }
  switch(frame$where,
    seurat = {
      assay <- data[[frame$name]]
      rows <- rownames(assay)
      # SeuratObject's own accessor, for an Assay and an Assay5 alike: its
      # values are placed by feature name.
      for (column in columns) assay[[column$name]] <- stats::setNames(column$values, rows)
      data[[frame$name]] <- assay
      data
    },
    main = {
      SummarizedExperiment::rowData(data) <- write(SummarizedExperiment::rowData(data))
      data
    },
    altexp = {
      experiment <- SingleCellExperiment::altExp(data, frame$name)
      SummarizedExperiment::rowData(experiment) <- write(SummarizedExperiment::rowData(experiment))
      SingleCellExperiment::altExp(data, frame$name) <- experiment
      data
    }
  )
}

# --- The plan --------------------------------------------------------------------------

.apply_original_position_message <- paste0(
  "obs['", .original_position_column, "'] holds each row's original position in a file stored in priority order, ",
  "so an apply never writes, renames or replaces it."
)

.apply_rows_frame <- function(rows) {
  data.frame(
    kind = vapply(rows, function(row) row$kind, ""),
    domain = vapply(rows, function(row) row$domain, ""),
    name = vapply(rows, function(row) row$name, ""),
    column = vapply(rows, function(row) row$column, ""),
    from = I(lapply(rows, function(row) as.character(row$from))),
    cells = vapply(rows, function(row) as.integer(row$cells), 0L),
    status = vapply(rows, function(row) row$status, ""),
    note = vapply(rows, function(row) row$note, ""),
    stringsAsFactors = FALSE
  )
}

.apply_plan <- function(data, session, extra, history, branch, step, overwrite, keep_session) {
  .require_session(session)
  if (identical(session$scope$content, "steps")) .round_trip_refused("apply-steps-only", .apply_steps_only)
  chosen <- .apply_choose(session, history, branch, step)
  # An object read from a file in priority order (R/priority.R) holds its
  # cells in the stored order; a session names cells in their original order.
  stored <- .stored_order_of(data)
  if (!is.null(stored$notice)) .warn(stored$notice)
  if (!is.null(stored$positions)) {
    .round_trip_refused(
      "object-stored-order",
      "This object holds its cells in a Cellucid-ready file's stored order (uns['cellucid']['priority']), ",
      "and a session names cells in their original order. ",
      "Put them back first: cellucid_restore_original_order(object)."
    )
  }
  n <- length(.object_cells(data))
  saved_on <- session$cells
  open_cells <- n
  kept <- NULL
  if (!is.null(saved_on)) {
    if (n != saved_on$spec$nObs) {
      .round_trip_refused("apply-other-cell-count",
                          "This session was saved on ", saved_on$spec$k, " of ", saved_on$spec$nObs, " ", .plural(saved_on$spec$nObs, "cell"),
                          ", and this object has ", n, ". Apply it to the dataset it was saved on.")
    }
    kept <- as.double(saved_on$kept)
    open_cells <- length(kept)
  }
  fingerprint <- session$dataset_fingerprint
  if (fingerprint$cellCount != open_cells) {
    .round_trip_refused("apply-other-cell-count",
                        "This session was saved on ", fingerprint$cellCount, " ", .plural(fingerprint$cellCount, "cell"), ", and this object has ",
                        open_cells, ". Apply it to the dataset it was saved on.")
  }
  chosen_history <- chosen$history
  state <- .history_raw_state(chosen_history, chosen$step$id)
  view <- .session_view(data, extra, .session_obsm_keys(fingerprint, state), fingerprint$dataMapping$modality)
  mapping <- fingerprint$dataMapping
  .require_mapping_modality(mapping, view$modality_names)
  # A key the session's own computed results present is written by the apply: it is not asked of the object.
  .require_mapping_matches_view(view, .mapping_without_computed(mapping, session$manifest$computed))
  genes <- .session_var_count(view, mapping)
  if (fingerprint$varCount != genes) {
    .round_trip_refused("apply-other-gene-count",
                        "This session was saved on a dataset of ", fingerprint$varCount, " ", .plural(fingerprint$varCount, "gene"),
                        ", and this object has ", genes, " ", if (is.null(mapping$expression)) "genes on a mapping without expression" else "genes",
                        ". Apply it to the dataset it was saved on.")
  }
  .apply_check_cell_order(fingerprint, view, kept)
  hashes <- .history_hashes(chosen_history, chosen$step$id)
  root <- .history_hashes(chosen_history, chosen_history$root_id)
  for (domain in .apply_required_domains) {
    if (is.null(state[[domain]])) .round_trip_refused("apply-domain-missing",
                                                      "This session's state at step ", chosen$step$id, " holds no ", domain, " value.")
  }
  requires <- .apply_required_fields(state)
  applied <- cellucid_history_applied(data)
  overlays <- .session_keys(state[["field-overlays"]], .session_domain_keys$overlays, "field-overlays value",
                            .session_domain_keys$overlays_optional)
  # The object's columns by the names the viewer shows them, which every plan here names them by.
  object_columns <- .shown_columns(data, view$column_rule)
  computed <- .computed_on_tables(state$computed, session$computed, view)
  # How the session's names read in the object, which earlier applies may have renamed columns and categories of.
  names_in <- function(decided, columns) {
    .session_names(overlays, requires$obs, list(history = chosen_history, branch = chosen$branch, step = chosen$step$id), decided, columns, data, applied, computed$held)
  }
  held_names <- names_in(list(), object_columns$names)
  .apply_require_fields(view, requires, mapping, chosen$step$id, held_names$place_of)
  other_values <- .apply_other_values(session$field_values, object_columns, held_names$column_of, applied, kept)
  if (length(other_values) > 0L) .warn(.apply_other_values_words(other_values))

  # The columns earlier applies wrote, by the name each has now (a later apply's renames followed), and the step of each.
  owners <- list()
  for (record in applied) {
    # The renames of one apply are made at once: two names may change places.
    made <- .renames_of(record, "column")
    moved <- match(names(owners), made$from)
    names(owners)[!is.na(moved)] <- made$to[moved[!is.na(moved)]]
    for (column in unlist(record$columns)) owners[[column]] <- record$step
  }

  known <- .session_known_cells(saved_on, state$cells, view, n, chosen$step$id, held_names$column_of)
  # The computed elements first: everything after is planned against the object with its computed columns written.
  decided <- .computed_decide(computed$value, data, computed$carried, overwrite, .earlier_names(object_columns$names, applied),
                              vapply(.apply_field_keys(overlays), object_columns$shown, ""))
  planned <- .shown_columns(.object_with_computed(data, .computed_obs_writes(decided)), view$column_rule)
  in_object <- names_in(decided, planned$names)
  brought <- Filter(function(entry) identical(entry$element$slot, "uns"), unlist(lapply(decided, function(each) each$entries), recursive = FALSE))
  tables <- .named_tables(overlays, decided, planned$names)
  table_columns <- .plan_table_columns(tables, data, in_object)
  labels <- .apply_plan_labels(overlays, planned, in_object, .naming_keys(data, planned, brought), .named_table_keys(tables))
  # The column the object holds that the session calls so, which a rename takes along.
  column_of <- .session_column_of(in_object, labels$rename)
  present_after <- c(setdiff(planned$names, names(labels$rename)), unname(labels$rename))
  table <- planned$table
  columns <- list()
  settle <- function(candidate, domain) {
    name <- object_columns$shown(candidate$name)
    if (is.null(candidate$values)) return(.apply_row(candidate$kind, domain, name, "not-applied", cells = candidate$cells, note = candidate$note))
    if (!name %in% present_after) {
      columns[[length(columns) + 1L]] <<- list(name = name, values = candidate$values, metadata = candidate$metadata,
                                               colors = candidate$colors)
      return(.apply_row(candidate$kind, domain, name, "write", cells = candidate$cells))
    }
    existing_name <- names(labels$rename)[labels$rename == name]
    existing <- table[[if (length(existing_name) > 0L) existing_name[[1L]] else name]]
    if (is.null(owners[[name]])) return(.apply_row(candidate$kind, domain, name, "not-applied", cells = candidate$cells, note = .apply_taken_note(name)))
    if (.apply_same_column(existing, candidate$values)) return(.apply_row(candidate$kind, domain, name, "unchanged", cells = candidate$cells))
    if (overwrite) {
      columns[[length(columns) + 1L]] <<- list(name = name, values = candidate$values, metadata = candidate$metadata,
                                               colors = candidate$colors)
      return(.apply_row(candidate$kind, domain, name, "replace", cells = candidate$cells,
                        note = paste0("Written by an earlier apply (step ", owners[[name]], "); replaced.")))
    }
    .apply_row(candidate$kind, domain, name, "not-applied", cells = candidate$cells, note = .apply_owned_note(name, owners[[name]]))
  }
  recolors <- .apply_focused_recolors(state[["colors"]], state[["views"]])
  context <- list(view = view, decided = decided, mapping = mapping, n = n, known = known, recolors = recolors, names = in_object)
  fields <- .apply_user_fields(context, overlays$userFields)
  field_rows <- lapply(fields, settle, domain = "field-overlays")
  # Each field of the person's own by its id, with what the apply does with it: what a result by its groups follows.
  own_fields <- list()
  for (at in seq_along(fields)) {
    field <- fields[[at]]
    own_fields[[field$metadata$field_id]] <- list(key = object_columns$shown(field$metadata$key), status = field_rows[[at]]$status,
                                                  values = if (identical(field$metadata$kind, "category")) field$values)
  }
  written_names <- vapply(columns, function(column) column$name, "")
  # The name each column a record names has once the apply is made: what those records are held to.
  names_after <- .column_names_after(planned$names, labels$rename, applied)
  names_after <- c(names_after, .computed_own_names_after(decided, own_fields, names_after, c(present_after, written_names)))
  # An element by a labeling's categories is held to the column as the labels plan and the fields leave it, the
  # object's record's too.
  replaced <- stats::setNames(lapply(columns, function(column) column$values), written_names)[written_names %in% present_after]
  clusters <- .clusters_after(decided, planned, labels$rename, names_after, column_of)
  followed <- .computed_follow(decided, planned, labels, applied, computed$carried, own_fields, replaced, names_after, column_of, clusters)
  # What those records call the categories of those columns, as the labels plan and the fields leave them.
  categories <- .grouping_categories(decided, planned, labels, applied, computed$carried, own_fields, replaced, column_of)
  grouping_names <- .grouping_names(names_after, c(categories$held, table_columns$held), categories$written)
  computed <- .computed_plan_rows(followed$decided, data, names_after, followed$relabeled)
  # The Marker genes and Enrichment results under keys past the records the computed elements write.
  step_mapping <- state$mapping %||% mapping
  genes_renamed <- Filter(function(entry) identical(entry$source, "var"), overlays$renamedFields)
  genes_called <- stats::setNames(vapply(genes_renamed, function(entry) entry$name, ""), vapply(genes_renamed, function(entry) entry$key, ""))
  analyses <- .apply_analyses(
    state$analysis, data, overwrite,
    taken = unlist(lapply(computed$writes, function(write) {
      if (identical(write$element$slot, "uns") && is.null(write$element$modality)) write$place$name
    })),
    id_of = function(mapped) .apply_gene_id_of(view, step_mapping, genes_called, mapped),
    names = grouping_names,
    clusters = clusters,
    names_of = function(grouped) .group_names_of(grouped, labels$rename, column_of, categories$of, own_fields, table_columns$names)
  )
  # Whether a field written or replaced took colors the step's colors value gave it.
  recolored_written <- any(vapply(seq_along(fields), function(at) {
    field <- fields[[at]]$metadata
    field_rows[[at]]$status %in% c("write", "replace") && length(recolors[[paste0(field$source, "\u0001", field$field_id)]]) > 0L
  }, logical(1L)))
  sets <- .apply_read_gene_sets(state[["gene-sets"]])
  gene_sets <- .apply_gene_sets(sets, data, session, overwrite)
  # The gene sets' columns go to the gene axis the step's data mapping reads, as its analyses' results read it.
  feature_frame <- if (length(gene_sets$writes) > 0L) .apply_feature_frame(data, view, step_mapping, extra) else list(where = "none")
  var_columns <- .apply_gene_set_columns(sets, gene_sets, feature_frame)
  highlight_rows <- lapply(.apply_highlights(context, state$highlights), settle, domain = "highlights")
  # The priority-order column is each row's place in a stored file: nothing
  # an apply plans may write, rename or replace it.
  touched <- c(vapply(columns, function(column) column$name, ""), names(labels$replaced), names(labels$rename), unname(labels$rename))
  if (.original_position_column %in% touched) .round_trip_refused("apply-original-position", .apply_original_position_message)
  column_colors <- .apply_column_colors(.apply_focused_column_recolors(state[["colors"]], state[["views"]]), planned, labels,
                                        column_of, in_object$unread_note)
  # Whether any colors went with a column: a field's, or a recolored dataset column's.
  colors_went <- recolored_written || any(vapply(column_colors$rows, function(row) row$status != "not-applied", logical(1L)))
  by_domain <- list(computed = computed$rows, `field-overlays` = c(labels$rows, table_columns$rows, field_rows), `gene-sets` = gene_sets$rows, highlights = highlight_rows)
  # Whether an analysis's result went into uns.
  analyses_went <- any(vapply(analyses$rows, function(row) row$status != "not-applied", logical(1L)))
  rows <- list()
  for (domain in .history_domains) {
    presentation <- NULL
    if (!domain %in% .apply_data_domains && !identical(hashes[[domain]], root[[domain]])) {
      note <- if (identical(domain, "colors") && colors_went) {
        .apply_colors_note
      } else if (identical(domain, "analysis") && analyses_went) {
        .apply_analysis_note
      } else {
        .apply_presentation_note
      }
      presentation <- list(.apply_row("presentation", domain, .history_domain_names[[domain]], "not-applied", note = note))
    }
    # A dataset column's colors, then the colors row; the analyses' results, then the analysis row.
    if (identical(domain, "colors")) rows <- c(rows, column_colors$rows)
    if (identical(domain, "analysis")) rows <- c(rows, analyses$rows)
    rows <- c(rows, if (!is.null(by_domain[[domain]])) by_domain[[domain]] else presentation)
  }
  # What is written, by the names the object holds the columns under.
  held_labels <- .labels_held(labels, planned)
  recolor <- column_colors$recolor
  names(recolor) <- vapply(names(recolor), planned$held, "")
  columns <- lapply(columns, function(column) {
    column$name <- planned$held(column$name)
    column
  })
  structure(
    list(
      session_sha256 = session$sha256,
      history = chosen_history$id,
      branch = chosen$branch,
      step = chosen$step$id,
      requires = requires,
      rows = .apply_rows_frame(rows)
    ),
    class = "cellucid_apply_plan",
    cellucid_context = list(
      data = data, session = session, extra = extra, history = history, branch = branch, step = step, overwrite = overwrite,
      keep_session = keep_session, expression = .apply_expression_values(state[["expression"]], chosen$step$id),
      writes = list(columns = columns, replaced = held_labels$replaced, sources = held_labels$sources, rename = held_labels$rename,
                    shown_rename = labels$rename, gene_sets = gene_sets$writes,
                    feature_frame = feature_frame, var_columns = var_columns$columns, var_notes = var_columns$notes,
                    renamed = c(labels$renamed, table_columns$renamed), recolor = recolor, computed = computed$writes,
                    computed_removes = computed$removes, computed_tables = followed$tables, computed_columns = table_columns$columns, computed_record = computed$record, analyses = analyses$uns,
                    analyses_record = analyses$record, grouping_names = grouping_names)
    )
  )
}

.apply_iso_now <- function() {
  now <- Sys.time()
  paste0(format(now, "%Y-%m-%dT%H:%M:%S", tz = "UTC"), ".", sprintf("%03d", as.integer((as.numeric(now) %% 1) * 1000)), "Z")
}

# Write a plan made just now: every column at once, then the object's record.
.apply_write <- function(plan) {
  context <- attr(plan, "cellucid_context", exact = TRUE)
  data <- context$data
  rows <- plan$rows
  writing <- rows$status %in% c("write", "replace")
  if (!any(writing | rows$status == "remove")) {
    attr(data, "cellucid_apply_report") <- .apply_report(plan, FALSE, NULL)
    return(data)
  }
  writes <- context$writes
  provenance <- list(
    session_sha256 = plan$session_sha256,
    history = plan$history,
    branch = plan$branch,
    step = plan$step,
    applied_at = .apply_iso_now(),
    cellucid_version = .session_package_version(),
    package = "r",
    columns = as.list(rows$name[rows$kind %in% c("user-field", "highlight") & writing]),
    renamed = writes$renamed,
    skipped = lapply(which(rows$status == "not-applied"), function(at) list(kind = rows$kind[[at]], name = rows$name[[at]], note = rows$note[[at]])),
    expression = context$expression,
    session = if (isTRUE(context$keep_session)) {
      path <- context$session$path
      jsonlite::base64_enc(readBin(path, "raw", n = file.size(path)))
    } else NULL
  )
  data <- .object_with_writes(data, writes, provenance)
  attr(data, "cellucid_apply_report") <- .apply_report(plan, TRUE, provenance)
  data
}

# The object with everything a plan writes, and the apply's record
# (`provenance`): the one writer of an apply and of the names a pull gives
# (R/viewer-names.R).
.object_with_writes <- function(data, writes, provenance) {
  .history_check_record("Provenance", .provenance_json(provenance), "provenance")
  record <- .object_record(data)
  # What saves into a Zarr folder from the web app wrote (in_place) is a record of that folder, whose
  # elements carry its marks: the object an apply writes is another, so it never carries it.
  record[["in_place"]] <- NULL
  if (length(writes$gene_sets) > 0L) {
    sets <- record$gene_sets %||% list()
    for (name in names(writes$gene_sets)) sets[[name]] <- writes$gene_sets[[name]]
    record$gene_sets <- sets
  }
  record$history_applied <- c(cellucid_history_applied(data), list(provenance))
  if (!is.null(writes$computed_record)) record$computed <- writes$computed_record
  record <- .apply_rename_column_records(record, c(writes$shown_rename, writes$rename[!names(writes$rename) %in% names(writes$shown_rename)]))
  if (!is.null(writes$analyses_record)) record$analyses <- writes$analyses_record
  # The computed elements first: the labels of the step rename and relabel their columns as any other.
  data <- .object_with_computed(data, writes$computed)
  data <- .object_without_computed(data, writes$computed_removes)
  data <- .object_with_table_names(data, writes$computed_tables)
  for (table in writes$computed_columns) data <- .object_with_table_columns(data, table$place, table$columns)
  # The records that name a column name it and its categories as the object holds them after the apply, the object's
  # own among them; those scanpy keys by the column under the key of its new name. The analyses' records written next
  # name them so already.
  data <- .object_with_renamed_groupings(data, writes$grouping_names, .modality_records(data, writes$computed))
  data <- .object_with_uns(data, writes$analyses)
  data <- .object_with_relabels(data, writes$replaced, writes$rename, writes$sources, writes$recolor)
  data <- .object_with_columns(data, writes$columns)
  data <- .object_with_feature_columns(data, writes$feature_frame, writes$var_columns)
  data <- .object_with_record(data, record)
  for (note in writes$var_notes) .warn(note)
  data
}

# What an apply leaves on the object it returns: the plan's rows, whether it wrote, and its record. Never the plan's
# context, which holds the object the plan was made on and the session: kept, each apply's report would hold the
# object before it, with that object's own report, so an object would grow with every apply it ever took.
.apply_report <- function(plan, applied, provenance) {
  attr(plan, "cellucid_context") <- NULL
  list(plan = plan, applied = applied, provenance = provenance)
}

# The highlight groups and user-defined fields a session shows (its active
# history's head) as columns of `data`, and its gene sets: what
# cellucid_pull() writes from a session file, checked as an apply checks it;
# and each field it shows whose values are not to be had, by its name, with
# why (`left_out`).
.session_columns <- function(data, session, extra) {
  plan <- .apply_plan(data, session, extra, NULL, NULL, NULL, FALSE, FALSE)
  history <- cellucid_history(session, plan$history)
  state <- .history_raw_state(history, plan$step)
  n <- length(.object_cells(data))
  view <- .session_view(data, extra, .session_obsm_keys(session$dataset_fingerprint, state), session$dataset_fingerprint$dataMapping$modality)
  applied <- cellucid_history_applied(data)
  overlays <- .session_keys(state[["field-overlays"]], .session_domain_keys$overlays, "field-overlays value",
                            .session_domain_keys$overlays_optional)
  computed <- .computed_on_tables(state$computed, session$computed, view)
  names_in <- function(decided, columns) {
    .session_names(overlays, plan$requires$obs, list(history = history, branch = plan$branch, step = plan$step), decided, columns, data, applied, computed$held)
  }
  columns <- .shown_columns(data, view$column_rule)$names
  known <- .session_known_cells(session$cells, state$cells, view, n, plan$step, names_in(list(), columns)$column_of)
  decided <- .computed_decide(computed$value, data, computed$carried, FALSE, .earlier_names(columns, applied), .apply_field_keys(overlays))
  names <- names_in(decided, .shown_columns(.object_with_computed(data, .computed_obs_writes(decided)), view$column_rule)$names)
  context <- list(view = view, decided = decided, mapping = session$dataset_fingerprint$dataMapping, n = n, known = known,
                  recolors = .apply_focused_recolors(state[["colors"]], state[["views"]]), names = names)
  columns <- c(.apply_highlights(context, state$highlights), .apply_user_fields(context, overlays$userFields))
  left <- Filter(function(column) is.null(column$values) && !column$note %in% c(.apply_deleted_note, .apply_purged_note), columns)
  list(columns = Filter(function(column) !is.null(column$values), columns), gene_sets = .apply_read_gene_sets(state[["gene-sets"]]),
       left_out = stats::setNames(lapply(left, `[[`, "note"), vapply(left, `[[`, "", "name")))
}

.apply_session_of <- function(session, timeout) {
  if (inherits(session, "cellucid_viewer")) {
    .round_trip_refused("apply-request-type", "Ask the viewer for its session first: request <- cellucid_request_session(viewer), then ",
                        "cellucid_apply_session(object, request) (in a notebook, in a later cell).")
  }
  if (inherits(session, "cellucid_session_request")) return(cellucid_session_result(session, timeout = timeout))
  if (inherits(session, "cellucid_session")) return(session)
  cellucid_read_session(session)
}

cellucid_apply_session <- function(
    data,
    session,
    history = NULL,
    branch = NULL,
    step = NULL,
    ...,
    dry_run = TRUE,
    overwrite = FALSE,
    keep_session = FALSE,
    timeout = 60
) {
  if (missing(data) || missing(session)) {
    .round_trip_refused("apply-session-type", "cellucid_apply_session() needs data (the object) and session (a .cellucid-session file, a session ",
                        "cellucid_read_session() read, or a request).")
  }
  for (name in c("dry_run", "overwrite", "keep_session")) .validate_flag(get(name), name, .round_trip_refused, "apply-option-type")
  for (name in c("history", "branch", "step")) {
    value <- get(name)
    if (!is.null(value) && !.is_json_string(value)) .round_trip_refused("apply-option-type", name, " must be one string (a name or an id) or NULL.")
  }
  extra <- .session_view_arguments(list(...))
  plan <- .apply_plan(data, .apply_session_of(session, timeout), extra, history, branch, step, overwrite, keep_session)
  if (dry_run) return(plan)
  .apply_write(plan)
}

cellucid_apply_plan <- function(plan) {
  if (!inherits(plan, "cellucid_apply_plan")) .round_trip_refused("apply-plan-type",
                                                                  "plan must be what cellucid_apply_session(..., dry_run = TRUE) returned.")
  context <- attr(plan, "cellucid_context", exact = TRUE)
  if (is.null(context)) {
    .round_trip_refused("apply-plan-applied",
                        "This plan is the report of an apply made already (the object's cellucid_apply_report); make a plan with ",
                        "cellucid_apply_session(..., dry_run = TRUE) and apply that.")
  }
  again <- .apply_plan(context$data, context$session, context$extra, context$history, context$branch, context$step,
                       context$overwrite, context$keep_session)
  if (!identical(again$rows, plan$rows)) {
    .round_trip_refused("apply-object-changed", "The object changed since this plan was made; make the plan again (dry_run = TRUE) and apply that.")
  }
  .apply_write(again)
}

print.cellucid_apply_plan <- function(x, ...) {
  counts <- table(factor(x$rows$status, levels = .history_enums$APPLY_ROW_STATUSES))
  summary <- paste(paste(counts[counts > 0L], names(counts)[counts > 0L]), collapse = ", ")
  cat("<Cellucid apply plan> step ", x$step, " of branch ", x$branch, " of history ", x$history, ": ",
      if (nzchar(summary)) summary else "no change", "\n", sep = "")
  # Every row under its status, its note below it (cellucid-python's ApplyPlan prints the same lines).
  for (status in names(counts)[counts > 0L]) {
    cat(status, ":\n", sep = "")
    for (at in which(x$rows$status == status)) {
      row <- x$rows[at, ]
      from <- row$from[[1L]]
      cat("  ", row$kind, " ", row$name,
          if (!is.na(row$column)) paste0(" of ", row$column),
          if (length(from) > 0L) paste0(" (was ", paste(from, collapse = ", "), ")"),
          if (!is.na(row$cells)) paste0(", ", .format_count(row$cells), " ", .plural(row$cells, "cell")), "\n", sep = "")
      if (!is.na(row$note)) writeLines(strwrap(row$note, max(getOption("width"), 40L), indent = 4L, exdent = 4L))
    }
  }
  # The plan of an apply's report was applied already: only a plan made by a dry run is applied.
  if (!is.null(attr(x, "cellucid_context", exact = TRUE))) cat("Apply it with cellucid_apply_plan(plan).\n")
  invisible(x)
}
