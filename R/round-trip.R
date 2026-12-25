# The round trip: what a person made in the Cellucid viewer, written onto the
# object in one call (cellucid_pull()), and a column pushed into the viewer
# (cellucid_push(), the field.push action built from an R vector; a gene set
# is the gene-set.save action, cellucid_gene_set_save()). cellucid-python's
# anndata_session/_results.py and AnnDataViewer.pull()/push(), rule for rule:
# the same column names, dtypes and missing-value rules, the same results.
#
# The viewer sends every result it holds (viewer-protocol.json, `result`) once
# its dataset opens and whenever its channel opens again, then each change;
# everything here reads what it sent and never waits (a Jupyter notebook hears
# the viewer only between cells):
# highlight groups, user-defined categorical fields (labels, annotations,
# clusters), continuous fields, the obs columns a computation made in it
# (origin "computed", each under its key: a Gene signature's scores among
# them), gene sets, the visible cells and the cells it opened, and the names
# given to the dataset's own columns and their categories, which a pull gives
# the object's (R/viewer-names.R). Cells are 1-based positions here, as everywhere in
# this package; the wire's are 0-based.
#
# Column names, one scheme:
# - a highlight group: <highlight_prefix><page>__<group>, its page's name and
#   its label (.highlight_column(), as every writer names a group),
#   TRUE/FALSE; a column of an obs-column CSV keeps the file's name;
# - a categorical or continuous field: <field_prefix><key>;
# - the visible cells (visibility = TRUE): cellucid_visible.
# When the viewer opened a subsample, a cell it did not open is NA. Columns an
# earlier pull wrote (recorded under cellucid$pulled) are replaced, and those
# whose result is gone removed (prune); any other column of the same name is
# a conflict (on_conflict). Help pages: man/cellucid_pull.Rd and
# man/cellucid_push.Rd.

.pull_on_conflict <- c("error", "replace", "suffix")
.visible_column <- "cellucid_visible"
.obs_name_column <- "obs_name"

# --- The columns, one rule per kind (shared with cellucid_apply_session()) ---

# TRUE for `cells` (0-based, NULL for every cell); NA outside `open_cells`.
.membership_column <- function(cells, open_cells, n) {
  values <- if (is.null(cells)) rep(TRUE, n) else logical(n)
  if (!is.null(cells) && length(cells) > 0L) values[cells + 1] <- TRUE
  if (!is.null(open_cells)) {
    known <- logical(n)
    known[open_cells + 1] <- TRUE
    if (is.null(cells)) values <- known
    values[!known] <- NA
  }
  values
}

# A factor from codes over `cells` (0-based, NULL for every cell);
# `missing_code` names no category; a cell outside `cells` has none.
.categorical_column <- function(codes, categories, cells, n, missing_code) {
  codes <- as.double(codes)
  codes[codes == missing_code] <- NA
  if (any(!is.na(codes) & (codes < 0 | codes >= length(categories)))) .round_trip_refused("object-column-code", "A code names no category.")
  placed <- if (is.null(cells)) codes else {
    out <- rep(NA_real_, n)
    out[cells + 1] <- codes
    out
  }
  factor(categories[placed + 1], levels = categories)
}

# Numbers over `cells` (0-based, NULL for every cell), NA elsewhere.
.continuous_column <- function(values, cells, n) {
  values <- as.double(values)
  values[is.nan(values)] <- NA
  if (is.null(cells)) return(values)
  out <- rep(NA_real_, n)
  out[cells + 1] <- values
  out
}

# What Cellucid holds cannot be written onto this object, or what this object
# holds cannot be shown in Cellucid, and why: an error of class
# cellucid_round_trip_error, raised by cellucid_apply_session(),
# cellucid_pull() and the push functions before anything is written or sent.
# Its `code` names the rule that refused ("apply-other-cell-order",
# "pull-name-taken", "push-cell-count"), the same in cellucid-python
# (cellucid.RoundTripError); a rule the web app holds too has the web app's.
.round_trip_refused <- function(code, ...) {
  stop(.coded_error("cellucid_round_trip_error", code, ...))
}

# --- The object: its columns and its record -----------------------------------

.object_kind <- function(data) {
  if (methods::is(data, "Seurat")) return("seurat")
  if (methods::is(data, "SummarizedExperiment")) return("se")
  if (is.data.frame(data)) return("data.frame")
  .round_trip_refused("pull-object-type", "Pull into a Seurat, SingleCellExperiment or SummarizedExperiment object, or a data frame of its cells.")
}

# The names of an object's cells, one a cell, as they are read for the viewer
# (R/dataset-from.R) and for everything written back: a repeated one repeated;
# the cells of an object that names none are their numbers from 0.
.object_cells <- function(data) {
  cells <- switch(.object_kind(data),
    seurat = .seurat_cells(methods::slot(data, "meta.data"), .seurat_assays(data)),
    se = colnames(data),
    data.frame = rownames(data)
  )
  if (is.null(cells)) as.character(seq_len(ncol(data)) - 1L) else as.character(cells)
}

# The cell table of the object, the columns the viewer shows of it: Seurat
# meta.data with its identities (.seurat_cell_table), colData, a data frame.
.object_cell_table <- function(data) {
  switch(.object_kind(data),
    seurat = .seurat_cell_table(data),
    se = SummarizedExperiment::colData(data),
    data.frame = data
  )
}

.object_column_names <- function(data) names(.object_cell_table(data))

# The object with `write` made on its cell table: the one writer of its columns.
# `identities`: the name a Seurat object's active_ident has once written.
.object_with_cell_table <- function(data, write, identities = "active_ident") {
  switch(.object_kind(data),
    seurat = .seurat_with_cell_table(data, write(.seurat_cell_table(data)), identities),
    se = {
      SummarizedExperiment::colData(data) <- write(SummarizedExperiment::colData(data))
      data
    },
    data.frame = write(data)
  )
}

# What cellucid keeps on the object: misc$cellucid (Seurat),
# metadata(x)$cellucid, or the "cellucid" attribute of a data frame. An
# object made from an AnnData (anndataR, zellkonverter) holds the records an
# AnnData keeps as JSON text (uns['cellucid'] history_applied, computed,
# analyses, in_place: the Cellucid-ready AnnData specification, section 2):
# each is read as the list it says.
.object_record <- function(data) {
  record <- switch(.object_kind(data),
    # [[ ]], never $: $ matches a partial name (a column's colors,
    # cellucid_highlight__..._colors, beside no cellucid record).
    seurat = methods::slot(data, "misc")[["cellucid"]],
    se = S4Vectors::metadata(data)[["cellucid"]],
    data.frame = attr(data, "cellucid", exact = TRUE)
  )
  if (is.null(record)) return(list())
  if (!is.list(record)) .round_trip_refused("object-uns", "The object's 'cellucid' record must be a list.")
  for (key in intersect(.object_record_text_keys, names(record))) {
    text <- record[[key]]
    if (is.character(text) && length(text) == 1L && !is.na(text)) {
      record[[key]] <- tryCatch(jsonlite::parse_json(text, simplifyVector = FALSE), error = function(error) {
        .applied_record_refused(data, key, "it is not JSON")
      })
    }
  }
  record
}
.object_record_text_keys <- c("history_applied", "computed", "analyses", "in_place")

# What earlier applies recorded on the object under `key` of its cellucid
# record: a list of the history model's `model` records, oldest first, each
# checked as `as_json` makes it (the JSON of an entry R holds). One this
# version cannot read (another version wrote it, or it was changed) is refused
# with what to do about it, never read loosely: the rule, its code and its
# advice are the web app's (appliedRecords in
# app/history/exports/anndata-copy.js) and cellucid-python's too.
.applied_records <- function(data, key, model, as_json) {
  entries <- .object_record(data)[[key]]
  if (is.null(entries)) return(list())
  if (!is.list(entries) || !is.null(names(entries))) .applied_record_refused(data, key, "it is not a list")
  for (at in seq_along(entries)) {
    tryCatch(.history_check_record(model, as_json(entries[[at]]), paste0(key, "[", at - 1L, "]")),
             cellucid_history_model_error = function(error) .applied_record_refused(data, key, conditionMessage(error)))
  }
  entries
}

.applied_record_refused <- function(data, key, why) {
  place <- paste0(switch(.object_kind(data), seurat = "object@misc$cellucid", se = "metadata(object)$cellucid",
                         data.frame = "attr(object, \"cellucid\")"), "$", key)
  .round_trip_refused("object-record", "This version of Cellucid cannot read ", place, ", which an earlier apply or copy wrote: ", why, ". ",
                      "Delete it (", place, " <- NULL) and go on; everything else that was written stays.")
}

.object_with_record <- function(data, record) {
  switch(.object_kind(data),
    seurat = {
      misc <- methods::slot(data, "misc")
      misc$cellucid <- record
      methods::slot(data, "misc") <- misc
      data
    },
    se = {
      S4Vectors::metadata(data)$cellucid <- record
      data
    },
    data.frame = {
      attr(data, "cellucid") <- record
      data
    }
  )
}

# What an AnnData keeps in uns lives where the object keeps its cellucid
# record: Seurat misc, metadata(x) (as zellkonverter carries uns), a data
# frame's attributes. Scanpy's colors of a column, uns['<column>_colors'],
# are kept there under the same name.
.colors_key <- function(column) paste0(column, "_colors")

.object_uns <- function(data, key) {
  switch(.object_kind(data),
    seurat = methods::slot(data, "misc")[[key]],
    se = S4Vectors::metadata(data)[[key]],
    data.frame = attr(data, key, exact = TRUE)
  )
}

# `values`: a named list, each entry the value to keep under its name, NULL
# to remove it.
.object_with_uns <- function(data, values) {
  if (length(values) == 0L) return(data)
  put <- function(holder) {
    for (key in names(values)) holder[[key]] <- values[[key]]
    holder
  }
  switch(.object_kind(data),
    seurat = {
      methods::slot(data, "misc") <- put(methods::slot(data, "misc"))
      data
    },
    se = {
      S4Vectors::metadata(data) <- put(S4Vectors::metadata(data))
      data
    },
    data.frame = {
      for (key in names(values)) attr(data, key) <- values[[key]]
      data
    }
  )
}

# Colors in Scanpy's form, one-dimensional text (a character vector without
# NA), or NULL for anything else.
.text_colors <- function(value) {
  if (is.character(value) && is.null(dim(value)) && !anyNA(value)) return(as.vector(value))
  NULL
}

# Its colors go with a column (uns['<column>_colors']), one rule, the same in
# cellucid-python (anndata_session/_columns.py write_columns) and the web
# app's "Save AnnData with this state..." (app/history/exports/anndata-copy.js):
# - a column written (added or replaced) has the colors it is shown in when
#   the writer knows them (a session's categorical field: R/session-apply.R
#   .apply_shown_colors; a live viewer's categorical result: the colors its
#   view in focus shows it in, which the result carries), and none
#   otherwise: colors held under its name described another column;
# - a column removed takes its colors with it;
# - a column renamed takes its colors along when they are Scanpy's form, text
#   (colors of another form are removed: they cannot be carried);
# - a categorical column relabeled in place keeps its colors when no
#   categories merged; when some did, each category keeps the color of the
#   first one it was made from (it takes that one's place), and colors that
#   are not text with one a category before are removed; a text column
#   relabeled loses its colors (Scanpy colors a text column by its sorted
#   labels, which a rename reorders);
# - a dataset column a session recolored takes the colors it is shown in
#   (R/session-apply.R .apply_column_colors), after its renames.
# A column left as it is keeps its colors. The state of the colors is a
# named list (column -> colors, NULL: none) of the columns changed so far,
# read through to the object for the others.
.colors_state <- function(data) {
  state <- new.env(parent = emptyenv())
  state$changed <- list()
  state$held <- function(column) {
    if (column %in% names(state$changed)) state$changed[[column]] else .object_uns(data, .colors_key(column))
  }
  state$put <- function(column, colors) {
    state$changed[column] <- list(colors)
  }
  state
}

.with_colors <- function(data, state) {
  values <- state$changed
  if (length(values) == 0L) return(data)
  names(values) <- .colors_key(names(values))
  .object_with_uns(data, values)
}

# The one writer: each planned column added (or replacing the column of its
# name), the columns in `remove` dropped, in one assignment, with their
# colors (above; a plan's `colors`). R copies on change: the object passed in
# is not changed.
.object_with_columns <- function(data, plans, remove = character()) {
  colors <- .colors_state(data)
  for (name in intersect(remove, .object_column_names(data))) colors$put(name, NULL)
  for (plan in plans) colors$put(plan$name, plan$colors)
  write <- function(table) {
    for (name in remove) table[[name]] <- NULL
    for (plan in plans) table[[plan$name]] <- plan$values
    table
  }
  .with_colors(.object_with_cell_table(data, write), colors)
}

# --- The viewer's results -----------------------------------------------------

# Every result the viewer holds, as of the last event it sent: once its
# dataset opens (and whenever its channel opens again) the viewer sends every
# result and the inventory, then each change. Nothing is asked: in a Jupyter
# notebook the viewer is heard only between cells, so a lasso drawn and
# cellucid_pull() run in the next cell finds the lasso. The results are one
# epoch's (one page's account of one dataset it opened), and must describe
# the dataset this viewer serves.
cellucid_results <- function(viewer) {
  .require_viewer(viewer)
  inventory <- viewer$results_inventory
  if (is.null(inventory)) {
    .round_trip_refused("pull-not-sent-yet", "The viewer has not sent what it holds yet: it does once its dataset has opened. ",
                        "Run this again when the viewer shows the data.")
  }
  if (is.null(viewer$results_dataset)) {
    .round_trip_refused("pull-dataset-not-opened", "The viewer shows a dataset this session did not open: another one was opened in it. ",
                        "Open '", viewer$dataset_id, "' in the viewer again (or show the viewer again) to pull from it.")
  }
  if (!identical(viewer$results_dataset, viewer$dataset_id)) {
    .round_trip_refused("pull-other-dataset", "The viewer's results describe the dataset '", viewer$results_dataset, "', and this viewer serves '",
                        viewer$dataset_id, "': open '", viewer$dataset_id, "' in the viewer again to pull from it.")
  }
  missing <- setdiff(inventory, names(viewer$results))
  if (length(missing) > 0L) {
    .round_trip_refused("pull-incomplete", "The viewer's results arrived incomplete (", paste(utils::head(missing, 3L), collapse = ", "),
                        " missing); reload the viewer's page to have it send them again.")
  }
  unname(viewer$results)
}

# One delivered result as R holds it: cells 1-based (NULL for every cell),
# read from the viewer (`source`; a file's results carry the file's name).
.result_record <- function(payload, cell_names) {
  cells <- if (is.null(payload$cells)) NULL else payload$cells + 1
  record <- list(
    kind = payload$kind, id = payload$id, revision = payload$revision, n_obs = payload$nObs,
    meta = payload$meta, cells = cells, values = payload$values, value_type = payload$value_type,
    source = .viewer_source
  )
  if (!is.null(cell_names) && !is.null(cells)) record$cell_names <- cell_names[cells]
  record
}

.result_key <- function(result) paste(result$kind, result$id, sep = ":")

# --- Results to columns -------------------------------------------------------

# Where a pull read a result: the live viewer (a file's results carry the
# file's name). Every column a pull writes is recorded under cellucid$pulled
# with pulled_from, kind and id: the result it holds.
.viewer_source <- "viewer"

# The result a pulled record names ("<pulled_from>\r<kind>\r<id>"), or NA for
# a record that names none (never replaced or removed by a pull).
.pulled_key <- function(info) {
  parts <- list(info$pulled_from, info$kind, info$id)
  if (!all(vapply(parts, function(part) is.character(part) && length(part) == 1L && !is.na(part), TRUE))) {
    return(NA_character_)
  }
  paste(unlist(parts), collapse = "\r")
}

.pulled_from_of_key <- function(key) strsplit(key, "\r", fixed = TRUE)[[1L]][[1L]]

# A column name, unique among the pull's own. A result an earlier pull wrote
# takes the column it wrote then -- its own name, or that name with the suffix
# it took (unless on_conflict = "replace" asks for the name itself) -- so a
# pull run again writes the same column. Otherwise its name is used when no
# column has it, or when a pull of the same source wrote it; any other
# existing column is a conflict, settled by on_conflict.
.pull_name <- function(state, wanted, key) {
  earlier <- state$ours[key][[1L]]
  suffixed <- !is.null(earlier) && grepl(paste0("^", .regex_literal(wanted), "_[0-9]+$"), earlier)
  name <- if (!is.null(earlier) && !earlier %in% state$used &&
              (identical(earlier, wanted) || (!identical(state$on_conflict, "replace") && suffixed))) {
    earlier
  } else if (wanted %in% state$used) {
    .suffixed_name(wanted, c(state$existing, state$used))
  } else if (!wanted %in% state$existing || identical(state$written_by[wanted][[1L]], .pulled_from_of_key(key)) ||
             identical(state$on_conflict, "replace")) {
    wanted
  } else if (identical(state$on_conflict, "suffix")) {
    .suffixed_name(wanted, c(state$existing, state$used))
  } else {
    state$conflicts <- c(state$conflicts, wanted)
    wanted
  }
  state$used <- c(state$used, name)
  name
}

.regex_literal <- function(text) gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", text)

.suffixed_name <- function(wanted, taken) {
  number <- 2L
  while (paste0(wanted, "_", number) %in% taken) number <- number + 1L
  paste0(wanted, "_", number)
}

# Why a viewer's pull does not write what an unsent result names, and what does.
.unsent_words <- c(
  `no-values` = "computed earlier, and its values are not in the browser: color by it in the viewer, then pull again",
  `not-obs` = "no column of obs: apply the session to write it (cellucid_apply_session(data, cellucid_request_session(viewer)))"
)

# Why a pull does not write a field this session pushed: the object has it.
.pushed_words <- "pushed from a notebook (include_pushed = TRUE brings it back)"

# The columns of `results` before naming: each a key, the name it wants, its
# values and its record; and the results skipped (with why).
.result_candidates <- function(data, results, options) {
  n <- length(.object_cells(data))
  open <- NULL
  for (result in results) if (identical(result$kind, "subset") && !is.null(result$cells)) open <- result$cells - 1
  candidates <- list()
  skipped <- list()
  ordered <- results[order(vapply(results, `[[`, "", "kind"), vapply(results, `[[`, 0, "revision"), method = "radix")]
  for (result in ordered) {
    meta <- result$meta
    cells <- if (is.null(result$cells)) NULL else result$cells - 1
    column <- result$column %||% NULL
    source <- result$source %||% .viewer_source
    provenance <- list(kind = result$kind, id = result$id, pulled_from = source)
    colors <- NULL
    if (identical(result$kind, "highlight")) {
      if (!options$highlights) next
      wanted <- column %||% .highlight_column(meta$pageName, meta$pageId, meta$label, result$id, options$highlight_prefix)
      values <- .membership_column(cells, if (is.null(result$known)) open else result$known, n)
      info <- c(provenance, list(label = meta$label, tool = meta$tool, page = meta$pageName, enabled = meta$enabled))
    } else if (result$kind %in% c("categorical", "continuous")) {
      origin <- meta$origin
      if (identical(origin, "notebook") && !options$include_pushed) {
        skipped[[.result_key(result)]] <- .pushed_words
        next
      }
      if (!options$fields) next
      wanted <- column %||% paste0(options$field_prefix, meta$key)
      values <- if (identical(result$kind, "categorical")) {
        missing <- 2^(8 * .viewer_value_types[[result$value_type]]) - 1
        .categorical_column(result$values, as.character(unlist(meta$categories)), cells, n, missing)
      } else {
        .continuous_column(result$values, cells, n)
      }
      # The colors the viewer shows a categorical in (a live viewer's result
      # carries them; an obs-column CSV's does not).
      if (!is.null(meta$colors)) colors <- as.character(unlist(meta$colors))
      info <- c(provenance, list(key = meta$key, origin = origin))
    } else if (identical(result$kind, "visibility")) {
      if (!options$visibility) next
      wanted <- .visible_column
      values <- .membership_column(cells, open, n)
      info <- provenance
    } else {
      if (identical(result$kind, "unsent") && options$fields) skipped[[result$id]] <- .unsent_words[[meta$reason]]
      next
    }
    candidates[[length(candidates) + 1L]] <- list(key = .pulled_key(info), wanted = wanted, values = values, metadata = info,
                                                  colors = colors)
  }
  list(candidates = candidates, skipped = skipped)
}

# The plans of `candidates`, named (.pull_name), and the pulled record they
# are named against.
.name_candidates <- function(data, candidates, on_conflict) {
  previous <- .object_record(data)$pulled %||% list()
  columns <- .object_column_names(data)
  state <- new.env(parent = emptyenv())
  state$existing <- columns
  state$ours <- list()
  state$written_by <- list()
  for (column in intersect(names(previous), columns)) {
    key <- .pulled_key(previous[[column]])
    if (is.na(key)) next
    state$ours[[key]] <- column
    state$written_by[[column]] <- .pulled_from_of_key(key)
  }
  state$used <- character()
  state$conflicts <- character()
  state$on_conflict <- on_conflict
  plans <- lapply(candidates, function(candidate) {
    list(name = .pull_name(state, candidate$wanted, candidate$key), values = candidate$values,
         metadata = candidate$metadata, colors = candidate$colors)
  })
  if (length(state$conflicts) > 0L) {
    .round_trip_refused("pull-name-taken", "These columns exist already and no pull from the same source wrote them: ",
                        .format_value_list(state$conflicts),
                        ". Pass on_conflict = \"replace\" to overwrite them, on_conflict = \"suffix\" to write beside them, ",
                        "or another highlight_prefix/field_prefix.")
  }
  list(plans = plans, previous = previous)
}

# The columns of an earlier viewer pull to remove: those whose result the
# viewer no longer holds (`held`, keys), and those of a result this pull wrote
# under another name. A column a file pull wrote is never removed.
.pruned <- function(data, previous, plans, held) {
  written <- vapply(plans, `[[`, "", "name")
  written_keys <- vapply(plans, function(plan) .pulled_key(plan$metadata), "")
  remove <- character()
  for (column in intersect(names(previous), .object_column_names(data))) {
    key <- .pulled_key(previous[[column]])
    if (is.na(key) || !identical(.pulled_from_of_key(key), .viewer_source) || column %in% written) next
    if (!key %in% held || key %in% written_keys) remove <- c(remove, column)
  }
  sort(remove, method = "radix")
}

# `name`, or "name (2)", "name (3)"... -- the first not in `taken`: the one
# rule for a gene set name used twice, in the web app, cellucid-python and
# here alike.
.unique_gene_set_name <- function(name, taken) {
  candidate <- name
  number <- 2L
  while (candidate %in% taken) {
    candidate <- paste0(name, " (", number, ")")
    number <- number + 1L
  }
  candidate
}

# Each gene set of `results`: its key, a name unique among them and its entry.
.gene_sets_of <- function(results) {
  sets <- list()
  taken <- character()
  for (result in results) {
    if (!identical(result$kind, "geneSet")) next
    name <- .unique_gene_set_name(result$meta$name, taken)
    taken <- c(taken, name)
    source <- result$source %||% .viewer_source
    sets[[length(sets) + 1L]] <- list(
      key = paste(source, "geneSet", result$id, sep = "\r"), name = name,
      entry = c(list(genes = as.character(unlist(result$meta$genes))),
                if (!is.null(result$meta$symbols)) list(symbols = as.character(unlist(result$meta$symbols))),
                list(description = result$meta$description, origin = result$meta$origin, pulled_from = source,
                     id = result$id))
    )
  }
  sets
}

# cellucid$gene_sets with `brought`: a set brought again replaces its earlier
# entry; with `held` (a viewer pull that prunes), a set of an earlier viewer
# pull the viewer no longer holds goes. Names are unique.
.merge_gene_sets <- function(existing, brought, held) {
  brought_keys <- vapply(brought, `[[`, "", "key")
  merged <- list()
  removed <- character()
  for (name in names(existing)) {
    entry <- existing[[name]]
    key <- if (is.list(entry)) .pulled_key(c(entry, list(kind = "geneSet"))) else NA_character_
    if (!is.na(key) && key %in% brought_keys) next
    if (!is.na(key) && !is.null(held) && identical(.pulled_from_of_key(key), .viewer_source) && !key %in% held) {
      removed <- c(removed, name)
      next
    }
    merged[[name]] <- entry
  }
  names_brought <- list()
  for (set in brought) {
    final <- .unique_gene_set_name(set$name, names(merged))
    merged[[final]] <- set$entry
    names_brought[[final]] <- set$entry$genes
  }
  list(sets = merged, removed = sort(removed, method = "radix"), brought = names_brought)
}

.validate_pull_flag <- function(value, arg) .validate_flag(value, arg, .round_trip_refused, "pull-option-type")

.pull_options <- function(highlights, fields, visibility, gene_sets, include_pushed, highlight_prefix,
                          field_prefix, on_conflict, prune, renames) {
  options <- list(
    highlights = highlights, fields = fields, visibility = visibility, gene_sets = gene_sets,
    include_pushed = include_pushed, prune = prune, renames = renames
  )
  for (name in names(options)) .validate_pull_flag(options[[name]], name)
  for (name in c("highlight_prefix", "field_prefix")) {
    value <- get(name)
    if (!is.character(value) || length(value) != 1L || is.na(value)) .round_trip_refused("pull-option-type", name, " must be one string.")
  }
  if (!is.character(on_conflict) || length(on_conflict) != 1L || !on_conflict %in% .pull_on_conflict) {
    .round_trip_refused("pull-option-value", "on_conflict must be one of ", .format_value_list(.pull_on_conflict), ".")
  }
  c(options, list(highlight_prefix = highlight_prefix, field_prefix = field_prefix, on_conflict = on_conflict))
}

# Write the named columns, remove `remove`, merge the gene sets (NULL: leave
# them) and record what was written: the object and the summary. `names`: what
# was renamed before (.write_viewer_names), which the summary says too.
.write_pulled <- function(data, plans, previous, remove, sets, held_sets, skipped, names = .no_names_written) {
  data <- .object_with_columns(data, plans, remove)
  record <- .object_record(data)
  pulled <- previous[setdiff(intersect(names(previous), .object_column_names(data)), remove)]
  for (plan in plans) pulled[[plan$name]] <- plan$metadata
  record$pulled <- pulled
  merged <- list(removed = character(), brought = list())
  if (!is.null(sets)) {
    merged <- .merge_gene_sets(record$gene_sets %||% list(), sets, held_sets)
    record$gene_sets <- merged$sets
  }
  data <- .object_with_record(data, record)
  summary <- list(
    columns = stats::setNames(lapply(plans, `[[`, "metadata"), vapply(plans, `[[`, "", "name")),
    renamed_columns = names$columns,
    renamed_categories = names$categories,
    removed = c(remove, names$removed),
    gene_sets = merged$brought,
    removed_gene_sets = merged$removed,
    skipped = skipped
  )
  list(data = data, summary = summary)
}

# What cellucid_pull() returns of .write_pulled()'s object and summary. The
# object alone cannot say that something the person made in the viewer is not
# in it, so a message does, with what writes it; a field this session pushed
# is in the object already and is not named. Nor can it say which of its own
# names a pull changed: another message does.
.pulled <- function(written, return_summary) {
  if (return_summary) return(written)
  summary <- written$summary
  renamed <- function(names) paste0(names(names), " is now ", unlist(names), collapse = ", ")
  said <- c(if (length(summary$renamed_columns) > 0L) paste0("\n  ", renamed(summary$renamed_columns)),
            vapply(names(summary$renamed_categories), function(column) paste0("\n  ", column, ": ", renamed(summary$renamed_categories[[column]])), ""))
  if (length(said) > 0L) .inform("Renamed as in the viewer:", paste(said, collapse = ""))
  left <- Filter(function(why) !identical(why, .pushed_words), written$summary$skipped)
  if (length(left) > 0L) {
    named <- split(names(left), factor(unlist(left), levels = unique(unlist(left))))
    .inform("Not written:", paste0("\n  ", vapply(named, paste, "", collapse = ", "), ": ", names(named), collapse = ""))
  }
  written$data
}

cellucid_pull <- function(
    data,
    source,
    ...,
    highlights = TRUE,
    fields = TRUE,
    visibility = FALSE,
    gene_sets = TRUE,
    include_pushed = FALSE,
    highlight_prefix = "cellucid_highlight__",
    field_prefix = "",
    on_conflict = "error",
    prune = TRUE,
    renames = TRUE,
    return_summary = FALSE
) {
  if (missing(data) || missing(source)) {
    .round_trip_refused("pull-source-type", "cellucid_pull() needs data (the object) and source (a viewer, or files the web app exported).")
  }
  .validate_pull_flag(return_summary, "return_summary")
  options <- .pull_options(highlights, fields, visibility, gene_sets, include_pushed, highlight_prefix,
                           field_prefix, on_conflict, prune, renames)
  if (inherits(source, "cellucid_viewer")) {
    if (length(list(...)) > 0L) .round_trip_refused("pull-option-type", "Arguments after source are for a session file; a viewer takes none.")
    .require_viewer_order(data, source)
    results <- cellucid_results(source)
    found <- .result_candidates(data, results, options)
    # The object's own names first: the columns written next are named beside the ones it has then.
    given <- Filter(function(result) identical(result$kind, "names"), results)
    names <- if (renames && length(given) > 0L) .write_viewer_names(data, given[[1L]]$meta, .pull_column_rule(data, source), prune) else .no_names_written
    if (!is.null(names$data)) data <- names$data
    named <- .name_candidates(data, found$candidates, on_conflict)
    # A computed column whose values the browser lacks is still the viewer's.
    held <- unlist(lapply(results, function(result) {
      kinds <- if (identical(result$kind, "unsent")) c("categorical", "continuous") else result$kind
      paste(.viewer_source, kinds, result$id, sep = "\r")
    }))
    remove <- if (prune) .pruned(data, named$previous, named$plans, held) else character()
    written <- .write_pulled(data, named$plans, named$previous, remove, if (gene_sets) .gene_sets_of(results),
                             if (prune) held, c(found$skipped, names$skipped), names)
    return(.pulled(written, return_summary))
  }
  paths <- .export_paths(source)
  files <- .results_of_files(paths, data)
  found <- .result_candidates(data, files$results, options)
  candidates <- found$candidates
  sets <- .gene_sets_of(files$results)
  extra <- .session_view_arguments(list(...))
  for (path in files$sessions) {
    # The state the session shows (its active history's head), checked as an
    # apply checks it; its names are then settled with every other column of
    # this pull (on_conflict, reuse). A pull writes results; renaming the
    # object's own columns is cellucid_apply_session()'s.
    shown <- .session_columns(data, cellucid_read_session(path), extra)
    if (fields) found$skipped[names(shown$left_out)] <- shown$left_out
    source <- basename(path)
    for (column in shown$columns) {
      kind <- column$metadata$kind
      if ((identical(kind, "highlight") && !highlights) || (!identical(kind, "highlight") && !fields)) next
      id <- column$metadata$group_id %||% column$metadata$field_id
      metadata <- column$metadata
      wanted <- if (identical(kind, "highlight")) {
        .highlight_column(metadata$page_name, metadata$page_id, metadata$label, id, highlight_prefix)
      } else {
        paste0(field_prefix, metadata$key)
      }
      info <- c(column$metadata, list(id = id, pulled_from = source))
      # A field's colors are written under the name the column is written to.
      candidates[[length(candidates) + 1L]] <- list(key = .pulled_key(info), wanted = wanted, values = column$values,
                                                     metadata = info, colors = column$colors)
    }
    taken <- vapply(sets, `[[`, "", "name")
    for (set in shown$gene_sets) {
      name <- .unique_gene_set_name(set$name, taken)
      taken <- c(taken, name)
      sets[[length(sets) + 1L]] <- list(
        key = paste(source, "geneSet", set$name, sep = "\r"), name = name,
        entry = list(genes = set$genes, description = set$description, origin = "notebook", pulled_from = source, id = set$name)
      )
    }
  }
  named <- .name_candidates(data, candidates, on_conflict)
  written <- .write_pulled(data, named$plans, named$previous, character(), if (gene_sets) sets, NULL, found$skipped)
  .pulled(written, return_summary)
}

# --- The web app's exports ----------------------------------------------------

.export_paths <- function(source) {
  if (!is.character(source) || length(source) == 0L || anyNA(source)) {
    .round_trip_refused("pull-source-type", "source must be a viewer, or the paths of files the web app exported (.csv, .gmt, .cellucid-session).")
  }
  paths <- character()
  for (item in path.expand(source)) {
    if (dir.exists(item)) {
      found <- list.files(item, full.names = TRUE)
      found <- found[grepl("\\.(csv|gmt|cellucid-session)$", .lower(found))]
      paths <- c(paths, sort(found, method = "radix"))
    } else if (file.exists(item)) {
      paths <- c(paths, item)
    } else {
      .round_trip_refused("pull-file-missing", item, " does not exist.")
    }
  }
  if (length(paths) == 0L) .round_trip_refused("pull-folder-empty",
                                               .format_value_list(source), " holds no .csv, .gmt or .cellucid-session file to pull.")
  paths
}

.results_of_files <- function(paths, data) {
  results <- list()
  sessions <- character()
  cells <- .object_cells(data)
  for (path in paths) {
    lower <- .lower(basename(path))
    if (endsWith(lower, ".csv")) {
      results <- c(results, .read_obs_csv(path, cells))
    } else if (endsWith(lower, ".gmt")) {
      sets <- cellucid_read_gmt(path)
      for (name in names(sets)) {
        results[[length(results) + 1L]] <- list(
          kind = "geneSet", id = name, revision = length(results) + 1, n_obs = length(cells),
          meta = list(name = name, description = "", genes = as.list(sets[[name]]), origin = "user"),
          cells = numeric(0), values = NULL, value_type = NULL, source = basename(path)
        )
      }
    } else if (endsWith(lower, ".cellucid-session")) {
      sessions <- c(sessions, path)
    } else {
      .round_trip_refused("pull-file-type", basename(path), ": cellucid_pull() reads the web app's exports -- .csv (obs columns), .gmt (gene sets) ",
                          "and .cellucid-session files.")
    }
  }
  list(results = results, sessions = sessions)
}

# What a column of an obs-column CSV holds (its kind row).
.csv_kinds <- c("highlight", "categorical", "continuous")
# The first cell of an obs-column CSV's third row, which lists each
# categorical column's categories as its legend lists them, an ordered
# column's in its own order (a JSON array of strings; empty for the other
# kinds).
.csv_categories_row <- "categories"

# A column's cell of the categories row: a categorical's categories in the
# order the viewer wrote them (a JSON array of distinct strings), NULL for the
# other kinds.
# Cells' text: without the apostrophe the web app writes before one a
# spreadsheet would run as a formula (csv-export.js csvText).
.csv_text <- function(cells) sub("^'(?='*\\s*[=+\\-@](?s:.*)[(|!])", "", cells, perl = TRUE)

.csv_categories <- function(listed, column, kind, file) {
  if (!identical(kind, "categorical")) {
    if (nzchar(listed)) .round_trip_refused("pull-csv-categories-kind",
                                            file, ": the ", kind, " column '", column, "' lists categories; only a categorical column does.")
    return(NULL)
  }
  if (!nzchar(listed)) {
    .round_trip_refused("pull-csv-categories-missing",
                        file, ": the categorical column '", column, "' lists no categories (its cell of the '", .csv_categories_row,
                        "' row holds them, as a JSON array of strings).")
  }
  parsed <- tryCatch(jsonlite::parse_json(listed, simplifyVector = FALSE), error = function(error) NULL)
  strings <- is.list(parsed) && is.null(names(parsed)) &&
    all(vapply(parsed, function(value) is.character(value) && length(value) == 1L, logical(1)))
  if (!strings) {
    .round_trip_refused("pull-csv-categories-json",
                        file, ": the categories of the categorical column '", column, "' are not a JSON array of strings: ", listed)
  }
  categories <- as.character(unlist(parsed))
  if (anyDuplicated(categories)) {
    .round_trip_refused("pull-csv-category-twice",
                        file, ": the categorical column '", column, "' lists the category '", categories[anyDuplicated(categories)], "' twice.")
  }
  categories
}

# An obs-column CSV the web app exports: a header row (obs_name, then each
# column's name), a kind row (kind, then each column's kind: highlight,
# categorical or continuous), a categories row (categories, then each
# categorical column's categories as its legend lists them, an ordered
# column's in its own order, as a JSON array of strings, empty for the other
# kinds), then a row per cell. Each column is
# written as named, as its kind says -- never guessed from its values; a
# categorical's levels are the categories row's, in its order, those no cell
# holds too, and a label it does not list is refused; a cell the file does
# not list is unknown (NA).
.read_obs_csv <- function(path, cells) {
  table <- utils::read.csv(path, header = FALSE, colClasses = "character", check.names = FALSE,
                           na.strings = character(), encoding = "UTF-8")
  table[] <- lapply(table, .csv_text)
  file <- basename(path)
  if (nrow(table) < 3L || !identical(table[1L, 1L], .obs_name_column) || !identical(table[2L, 1L], "kind") ||
      !identical(table[3L, 1L], .csv_categories_row)) {
    .round_trip_refused("pull-csv-header", file, ": an obs-column CSV starts with a header row whose first cell is '", .obs_name_column,
                        "', a kind row whose first cell is 'kind' (then each column's kind: ", paste(.csv_kinds, collapse = ", "),
                        ") and a categories row whose first cell is '", .csv_categories_row,
                        "' (then each categorical column's categories, as a JSON array of strings).")
  }
  header <- as.character(table[1L, ])
  kinds <- as.character(table[2L, ])
  listed <- as.character(table[3L, ])
  if (anyDuplicated(header)) .round_trip_refused("pull-csv-column-twice", file, ": a column is named twice.")
  for (index in seq_along(header)[-1L]) {
    if (!kinds[[index]] %in% .csv_kinds) {
      .round_trip_refused("pull-csv-kind", file, ": the column '", header[[index]], "' is of kind '", kinds[[index]], "', not one of ",
                          paste(.csv_kinds, collapse = ", "), ".")
    }
  }
  categories_of <- lapply(seq_along(header)[-1L], function(index) {
    .csv_categories(listed[[index]], header[[index]], kinds[[index]], file)
  })
  rows <- table[-(1:3), , drop = FALSE]
  names_given <- rows[[1L]]
  if (anyDuplicated(names_given)) .round_trip_refused("pull-csv-cell-twice",
                                                      file, ": the cell '", names_given[anyDuplicated(names_given)], "' is listed twice.")
  if (anyDuplicated(cells)) .round_trip_refused("object-names-twice", "This object's cell names are not unique.")
  positions <- match(names_given, cells)
  if (anyNA(positions)) {
    .round_trip_refused("pull-csv-cell-unknown", file, ": ", sum(is.na(positions)), " of its cells are not in this object (first: '",
                        names_given[is.na(positions)][[1L]], "').")
  }
  order_of <- order(positions)
  results <- list()
  for (index in seq_along(header)[-1L]) {
    column <- header[[index]]
    kind <- kinds[[index]]
    text <- trimws(rows[[index]])
    present <- nzchar(text)
    base <- list(id = column, revision = index - 1, n_obs = length(cells), column = column, value_type = NULL,
                 source = file)
    if (identical(kind, "highlight")) {
      lowered <- .lower(text)
      unreadable <- present & !lowered %in% c("true", "false")
      if (any(unreadable)) {
        .round_trip_refused("pull-csv-highlight", file, ": the highlight column '", column, "' holds '", text[unreadable][[1L]],
                            "'; a highlight column holds true, false or nothing.")
      }
      results[[length(results) + 1L]] <- c(base, list(
        kind = "highlight", cells = sort(positions[present & lowered == "true"]), values = NULL,
        known = sort(positions[present]) - 1,
        meta = list(label = column, tool = "annotation", pageId = "csv", pageName = file, color = "#000000", enabled = TRUE)
      ))
    } else if (identical(kind, "continuous")) {
      numbers <- suppressWarnings(as.numeric(ifelse(present, text, NA)))
      unreadable <- present & (is.na(numbers) | is.infinite(numbers))
      if (any(unreadable)) {
        .round_trip_refused("pull-csv-number", file, ": the continuous column '", column, "' holds '", text[unreadable][[1L]],
                            "'; a continuous column holds finite numbers or nothing.")
      }
      results[[length(results) + 1L]] <- c(base, list(
        kind = "continuous", cells = positions[order_of], values = numbers[order_of],
        meta = list(key = column, origin = "user")
      ))
    } else {
      # Each label exactly as written (the categories row lists it so), never
      # trimmed; an empty cell has no category.
      categories <- categories_of[[index - 1L]]
      labels <- rows[[index]]
      labeled <- nzchar(labels)
      found <- match(labels, categories)
      unlisted <- labeled & is.na(found)
      if (any(unlisted)) {
        .round_trip_refused("pull-csv-category-unlisted",
                            file, ": the categorical column '", column, "' holds '", labels[unlisted][[1L]], "', which its categories (the '",
                            .csv_categories_row, "' row) do not list.")
      }
      codes <- ifelse(labeled, found - 1, 4294967295)
      base$value_type <- "uint32"
      results[[length(results) + 1L]] <- c(base, list(
        kind = "categorical", cells = positions[order_of], values = codes[order_of],
        meta = list(key = column, categories = as.list(categories), origin = "user")
      ))
    }
  }
  results
}

# --- GMT ------------------------------------------------------------------------

# Text a GMT cell can hold: each run of tabs and line breaks one space,
# trimmed (the web app's formatGmt and cellucid-python's rule).
.clean_gmt_text <- function(value) trimws(gsub("[\t\r\n]+", " ", value))

cellucid_write_gmt <- function(gene_sets, file, descriptions = NULL) {
  if (!is.list(gene_sets) || is.null(names(gene_sets)) || any(!nzchar(names(gene_sets)))) {
    .round_trip_refused("gmt-sets", "gene_sets must be a named list: each set's name and its genes.")
  }
  file <- .validate_required_string(file, "file")
  lines <- character(length(gene_sets))
  taken <- character()
  for (index in seq_along(gene_sets)) {
    name <- .clean_gmt_text(names(gene_sets)[[index]])
    if (!nzchar(name)) .round_trip_refused("gmt-set-name", "A gene set needs a name.")
    name <- .unique_gene_set_name(name, taken)
    taken <- c(taken, name)
    genes <- unique(.clean_gmt_text(as.character(gene_sets[[index]])))
    description <- if (is.null(descriptions[[names(gene_sets)[[index]]]])) "" else .clean_gmt_text(descriptions[[names(gene_sets)[[index]]]])
    lines[[index]] <- paste(c(name, description, genes[nzchar(genes)]), collapse = "\t")
  }
  .replace_whole(path.expand(file), function(partial) {
    con <- file(partial, "wb")
    on.exit(close(con), add = TRUE)
    writeLines(enc2utf8(lines), con, sep = "\n", useBytes = TRUE)
  })
  invisible(normalizePath(path.expand(file), winslash = "/"))
}

cellucid_read_gmt <- function(file) {
  file <- .validate_required_string(file, "file")
  path <- path.expand(file)
  if (!file.exists(path) || dir.exists(path)) .round_trip_refused("pull-file-missing", "No file at ", file, ".")
  lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
  sets <- list()
  for (line in lines) {
    if (!nzchar(trimws(line))) next
    cells <- strsplit(line, "\t", fixed = TRUE)[[1L]]
    name <- trimws(cells[[1L]])
    if (!nzchar(name)) name <- paste0("Set ", length(sets) + 1L)
    name <- .unique_gene_set_name(name, names(sets))
    genes <- trimws(cells[-c(1L, 2L)])
    sets[[name]] <- unique(genes[nzchar(genes)])
  }
  sets
}

# --- Selections, subsets and gene sets of a viewer ----------------------------

# The cells of a highlight group (by id or label), the visible cells
# ("visible"), or the last selection (NULL), as a subset of `data`.
# Refuse an object whose cells are not the viewer's in order. The viewer
# names a cell by its original position: an object it was given, by the
# object's own column (viewer$cell_names, in that order); a file in a verified
# priority order, by the original position its record gives the row
# (.stored_order()). An object holding the same cells in another order --
# read from such a file as stored, or reordered since -- would take each
# result in the wrong cells, as one of another number of cells would (some
# filtered away since). When the viewer's names are not known here (a file it
# serves from disk), an object in a file's stored order is still told by its
# priority record.
.require_viewer_order <- function(data, viewer) {
  # In a verified stored order that moves a cell: a record that does not
  # describe the cells leaves each its own original position. The names must
  # be the viewer's in order, a repeated one numbered as the viewer is given
  # it; the record tells an object in a file's stored order whatever its names.
  positions <- .stored_order_of(data)$positions
  stored <- !is.null(positions) && !identical(as.double(positions), as.double(seq_along(positions) - 1))
  names <- viewer$cell_names
  given <- .object_cells(data)
  shown <- if (is.null(names)) .dataset_cell_count(viewer) else length(names)
  if (!is.null(shown) && length(given) != shown) {
    .round_trip_refused("pull-other-cell-count",
                        "The viewer shows a dataset of ", shown, " ", .plural(shown, "cell"), " and this object has ", length(given),
                        ": pass the object the viewer shows, with its cells in the same order.")
  }
  if (!is.null(names)) {
    if (anyDuplicated(given)) given <- .make_unique_names(given)$names
    if (identical(given, as.character(names)) && !stored) return(invisible())
    missing <- is.na(match(given, names))
    if (any(missing)) {
      .round_trip_refused("object-other-cells", sum(missing), " of this object's cells are not cells of the viewer's dataset (first: '",
                          given[missing][[1L]], "'): pass the object the viewer shows.")
    }
  } else if (!stored) {
    return(invisible())
  }
  .round_trip_refused(
    if (stored) "object-stored-order" else "object-cell-order",
    "This object holds the viewer's cells in another order",
    if (stored) " (a Cellucid-ready file's stored order: uns['cellucid']['priority'])",
    ", and the viewer names cells in their original order. ",
    if (stored) "Put them back first: cellucid_restore_original_order(object)."
    else "Reorder it first, to the viewer's cells in order."
  )
}

cellucid_subset <- function(data, viewer, which = NULL) {
  .require_viewer(viewer)
  .require_viewer_order(data, viewer)
  if (is.null(which)) {
    selection <- cellucid_selection(viewer)
    if (is.null(selection)) .round_trip_refused("subset-no-selection",
                                                "The viewer has sent no selection yet; select cells, or name a highlight group.")
    cells <- selection$cells
  } else {
    which <- .validate_required_string(which, "which")
    results <- cellucid_results(viewer)
    matches <- Filter(function(result) {
      if (identical(which, "visible")) identical(result$kind, "visibility")
      else identical(result$kind, "highlight") && (identical(result$id, which) || identical(result$meta$label, which))
    }, results)
    if (length(matches) != 1L) {
      groups <- vapply(Filter(function(result) identical(result$kind, "highlight"), results),
                       function(result) paste0(result$id, " (", result$meta$label, ")"), "")
      .round_trip_refused("subset-group", "'", which, "' names ", length(matches), " highlight groups; name one by id. The viewer holds: ",
                          if (length(groups) == 0L) "no highlight group" else paste(groups, collapse = ", "))
    }
    cells <- matches[[1L]]$cells %||% seq_along(.object_cells(data))
  }
  if (is.data.frame(data)) data[cells, , drop = FALSE] else data[, cells]
}

# Each gene set's genes by identifier -- the var index, rownames(object) --
# or, with symbols = TRUE, by the names the viewer shows for them: those of
# the var column its data mapping names the genes by, else the identifiers.
cellucid_gene_sets <- function(viewer, symbols = FALSE) {
  .require_viewer(viewer)
  .validate_pull_flag(symbols, "symbols")
  sets <- .gene_sets_of(cellucid_results(viewer))
  stats::setNames(lapply(sets, function(set) if (symbols) set$entry$symbols %||% set$entry$genes else set$entry$genes),
                  vapply(sets, `[[`, "", "name"))
}

# --- Pushing into the viewer --------------------------------------------------

# The position in the viewer's dataset of each cell `given` names, never of the
# place it stands in: names that cannot be looked up (R does not read those of
# a file it serves) are refused. A name several of its cells have says none of
# them (cellucid-python refuses it too): match() would take the first, and put
# a value on a cell nobody meant.
.pushed_positions <- function(given, cell_names, what) {
  if (is.null(cell_names)) {
    .round_trip_refused("push-viewer-names-unknown", "The viewer shows a file, whose cell names R does not hold, so ", what,
                        " do not say which cell each value is for: give the values in the file's order, without names (unname()).")
  }
  if (anyDuplicated(cell_names)) {
    .round_trip_refused("push-viewer-names-twice", "The viewer's cell names are not unique, so ", what,
                        " do not say which cell each value is for: push one value per cell, in order and without names.")
  }
  positions <- match(given, cell_names)
  if (anyNA(positions)) {
    .round_trip_refused("push-cell-unknown", sum(is.na(positions)), " of ", what, " are not cells of the viewer's dataset (first: '",
                        given[is.na(positions)][[1L]], "').")
  }
  if (anyDuplicated(positions)) .round_trip_refused("push-cell-twice", "A cell is named twice by ", what, ".")
  positions
}

# The field.push parameters of one column: a named vector or factor aligned by
# its names to the viewer's cells (some or all), or one value per cell in
# order. `n` is the dataset's cell count, or NULL before it is known (a file
# only the browser reads, before the viewer said: the column then names every
# cell in order, and the viewer refuses one of another length).
.field_push_params <- function(values, key, n, cell_names) {
  cells <- NULL
  given <- names(values)
  if (!is.null(given) && !identical(given, cell_names)) {
    positions <- .pushed_positions(given, cell_names, "the column's names")
    order_of <- order(positions)
    values <- values[order_of]
    cells <- positions[order_of] - 1
    if (length(cells) == n) cells <- NULL
  } else if (!is.null(n) && length(values) != n) {
    .round_trip_refused("push-cell-count",
                        "The column has ", length(values), " ", .plural(length(values), "value"), " for the viewer's ", n, " ", .plural(n, "cell"),
                        "; give one per cell in order, or name them by cell.")
  }
  n_obs <- n %||% length(values)
  if (is.logical(values)) {
    # A logical column's labels are "false" and "true", in every language.
    labels <- ifelse(values, "true", "false")
    values <- factor(labels, levels = intersect(c("false", "true"), labels))
  }
  cells <- if (is.null(cells)) NULL else .typed_array(cells, "uint32")
  if (is.factor(values) || is.character(values)) {
    # Labels in code-point order, as a file holds them, whatever the computer's locale.
    factor_values <- if (is.factor(values)) values else factor(values, levels = .sort_code_points(unique(values[!is.na(values)])))
    categories <- levels(factor_values)
    if (length(categories) == 0L) .round_trip_refused("push-column-empty", "The column has no value to push.")
    type <- if (length(categories) < 255) "uint8" else if (length(categories) < 65535) "uint16" else "uint32"
    codes <- as.double(as.integer(factor_values) - 1L)
    codes[is.na(codes)] <- 2^(8 * .viewer_value_types[[type]]) - 1
    return(list(key = key, kind = "categorical", categories = as.list(categories), n_obs = n_obs, cells = cells,
                values = .typed_array(codes, type)))
  }
  if (!is.numeric(values)) .round_trip_refused("push-column-type", "Push labels (a factor, characters, TRUE/FALSE) or numbers.")
  if (any(is.infinite(values))) .round_trip_refused("push-column-infinite",
                                                    "The column holds an infinity; the viewer takes finite numbers (NA for no value).")
  if (any(abs(values) > .float32_max_magnitude, na.rm = TRUE)) {
    .round_trip_refused("push-column-float32", "The column holds a value beyond the float32 range the viewer takes (about 3.4e38); ",
                        "scale it first, or push its logarithm.")
  }
  list(key = key, kind = "continuous", categories = NULL, n_obs = n_obs, cells = cells,
       values = .typed_array(as.double(values), "float32"))
}

# The embedding.push parameters of one embedding: a matrix of one row of 2 or 3
# coordinates per cell in order, or one with row names that name the viewer's
# cells (some or all; a cell not named has no position). Rows go one after
# another as float32, NaN for a coordinate that is NA.
.embedding_push_params <- function(values, key, n, cell_names) {
  if (is.data.frame(values)) values <- as.matrix(values)
  if (!is.matrix(values) || !is.numeric(values)) {
    .round_trip_refused("push-embedding-type", "Push an embedding as a numeric matrix: one row of 2 or 3 coordinates per cell.")
  }
  if (!ncol(values) %in% c(2L, 3L)) .round_trip_refused("push-embedding-width",
                                                        "An embedding has 2 or 3 coordinates a cell; this one has ", ncol(values), ".")
  cells <- NULL
  given <- rownames(values)
  if (!is.null(given) && !identical(given, cell_names)) {
    positions <- .pushed_positions(given, cell_names, "the embedding's row names")
    order_of <- order(positions)
    values <- values[order_of, , drop = FALSE]
    cells <- positions[order_of] - 1
    if (length(cells) == n) cells <- NULL
  } else if (!is.null(n) && nrow(values) != n) {
    .round_trip_refused("push-cell-count",
                        "The embedding has ", nrow(values), " ", .plural(nrow(values), "row"), " for the viewer's ", n, " ", .plural(n, "cell"),
                        "; give one per cell in order, or name the rows by cell.")
  }
  if (any(abs(values) > .float32_max_magnitude, na.rm = TRUE)) {
    .round_trip_refused("push-embedding-infinite", "The embedding holds an infinity, or a coordinate beyond the float32 range the viewer ",
                        "takes (about 3.4e38); it takes finite coordinates (NA for no position).")
  }
  rows <- as.double(t(values))
  rows[is.na(rows)] <- NaN
  list(key = key, n_obs = n %||% nrow(values), cells = if (is.null(cells)) NULL else .typed_array(cells, "uint32"),
       dimensions = ncol(values), values = .typed_array(rows, "float32"))
}

# The graph.push parameters of one neighbor graph over every cell in order: a
# sparse or dense square matrix, in compressed rows (the columns of its
# transpose), stored zeros left out, uint32 row starts and neighbors and
# float32 weights. Rows and columns that name their cells are read by the names;
# a side without them lists the cells as the other does. The viewer checks the
# rest (symmetric, weights finite and not negative).
.graph_push_params <- function(graph, key, n, cell_names) {
  if (!inherits(graph, "Matrix") && !.is_base_numeric_matrix(graph)) {
    .round_trip_refused("push-graph-type", "Push a neighbor graph as a sparse or dense square matrix (a Seurat Graph, a dgCMatrix).")
  }
  matrix <- .as_dgcmatrix(graph)
  if (nrow(matrix) != ncol(matrix) || (!is.null(n) && nrow(matrix) != n)) {
    .round_trip_refused("push-graph-shape",
                        "The graph is ", nrow(matrix), " by ", ncol(matrix), " and the viewer's dataset has ", n %||% nrow(matrix), " ",
                        .plural(n %||% nrow(matrix), "cell"), ": a neighbor graph has a row and a column a cell.")
  }
  given <- list(rownames(matrix) %||% colnames(matrix), colnames(matrix) %||% rownames(matrix))
  if (!is.null(given[[1L]])) {
    at <- lapply(given, function(names) {
      if (identical(names, cell_names)) TRUE else order(.pushed_positions(names, cell_names, "the graph's row and column names"))
    })
    if (!isTRUE(at[[1L]]) || !isTRUE(at[[2L]])) matrix <- matrix[at[[1L]], at[[2L]], drop = FALSE]
  }
  rows <- Matrix::drop0(Matrix::t(matrix))
  list(key = key, n_obs = nrow(matrix), cells = NULL, indptr = .typed_array(as.double(rows@p), "uint32"),
       indices = .typed_array(as.double(rows@i), "uint32"), data = .typed_array(as.double(rows@x), "float32"))
}

# The cells of the dataset this viewer serves: read by R, or reported by the
# viewer (its ready event); NULL before either.
.dataset_cell_count <- function(viewer) viewer$n_cells %||% viewer$ready$n_obs

# A column of the object as the viewer's field.push action: codes into its
# categories (a factor, characters, TRUE/FALSE) or float32 numbers, sent at
# once (or when the viewer's channel opens). Nothing waits for the viewer.
cellucid_push <- function(viewer, values, key = NULL) {
  .require_viewer(viewer)
  if (is.null(key)) .round_trip_refused("push-name-missing", "Name the field in the viewer: key = \"...\".")
  key <- .validate_required_string(trimws(key), "key")
  .act_push(viewer, "field.push", .field_push_params(values, key, .dataset_cell_count(viewer), viewer$cell_names),
            "cellucid_push()", names(values))
}

# An embedding computed in R (a t-SNE, a UMAP with other parameters) as the
# viewer's embedding.push action, and a neighbor graph as its graph.push
# action: the viewer keeps each as it keeps one it computed. Sent at once (or
# when the viewer's channel opens). Help page: man/cellucid_push_embedding.Rd.
cellucid_push_embedding <- function(viewer, values, key) {
  .require_viewer(viewer)
  if (missing(key) || is.null(key)) .round_trip_refused("push-name-missing", "Name the embedding in the viewer: key = \"X_tsne\".")
  key <- .validate_required_string(trimws(key), "key")
  .act_push(viewer, "embedding.push", .embedding_push_params(values, key, .dataset_cell_count(viewer), viewer$cell_names),
            "cellucid_push_embedding()", .supplied_row_names(values))
}

cellucid_push_graph <- function(viewer, graph, key) {
  .require_viewer(viewer)
  if (missing(key) || is.null(key)) .round_trip_refused("push-name-missing", "Name the graph in the viewer: key = \"connectivities\".")
  key <- .validate_required_string(trimws(key), "key")
  .act_push(viewer, "graph.push", .graph_push_params(graph, key, .dataset_cell_count(viewer), viewer$cell_names),
            "cellucid_push_graph()", rownames(graph) %||% colnames(graph))
}

# Send a push, keeping on its request how it is matched to the viewer's cells
# (cellucid_action_result() adds it to the answer as `matched`): "name", by
# the names `given`; "position", one value a cell in order, without names.
.act_push <- function(viewer, action, params, caller, given) {
  request <- .act(viewer, action, params, caller)
  record <- get("record", envir = request, inherits = FALSE)
  record$matched <- if (is.null(given)) "position" else "name"
  invisible(request)
}
