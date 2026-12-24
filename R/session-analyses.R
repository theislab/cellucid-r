# The analysis results of a step that an apply writes where the object keeps
# what an AnnData keeps in uns (Seurat misc, metadata(x), a data frame's
# attributes): each result of a kind of .analysis_kinds() as its record, a
# Marker genes result as scanpy's uns['rank_genes_groups']
# (R/rank-genes-groups.R), an Enrichment result as uns['enrichment']
# (R/enrichment-record.R), the next of a kind under rank_genes_groups_2, and
# so on. The web app's "Save AnnData with this state..."
# (app/history/exports/anndata-copy.js,
# app/analysis/shared/analysis-records.js) and cellucid-python's
# anndata_session/_analyses.py write the same rows and records
# (tests/testthat/fixtures/history_golden/history_golden.expected.json,
# apply.sequence and apply.analyses).
#
# - Rows: one analysis-result row a result (domain analysis), before the
#   domain's presentation row, whose note then says that the results went
#   (.apply_analysis_note). A key is the first of rank_genes_groups,
#   rank_genes_groups_2, ... that the object does not hold of its own
#   (letter case folded) and that no computed element of the same apply
#   writes. Its cells are the cells the result was computed on, an
#   enrichment's those of the result it read. Its note says them when they
#   are not every cell of the object, and the values it was tested on when
#   they are not those its matrix stores.
# - Statuses: write (the key is not one an earlier apply wrote); unchanged
#   (an earlier apply wrote it, and it holds the same values: compared, not
#   hashed); replace (other values, with overwrite); not-applied: other
#   values without it, a result the session left out or of another layout, a
#   group of no name of its own, numbered clusters another run has replaced
#   since; remove: a result an earlier apply wrote, of numbered clusters this
#   one writes others over.
# - What was written is recorded in the object's cellucid record (analyses:
#   a list of the history model's AppliedAnalysis, list(kind, key, code,
#   provenance), the code the version of the app's behind it, the provenance
#   the cells it was computed on, the matrix it read and the values it made of
#   it; of numbered clusters, clusters too, which they are):
#   cellucid_analyses_applied() reads it.

# The analyses whose results an object keeps, by the kind an envelope
# carries (the web app's ANALYSIS_RECORDS): each its title as its panel
# names it, the uns key of its record, what refuses a payload its record
# cannot be made of (check), the cells, the matrix and its values it was
# computed on (computed_on), the column its groups are of, or NULL
# (grouped_by), and by what the object calls that column and those groups why
# no record can name them, or NULL (nameless), and the record itself
# (record_of). An enrichment names its groups in its rows, which take any text.
.analysis_kinds <- function() {
  list(
    markers = list(title = "Marker genes", key = .rank_genes_groups_key, check = .check_markers, computed_on = .markers_computed_on,
                   grouped_by = .markers_grouped_by, nameless = .rank_genes_groups_nameless, record_of = .rank_genes_groups_of),
    enrichment = list(title = "Enrichment", key = .enrichment_key, check = .check_enrichment, computed_on = .enrichment_computed_on,
                      grouped_by = .enrichment_grouped_by, nameless = function(result, group_names) NULL, record_of = .enrichment_of)
  )
}

.apply_analysis_note <- "The Marker genes and Enrichment results are written in uns; the other analyses' settings and results are presentation."
# Why a result a shared session left out is not written, and one not of the
# layout this version reads.
.apply_analysis_left_out_note <- function(title) {
  paste0("Only its settings are here: the session left its result out (Save\u2026 \u203a Results: Compute on open). ",
         "Run ", title, " again, then save the AnnData again.")
}
.apply_analysis_unread_note <- function(title) {
  paste0("This ", title, " result is not one this version reads; run ", title, " again, then save the AnnData again.")
}
.apply_owned_analysis_note <- function(key) paste0("An earlier apply wrote uns['", key, "'] from another result; overwrite replaces it.")
.apply_replaced_analysis_note <- "Written by an earlier apply from another result; replaced."
.apply_computed_on_note <- function(cells, n, gene_sample) {
  paste0("Computed on ", .format_count(cells), " of the ", .format_count(n), " ", .plural(n, "cell"),
         if (gene_sample) " (the cells genes were read for)", ".")
}

# A total each cell is scaled to, exactly, its thousands grouped: "10,000",
# "2,471.5" (the web app's targetSumWords).
.total_words <- function(total) {
  text <- .js_numbers(as.double(total))
  if (grepl("e", text, fixed = TRUE)) return(text)
  parts <- strsplit(text, ".", fixed = TRUE)[[1L]]
  paste(c(.format_count(as.double(parts[[1L]])), parts[-1L]), collapse = ".")
}

# The values a result was tested on, from its record's provenance; NULL for
# the values as the matrix stores them.
.apply_tested_on_note <- function(provenance) {
  values <- provenance$values
  if (is.null(values)) return(NULL)
  read <- .matrix_ref(provenance$matrix)
  name <- switch(read$slot, raw = "raw.X", layers = paste0("layers['", read$key, "']"), read$slot)
  if (!is.null(provenance$modality)) name <- paste0("mod['", provenance$modality, "'].", name)
  if (!isTRUE(values$normalize)) return(paste0("Tested on ", name, " after log1p."))
  if (identical(values$target$rule, "clr")) return(paste0("Tested on the CLR of ", name, "."))
  total <- .total_words(values$target$sum)
  if (identical(values$target$rule, "median")) total <- paste0("the median (", total, ")")
  paste0("Tested on ", name, " normalized to ", total, if (!is.null(values$totals)) paste0(" by obs['", values$totals, "']"),
         if (isTRUE(values$log1p)) ", then log1p", ".")
}

# What the fold changes of a result are made of, from its record's
# provenance, where a reader of the object could take them for others: a log1p
# undone that the object's file does not record, or none undone, and whether
# somebody said it; else NULL.
.apply_fold_change_note <- function(provenance) {
  change <- provenance$fold_change
  if (is.null(change)) return(NULL)
  said <- if (identical(change$by, "set")) ", as set in Cellucid's Data mapping" else ""
  if (identical(change$mode, "stored")) {
    return(paste0("Its fold changes are the log2 ratio of the means of the values as tested: no log1p was undone", said, "."))
  }
  if (identical(change$mode, "log1p") && identical(change$by, "set")) {
    base <- if (is.null(change$base)) "e" else .js_numbers(as.double(change$base))
    return(paste0("Its fold changes undo log1p (base ", base, ")", said, "; the file does not say it."))
  }
  if (identical(change$mode, "log1p") && identical(change$by, "assumed")) {
    return(paste("Its fold changes undo log1p (base e), which the file does not record: the values are not counts",
                 "and were taken for log1p ones, as scanpy takes them."))
  }
  NULL
}

# The values a result was computed from (its metadata's values, the web
# app's ValuesRecord) as its record's provenance says them (the history
# model's AnalysisValues); NULL for the values as stored.
.values_read <- function(record) {
  if (.result_absent(record)) return(NULL)
  target <- record$target
  list(normalize = record$normalize, log1p = record$log1p,
       target = if (!is.null(target)) list(rule = target$rule, sum = target$sum, cells = target$cells),
       totals = record$field)
}

# The analysis results earlier applies wrote into the object (its cellucid
# record's analyses: a list of the history model's AppliedAnalysis, oldest
# first).
cellucid_analyses_applied <- function(data) .applied_records(data, "analyses", "AppliedAnalysis", .analysis_record_json)

# An entry of the record as the model checks it: the keys R's lists drop
# with a NULL put back.
.analysis_record_json <- function(entry) {
  entry$provenance[c("scope", "modality", "values")] <- list(entry$provenance$scope, entry$provenance$modality, entry$provenance$values)
  if (!is.null(entry$provenance$values)) {
    values <- entry$provenance$values
    entry$provenance$values[c("target", "totals")] <- list(values$target, values$totals)
    if (!is.null(values$target)) entry$provenance$values$target["cells"] <- list(values$target$cells)
  }
  change <- entry$provenance$fold_change
  if (is.null(change)) entry$provenance["fold_change"] <- list(NULL)
  else entry$provenance$fold_change[c("base", "by")] <- list(change$base, change$by)
  entry
}

# The results of an analysis value that an apply writes, in its order: the
# docked panel's by .analysis_kinds(), then each window's, window 1 first;
# each as the value holds it (an envelope, or the record of one left out).
.apply_analysis_results <- function(value) {
  kinds <- names(.analysis_kinds())
  held <- function(holders) {
    results <- unname(lapply(holders, function(holder) holder$result))
    Filter(function(result) is.list(result) && .is_json_string(result$kind) && result$kind %in% kinds, results)
  }
  docked <- held(value$docked$modes)
  c(docked[order(match(vapply(docked, function(result) result$kind, ""), kinds))], held(value$windows))
}

# A gene's var index name, from the name a result holds: one of the `mapped`
# matrix names its genes as the data mapping shows them, or as the person
# `called` them at the step (their names, by those); one of another matrix
# holds the index names already. A name a person gave one gene and the
# mapping another is the one shown under it.
.apply_gene_id_of <- function(view, mapping, called, mapped) {
  if (!mapped) return(identity)
  modality <- .session_modality(view, mapping)
  if (is.null(modality)) return(identity)
  shown <- .session_all_gene_names(view, mapping)
  index <- .modality_gene_names(modality)
  renamed <- match(names(called), shown)
  shown <- c(unname(called)[!is.na(renamed)], shown)
  index <- c(index[renamed[!is.na(renamed)]], index)
  function(name) {
    at <- match(name, shown)
    if (is.na(at)) name else index[[at]]
  }
}

# One analysis-result row a result of the step's analysis value `value` that
# an apply writes, and the records it writes for them (rows, uns, and
# record, what the object's cellucid record's analyses becomes, NULL as it
# is). `taken`: the uns keys the computed elements write; `id_of(mapped)`: a
# gene's var index name from its name in a result (`mapped`: of the mapped
# matrix, .apply_gene_id_of()); `names`: what the object's own records call
# columns and their categories once the apply is made (.grouping_names()): one
# it holds is compared as the apply leaves it; `names_of`: what the column a
# result's groups are of and those groups are called there (.group_names_of()).
# A result whose groups are numbered clusters is written only beside those
# (`clusters`, .clusters_after()), and its entry in the object's record says
# which they are: the apply that writes others over them takes it off the object
# ("remove", NULL among the records).
.apply_analyses <- function(value, data, overwrite, taken, id_of, names = .grouping_names(), clusters = NULL, names_of = identity) {
  earlier <- cellucid_analyses_applied(data)
  listed <- vapply(earlier, function(entry) entry$key, "")
  own <- tolower(setdiff(.object_uns_keys(data), listed))
  used <- tolower(taken)
  n <- length(.object_cells(data))
  rows <- list()
  uns <- list()
  wrote <- list()
  # By key, the clusters of each result the object holds already, as the step says them.
  same <- list()
  next_key <- function(first) {
    number <- 1L
    repeat {
      key <- if (number == 1L) first else paste0(first, "_", number)
      number <- number + 1L
      if (tolower(key) %in% c(own, used)) next
      used <<- c(used, tolower(key))
      return(key)
    }
  }
  row <- function(name, status, note = NA_character_, cells = NA_integer_) {
    .apply_row("analysis-result", "analysis", paste0("uns/", name), status, cells = cells, note = note)
  }
  planned <- function(envelope) {
    kind <- .analysis_kinds()[[envelope$kind]]
    if (.analysis_left_out(envelope)) return(row(kind$key, "not-applied", .apply_analysis_left_out_note(kind$title)))
    result <- tryCatch({
      result <- .read_result_envelope(envelope, envelope$kind)
      kind$check(result)
      result
    }, error = function(error) NULL)
    if (is.null(result)) return(row(kind$key, "not-applied", .apply_analysis_unread_note(kind$title)))
    read <- kind$computed_on(result)
    cells <- as.integer(read$cells)
    gene_sample <- isTRUE(read$geneSample)
    grouped <- kind$grouped_by(result)
    # By its whole name: `$` takes the `columns` of a computed table for it.
    column <- grouped[["column"]]
    read_of <- if (!.result_absent(column$of)) column$of
    if (!is.null(read_of)) {
      others <- clusters$read(.shown_name(column$key, if (!.result_absent(column$modality)) column$modality), read_of)
      if (!is.null(others)) return(row(kind$key, "not-applied", others, cells))
    }
    called <- if (!is.null(grouped)) names_of(grouped)[c("groupby", "groups")]
    nameless <- kind$nameless(result, called$groups)
    if (!is.null(nameless)) return(row(kind$key, "not-applied", nameless, cells))
    record <- do.call(kind$record_of, c(list(result, id_of(read$mapped)), called))
    # A record of a group no file has a column for is written without its shares, and its note says so.
    left_out <- .rank_genes_groups_shares_left_out(record)
    if (!is.null(left_out)) record[c("pts", "pts_rest")] <- NULL
    key <- next_key(kind$key)
    open <- envelope$provenance$cells
    provenance <- list(
      cells = cells,
      scope = if (is.null(open) || identical(open$open, open$of)) NULL else open$digest,
      gene_sample = gene_sample,
      matrix = read$matrix,
      modality = read$modality,
      values = .values_read(read$values),
      fold_change = if (!.result_absent(read$foldChange)) list(mode = read$foldChange$mode, base = read$foldChange$base, by = read$foldChange$by)
    )
    note <- c(if (cells != n) .apply_computed_on_note(cells, n, gene_sample), .apply_tested_on_note(provenance), .apply_fold_change_note(provenance), left_out)
    note <- if (is.null(note)) NA_character_ else paste(note, collapse = " ")
    numbered <- if (!is.null(read_of)) list(groups = called$groupby, of = read_of)
    write <- function(status, why) {
      uns[[key]] <<- record
      wrote[[key]] <<- c(list(kind = envelope$kind, key = key, code = envelope$provenance$code, provenance = provenance),
                         if (!is.null(numbered)) list(clusters = numbered))
      row(key, status, why, cells)
    }
    if (!key %in% listed) {
      write("write", note)
    } else if (identical(.renamed_grouping(.object_uns(data, key), names$columns, names$held), record)) {
      same[key] <<- list(numbered)
      row(key, "unchanged", note, cells)
    } else if (overwrite) {
      write("replace", paste(c(.apply_replaced_analysis_note, left_out), collapse = " "))
    } else {
      row(key, "not-applied", .apply_owned_analysis_note(key), cells)
    }
  }
  for (envelope in .apply_analysis_results(value)) rows[[length(rows) + 1L]] <- planned(envelope)
  # What the object holds from an earlier apply, by clusters this one writes others over, is taken off it.
  entries <- list()
  for (entry in earlier) {
    key <- entry$key
    if (key %in% names(wrote)) {
      entries[[length(entries) + 1L]] <- wrote[[key]]
      next
    }
    if (key %in% names(same)) {
      entry$clusters <- same[[key]]
    } else if (!is.null(entry$clusters)) {
      note <- if (key %in% .object_uns_keys(data)) clusters$held(entry$clusters$groups, entry$clusters$of)
      if (!is.null(note)) {
        rows[[length(rows) + 1L]] <- row(key, "remove", note)
        uns[key] <- list(NULL)
        next
      }
      entry <- .analysis_renamed(entry, names$columns)
    }
    entries[[length(entries) + 1L]] <- entry
  }
  if (length(wrote) == 0L && identical(entries, earlier)) return(list(rows = rows, uns = uns, record = NULL))
  list(rows = rows, uns = uns, record = .analyses_checked(c(entries, unname(wrote[setdiff(names(wrote), listed)]))))
}

# The object's record of analyses where columns get new names (`columns`) and
# nothing else changes: each result's clusters by the name of their column
# then. NULL: the record stays as it is.
.analyses_renamed <- function(data, columns) {
  earlier <- cellucid_analyses_applied(data)
  entries <- lapply(earlier, .analysis_renamed, columns)
  if (!identical(entries, earlier)) .analyses_checked(entries)
}

# An entry of it, the column of its numbered clusters by its name in `columns`.
.analysis_renamed <- function(entry, columns) {
  groups <- entry$clusters$groups
  if (!is.null(groups) && groups %in% names(columns)) entry$clusters$groups <- columns[[groups]]
  entry
}

.analyses_checked <- function(entries) {
  for (at in seq_along(entries)) {
    .history_check_record("AppliedAnalysis", .analysis_record_json(entries[[at]]), paste0("analyses[", at - 1L, "]"))
  }
  entries
}
