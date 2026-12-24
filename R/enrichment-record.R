# An Enrichment result as an object keeps one, uns['enrichment'], in R: what
# an apply writes for each Enrichment result of the step, where the object
# keeps what an AnnData keeps in uns (Seurat misc, metadata(x), a data
# frame's attributes). The web app's
# app/analysis/enrichment/enrichment-record.js makes the same record for its
# copy, and cellucid-python's anndata_session/_enrichment.py for its apply;
# the three are compared with the golden history's expected records
# (apply.analyses).
#
# - params: method ("gsea", "ora" or "ulm"), source ("markers", "differential"
#   or "programs") with what that read, a Marker genes result's obs column
#   (groupby, named, as every group is, as the object written names it), a
#   contrast (contrast: "T cells vs B cells") or the obsm table of the gene
#   programs (programs), and the options that decided the numbers, a gene
#   list's with the filters its genes passed.
# - gene_sets (network for an activity): the library file, its version,
#   license and citation, and which of its genes the data have, as a computed
#   activity's record keeps them.
# - table: a data frame, a row a group and set, named "0", "1", ... as the
#   others name them: the group, the set, its numbers by the names of the
#   viewer's CSV, and the genes that make it, ";" apart, by their var index
#   names: a ranking's leading edge, a list's genes that are in the set, a
#   source's targets that pull its score its way. A group's sets stand
#   strongest first. A number there is none of is NaN.
#
# The names of the options and of the numbers, and the array of a result
# that holds each, are the web app's (inst/enrichment_record.json, a shared
# file).

.enrichment_key <- "enrichment"

# inst/enrichment_record.json: by what an enrichment reads its lists from, the
# name in params of what that read (sources); the options' and the filters'
# names there by the web app's keys (options, filters), and by method the array of a
# column that holds each number of a set (numbers), the one a group's sets
# are ordered by (effects) and what the library file is under (library).
.enrichment_names <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) {
      document <- .read_json_file(system.file("enrichment_record.json", package = "cellucid", mustWork = TRUE))
      tables <- document[c("sources", "options", "filters", "numbers", "effects", "library")]
      if (!identical(document$schema, 1L) || !all(vapply(tables, function(table) is.list(table) && length(table) > 0L, logical(1L)))) {
        .round_trip_refused("apply-package-table",
                            "enrichment_record.json is not the table of an enrichment's names this version reads (schema 1); update the package.")
      }
      cached <<- tables
    }
    cached
  }
})

# Refuse a decoded Enrichment payload that does not hold what its record is
# made of.
.check_enrichment <- function(result) {
  source <- result$source
  holds <- .is_json_string(result$method) && result$method %in% names(.enrichment_names()$numbers) &&
    is.list(source) && .is_json_string(source$analysis) && source$analysis %in% names(.enrichment_names()$sources) && .is_json_string(source$of) &&
    is.list(source$read) && .is_json_string(source$read$matrix) &&
    (if (identical(source$analysis, "programs")) .result_absent(source$foldChange) else .says_fold_change(source$foldChange)) &&
    is.list(result$library) && is.list(result$library$record) && is.list(result$parameters) && length(result$genes) > 0L &&
    is.list(result$sets) && length(result$sets$names) > 0L && is.list(result$columns) && length(result$columns) > 0L
  if (!holds) .round_trip_refused("apply-result-content",
                                  "An enrichment result must hold its method, what it read, its library file, its sets and its columns")
  .enrichment_grouped_by(result)
}

# Each column of an enrichment by its name there.
.enrichment_groups <- function(result) vapply(result$columns, function(column) as.character(column$name), "")

# The column the groups of an enrichment are of, a group a column of the
# result (.grouped_by()), or for gene programs the table they are the columns
# of: list(groupby, its name; result, the id of the computed result it is of;
# columns, each group's column at that run; groups, what it was called at this
# one). NULL for one of a contrast, whose sides are any cells.
.enrichment_grouped_by <- function(result) {
  source <- result$source
  if (identical(source$analysis, "programs")) {
    columns <- lapply(result$columns, function(column) column$id)
    if (!.is_json_string(source$result) || !all(vapply(columns, .is_json_string, TRUE))) {
      .round_trip_refused("apply-result-content", "An enrichment of gene programs must say the result they are of, and which program each column is")
    }
    return(list(groupby = source$of, result = source$result, columns = unlist(columns), groups = .enrichment_groups(result)))
  }
  if (!identical(source$analysis, "markers")) return(NULL)
  .grouped_by(result$source$of, result$source$grouping, .enrichment_groups(result), lapply(result$columns, function(column) column$category))
}

# What the result an enrichment read was computed on, as
# .markers_computed_on() says it.
.enrichment_computed_on <- function(result) {
  c(result$source$read[c("cells", "geneSample", "matrix", "modality", "values")], result$source["foldChange"],
    mapped = identical(result$source$matrix, "mapped"))
}

# The places of a column's table, its sets strongest first: those a
# ranking's first draws could not tell from chance by effect, then the
# others by p-value and by effect, then those with no p-value; a tie in the
# table's order.
.strongest_first <- function(column, effect) {
  p <- as.double(column$p)
  told <- if (.result_absent(column$refined)) logical(length(p)) else as.double(column$refined) == 1
  rank <- ifelse(told, 0, ifelse(is.nan(p), 2, 1))
  strength <- abs(as.double(effect))
  strength[is.nan(strength)] <- 0
  order(rank, ifelse(rank == 1, p, 0), -strength, method = "radix")
}

# The genes that make a set of a column's table, by its place there, the one
# that weighs most first, as places in the result's genes: a function of the
# place.
.genes_behind <- function(result, column) {
  sets <- result$sets
  values <- as.double(column$values)
  set_of <- as.integer(column$set) + 1L
  if (identical(result$method, "ulm")) {
    edges_of <- split(seq_along(sets$source), factor(as.double(sets$source) + 1, levels = seq_along(sets$names)))
    genes <- as.integer(sets$gene) + 1L
    weights <- as.double(sets$weight)
    scores <- as.double(column$score)
    return(function(place) {
      edges <- edges_of[[set_of[[place]]]]
      pull <- weights[edges] * values[genes[edges]] * sign(scores[[place]])
      in_order <- order(-pull, genes[edges], method = "radix")
      genes[edges][in_order[which(pull[in_order] > 0)]]
    })
  }
  starts <- as.double(sets$setStart)
  members <- as.integer(sets$setGene) + 1L
  genes_of <- function(place) members[seq.int(starts[[set_of[[place]]]] + 1, length.out = starts[[set_of[[place]] + 1L]] - starts[[set_of[[place]]]])]
  if (identical(result$method, "ora")) {
    listed <- as.double(column$state) == 2
    return(function(place) {
      genes <- genes_of(place)
      genes <- genes[listed[genes]]
      genes[order(-abs(values[genes]), genes, method = "radix")]
    })
  }
  ranked <- which(is.finite(values))
  ranked <- ranked[order(-values[ranked], method = "radix")]
  place_of <- rep(NA_integer_, length(values))
  place_of[ranked] <- seq_along(ranked)
  edge <- as.double(column$edge)
  es <- as.double(column$es)
  function(place) {
    places <- sort(place_of[genes_of(place)], decreasing = !(es[[place]] > 0))
    ranked[places[seq_len(min(edge[[place]], length(places)))]]
  }
}

# The record of an Enrichment result (its payload decoded and checked).
# `id_of`: a gene's var index name from the name the result holds; `groupby`:
# the obs column its groups are of as the object written names it, or what else
# it read; `groups`: each column of the result as that column's categories, or
# the table's columns, are called there
# (.group_names_of()); by default the result's own names, those of the run.
.enrichment_of <- function(result, id_of = identity, groupby = result$source$of, groups = .enrichment_groups(result)) {
  names <- .enrichment_names()
  method <- result$method
  source <- result$source
  numbers <- names$numbers[[method]]
  genes <- vapply(unlist(result$genes), function(gene) id_of(gene), "", USE.NAMES = FALSE)
  sets <- as.character(unlist(result$sets$names))
  parts <- .mapply(function(column, name) {
    in_order <- .strongest_first(column, column[[names$effects[[method]]]])
    genes_of <- .genes_behind(result, column)
    c(
      list(group = rep(name, length(in_order)), set = sets[as.integer(column$set)[in_order] + 1L]),
      lapply(numbers, function(array) as.vector(column[[array]])[in_order]),
      list(genes = vapply(in_order, function(place) paste(genes[genes_of(place)], collapse = ";"), ""))
    )
  }, list(result$columns, groups), NULL)
  table <- lapply(stats::setNames(nm = names(parts[[1L]])), function(name) unlist(lapply(parts, function(part) part[[name]]), use.names = FALSE))
  # The options under their names there, in the table's order: those the result holds.
  named <- function(held, table) {
    out <- lapply(stats::setNames(names(table), unlist(table)), function(key) if (is.list(held)) held[[key]])
    out[!vapply(out, .result_absent, logical(1L))]
  }
  library <- result$library$record
  # A list of text stays one of any length, as a computed result's record holds it.
  library$missing_genes <- as.list(library$missing_genes)
  stats::setNames(list(
    c(
      list(method = method, source = source$analysis),
      stats::setNames(list(groupby), names$sources[[source$analysis]]),
      named(result$parameters, names$options),
      named(result$filters, names$filters)
    ),
    library,
    structure(table, class = "data.frame", row.names = as.character(seq_along(table$group) - 1L))
  ), c("params", names$library[[method]], "table"))
}
