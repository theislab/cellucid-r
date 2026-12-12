# A Marker genes result as scanpy keeps one, uns['rank_genes_groups'] (what
# sc.tl.rank_genes_groups(..., pts = TRUE) writes), in R: what an apply
# writes for each Marker genes result of the step, where the object keeps
# what an AnnData keeps in uns (Seurat misc, metadata(x), a data frame's
# attributes). The web app's app/analysis/shared/rank-genes-groups.js makes
# the same record for its copy, and cellucid-python's
# anndata_session/_rank_genes_groups.py for its apply; the three are compared
# with the golden history's expected records (apply.analyses).
#
# - params: groupby, reference ("rest", or the reference group's name),
#   method and corr_method in scanpy's words (.scanpy_names(), the web app's
#   table as a shared file), use_raw (the result read the
#   raw matrix) and layer (the layer it read; absent when none).
# - names, scores, logfoldchanges, pvals, pvals_adj: what an AnnData holds
#   as record arrays, held as R holds a record array: a data frame, one
#   column a tested group (its name), one row a gene of the result. A
#   group's rows are its tested genes by score, highest first (scanpy's order
#   without rankby_abs; a tie, or a score that is not a number, to the gene
#   first in the dataset), then the genes it has no test for, in dataset
#   order, with NaN statistics. names holds each gene's var index name;
#   scores and logfoldchanges are float32 values, the p-values float64.
# - pts (and pts_rest when the reference is the rest): data frames of the
#   genes (row names, the var index) by the tested groups, the share of a
#   group's cells (of the rest's) in which the gene is non-zero: the
#   result's percents over 100.
#
# The markers' own statistics scanpy has no key for (AUROC, a small group's
# fate) are not written.

.rank_genes_groups_key <- "rank_genes_groups"

# The result's test and correction in scanpy's words: list(methods,
# corrections), each a character vector named by Cellucid's word
# (inst/rank_genes_groups_names.json, the web app's SCANPY_METHODS and
# SCANPY_CORRECTIONS).
.scanpy_names <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) {
      document <- .read_json_file(system.file("rank_genes_groups_names.json", package = "cellucid", mustWork = TRUE))
      tables <- document[c("methods", "corrections")]
      if (!identical(document$schema, 1L) || !all(vapply(tables, function(table) is.list(table) && length(table) > 0L, logical(1L)))) {
        .abort("rank_genes_groups_names.json is not the table of scanpy's names this version reads (schema 1); update the package.")
      }
      cached <<- lapply(tables, function(table) vapply(table, function(name) name, ""))
    }
    cached
  }
})

# `value`'s row of the table `table` ("methods", "corrections"), or NA.
.scanpy_name <- function(table, value) {
  names <- .scanpy_names()[[table]]
  if (.is_json_string(value) && value %in% names(names)) unname(names[[value]]) else NA_character_
}

# A value the decoded result holds as absent: null, or undefined.
.result_absent <- function(value) is.null(value) || inherits(value, "cellucid_undefined")

# Doubles rounded to float32, as a Float32Array holds them.
.as_float32 <- function(values) {
  readBin(writeBin(as.double(values), raw(), size = 4L, endian = "little"), "double", n = length(values), size = 4L,
          endian = "little")
}

# The cells a Marker genes result was computed on, and whether they were the
# cells genes were read for (a cell-major file's gene sample). Against the
# rest, every cell of its groups; against a group, the tested groups' cells
# and that group's.
.markers_computed_on <- function(result) {
  groups <- result$stats$groups
  against <- any(vapply(groups, function(group) isTRUE(group$reference), logical(1L)))
  cells <- 0
  for (group in groups) if (!against || isTRUE(group$tested) || isTRUE(group$reference)) cells <- cells + as.double(group$cellCount)
  list(cells = cells, gene_sample = !.result_absent(result$metadata$geneSample))
}

# The matrix a value names ("X", "raw", "layer:<name>"): list(slot, key).
.matrix_ref <- function(value) {
  if (identical(value, "X") || identical(value, "raw")) return(list(slot = value, key = NULL))
  if (.is_json_string(value) && startsWith(value, "layer:") && nchar(value) > 6L) return(list(slot = "layers", key = substring(value, 7L)))
  .abort("An expression matrix is \"X\", \"raw\" or \"layer:<name>\", not ", format(value), ".")
}

# The record of a Marker genes result (its payload decoded: stats and
# metadata). `matrix`: the matrix it read ("X", "raw", "layer:<name>"; the
# mapped one resolved); `id_of`: a gene's var index name from the name the
# result holds; `groupby`: the obs column it grouped by as the object
# written names it (a column the same apply renames, or an earlier one did:
# .column_names_after), the result's own groupBy by default.
.rank_genes_groups_of <- function(result, matrix, id_of = identity, groupby = result$metadata$groupBy) {
  stats <- result$stats
  metadata <- result$metadata
  method <- .scanpy_name("methods", metadata$method)
  if (is.na(method)) .abort("A Marker genes result tested with '", format(metadata$method), "' has no scanpy name.")
  corr <- .scanpy_name("corrections", metadata$correction)
  if (is.na(corr)) .abort("A Marker genes result corrected with '", format(metadata$correction), "' has no scanpy name.")
  read <- .matrix_ref(matrix)
  groups <- stats$groups
  reference <- Filter(function(group) isTRUE(group$reference), groups)
  params <- list(
    groupby = groupby,
    reference = if (length(reference) == 0L) "rest" else as.character(reference[[1L]]$groupName),
    method = method,
    use_raw = identical(read$slot, "raw")
  )
  if (identical(read$slot, "layers")) params$layer <- read$key
  params$corr_method <- corr
  ids <- vapply(unlist(stats$genes), function(gene) id_of(gene), "", USE.NAMES = FALSE)
  fields <- list(names = list(), scores = list(), logfoldchanges = list(), pvals = list(), pvals_adj = list())
  pts <- list()
  pts_rest <- list()
  for (index in seq_along(groups)) {
    group <- groups[[index]]
    if (!isTRUE(group$tested)) next
    name <- as.character(group$groupName)
    p_values <- as.double(stats$pValuesByGroup[[index]])
    scores <- as.double(stats$scoresByGroup[[index]])
    tested <- which(!is.nan(p_values))
    key <- ifelse(is.nan(scores[tested]), -Inf, scores[tested])
    tested <- tested[order(-key, tested, method = "radix")]
    order <- c(tested, which(is.nan(p_values)))
    in_order <- function(values) c(as.double(values)[tested], rep(NaN, length(order) - length(tested)))
    fields$names[[name]] <- ids[order]
    fields$scores[[name]] <- .as_float32(in_order(stats$scoresByGroup[[index]]))
    fields$logfoldchanges[[name]] <- .as_float32(in_order(stats$log2FoldChangeByGroup[[index]]))
    fields$pvals[[name]] <- in_order(stats$pValuesByGroup[[index]])
    fields$pvals_adj[[name]] <- in_order(stats$adjustedPValuesByGroup[[index]])
    pts[[name]] <- as.double(stats$pctInByGroup[[index]]) / 100
    pts_rest[[name]] <- as.double(stats$pctRefByGroup[[index]]) / 100
  }
  frame <- function(columns, row_names = NULL) {
    structure(columns, class = "data.frame",
              row.names = if (is.null(row_names)) .set_row_names(length(ids)) else row_names)
  }
  record <- list(params = params)
  for (field in names(fields)) record[[field]] <- frame(fields[[field]])
  record$pts <- frame(pts, ids)
  if (length(reference) == 0L) record$pts_rest <- frame(pts_rest, ids)
  record
}

# Why a record cannot be written as a file holds it, in the web app's and
# cellucid-python's words (a group's pts column is a path in a file; a data
# frame's index names each gene once), or NULL when it can.
.rank_genes_groups_unwritable <- function(record) {
  groups <- names(record$pts)
  for (at in seq_along(groups)) {
    group <- groups[[at]]
    portable <- tryCatch({
      .validate_element_key(group, "The group")
      TRUE
    }, error = function(error) FALSE)
    if (!portable || identical(group, "_index") || tolower(group) %in% tolower(groups[seq_len(at - 1L)])) {
      return(paste0("The group \"", group, "\" cannot be a column name in a file (a / \\ < > : \" | ? *, a name a file system reserves, ",
                    "or one that differs from another group only in letter case): rename the category, then run Marker genes again."))
    }
  }
  genes <- rownames(record$pts)
  twice <- genes[duplicated(genes)]
  if (length(twice) > 0L) {
    return(paste0("The gene \"", twice[[1L]], "\" is named twice in the var names of the matrix it read; scanpy's record names each gene once."))
  }
  NULL
}
