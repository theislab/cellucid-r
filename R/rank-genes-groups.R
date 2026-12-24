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
#   raw matrix) and layer (the layer it read; absent when none); for a
#   Wilcoxon result also tie_correct, whether ties count in its scores, as
#   scanpy's argument says it, and cellucid_pvals, its p-value convention
#   ("exact", whose scores are the z of the exact p-values, which scanpy has
#   no test for, "normal" or "normal_tie"). scanpy has no word there for the values
#   tested: the record of what an apply wrote and its row's note say them
#   (R/session-analyses.R).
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
#   result's percents over 100. A data frame named by its rows is what
#   every reader takes as scanpy's frame (zellkonverter, reticulate, the web
#   app's R reader), and its row names name each gene once: a record of a
#   gene the var names name twice is written without them (scanpy's,
#   cellucid-python's and the web app's name it each time, as a pandas index
#   may). Bioconductor's
#   DataFrame repeats row names, but no reader takes it as a frame: reticulate
#   (zellkonverter's SCE2AnnData) converts it to an R object anndata cannot
#   write, and the web app's R reader leaves an S4 object in uns unread; an
#   R object rarely names a gene twice (Seurat makes its feature names unique).
#
# The markers' own statistics scanpy has no key for (AUROC, a small group's
# fate) are not written.

.rank_genes_groups_key <- "rank_genes_groups"

# The result's test, correction and Wilcoxon p-value convention in scanpy's
# words: list(methods, corrections, tie_correct), character vectors and a
# logical one named by Cellucid's word (inst/rank_genes_groups_names.json,
# the web app's SCANPY_METHODS, SCANPY_CORRECTIONS and SCANPY_TIE_CORRECT).
.scanpy_names <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) {
      document <- .read_json_file(system.file("rank_genes_groups_names.json", package = "cellucid", mustWork = TRUE))
      tables <- document[c("methods", "corrections", "tie_correct")]
      if (!identical(document$schema, 1L) || !all(vapply(tables, function(table) is.list(table) && length(table) > 0L, logical(1L)))) {
        .round_trip_refused("apply-package-table",
                            "rank_genes_groups_names.json is not the table of scanpy's names this version reads (schema 1); update the package.")
      }
      cached <<- c(
        lapply(tables[c("methods", "corrections")], function(table) vapply(table, function(name) name, "")),
        list(tie_correct = vapply(tables$tie_correct, function(flag) flag, logical(1L)))
      )
    }
    cached
  }
})

# `value`'s row of the table `table` ("methods", "corrections", "tie_correct"), or NA.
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

# Whether a result says what its fold changes are made of: mode, base and by.
.says_fold_change <- function(value) {
  is.list(value) && setequal(names(value), c("mode", "base", "by")) && .is_json_string(value$mode)
}

# Refuse a decoded Marker genes payload that does not hold what its record
# is made of.
.check_markers <- function(result) {
  metadata <- result$metadata
  if (!is.list(result$stats) || !is.list(result$stats$groups) || !is.list(metadata) || !.is_json_string(metadata$groupBy) ||
      !is.list(metadata$matrixRead) || !.is_json_string(metadata$matrixRead$matrix) || !.says_fold_change(metadata$foldChange)) {
    .round_trip_refused("apply-result-content",
                        "A Marker genes result must hold its statistics, its grouping, the matrix it read and what its fold changes are made of")
  }
  .markers_grouped_by(result)
}

# Each of a Marker genes result's groups, tested or not, by the name it had at
# the run.
.markers_groups <- function(result) vapply(result$stats$groups, function(group) as.character(group$groupName), "")

# The column a Marker genes result grouped by and its groups (.grouped_by()).
.markers_grouped_by <- function(result) {
  metadata <- result$metadata
  .grouped_by(metadata$groupBy, metadata$grouping, .markers_groups(result), metadata$groupCategories)
}

# What a Marker genes result was computed on: its cells (against the rest,
# every cell of its groups; against a group, the tested groups' cells and
# that group's), whether they were the cells genes were read for
# (geneSample: a cell-major file's gene sample), the matrix it read, its
# modality, the values it made of it and what its fold changes are made of
# (foldChange), and whether that is the matrix the data mapping names (mapped).
.markers_computed_on <- function(result) {
  groups <- result$stats$groups
  against <- any(vapply(groups, function(group) isTRUE(group$reference), logical(1L)))
  cells <- 0
  for (group in groups) if (!against || isTRUE(group$tested) || isTRUE(group$reference)) cells <- cells + as.double(group$cellCount)
  metadata <- result$metadata
  c(list(cells = cells, geneSample = !.result_absent(metadata$geneSample)), metadata$matrixRead[c("matrix", "modality")], metadata[c("values", "foldChange")],
    mapped = identical(metadata$matrix, "mapped"))
}

# The matrix a value names ("X", "raw", "layer:<name>"): list(slot, key).
.matrix_ref <- function(value) {
  if (identical(value, "X") || identical(value, "raw")) return(list(slot = value, key = NULL))
  if (.is_json_string(value) && startsWith(value, "layer:") && nchar(value) > 6L) return(list(slot = "layers", key = substring(value, 7L)))
  .round_trip_refused("apply-result-matrix", "An expression matrix is \"X\", \"raw\" or \"layer:<name>\", not ", format(value), ".")
}

# The record of a Marker genes result (its payload decoded and checked).
# `id_of`: a gene's var index name from the name the result holds; `groupby`:
# the obs column it grouped by as the object written names it; `groups`: each
# of its groups, tested or not, as that column's categories are called there.
# Both are what .group_names_of() says, and by default the result's own names,
# those of the run.
.rank_genes_groups_of <- function(result, id_of = identity, groupby = result$metadata$groupBy, groups = .markers_groups(result)) {
  group_names <- groups
  stats <- result$stats
  metadata <- result$metadata
  method <- .scanpy_name("methods", metadata$method)
  if (is.na(method)) .round_trip_refused("apply-result-scanpy-name",
                                         "A Marker genes result tested with '", format(metadata$method), "' has no scanpy name.")
  corr <- .scanpy_name("corrections", metadata$correction)
  if (is.na(corr)) .round_trip_refused("apply-result-scanpy-name",
                                       "A Marker genes result corrected with '", format(metadata$correction), "' has no scanpy name.")
  read <- .matrix_ref(metadata$matrixRead$matrix)
  groups <- stats$groups
  reference <- which(vapply(groups, function(group) isTRUE(group$reference), TRUE))
  params <- list(
    groupby = groupby,
    reference = if (length(reference) == 0L) "rest" else group_names[[reference[[1L]]]],
    method = method,
    use_raw = identical(read$slot, "raw")
  )
  if (identical(read$slot, "layers")) params$layer <- read$key
  params$corr_method <- corr
  if (identical(metadata$method, "wilcox")) {
    tie_correct <- .scanpy_name("tie_correct", metadata$pConvention)
    if (is.na(tie_correct)) .round_trip_refused("apply-result-scanpy-name",
                                                "A Marker genes result with Wilcoxon p-values '", format(metadata$pConvention), "' has no scanpy name.")
    params$tie_correct <- tie_correct
    params$cellucid_pvals <- metadata$pConvention
  }
  ids <- vapply(unlist(stats$genes), function(gene) id_of(gene), "", USE.NAMES = FALSE)
  fields <- list(names = list(), scores = list(), logfoldchanges = list(), pvals = list(), pvals_adj = list())
  pts <- list()
  pts_rest <- list()
  for (index in seq_along(groups)) {
    if (!isTRUE(groups[[index]]$tested)) next
    name <- group_names[[index]]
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

# Why no record holds a result's groups, called `group_names`, or NULL when one
# does: a tested group is a column of each of its tables, so it has a name, and
# one of its own (in the web app's and cellucid-python's words).
.rank_genes_groups_nameless <- function(result, group_names) {
  groups <- group_names[vapply(result$stats$groups, function(group) isTRUE(group$tested), TRUE)]
  nameless <- groups[!nzchar(groups) | duplicated(groups)]
  if (length(nameless) == 0L) return(NULL)
  paste0("scanpy's record keeps each group under a name of its own, and \"", nameless[[1L]], "\" is none: rename the category, then save again.")
}

# Why a record is written without its shares (pts, pts_rest), as scanpy writes
# it without pts=True, or NULL when it holds them: a group is a column of
# theirs, which is a path in a file, and there is no other form scanpy finds
# them in; and an R data frame's row names name each gene once (R's own rule
# and words). A record of another analysis has none.
.rank_genes_groups_shares_left_out <- function(record) {
  if (is.null(record$pts)) return(NULL)
  groups <- names(record$pts)
  # The frame's index is a column of its own there.
  unnamed <- groups[groups != .portable_names(c("_index", groups))[-1L]]
  if (length(unnamed) > 0L) {
    return(paste0("Without the shares of cells with each gene (pts): a file keeps them in a column named by the group, and \"", unnamed[[1L]],
                  "\" cannot be one (a / \\ < > : \" | ? *, a name a file system reserves, or one that differs from another group only in ",
                  "letter case). Rename the category to keep them."))
  }
  genes <- rownames(record$pts)
  twice <- genes[duplicated(genes)]
  if (length(twice) > 0L) {
    return(paste0("Without the shares of cells with each gene (pts): an R data frame's row names name each gene once, and the var names of ",
                  "the matrix it read name \"", twice[[1L]], "\" twice."))
  }
  NULL
}
