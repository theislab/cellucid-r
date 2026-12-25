% Hand-written and authoritative: this package runs no documentation generator.
% Edit this file directly. tests/testthat/test-current-contract.R rebuilds
% every call of the \usage block below into a function and compares it to the
% real formals, so the two cannot drift apart.
\name{cellucid_pull}
\alias{cellucid_pull}
\alias{cellucid_results}
\alias{cellucid_subset}
\alias{cellucid_gene_sets}
\title{Bring what was made in Cellucid back onto the object, in one call}
\usage{
cellucid_pull(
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
)

cellucid_results(viewer)

cellucid_subset(data, viewer, which = NULL)

cellucid_gene_sets(viewer, symbols = FALSE)
}
\arguments{
\item{data}{The object the viewer shows, cells in the same order: a Seurat
object (columns go to \code{meta.data}), a SingleCellExperiment or
SummarizedExperiment (\code{colData}), or a data frame with one row per cell
named by cell. The names given to the categories of a Seurat object's
\code{active_ident} are given to its \code{Idents()}. From a viewer, an object
with fewer or more cells, or the viewer's cells in another
order, is refused (nothing is written), as is one in a Cellucid-ready file's
stored order (its \code{cellucid$priority} record describes its cells;
\code{\link{cellucid_restore_original_order}()} puts it back).}
\item{source}{An open viewer (\code{\link{cellucid_view}()}): what it holds,
as it last sent it -- every result as it is made, and all of them whenever
its dataset opens -- so nothing is waited for, and in a Jupyter notebook a
lasso drawn and \code{cellucid_pull()} run in the next cell finds the lasso;
or what the web app exports with no R session at all: obs-column
\code{.csv} files (a header row, \code{obs_name} then each column's name; a
kind row, \code{kind} then each column's kind, \code{highlight},
\code{categorical} or \code{continuous}; a categories row,
\code{categories} then each categorical column's categories in the field's
order as a JSON array of strings, empty for the other kinds; a row per cell;
each column written as named and as its kind says, never guessed from its
values, a categorical with the categories row's levels in its order (those no
cell holds too; a label it does not list is refused), and a cell the file
does not list \code{NA}), \code{.gmt} gene sets and
\code{.cellucid-session} files; one file, several, or a folder of them.}
\item{...}{For a session file: the arguments \code{\link{cellucid_view}()} was
given that choose what is shown (as \code{\link{cellucid_apply_session}()}
takes them).}
\item{highlights}{Write the highlight groups.}
\item{fields}{Write the user-defined fields (labels, annotations, clusters)
and the obs columns computed in the viewer (Leiden's labels, a QC metric, a
Gene signature's scores).}
\item{visibility}{Write the cells the filters leave visible, as
\code{cellucid_visible} (off by default).}
\item{gene_sets}{Write the gene sets.}
\item{include_pushed}{Also write the fields this R session pushed
(\code{\link{cellucid_push}()}), which the object holds already.}
\item{highlight_prefix}{A highlight group's column is
\code{<highlight_prefix><page>__<group>}: its page's name and its label,
each run of characters other than ASCII letters and digits one \code{_}
(\code{cellucid_highlight__QC__Doublets}, the name every Cellucid writer
gives it; a second group of the same name \code{_2}). A column of an
obs-column CSV keeps the name the file gives it.}
\item{field_prefix}{A field's column is \code{<field_prefix><key>}.}
\item{on_conflict}{What a column the object has already does, when no pull
from the same source (the viewer, or the same file) wrote it: \code{"error"}
(nothing is written), \code{"replace"}, or \code{"suffix"} (written as
\code{<name>_2} beside it). A result an earlier pull wrote is written to the
same column again, suffix and all. Session files follow the same rule.}
\item{prune}{For a viewer: remove the columns, and the gene sets, an earlier
viewer pull wrote whose result the viewer no longer holds (a highlight
deleted since). A result left out of this pull (\code{highlights = FALSE}, a
pushed field) keeps its column, and files never remove anything. A name an
earlier pull gave, and the viewer no longer says, is taken back.}
\item{renames}{For a viewer: rename the object's own columns and their
categories as they are called there (see Details).}
\item{return_summary}{\code{TRUE} returns \code{list(data, summary)}: the
columns written (\code{columns}), renamed (\code{renamed_columns}, each new name
by the old one, and \code{renamed_categories}, the same of a column's
categories, by column) and removed (\code{removed}), the gene sets
brought (\code{gene_sets}) and removed (\code{removed_gene_sets}), and what the
viewer holds and was not written, with why and what writes it (\code{skipped}):
a pushed field, a new name another column has, a
computed embedding, graph or gene statistic, a computed column whose values are
not in the browser, a copy of a column or gene the object does not have.
\code{FALSE} returns the object alone, and messages name
what was renamed and what was not written, but for a pushed field, which the
object holds already.}
\item{viewer}{A viewer \code{\link{cellucid_view}()} or
\code{\link{cellucid_serve}()} returned.}
\item{which}{A highlight group, by id (\code{"highlight_3"}) or by its label;
\code{"visible"} for the visible cells; \code{NULL} for the last selection.}
\item{symbols}{\code{FALSE} names each gene set's genes by identifier -- the
var index, \code{rownames(object)}; \code{TRUE} by the names the viewer shows
for them: those of the var column its data mapping names the genes by (such
as \code{feature_name}), else the identifiers themselves.}
}
\value{
\code{cellucid_pull()}: the object with the columns added (R copies on
change: the object passed in is not changed); highlight groups are
\code{TRUE}/\code{FALSE}, categorical fields factors with the viewer's
categories, continuous fields numbers (\code{NA} where a cell has
none). When the viewer opened a subsample, a cell it did not open is
\code{NA}: unknown, not "not selected". The gene sets go to
\code{misc$cellucid$gene_sets} (Seurat), \code{metadata(x)$cellucid$gene_sets},
or the \code{cellucid} attribute of a data frame -- each its \code{genes} by
identifier (the var index), and from a viewer whose data mapping names the
genes by a var column the \code{symbols} shown --
beside \code{pulled}, the record of each column written: where it came from
(\code{pulled_from}: \code{"viewer"} or the file's name) and the result it
holds (\code{kind}, \code{id}). A gene set name used twice is
\code{"name (2)"}, as the web app and the Python package name it.

\code{cellucid_results()}: every result the viewer holds, as of the last
event it sent -- one epoch's: a reloaded page, or the viewer shown again,
replaces what an older page sent -- (it stops with what to do before the
viewer sent them all once, and while the viewer shows a dataset this viewer
did not serve, opened in it instead), each a list of
\code{kind} (\code{"highlight"}, \code{"categorical"}, \code{"continuous"},
\code{"geneSet"}, \code{"visibility"}, \code{"subset"}, \code{"names"} (the
names given to the dataset's columns and their categories), or \code{"unsent"}:
what the viewer holds and does not send, \code{meta$reason} saying why), \code{id},
\code{revision}, \code{n_obs}, \code{meta} (a categorical's: its \code{key},
\code{categories}, the \code{colors} its view in focus shows them in and its
\code{origin}), \code{cells} (1-based, \code{NULL}
for every cell), \code{values} and, for an object, \code{cell_names}.

\code{cellucid_subset()}: those cells of \code{data}.
\code{cellucid_gene_sets()}: a named list of character vectors, one per gene
set (the R session's, the shown marker genes', those scored in the viewer),
by identifier or by symbol (\code{symbols}).
}
\description{
Everything a person made in the viewer -- every highlight group, every
user-defined categorical field (labels, annotations, clusters), every
continuous field and score, every obs column a computation made in it (under
its key, as the viewer lists it), every gene set, every name given to a column
of the object or a category of it -- written onto the object as
metadata columns in one call, from a live viewer or from the web app's
exports. The Python package's \code{viewer.pull(adata)} and
\code{cellucid.pull(adata, source)} write the same columns.
}
\details{
\code{\link{cellucid_apply_session}()} writes a saved session's highlight
groups and fields with the same column rules; \code{cellucid_pull()} of a
\code{.cellucid-session} file writes the highlight groups and user-defined
fields of the state it shows (its active history's head), checked against
the object as an apply checks it (the dataset, the cells and their order, the
fields that state uses), keeps its gene sets, and names the columns with
every other column of the pull (the labels a session renames are
\code{cellucid_apply_session()}'s to write).

From a viewer, the object's own columns and their categories get the names
given to them there (clusters given cell types), as
\code{cellucid_apply_session()} renames them: their colors and the records of
scanpy's that name them follow, two categories given one name become one, and
a name another column has is never taken. What a pull renames is recorded with
every apply's renames (\code{\link{cellucid_history_applied}()}), so a later
pull, or a later apply of the same history, reads each name as the column or
category it is.

A pull, a subset or a read of the results that cannot be done stops, before
anything is written, with an error of class \code{cellucid_round_trip_error}
whose \code{code} names the rule (\code{"pull-not-sent-yet"},
\code{"object-cell-order"}, \code{"pull-csv-cell-unknown"}), the one
the Python package's \code{RoundTripError} carries. A session file that cannot be
read is refused as \code{\link{cellucid_read_session}()} refuses it, with one of
class \code{cellucid_session_error}.

A column's colors go with it, under Scanpy's name \code{<column>_colors}
where the object keeps what an AnnData keeps in \code{uns} (Seurat
\code{misc}, \code{metadata(x)}, a data frame's attributes), under the name
the column is written to: a session file's categorical field gets the
colors it is shown in, one a level (in the view in focus, a level's color the
person or an agent chose, else its \code{palette} -- a field made from
highlight pages: its pages' colors -- else Cellucid's own category colors); any other column written gets none (colors left under its
name described another column, and are removed), and a column a viewer pull
removes takes its colors with it. A live viewer's categorical field gets the
colors its view in focus shows it in (the viewer's result carries them, one
\code{"#rrggbb"} a level); the obs-column CSV carries no colors.
}
\examples{
if (interactive() && requireNamespace("SeuratObject", quietly = TRUE)) {
  data("pbmc_small", package = "SeuratObject")
  object <- SeuratObject::UpdateSeuratObject(pbmc_small)
  viewer <- cellucid_view(object)
  # Lasso some cells, label a few clusters, score a gene signature, then:
  object <- cellucid_pull(object, viewer)
  head(object[[]])
  # From the web app's exports, without a viewer:
  # object <- cellucid_pull(object, "~/Downloads/cellucid-exports")
  cellucid_stop(viewer)
}
}
