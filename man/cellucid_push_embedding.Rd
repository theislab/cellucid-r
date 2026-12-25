% Hand-written and authoritative: this package runs no documentation generator.
% Edit this file directly. tests/testthat/test-current-contract.R rebuilds
% every call of the \usage block below into a function and compares it to the
% real formals, so the two cannot drift apart.
\name{cellucid_push_embedding}
\alias{cellucid_push_embedding}
\alias{cellucid_push_graph}
\title{Show an embedding or a neighbor graph in Cellucid}
\usage{
cellucid_push_embedding(viewer, values, key)

cellucid_push_graph(viewer, graph, key)
}
\arguments{
\item{viewer}{A viewer \code{\link{cellucid_view}()} or
\code{\link{cellucid_serve}()} returned.}
\item{values}{The embedding: a numeric matrix (or data frame) of one row of 2
or 3 coordinates per cell in order, or one whose row names name cells (some or
all, in any order; a cell not named has no position). \code{NA} is "no position"; an
infinite coordinate is refused.}
\item{key}{Its key in the viewer: the \code{obsm} key of an embedding
(\code{"X_tsne"}), the \code{obsp} key of a graph (\code{"connectivities"}).
Pushing the same key again replaces it; a key the dataset's file stores, or
one the viewer computed, is never replaced: the viewer refuses it.}
\item{graph}{The neighbor graph over every cell: a sparse or dense square
matrix (a Seurat \code{Graph}, a \code{dgCMatrix}), its rows and columns in the
viewer's order, or in any order where they name the cells. It must be
symmetric, with weights that are finite and not negative; the viewer checks
it and refuses one that is not, saying why.}
}
\value{
The request of the viewer's \code{embedding.push} or \code{graph.push} action
(\code{\link{cellucid_act}()}), at once and invisibly: the arrays are sent
now, or when the viewer's channel opens.
\code{\link{cellucid_action_result}(request)} returns the result's id, the
key it was written under, how many cells (and, for a graph, entries) it holds
and its \code{notes} (why its landing showed less than asked, when it did)
once the viewer added it (one step of its history, labeled as R's), with how it
was \code{matched} to the viewer's cells (\code{"name"}, by row names (a graph's
column names too), or \code{"position"}, one row per cell in order), or stops with the viewer's
reason when it refused it. Pushed with
\code{\link{cellucid_embedding_push}(..., show = TRUE)}, or into a view that
showed no embedding and shows it, it says too whether it was shown
(\code{shown}).
}
\description{
\code{cellucid_push_embedding()} shows an embedding computed in R -- a t-SNE,
a UMAP with other parameters, a layout of your own -- as an embedding of the
cells, and \code{cellucid_push_graph()} a neighbor graph as a graph of the
cells: the viewer's \code{embedding.push} and \code{graph.push} actions
(\code{\link{cellucid_embedding_push}()}, \code{\link{cellucid_graph_push}()})
with their parameters made from the matrix, an embedding's rows as float32
and a graph in compressed rows (uint32 row starts and neighbors, float32
weights, stored zeros left out). The viewer keeps each as it keeps one it
computed itself: it is listed in the data mapping, shown in a view or drawn
as edges, and can be chosen as the neighbor graph. Neither waits: a refusal
reaches \code{cellucid_action_result()}, or
\code{cellucid_on(viewer, "command_error", ...)}, or a warning.
A matrix that cannot be sent stops at once with an error of class
\code{cellucid_round_trip_error} whose \code{code} names the rule
(\code{"push-embedding-width"}, \code{"push-graph-shape"}; one that names cells,
where the viewer shows a file, \code{"push-viewer-names-unknown"}).
The Python package's \code{viewer.push_embedding()} and
\code{viewer.push_graph()} do the same.
}
\examples{
if (interactive() && requireNamespace("SeuratObject", quietly = TRUE)) {
  data("pbmc_small", package = "SeuratObject")
  object <- SeuratObject::UpdateSeuratObject(pbmc_small)
  viewer <- cellucid_view(object)
  cellucid_push_embedding(viewer, SeuratObject::Embeddings(object, "tsne"), key = "X_tsne")
  graph <- object[["RNA_snn"]]
  cellucid_push_graph(viewer, graph, key = "snn")
  cellucid_stop(viewer)
}
}
\seealso{\code{\link{cellucid_push}()} for a column.}
