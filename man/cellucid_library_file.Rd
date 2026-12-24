% Hand-written and authoritative: this package runs no documentation generator.
% Edit this file directly. tests/testthat/test-current-contract.R rebuilds
% every call of the \usage block below into a function and compares it to the
% real formals, so the two cannot drift apart.
\name{cellucid_library_file}
\alias{cellucid_library_file}
\title{Give a file of your own to a method that reads the library}
\usage{
cellucid_library_file(path)
}
\arguments{
\item{path}{The file: a CellTypist model (\code{.pkl}), gene sets (GMT, or a
table), a network's table, or a table of ligand-receptor pairs.}
}
\value{
A list with the file's name (\code{file}) and its bytes as base64 text
(\code{content}), of class \code{cellucid_library_file}, which prints as the
file's name. A path with no file stops with an error of class
\code{cellucid_argument_error} (\code{"argument-file-missing"}).
}
\description{
Methods that read a file of the reference library (\code{\link{cellucid_library_list}()}
lists them) take one of your own in its place: the \code{model} of
\code{\link{cellucid_compute_celltypist}()}, the \code{network} of
\code{\link{cellucid_compute_ulm}()}, the \code{resource} of
\code{\link{cellucid_compute_liana}()}, and the \code{geneSets} and
\code{network} of \code{\link{cellucid_analysis_enrichment_set}()}.
}
\details{
The viewer reads the file as it reads one opened there. A model is read for
its numbers and names, and nothing in it is run. What cannot be read is
refused, saying why, when the request is answered; what is left out is said in
the result's \code{notes}. The file is kept in that browser and goes with a
session saved there; the history's step holds its name and digest.
}
\seealso{
\code{\link{cellucid_read_gmt}()} reads a GMT file into R.
}
\examples{
pairs <- tempfile(fileext = ".csv")
writeLines(c("ligand,receptor", "CXCL12,CXCR4", "MIF,CD74_CD44"), pairs)
cellucid_library_file(pairs)
if (interactive() && requireNamespace("SeuratObject", quietly = TRUE)) {
  data("pbmc_small", package = "SeuratObject")
  viewer <- cellucid_view(SeuratObject::UpdateSeuratObject(pbmc_small))
  cellucid_compute_celltypist(viewer, model = cellucid_library_file("my_model.pkl"))
  cellucid_stop(viewer)
}
}
