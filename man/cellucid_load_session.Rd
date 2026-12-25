% Hand-written and authoritative: this package runs no documentation generator
% for this page. Edit this file directly. tests/testthat/test-current-contract.R
% rebuilds every call of the \usage block below into a function and compares
% it to the real formals, so the two cannot drift apart.
\name{cellucid_load_session}
\alias{cellucid_load_session}
\alias{cellucid_replay_session}
\alias{cellucid_load_session_result}
\title{Push a saved Cellucid session into the viewer, or replay it there}
\usage{
cellucid_load_session(viewer, session)

cellucid_replay_session(viewer, session, history = NULL, branch = NULL,
  mapping = NULL)

cellucid_load_session_result(request, timeout = 60)
}
\arguments{
\item{viewer}{What \code{\link{cellucid_view}()} or
\code{\link{cellucid_serve}()} returned.}
\item{session}{A \code{.cellucid-session} file, its web address
(\code{https://...}), or what \code{\link{cellucid_read_session}()} returned
for one: to load it, one saved on the dataset the viewer shows; to replay it,
one of any dataset. A file at an address is downloaded here, so its host need
not let web pages read it. The address is that of the file itself, not of
a page that shows it or of a link from Share, which opens in the browser with
the session's own dataset.}
\item{history}{Which history of the file to replay, by name or id
(\code{NULL}: the one the file shows).}
\item{branch}{Which of its branches, by name or id (\code{NULL}: its main
branch).}
\item{mapping}{Names to use in place of recorded ones where the viewer's
dataset calls them something else: a list of \code{fields}, \code{genes} and
\code{categories}, each a list of \code{list(from = , to = )} (a category
names its \code{field} too). A list left out is empty.}
\item{request}{What \code{cellucid_load_session()} or
\code{cellucid_replay_session()} returned.}
\item{timeout}{Seconds to wait for the viewer's answer.}
}
\value{
\code{cellucid_load_session()}, \code{cellucid_replay_session()}: a
\code{cellucid_load_session_request}, invisibly, at once.

\code{cellucid_load_session_result()}: what the viewer shows once it loaded
the file, \code{list(history = list(id, name), head)}. It stops with the
viewer's reason when the viewer did not load it (another dataset's session,
a damaged file). In a Jupyter notebook the viewer answers between cells:
collect the result in a later cell. For a replay the list has \code{report}
too: for every step its \code{label}, its \code{outcome} (\code{"applied"},
\code{"unchanged"}, \code{"unmatched"}, \code{"skipped"} or
\code{"stopped"}), why one did not match (\code{reason}) and the name nothing
here answers to (\code{missing}), and what to check of one that was applied
(\code{note}).
}
\description{
The session's histories are added to the viewer beside the person's own, and the viewer shows the session's active history, as opening the file
in the viewer does. A session saved with a share of the cells open opens those cells first. The file goes to the viewer as one binary
\code{load_session} command, answered by \code{session_loaded}.
The Python package's \code{viewer.load_session()} is the same call.

\code{cellucid_replay_session()} applies the steps of a session again on the
dataset the viewer shows, which need not be the one they were recorded on:
each step by name, in a new history linked to the file, as
\emph{Replay a session file here} does in the viewer. A step whose field,
category or gene the dataset does not have is reported, and the next one is
tried. Clusters are numbered anew in every dataset, so a name given to cluster
0 there is given to cluster 0 here: the report's \code{note} says so.
The Python package's \code{viewer.replay_session()} is the same call; its
\code{cellucid.replay()}, and \code{cellucid replay} on the command line, do
it without a window and write the results into a folder.

A session the viewer does not load stops \code{cellucid_load_session_result()}
with the viewer's reason, as an error of class \code{cellucid_viewer_error}
whose \code{code} and \code{kind} are those the viewer named
(\code{"session-other-dataset"}); where it named none, the \code{code} is
\code{"viewer-load-refused"}. A session whose file is not there, and an address that
gives none, are refused at once, by an error of class
\code{cellucid_session_error}.
}
\seealso{
\code{\link{cellucid_turn}()}, \code{\link{cellucid_request_session}()},
\code{\link{cellucid_read_session}()}.
}
\examples{
\dontrun{
v <- cellucid_view(sce)
request <- cellucid_load_session(v, "pbmc.cellucid-session")
cellucid_load_session_result(request)

# The same steps on another dataset, which calls the cell types otherwise.
other <- cellucid_view(new_donor)
request <- cellucid_replay_session(other, "pbmc.cellucid-session",
  mapping = list(fields = list(list(from = "cell_type", to = "celltype"))))
report <- cellucid_load_session_result(request, timeout = 600)$report
Filter(function(step) step$outcome == "unmatched", report)
}
}
