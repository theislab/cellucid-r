% Hand-written and authoritative: this package runs no documentation generator.
% Edit this file directly. tests/testthat/test-current-contract.R rebuilds
% every call of the \usage block below into a function and compares it to the
% real formals, so the two cannot drift apart.
\name{cellucid_on}
\alias{cellucid_on}
\alias{cellucid_off}
\alias{cellucid_selection}
\alias{cellucid_wait_event}
\alias{cellucid_wait_ready}
\alias{cellucid_request_session}
\alias{cellucid_session_result}
\title{React to what happens in an open Cellucid viewer}
\usage{
cellucid_on(viewer, event, handler)

cellucid_off(viewer, event = NULL)

cellucid_selection(viewer)

cellucid_wait_event(viewer, event, timeout = 30, predicate = NULL)

cellucid_wait_ready(viewer, timeout = 30)

cellucid_request_session(viewer)

cellucid_session_result(request, file = NULL, timeout = 60)
}
\arguments{
\item{viewer}{A viewer \code{\link{cellucid_view}()} or
\code{\link{cellucid_serve}()} returned.}
\item{event}{One of \code{"selection"}, \code{"hover"}, \code{"click"},
\code{"ready"}, \code{"data_mapping"}, \code{"command_error"},
\code{"action_result"}, \code{"pong"}, \code{"debug_snapshot"},
\code{"session_bundle"}, \code{"result"} (a result made or changed, as
\code{\link{cellucid_results}()} lists them), \code{"result_removed"},
\code{"results"} (every result the viewer holds), \code{"history_changed"}
(every change of the viewer's history: \code{kind}, \code{history},
\code{head}, \code{step}, \code{branch}; see
\code{\link{cellucid_last_history_change}()}), \code{"session_loaded"} (a
session \code{\link{cellucid_load_session}()} pushed in, loaded),
\code{"message"} (every event, before its own handlers, with its kind as
\code{event}: as the Python package's \code{on_message}) and
\code{"color_by"} (the
field it colors by: \code{field}, a gene by its identifier, the var index;
\code{source}, \code{"obs"} or \code{"var"}; \code{symbol}, the name the
viewer shows for a gene when it differs from its identifier, else
\code{NULL}; and \code{cells_read}, for a gene read for a sample of the open
cells of a large dataset stored cell by cell, how many of them it is read
for, the first in their order, else \code{NULL}; sent again when that grows).
An action the viewer carried out arrives as \code{"action_result"}
(\code{requestId}, the history \code{step} it made, \code{list(id, label)} or
\code{NULL}, \code{unrecorded}, why a change made no step or \code{NULL},
and its \code{outcome}); one it refused, or another command it
could not carry out, as \code{"command_error"} (\code{command},
\code{requestId}, \code{reason}, \code{code}, the rule it broke, and
\code{kind}, the kind of refusal, each \code{NULL} when the viewer named
none): with no handler for it, and no
\code{\link{cellucid_action_result}()} or \code{cellucid_session_result()}
waiting for it, R warns (in a Jupyter notebook, where the viewer is heard
between cells: once, with the next call that names the viewer, unless a cell
has collected the refusal by then). Any other name is refused (a misspelt one
would never be heard), the names the Python package's hooks take. For
\code{cellucid_off()}, \code{NULL} removes every handler.}
\item{handler}{A function of one argument, the event: a list of its fields.
Cells are 1-based positions in every event, as the actions take them:
\code{selection} gives \code{cells} and (for an object) \code{cell_names};
\code{hover} and \code{click} give \code{cell} (\code{NULL} for no cell under
the pointer) and \code{cell_name}. The Python package's events are 0-based, as
Python indexes. The \code{pong} and \code{debug_snapshot} events answer
\code{\link{cellucid_debug_connection}()}; the channel's own keep-alive pings
are answered without an event.}
\item{timeout}{Seconds to wait for the viewer.}
\item{predicate}{For \code{cellucid_wait_event()}: \code{NULL}, or a function
of one argument, the event, returning \code{TRUE} for the one to return; the
events it refuses are passed over.}
\item{request}{What \code{cellucid_request_session()} returned.}
\item{file}{Where to save the session file; a temporary file when \code{NULL}.}
}
\value{
\code{cellucid_on()} and \code{cellucid_off()} return the viewer invisibly.
\code{cellucid_selection()} returns the last selection, \code{list(cells,
cell_names, source)}: the selected cells' 1-based positions, their names (for an
object), and the tool that made it; \code{NULL} before the first.
\code{cellucid_wait_event()} returns the first event of the kind (any but
\code{"message"}) to arrive after the call that \code{predicate} accepts,
as its handlers get it (the Python package's \code{viewer.wait_for_event()});
one received before the call is not returned.
\code{cellucid_wait_ready()} returns the viewer's \code{ready} event,
\code{list(n_cells, n_obs, dimensions)}: the cells open (fewer than
\code{n_obs} when the viewer opened a subsample), the cells in the dataset,
and the dimensions shown. \code{cellucid_request_session()} returns the
request (printed as waiting, answered or failed);
\code{cellucid_session_result()} the session the viewer sent, read and
checked (\code{\link{cellucid_read_session}()}: every history
and every step), its \code{.cellucid-session} file kept at \code{file} (or a
temporary file). A session is always asked for, then collected -- the one
way, in a notebook and outside one (the Python package's
\code{viewer.request_session()} and \code{request.result()}). In a Jupyter
notebook the viewer answers between cells, so collect it in a later cell
(\code{cellucid_session_result()} says so at once before then), or apply it
there with \code{\link{cellucid_apply_session}(object, request)}; where R can
wait (a browser or RStudio viewer) \code{cellucid_session_result()} waits for
it.
}
\description{
The viewer sends its events back over its channel: a selection (every
selected cell, however many), the cell under the pointer, a click, the data
mapping it applied, an action's answer, a command it could not carry out.
\code{cellucid_on()} runs
a handler for each event of a kind, whenever R is idle; a handler that fails
gives a warning and the others still run. In a Jupyter notebook what a handler
prints, says with \code{message()} or warns, its failure too, appears under the
viewer. A \code{"ready"} handler registered
once the viewer is ready (in a notebook the viewer loads after the cell that
showed it ends) runs at once, in that call, with the \code{ready} event the
viewer sent; one that fails then stops the call with its error. \code{cellucid_request_session()}
asks the viewer for its session, the file the viewer's Save session writes:
the history of every step taken in it (what you highlighted, colored,
annotated and arranged, and what R and agents did), every history and branch.
}
\details{
Handlers run on R's main thread while R is idle, so an RStudio or Positron
console stays usable. \code{cellucid_wait_event()},
\code{cellucid_wait_ready()} and
\code{cellucid_session_result()} wait by running R's event loop (outside a
notebook), and stop with what to
do when the viewer does not answer in time.

A wait that cannot be answered stops with an error of class
\code{cellucid_viewer_error} whose \code{code} names the reason
(\code{"viewer-timeout"}, \code{"viewer-stopped"},
\code{"viewer-between-cells"}, \code{"host-other-release"}: the page and
the package are of different releases, and the message says which to update); an event there is none of, or another argument
that breaks a rule, with one of class \code{cellucid_argument_error}. A
session the viewer could not send, or sent damaged, stops
\code{cellucid_session_result()} with a \code{cellucid_viewer_error} whose
\code{code} and \code{kind} are those the viewer named, else the \code{code}
is \code{"viewer-session-refused"}.
}
\examples{
if (interactive() && requireNamespace("SeuratObject", quietly = TRUE)) {
  data("pbmc_small", package = "SeuratObject")
  object <- SeuratObject::UpdateSeuratObject(pbmc_small)
  viewer <- cellucid_view(object)
  cellucid_on(viewer, "selection", function(event) {
    message(length(event$cells), " cells selected with the ", event$source)
  })
  # Select cells in the viewer, then:
  selected <- cellucid_selection(viewer)
  if (!is.null(selected)) subset(object, cells = selected$cell_names)
  cellucid_stop(viewer)
}
}
