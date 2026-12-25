% Hand-written and authoritative: this package runs no documentation generator
% for this page. Edit this file directly. tests/testthat/test-current-contract.R
% rebuilds every call of the \usage block below into a function and compares
% it to the real formals, so the two cannot drift apart.
\name{cellucid_read_session}
\alias{cellucid_read_session}
\alias{cellucid_conversations}
\title{Read a saved Cellucid session: its history, checked whole}
\usage{
cellucid_read_session(path)

cellucid_conversations(session, history = NULL)
}
\arguments{
\item{path}{A \code{.cellucid-session} file: what the viewer's Save session
or Share history writes, and what \code{\link{cellucid_session_result}()}
collects.}
\item{session}{What \code{cellucid_read_session()} or
\code{\link{cellucid_session_result}()} returned.}
\item{history}{A history of the session (by its name or id, or what
\code{\link{cellucid_history}()} returned); \code{NULL} for the active one.}
}
\value{
\code{cellucid_read_session()}: a \code{cellucid_session}, a list of
\code{path}, \code{sha256} (of the file), \code{manifest} (the file's
manifest as \pkg{jsonlite} reads JSON), \code{created_at}, \code{app} (the
web app that wrote it: \code{version}, \code{catalog} -- the digest of its
action catalog), \code{actions} (each action type the steps use, with the
digest of its parameters' schema), \code{scope} (what the share or save kept:
\code{histories}, \code{branches}, \code{content} -- \code{"history"},
\code{"state"} for the current state only (one history: the dataset as
opened and one squashed step, read and applied as any session), or
\code{"steps"} for the steps only, no values --, \code{results}
(\code{"include"} or \code{"recompute"}: analysis results, and the values
of the computed results a person asked for), \code{intermediates} (the
same for what was computed on the way to those, a neighbor graph),
\code{notes}, \code{chats},
\code{journal}, \code{times}, \code{source} and \code{library} (the person's
own library files, \code{"leave-out"} when they were left out)),
\code{dataset_fingerprint}, \code{source} (where the viewer opened the
dataset; \code{NULL} when the share left it out), \code{citation} (how the
dataset is to be cited, one line, as \code{\link{cellucid_methods}()} quotes
it; \code{NULL} where it names none or was shared by its name only),
\code{requires} (the obs
columns and genes the history uses), \code{chrome} (page chrome kept outside
the history, which the web app puts back after a load:
\code{list(pressed = list(<group id> = <button id>))}, the pressed button of
each pressed-button group, such as the selection tool; empty from a file
written without a page; read, never applied), \code{cells} and \code{genes} (the
subsamples it was saved on, or \code{NULL}), \code{field_values} (what the
cells it was saved on carried in each obs column the state it shows rests on:
each \code{list(key, kind, digest)}, \code{kind} \code{"category"} or
\code{"continuous"}, \code{digest} a digest of its values, which
\code{\link{cellucid_apply_session}()} compares with the object's, with a
warning where they differ), \code{computed} (the computed
results its states name, each \code{list(id, code, cells, elements)}, named
\code{"<id> <code>"}: \code{id} the SHA-256 of its recipe, \code{code} the
version of every method behind its values, so a result made again after a method
was mended is two entries of one \code{id};
\code{cells} the cells it was computed on as ascending 0-based original
positions, \code{NULL} for every cell, and \code{elements}, by
\code{slot/key}, each \code{list(slot, key, modality, role, literals,
parts)} with its arrays on those cells' rows; \code{elements} is
\code{NULL} for a result the file holds as its recipe only, which Cellucid
computes again when its values are first needed;
\code{\link{cellucid_apply_session}()} writes the carried ones), \code{library}
(the person's own library files it carries, by the SHA-256 of
their content, which is how its steps name them: each \code{list(kind, name,
content)}, \code{content} raw bytes), \code{active_history} (an id),
\code{histories} (each a \code{cellucid_history}, named by id: see
\code{\link{cellucid_histories}()}) and \code{stale} (every step stale at its
history's head, as the web app read it when it wrote the file: each
\code{list(history, step, cause, inputs)}, each input
\code{list(input, cause, during, reason)}; \code{\link{cellucid_stale}()}
gives one history's). Printing it shows the dataset, the histories and the
step shown.

\code{cellucid_conversations()}: the history's agent conversations the file
kept, each \code{list(conversation, transcript, figures)}. \code{figures}
holds the pictures the file carries of the conversation's figures (the
transcript keeps each figure as its recipe, in its \code{figures}), by figure
id, each \code{list(mime_type, bytes)}: the encoded image the viewer wrote
(\code{"image/jpeg"}) as a raw vector, in the file's order; a figure the
viewer could not draw when it wrote the file has none. An apply ignores them:
a picture changes no data.
}
\description{
A session file (format 5) holds the history of a dataset in the viewer:
every step taken -- by a person, an agent, Python or R -- in one or more
independent histories, each a tree of steps whose branches are the
alternatives tried, with its notes, bookmarks, turns, journal and every
state the steps lead to. \code{cellucid_read_session()} reads and checks it
whole; \code{\link{cellucid_histories}()} and its companions read the history;
\code{\link{cellucid_apply_session}()} writes the state at a step onto the
object it was saved on.
}
\details{
The file is untrusted input and is checked whole before anything is
returned, as the viewer checks it: every chunk inflated to exactly its
declared size, every stored array against its digest, every value against
its content hash once its parts are joined (a part, a sub-value several values
share and the file stores once, is joined once and its name never trusted; a
part that names itself through others, and a value whose text would pass
2^29 - 24 characters, are refused before anything is expanded), every record
against the history model
(\code{inst/history_model.schema.json}, byte for byte the web app's and
the Python package's), every history's tree whole
(one root, parents and children that agree, branches that are lines, groups
that are runs of consecutive steps holding whole turns, the head on its
active branch), what the share left out absent, the values the head shows
in the file's first (eager) chunks with every part and array they name, and
no value, part or array that nothing needs, none that something needs missing, and no trailing bytes. A damaged file is refused with "This session file is
damaged: " and what is wrong. A file written by a newer Cellucid than this
package, holding records this package does not know, is refused as newer
(update the package), never as damaged. A session file of an earlier format
or of a newer one is refused in the viewer's words.
Every refusal is an error of class \code{cellucid_session_error} whose
\code{code} names the rule the file breaks, as the web app's reader names it
(\code{"session-chunk-twice"}, \code{"history-unknown-field"},
\code{"bundle-signature"}); the Python package refuses the same file by the same
code. A few rules only the packages check have codes of theirs
(\code{"session-newer"}, \code{"session-too-deep"}).
A history, branch, step or group the session does not hold is an error of the
same class (\code{"no-such-history"}, \code{"no-such-step"}). What is no
session, or no history of one, is refused with an error of class
\code{cellucid_argument_error}.
}
\seealso{
\code{\link{cellucid_histories}()}, \code{\link{cellucid_apply_session}()},
\code{\link{cellucid_request_session}()}; the Python package's
\code{read_session()}.
}
\examples{
# The shared golden history: three histories (a replay, one removed), five
# branches (one forking after a squash in mid-branch), a notebook's and an
# agent's turn, notes, a bookmark.
path <- system.file("extdata", "history_golden.cellucid-session", package = "cellucid")
session <- cellucid_read_session(path)
session
session$scope$content
cellucid_conversations(session)[[1L]]$conversation
# The picture of the figure its agent showed, as the viewer carried it.
names(cellucid_conversations(session)[[1L]]$figures)
}
