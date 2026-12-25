% Hand-written and authoritative: this package runs no documentation generator.
% Edit this file directly. tests/testthat/test-current-contract.R rebuilds
% every call of the \usage block below into a function and compares it to the
% real formals, so the two cannot drift apart.
\name{cellucid_view}
\alias{cellucid_view}
\alias{cellucid_serve}
\alias{cellucid_stop}
\alias{cellucid_stop_all}
\alias{cellucid_viewers}
\title{View an R object or a file in the Cellucid viewer}
\usage{
cellucid_view(
  data,
  ...,
  pane = c("auto", "viewer", "browser", "notebook", "none"),
  height = 600L,
  port = 8765L,
  host = "127.0.0.1",
  allowed_hosts = NULL,
  serve_web_ui = TRUE,
  web_cache_dir = NULL,
  web_source_url = "https://app.cellucid.com",
  cache_bytes = NULL,
  quiet = FALSE
)

cellucid_serve(
  data,
  ...,
  port = 8765L,
  host = "127.0.0.1",
  allowed_hosts = NULL,
  serve_web_ui = TRUE,
  web_cache_dir = NULL,
  web_source_url = "https://app.cellucid.com",
  cache_bytes = NULL,
  wait = FALSE,
  quiet = FALSE
)

cellucid_stop(viewer)

cellucid_stop_all()

cellucid_viewers()
}
\arguments{
\item{data}{A Seurat, SingleCellExperiment or SummarizedExperiment object, or
a matrix whose rows are the genes and columns the cells
(read as \code{cellucid_prepare(data = )} reads it), or the path of a file or
folder the viewer opens: a Cellucid-ready or any AnnData \code{.h5ad},
\code{.zarr} folder or \code{.zarr.zip}, a MuData Zarr, \code{.h5mu},
\code{.loom}, a 10x \code{.h5}, a Cell Ranger \code{outs/}, Xenium or
MatrixMarket folder, an \code{.rds} or \code{.rda} (every format of
the web app's registry, \code{system.file("input_formats.json", package =
"cellucid")}). Cellucid's own files are not datasets: a
\code{.cellucid-session} file (the history of one dataset; read it with
\code{\link{cellucid_read_session}()}) or a \code{.cellucid-library} file
(datasets of the web app's My datasets) is refused before anything is
served, with the sentence the web app says for it (the registry's
\code{cellucidFiles}). An h5Seurat file is not opened: it is refused before anything
is served, with the route that converts it (read it with
\code{SeuratDisk::LoadH5Seurat()} and pass the object, or save it with
\code{saveRDS()}). A gzip-compressed copy of a file read in parts
(\code{.h5ad.gz}, \code{.loom.gz}, \code{.h5.gz}, \code{.h5mu.gz}) is refused
too, with how to decompress it: a served file is read in parts, which a gzip
stream has none of (the web app itself opens such a copy from a link or from
the computer, reading it whole once).}
\item{...}{For an object, the arguments of \code{\link{cellucid_prepare}()}
that choose what is shown: \code{dataset_id}, \code{dataset_name},
\code{embeddings}, \code{obs}, \code{modalities}, \code{modality},
\code{latent_key}, \code{embedding_defaults}, \code{obs_keys},
\code{total_counts} (the \code{obs} column of each cell's total count over all
its genes, which the viewer normalizes by) and the others, except
\code{out_path}, \code{format}, \code{zarr_format}, \code{force} and
\code{priority_seed}: a served object's cells are in the priority order of
seed 0, the subsampling specification's default, so the viewer's default
subsample is the first rows of every array (the Python package's served store
uses the same seed). For a path: \code{dataset_id}, \code{dataset_name} and the launch
defaults (\code{embedding_defaults}, \code{latent_key}, \code{obs_keys},
\code{var_gene_id_column}, \code{vector_field_default},
\code{modality}, \code{normalize_embeddings},
\code{centroid_min_points}, and \code{knn_key}, the \code{obsp} graph drawn,
and \code{expression_source}, the matrix genes are read from: \code{"X"},
\code{"raw"} or \code{"layer:<name>"}, as the Python package's
\code{serve_anndata()} takes them), which the browser checks against the
file. (An object's graph, its record and matrix are the ones passed or found:
\code{connectivities}, \code{neighbors}, \code{gene_expression}. The counts it
keeps beside its \code{data} or \code{logcounts} are shown too, as
\code{layers['counts']}, which the methods that need counts read; other layers
are named in \code{layers}.) Without
\code{dataset_id} and \code{dataset_name} (and no record of them in the object,
\code{misc$cellucid} or \code{metadata(x)$cellucid}), the dataset is named after
the expression passed as \code{data}, or the file. Of a file, only a Zarr
store's own identity (\code{uns['cellucid']}) is read; an \code{.h5ad} or
\code{.h5mu} is named after the file (this package reads no HDF5), where
the Python package's \code{serve_anndata()} reads its \code{uns['cellucid']} and
refuses a file that names none. Sessions are kept under the id, so give
\code{dataset_id} to keep them across both.}
\item{pane}{Where the viewer opens: \code{"auto"} the cell's output in a
Jupyter notebook (an IRkernel session), else the RStudio or Positron Viewer
pane when there is one, else the browser; \code{"notebook"} the cell's output
only; \code{"viewer"} the pane only; \code{"browser"} the default browser;
\code{"none"} nowhere (the address is printed). See "In a Jupyter notebook"
below.}
\item{height}{The height in pixels of the viewer in a Jupyter notebook's
output, as \code{show_anndata(height = )} takes it. A Viewer pane or a browser
window has its own.}
\item{port}{The port to serve on. The default 8765 is the one local address
Google accepts for opening Google Drive files (community annotation's GitHub
sign-in works only on app.cellucid.com); when it is taken, the next free
port is used and the message says so. A port you choose is used or refused;
one that browsers refuse (6000, for one) is used, and a message says so.
\code{0} picks a free port.}
\item{host}{The address to listen on. The default listens on this machine
only -- which, on a machine several people use at once (an HPC node, RStudio
Server, Posit Workbench), is every user of it: the served data carries no
secret, so any of them can read it while the viewer runs; use the Jupyter
widget (no port) or a machine only you use when that matters.
\code{"0.0.0.0"} listens on every interface (others on the network can then
open the viewer).}
\item{allowed_hosts}{Extra host names the server answers to, needed only behind
a proxy that forwards to it under another name (RStudio Server, Posit
Workbench, a reverse proxy): bare names such as \code{"rstudio.example.org"},
matched on any port.}
\item{serve_web_ui}{\code{FALSE} serves the data and the channel only, for a
viewer page served elsewhere.}
\item{web_cache_dir}{The folder the web app is kept in, a folder of its own;
\code{tools::R_user_dir("cellucid", "cache")/web} when \code{NULL}.}
\item{web_source_url}{The site the web app is downloaded from, at first use and
whenever it publishes a new build. \code{NULL} serves what the folder keeps,
with no network access. In a Jupyter notebook the browser loads the app
from this site itself (it must then be an http(s) address).}
\item{cache_bytes}{The memory the served store may keep of what it makes by
a transform, in bytes (least recently used first out); \code{NULL} keeps a
64th of the memory this process may use (the machine's, or less where a
cgroup limits it, such as a Slurm job's \option{--mem}; 256 MiB on a 16 GB
machine), the share the web app gives its decoded chunks and the Python package's served stores keep:
chunks of text and of a dense matrix. A chunk that is a slice of a vector
(most of them) is made again each time, in one pass at memory speed, and
never kept. An object's sparse expression matrix is laid out gene-major
once, in the background, from the moment the viewer starts (X first, then
any other matrix), on every core the process may use (on Linux its
affinity, such as a Slurm job's or a container's cores, never the whole
machine's; at most a cgroup CPU quota, \code{getOption("mc.cores")} where it
is set, and two under \command{R CMD check}): each
thread lays out a share of its cells (a genes x cells matrix: its values of
each gene counted, then placed, one binary search a cell plus a write a
value) or of its genes (a cells x genes matrix: each gene's values sorted by
priority), into memory-mapped scratch files in R's temporary folder (removed
as soon as they are mapped; the operating system keeps their pages or
writes them to disk), never a copy in R's memory, as the Python package's
served store lays its matrices out. Until a matrix is laid out, a gene the
viewer reads is made from the layout's progress: the values already laid
out are copied, and those of the cells not reached yet are found by one
scan of the matrix's values in its own order, on the same cores while the
layout stands; when the layout would end sooner (a gene asked near its end,
or a burst of genes), it is waited for. Then a
gene, or a subsample's first values of one, is a copy of its bytes. A dense matrix is
read through its transpose, block by block, and never copied whole. A matrix
held outside R's memory (BPCells, a DelayedArray backend) is read only by
R's own thread, so it is laid out there, before the viewer opens, block by
block into the same scratch files (8 bytes a stored value): one pass counts
its values, then each pass places as many as a quarter of the memory this
process may use holds; it is never held whole in R's memory, whatever its size. The
neighbor graph is not copied either: each chunk of it (\eqn{2^{18}}
entries) is made from the graph as it is, both axes in priority order, when
the viewer reads it, and not kept (at one million cells and 20 million
edges the served store holds no second graph).}
\item{quiet}{\code{TRUE} prints nothing: neither the address nor the notes
reading the data writes (columns not stored, gene names made unique), each
a message of class \code{cellucid_note} as \code{\link{cellucid_prepare}()}
says it.}
\item{wait}{\code{TRUE} answers the viewer until it is stopped (\code{Ctrl+C}, or
\code{cellucid_stop()} in a handler), and only then returns: for a script or a
batch job, which ends after its last line.}
\item{viewer}{A viewer \code{cellucid_view()} or \code{cellucid_serve()}
returned.}
}
\value{
\code{cellucid_view()} and \code{cellucid_serve()} return the viewer,
invisibly: pass it to \code{\link{cellucid_act}()} and the action functions
(\code{\link{cellucid_color_by}()}, \code{\link{cellucid_highlight_cells}()},
\ldots), \code{\link{cellucid_on}()} and the other functions that talk to it.
\code{cellucid_stop()} returns the viewer invisibly; \code{cellucid_stop_all()}
the number of viewers stopped; \code{cellucid_viewers()} a list of the
running viewers, the first started first.
}
\description{
\code{cellucid_view()} opens a Seurat, SingleCellExperiment or
SummarizedExperiment object, or a file, in the Cellucid viewer: in a Jupyter
notebook cell's output, the RStudio or Positron Viewer pane, or a browser. \code{cellucid_serve()} serves it for a
browser elsewhere (a computing cluster reached through an SSH tunnel) and
prints the address. Neither needs Python.
}
\details{
An object is read once, when the viewer starts, into the store
\code{cellucid_prepare(format = "zarr")} would write -- the same plan, the
same arrays and values -- held in memory: its metadata is built at once and
every chunk is made only when the viewer asks for it, so a large object opens
in about the time its cells' annotations and first embedding take. The served
store is not compressed (it declares no compressor), since the browser reads
it over the loopback interface, where deflating each chunk on R's one thread
cost far more than the bytes it saved; files \code{cellucid_prepare()} writes
are compressed. The browser reads it as it reads any Cellucid-ready AnnData,
with range requests. Its cells are in priority order (seed 0, as
\code{cellucid_prepare()} writes them by default), so a subsample the viewer
opens is the first rows of every array and the first entries of every gene,
and only its cells are sent; the original positions, which selections,
highlights and labels name, are the ones \code{cellucid_prepare()} gives:
an object read from a file in priority order whose record
(\code{misc$cellucid$priority}, \code{metadata(x)$cellucid$priority}) still
describes its cells is put back in its original order first; any other is
taken in its own order, and a \code{cellucid_original_position} column
without such a record names nothing (a warning says so). An object
changed after the viewer started is not shown changed (R copies on change):
view it again. A path is served from disk as it is, with exact
\code{Range} answers; the browser reads the file itself. R has no HDF5
reader and no reader of Zarr chunks to serve a file in priority order, so
for a file whose cells are not in priority order already (a Zarr store
\code{cellucid_prepare()} wrote is) the viewer says so as it starts: a
subsample then reads the storage blocks that hold its cells. To send only
its cells, read the file into R and view the object, write it once with
\code{cellucid_prepare()}, or serve it from Python (\code{cellucid serve}),
which serves \code{.h5ad}, \code{.h5mu}, Loom, Cell Ranger and AnnData and
MuData Zarr files in priority order. An \code{.rds} or
\code{.rda} file and a MatrixMarket folder are read whole once by the browser.
A file served as it
is is listed to the viewer with its size and a strong \code{ETag} -- its
size, modification time, status-change time and identity (inode; on
Windows NTFS's change time and file index), read from the file opened when
the viewer asks -- the validator its bytes are answered with: the
browser keeps what it read of the file (its byte cache, gene indexes, an
\code{.rds} converted once) under that version across visits, and a file
rewritten while it is served, in place or replaced, is a new version, never
read into what was kept of the old one.

The server runs in the background (\pkg{httpuv}): the R console stays usable
while the viewer is open, and the viewer's requests are answered whenever R is
idle. A script (\command{Rscript}, a batch job) ends after its last line and the
server with it: \code{cellucid_serve(data, wait = TRUE)} answers until the
script is stopped. The server answers only requests that name it (the \code{Host} check refuses
DNS-rebinding pages with 421) -- unless it listens on a non-loopback IP address
(\code{host = "0.0.0.0"}, say) with no \code{allowed_hosts}, an explicit request
for network exposure whose names cannot be known -- and opens the viewer channel -- a WebSocket that
carries commands to the viewer and its events back -- only for a page of its
own, a loopback or an \code{allowed_hosts} origin, and only with the viewer's
token, which the printed address carries (so another user of the machine can
read the served data but cannot drive the viewer without that address). The
browser lets only the hosted app's pages (origins \code{https://app.cellucid.com}
and \code{https://cellucid.com}) and pages on this machine read the data across
origins. The channel is pinged every
20 seconds, so a proxy between the page and R (RStudio Server, Posit
Workbench) does not close it for being idle, and a socket that does not say
who it is within 60 seconds is closed. The web app itself is the
published build of \url{https://app.cellucid.com}, kept in \code{web_cache_dir}:
the first viewer downloads what the app needs (about 7 MB), a later one what a
new build changed, and the rest when the page asks for it. A file is served
only when its SHA-256 is the one the build's list of files declares. When the
site cannot be reached, what is kept is served, and when the folder cannot be
written to, the viewer works and the next one downloads the app again; a message
says so. A line that stands still is waited for, and a message says that too; when
it stays silent the call stops, and the next viewer goes on from what is here. In
the minutes after a release in which the site still has the app of
the release before, the call stops and says to try again.
\code{\link{cellucid_clear_web_cache}()} removes the folder.
With the app's own files the server sends the three cross-origin isolation
headers (\code{Cross-Origin-Opener-Policy: same-origin},
\code{Cross-Origin-Embedder-Policy: require-corp},
\code{Cross-Origin-Resource-Policy: cross-origin}) on every answer, as a host
of the app does, so a viewer in a browser tab at a loopback address is
cross-origin isolated and may share memory between its threads. The pages the
build's inventory lists as served without them (the window Google's sign-in
runs in) carry none, and neither do the data routes and the channel, which
the page reads without them. A viewer in the Viewer pane is a frame of the
IDE's page, and a frame is isolated only when the page around it is.

Several viewers run at once, each on its own port. \code{cellucid_stop()}
tells an open page to freeze (it keeps its last complete view, since R no
longer serves it), closes the viewer's channel, waits for
the page to answer the close (at most a second, so that the close reaches it)
and frees its port, as the Python package's \code{stop()} does; \code{cellucid_stop_all()}
stops every viewer of the session. A viewer whose server did not stop is an
error once the others are stopped, and stays listed, so it can be stopped again.

A Viewer pane that renders without WebGL stays blank: view it with
\code{pane = "browser"}.
}
\section{In a Jupyter notebook}{
In a Jupyter notebook with the R kernel (IRkernel: JupyterLab, Jupyter
Notebook 7, VS Code), \code{cellucid_view()} shows the viewer in the cell's
output: a notebook widget -- the one the Python package's \code{show_anndata()}
shows -- that frames the Cellucid app loaded from \code{web_source_url} and
reaches this R session through the kernel's own connection (a Jupyter comm).
No server is started and no port is opened, so it works the same on a laptop
and on a remote JupyterHub. It needs the \pkg{IRkernel} and \pkg{IRdisplay}
packages and the \code{anywidget} Python package where the notebook server
runs (\code{pip install anywidget}), which shows the widget. The app in the
output is a frame of the notebook's page, so it is not cross-origin isolated:
it works the same, on buffers handed between its threads.

The kernel hands the widget the viewer's messages between cells: while a cell
runs, the viewer waits for data it has not read yet, and a call that waits
for the viewer (\code{cellucid_wait_ready()}, or
\code{cellucid_session_result()} or \code{cellucid_action_result()} before
the viewer answered) stops at once with what to do instead; actions never
wait.
Hooks registered with \code{cellucid_on()} run, and \code{cellucid_selection()}
is current, whenever the kernel is idle. \code{port}, \code{host},
\code{allowed_hosts}, \code{serve_web_ui} and \code{web_cache_dir} do not
apply.

A cell run again replaces its output: the viewer \code{cellucid_view()}
showed in the cell's earlier run is stopped (\code{cellucid_stop()}), its
object's matrices, memoized arrays and chunk cache let go, unless another
cell shows it too. The cell is known by the id the front end sends with each
run (JupyterLab, Notebook 7, VS Code). Where no cell id is sent, and outside
a notebook, \code{cellucid_view()} of a dataset stops the earlier viewer it
showed of the same dataset id, and says so; give two objects you compare a
\code{dataset_id} each. A viewer of \code{cellucid_serve()} stays.

In Google Colab's R runtime (detected from its \code{COLAB_RELEASE_TAG}
environment variable) the widget's display also names Colab's widget manager,
as \code{google.colab.output.enable_custom_widget_manager()} does for Python:
Colab shows third-party widgets only then. The widget's module is then loaded
from jsDelivr.

A notebook front end that does not show widgets shows the widget's text
instead. A server is no way around it inside IRkernel, which never runs R's
event loop between cells, so \code{cellucid_serve()} in a notebook is
refused. Serve from an R session outside the notebook (R in
a terminal, on the same machine) and open the viewer in a browser tab, or
write the data with \code{cellucid_prepare()} and open it at
\url{https://app.cellucid.com} or with the Python package's
\code{show_anndata()}.
}
\section{AI apps on this computer}{
Once the person has turned agent access on -- \code{\link{cellucid_mcp}()}
or the Python package's \code{cellucid mcp}, registered with an AI app, makes
the agents folder (\env{CELLUCID_AGENTS_DIR}, else the user's cache folder)
when it starts -- a viewer with a server (\code{cellucid_view()} outside a
notebook, \code{cellucid_serve()}) is published to AI apps on this
computer while it runs. Until that folder exists, a viewer writes nothing
there, or anywhere else outside R's temporary directory, for agents. Published,
it has a record readable by this user only in the agents folder, naming an endpoint
of the viewer's own server, \code{/_cellucid/agent/<viewer id>}, that takes a
secret token and answers this computer only, never a browser. Through it
\code{\link{cellucid_mcp}()}, or the Python package's \code{cellucid mcp}, lets
an app such as Claude Code work in the viewer under the person's permission
settings. \code{cellucid_stop()} withdraws it (so does R's exit). A notebook
widget's viewer has no server and is not published. The record names where the
viewer is served, never its page address (which carries the viewer's
token). See \code{\link{cellucid_mcp}()} for the folder's rules.

Note on refusals: an argument, a file or a folder that cannot be used stops
with an error of class \code{cellucid_argument_error}; a viewer that cannot be
served or shown (its port is taken, its host is not this machine's), or that
has stopped, with one of class \code{cellucid_viewer_error}; and a web app
that can be neither downloaded nor read from the cache with one of class
\code{cellucid_web_cache_error}. The \code{code} of each names the rule
(\code{"argument-file-format"}, \code{"viewer-port-taken"},
\code{"web-app-unavailable"}).
}
\seealso{
\code{\link{cellucid_mcp}()} for AI apps on this computer;
\code{\link{cellucid_act}()} (and one function per action, such as
\code{\link{cellucid_highlight_cells}()}) and \code{\link{cellucid_on}()} to
talk to the viewer, \code{\link{cellucid_prepare}()} to write the same store
to share.
}
\examples{
if (interactive() && requireNamespace("SeuratObject", quietly = TRUE)) {
  data("pbmc_small", package = "SeuratObject")
  viewer <- cellucid_view(SeuratObject::UpdateSeuratObject(pbmc_small))
  cellucid_highlight_cells(viewer, colnames(pbmc_small)[1:10])
  cellucid_stop(viewer)
}

# Serve the data without the web app, on a free port, and stop it.
if (requireNamespace("SeuratObject", quietly = TRUE)) {
  data("pbmc_small", package = "SeuratObject")
  viewer <- cellucid_serve(
    SeuratObject::UpdateSeuratObject(pbmc_small),
    port = 0L, serve_web_ui = FALSE, quiet = TRUE
  )
  viewer
  cellucid_stop(viewer)
}
}
