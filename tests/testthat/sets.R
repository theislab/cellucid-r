# The two short sets of test files, by the name testthat's `filter` knows each by (test-<name>.R); every file of this
# folder is the full run. tests/testthat.R runs `cran_set` where NOT_CRAN is not "true", tools/test-core.R runs
# `core_set`. This file holds no test, and testthat does not source it.

# What a CRAN machine can tell that ours cannot: that on its platform and its R the package loads, writes a store from
# every kind of object and reads it back, serves and answers, reads a session, and computes the shared fixtures' exact
# numbers. Each of these is here once, in its plainest case: its other cases, its refusals and its names are answered
# alike by every machine, and are in files of the core or the full run. Nothing here needs Python, the network or a
# sibling checkout, and nothing checks prose or the repository. CRAN's whole check has ten minutes on a Windows machine
# several times slower than a developer's, so a file added here is a few seconds long, and one that grows past what it
# tells is split; tools/check-cran.R holds the sum to its bound (developer docs 38, "What CRAN runs").
cran_set <- c(
  "object-kinds",                # prepare and the writer, from one object of each kind people hold
  "prepare",                     # the store it writes, read back
  "round-trip",                  # the viewer's state and a session file pulled onto objects
  "viewer-history",              # the server and its channel on a port, a session pushed through it
  "viewer-runtime",              # cellucid_serve() and cellucid_view() answering over HTTP
  "viewer-widget",               # the served store and the channel, end to end without a port
  "native-encoding",             # text in a session that is not UTF-8
  "data-mapping-conformance",    # the data-mapping rules against the shared fixture
  "subsample-conformance",       # the subsampling rules against the shared fixture
  "transition-drift",            # the drift's numbers against the shared fixture
  "latent-outliers-conformance"  # the outlier quantiles' bytes against the shared fixture
)

# The fast run after a change: what CRAN runs, then the rest of the package's parts once.
core_set <- c(
  cran_set,
  "dataset-from",                # what each kind of object holds: its names, records, colors and refusals
  "viewer-protocol",             # the viewer channel's messages
  "sessions",                    # sessions read, and each apply rule
  "session-golden-apply",        # the golden's applies: the shared plans
  "session-computed",            # the computed results a session carries, written on the objects
  "anndata-round-trip",          # the round-trip cases of the core tier: the golden applied to an SCE and a Seurat object
  "actions",                     # the generated actions
  "comment-history"              # comments and test names hold no history
)

# The `filter` that keeps exactly the files of `set` in `folder`; a name without a file (one renamed) is an error, so it
# never drops out of a set unseen.
set_filter <- function(set, folder) {
  missing <- set[!file.exists(file.path(folder, paste0("test-", set, ".R")))]
  if (length(missing) > 0L) stop("tests/testthat/sets.R names no test file: ", paste(missing, collapse = ", "), call. = FALSE)
  paste0("^(", paste(set, collapse = "|"), ")$")
}
