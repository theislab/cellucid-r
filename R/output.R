# Where the store is written, and how it reaches that path: the whole store is
# written beside its target under a temporary name, and moved into place only
# once it is complete, so an interrupted or failed call never leaves a
# half-written store at the path a viewer would open.

.dir_create <- function(path) {
  if (!dir.exists(path)) {
    created <- dir.create(path, recursive = TRUE, showWarnings = FALSE)
    if (!created && !dir.exists(path)) {
      .abort("Could not create directory: ", path)
    }
  }
  invisible(path)
}

# Run `write`, which writes to `path`, and stop when not everything was
# written. Base R says by a warning alone -- from writeBin(), or for the last
# buffer from the connection's close -- that the disk, or a quota on it, took
# no more, and goes on: what is there then is cut, and would pass for whole.
.written <- function(write, path) {
  problem <- NULL
  withCallingHandlers(write, warning = function(condition) {
    # The last one names the cause: the close says why, a write only that.
    problem <<- conditionMessage(condition)
    invokeRestart("muffleWarning")
  })
  if (!is.null(problem)) {
    .write_refused("write-cut", "Could not write ", path, " whole (is the disk, or your quota on it, full?): ", problem, ".")
  }
  invisible(NULL)
}

# A file of `bytes` at `path`, whole or an error; `named` is what the error
# calls it (a store by its target, not by the staging it is written in).
.write_file <- function(bytes, path, named = path) .written(writeBin(bytes, path), named)

# The file `path` leads to: itself, or what a symbolic link points to, through
# every link of a chain, there or not yet.
.link_end <- function(path) {
  end <- path
  for (link in seq_len(40L)) { # as many as Linux follows
    to <- Sys.readlink(end)
    if (is.na(to) || !nzchar(to)) return(end)
    end <- if (startsWith(to, "/")) to else file.path(dirname(end), to)
  }
  .write_refused("write-link-loop", path, " is a symbolic link that leads back to itself.")
}

# Give what was written for `path` its place, `to`; a file (`access`) keeps
# the access of the one it replaces. Why it cannot have it is a warning of
# file.rename()'s.
.move_into_place <- function(written, to, path, access) {
  problem <- if (!access || .native_keep_access(to, written)) NULL else "its permissions could not be kept"
  moved <- is.null(problem) && withCallingHandlers(file.rename(written, to), warning = function(condition) {
    problem <<- conditionMessage(condition)
    invokeRestart("muffleWarning")
  })
  if (!moved) {
    .write_refused("write-not-moved", "Could not move what was written to ", path, if (!is.null(problem)) paste0(": ", problem), ".")
  }
}

# Replace the file at `path`: `write` is given a path beside it, which takes
# its place in one step once written, so a write that fails leaves what was
# there. For everybody else it stays the file it was: where `path` is a
# symbolic link, the file it leads to is the one written and the link stays,
# and who may read it still may. A file this process may not write is refused,
# as writing into it would be, though its folder would allow another in its
# place (cellucid-python's _whole_file.py).
.replace_whole <- function(path, write) {
  file <- .link_end(path)
  if (file.exists(file) && file.access(file, 2L) != 0L) .write_refused("write-not-allowed", "You may not write ", path, ".")
  folder <- dirname(file)
  if (!dir.exists(folder)) .write_refused("write-folder-missing", "There is no folder ", folder, ", so ", path, " was not written.")
  if (file.access(folder, 2L) != 0L) {
    .write_refused("write-not-allowed", "You may not write in ", folder, ", so ", path, " was not written.")
  }
  partial <- file.path(folder, paste0(".", basename(file), ".", .owner_tag(), ".partial"))
  on.exit(unlink(partial), add = TRUE)
  .written(write(partial), path)
  .move_into_place(partial, file, path, access = TRUE)
  invisible(path)
}

# `path` from the root, its links followed as far as it exists: one answer before and after the file and its folders
# are made. normalizePath() gives back what does not exist yet as it was written: relative, through a link, or in the
# short names of Windows (RUNNER~1).
.resolved_path <- function(path) {
  there <- path
  below <- character()
  while (!file.exists(there) && dirname(there) != there) {
    below <- c(basename(there), below)
    there <- dirname(there)
  }
  there <- normalizePath(there, winslash = "/", mustWork = FALSE)
  if (length(below) == 0L) there else paste(c(sub("/$", "", there), below), collapse = "/")
}

# Refuse to replace the store at `path` where one of `sources`, the files and
# stores the call reads as it writes, is it or lies in it.
.require_not_source <- function(path, sources) {
  within <- function(source) startsWith(paste0(normalizePath(source, winslash = "/", mustWork = FALSE), "/"), paste0(path, "/"))
  if (file.exists(path) && any(vapply(sources, within, logical(1L)))) {
    .argument_refused(
      "argument-out-path-source",
      path, " is what your data is read from, and force = TRUE would replace it with the Cellucid-ready copy, which ",
      "leaves out its layers, raw and most of uns. Write to another path."
    )
  }
}

# The suffix tells the web app, a host, and a person what the path holds, so
# out_path must end in the suffix of the chosen format: a folder ending in
# ".zarr", or one ZIP file ending in ".zarr.zip".
.resolve_output_path <- function(out_path, format, force) {
  out_path <- .validate_required_string(out_path, "out_path")
  zip <- identical(format, "zarr.zip")
  suffix <- .output_formats[[format]]
  name <- basename(out_path)
  lowered <- tolower(name)
  present <- if (endsWith(lowered, ".zarr.zip")) {
    ".zarr.zip"
  } else if (endsWith(lowered, ".zarr")) {
    ".zarr"
  } else if (endsWith(lowered, ".h5ad")) {
    ".h5ad"
  } else {
    NA_character_
  }
  if (!identical(present, suffix) || nchar(name) <= nchar(suffix)) {
    stem <- if (is.na(present)) name else substr(name, 1L, nchar(name) - nchar(present))
    if (!nzchar(stem)) stem <- "data"
    instead <- if (grepl("[/\\\\]", out_path)) {
      file.path(dirname(out_path), paste0(stem, suffix))
    } else {
      paste0(stem, suffix)
    }
    problem <- if (is.na(present)) {
      paste0("does not end in \"", suffix, "\"")
    } else if (identical(present, suffix)) {
      "is only the suffix"
    } else if (identical(present, ".h5ad")) {
      paste0(
        "ends in \".h5ad\", which this package does not write (Python's ",
        "cellucid.prepare(format = \"h5ad\") does)"
      )
    } else {
      paste0(
        "ends in \"", present, "\", which format = \"",
        names(.output_formats)[.output_formats == present], "\" writes"
      )
    }
    .argument_refused(
      "argument-out-path-suffix",
      "format = \"", format, "\" writes ",
      if (zip) "one .zarr.zip file" else "a .zarr folder",
      ", and out_path '", out_path, "' ", problem, ": write '", instead,
      "' instead."
    )
  }
  parent <- .resolved_path(dirname(path.expand(out_path)))
  path <- file.path(parent, basename(out_path))
  # A link whose target is gone is no file to file.exists(), and stands there all the same.
  is_link <- !Sys.readlink(path) %in% c("", NA)
  if (file.exists(path) || is_link) {
    if (!force) {
      .argument_refused(
        "argument-out-path-exists", path, " already exists; pass force = TRUE to replace it. If it is the store your ",
        "data came from, write to another path: the Cellucid-ready copy keeps one expression matrix a modality, and ",
        "neither layers nor the rest of uns."
      )
    }
    if (is_link) {
      .argument_refused("argument-out-path-link", path, " is a symbolic link; remove it yourself if it should go.")
    }
    is_folder <- dir.exists(path)
    if (zip && is_folder) {
      .argument_refused(
        "argument-out-path-folder",
        path, " is a folder, and format = \"zarr.zip\" writes a file; remove it ",
        "yourself if it should go."
      )
    }
    is_store <- is_folder && (file.exists(file.path(path, ".zgroup")) || file.exists(file.path(path, "zarr.json")))
    if (!zip && !is_store) {
      .argument_refused(
        "argument-out-path-not-store",
        path, " exists and is not a Zarr store, so force = TRUE does not ",
        "replace it; remove it yourself if it should go."
      )
    }
  }
  folder <- parent
  while (!file.exists(folder) && dirname(folder) != folder) folder <- dirname(folder)
  if (file.access(folder, 2L) != 0L) {
    .argument_refused(
      "argument-out-path-unwritable",
      "You may not write in ", folder, ", where out_path puts the ", if (zip) "file" else "folder",
      ". Write to a folder of your own."
    )
  }
  list(path = path, parent = parent, zip = zip)
}

# How the names of a writer's temporary siblings of the target start:
# .<name>.<computer>.<namespace>., then its process id and .partial (the store
# being written) or .replaced (the target it moved aside). A process id means
# something only among the processes numbered with it: on its own computer, and
# there in its own process-id namespace (a container's, on Linux). A folder may
# be shared by several (a cluster's nodes, containers of one host), so the name
# says whose it is, as cellucid-python's owner_tag() (_owners.py) names it.
.staging_prefix <- function(target) {
  paste0(".", basename(target$path), ".", .owner_machine(), ".")
}

# This process as what it keeps on disk names it (its staging, its viewers'
# records): <computer>.<namespace>.<process id>, as cellucid-python's
# owner_tag() (_owners.py).
.owner_tag <- function() paste0(.owner_machine(), ".", Sys.getpid())

# Where a process id names one process: this computer and its process-id
# namespace, as the number of /proc/self/ns/pid on Linux, empty elsewhere.
.owner_machine <- function() paste0(.owner_host(), ".", .owner_namespace())

# This computer's name, as cellucid-python's socket.gethostname() gives it.
.owner_host <- function() Sys.info()[["nodename"]]

.owner_namespace <- function() {
  if (!identical(Sys.info()[["sysname"]], "Linux")) return("")
  link <- Sys.readlink("/proc/self/ns/pid")
  found <- regmatches(link, regexec("^pid:\\[([0-9]+)\\]$", link))[[1L]]
  if (length(found) == 2L) found[[2L]] else ""
}

# Whether an owner (.owner_tag()) is a process of this computer and namespace,
# which can be asked from here whether it runs.
.owner_here <- function(tag) {
  machine <- sub("\\.[0-9]+$", "", tag)
  !identical(machine, tag) && identical(machine, .owner_machine())
}

# Whether the process an owner names is known to have ended: FALSE for one that
# runs, one of another computer or namespace, and a text that names none.
.owner_gone <- function(tag) {
  .owner_here(tag) && !isTRUE(.native_process_alive(as.numeric(sub("^.*\\.", "", tag))))
}

# What a writer of this computer and namespace killed before it finished (its
# process gone) left beside the target, settled: the store it had moved aside
# is put back when nothing is at the target, being the only one, and everything
# else is removed. Another computer's or container's are left: whether its
# process still writes cannot be asked from here.
.settle_staging <- function(target) {
  name <- paste0(".", basename(target$path), ".")
  for (entry in list.files(target$parent, all.files = TRUE, no.. = TRUE)) {
    if (!startsWith(entry, name)) next
    rest <- substring(entry, nchar(name) + 1L)
    found <- regmatches(rest, regexec("^(.+)\\.(partial|replaced)$", rest))[[1L]]
    if (length(found) != 3L || !.owner_gone(found[[2L]])) next
    left <- file.path(target$parent, entry)
    if (found[[3L]] == "replaced" && !file.exists(target$path)) {
      suppressWarnings(file.rename(left, target$path))
    } else {
      unlink(left, recursive = TRUE, force = TRUE)
    }
  }
  invisible(NULL)
}

# Move the finished store to its target. A file (.zarr.zip) takes the place of
# a file in one step: whatever happens, the old or the new one is there. A
# folder cannot be moved over one that holds something, so the old one is moved
# aside (`replaced`) first, and put back when the new one cannot take its place
# -- by the next writer (.settle_staging()) when R ends between the two. A file
# keeps the access of the one it replaces; a folder's many have R's umask.
.put_in_place <- function(staging, target, replaced) {
  aside <- !target$zip && file.exists(target$path)
  if (aside && !file.rename(target$path, replaced)) {
    .write_refused("write-not-moved", "Could not move the existing ", target$path, " aside to replace it.")
  }
  tryCatch(.move_into_place(staging, target$path, target$path, access = target$zip), cellucid_write_error = function(error) {
    if (aside) file.rename(replaced, target$path)
    stop(error)
  })
  if (aside && unlink(replaced, recursive = TRUE, force = TRUE) != 0L) {
    .warn(target$path, " is written, but ", replaced, ", which nothing needs any more, could not be removed: remove it yourself.")
  }
  invisible(NULL)
}

# Write the store to a temporary sibling of the target, then move it into
# place, replacing what was there only after the new store is complete.
.write_output <- function(target, write) {
  .dir_create(target$parent)
  .settle_staging(target)
  tag <- paste0(.staging_prefix(target), Sys.getpid())
  staging <- file.path(target$parent, paste0(tag, ".partial"))
  replaced <- file.path(target$parent, paste0(tag, ".replaced"))
  unlink(c(staging, replaced), recursive = TRUE, force = TRUE)
  store <- .store_open(staging, zip = target$zip, zarr_format = target$zarr_format, named = target$path)
  on.exit({
    .store_abort(store)
    unlink(staging, recursive = TRUE, force = TRUE)
  }, add = TRUE)
  write(store)
  .store_close(store)
  .put_in_place(staging, target, replaced)
  invisible(target$path)
}
