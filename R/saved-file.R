# Where the file one action of the viewer writes goes on this computer: its
# `save_to` (cellucid_act(), and the function of every action that writes a
# file or draws a picture). `save_to` names the file, or a folder for it. A
# file named takes the place of one already there, whole or not at all. Its
# folders are made before the viewer is asked, so a place nobody may write in
# is told before the work. Into a folder (one that is there, or a path that
# ends in a slash) the file goes under the name the viewer gives it, numbered
# where that name is taken. cellucid-python's _saved_file.py.

# A file name's ending, its dot included (".csv", ".zarr.zip"); "" when it has
# none.
.file_ending <- function(name) {
  long <- ".zarr.zip"
  if (endsWith(tolower(name), long) && nchar(name) > nchar(long)) return(substring(name, nchar(name) - nchar(long) + 1L))
  found <- regmatches(name, regexpr("(?<=[^.])\\.[^.]+$", name, perl = TRUE))
  if (length(found) == 0L) "" else found
}

# Where `save_to` says, held to where this session works now: `path`, and
# whether that is the folder (`in_folder`) or the file.
.saved_file <- function(save_to) {
  if (!is.character(save_to) || length(save_to) != 1L || is.na(save_to) || !nzchar(trimws(save_to))) {
    .argument_refused("argument-path", "save_to must be the path of a file or of a folder; not ", .format_value(save_to), ".")
  }
  path <- path.expand(save_to)
  in_folder <- grepl("[/\\\\]$", path) || dir.exists(path)
  path <- .resolved_path(sub("(.)[/\\\\]+$", "\\1", path))
  above <- if (in_folder) path else dirname(path)
  while (!file.exists(above) && !identical(dirname(above), above)) above <- dirname(above)
  if (!dir.exists(above)) .argument_refused("argument-path", "save_to is in ", above, ", which is a file and no folder.")
  list(path = path, in_folder = in_folder)
}

# Make the folder `file` (.saved_file()) goes in; stops where this session may
# not write.
.make_its_folder <- function(file) {
  folder <- if (file$in_folder) file$path else dirname(file$path)
  if (!dir.exists(folder) && !dir.create(folder, recursive = TRUE, showWarnings = FALSE) && !dir.exists(folder)) {
    .write_refused("write-not-allowed", "Could not make the folder ", folder, ".")
  }
  if (file.access(folder, 2L) != 0L) .write_refused("write-not-allowed", "You may not write in ", folder, ".")
}

# Write the file the viewer calls `name` where `file` says; the path it has
# then.
.save_file <- function(file, name, bytes) {
  path <- if (file$in_folder) .free_path(file$path, name) else .path_named_for(file$path, name)
  .replace_whole(path, function(partial) writeBin(bytes, partial))
}

# `name` in `folder`, or with the first number that is free: "x (2).csv".
.free_path <- function(folder, name) {
  ending <- .file_ending(name)
  stem <- substr(name, 1L, nchar(name) - nchar(ending))
  path <- file.path(folder, name)
  number <- 1L
  while (file.exists(path)) {
    number <- number + 1L
    path <- file.path(folder, paste0(stem, " (", number, ")", ending))
  }
  path
}

# The path given, with the ending of the file `name` where it has none; one
# with another ending is refused, since what opens the file would take it for
# what it is not.
.path_named_for <- function(path, name) {
  ending <- .file_ending(name)
  if (endsWith(tolower(path), tolower(ending))) return(path)
  if (!nzchar(.file_ending(basename(path)))) return(paste0(path, ending))
  .argument_refused("argument-save-to-ending", "save_to names the file ", basename(path), ", and the viewer wrote ", name,
                    ": end the path in ", ending, ", or name a folder.")
}

# Whether an action's outcome is a picture (its `png`, as base64).
.is_picture <- function(entry) !is.null(entry$result$properties[["png"]])

# Whether an action hands over a file `save_to` can place: one it writes, or
# its picture.
.writes_file <- function(entry) identical(entry$confirm, "writes-file") || .is_picture(entry)

# Where the file of the action `entry` (the call `caller`) goes, and its
# parameters with the `format` the path's ending says, for an action that takes one and is given
# none.
.file_to_save <- function(entry, caller, save_to, params) {
  if (!.writes_file(entry)) {
    named <- Filter(.writes_file, .action_catalog())
    .action_argument_refused("action-writes-no-file", caller, " writes no file, so there is none to save; save_to is for ",
                             paste0("cellucid_", vapply(named, function(each) each$tool, ""), "()", collapse = ", "), ".")
  }
  file <- .saved_file(save_to)
  formats <- unlist(entry$params$properties$format$enum)
  given <- if (file$in_folder) "" else sub("^\\.", "", tolower(.file_ending(basename(file$path))))
  if (length(formats) > 0L && nzchar(given)) {
    allowed <- params[["format"]] %||% formats
    if (!given %in% allowed) {
      .action_argument_refused("argument-save-to-ending", "save_to ends in .", given, ", and ", caller, " writes ",
                               paste(allowed, collapse = " or "), ": end the path in that, or name a folder.")
    }
    params[["format"]] <- given
  }
  list(file = file, params = params)
}

# A file an action wrote, before the action's answer: written where its
# `save_to` says, or dropped when nobody waits for it.
.take_action_file <- function(viewer, id, name, bytes) {
  record <- viewer$action_requests[[id]]
  if (is.null(record$file) || .action_answered(record)) return(invisible(NULL))
  failure <- tryCatch({
    record$saved <- .save_file(record$file, name, bytes)
    NULL
  }, error = identity)
  if (!is.null(failure)) .file_not_saved(viewer, id, failure)
  invisible(NULL)
}

# The request's failure, told now: what its action answers is no use without
# the file. cellucid_action_result() raises it as it is.
.file_not_saved <- function(viewer, id, failure) {
  viewer$action_requests[[id]]$failure <- failure
  .deliver_event(viewer, list(type = "command_error", payload = list(
    command = "action", requestId = id, reason = conditionMessage(failure), code = failure$code, kind = NULL
  )))
}

# An action's outcome as its request is given it: with where its file is
# (`saved`), a picture written there now. Stops when there is no file.
.outcome_with_file <- function(record, outcome) {
  if (is.null(record$file)) return(outcome)
  if (!is.null(outcome$png)) {
    record$saved <- .save_file(record$file, "picture.png", jsonlite::base64_dec(outcome$png))
    outcome$png <- NULL
  }
  if (is.null(record$saved)) {
    .viewer_refused("viewer-no-file", record$caller, " wrote no file as it was asked, so save_to has nothing to place.")
  }
  outcome$saved <- record$saved
  outcome
}
