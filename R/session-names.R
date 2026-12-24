# What the names a history uses are called in an object that earlier applies
# renamed columns and categories of: the one rule of an apply, the web app's
# (app/history/names-held.js) and cellucid-python's
# (anndata_session/_names.py) too.
#
# A history calls every column and every category what its dataset called it
# when the history began, and says beside it what the person calls it at a
# step. The object an apply meets may hold another name by then. Each apply
# that renamed something recorded it (cellucid$history_applied, its renamed):
# the renames of one apply are made at once, and one that made categories one
# lists every one of them, that whose name they took as renamed to itself.
# Undoing the records one after another gives the names the object had at
# every time (.names_over_time).
#
# - Which time a history speaks of (.read_names). One applied to the object
#   before speaks of a time before its first apply. Of the times left, the
#   ones that held the most of the names the step uses.
# - A name those times read as one column (or category) is that one, whatever
#   it is called now. Read as two, it is not applied, and its row says which
#   two. A name none of them held is the one another rename of the step calls
#   so (a category renamed, and renamed again in a copy that held the first
#   name), else the one any other time called so.
# - What the step leaves (.plan_names). Each column and category it names gets
#   its name at the step. One it does not name keeps the name it has, but for
#   a name an apply on the step's line of the history gave (the step applied
#   then leads to this one, or this one to it): the person took that rename
#   back, and it is called again what it was before it.
# - Two categories become one only where the step makes them one. Those an
#   earlier apply made one stay one: renamed together, or, where the step
#   calls them two names, not at all.
#
# Every name is a text (a category's its label's, .category_label), and a
# column's is the one the viewer shows it by: a modality's own is
# <modality>:<key> (.shown_columns). The names
# of one time are list(names, places): each name, and the place (counted from
# 1) of its column, or category, now. Where a name is in the object is
# list(place, among): its place, or NA; and the places it had where they
# differ (none where no time held the name).

.no_place <- list(place = NA_integer_, among = integer())

# The names an object had at every time, list(times, renamers): times[[n + 1]],
# once its last n applies are undone; and, by place, the applies that renamed
# it (each by its position in `applied`, oldest first), the last first. `now`:
# its obs columns, or the categories of `column` as it calls it.
.names_over_time <- function(now, applied, column = NULL) {
  at <- list(names = now, places = seq_along(now))
  times <- list(at)
  renamers <- lapply(now, function(name) integer())
  kind <- if (is.null(column)) "column" else "category"
  for (index in rev(seq_along(applied))) {
    made <- .renames_of(applied[[index]], kind, column)
    if (length(made$to) > 0L) {
      stays <- !at$names %in% made$to
      before <- list(names = at$names[stays], places = at$places[stays])
      for (entry in seq_along(made$to)) {
        place <- at$places[match(made$to[[entry]], at$names)]
        if (is.na(place)) next
        from <- made$from[[entry]]
        slot <- match(from, before$names, nomatch = length(before$names) + 1L)
        before$names[slot] <- from
        before$places[slot] <- place
        if (!identical(from, made$to[[entry]]) && !index %in% renamers[[place]]) renamers[[place]] <- c(renamers[[place]], index)
      }
      at <- before
    }
    times[[length(times) + 1L]] <- at
    if (!is.null(column)) {
      columns <- .renames_of(applied[[index]], "column")
      if (column %in% columns$to) column <- columns$from[[match(column, columns$to)]]
    }
  }
  list(times = times, renamers = renamers)
}

# Each name a column had at some time and has not now, with the one it has, as
# list(from, to), each text by place: what a record of the object that knows
# the column by an earlier name is found under.
.earlier_names <- function(now, applied) {
  from <- character()
  to <- character()
  for (at in .names_over_time(now, applied)$times) {
    called <- now[at$places]
    other <- called != at$names
    from <- c(from, at$names[other])
    to <- c(to, called[other])
  }
  twice <- duplicated(paste(from, to, sep = "\r"))
  list(from = from[!twice], to = to[!twice])
}

# How a history (by its id) reads in an object: `names`, those of the
# object's columns (or of the categories of `column`) the step uses;
# `brought`, the names the apply itself brings (a computed column it writes):
# each is that column's. list(now, times, likely, renamers, brought), `likely`
# the times the history may speak of. `shown`: whether the object is the one
# the history's viewer shows, which calls it what it is called now where that
# is one of them.
.read_names <- function(now, applied, history, names, column = NULL, brought = character(), shown = FALSE) {
  over <- .names_over_time(now, applied, column)
  first <- match(TRUE, vapply(applied, function(record) identical(record$history, history), TRUE))
  may <- if (is.na(first)) over$times else over$times[seq.int(length(applied) - first + 2L, length(over$times))]
  holding <- vapply(may, function(at) sum(names %in% at$names), 1L)
  likely <- may[holding == max(holding)]
  if (shown && identical(likely[[1L]], over$times[[1L]])) likely <- likely[1L]
  list(now = now, times = over$times, likely = likely, renamers = over$renamers, brought = brought)
}

.name_among <- function(read, name, times) {
  if (name %in% read$brought) return(list(place = match(name, read$now), among = integer()))
  places <- vapply(times, function(at) at$places[match(name, at$names)], 1L)
  places <- sort(unique(places[!is.na(places)]))
  if (length(places) == 1L) list(place = places, among = integer()) else list(place = NA_integer_, among = places)
}

# Where a name is at the times the history may speak of; at any time.
.name_at <- function(read, name) .name_among(read, name, read$likely)
.name_ever <- function(read, name) .name_among(read, name, read$times)

.name_unread <- function(at) is.na(at$place) && length(at$among) == 0L

# The names of a place at each of the times the history may speak of.
.names_called <- function(read, place) {
  lapply(read$likely, function(at) {
    names <- at$names[at$places == place]
    names[!names %in% read$brought | names == read$now[[place]]]
  })
}

# The names of a place before the last applies that renamed it, as far back as
# `on_line(apply, place)` takes them; NULL when it does not take the last.
.names_before <- function(read, place, on_line) {
  since <- NULL
  for (index in read$renamers[[place]]) {
    if (!on_line(index, place)) break
    since <- index
  }
  if (is.null(since)) return(NULL)
  at <- read$times[[length(read$times) - since + 1L]]
  at$names[at$places == place]
}

# The place each rename (`renames`, list(from, to)) is of: at the history's
# own time, else through another rename (`followed`: the renames another goes
# on from), else at any time (`late`). list(found, followed, late).
.names_found <- function(read, renames) {
  found <- lapply(renames$from, function(name) .name_at(read, name))
  followed <- integer()
  repeat {
    again <- FALSE
    for (index in seq_along(found)) {
      if (!.name_unread(found[[index]])) next
      placed <- !vapply(found, function(at) is.na(at$place), TRUE)
      first <- which(renames$to == renames$from[[index]] & renames$from != renames$to & placed)
      first <- first[first != index]
      if (length(first) == 0L) next
      found[[index]] <- list(place = found[[first[[1L]]]]$place, among = integer())
      followed <- c(followed, first[[1L]])
      again <- TRUE
    }
    if (!again) break
  }
  late <- which(vapply(found, .name_unread, TRUE))
  found[late] <- lapply(renames$from[late], function(name) .name_ever(read, name))
  list(found = found, followed = followed, late = late)
}

# What a step's `renames` (list(from, to), each name to its new one, in its
# order) do to the columns of an object, or to one column's categories:
# list(entries, back, after, joined). `merges`: whether two may become one
# (categories do, columns never); `on_line(apply, place)`: whether the step an
# earlier apply applied and this one are on one line of one history, which
# knows what is at the place.
#
# `entries`, of each rename, and `back`, of each name taken back:
# list(place, among, name, status, held) -- the place in the object (NA:
# `among` says which it can be, none when the object has no such name), what
# that is called once the apply is made (of a rename of a rename, the last),
# and its status: write; unchanged, it is called so already; said, another
# writes the same; absent; several; together, the object holds it as one with
# others the step calls another name (`held`: what they were called); taken,
# another has the name. `after`: the names once the apply is made, by place;
# `joined`: those of them two or more places have.
.plan_names <- function(now, read, renames, merges, on_line) {
  located <- .names_found(read, renames)
  entries <- lapply(seq_along(located$found), function(index) {
    at <- located$found[[index]]
    list(place = at$place, among = at$among, name = renames$to[[index]], held = character(),
         status = if (!is.na(at$place)) "write" else if (length(at$among) > 0L) "several" else "absent")
  })
  place_of <- vapply(entries, function(entry) entry$place, 1L)

  # The name each place gets (NA: none said): the one the last of its renames says, where the step calls it one name.
  # `given`: those places, in the order they got it.
  target <- rep(NA_character_, length(now))
  given <- integer()
  named <- unique(place_of[!is.na(place_of)])
  for (place in named) {
    of <- which(place_of == place)
    of_late <- intersect(of, located$late)
    names <- unique(renames$to[setdiff(if (length(of_late) > 0L) of_late else of, located$followed)])
    said <- c(renames$from[of], names)
    # Ones an earlier apply made one, of which the step names some and leaves the others their own names.
    apart <- if (length(of_late) == 0L) Filter(function(called) !all(called %in% said), .names_called(read, place))
    if (length(names) == 1L && length(apart) == 0L) {
      target[[place]] <- names
      given <- c(given, place)
      for (index in of) entries[[index]]$name <- names
    } else {
      for (index in of) {
        entries[[index]]$status <- "together"
        entries[[index]]$held <- if (length(apart) > 0L) apart[[1L]] else renames$from[of]
      }
    }
  }

  # The names taken back: ones the step's line gave, which the step does not say.
  back <- list()
  for (place in setdiff(which(lengths(read$renamers) > 0L), named)) {
    were <- .names_before(read, place, on_line)
    if (is.null(were) || identical(were, now[[place]])) next
    if (length(were) == 1L) {
      target[[place]] <- were
      given <- c(given, place)
    }
    for (was in were[were != now[[place]]]) {
      back[[length(back) + 1L]] <- list(place = place, among = integer(), name = was, held = were,
                                        status = if (length(were) > 1L) "together" else "write")
    }
  }
  every <- c(entries, back)
  places <- vapply(every, function(entry) entry$place, 1L)

  # Whether the name a place has once the apply is made is the step's own word for it.
  says <- function(place) {
    !is.na(target[[place]]) ||
      !place %in% places && all(vapply(.names_called(read, place), identical, TRUE, now[[place]]))
  }

  # No two of one name, but categories the step makes one.
  repeat {
    again <- FALSE
    after <- ifelse(is.na(target), now, target)
    for (name in unique(after[duplicated(after)])) {
      those <- which(after == name)
      if (merges && all(vapply(those, says, TRUE))) next
      changed <- given[given %in% those & !is.na(target[given]) & after[given] != now[given]]
      # Of columns that all come to the name, the first has it.
      if (!merges && length(changed) == length(those)) changed <- changed[-1L]
      for (place in changed) {
        target[[place]] <- NA_character_
        for (index in which(places == place)) if (identical(every[[index]]$status, "write")) every[[index]]$status <- "taken"
        again <- TRUE
      }
    }
    if (!again) break
  }

  # What each comes to.
  written <- integer()
  for (index in seq_along(every)) {
    entry <- every[[index]]
    if (!identical(entry$status, "write")) next
    if (identical(now[[entry$place]], entry$name)) {
      every[[index]]$status <- "unchanged"
    } else if (entry$place %in% written) {
      every[[index]]$status <- "said"
    }
    written <- c(written, entry$place)
  }
  list(entries = every[seq_along(entries)], back = every[length(entries) + seq_along(back)], after = after, joined = unique(after[duplicated(after)]))
}

# What to do where a name of the session may be two of the object's.
.names_apply_elsewhere <- paste0(
  "Apply the session to the dataset it was made on, or, if that is this object as it is now, delete the object's record ",
  "of the earlier applies first (uns['cellucid']['history_applied'] in Python)."
)

# A column of the session's that may be several of the object's.
.several_columns_note <- function(key, columns) {
  paste0("The session's \"", key, "\" may be ", paste0("obs['", columns, "']", collapse = " or "), " here, which earlier applies renamed. ",
         .names_apply_elsewhere)
}

# A category of the session's that may be several of a column's.
.several_categories_note <- function(column, category, names) {
  paste0("The session's \"", category, "\" may be ", paste0("\"", names, "\"", collapse = " or "), " in the obs column \"", column,
         "\", which earlier applies renamed. ", .names_apply_elsewhere)
}

# Categories an earlier apply made one, which the session calls apart.
.categories_together_note <- function(column, names) {
  paste0("An earlier apply made ", paste0("\"", names, "\"", collapse = " and "), " one category of the obs column \"", column, "\", ",
         "and nothing here says which cell was of which. Apply the session to the dataset as it was before.")
}

# A new name another category of the column has.
# Of a category given a name no file holds as a key, `key` the one it takes
# there: what scanpy's records under the uns keys `uns` call it; NA where none
# names a group by a key.
.unheld_key_note <- function(name, key, uns) {
  called <- c(if ("scrublet" %in% uns) paste0("doublet scores by this column name it \"", key, "\""),
              if (any(startsWith(as.character(uns), "rank_genes_groups"))) "a Marker genes record of its groups with the shares of cells (pts) keeps the names it had")
  if (length(called) == 0L) return(NA_character_)
  paste0("No file holds \"", name, "\" as a key beside this column's other categories: ", paste(called, collapse = ", and "), ".")
}

.taken_category_note <- function(column, category, name) {
  paste0("The obs column \"", column, "\" has another category \"", name, "\", which the session does not make one with \"", category, "\".")
}

# What the session says of a computed column of its own the apply does not write.
.unapplied_column_note <- function(column) paste0("The session's obs['", column, "'] is not applied, so neither is what it calls it.")

# How a step's names read in the object an apply meets.
#
# `overlays`: the step's field-overlays value; `used`: the obs columns its
# state uses, by the history's names; `chosen`: list(history, branch, step),
# the ids of the last two; `decided`: its computed results (.computed_decide;
# none before they are decided: what the step asks of the object itself is
# read then); `columns`: the object's obs columns, the computed ones the apply
# writes among them; `applied`: every earlier apply, oldest first; `held`:
# the object's name of a computed column the session names by a modality
# (R/feature-tables.R .computed_on_tables), any other as it is.
#
# Returns list(present, columns, relabeled, unapplied, held, applied, history, and functions):
# present     the object's obs columns, those the apply writes among them.
# columns     how the names of those read (.read_names).
# relabeled   the columns an apply on the step's line renamed categories of.
# unapplied   the session's computed columns the apply does not write and the
#             object does not hold: a name of one is of no column of the object.
# applied     every earlier apply, and `history`, the id of the step's history.
# line        (apply): whether an earlier apply's step (its position) and this
#             one are on one line of the history.
# on_line     (apply, column): that, of a history which knows the column (a
#             computed column the step does not mount is none it says anything
#             of).
# categories  (column, now, names): how the names of a column's categories read.
# place_of    (key): where the column the session calls `key` is.
# column_of   (key): that column's name before the apply; NULL when none is, or two may be.
# unread_note (key): why `key` reads as no column of the object, where its earlier names say it; else NULL.
.session_names <- function(overlays, used, chosen, decided, columns, data, applied, held = identity) {
  entries <- .session_label_entries(overlays)
  own <- list()
  for (each in decided) if (!is.null(each$result)) {
    own <- c(own, Filter(function(entry) identical(entry$element$slot, "obs"), each$entries))
  }
  own_status <- vapply(own, function(entry) entry$status, "")
  own_names <- vapply(own, function(entry) .shown_name(entry$held_key %||% entry$element$key, entry$element$modality), "")
  brought <- own_names[own_status %in% c("write", "replace")]
  unapplied <- own_names[own_status == "not-applied"]
  mounted <- own_names[own_status == "unchanged"]
  named <- function(entries, member) vapply(Filter(function(entry) identical(entry$source, "obs"), entries), function(entry) entry[[member]], "")
  names <- unique(vapply(c(used, named(entries$renamed_fields, "key"), named(entries$renamed_categories, "field")), held, "", USE.NAMES = FALSE))
  history <- chosen$history
  read <- .read_names(columns, applied, history$id, names, brought = brought)

  computed <- .computed_columns_of(data)
  steps <- names(.history_steps_by_id(history))
  path_to <- function(step) vapply(.history_path(history, step), function(item) item$id, "")
  to_step <- path_to(chosen$step)
  lines <- vapply(applied, function(record) {
    if (!identical(record$history, history$id)) return(FALSE)
    # A step the history no longer has: by its branch.
    if (!record$step %in% steps) return(identical(record$branch, chosen$branch))
    record$step %in% to_step || chosen$step %in% path_to(record$step)
  }, TRUE)

  place_of <- function(key) {
    key <- held(key)
    if (key %in% unapplied) return(.no_place)
    at <- .name_at(read, key)
    if (.name_unread(at)) .name_ever(read, key) else at
  }
  list(
    present = columns,
    columns = read,
    relabeled = setdiff(.relabeled_columns(columns, read, applied, lines), brought),
    unapplied = unapplied,
    held = held,
    applied = applied,
    history = history$id,
    line = function(apply) lines[[apply]],
    on_line = function(apply, column) lines[[apply]] && (column %in% mounted || !column %in% computed),
    categories = function(column, now, names) {
      .read_names(now, if (column %in% brought) list() else applied, history$id, names, column = column)
    },
    place_of = place_of,
    column_of = function(key) {
      place <- place_of(key)$place
      if (is.na(place)) NULL else columns[[place]]
    },
    unread_note = function(key) {
      if (held(key) %in% unapplied) return(.unapplied_column_note(key))
      among <- place_of(key)$among
      if (length(among) > 0L) .several_columns_note(key, columns[among])
    }
  )
}

# The obs columns the object's record of computed results lists, by the names
# the viewer shows them.
.computed_columns_of <- function(data) {
  unlist(lapply(unlist(lapply(cellucid_computed_applied(data), function(entry) entry$keys)), function(name) {
    ref <- .computed_element_of_name(name)
    if (identical(ref$slot, "obs")) .shown_name(ref$key, ref$modality)
  }))
}

# The columns, as the object calls them, an apply of `lines` (TRUE by apply)
# renamed categories of.
.relabeled_columns <- function(columns, read, applied, lines) {
  relabeled <- character()
  for (apply in which(lines)) {
    at <- read$times[[length(applied) - apply + 1L]]
    of <- vapply(Filter(function(entry) identical(entry$kind, "category"), applied[[apply]]$renamed), function(entry) entry$column, "")
    places <- at$places[match(of, at$names)]
    relabeled <- c(relabeled, columns[places[!is.na(places)]])
  }
  relabeled
}

# How the names a viewer gives read in the object it shows, for a pull: what
# .session_names() returns. `used`: the obs columns it names, by its
# dataset's names; `columns`: the object's; `history`: the id of the one the
# viewer shows. A pull leaves the object called what the viewer calls it: a
# name any record of that history gave, and the viewer no longer says, is
# taken back (`take_back`), whatever branch gave it; a computed column of the
# object's is none a pull says anything of.
.viewer_names <- function(used, history, columns, data, applied, take_back) {
  read <- .read_names(columns, applied, history, used, shown = TRUE)
  lines <- vapply(applied, function(record) take_back && identical(record$history, history), TRUE)
  computed <- .computed_columns_of(data)
  place_of <- function(key) {
    at <- .name_at(read, key)
    if (.name_unread(at)) .name_ever(read, key) else at
  }
  list(
    present = columns,
    columns = read,
    relabeled = .relabeled_columns(columns, read, applied, lines),
    unapplied = character(),
    # A viewer names the dataset's own columns, each as the object does.
    held = identity,
    line = function(apply) lines[[apply]],
    on_line = function(apply, column) lines[[apply]] && !column %in% computed,
    categories = function(column, now, names) .read_names(now, applied, history, names, column = column, shown = TRUE),
    place_of = place_of,
    column_of = function(key) {
      place <- place_of(key)$place
      if (is.na(place)) NULL else columns[[place]]
    },
    unread_note = function(key) {
      among <- place_of(key)$among
      if (length(among) > 0L) .several_columns_note(key, columns[among])
    }
  )
}

# The column the object holds before the apply that the session calls by a
# key, as a function of the key, read as its renames are, else the one this
# apply renames to it (`rename`, old name naming the new one); NULL when none
# is, or two may be. A rename takes what was computed by the column along with
# it.
.session_column_of <- function(names, rename) {
  force(names)
  function(key) {
    key <- names$held(key)
    at <- .name_at(names$columns, key)
    if (!is.na(at$place)) return(names$present[[at$place]])
    if (length(at$among) > 0L) return(NULL)
    if (key %in% rename) return(names(rename)[[match(key, rename)]])
    ever <- .name_ever(names$columns, key)$place
    if (is.na(ever)) NULL else names$present[[ever]]
  }
}

# The column the object holds before the apply (`columns`) that a record of it
# calls by a key, as a function of the key: the one it holds under it, else
# the one an earlier apply renamed from it; NULL when it holds none.
.record_column_of <- function(columns, applied) {
  held_as <- .column_names_after(columns, character(), applied)
  function(key) {
    if (key %in% columns) return(key)
    if (key %in% names(held_as)) held_as[[key]]
  }
}
