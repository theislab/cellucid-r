# What a name may be when it becomes an element of the store: an obs or var
# column, an obsm key. Each one is a path component in the Zarr store -- a
# folder on disk, or an entry name in a .zarr.zip that someone may unpack --
# so it obeys the rules a portable path component obeys, on every platform,
# whichever platform writes it: a store has to open where it is copied to.

# Characters Windows refuses in a file name, plus the path separators.
.element_key_forbidden <- "[/\\\\<>:\"|?*\u0001-\u001f]"
.zarr_metadata_names <- c(".zarray", ".zattrs", ".zgroup", ".zmetadata", "zarr.json")
# The longest name, in UTF-8 bytes, every platform takes as a file name: Linux
# file systems count 255 bytes, macOS 255 UTF-8 characters, Windows 255 UTF-16
# units, and a name's UTF-8 bytes are never fewer than either of those.
.max_element_name_bytes <- 255L

.validate_element_key <- function(key, what) {
  if (!is.character(key) || length(key) != 1L || is.na(key) || !nzchar(key)) {
    .argument_refused("argument-key-name", what, " names must be non-empty strings.")
  }
  problem <- NULL
  if (grepl(.element_key_forbidden, key, perl = TRUE)) {
    problem <- paste0(
      "contains a character that cannot appear in a file name on every ",
      "platform (/ \\ < > : \" | ? * or a control character)"
    )
  } else if (key %in% c(".", "..") || key %in% .zarr_metadata_names) {
    problem <- "is reserved by the Zarr store layout"
  } else if (grepl("[ .]$", key)) {
    problem <- "ends with a space or a dot, which Windows removes from file names"
  } else {
    base <- toupper(strsplit(key, ".", fixed = TRUE)[[1L]][[1L]])
    if (base %in% c("CON", "PRN", "AUX", "NUL") || grepl("^(COM|LPT)[1-9]$", base)) {
      problem <- "is a reserved device name on Windows"
    } else if (nchar(enc2utf8(key), type = "bytes") > .max_element_name_bytes) {
      bytes <- nchar(enc2utf8(key), type = "bytes")
      problem <- paste0(
        "is ", .format_count(bytes), " ", .plural(bytes, "byte", "bytes"),
        " long in UTF-8, longer than the ", .max_element_name_bytes, " a file name may be"
      )
    }
  }
  if (!is.null(problem)) {
    .argument_refused(
      "argument-key-path",
      what, " '", key, "' ", problem, ". It becomes a path in the Zarr ",
      "store, so rename it, for example with names(x)[names(x) == '", key,
      "'] <- 'new_name'."
    )
  }
  invisible(key)
}

# Names the data gave, side by side in one group, each a name a store holds
# once (the web app's portableNames, cellucid-python's portable_names): a name
# that is one, and is no other's, stays as it is wherever it stands; in the
# others each forbidden character and each space or dot at the end is "_", "_"
# begins a reserved one or none at all, the end is cut to
# .max_element_name_bytes, and one that is taken ends "_2", "_3", ... (NK/T
# beside NK_T is NK_T_2).
.portable_names <- function(names) {
  names <- enc2utf8(names)
  taken <- character()
  take <- function(name) {
    free <- !tolower(name) %in% taken
    taken <<- c(taken, tolower(name))
    free
  }
  is_key <- function(name) {
    tryCatch({
      .validate_element_key(name, "A name")
      TRUE
    }, error = function(error) FALSE)
  }
  ends <- function(text) {
    kept <- sub("[ .]+$", "", text, perl = TRUE)
    paste0(kept, strrep("_", nchar(text) - nchar(kept)))
  }
  made <- function(name) {
    base <- ends(gsub(.element_key_forbidden, "_", name, perl = TRUE))
    device <- toupper(sub("[.].*$", "", base))
    if (base %in% c("", .zarr_metadata_names) || device %in% c("CON", "PRN", "AUX", "NUL") || grepl("^(COM|LPT)[1-9]$", device)) {
      base <- paste0("_", base)
    }
    number <- 1L
    repeat {
      tail <- if (number == 1L) "" else paste0("_", number)
      stem <- base
      while (nzchar(stem) && nchar(paste0(stem, tail), type = "bytes") > .max_element_name_bytes) stem <- substr(stem, 1L, nchar(stem) - 1L)
      candidate <- paste0(ends(stem), tail)
      if (take(candidate)) return(candidate)
      number <- number + 1L
    }
  }
  kept <- vapply(names, function(name) is_key(name) && take(name), TRUE, USE.NAMES = FALSE)
  for (at in which(!kept)) names[[at]] <- made(names[[at]])
  names
}

# Names that live side by side in one group must differ by more than letter
# case: on macOS and Windows "Sex" and "sex" are the same folder, and one
# would overwrite the other. (The web app and cellucid-python also fold the
# Unicode form, NFC; base R has no Unicode normalization, and a name written
# in two forms is left to the file system here.)
.require_distinct_element_keys <- function(keys, what) {
  folded <- tolower(keys)
  repeated <- which(duplicated(folded))
  if (length(repeated) > 0L) {
    later <- repeated[[1L]]
    first <- match(folded[[later]], folded)
    if (identical(keys[[first]], keys[[later]])) {
      .argument_refused("argument-key-twice", what, " name '", keys[[later]], "' is used twice.")
    }
    .argument_refused(
      "argument-key-case",
      what, " names '", keys[[first]], "' and '", keys[[later]], "' differ ",
      "only in letter case. They become folders of one Zarr group, and on ",
      "macOS and Windows those are the same folder, so rename one of them."
    )
  }
  invisible(keys)
}

# The name of a column, which the viewer lists as a field: a name a store
# holds (above), every character of it seen where it is read, so that the name
# read there is the one that finds the column.
.validate_column_name <- function(name, what) {
  .validate_element_key(name, what)
  defect <- .display_text_defect(enc2utf8(name))
  if (!is.null(defect)) {
    .argument_refused(
      "argument-text-character",
      what, " ", .escape_display_text(enc2utf8(name)), " ", defect, ", which is not seen where the name is shown. Rename it."
    )
  }
  invisible(name)
}

# Every column of a frame of a name the store and the viewer take (above); a
# refusal of one gives the line that renames all of them: what is not seen
# taken out, then what a store cannot hold (.portable_names). `called`: the
# frame as the person's R names it (data@meta.data of a Seurat object), and
# `ending` what each name ends in there (`x_ADT` is the ADT assay's column x).
.validate_frame_columns <- function(frame, what, called, ending = "") {
  columns <- names(frame)
  named <- function(check) {
    withCallingHandlers(check, cellucid_argument_error = function(error) {
      if (!error$code %in% c("argument-key-path", "argument-key-case", "argument-text-character")) return()
      to <- .portable_names(.seen_text(columns))
      changed <- to != enc2utf8(columns)
      text <- function(names) paste0("c(", paste(vapply(names, .r_string, ""), collapse = ", "), ")")
      .argument_refused(
        error$code, conditionMessage(error), " Every such column at once: names(", called, ")[match(",
        text(paste0(columns[changed], ending)), ", names(", called, "))] <- ", text(paste0(to[changed], ending)), "."
      )
    })
  }
  named(for (column in columns) .validate_column_name(column, what))
  if ("_index" %in% columns) {
    .argument_refused(
      "argument-frame-index-column",
      what, " '_index' is reserved: AnnData stores the row names under ",
      "that name. Rename the column."
    )
  }
  named(.require_distinct_element_keys(columns, what))
  invisible(columns)
}

# No column of obs or var holds an infinity, its rows named as they were given
# (the store holds the cells in priority order).
.require_finite_columns <- function(frame, what) {
  for (column in names(frame)) {
    values <- frame[[column]]
    infinite <- if (is.double(values)) which(is.infinite(values))
    if (length(infinite) > 0L) {
      .argument_refused(
        "argument-column-infinite",
        what, " '", column, "' holds ", .format_count(length(infinite)), " infinite ",
        .plural(length(infinite), "value", "values"), " (first at row ",
        infinite[[1L]], "). A color scale has no position for an infinity; ",
        "replace it with NA, which is written as a missing value."
      )
    }
  }
  invisible(NULL)
}

# --- The vector-field key rule ---------------------------------------------

# The namespace of one obsm key: a MuData modality's arrays are named
# '<modality>:<key>' (the web app's MuData view, cellucid-python's prepare()
# and cellucid_prepare() alike), each modality's names its own; a key without
# ':' is the dataset's own (prefix ""). The key rules (.parse_vector_field_key,
# the default and best-guess embeddings) apply within one namespace: the web
# app's obsmNamespace and cellucid-python's obsm_namespace. Returns
# list(prefix, local).
.obsm_namespace <- function(key) {
  colon <- regexpr(":", key, fixed = TRUE)[[1L]]
  if (colon > 1L && colon < nchar(key)) {
    return(list(prefix = substr(key, 1L, colon), local = substr(key, colon + 1L, nchar(key))))
  }
  list(prefix = "", local = key)
}

# scVelo's naming convention, the rule the web app applies when a store opens
# (parseVectorFieldKey) and cellucid-python's parse_vector_field_key: an obsm
# key '<field>_<basis>' is the vector field '<field>' drawn over the embedding
# 'X_<basis>' ('velocity_umap' over 'X_umap', 'velocity_branches' over
# 'X_branches'), within one namespace (.obsm_namespace): a modality's
# 'rna:velocity_umap' is the field 'rna:velocity' over 'rna:X_umap'. A key
# whose own name starts with 'X_' names an embedding, never a vector field.
# Otherwise every split of the name at one '_' into a non-empty field and a
# non-empty basis is tried from the left, and the first whose 'X_<basis>' (in
# the same namespace) is among `obsm_keys` wins: the longest basis. Matching
# is exact and case-sensitive. Returns list(field, basis, embedding), the
# field keeping its namespace, or NULL for an ordinary array. The shared
# data-mapping conformance fixture pins it (vectorFieldKeys).
.embedding_key_prefix <- "X_"

.parse_vector_field_key <- function(key, obsm_keys) {
  namespace <- .obsm_namespace(key)
  local <- namespace$local
  if (startsWith(local, .embedding_key_prefix)) {
    return(NULL)
  }
  characters <- strsplit(local, "", fixed = TRUE)[[1L]]
  n <- length(characters)
  for (split in which(characters == "_")) {
    if (split == 1L || split == n) {
      next
    }
    basis <- paste(characters[(split + 1L):n], collapse = "")
    embedding <- paste0(namespace$prefix, .embedding_key_prefix, basis)
    if (embedding %in% obsm_keys) {
      return(list(
        field = paste0(namespace$prefix, paste(characters[seq_len(split - 1L)], collapse = "")),
        basis = basis,
        embedding = embedding
      ))
    }
  }
  NULL
}
