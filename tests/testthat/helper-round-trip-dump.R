# The canonical dump of an AnnData file as R reads it: the file read by
# anndataR (read_h5ad, read_zarr) and each element of what it gives as
# list(path, encoding, dtype, shape, digest), sorted by path: the rows the
# web repository's tests/helpers/anndata-dump.mjs and cellucid-python's
# tests/round_trip_dump.py make of the same file. The rules are that file's
# header; two dumps agree only where both readers read the same values in
# the same structure. The web repository's round-trip driver sources this
# file alone and calls round_trip_dump_path(), so it needs no other helper
# (R 4.4's `%||%`, cellucid's SHA-256, anndataR, and rhdf5 for an .h5ad).
#
# What R cannot hold comes from the file: R has no float32, no unsigned or
# 64-bit integer and no nullable flag beside NA, so an element's encoding and
# its values' type are the ones the file declares (`encoding-type`, the
# array's dtype). The values, the elements and their structure (a factor's
# levels and codes, a frame's columns, a mapping's keys, a sparse matrix's
# entries) are anndataR's reading, and a value the declared type cannot hold
# exactly is a failure, never rounded into agreement.

round_trip_dump_path <- function(path) {
  store <- round_trip_dump_store(path)
  on.exit(if (!is.null(store$scratch)) unlink(store$scratch, recursive = TRUE), add = TRUE)
  adata <- suppressWarnings(suppressMessages(if (identical(store$kind, "h5")) {
    anndataR::read_h5ad(store$root, as = "InMemoryAnnData")
  } else {
    anndataR::read_zarr(store$root, as = "InMemoryAnnData")
  }))
  round_trip_dump_anndata(adata, function(element) round_trip_dump_declared(store, element))
}

# Where a file's elements are: an .h5ad, or a Zarr folder (a .zarr.zip
# unpacked into a scratch folder, which anndataR reads as the folder it holds).
round_trip_dump_store <- function(path) {
  if (dir.exists(path)) return(list(kind = "zarr", root = normalizePath(path), scratch = NULL))
  if (grepl("\\.zip$", path)) {
    scratch <- tempfile("cellucid_dump_")
    utils::unzip(path, exdir = scratch)
    return(list(kind = "zarr", root = scratch, scratch = scratch))
  }
  list(kind = "h5", root = normalizePath(path), scratch = NULL)
}

# What the file declares of the element at `element` (`obs/cell_type`,
# `uns/cellucid/id`): list(group, encoding, dtype, attributes, fields), or
# NULL when the file holds none there. `fields`: a record array's fields,
# each list(name, dtype).
round_trip_dump_declared <- function(store, element) {
  if (identical(store$kind, "h5")) return(round_trip_dump_declared_h5(store$root, element))
  folder <- file.path(store$root, element)
  read <- function(name) if (file.exists(file.path(folder, name))) jsonlite::read_json(file.path(folder, name), simplifyVector = FALSE)
  if (file.exists(file.path(folder, "zarr.json"))) {
    meta <- read("zarr.json")
    group <- identical(meta$node_type, "group")
    attributes <- meta$attributes %||% list()
    dtype <- if (!group) round_trip_dump_zarr3_dtype(meta$data_type)
    return(round_trip_dump_node(group, attributes, dtype$dtype, dtype$fields, if (!group) length(meta$shape)))
  }
  if (file.exists(file.path(folder, ".zarray"))) {
    array <- read(".zarray")
    dtype <- round_trip_dump_zarr2_dtype(array$dtype)
    return(round_trip_dump_node(FALSE, read(".zattrs") %||% list(), dtype$dtype, dtype$fields, length(array$shape)))
  }
  if (file.exists(file.path(folder, ".zgroup"))) return(round_trip_dump_node(TRUE, read(".zattrs") %||% list(), NULL, NULL))
  NULL
}

# `rank`: an array's number of dimensions (0 for a scalar array, which R reads as a vector of one).
round_trip_dump_node <- function(group, attributes, dtype, fields, rank = NULL) {
  encoding <- attributes[["encoding-type"]] %||% if (group) "dict" else if (identical(dtype, "str")) "string-array" else "array"
  list(group = group, encoding = encoding, dtype = dtype, attributes = attributes, fields = fields, rank = rank)
}

# numpy's name of a Zarr format 2 dtype ("<f4", "|b1", "|O", a structured dtype's fields).
round_trip_dump_zarr2_dtype <- function(dtype) {
  if (is.list(dtype)) {
    fields <- lapply(dtype, function(field) list(name = field[[1L]], dtype = round_trip_dump_zarr2_dtype(field[[2L]])$dtype))
    return(list(dtype = "record", fields = fields))
  }
  kind <- substr(dtype, 2L, 2L)
  size <- suppressWarnings(as.integer(substring(dtype, 3L)))
  name <- switch(kind,
    b = "bool",
    f = paste0("float", 8L * size),
    i = paste0("int", 8L * size),
    u = paste0("uint", 8L * size),
    O = , U = , S = "str",
    stop("A dump reads no Zarr dtype ", dtype, ".", call. = FALSE)
  )
  list(dtype = name, fields = NULL)
}

round_trip_dump_zarr3_dtype <- function(dtype) {
  if (is.character(dtype) && dtype %in% c("string", "variable_length_utf8")) return(list(dtype = "str", fields = NULL))
  if (is.list(dtype) && identical(dtype$name, "fixed_length_utf32")) return(list(dtype = "str", fields = NULL))
  # A record array: `struct` (zarr-python) or `structured`, each field {name, data_type} or [name, data_type].
  if (is.list(dtype) && isTRUE(dtype$name %in% c("struct", "structured"))) {
    fields <- lapply(dtype$configuration$fields, function(field) {
      named <- if (is.null(names(field))) list(name = field[[1L]], data_type = field[[2L]]) else field
      list(name = named$name, dtype = round_trip_dump_zarr3_dtype(named$data_type)$dtype)
    })
    return(list(dtype = "record", fields = fields))
  }
  if (is.list(dtype)) stop("A dump reads no Zarr format 3 dtype ", jsonlite::toJSON(dtype, auto_unbox = TRUE), ".", call. = FALSE)
  list(dtype = dtype, fields = NULL)
}

# What an .h5ad declares at `element`, read with rhdf5 (anndataR's own HDF5 library).
round_trip_dump_declared_h5 <- function(file, element) {
  name <- paste0("/", element)
  listing <- round_trip_dump_h5_listing(file)
  at <- listing[listing$path == name, , drop = FALSE]
  if (nrow(at) == 0L) return(NULL)
  attributes <- rhdf5::h5readAttributes(file, name)
  attributes <- lapply(attributes, function(value) if (is.array(value) && length(dim(value)) == 1L) as.vector(value) else value)
  if (identical(at$otype[[1L]], "H5I_GROUP")) return(round_trip_dump_node(TRUE, attributes, NULL, NULL))
  type <- round_trip_dump_h5_dtype(file, name, at$dclass[[1L]], at$dtype[[1L]])
  rank <- if (identical(at$stype[[1L]], "SCALAR")) 0L else as.integer(at$rank[[1L]])
  round_trip_dump_node(FALSE, attributes, type$dtype, type$fields, rank)
}

round_trip_dump_h5_cache <- new.env()
round_trip_dump_h5_listing <- function(file) {
  key <- paste(file, file.mtime(file))
  if (is.null(round_trip_dump_h5_cache[[key]])) {
    listing <- rhdf5::h5ls(file, recursive = TRUE, all = TRUE, datasetinfo = TRUE)
    listing$path <- ifelse(listing$group == "/", paste0("/", listing$name), paste0(listing$group, "/", listing$name))
    round_trip_dump_h5_cache[[key]] <- listing
  }
  round_trip_dump_h5_cache[[key]]
}

# numpy's name of an HDF5 type: h5py writes a bool as an enum of int8, text as a string type.
round_trip_dump_h5_dtype <- function(file, name, class, type) {
  if (identical(class, "STRING")) return(list(dtype = "str", fields = NULL))
  if (identical(class, "ENUM")) return(list(dtype = "bool", fields = NULL))
  if (identical(class, "COMPOUND")) return(list(dtype = "record", fields = round_trip_dump_h5_fields(file, name)))
  match <- regmatches(type, regexec("^H5T_(STD|IEEE)_([IUF])([0-9]+)(LE|BE)$", type))[[1L]]
  if (length(match) == 0L) stop("A dump reads no HDF5 type ", type, " (", name, ").", call. = FALSE)
  list(dtype = paste0(c(I = "int", U = "uint", F = "float")[[match[[3L]]]], match[[4L]]), fields = NULL)
}

# A compound type's fields. rhdf5 gives a compound's size and its fields'
# values but not each field's type, so a field's width is the compound's size
# shared out: text is a variable-length string (8 bytes, as h5py writes it),
# and the numeric fields, which must all read as one R type, share the rest
# evenly. A compound that does not share out so (fixed-length text, numeric
# fields of two types) is refused rather than guessed.
round_trip_dump_h5_fields <- function(file, name) {
  handle <- rhdf5::H5Fopen(file, flags = "H5F_ACC_RDONLY")
  on.exit(rhdf5::H5Fclose(handle), add = TRUE)
  dataset <- rhdf5::H5Dopen(handle, name)
  on.exit(rhdf5::H5Dclose(dataset), add = TRUE, after = FALSE)
  size <- rhdf5::H5Tget_size(rhdf5::H5Dget_type(dataset))
  values <- rhdf5::H5Dread(dataset, compoundAsDataFrame = FALSE)
  kinds <- vapply(values, typeof, "")
  text <- kinds == "character"
  numeric <- unique(kinds[!text])
  rest <- size - 8L * sum(text)
  refuse <- function() stop("rhdf5 gives no field types of the record array ", name, ".", call. = FALSE)
  if (length(numeric) > 1L || !all(numeric %in% c("double", "integer"))) refuse()
  width <- if (any(!text)) rest / sum(!text) else 0
  if (rest < 0 || width != floor(width)) refuse()
  number <- if (length(numeric) == 0L) NA_character_ else switch(paste(numeric, width),
    `double 4` = "float32", `double 8` = "float64", `integer 4` = "int32", `integer 8` = "int64", refuse())
  lapply(seq_along(values), function(at) list(name = names(values)[[at]], dtype = if (text[[at]]) "str" else number))
}

# --- The digests -----------------------------------------------------------------------

round_trip_dump_sha256 <- function(bytes) cellucid:::.native_sha256(bytes)
round_trip_dump_raw <- function(hex) as.raw(strtoi(substring(hex, seq(1L, 63L, 2L), seq(2L, 64L, 2L)), 16L))
# The digest of parts' digests in order (32 raw bytes each).
round_trip_dump_parts <- function(digests) round_trip_dump_sha256(unlist(lapply(digests, round_trip_dump_raw)))

# Numbers as the canonical bytes of `dtype`, little-endian, every NaN the one
# quiet NaN; an R number the dtype does not hold exactly is refused, and so is
# a missing value where the dtype has none (as.raw() would make it a zero).
round_trip_dump_number_bytes <- function(values, dtype) {
  if (!startsWith(dtype, "float") && anyNA(values)) stop("anndataR reads a missing value (NA) as a value of type ", dtype, ".", call. = FALSE)
  if (identical(dtype, "bool")) return(as.raw(as.integer(as.logical(values))))
  values <- as.double(values)
  size <- as.integer(sub("^[a-z]+", "", dtype)) %/% 8L
  if (startsWith(dtype, "float")) {
    bytes <- writeBin(values, raw(), size = size, endian = "little")
    nan <- which(is.nan(values) | is.na(values))
    if (size == 4L) {
      back <- readBin(bytes, "double", n = length(values), size = 4L, endian = "little")
      if (any(back != values, na.rm = TRUE)) stop("A value is not a float32.", call. = FALSE)
    }
    quiet <- if (size == 4L) as.raw(c(0, 0, 0xc0, 0x7f)) else as.raw(c(0, 0, 0, 0, 0, 0, 0xf8, 0x7f))
    for (at in nan) bytes[(at - 1L) * size + seq_len(size)] <- quiet
    return(bytes)
  }
  if (any(values != floor(values))) stop("A ", dtype, " value is not a whole number.", call. = FALSE)
  unsigned <- startsWith(dtype, "uint")
  low <- if (unsigned) 0 else -(2^(8 * size - 1))
  if (any(values < low | values >= low + 2^(8 * size))) stop("A value is outside ", dtype, ".", call. = FALSE)
  # Two's complement, byte by byte from the lowest (exact for every whole number under 2^53).
  wrapped <- values %% 2^(8 * size)
  bytes <- vapply(seq_len(size) - 1L, function(at) as.integer((wrapped %/% 2^(8 * at)) %% 256), integer(length(values)))
  as.raw(as.vector(t(matrix(bytes, ncol = size))))
}

round_trip_dump_text_bytes <- function(items) {
  items <- as.character(items)
  items[is.na(items)] <- ""
  items <- enc2utf8(items)
  if (length(items) == 0L) return(raw())
  unlist(lapply(seq_along(items), function(at) c(if (at > 1L) as.raw(0L), charToRaw(items[[at]]))))
}

round_trip_dump_array_digest <- function(values, dtype) {
  round_trip_dump_sha256(if (identical(dtype, "str")) round_trip_dump_text_bytes(values) else round_trip_dump_number_bytes(values, dtype))
}

round_trip_dump_row <- function(encoding, dtype, shape, digest) {
  list(encoding = encoding, dtype = dtype, shape = if (is.null(shape)) NULL else I(as.integer(shape)), digest = digest)
}

# An array's values row-major, of two dimensions or more (R holds the first one fastest).
round_trip_dump_row_major <- function(value) if (length(dim(value)) > 1L) as.vector(aperm(value)) else as.vector(value)

# --- One element ----------------------------------------------------------------------

# The row of one element: `value` as anndataR gives it, `declared` the file's
# declaration of it, `declare(child)` the file's declaration of a child path.
round_trip_dump_element <- function(value, path, declare) {
  declared <- declare(path)
  if (is.null(declared)) stop("The file declares no element ", path, ".", call. = FALSE)
  encoding <- declared$encoding
  if (is.null(value) && !identical(encoding, "null")) stop("anndataR reads nothing of the ", encoding, " here.", call. = FALSE)
  switch(encoding,
    `null` = round_trip_dump_row("null", NULL, integer(), round_trip_dump_sha256(raw())),
    `csr_matrix` = , `csc_matrix` = round_trip_dump_sparse(value, encoding, declare(paste0(path, "/data"))$dtype),
    categorical = {
      categories <- declare(paste0(path, "/categories"))$dtype
      levels <- levels(value)
      codes <- ifelse(is.na(value), -1L, as.integer(value) - 1L)
      digest <- round_trip_dump_parts(c(
        round_trip_dump_array_digest(if (identical(categories, "str")) levels else as.numeric(levels), categories),
        round_trip_dump_sha256(round_trip_dump_number_bytes(codes, "int32")),
        round_trip_dump_sha256(as.raw(as.integer(is.ordered(value))))
      ))
      round_trip_dump_row("categorical", categories, length(codes), digest)
    },
    `nullable-integer` = , `nullable-boolean` = , `nullable-string-array` = {
      dtype <- if (identical(encoding, "nullable-string-array")) "str" else if (identical(encoding, "nullable-boolean")) "bool" else
        declare(paste0(path, "/values"))$dtype
      masked <- if (identical(dtype, "str")) as.character(value) else as.double(value)
      masked[is.na(value)] <- if (identical(dtype, "str")) "" else 0
      digest <- round_trip_dump_parts(c(round_trip_dump_array_digest(masked, dtype), round_trip_dump_sha256(as.raw(as.integer(is.na(value))))))
      round_trip_dump_row(encoding, dtype, length(value), digest)
    },
    dataframe = {
      index <- declared$attributes[["_index"]] %||% "_index"
      order <- as.character(unlist(declared$attributes[["column-order"]]))
      parts <- round_trip_dump_array_digest(rownames(value), "str")
      for (column in order) {
        parts <- c(parts, round_trip_dump_sha256(charToRaw(enc2utf8(column))),
                   round_trip_dump_element(value[[column]], paste0(path, "/", column), declare)$digest)
      }
      round_trip_dump_row("dataframe", NULL, c(nrow(value), length(order)), round_trip_dump_parts(parts))
    },
    dict = {
      keys <- sort(names(value) %||% character(), method = "radix")
      lines <- vapply(keys, function(key) {
        child <- round_trip_dump_element(value[[key]], paste0(path, "/", key), declare)
        paste(key, child$encoding, child$dtype %||% "", if (is.null(child$shape)) "" else paste(child$shape, collapse = ","), child$digest, sep = "\u0001")
      }, "")
      round_trip_dump_row("dict", NULL, NULL, round_trip_dump_sha256(round_trip_dump_dict_bytes(lines)))
    },
    string = round_trip_dump_row("string", "str", integer(), round_trip_dump_array_digest(as.character(value), "str")),
    `numeric-scalar` = round_trip_dump_row("numeric-scalar", declared$dtype, integer(), round_trip_dump_array_digest(value, declared$dtype)),
    {
      if (identical(declared$dtype, "record")) return(round_trip_dump_record(value, encoding, declared$fields))
      shape <- if (identical(declared$rank, 0L) && length(value) == 1L) integer() else if (is.null(dim(value))) length(value) else dim(value)
      round_trip_dump_row(encoding, declared$dtype, shape, round_trip_dump_array_digest(round_trip_dump_row_major(value), declared$dtype))
    }
  )
}

# A dict's lines (`key \0 encoding \0 dtype \0 shape \0 digest`), joined by a newline, as UTF-8 bytes.
round_trip_dump_dict_bytes <- function(lines) {
  if (length(lines) == 0L) return(raw())
  bytes <- charToRaw(enc2utf8(paste(lines, collapse = "\n")))
  bytes[bytes == as.raw(1L)] <- as.raw(0L)
  bytes
}

# A sparse matrix as CSR with each row's columns ascending: indptr and indices as int64, then the data.
round_trip_dump_sparse <- function(value, encoding, dtype) {
  rows <- methods::as(methods::as(value, "RsparseMatrix"), "generalMatrix")
  data <- if (methods::is(rows, "nMatrix")) rep(1, length(rows@j)) else rows@x
  digest <- round_trip_dump_parts(c(
    round_trip_dump_sha256(round_trip_dump_number_bytes(rows@p, "int64")),
    round_trip_dump_sha256(round_trip_dump_number_bytes(rows@j, "int64")),
    round_trip_dump_array_digest(data, dtype)
  ))
  round_trip_dump_row(encoding, dtype, dim(value), digest)
}

# A record array (scanpy's Marker genes `names`, `scores`): each field's
# values in field order, from what anndataR gives: a list by field name (an
# .h5ad), or a list of the records, each its fields' values in order (a Zarr store).
round_trip_dump_record <- function(value, encoding, fields) {
  by_name <- all(vapply(fields, function(field) field$name %in% names(value), TRUE))
  field_values <- function(at) {
    if (by_name) return(value[[fields[[at]]$name]])
    if (!is.list(value) || !all(lengths(value) == length(fields))) stop("anndataR reads no record array here.", call. = FALSE)
    unlist(lapply(value, function(record) record[[at]]), use.names = FALSE)
  }
  parts <- character()
  named <- character()
  for (at in seq_along(fields)) {
    named <- c(named, paste0(fields[[at]]$name, ":", fields[[at]]$dtype))
    parts <- c(parts, round_trip_dump_array_digest(round_trip_dump_row_major(field_values(at)), fields[[at]]$dtype))
  }
  rows <- if (by_name) length(value[[fields[[1L]]$name]]) else length(value)
  round_trip_dump_row(encoding, paste0("record[", paste(named, collapse = ","), "]"), rows, round_trip_dump_parts(parts))
}

# --- The whole file --------------------------------------------------------------------

# Every element of an AnnData as anndataR holds it, as dump rows sorted by path.
round_trip_dump_anndata <- function(adata, declare) {
  rows <- list()
  # `stored`: where the file keeps it, when that is not its path (the names are the obs and var frames' index).
  # An element anndataR reads into values its declared type cannot hold is a
  # row whose digest names why: it differs from every other dump's row of it.
  add <- function(path, value, stored = path) {
    row <- tryCatch(round_trip_dump_element(value, stored, declare), error = function(failure) {
      round_trip_dump_row(declare(stored)$encoding %||% "", NULL, NULL, paste("unreadable:", conditionMessage(failure)))
    })
    rows[[length(rows) + 1L]] <<- c(list(path = path), row)
  }
  if (!is.null(adata$X)) add("X", adata$X)
  for (slot in c("obs", "var")) {
    add(paste0(slot, "_names"), adata[[paste0(slot, "_names")]], paste0(slot, "/", declare(slot)$attributes[["_index"]] %||% "_index"))
  }
  for (slot in c("obs", "var")) {
    frame <- adata[[slot]]
    for (column in names(frame)) add(paste0(slot, "/", column), frame[[column]])
  }
  for (slot in c("layers", "obsm", "varm", "obsp", "varp", "uns")) {
    held <- adata[[slot]]
    for (key in names(held)) add(paste0(slot, "/", key), held[[key]])
  }
  paths <- vapply(rows, function(row) row$path, "")
  rows[order(paths, method = "radix")]
}
