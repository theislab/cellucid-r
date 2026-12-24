# The input format registry: every format the Cellucid viewer opens, by id.
# inst/input_formats.json is byte for byte the web app's
# tests/fixtures/input-formats.json (its home, written from
# assets/js/data/input-formats.js) and cellucid-python's packaged
# input_formats.json (tests/testthat/test-input-formats.R compares this copy
# with the web repository's file).
#
# cellucid_view(path) and cellucid_serve(path) classify a file or folder with
# it, as the web app and Python's cellucid serve do: a folder by its markers
# (a Zarr store's root metadata; MuData by its root encoding; else the files
# that make it a Cell Ranger outs/, a Xenium or a MatrixMarket folder), a file by the
# signature in its first bytes (HDF5, ZIP), and by its name where the
# signature leaves the format open. The server reports the format id as the
# store's `kind`, and the browser reads the bytes and checks the content.

.input_formats_schema <- 1L

.input_formats <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) {
      path <- system.file("input_formats.json", package = "cellucid", mustWork = TRUE)
      registry <- .read_json_file(path)
      if (!identical(registry$schema, .input_formats_schema)) {
        .abort("input_formats.json has schema ", registry$schema, "; this package reads schema 1.")
      }
      cached <<- registry
    }
    cached
  }
})

.format_entry <- function(id) {
  Filter(function(entry) identical(entry$id, id), .input_formats()$formats)[[1L]]
}

# The format a gzip-compressed copy (`x.h5ad.gz`) is a copy of, or NULL: a
# copy of a file read in parts, as the web app's registry tells it
# (`compressedFormatOfName`); a format read as one stream names its
# compressed endings itself (`.rds.gz`).
.compressed_copy_of <- function(name) {
  if (!endsWith(tolower(name), ".gz")) return(NULL)
  named <- .format_of_name(substr(name, 1L, nchar(name) - 3L), c("file", "zip"))
  if (is.null(named)) return(NULL)
  entry <- .format_entry(named$id)
  if (identical(entry$access, "ranges")) entry else NULL
}

# The format and layout of the longest name ending `name` ends with.
# Which of Cellucid's own files a name is (the registry's cellucidFiles: id,
# label, names, said), or NULL (input-formats.js cellucidFileOfName). They are
# not datasets: a library file goes to the web app's My datasets, a session
# file to its dataset (or cellucid_read_session()), and the viewer functions
# say so in the registry's words, as the web app and cellucid serve do.
.cellucid_file_of_name <- function(name) {
  lower <- tolower(name)
  for (entry in .input_formats()$cellucidFiles) {
    if (any(endsWith(lower, unlist(entry$names)))) return(entry)
  }
  NULL
}

.format_of_name <- function(name, layouts) {
  lower <- tolower(name)
  best <- NULL
  for (entry in .input_formats()$formats) {
    for (layout in layouts) {
      for (ending in unlist(entry$names[[layout]])) {
        if (endsWith(lower, ending) && (is.null(best) || nchar(ending) > nchar(best$ending))) {
          best <- list(id = entry$id, layout = layout, ending = ending)
        }
      }
    }
  }
  best
}

.signature_of_head <- function(head) {
  for (signature in .input_formats()$signatures) {
    magic <- as.raw(strtoi(substring(signature$hex, seq(1, nchar(signature$hex), 2), seq(2, nchar(signature$hex), 2)), 16L))
    for (offset in unlist(signature$offsets)) {
      at <- offset + seq_along(magic)
      if (length(head) >= max(at) && identical(head[at], magic)) {
        return(list(layout = signature$layout, container = signature$container))
      }
    }
  }
  NULL
}

# The single files Cellucid opens, as a message names them: "an .h5ad file, a
# .loom file, ... or a .zarr.zip archive" -- the web app's
# openableNamesText({layouts: ['file', 'zip']}) (data/input-formats.js) and
# cellucid-python's openable_files_text(): one phrase per format and layout by
# its usual name endings (each that stands alone, shortest first, joined by
# "/": .rda/.robj/.rdata; .rds, never the compressed copy's .rds.gz; .zip left out
# beside .zarr.zip, which ends with it), a format recognized only to be
# refused (h5Seurat) left out.
.openable_files_text <- function() {
  formats <- .input_formats()$formats
  single <- unlist(lapply(formats, function(entry) c(unlist(entry$names$file), unlist(entry$names$zip))))
  stands_alone <- function(ending) {
    last <- sub("^.*(\\.[^.]*)$", "\\1", ending)
    identical(last, ending) || last %in% single
  }
  nouns <- c(file = "file", zip = "archive")
  phrases <- character()
  for (layout in names(nouns)) {
    for (entry in formats) {
      names <- unlist(entry$names[[layout]])
      if (!is.null(entry$refusal) || length(names) == 0L) next
      alone <- unlist(Filter(stands_alone, names))
      kept <- alone[!vapply(alone, function(name) any(alone != name & endsWith(alone, name)), logical(1L))]
      kept <- kept[order(nchar(kept), kept, method = "radix")]
      ending <- if (length(kept) > 0L) paste(kept, collapse = "/") else names[[1L]]
      article <- if (grepl("^\\.(h5|r|[aeiou])", ending, ignore.case = TRUE)) "an" else "a"
      phrases <- c(phrases, paste(article, ending, nouns[[layout]]))
    }
  }
  if (length(phrases) == 1L) return(phrases)
  paste0(paste(phrases[-length(phrases)], collapse = ", "), " or ", phrases[[length(phrases)]])
}

# The format of a folder from the paths of its files, or NULL. `paths` start
# with the folder's own name (`outs/analysis/...`). By the web app's rule
# (folderFormatOfPaths in input-formats.js; cellucid-python's
# folder_format_of_paths()): a folder named as a format names one
# (`atlas.zarr`) is that format; else the first format, in registry order,
# with a marker file anywhere in it, or a file whose name matches one of its
# patterns, compared without case.
.folder_format_of_paths <- function(paths) {
  parts <- strsplit(gsub("\\", "/", paths, fixed = TRUE), "/", fixed = TRUE)
  for (folder in unlist(lapply(parts, utils::head, -1L))) {
    named <- .format_of_name(folder, "folder")
    if (!is.null(named)) return(named$id)
  }
  registry <- .input_formats()
  leaves <- unique(vapply(parts, function(path) path[[length(path)]], character(1L)))
  for (entry in registry$formats) {
    if (any(unlist(registry$folderMarkers[[entry$id]]) %in% leaves)) return(entry$id)
    for (pattern in unlist(registry$folderMarkerPatterns[[entry$id]])) {
      if (any(grepl(pattern, leaves, ignore.case = TRUE, perl = TRUE))) return(entry$id)
    }
  }
  NULL
}

# Every file below `root`, relative to it, sorted; hidden entries are left
# out, and a linked folder is not entered (cellucid-python's _folder_files()).
.folder_files <- function(root) {
  below <- function(folder, prefix) {
    names <- enc2utf8(list.files(folder))
    paths <- file.path(folder, names)
    is_folder <- dir.exists(paths)
    entered <- which(is_folder & !nzchar(Sys.readlink(paths)))
    c(
      paste0(prefix, names[!is_folder & file.exists(paths)], recycle0 = TRUE),
      unlist(lapply(entered, function(index) below(paths[[index]], paste0(prefix, names[[index]], "/"))))
    )
  }
  sort(below(root, ""), method = "radix")
}

# Where a file is, its links followed.
.resolved_file <- function(path) normalizePath(path, winslash = "/", mustWork = TRUE)

# The folder formats by their labels: "an AnnData Zarr, ... or a MatrixMarket folder".
.folders_named <- function() {
  labels <- unlist(lapply(.input_formats()$formats, function(entry) if ("folder" %in% names(entry$names)) entry$label))
  labels <- paste(ifelse(substring(labels, 1L, 1L) %in% c("A", "E", "I", "O", "U"), "an", "a"), labels)
  paste0(paste(labels[-length(labels)], collapse = ", "), " or ", labels[[length(labels)]])
}

# One path as the server serves it: list(path, kind, layout, zarr_format,
# ending, files). Files of every registered format are served as bytes, and a
# folder key by key: a Zarr store (AnnData, MuData or SpatialData), or a folder of files,
# whose names are `files` (a browser cannot list a folder).
.classify_path <- function(path) {
  resolved <- normalizePath(path.expand(path), winslash = "/", mustWork = FALSE)
  if (!file.exists(resolved)) {
    if (grepl("^(https?|s3|gs)://", path, ignore.case = TRUE)) {
      .argument_refused(
        "argument-file-missing",
        path, " is an address, and a file or folder of this computer is opened here. Download it first, ",
        "or open it in the web app: ", .cellucid_web_url, "/?data=", utils::URLencode(enc2utf8(path), reserved = TRUE)
      )
    }
    .argument_refused("argument-file-missing", "Nothing exists at ", resolved, ".")
  }
  own <- .cellucid_file_of_name(basename(resolved))
  if (!is.null(own)) .argument_refused("argument-file-own", basename(resolved), ": ", own$said)
  if (dir.exists(resolved)) {
    zarr_format <- if (file.exists(file.path(resolved, "zarr.json"))) {
      3L
    } else if (file.exists(file.path(resolved, ".zgroup"))) {
      2L
    } else {
      NULL
    }
    if (is.null(zarr_format)) {
      files <- .folder_files(resolved)
      kind <- .folder_format_of_paths(paste0(basename(resolved), "/", files, recycle0 = TRUE))
      if (is.null(kind) || identical(.format_entry(kind)$container, "zarr")) {
        .argument_refused(
          "argument-folder-format",
          resolved, " is not a folder Cellucid reads: it is not a Zarr store (no zarr.json or .zgroup ",
          "at its root), and holds no file that makes it ", .folders_named(), " (such as matrix.mtx.gz with ",
          "barcodes.tsv.gz and features.tsv.gz, or filtered_feature_bc_matrix.h5)."
        )
      }
      # Only what the folder holds is served (.store_response()): a file in it
      # that is a link to one elsewhere would be listed and then not found.
      linked <- Filter(function(file) !startsWith(.resolved_file(file.path(resolved, file)), paste0(resolved, "/")), files)
      if (length(linked) > 0L) {
        .argument_refused(
          "argument-folder-link",
          linked[[1L]], if (length(linked) > 1L) paste0(" (and ", length(linked) - 1L, " more)"), " in ", resolved,
          " is a link to ", .resolved_file(file.path(resolved, linked[[1L]])), ", which is outside the folder and is not served. ",
          "Give the folder the files themselves are in, or put a copy of each in this one."
        )
      }
      return(list(path = resolved, kind = kind, layout = "folder", zarr_format = NULL, ending = "", files = files))
    }
    kind <- .zarr_kind(resolved, zarr_format)
    return(list(path = resolved, kind = kind, layout = "folder", zarr_format = zarr_format, ending = ".zarr"))
  }
  # The name decides whether the file is one Cellucid opens, its content
  # which format it is.
  named <- .format_of_name(basename(resolved), c("file", "zip"))
  compressed <- if (is.null(named)) .compressed_copy_of(basename(resolved)) else NULL
  if (!is.null(compressed)) {
    # The browser reads a served file in parts; a gzip stream has none.
    .argument_refused(
      "argument-file-compressed",
      basename(resolved), " is a gzip-compressed copy of ", compressed$label, ": it cannot be ",
      "read in parts. Decompress it (gunzip ", basename(resolved), ") and serve the ",
      "decompressed file. The web app opens the compressed copy itself, from a ",
      "link or from this computer, reading it whole once."
    )
  }
  if (is.null(named)) {
    .argument_refused("argument-file-format", resolved, " is not a file Cellucid opens (", .openable_files_text(), ").")
  }
  head <- local({
    connection <- file(resolved, "rb")
    on.exit(close(connection))
    readBin(connection, "raw", n = 2056L)
  })
  sniffed <- .signature_of_head(head)
  if (!is.null(sniffed) && !identical(.format_entry(named$id)$container, sniffed$container)) {
    candidates <- Filter(function(entry) {
      identical(entry$container, sniffed$container) && sniffed$layout %in% names(entry$names)
    }, .input_formats()$formats)
    named <- list(id = candidates[[1L]]$id, layout = sniffed$layout, ending = NULL)
  }
  # A format the registry recognizes but Cellucid never opens (h5Seurat) is
  # refused here, in the registry's words (the web app and cellucid serve use
  # the same ones), rather than served for the browser to refuse.
  entry <- .format_entry(named$id)
  if (!is.null(entry$refusal)) .argument_refused("argument-file-refused", basename(resolved), ": ", entry$refusal)
  problem <- if (identical(entry$container, "hdf5")) .hdf5_problem(resolved)
  if (!is.null(problem)) {
    .argument_refused(
      "file-hdf5-damaged",
      basename(resolved), " cannot be read as ", entry$label, ": ", problem, ". Copy it again, or write it again."
    )
  }
  ending <- named$ending
  if (is.null(ending)) ending <- if (identical(named$layout, "zip")) ".zip" else paste0(".", tools::file_ext(resolved))
  list(path = resolved, kind = named$id, layout = named$layout, zarr_format = NULL, ending = ending)
}

# Why a file is no whole HDF5 file, as its first bytes and its size say:
# "it is empty", "it is not an HDF5 file", or "it is truncated" with the
# length its superblock states against its size (cellucid-python's
# _hdf5_problem(), the web app's formats/hdf5/superblock.js); NULL when they
# do not.
.hdf5_problem <- function(path) {
  size <- file.size(path)
  if (size == 0) return("it is empty (0 bytes)")
  connection <- file(path, "rb")
  on.exit(close(connection))
  # The signature stands at offset 0 or a power of two from 512 (a user block).
  offset <- 0
  repeat {
    if (offset + 8 > size) return("it is not an HDF5 file (it holds no HDF5 signature)")
    seek(connection, offset)
    if (identical(readBin(connection, "raw", n = 8L), as.raw(c(0x89, 0x48, 0x44, 0x46, 0x0d, 0x0a, 0x1a, 0x0a)))) break
    offset <- if (offset == 0) 512 else offset * 2
  }
  head <- as.integer(readBin(connection, "raw", n = 64L))
  if (length(head) < 6L) return(NULL)
  # The end-of-file address: superblock versions 0 and 1 hold it after the
  # base and free-space addresses, at byte 16 (version 1: 20) of the
  # superblock's fields; versions 2 and 3 after the base and extension
  # addresses, at byte 4. Every address is `width` bytes, little-endian.
  version <- head[[1L]]
  width <- if (version %in% 0:1) head[[6L]] else head[[2L]]
  if (!version %in% 0:3 || !width %in% c(2L, 4L, 8L)) return(NULL)
  start <- (if (version == 0L) 16L else if (version == 1L) 20L else 4L) + 2L * width
  if (length(head) < start + width) return(NULL)
  end <- sum(head[start + seq_len(width)] * 256^(seq_len(width) - 1L))
  if (end <= size) return(NULL)
  bytes <- function(count) paste(.format_count(count), .plural(count, "byte", "bytes"))
  paste0("it is truncated: its superblock says it is ", bytes(end), " long, but it is ", bytes(size))
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# A JSON document's bytes, parsed. JSON is UTF-8, and its strings are read as
# UTF-8 in every session (.utf8_text()).
.parse_json_bytes <- function(bytes, what) {
  text <- .utf8_text(bytes)
  if (is.na(text)) .argument_refused("file-store-damaged", what, " is not UTF-8 text.")
  jsonlite::parse_json(text, simplifyVector = FALSE)
}

.read_json_file <- function(path) {
  .parse_json_bytes(.read_bytes(path), path)
}

# The input format of a Zarr store folder: "mudata-zarr" for a MuData root,
# "spatialdata" for one that says so or that keeps tables and is no AnnData
# (the web app's rule, views/spatialdata.js), else "zarr".
.zarr_kind <- function(folder, zarr_format) {
  attrs <- .zarr_root_attributes(folder, zarr_format)
  if (tolower(as.character(attrs[["encoding-type"]] %||% "")) == "mudata") return("mudata-zarr")
  holds <- function(name) any(file.exists(file.path(folder, name, c("zarr.json", ".zgroup", ".zarray"))))
  tables_alone <- holds("tables") && !any(vapply(c("obs", "var", "X"), holds, logical(1L)))
  if ("spatialdata_attrs" %in% names(attrs) || tables_alone) "spatialdata" else "zarr"
}

.zarr_root_attributes <- function(folder, zarr_format) {
  if (zarr_format == 3L) {
    return(.read_json_file(file.path(folder, "zarr.json"))$attributes %||% list())
  }
  path <- file.path(folder, ".zattrs")
  if (file.exists(path)) .read_json_file(path) else list()
}

# The consolidated metadata a Zarr store folder lacks, built from its
# documents (cellucid-python's consolidated_zarr_metadata): the key to answer
# and its bytes, or NULL when the store has it. A browser cannot list a
# folder, so this one document is how it learns every array and group.
.consolidated_zarr_metadata <- function(folder, zarr_format) {
  documents <- function(names) {
    found <- list()
    walk <- function(relative) {
      directory <- if (nzchar(relative)) file.path(folder, relative) else folder
      files <- list.files(directory, all.files = TRUE, no.. = TRUE)
      is_array <- ".zarray" %in% files || ("zarr.json" %in% files && identical(
        tryCatch(.read_json_file(file.path(directory, "zarr.json"))$node_type, error = function(e) NULL), "array"
      ))
      for (name in sort(files[files %in% names], method = "radix")) {
        key <- if (nzchar(relative)) paste0(relative, "/", name) else name
        found[[key]] <<- .read_json_file(file.path(directory, name))
      }
      if (is_array) return(invisible(NULL))
      for (child in .sort_code_points(files[dir.exists(file.path(directory, files))])) {
        walk(if (nzchar(relative)) paste0(relative, "/", child) else child)
      }
    }
    walk("")
    found
  }
  if (zarr_format == 3L) {
    root <- .read_json_file(file.path(folder, "zarr.json"))
    if (is.list(root$consolidated_metadata)) return(NULL)
    nodes <- documents("zarr.json")
    nodes <- nodes[names(nodes) != "zarr.json"]
    names(nodes) <- sub("/zarr\\.json$", "", names(nodes))
    root$consolidated_metadata <- list(kind = "inline", must_understand = FALSE, metadata = .as_json_object(nodes))
    return(list(key = "zarr.json", bytes = charToRaw(enc2utf8(.json_text(root)))))
  }
  if (file.exists(file.path(folder, ".zmetadata"))) return(NULL)
  metadata <- documents(c(".zgroup", ".zattrs", ".zarray"))
  text <- .json_text(list(zarr_consolidated_format = 1L, metadata = .as_json_object(metadata)))
  list(key = ".zmetadata", bytes = charToRaw(enc2utf8(text)))
}

.as_json_object <- function(value) if (length(value) == 0L) .json_object() else value

# Cells and genes of a Zarr store folder, from its metadata alone: NULL when
# a count is not stated there.
.zarr_store_counts <- function(folder, zarr_format, kind) {
  length_of <- function(key) {
    path <- if (zarr_format == 3L) file.path(folder, key, "zarr.json") else file.path(folder, key, ".zarray")
    if (!file.exists(path)) return(NULL)
    shape <- tryCatch(.read_json_file(path)$shape, error = function(e) NULL)
    if (length(shape) < 1L) NULL else as.numeric(shape[[1L]])
  }
  n_cells <- length_of("obs/_index")
  n_genes <- if (identical(kind, "mudata-zarr")) {
    attrs <- if (zarr_format == 3L) {
      tryCatch(.read_json_file(file.path(folder, "mod", "zarr.json"))$attributes, error = function(e) NULL)
    } else {
      path <- file.path(folder, "mod", ".zattrs")
      if (file.exists(path)) .read_json_file(path) else NULL
    }
    names <- unlist(attrs[["mod-order"]])
    if (length(names) == 0L) NULL else length_of(file.path("mod", .default_modality(names), "var/_index"))
  } else {
    length_of("var/_index")
  }
  list(n_cells = n_cells, n_genes = n_genes)
}

# The identity a Zarr store declares (uns['cellucid'] id and name), read from
# its metadata and two small chunks: list(id, name), each NULL when the store
# does not state it or stores it with a codec this reader does not undo (a
# store written by cellucid_prepare() or cellucid.prepare() always can be).
# `named` lists the fields the caller names itself ("id" for dataset_id =,
# "name" for dataset_name =): the store's own value of one of those is read
# only as what it declares, NULL when it cannot be read, since the caller
# said which dataset it is (cellucid-python's read_cellucid_identity(named=)).
.zarr_store_identity <- function(path, layout, zarr_format = NULL, named = character()) {
  read_entry <- if (identical(layout, "zip")) {
    listing <- tryCatch(utils::unzip(path, list = TRUE)$Name, error = function(error) {
      .argument_refused("file-store-damaged", basename(path), " cannot be read as a ZIP file (", conditionMessage(error), ").")
    })
    folder <- tempfile("cellucid_identity_")
    on.exit(unlink(folder, recursive = TRUE), add = TRUE)
    if (is.null(zarr_format)) zarr_format <- if ("zarr.json" %in% listing) 3L else 2L
    function(key) {
      if (!key %in% listing) return(NULL)
      utils::unzip(path, files = key, exdir = folder)
      .read_bytes(file.path(folder, key))
    }
  } else {
    function(key) {
      file <- file.path(path, key)
      if (file.exists(file)) .read_bytes(file) else NULL
    }
  }
  scalar <- function(field) {
    key <- paste0("uns/cellucid/", field)
    # An absent key declares nothing; a present one that cannot be read is a
    # damaged store, said so rather than passed over for the file's name,
    # unless the caller names that field itself.
    if (is.null(read_entry(paste0(key, if (zarr_format == 3L) "/zarr.json" else "/.zarray")))) return(NULL)
    tryCatch({
      if (zarr_format == 3L) {
        meta <- .parse_json_bytes(read_entry(paste0(key, "/zarr.json")), paste0(key, "/zarr.json"))
        codecs <- vapply(meta$codecs, function(codec) codec$name, character(1L))
        if (!identical(codecs, c("vlen-utf8", "gzip"))) return(NULL)
        bytes <- read_entry(paste0(key, "/c"))
        bytes <- .native_inflate(bytes, gzip = TRUE)
      } else {
        meta <- .parse_json_bytes(read_entry(paste0(key, "/.zarray")), paste0(key, "/.zarray"))
        filters <- vapply(meta$filters %||% list(), function(filter) filter$id, character(1L))
        if (!identical(filters, "vlen-utf8") || !meta$compressor$id %in% c("zlib", "gzip")) return(NULL)
        bytes <- .native_inflate(read_entry(paste0(key, "/0")), gzip = identical(meta$compressor$id, "gzip"))
      }
      .decode_vlen_utf8(bytes)[[1L]]
    }, error = function(error) {
      if (field %in% named) return(NULL)
      .argument_refused(
        "argument-file-identity",
        "The store ", basename(path), " holds ", key, " and it cannot be read (",
        conditionMessage(error), "). Write the store again, or give dataset_",
        field, " = yourself."
      )
    })
  }
  list(id = scalar("id"), name = scalar("name"))
}

# A vlen-utf8 chunk: a count, then each string as its length and its bytes.
# Every count and length it states is checked against the bytes it has before
# anything is allocated from it: unchecked, a count of 2^31 - 1 in four bytes
# would allocate a vector that size.
.decode_vlen_utf8 <- function(bytes) {
  total <- length(bytes)
  if (total < 4L) .argument_refused("zarr-vlen-truncated", "the vlen-utf8 chunk is shorter than its count")
  n <- readBin(bytes[1:4], "integer", size = 4L, endian = "little")
  if (is.na(n) || n < 0L || n > (total - 4L) %/% 4L) {
    .argument_refused("zarr-vlen-truncated", "the vlen-utf8 chunk states more strings than its bytes hold")
  }
  out <- character(n)
  at <- 5L
  for (index in seq_len(n)) {
    if (at + 3L > total) .argument_refused("zarr-vlen-truncated", "the vlen-utf8 chunk ends inside a string's length")
    size <- readBin(bytes[at:(at + 3L)], "integer", size = 4L, endian = "little")
    at <- at + 4L
    if (is.na(size) || size < 0L || size > total - at + 1L) {
      .argument_refused("zarr-vlen-truncated", "a vlen-utf8 string runs past the end of its chunk")
    }
    out[[index]] <- if (size == 0L) "" else rawToChar(bytes[at:(at + size - 1L)])
    at <- at + size
  }
  Encoding(out) <- "UTF-8"
  out
}
