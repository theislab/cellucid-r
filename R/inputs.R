# Checking what cellucid_prepare() was given and turning it into the elements
# of the AnnData store: the obsm arrays, the vector fields, the neighbor
# graph, and the names of the cells. Everything here runs before anything is
# written.

# --- Embeddings -------------------------------------------------------------

# The embeddings as they are given: NULL, or a list each of whose elements is
# named by its obsm key.
.require_embeddings_list <- function(embeddings) {
  if (is.null(embeddings)) return(invisible(NULL))
  if (!is.list(embeddings) || is.object(embeddings) || is.data.frame(embeddings)) {
    .argument_refused(
      "argument-embeddings",
      "embeddings must be a named list mapping each obsm key to a matrix, ",
      "for example list(X_umap = umap)."
    )
  }
  ids <- names(embeddings)
  if (length(embeddings) > 0L && (is.null(ids) || anyNA(ids) || any(!nzchar(ids)))) {
    .argument_refused("argument-embeddings", "embeddings must be a named list: every embedding needs an obsm key.")
  }
  invisible(NULL)
}

# Each embedding becomes obsm[[id]], whole: every column, at its own
# coordinates. The viewer picks the columns it plots and normalizes them.
# A numeric data frame is a table when the object it was read from holds one
# under its key (`held`: Palantir's fates of clusters 1 and 2, which the
# object's record says are a table), or when its column names are a table's,
# not only each column's place (.positional_column_names). It is written as an
# obsm data frame of those columns, each a field of the cells
# (<key>[<name>]); it stays a matrix here, its names its colnames, and its key
# is in `tables`.
# NULL or list() is no embedding: the viewer opens the dataset with nothing
# drawn and computes one on request. Returns the matrices, the keys of the
# tables and their cells (NULL with no embedding), as .cells_of() takes them.
.resolve_embeddings <- function(embeddings, held = character()) {
  .require_embeddings_list(embeddings)
  if (length(embeddings) == 0L) {
    return(list(matrices = list(), tables = character(), cells = NULL))
  }
  ids <- names(embeddings)
  for (id in ids) {
    .validate_element_key(id, "Embedding")
  }
  .require_distinct_element_keys(ids, "Embedding")
  matrices <- list()
  n_cells <- NULL
  for (id in ids) {
    matrix <- .as_cell_matrix(embeddings[[id]], paste0("Embedding '", id, "'"))
    if (ncol(matrix) < 1L) {
      .argument_refused("argument-embedding-columns", "Embedding '", id, "' has no columns.")
    }
    if (is.null(n_cells)) {
      n_cells <- nrow(matrix)
      first <- id
    } else if (nrow(matrix) != n_cells) {
      .argument_refused(
        "argument-embedding-rows",
        "All embeddings must have one row per cell: '", first, "' has ",
        n_cells, " ", .plural(n_cells, "row"), " and '", id, "' has ", nrow(matrix), "."
      )
    }
    matrices[[id]] <- matrix
  }
  tables <- Filter(function(id) {
    is.data.frame(embeddings[[id]]) && (id %in% held || !.positional_column_names(names(embeddings[[id]])))
  }, ids)
  # Each column of a table is an array of its obsm group: a name a store can hold, not its index's, once in any case.
  for (id in tables) .validate_frame_columns(embeddings[[id]], paste0("Embedding '", id, "' column"), paste0("embeddings[[", .r_string(id), "]]"))
  list(matrices = matrices, tables = as.character(tables), cells = .cells(n_cells, paste0("embedding '", first, "'")))
}

# --- The cells ----------------------------------------------------------------

# A dataset's cell count and the component it was taken from, named in a
# refusal as the subject of "has" ("obs", "embedding 'X_umap'").
.cells <- function(count, source) list(count = as.integer(count), source = source)

# The dataset's cells: the first count given (the embeddings', obs's,
# gene_expression's, then the object's), every other one the same. A dataset
# needs no embedding, so the cells come from whichever component names them;
# one that disagrees is refused, naming both (cellucid-python's cells_of).
.cells_of <- function(counts) {
  given <- Filter(Negate(is.null), counts)
  if (length(given) == 0L) {
    .argument_refused("argument-cells-missing", "Cellucid needs the cells: give data =, obs =, gene_expression = or embeddings =.")
  }
  first <- given[[1L]]
  for (other in given[-1L]) {
    if (other$count != first$count) {
      .argument_refused(
        "argument-cells-count",
        other$source, " has ", other$count, " ", .plural(other$count, "row"), ", but ", first$source,
        " has ", first$count, ".",
        if (identical(other$source, "gene_expression")) {
          " gene_expression is cells x genes; transpose a genes x cells matrix with t()."
        }
      )
    }
  }
  if (first$count < 1L) {
    .argument_refused("argument-cells-none", "A dataset needs at least one cell, and ", first$source, " has none.")
  }
  first
}

# embedding_defaults names the embedding each dimension shows first: an obsm
# key, plotted by its first columns, or list(key = , columns = ) naming the
# 1-based columns to plot. The store records the columns 0-based, as AnnData
# indexes them.
.resolve_embedding_defaults <- function(embedding_defaults, matrices) {
  if (is.null(embedding_defaults)) {
    return(list())
  }
  if (
    !(is.character(embedding_defaults) || is.list(embedding_defaults)) ||
      is.object(embedding_defaults) ||
      is.null(names(embedding_defaults)) ||
      anyNA(names(embedding_defaults))
  ) {
    .argument_refused(
      "argument-embedding-defaults",
      "embedding_defaults must map \"1d\", \"2d\", or \"3d\" to an obsm key, ",
      "for example c(\"2d\" = \"X_umap\")."
    )
  }
  slots <- names(embedding_defaults)
  if (anyDuplicated(slots)) {
    .argument_refused("argument-embedding-defaults", "embedding_defaults names one dimension more than once.")
  }
  resolved <- list()
  for (slot in slots) {
    if (!slot %in% c("1d", "2d", "3d")) {
      .argument_refused("argument-embedding-defaults", "embedding_defaults key '", slot, "' must be \"1d\", \"2d\", or \"3d\".")
    }
    dimension <- as.integer(substr(slot, 1L, 1L))
    spec <- embedding_defaults[[slot]]
    label <- paste0("embedding_defaults[[\"", slot, "\"]]")
    columns <- NULL
    if (is.list(spec)) {
      if (!setequal(names(spec), c("key", "columns")) || length(spec) != 2L) {
        .argument_refused("argument-embedding-defaults", label, " must be an obsm key or list(key = , columns = ).")
      }
      key <- spec$key
      columns <- spec$columns
    } else {
      key <- spec
    }
    if (!is.character(key) || length(key) != 1L || is.na(key) || !key %in% names(matrices)) {
      .argument_refused(
        "argument-embedding-unknown",
        label, " must name one of the embeddings: ",
        .format_value_list(names(matrices)), "."
      )
    }
    width <- ncol(matrices[[key]])
    if (is.null(columns)) {
      if (width < dimension) {
        .argument_refused(
          "argument-embedding-defaults-columns",
          label, " names '", key, "', which has ", width, " ",
          .plural(width, "column", "columns"), "; a ", slot, " view needs ",
          dimension, "."
        )
      }
      resolved[[paste0("embedding", slot)]] <- .uns_string(key)
      next
    }
    if (
      !is.numeric(columns) || is.object(columns) || anyNA(columns) ||
        length(columns) != dimension || any(columns != floor(columns)) ||
        any(columns < 1) || any(columns > width) || anyDuplicated(columns)
    ) {
      .argument_refused(
        "argument-embedding-defaults-columns",
        label, "$columns must name ", dimension, " different 1-based ",
        .plural(dimension, "column", "columns"), " of '", key,
        "', which has columns 1 to ", width, "."
      )
    }
    resolved[[paste0("embedding", slot)]] <- list(
      key = .uns_string(key),
      columns = .uns_integers(as.integer(columns) - 1L)
    )
  }
  resolved
}

# --- Vector fields ----------------------------------------------------------

# A vector field is stored under scVelo's name for it: bound to the embedding
# 'X_<basis>', the field '<field>' becomes obsm[['<field>_<basis>']]
# (list(velocity = list(X_umap = v)) writes 'velocity_umap', on X_branches
# 'velocity_branches'), which the viewer draws as the field '<field>' over that
# embedding by the vector-field key rule (.parse_vector_field_key). Each array
# has one column per column of its embedding. Every key must read back as its
# own field and embedding, so a field named like an embedding ('X_...'), or a
# key another embedding's longer basis claims, is refused.
.resolve_vector_fields <- function(vector_fields, matrices, n_cells) {
  if (is.null(vector_fields)) {
    return(list(arrays = list(), fields = character()))
  }
  if (!is.list(vector_fields) || is.object(vector_fields) || is.data.frame(vector_fields)) {
    .argument_refused(
      "argument-vector-fields",
      "vector_fields must map each field to a named list of embeddings and ",
      "arrays, for example list(velocity = list(X_umap = velocity_umap))."
    )
  }
  fields <- names(vector_fields)
  if (length(vector_fields) > 0L && (is.null(fields) || anyNA(fields) || any(!nzchar(fields)))) {
    .argument_refused("argument-vector-field-name", "vector_fields must name every field.")
  }
  if (anyDuplicated(fields)) {
    .argument_refused("argument-vector-field-name", "vector_fields names one field more than once.")
  }
  arrays <- list()
  named <- list()
  for (field in fields) {
    bindings <- vector_fields[[field]]
    if (!is.list(bindings) || is.object(bindings) || is.data.frame(bindings) ||
        length(bindings) == 0L || is.null(names(bindings))) {
      .argument_refused(
        "argument-vector-field-embeddings",
        "Vector field '", field, "' must map embeddings to arrays, for ",
        "example list(", field, " = list(X_umap = vectors))."
      )
    }
    for (embedding in names(bindings)) {
      label <- paste0("Vector field '", field, "' on embedding '", embedding, "'")
      if (!embedding %in% names(matrices)) {
        .argument_refused(
          "argument-embedding-unknown",
          label, ": '", embedding, "' is not one of the embeddings: ",
          .format_value_list(names(matrices)), "."
        )
      }
      if (!startsWith(embedding, .embedding_key_prefix) || embedding == .embedding_key_prefix) {
        .argument_refused(
          "argument-vector-field-basis",
          label, ": the viewer binds a vector field to the embedding 'X_<basis>' ",
          "it is named for ('velocity_umap' to 'X_umap'), so the embedding needs ",
          "an 'X_<basis>' key. Rename '", embedding, "', for example to 'X_",
          embedding, "'."
        )
      }
      values <- .as_cell_matrix(bindings[[embedding]], label)
      width <- ncol(matrices[[embedding]])
      if (ncol(values) != width) {
        .argument_refused(
          "argument-vector-field-width",
          label, " has ", ncol(values), " ", .plural(ncol(values), "column"), ", and '", embedding, "' has ",
          width, ": a vector field has one component per embedding column."
        )
      }
      if (nrow(values) != n_cells) {
        .argument_refused("argument-vector-field-rows", label, " must have one row per cell (", n_cells, "), got ", nrow(values), ".")
      }
      basis <- substring(embedding, nchar(.embedding_key_prefix) + 1L)
      key <- paste0(field, "_", basis)
      if (!is.null(arrays[[key]])) {
        .argument_refused(
          "argument-vector-field-key-twice",
          label, " and vector field '", named[[key]]$field, "' on '",
          named[[key]]$embedding, "' would both be stored as obsm[['", key,
          "']]. Rename one field."
        )
      }
      .validate_element_key(key, "Vector field obsm key")
      arrays[[key]] <- values
      named[[key]] <- list(field = field, embedding = embedding)
    }
  }
  collisions <- intersect(tolower(names(arrays)), tolower(names(matrices)))
  if (length(collisions) > 0L) {
    .argument_refused(
      "argument-vector-field-key-embedding",
      "A vector field would be stored as obsm[['", collisions[[1L]], "']], ",
      "which is also the key of an embedding. Rename the field or the embedding."
    )
  }
  obsm_keys <- c(names(matrices), names(arrays))
  for (key in names(named)) {
    field <- named[[key]]$field
    embedding <- named[[key]]$embedding
    parsed <- .parse_vector_field_key(key, obsm_keys)
    if (is.null(parsed) || !identical(parsed$field, field) ||
        !identical(parsed$embedding, embedding)) {
      reads_as <- if (is.null(parsed)) {
        "an embedding: a key that starts with 'X_' is never a vector field"
      } else {
        paste0("the field '", parsed$field, "' on '", parsed$embedding, "'")
      }
      .argument_refused(
        "argument-vector-field-key-read",
        "Vector field '", field, "' on embedding '", embedding, "' would be ",
        "stored as obsm[['", key, "']], which the viewer reads as ", reads_as,
        ". Rename the field."
      )
    }
  }
  list(arrays = arrays, fields = fields, bound = named)
}

# The web app's best-guess ranking of obsm keys (bestGuessTier in
# data/data-mapping.js): the first needle a lower-cased key contains decides
# its tier, a lower tier is a better guess, and a key matching none ranks 7.
.best_guess_tiers <- list(
  list(0L, "umap"),
  list(1L, c("tsne", "t-sne", "t_sne")),
  list(2L, c("draw_graph", "force")),
  list(3L, "phate"),
  list(4L, c("pacmap", "trimap")),
  list(5L, "spatial"),
  list(6L, "diffmap"),
  list(8L, c("pca", "scvi", "latent", "harmony", "x_emb"))
)

# Keys in best-guess order: by tier (of a key's own name, .obsm_namespace),
# then namespace (the dataset's own keys, then the modality it opens with,
# then the other modalities), then code point.
.best_guess_order <- function(keys, modality = NULL) {
  tier <- vapply(keys, function(key) {
    name <- tolower(.obsm_namespace(key)$local)
    for (entry in .best_guess_tiers) {
      if (any(vapply(entry[[2L]], function(needle) grepl(needle, name, fixed = TRUE), logical(1L)))) {
        return(entry[[1L]])
      }
    }
    7L
  }, integer(1L))
  namespace <- vapply(keys, function(key) {
    prefix <- .obsm_namespace(key)$prefix
    if (identical(prefix, "")) {
      0L
    } else if (!is.null(modality) && identical(prefix, paste0(modality, ":"))) {
      1L
    } else {
      2L
    }
  }, integer(1L))
  # Radix order compares strings byte by byte: code-point order for UTF-8.
  keys[order(tier, namespace, enc2utf8(keys), method = "radix")]
}

# The conventional names of one UMAP, in the order the default rule takes
# them (UMAP_KEYS in the web app's data-mapping.js): Scanpy's X_umap (an
# object's reduction umap or UMAP is read as it), the same name in capitals
# (a file written elsewhere), then a Seurat object's weighted-nearest-neighbor
# and Azimuth reference UMAPs. Reductions are obsm['X_<name>'] with the
# name's case kept, but for scater's names (.reduction_obsm_keys).
.umap_keys <- c("X_umap", "X_UMAP", "X_wnn.umap", "X_ref.umap")

# The embedding of each dimension slot a store opens with: the web app's
# resolveEmbeddingSlots and cellucid-python's resolve_embedding_slots, pinned
# by the shared conformance fixture (embeddingSlots). `widths` is a named
# vector of column counts (NA for an entry that cannot be drawn). The slots a
# launch names (`named_slots`, slot "1d"/"2d"/"3d" to key) and the default
# rule's (X_umap_1d/2d/3d, else the first 1-3 column one of .umap_keys, the
# dataset's own names first, then the modality it opens with) are kept; every
# slot they leave empty takes the best-ranked array of exactly its width
# (.best_guess_order), marked guessed, so every width is treated alike:
# X_umap beside X_umap_3d names both 2d and 3d. Only when no slot is filled at
# all is 2d taken from the best-ranked wider array at columns 0 and 1.
# Vector-field keys and the latent key are never guessed. `load_check(key,
# columns)` returns NULL when the array loads, else the reason; a guessed
# candidate that fails is passed over (rejected). Returns list(slots, guessed,
# rejected), each slot list(key, columns) or NULL, in "1d", "2d", "3d" order.
.resolve_embedding_slots <- function(widths, latent_key = NULL, modality = NULL,
                                     named_slots = list(), load_check = NULL) {
  keys <- names(widths)
  vector_keys <- keys[vapply(keys, function(key) !is.null(.parse_vector_field_key(key, keys)), logical(1L))]
  candidates <- widths[!is.na(widths) & widths >= 1L & !(keys %in% vector_keys) &
    keys != if (is.null(latent_key)) "" else latent_key]
  slot_names <- c("1d", "2d", "3d")
  slots <- stats::setNames(vector("list", 3L), slot_names)
  for (prefix in if (is.null(modality)) "" else c("", paste0(modality, ":"))) {
    dimensional <- intersect(paste0(prefix, c("X_umap_1d", "X_umap_2d", "X_umap_3d")), keys)
    if (length(dimensional) > 0L) {
      for (key in dimensional) {
        dimension <- as.integer(substr(key, nchar(key) - 1L, nchar(key) - 1L))
        slots[[paste0(dimension, "d")]] <- list(key = key, columns = seq_len(dimension) - 1L)
      }
      break
    }
    single <- paste0(prefix, .umap_keys)
    single <- single[single %in% keys]
    single <- single[!is.na(widths[single]) & widths[single] %in% 1:3]
    if (length(single) > 0L) {
      dimension <- as.integer(widths[[single[[1L]]]])
      slots[[paste0(dimension, "d")]] <- list(key = single[[1L]], columns = seq_len(dimension) - 1L)
      break
    }
  }
  for (slot in names(named_slots)) {
    slots[[slot]] <- list(key = named_slots[[slot]], columns = seq_len(as.integer(substr(slot, 1L, 1L))) - 1L)
  }
  given <- slot_names[!vapply(slots, is.null, logical(1L))]
  candidates <- candidates[!names(candidates) %in% vapply(slots[given], function(ref) ref$key, character(1L))]
  rejected <- list()
  failed <- character()
  loads <- function(key, columns) {
    if (key %in% failed) return(FALSE)
    reason <- if (is.null(load_check)) NULL else load_check(key, columns)
    if (is.null(reason)) return(TRUE)
    failed <<- c(failed, key)
    rejected[[length(rejected) + 1L]] <<- list(key, reason)
    FALSE
  }
  for (dimension in 3:1) {
    slot <- paste0(dimension, "d")
    if (!is.null(slots[[slot]])) next
    for (key in .best_guess_order(names(candidates)[candidates == dimension], modality)) {
      if (loads(key, seq_len(dimension) - 1L)) {
        slots[[slot]] <- list(key = key, columns = seq_len(dimension) - 1L)
        break
      }
    }
  }
  if (all(vapply(slots, is.null, logical(1L)))) {
    for (key in .best_guess_order(names(candidates)[candidates > 3L], modality)) {
      if (loads(key, c(0L, 1L))) {
        slots[["2d"]] <- list(key = key, columns = c(0L, 1L))
        break
      }
    }
  }
  filled <- slot_names[!vapply(slots, is.null, logical(1L))]
  guessed <- setdiff(filled, given)
  list(slots = slots, guessed = if (length(guessed) == 0L) character() else paste0("embeddings.", guessed), rejected = rejected)
}

# The embeddings the web app shows a store with when it opens
# (resolveEmbeddingSlots and defaultEnabledEmbeddings, from metadata): the
# slots of .resolve_embedding_slots (the slots the defaults name over the
# default rule, every other width guessed), the default rule's first, and
# every other 1-3 column embedding. The latent space is never guessed or
# shown beside.
.shown_embedding_keys <- function(matrices, named_slots, latent_key, modality = NULL) {
  widths <- vapply(matrices, ncol, integer(1L))
  named <- stats::setNames(
    lapply(named_slots, identity),
    tolower(sub("^embedding", "", names(named_slots)))
  )
  resolved <- .resolve_embedding_slots(widths, latent_key, modality, named)
  given <- setdiff(c("3d", "2d", "1d"), sub("^embeddings\\.", "", resolved$guessed))
  order <- c(given, sub("^embeddings\\.", "", rev(resolved$guessed)))
  slots <- unlist(lapply(order, function(slot) resolved$slots[[slot]]$key), use.names = FALSE)
  candidates <- widths[names(widths) != if (is.null(latent_key)) "" else latent_key]
  unique(c(slots, names(candidates)[candidates <= 3L]))
}

# --- The neighbor graph -----------------------------------------------------

# The neighbor graph a dataset opens with, of its graph names (the web app's
# defaultGraph and cellucid-python's default_graph, pinned by the shared
# conformance fixture): Scanpy's 'connectivities'; else the connectivities of
# the MuData modality it opens with ('<modality>:connectivities', the key a
# reader presents that modality's obsp['connectivities'] under); else Seurat's
# shared-nearest-neighbor graph of the modality (assay) it opens with
# ('<modality>_snn'); else the first other shared-nearest-neighbor graph
# ('<assay>_snn', or 'SNN', in any case) in code-point order; else NULL.
# Seurat's '<assay>_nn' (directed) and Scanpy's 'distances' are never the
# default. .graph_candidates lists them all in that order.
.graph_candidates <- function(keys, modality = NULL) {
  keys <- as.character(keys)
  shared <- keys[tolower(keys) == "snn" | (endsWith(tolower(keys), "_snn") & nchar(keys) > 4L)]
  shared <- shared[order(enc2utf8(shared), method = "radix")]
  own <- if (is.null(modality)) {
    character()
  } else {
    intersect(c(paste0(modality, ":connectivities"), paste0(modality, "_snn")), keys)
  }
  unique(c(intersect("connectivities", keys), own, shared))
}

.default_graph <- function(keys, modality = NULL) {
  candidates <- .graph_candidates(keys, modality)
  if (length(candidates) == 0L) NULL else candidates[[1L]]
}

# The graph is stored as obsp['connectivities'], a CSR matrix. It must be a
# square cells x cells matrix, exactly symmetric, with finite non-negative
# weights; a stored zero is not an edge and is dropped, and so is the
# diagonal: a self-loop is no edge anyone can draw (Seurat's FindNeighbors
# counts each cell among its own neighbors, so its '<assay>_snn' has 1 on
# the diagonal), as the web app and cellucid-python drop it. A directed graph
# (Seurat's '<assay>_nn', Scanpy's 'distances') is refused.
# For a symmetric matrix the column-compressed arrays of a dgCMatrix are the
# row-compressed arrays of the same matrix, so they are written as they are.
.resolve_connectivities <- function(connectivities, n_cells) {
  if (!inherits(connectivities, "Matrix") && !.is_base_numeric_matrix(connectivities)) {
    .argument_refused(
      "argument-not-numbers",
      "connectivities must be a real numeric or logical matrix or a ",
      "Matrix::Matrix sparse matrix."
    )
  }
  graph <- .as_dgcmatrix(connectivities)
  if (nrow(graph) != n_cells || ncol(graph) != n_cells) {
    .argument_refused(
      "argument-connectivities-shape",
      "connectivities must be ", n_cells, " x ", n_cells, " (one row and one ",
      "column per cell), got ", nrow(graph), " x ", ncol(graph), "."
    )
  }
  weights <- graph@x
  if (anyNA(weights) || any(!is.finite(weights))) {
    .argument_refused("argument-not-finite", "Connectivity weights must all be finite.")
  }
  if (any(weights < 0)) {
    .argument_refused("argument-connectivities-negative", "Connectivity weights must all be non-negative.")
  }
  Matrix::diag(graph) <- 0
  graph <- Matrix::drop0(graph)
  if (!isTRUE(Matrix::isSymmetric(graph, tol = 0))) {
    .argument_refused(
      "argument-connectivities-symmetric",
      "Connectivity matrix must be exactly symmetric: a directed neighbor graph ",
      "(Seurat's '<assay>_nn', Scanpy's 'distances') is not one the viewer draws; ",
      "pass a symmetric one (obsp[['connectivities']], or Seurat's '<assay>_snn')."
    )
  }
  .require_finite_float32(graph@x, "connectivities", positions = FALSE)
  graph
}

# --- Cell and gene names ----------------------------------------------------

.supplied_row_names <- function(x) {
  if (is.data.frame(x)) {
    if (.row_names_info(x) < 0L) NULL else rownames(x)
  } else {
    rownames(x)
  }
}

# Refuse inputs that name other cells, or the same in another order: a
# different order means the rows describe different cells. `named`: the names
# each input gives its cells, by what a refusal calls the input (NULL or of
# another length: it names none).
.require_same_cells <- function(named, n_cells) {
  named <- Filter(function(names) length(names) == n_cells, named)
  if (length(named) == 0L) return(named)
  reference <- named[[1L]]
  for (source in names(named)[-1L]) {
    names_here <- named[[source]]
    if (!identical(as.character(names_here), as.character(reference))) {
      differs <- which(as.character(names_here) != as.character(reference))[[1L]]
      .argument_refused(
        "argument-cell-names-disagree",
        "The row names of ", source, " and ", names(named)[[1L]], " disagree ",
        "at row ", differs, " ('", names_here[[differs]], "' and '",
        reference[[differs]], "'). Every input must list the same cells in ",
        "the same order."
      )
    }
  }
  named
}

# The names a cells x cells matrix (`what`) gives its rows and its columns.
.graph_cell_names <- function(matrix, what) {
  stats::setNames(list(rownames(matrix), colnames(matrix)), c(what, paste("the columns of", what)))
}

# The obs index: the cell names every input agrees on (.require_same_cells).
# With no names at all the cells are named "0" to "n - 1", as anndata names
# them.
.resolve_cell_names <- function(sources, n_cells) {
  named <- .require_same_cells(sources, n_cells)
  if (length(named) == 0L) {
    return(as.character(seq_len(n_cells) - 1L))
  }
  reference <- named[[1L]]
  if (anyNA(reference)) {
    .argument_refused("argument-row-names", "Cell names must not be missing (", names(named)[[1L]], ").")
  }
  unique_names <- .make_unique_names(as.character(reference))
  if (length(unique_names$renamed) > 0L) {
    .say_note(.names_made_unique_note("obs", unique_names$renamed, "Cell names"))
  }
  unique_names$names
}
