# layers =: the matrices cellucid_prepare() writes beside X, on its cells and
# genes, each as layers/<name>. A layer is another reading of the same genes in
# the same cells: the spliced and the unspliced counts RNA velocity is computed
# from, the counts beside normalized values. It is asked for by its name in the
# object, or given as a cells x genes matrix, and checked, selected, put in the
# cells' order and stored as X is (expression-input.R). Of an object's layers
# those not asked for are named in a note (dataset-from.R). One rule with
# cellucid-python's prepare(layers = ) (prepare_data/_layers.py).
#
# A viewer is given one layer without being asked: the counts an object keeps
# beside its normalized values (.with_counts()), which Scrublet, the QC metrics,
# a normalization and a comparison of samples start from. They are served from
# the matrix the object holds, and laid out by gene only when the page first
# reads them (expression-input.R), so having them there costs nothing. A file
# holds only the layers named: each about doubles it.

# How a layer is named in a refusal.
.layer_label <- function(name, where = "") paste0(where, "layers$", name)

# Whether `layers` names layers (a character vector, or a named list of one a
# modality) rather than holding matrices.
.names_layers <- function(layers) {
  is.character(layers) || (is.list(layers) && length(layers) > 0L && all(vapply(layers, is.character, TRUE)))
}

# The names of the layers the modality `name` is read for, which its reader
# leaves out of the note of what is not read: those asked for, and for a viewer
# (`live`) its counts.
.layers_asked <- function(layers, name, live = FALSE) {
  asked <- if (is.character(layers)) layers else if (.names_layers(layers)) layers[[name]]
  c(asked, if (live) "counts")
}

# The modalities as a viewer is given them, each with its counts where it keeps
# them beside the matrix read as X (`counts_beside`), and the notes of those
# that are no layer of it: a Seurat v5 layer has its own genes and cells.
.with_counts <- function(modalities) {
  notes <- list()
  for (index in seq_along(modalities)) {
    modality <- modalities[[index]]
    if (!isTRUE(modality$counts_beside) || "counts" %in% names(modality$layers)) next
    counts <- tryCatch(.held_layers(modality, "counts")$counts, cellucid_argument_error = function(error) {
      notes <<- c(notes, list(.counts_not_shown(error)))
      NULL
    })
    if (is.null(counts)) next
    counts$unasked <- TRUE
    modalities[[index]]$layers$counts <- counts
  }
  list(modalities = modalities, notes = notes)
}

# The note of counts a viewer is not given, and why (`error`, the refusal the
# same layer gets when it is asked for).
.counts_not_shown <- function(error) {
  reason <- if (error$code %in% c("argument-layers-genes", "argument-layer-shape")) "other-cells" else "values-not-stored"
  .note("gene_expression", reason, "layers$counts", "The counts are not shown beside X. ", conditionMessage(error))
}

# The names one modality's layers are asked for by, each once.
.layer_names <- function(value) {
  if (!is.character(value) || anyNA(value)) {
    .argument_refused(
      "argument-layers",
      "layers must be the names of data's layers, such as c(\"spliced\", \"unspliced\"), or a named list of each ",
      "layer's cells x genes matrix; got ", .describe_class(value), "."
    )
  }
  if (anyDuplicated(value)) {
    .argument_refused("argument-layers-each-once", "layers must name each layer once; got ", .format_value_list(value), ".")
  }
  value
}

# The layers given as matrices (without data, or in place of the object's), by
# name: cells x genes, as gene_expression is.
.given_layers <- function(layers) {
  if (is.character(layers)) {
    .layer_names(layers)
    .argument_refused(
      "argument-layers-without-data",
      "layers names layers of data, and no data was supplied: give each layer's matrix, layers = list(spliced = matrix)."
    )
  }
  named <- is.list(layers) && !is.data.frame(layers) && !is.object(layers) &&
    (length(layers) == 0L || (!is.null(names(layers)) && !anyNA(names(layers))))
  if (!named || (length(layers) > 0L && .names_layers(layers))) .layer_names(layers)
  layers
}

# The modalities with the layers asked for: each modality's `layers`, by name.
# `layers`: of one modality, the names of its layers or a matrix a name; of
# several, a named list of a modality's layer names.
.with_layers <- function(modalities, layers) {
  if (is.null(layers)) return(modalities)
  if (length(modalities) == 1L) {
    modalities[[1L]]$layers <- if (is.character(layers)) .held_layers(modalities[[1L]], layers) else .given_layers(layers)
    return(modalities)
  }
  if (!is.list(layers) || is.null(names(layers)) || !.names_layers(layers)) {
    .argument_refused(
      "argument-layers",
      "The layers of several modalities are each modality's own, so layers must be a named list of a modality's layer ",
      "names, such as list(", names(modalities)[[1L]], " = c(\"spliced\", \"unspliced\")); got ", .describe_class(layers), "."
    )
  }
  unknown <- setdiff(names(layers), names(modalities))
  if (length(unknown) > 0L) {
    .argument_refused(
      "argument-layers-modality",
      "layers names ", .format_value_list(unknown), ", which are not modalities written: ", .format_value_list(names(modalities)), "."
    )
  }
  for (name in names(layers)) modalities[[name]]$layers <- .held_layers(modalities[[name]], layers[[name]])
  modalities
}

# The layers `names` of one modality of an object, each read by the modality's
# own reader (dataset-from.R: `held`, the names it can be asked for; `layer`,
# the genes x cells matrix of one).
.held_layers <- function(modality, names) {
  names <- .layer_names(names)
  unknown <- setdiff(names, modality$held)
  if (length(unknown) > 0L) {
    .argument_refused(
      "argument-layer-unknown",
      "layers names ", .format_value_list(unknown), ", which ", modality$name, " does not hold. Its layers: ",
      .format_value_list(modality$held), "."
    )
  }
  lapply(stats::setNames(nm = names), function(name) .feature_major(modality$layer(name)))
}

# A genes x cells matrix of an object with the genes and cells of the matrix it
# is written beside (`features`, `cells`), in their order.
.layer_beside <- function(matrix, features, cells, what) {
  if (identical(rownames(matrix), features) && identical(colnames(matrix), cells)) return(matrix)
  if (is.null(rownames(matrix)) || !all(features %in% rownames(matrix))) {
    .argument_refused(
      "argument-layers-genes",
      what, " does not hold every gene of the matrix it is written beside. Keep the genes both hold first ",
      "(for a Seurat object: subset(data, features = )), or give the layer as a matrix (layers = list(spliced = matrix))."
    )
  }
  if (is.null(colnames(matrix)) || !all(cells %in% colnames(matrix))) {
    .argument_refused(
      "argument-layer-shape",
      what, " does not hold every cell of the matrix it is written beside: a layer has a value for each."
    )
  }
  matrix[features, cells, drop = FALSE]
}

# One feature space's layers checked as X is: each an expression input of the
# matrix's shape (`shape`: cells, genes) and, where both name them, of its
# `genes`, those kept (`positions`; NULL: all), and the dtype its values are
# stored as.
.resolve_layers <- function(layers, shape, genes, positions, where = "") {
  if (length(layers) == 0L) return(list())
  for (name in names(layers)) .validate_element_key(name, "layers")
  .require_distinct_element_keys(names(layers), "layers")
  resolve <- function(name) {
    label <- .layer_label(name, where)
    layer <- .expression_input(layers[[name]], label)
    dims <- .expression_dims(layer)
    if (!identical(as.numeric(dims), as.numeric(shape))) {
      .argument_refused(
        "argument-layer-shape",
        label, " is ", dims[[1L]], " x ", dims[[2L]], ", and gene_expression is ", shape[[1L]], " x ", shape[[2L]],
        ": a layer has a row per cell and a column per gene of the matrix it is written beside."
      )
    }
    own <- .expression_gene_names(layer)
    if (!is.null(own) && !is.null(genes) && !identical(own, genes)) {
      differs <- which(own != genes)[[1L]]
      .argument_refused(
        "argument-layers-genes",
        "The genes of ", label, " and of gene_expression disagree at gene ", differs, " ('", own[[differs]], "' and '", genes[[differs]],
        "'): a layer has the genes of the matrix it is written beside, in their order."
      )
    }
    if (!is.null(positions)) layer <- .expression_select_genes(layer, positions)
    list(expression = layer, dtype = .expression_value_dtype(layer))
  }
  Filter(Negate(is.null), lapply(stats::setNames(nm = names(layers)), function(name) {
    unasked <- inherits(layers[[name]], "cellucid_feature_major") && isTRUE(layers[[name]]$unasked)
    if (!unasked) return(resolve(name))
    tryCatch(resolve(name), cellucid_argument_error = function(error) {
      .say_note(.counts_not_shown(error))
      NULL
    })
  }))
}

# Each of a space's layers with its expression as `change` makes it (its cells
# selected or ordered, as X's are).
.change_layers <- function(space, change) {
  space$layers <- lapply(space$layers, function(layer) {
    layer$expression <- change(layer$expression)
    layer
  })
  space
}
