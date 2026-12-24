# The images of tissue sections, and the positions they lie under.
#
# Scanpy and squidpy keep what Space Ranger says of a section in
# uns['spatial'][<section>]: its `images` by name (hires, lowres, and with
# some tools fullres) and its `scalefactors`, numbers, of which
# tissue_<image>_scalef is the pixels of an image a unit of obsm['spatial'] is
# long; an image that begins elsewhere than the coordinates, or whose pixels
# are not square, has four numbers in tissue_<image>_placement instead. The web app draws the images under the cells from there, so they are
# written there, one rule with cellucid-python's prepare()
# (prepare_data/_tissue.py): as bytes, the values the web app draws of them,
# in chunks it can read a part of, a full-resolution image only when asked for
# and then with halved copies of itself.
#
# What an object holds of a tissue is read as the web app reads it from the
# object's .rds file (data/anndata/transcode/r-tissue.js):
#
# | Seurat                                      | SpatialExperiment             | becomes                               |
# | ------------------------------------------- | ----------------------------- | ------------------------------------- |
# | images$<i> coordinates or centroids         | spatialCoords(x)              | obsm['spatial'], x then y (.place_tissue) |
# | images$<i>@image, @scale.factors            | imgData(x), one row an image  | uns['spatial'][<i> or the sample]     |
# | misc$spatial                                | metadata(x)$spatial           | uns['spatial'], where there is no image of the above |

# The obsm arrays whose units the scale factors are counted in: the web app
# draws the images under these (IMAGE_ARRAYS, assets/js/data/tissue.js).
.tissue_keys <- c("spatial", "X_spatial")

# The image whose pixels the coordinates are, and its halved copies.
.full_resolution <- "fullres"
.halved_copy <- "^fullres_[0-9]+$"

# The longest side of an image the web app reads whole (LONGEST_TILE_SIDE,
# assets/js/data/tissue.js): halving stops there.
.whole_image_side <- 2048L

# The longest side of the smaller image Space Ranger writes, in pixels. A
# Seurat object keeps one image and does not say which of the two it is.
.lowres_image_side <- 600L

# The side of a chunk of an image, in pixels (IMAGE_CHUNK_SIDE in
# prepare_data/_store.py).
.image_chunk_side <- 256L

# One of how many values is cut at each end of a range told from the values
# (CUT_ONE_OF, assets/js/data/anndata/reader/tissue.js).
.cut_one_of <- 500L

# Rows converted at a time, so that a large image is never held twice as numbers.
.image_rows_at_once <- 1024L

# The `spatial` component: `sections`, a named list as uns['spatial'] is.
# `label` names it in a sentence. What cannot be written of an object's is
# left out and named in a note; of an argument's (`explicit`) it is refused.
# `whole`: the object keeps a section's image as one part of its own (a
# Seurat image), so that part is what a note names.
.tissue_component <- function(sections, label, explicit = FALSE, whole = FALSE) {
  structure(list(sections = sections, label = label, explicit = explicit, whole = whole), class = "cellucid_tissue")
}

# --- What an object holds ------------------------------------------------------

# misc$spatial or metadata(x)$spatial, where zellkonverter and a session's
# apply keep an AnnData's uns; NULL when it is no named list of named lists.
.held_tissue <- function(record, label) {
  if (.is_uns_dict(record) && length(record) > 0L) .tissue_component(record, label)
}

# The embeddings of an object with the positions of its tissue: `spatial`, or
# `X_spatial`, the key's other spelling, where one of several assays or
# experiments has that name in any case (Seurat calls a slide's assay
# "Spatial"). A MuData keeps each modality's mask of cells in obsm under the
# modality's name. An array the object keeps under the key itself stays. The
# web app's rule (placeTissue(), data/anndata/transcode/r-tissue.js).
.place_tissue <- function(embeddings, positions, modalities) {
  key <- .tissue_keys[[if (length(modalities) > 1L && "spatial" %in% tolower(modalities)) 2L else 1L]]
  if (!is.null(positions) && !key %in% names(embeddings)) embeddings[[key]] <- positions
  embeddings
}

# A Seurat object's images: `positions` (cells x 2, x then y, NA for a cell on
# no image; NULL without any), `component` and `notes`.
.seurat_tissue <- function(object, cells) {
  images <- tryCatch(methods::slot(object, "images"), error = function(error) list())
  positions <- matrix(NA_real_, length(cells), 2L, dimnames = list(cells, NULL))
  sections <- list()
  notes <- list()
  for (name in names(images)) {
    image <- images[[name]]
    placed <- .seurat_positions(image)
    if (is.null(placed)) {
      notes <- c(notes, list(.note(
        "embeddings", "not-coordinates", paste0("images$", name),
        "images$", name, " (", class(image)[[1L]], ") holds no positions Cellucid reads."
      )))
      next
    }
    at <- match(rownames(placed), cells)
    positions[at[!is.na(at)], ] <- placed[!is.na(at), , drop = FALSE]
    section <- .seurat_section(image)
    if (!is.null(section)) sections[[name]] <- section
  }
  list(
    positions = if (any(!is.na(positions))) positions,
    component = if (length(sections) > 0L) .tissue_component(sections, "images", whole = TRUE),
    notes = notes
  )
}

# The value of an object's slot, NULL where it has none.
.slot_or_null <- function(object, name) if (methods::.hasSlot(object, name)) methods::slot(object, name)

# The positions one Seurat image has for its cells: x, the image's column,
# then y, its row, a row a cell named by it.
.seurat_positions <- function(image) {
  coordinates <- .slot_or_null(image, "coordinates")
  if (is.data.frame(coordinates) && all(c("imagecol", "imagerow") %in% names(coordinates))) {
    placed <- cbind(as.double(coordinates$imagecol), as.double(coordinates$imagerow))
    rownames(placed) <- rownames(coordinates)
    return(placed)
  }
  boundaries <- .slot_or_null(image, "boundaries")
  centroids <- if (is.list(boundaries)) boundaries[["centroids"]]
  coords <- .slot_or_null(centroids, "coords")
  named <- .slot_or_null(centroids, "cells")
  if (!is.matrix(coords) || ncol(coords) < 2L || length(named) != nrow(coords)) return(NULL)
  # A Visium image made by Seurat before 5.4 holds the image's row first,
  # unmarked; from then on x is the column (coords_x_orientation).
  row_first <- identical(class(image)[[1L]], "VisiumV2") && !identical(.slot_or_null(image, "coords_x_orientation"), "horizontal")
  placed <- coords[, if (row_first) 2:1 else 1:2, drop = FALSE]
  dimnames(placed) <- list(as.character(named), NULL)
  placed
}

# One Seurat image as a section of uns['spatial'], NULL when it has no picture.
.seurat_section <- function(image) {
  pixels <- .slot_or_null(image, "image")
  factors <- .slot_or_null(image, "scale.factors")
  if (!is.numeric(pixels) || length(dim(pixels)) != 3L || !is.list(factors)) return(NULL)
  name <- if (max(dim(pixels)[1:2]) <= .lowres_image_side) "lowres" else "hires"
  number <- function(key) {
    value <- unclass(factors)[[key]]
    if (is.numeric(value) && length(value) == 1L && is.finite(value)) as.double(value)
  }
  spot <- number("spot")
  # Seurat before 5.1 keeps the scale of hires in place of the spot's width.
  if (!is.null(spot) && identical(spot, number("hires"))) spot <- NULL
  list(
    images = stats::setNames(list(pixels), name),
    scalefactors = Filter(Negate(is.null), list(
      spot_diameter_fullres = spot, fiducial_diameter_fullres = number("fiducial"),
      tissue_hires_scalef = number("hires"), tissue_lowres_scalef = number("lowres")
    ))
  )
}

# A SpatialExperiment's positions and images, read from where the class keeps
# them: spatialCoords(x) is int_colData(x)$spatialCoords, imgData(x)
# int_metadata(x)$imgData. `positions` cells x columns, x then y where its
# columns say which is which; NULL without any.
.experiment_tissue <- function(object, cells) {
  coords <- SingleCellExperiment::int_colData(object)[["spatialCoords"]]
  positions <- NULL
  if (is.matrix(coords) && is.numeric(coords) && ncol(coords) >= 2L) {
    named <- match(c("pxl_col_in_fullres", "pxl_row_in_fullres"), colnames(coords))
    positions <- if (anyNA(named)) coords else coords[, named, drop = FALSE]
    dimnames(positions) <- list(cells, NULL)
  }
  table <- SingleCellExperiment::int_metadata(object)[["imgData"]]
  sections <- list()
  notes <- list()
  for (row in seq_len(if (is.null(table)) 0L else nrow(table))) {
    sample <- as.character(table[["sample_id"]])[[row]]
    name <- as.character(table[["image_id"]])[[row]]
    pixels <- tryCatch(.spatial_image(table[["data"]][[row]]), error = function(error) error)
    if (inherits(pixels, "error")) {
      element <- paste0("imgData(x)$", sample, "$", name)
      notes <- c(notes, list(.note("spatial", "read-failed", element, element, " was not read (", conditionMessage(pixels), ").")))
      next
    }
    if (is.null(sections[[sample]])) sections[[sample]] <- list(images = list(), scalefactors = list())
    sections[[sample]]$images[[name]] <- pixels
    sections[[sample]]$scalefactors[[paste0("tissue_", name, "_scalef")]] <- as.double(table[["scaleFactor"]])[[row]]
  }
  list(
    positions = positions,
    component = if (length(sections) > 0L) .tissue_component(sections, "imgData(x)"),
    notes = notes
  )
}

# The pixels of a SpatialImage: one held in memory is a raster, one kept as a
# file or a link is read by its own package.
.spatial_image <- function(image) {
  raster <- if (methods::.hasSlot(image, "image")) {
    methods::slot(image, "image")
  } else {
    .require_object_package("SpatialExperiment", class(image)[[1L]])
    getExportedValue("SpatialExperiment", "imgRaster")(image)
  }
  colors <- as.matrix(raster)
  aperm(array(as.raw(grDevices::col2rgb(colors)), c(3L, dim(colors))), c(2L, 3L, 1L))
}

# --- What is written -------------------------------------------------------------

# The values of an image the web app draws: rows x columns, or rows x columns
# x 3; NULL for what is no image. An opacity is not drawn.
.drawn_values <- function(image) {
  shape <- dim(image)
  if (!(is.raw(image) || is.numeric(image)) || !length(shape) %in% 2:3 || any(shape == 0L)) return(NULL)
  if (length(shape) == 3L) {
    colors <- c(1L, 3L, 4L)
    if (!shape[[3L]] %in% colors) {
      if (!shape[[1L]] %in% colors) return(NULL)
      image <- aperm(image, c(2L, 3L, 1L))
    }
    shape <- dim(image)
    if (shape[[3L]] == 1L) shape <- shape[1:2]
    # The colors stand one after another: the first three are the first values.
    if (length(shape) == 3L && shape[[3L]] == 4L) shape[[3L]] <- 3L
  }
  if (identical(dim(image), shape)) image else array(image[seq_len(prod(shape))], shape)
}

# The integers a section's images are drawn black and white at: 0 and 255, or
# where they pass 255 those that cut two of every thousand values at each end of
# the coarsest image of integers, so that no single pixel decides
# (_drawn_range() in cellucid-python).
.drawn_range <- function(images) {
  whole <- Filter(is.integer, images)
  if (length(whole) == 0L) return(c(0, 255))
  coarsest <- whole[[which.min(vapply(whole, function(image) prod(dim(image)[1:2]), numeric(1L)))]]
  ends <- as.double(suppressWarnings(range(coarsest, na.rm = TRUE)))
  if (ends[[2L]] <= 255) return(c(0, 255))
  values <- coarsest[!is.na(coarsest)]
  cut <- length(values) %/% .cut_one_of
  at <- c(cut + 1, length(values) - cut)
  kept <- as.double(sort(values, partial = unique(at))[at])
  # A stain on fewer pixels than are cut is drawn over its whole range, and an image of one value is black.
  if (kept[[1L]] < kept[[2L]]) kept else c(ends[[1L]], max(ends[[2L]], ends[[1L]] + 1))
}

# An image as the web app draws it, in bytes: doubles count from 0 to 1,
# integers from the first of `whole` to the second, raw bytes are themselves.
.drawn_bytes <- function(image, whole) {
  if (is.raw(image)) return(image)
  shape <- dim(image)
  count <- prod(shape)
  drawn <- raw(count)
  ends <- if (is.double(image)) c(0, 1) else whole
  scale <- 255 / (ends[[2L]] - ends[[1L]])
  at_once <- .image_rows_at_once * 1024
  for (first in seq(1, count, by = at_once)) {
    at <- first:min(count, first + at_once - 1)
    values <- as.double(image[at])
    values[is.na(values)] <- 0
    values <- (values - ends[[1L]]) * scale
    drawn[at] <- as.raw(round(pmin(pmax(values, 0), 255)))
  }
  array(drawn, shape)
}

# Each pixel the mean of two by two, a last odd row or column left out.
.halved_image <- function(image) {
  shape <- dim(image)
  colors <- if (length(shape) == 3L) shape[[3L]] else 1L
  dim(image) <- c(shape[1:2], colors)
  rows <- shape[[1L]] %/% 2L
  columns <- seq_len(shape[[2L]] %/% 2L) * 2L
  halved <- array(raw(1L), c(rows, length(columns), colors))
  for (first in seq(1L, rows, by = .image_rows_at_once)) {
    at <- first:min(rows, first + .image_rows_at_once - 1L)
    total <- as.integer(image[2L * at - 1L, columns - 1L, ]) + as.integer(image[2L * at, columns - 1L, ]) +
      as.integer(image[2L * at - 1L, columns, ]) + as.integer(image[2L * at, columns, ])
    halved[at, , ] <- as.raw((total + 2L) %/% 4L)
  }
  if (length(shape) == 2L) dim(halved) <- dim(halved)[1:2]
  halved
}

# Whether a store on any platform holds an element of this name.
.is_element_key <- function(name) {
  !is.null(tryCatch({
    .validate_element_key(name, "A name")
    TRUE
  }, error = function(error) NULL))
}

# Why a part is left out, as its note says it after the parts.
.tissue_left_out <- list(
  "not-an-image" = "no image the viewer places: rows by columns of one, three or four colors, with its scale in scalefactors",
  "no-stored-value" = "no number under a name every store holds",
  "not-a-store-key" = "a store cannot hold an element of this name on every platform",
  "fullres-image" = "the full-resolution image; pass fullres_images = TRUE to write it"
)

# uns['spatial'] as written: a list with the entry `spatial`, or an empty
# one. Of each section its images and its scale factors, nothing else (Space
# Ranger's metadata names files of the machine it ran on). `keys`: the obsm
# arrays written; without one the images lie on (.tissue_keys) nothing would
# draw them, and they are not written. `fullres`: full-resolution images are
# written too.
.written_tissue <- function(component, keys, fullres) {
  if (is.null(component)) return(list())
  label <- component$label
  explicit <- component$explicit
  if (!.is_uns_dict(component$sections) || (explicit && !all(vapply(component$sections, .is_uns_dict, logical(1L))))) {
    .argument_refused(
      "argument-spatial-record",
      label, " must be a named list of sections as Scanpy keeps them in uns['spatial'], ",
      "list(<section> = list(images = list(...), scalefactors = list(...)))."
    )
  }
  left <- lapply(.tissue_left_out, function(why) character())
  leave <- function(reason, element) left[[reason]] <<- c(left[[reason]], element)
  written <- list()
  for (name in names(component$sections)) {
    section <- component$sections[[name]]
    if (!.is_uns_dict(section)) next
    place <- paste0(label, "$", name)
    if (!.is_element_key(name)) {
      leave("not-a-store-key", place)
      next
    }
    kept <- .written_section(section, function(...) if (component$whole) place else paste0(place, ...), fullres, leave)
    if (length(kept) > 0L) written[[name]] <- kept
  }
  if (explicit) {
    for (reason in c("not-a-store-key", "not-an-image", "no-stored-value")) {
      if (length(left[[reason]]) > 0L) {
        .argument_refused("argument-spatial-part", left[[reason]][[1L]], " cannot be written: ", .tissue_left_out[[reason]], ".")
      }
    }
  }
  if (length(written) > 0L && !any(.tissue_keys %in% keys)) {
    what <- "no coordinates to lie under: obsm holds neither 'spatial' nor 'X_spatial'"
    if (explicit) .argument_refused("argument-spatial-without-coordinates", "The images of ", label, " have ", what, ".")
    .say_note(.note("spatial", "image-without-coordinates", label, label, " not written: ", what, "."))
    return(list())
  }
  for (reason in names(left)) {
    parts <- left[[reason]]
    if (length(parts) > 0L) .say_note(.note("spatial", reason, parts, paste(parts, collapse = ", "), " not written: ", .tissue_left_out[[reason]], "."))
  }
  if (length(written) > 0L) list(spatial = written) else list()
}

# What places an image, by the ending of its scale factor (placementOf() in
# assets/js/data/tissue.js): list(ending, value), NULL where nothing does.
.image_placement <- function(name, factors) {
  placed <- factors[[paste0("tissue_", name, "_placement")]]
  if (!is.null(placed)) return(if (all(placed[1:2] > 0)) list("placement", placed))
  scale <- factors[[paste0("tissue_", name, "_scalef")]]
  if (is.null(scale)) scale <- if (identical(name, .full_resolution)) 1 else 0
  if (scale > 0) list("scalef", scale)
}

# One section's images and scale factors as written; each part left out is
# passed to `leave(reason, element)`, named by `place(...)`.
.written_section <- function(section, place, fullres, leave) {
  factors <- list()
  given <- section[["scalefactors"]]
  for (name in if (.is_uns_dict(given)) names(given)) {
    value <- given[[name]]
    wanted <- if (grepl("^tissue_.+_placement$", name)) 4L else 1L
    if (.is_element_key(name) && is.numeric(value) && !is.object(value) && length(value) == wanted && all(is.finite(value))) {
      factors[[name]] <- as.double(value)
    } else {
      leave("no-stored-value", place("$scalefactors$", name))
    }
  }
  held <- section[["images"]]
  held <- if (.is_uns_dict(held)) held else list()
  # Halved copies are made again from their image, or left out with it.
  if (.full_resolution %in% names(held)) {
    copies <- grep(.halved_copy, names(held), value = TRUE)
    held <- held[setdiff(names(held), copies)]
    factors <- factors[!sub("^tissue_(.+)_(scalef|placement)$", "\\1", names(factors)) %in% copies]
  }
  images <- list()
  values <- lapply(held[fullres | names(held) != .full_resolution], .drawn_values)
  whole <- .drawn_range(Filter(Negate(is.null), values))
  for (name in names(held)) {
    is_fullres <- identical(name, .full_resolution)
    if (is_fullres && !fullres) {
      leave("fullres-image", place("$images$", name))
      next
    }
    placed <- .image_placement(name, factors)
    if (is.null(values[[name]]) || is.null(placed) || !.is_element_key(name)) {
      leave("not-an-image", place("$images$", name))
      next
    }
    drawn <- .drawn_bytes(values[[name]], whole)
    images[[name]] <- .uns_image(drawn)
    times <- 1
    while (is_fullres && max(dim(drawn)[1:2]) > .whole_image_side && min(dim(drawn)[1:2]) > 1L) {
      drawn <- .halved_image(drawn)
      times <- times * 2
      images[[paste0(name, "_", times)]] <- .uns_image(drawn)
      # The corner of a halved copy is its image's.
      by <- if (identical(placed[[1L]], "placement")) c(times, times, 1, 1) else times
      factors[[paste0("tissue_", name, "_", times, "_", placed[[1L]])]] <- placed[[2L]] / by
    }
  }
  c(
    if (length(images) > 0L) list(images = images),
    if (length(factors) > 0L) list(scalefactors = lapply(factors, function(value) if (length(value) == 1L) .uns_number(value) else .uns_numbers(value)))
  )
}

# fullres_images = TRUE writes at least one of the images it asks for.
.require_fullres <- function(tissue, asked) {
  held <- any(vapply(tissue$spatial, function(section) .full_resolution %in% names(section$images), logical(1L)))
  if (asked && !held) {
    .argument_refused(
      "argument-fullres-images-none",
      "fullres_images asks for the full-resolution images, and no section holds one: an image named 'fullres' in its images."
    )
  }
  invisible(NULL)
}

# An image of bytes (.drawn_bytes()), in chunks of .image_chunk_side pixels a
# side, each in C (row-major) order and padded with zeros at the edges.
.ad_image <- function(store, path, image) {
  shape <- dim(image)
  colors <- if (length(shape) == 3L) shape[[3L]] else 1L
  sides <- pmin(shape[1:2], .image_chunk_side)
  .zarr_array_metadata(store, path, "|u1", shape, c(sides, shape[-(1:2)]), .encoding("array", "0.2.0"))
  chunk <- function(row, column) {
    force(row)
    force(column)
    function() {
      rows <- (row * sides[[1L]] + 1):min(shape[[1L]], (row + 1) * sides[[1L]])
      columns <- (column * sides[[2L]] + 1):min(shape[[2L]], (column + 1) * sides[[2L]])
      block <- if (length(shape) == 3L) image[rows, columns, , drop = FALSE] else image[rows, columns, drop = FALSE]
      dim(block) <- c(length(rows), length(columns), colors)
      padded <- array(raw(1L), c(colors, rev(sides)))
      padded[, seq_along(columns), seq_along(rows)] <- aperm(block, 3:1)
      as.vector(padded)
    }
  }
  last <- if (length(shape) == 3L) 0L
  for (row in seq_len(ceiling(shape[[1L]] / sides[[1L]])) - 1L) {
    for (column in seq_len(ceiling(shape[[2L]] / sides[[2L]])) - 1L) {
      .zarr_put_chunk(store, path, c(row, column, last), chunk(row, column), "|u1", transform = TRUE)
    }
  }
  invisible(NULL)
}
