# The images of tissue sections and the positions they lie under, from a
# Seurat object, a SpatialExperiment or spatial = to the store
# (R/tissue-images.R). test-cross-writer.R holds what is written of an image
# to cellucid-python's; here is where an object keeps them, and what is left
# out and said.

store_path <- function(name = "data.zarr") file.path(tempfile("cellucid_tissue_"), name)

# An image as the store holds it: rows x columns x colors, bytes.
stored_image <- function(store, key) {
  meta <- array_meta(store, key)
  shape <- unlist(meta$shape)
  if (any(shape > 256L & seq_along(shape) < 3L)) stop("stored_image() reads an image of one chunk.")
  bytes <- read_chunk(store, key, meta, integer(length(shape)), prod(unlist(meta$chunks)))
  aperm(array(as.integer(bytes), rev(shape)), rev(seq_along(shape)))
}

# Fractions that are whole bytes, as an image read from a PNG is.
picture <- function(height, width) array(((seq_len(height * width * 3L) * 31L) %% 256L) / 255, c(height, width, 3L))

sections_of <- function(name = "V1", ...) stats::setNames(list(list(
  images = list(hires = picture(9L, 8L), ...),
  scalefactors = list(spot_diameter_fullres = 89.5, tissue_hires_scalef = 0.17)
)), name)

# The web app reads the object saved with saveRDS() as the positions (`key`), images and scale factors
# cellucid_prepare() writes of it, the cells of both in the default priority order.
expect_read_alike_by_the_web_app <- function(object, key = "spatial") {
  store <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "r", dataset_name = "R"))
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path))
  saveRDS(object, path)
  read <- .cellucid_web_read_rds(path, paste0(
    "const put = async key => { const node = opened.root.get(key); const values = await node.read();",
    "  out.push({ key, shape: node.shape, values: typeof values === 'number' ? [values] : Array.from(values, Number) }); };",
    "await put('obsm/", key, "');",
    "const sections = opened.root.get('uns/spatial');",
    "for (const section of sections.keys()) for (const part of sections.get(section).keys())",
    "  for (const name of sections.get(section).get(part).keys()) await put(`uns/spatial/${section}/${part}/${name}`);"
  ))
  keys <- vapply(read, function(entry) entry$key, "")
  held <- list.dirs(file.path(store, "uns/spatial"), recursive = TRUE, full.names = FALSE)
  expect_setequal(setdiff(keys, file.path("obsm", key)), file.path("uns/spatial", grep("^[^/]+/[^/]+/[^/]+$", held, value = TRUE)))
  for (entry in read) {
    values <- if (length(entry$shape) == 3L) stored_image(store, entry$key) else store_array(store, entry$key)
    expect_identical(as.integer(dim(values)), as.integer(unlist(entry$shape)), info = entry$key)
    by_row <- if (is.null(dim(values))) values else aperm(values, rev(seq_along(dim(values))))
    theirs <- vapply(entry$values, function(value) if (is.null(value)) NaN else as.double(value), 0)
    expect_equal(as.double(by_row), theirs, tolerance = 0, info = entry$key)
  }
}

skip_without_visium <- function() {
  skip_without_seurat()
  testthat::skip_if_not_installed("Seurat", "5.1.0")
}

# pbmc_small on a Visium slide: every cell but the first is on `slice1`, the first on `slice2`, whose image is a hires one.
visium_seurat <- function() {
  object <- pbmc_seurat()
  cells <- colnames(object)
  picture_of <- function(at, side, key) {
    centroids <- SeuratObject::CreateCentroids(
      data.frame(x = at * 10, y = at * 10 + 5, cell = cells[at]), nsides = Inf, radius = 40, theta = 0
    )
    fov <- SeuratObject::CreateFOV(list(centroids = centroids), type = "centroids", key = key, assay = "RNA")
    arguments <- list(
      Class = "VisiumV2", image = picture(side, 7L), boundaries = fov@boundaries, assay = "RNA", key = key,
      scale.factors = Seurat::scalefactors(spot = 89.5, fiducial = 144.5, hires = 0.17, lowres = 0.051)
    )
    # From 5.4 on an image says that x is its column; one without the mark holds the row first.
    do.call(methods::new, c(arguments, if ("coords_x_orientation" %in% methods::slotNames(getClass("VisiumV2", where = asNamespace("Seurat")))) {
      list(coords_x_orientation = "horizontal")
    }))
  }
  object@images <- list(slice1 = picture_of(seq_along(cells)[-1L], 12L, "slice1_"), slice2 = picture_of(1L, 601L, "slice2_"))
  object
}

test_that("a Seurat object's images are its sections, and their spots its positions", {
  skip_without_visium()
  object <- visium_seurat()
  said <- notes_of(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "v", dataset_name = "V", priority_seed = NULL))
  store <- said$value
  expect_length(notes_on(said$notes, "spatial"), 0L)
  at <- seq_len(ncol(object)) * 10
  horizontal <- "coords_x_orientation" %in% methods::slotNames(getClass("VisiumV2", where = asNamespace("Seurat")))
  expect_equal(store_array(store, "obsm/spatial"), if (horizontal) cbind(at, at + 5, deparse.level = 0L) else cbind(at + 5, at, deparse.level = 0L))
  expect_identical(stored_image(store, "uns/spatial/slice1/images/lowres"), array(as.integer(round(picture(12L, 7L) * 255)), c(12L, 7L, 3L)))
  # An image longer than Space Ranger's lowres is the hires one.
  expect_identical(list.dirs(file.path(store, "uns/spatial/slice2/images"), full.names = FALSE, recursive = FALSE), "hires")
  factors <- list.dirs(file.path(store, "uns/spatial/slice1/scalefactors"), full.names = FALSE, recursive = FALSE)
  expect_identical(
    vapply(stats::setNames(nm = factors), function(name) store_array(store, file.path("uns/spatial/slice1/scalefactors", name)), 0),
    c(fiducial_diameter_fullres = 144.5, spot_diameter_fullres = 89.5, tissue_hires_scalef = 0.17, tissue_lowres_scalef = 0.051)
  )
  object@images$slice2 <- NULL
  expect_read_alike_by_the_web_app(object)
  # Seurat before 5.1 kept the scale of hires as the spot's width.
  older <- object
  older@images$slice1@scale.factors$spot <- 0.17
  store <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = older, dataset_id = "v", dataset_name = "V"))
  expect_false(dir.exists(file.path(store, "uns/spatial/slice1/scalefactors/spot_diameter_fullres")))
  # Of embeddings given in place of the object's, none is the image's coordinates.
  said <- notes_of(cellucid_prepare(
    store_path(), "zarr", data = object, dataset_id = "v", dataset_name = "V",
    embeddings = list(X_umap = SeuratObject::Embeddings(object, "tsne"))
  ))
  expect_identical(noted(notes_on(said$notes, "spatial")), "image-without-coordinates: images")
  # The viewer opened from R is served the same section.
  served <- suppressMessages(memory_store_of(cellucid:::.dataset_components(object, list(dataset_id = "v", dataset_name = "V"))))
  expect_identical(
    cellucid:::.store_get(served, "uns/spatial/slice1/images/lowres/0.0.0"),
    as.raw(aperm(round(picture(12L, 7L) * 255), 3:1))
  )
})

test_that("positions are X_spatial where one of several assays is named Spatial, as Seurat names a slide's", {
  skip_without_visium()
  object <- visium_seurat()
  object@images$slice2 <- NULL
  # Seurat's own analysis of a slide: the counts in Spatial, normalized beside it.
  object@assays <- list(Spatial = object@assays$RNA, SCT = object@assays$RNA)
  object@active.assay <- "SCT"
  keys <- function(...) list.dirs(file.path(suppressMessages(cellucid_prepare(
    store_path(), "zarr", data = object, dataset_id = "v", dataset_name = "V", ...
  )), "obsm"), full.names = FALSE, recursive = FALSE)
  # A MuData keeps an assay's mask of cells under the assay's name.
  expect_true(all(c("SCT", "Spatial", "X_spatial") %in% keys()))
  expect_false("spatial" %in% keys())
  expect_read_alike_by_the_web_app(object, "X_spatial")
  # The same key where one of the assays is written alone.
  expect_true("X_spatial" %in% keys(modalities = "Spatial"))
  object@assays$SCT <- NULL
  object@active.assay <- "Spatial"
  expect_true("spatial" %in% keys())
})

test_that("a SpatialExperiment's images and positions are read from where the class keeps them", {
  skip_without_sce()
  object <- small_sce(alt = FALSE)
  methods::setClass("TestSpatialImage", representation(image = "ANY"), where = environment())
  colors <- picture(5L, 4L)
  # Its columns name themselves, whatever their order.
  SingleCellExperiment::int_colData(object)$spatialCoords <- cbind(pxl_row_in_fullres = 1:12 * 2, pxl_col_in_fullres = 1:12 * 3)
  images <- S4Vectors::DataFrame(sample_id = c("A", "A"), image_id = c("lowres", "hires"), scaleFactor = c(0.05, 0.17))
  images$data <- list(methods::new("TestSpatialImage", image = grDevices::as.raster(colors)), "no image")
  SingleCellExperiment::int_metadata(object)$imgData <- images
  said <- notes_of(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "s", dataset_name = "S", priority_seed = NULL))
  expect_equal(store_array(said$value, "obsm/spatial"), cbind(1:12 * 3, 1:12 * 2, deparse.level = 0L))
  expect_identical(stored_image(said$value, "uns/spatial/A/images/lowres"), array(as.integer(round(colors * 255)), c(5L, 4L, 3L)))
  expect_identical(store_array(said$value, "uns/spatial/A/scalefactors/tissue_lowres_scalef"), 0.05)
  expect_identical(noted(notes_on(said$notes, "spatial")), "read-failed: imgData(x)$A$hires")
  expect_read_alike_by_the_web_app(object)
})

test_that("what metadata(x) holds of uns['spatial'] is written, and what the viewer cannot place is named", {
  skip_without_sce()
  object <- small_sce(alt = FALSE)
  # zellkonverter's names of an AnnData's obsm['spatial'] and uns['spatial'].
  SingleCellExperiment::reducedDim(object, "spatial") <- matrix(as.double(1:24), 12L, 2L)
  held <- sections_of(unscaled = picture(3L, 3L), fullres = picture(5L, 5L), flat = 1:3, lost = picture(3L, 3L))
  held$V1$scalefactors <- c(held$V1$scalefactors, list(tissue_flat_scalef = 1, slide = "V1", tissue_lost_placement = c(0, 1, 0, 0)))
  held$V1$metadata <- list(source_image_path = "/home/someone/slide.tif")
  held[["a/b"]] <- sections_of()$V1
  object@metadata$spatial <- held
  write <- function(...) notes_of(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "s", dataset_name = "S", ...))
  said <- write()
  expect_identical(list.dirs(file.path(said$value, "uns/spatial"), full.names = FALSE, recursive = FALSE), "V1")
  expect_setequal(list.dirs(file.path(said$value, "uns/spatial/V1"), full.names = FALSE, recursive = FALSE), c("images", "scalefactors"))
  of <- "metadata(x)$spatial$V1"
  expect_identical(noted(notes_on(said$notes, "spatial")), c(
    paste0("not-an-image: ", of, "$images$unscaled, ", of, "$images$flat, ", of, "$images$lost"),
    paste0("no-stored-value: ", of, "$scalefactors$slide"),
    "not-a-store-key: metadata(x)$spatial$a/b",
    paste0("fullres-image: ", of, "$images$fullres")
  ))
  # Asked for, the full-resolution image is written; one small enough to be read whole has no halved copy.
  said <- write(fullres_images = TRUE)
  expect_identical(list.dirs(file.path(said$value, "uns/spatial/V1/images"), full.names = FALSE, recursive = FALSE), c("fullres", "hires"))
  # Images given take the place of the object's, and their notes with them.
  said <- write(spatial = sections_of("mine"))
  expect_identical(list.dirs(file.path(said$value, "uns/spatial"), full.names = FALSE, recursive = FALSE), "mine")
  expect_length(notes_on(said$notes, "spatial"), 0L)
})

test_that("images given are checked", {
  spatial <- list(spatial = matrix(as.double(1:12), 6L, 2L))
  unscaled <- sections_of()
  unscaled$V1$images$other <- picture(3L, 3L)
  unnumbered <- sections_of()
  unnumbered$V1$scalefactors$slide <- "V1"
  for (case in list(
    list(arguments = list(spatial = picture(9L, 8L)), code = "argument-spatial-record"),
    list(arguments = list(spatial = list(V1 = picture(9L, 8L))), code = "argument-spatial-record"),
    list(arguments = list(spatial = unscaled), code = "argument-spatial-part"),
    list(arguments = list(spatial = unnumbered), code = "argument-spatial-part"),
    list(arguments = list(spatial = sections_of("a/b")), code = "argument-spatial-part"),
    list(arguments = list(spatial = sections_of(), embeddings = list(X_umap = spatial$spatial)), code = "argument-spatial-without-coordinates"),
    list(arguments = list(spatial = sections_of(), fullres_images = TRUE), code = "argument-fullres-images-none"),
    list(arguments = list(fullres_images = NA), code = "argument-flag")
  )) {
    arguments <- list(out_path = store_path(), format = "zarr", dataset_id = "t", dataset_name = "T", embeddings = spatial)
    arguments[names(case$arguments)] <- case$arguments
    expect_argument_refusal(do.call(cellucid_prepare, arguments), case$code)
  }
})
