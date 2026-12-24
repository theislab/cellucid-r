# The input format registry Cellucid reads by, shared with the web app and
# cellucid-python.
#
# inst/input_formats.json (installed as the package's input_formats.json,
# which cellucid_view() and cellucid_serve() classify paths with) is a
# byte-identical copy of the
# web app's tests/fixtures/input-formats.json (its home, written from
# assets/js/data/input-formats.js) and of cellucid-python's packaged
# input_formats.json; each package's test compares its copy with the web
# repository's file. It names
# every format the viewer opens by its id, the name endings of each layout it
# arrives in, the container signatures and the folder markers. The id is what
# a dataset that states none is named after ("<format>_<name>_<structure>")
# and what a server reports as the store's kind.

registry_path <- function() system.file("input_formats.json", package = "cellucid", mustWork = TRUE)

test_that("the input format registry is the web app's, byte for byte", {
  expect_shared_file("inst/input_formats.json", "tests/fixtures/input-formats.json")
})

test_that("the packaged registry names the formats the viewer opens", {
  registry <- jsonlite::fromJSON(registry_path(), simplifyVector = FALSE)
  expect_identical(registry$schema, 1L)
  ids <- vapply(registry$formats, function(entry) entry$id, character(1))
  expect_true(all(c("h5ad", "zarr", "loom", "tenx-h5", "tenx-outs", "h5mu", "mudata-zarr") %in% ids))
})

test_that("cellucid_prepare() writes the formats and layouts the registry names", {
  registry <- jsonlite::fromJSON(registry_path(), simplifyVector = FALSE)
  zarr <- Filter(function(entry) identical(entry$id, "zarr"), registry$formats)[[1L]]
  # format = "zarr" writes a .zarr folder, format = "zarr.zip" a .zarr.zip file.
  expect_true(".zarr" %in% unlist(zarr$names$folder))
  expect_true(".zarr.zip" %in% unlist(zarr$names$zip))
  markers <- unlist(registry$folderMarkers$zarr)
  expect_true(all(c(".zgroup", "zarr.json") %in% markers))
})

test_that("a path is classified as the registry and the web app classify it", {
  classify <- cellucid:::.classify_path
  folder <- tempfile("cellucid_paths_")
  dir.create(folder)
  hdf5 <- file.path(folder, "data.h5ad")
  writeBin(c(as.raw(c(0x89, 0x48, 0x44, 0x46, 0x0d, 0x0a, 0x1a, 0x0a)), raw(100)), hdf5)
  expect_identical(classify(hdf5)[c("kind", "layout")], list(kind = "h5ad", layout = "file"))
  # Content decides the container, the name the format within it.
  loom <- file.path(folder, "data.loom")
  file.copy(hdf5, loom)
  expect_identical(classify(loom)$kind, "loom")
  # The name decides whether a file is opened at all.
  file.copy(hdf5, file.path(folder, "weird.txt"))
  expect_argument_refusal(classify(file.path(folder, "weird.txt")), "argument-file-format")
  # An HDF5 file that is not whole is refused before it is served, in cellucid-python's words.
  damaged <- function(bytes, name = "bad.h5ad") {
    path <- file.path(folder, name)
    writeBin(bytes, path)
    conditionMessage(expect_argument_refusal(classify(path), "file-hdf5-damaged"))
  }
  expect_identical(damaged(raw(0)), "bad.h5ad cannot be read as AnnData (.h5ad): it is empty (0 bytes). Copy it again, or write it again.")
  expect_match(damaged(charToRaw("<html>not found</html>")), "it is not an HDF5 file", fixed = TRUE)
  signature <- as.raw(c(0x89, 0x48, 0x44, 0x46, 0x0d, 0x0a, 0x1a, 0x0a))
  length_of <- as.raw(c(0x00, 0x00, 0x10, 0x00, 0x00, 0x00, 0x00, 0x00))
  said <- "it is truncated: its superblock says it is 1,048,576 bytes long, but it is "
  first <- c(signature, as.raw(c(0, 0, 0, 0, 0, 8, 8, 0)), raw(8), raw(16), length_of, raw(8))
  expect_match(damaged(first), paste0(said, length(first), " bytes"), fixed = TRUE)
  third <- c(signature, as.raw(c(3, 8, 8, 0)), raw(16), length_of, raw(12))
  expect_match(damaged(c(raw(512), third), "bad.loom"), paste0(said, 512 + length(third), " bytes"), fixed = TRUE)
  # An HDF5 file named .zip is an HDF5 format, not a zipped store.
  zipped <- file.path(folder, "odd.zip")
  file.copy(hdf5, zipped)
  expect_identical(classify(zipped)$layout, "file")
  rds <- file.path(folder, "object.rds")
  saveRDS(list(1), rds)
  expect_identical(classify(rds)[c("kind", "layout")], list(kind = "rds", layout = "file"))
  text <- file.path(folder, "notes.txt")
  writeLines("hello", text)
  # One sentence in the three implementations (the web app's openableNamesText,
  # cellucid-python's openable_files_text()): the ending that stands alone,
  # h5Seurat (refused) left out.
  expected <- "an .h5ad file, a .loom file, an .h5 file, an .h5mu file, an .rds file, an .rda/.robj/.rdata file or a .zarr.zip archive"
  expect_identical(cellucid:::.openable_files_text(), expected)
  expect_match(conditionMessage(expect_argument_refusal(classify(text), "argument-file-format")),
               paste0(" is not a file Cellucid opens (", expected, ")."), fixed = TRUE)
  expect_argument_refusal(classify(file.path(folder, "missing.h5ad")), "argument-file-missing")
  address <- expect_argument_refusal(classify("https://data.example.org/pbmc.h5ad"), "argument-file-missing")
  expect_match(conditionMessage(address), "https://www.cellucid.com/?data=https%3A%2F%2Fdata.example.org%2Fpbmc.h5ad", fixed = TRUE)
  expect_argument_refusal(classify(folder), "argument-folder-format")
  store <- suppressMessages(cellucid_prepare(
    priority_seed = NULL,
    file.path(folder, "s.zarr"), "zarr",
    embeddings = list(X_umap = diag(2)), dataset_id = "s", dataset_name = "S"
  ))
  expect_identical(classify(store)[c("kind", "layout", "zarr_format")], list(kind = "zarr", layout = "folder", zarr_format = 2L))
  zip <- suppressMessages(cellucid_prepare(
    priority_seed = NULL,
    file.path(folder, "s.zarr.zip"), "zarr.zip",
    embeddings = list(X_umap = diag(2)), dataset_id = "s", dataset_name = "S"
  ))
  expect_identical(classify(zip)[c("kind", "layout")], list(kind = "zarr", layout = "zip"))
  # A SpatialData store says so, or keeps its tables beside no obs, var or X; each table is an AnnData.
  slide <- file.path(folder, "slide.zarr")
  dir.create(file.path(slide, "tables"), recursive = TRUE)
  file.copy(store, file.path(slide, "tables"), recursive = TRUE)
  writeLines('{"zarr_format": 2}', file.path(slide, ".zgroup"))
  writeLines('{"zarr_format": 2}', file.path(slide, "tables", ".zgroup"))
  expect_identical(classify(slide)[c("kind", "layout", "zarr_format")], list(kind = "spatialdata", layout = "folder", zarr_format = 2L))
  writeLines('{"spatialdata_attrs": {"version": "0.1"}}', file.path(slide, ".zattrs"))
  unlink(file.path(slide, "tables"), recursive = TRUE)
  expect_identical(classify(slide)$kind, "spatialdata")
})

test_that("a folder of files is classified by what it holds, as the web app and cellucid serve classify it", {
  # The rule by the paths alone (cellucid-python's test_the_folder_rule_is_the_web_apps).
  format_of <- cellucid:::.folder_format_of_paths
  expect_identical(format_of(c("outs/filtered_feature_bc_matrix.h5", "outs/matrix.mtx.gz")), "tenx-outs")
  expect_identical(
    format_of(c("region/cell_feature_matrix.h5", "region/experiment.xenium", "region/cell_feature_matrix/matrix.mtx.gz")),
    "xenium-outs"
  )
  expect_identical(format_of(c("f/GSE158055_covid19_counts.mtx.gz", "f/GSE158055_covid19_features.tsv.gz")), "mtx")
  expect_identical(format_of("f/cells_x_genes.MTX"), "mtx")
  expect_identical(format_of("f/GSE1_gene_count.run_13.TXT"), "mtx")
  expect_identical(format_of(c("up/atlas.zarr/X/0", "up/matrix.mtx")), "zarr")
  expect_null(format_of(c("f/notes.mtx.txt", "f/.mtx")))
  expect_null(format_of(character()))

  classify <- cellucid:::.classify_path
  root <- normalizePath(folder_of(list("analysis/umap/2_components/projection.csv" = "Barcode,UMAP-1,UMAP-2\n",
                                       "filtered_feature_bc_matrix.h5" = "", ".DS_Store" = "", ".hidden/x.csv" = "")), winslash = "/")
  expect_identical(classify(root), list(
    path = root, kind = "tenx-outs", layout = "folder", zarr_format = NULL, ending = "",
    files = c("analysis/umap/2_components/projection.csv", "filtered_feature_bc_matrix.h5")
  ))
  # A folder whose Zarr store is further in is no store itself.
  expect_argument_refusal(classify(folder_of(list("atlas.zarr/.zgroup" = "{}", "atlas.zarr/X" = ""))), "argument-folder-format")
  expect_argument_refusal(classify(folder_of(list())), "argument-folder-format")

  # Only what the folder holds is served: a file linked from elsewhere is said, one linked from inside it is a file of it.
  skip_on_os("windows")
  folder <- folder_of(list("matrix.mtx" = "", "names/barcodes.tsv" = ""))
  file.symlink(file.path(folder, "names", "barcodes.tsv"), file.path(folder, "barcodes.tsv"))
  file.symlink(file.path(folder, "names"), file.path(folder, "again"))
  expect_identical(classify(folder)$files, c("barcodes.tsv", "matrix.mtx", "names/barcodes.tsv"))
  file.symlink(file.path(root, "filtered_feature_bc_matrix.h5"), file.path(folder, "genes.tsv"))
  refusal <- expect_argument_refusal(classify(folder), "argument-folder-link")
  expect_match(conditionMessage(refusal), file.path(root, "filtered_feature_bc_matrix.h5"), fixed = TRUE)
})

test_that("a gzip-compressed copy is refused with how to serve it, as cellucid serve refuses it", {
  # GEO ships many .h5ad files gzipped: the web app reads such a copy whole,
  # but a served file is read in parts, which a gzip stream has none of.
  folder <- tempfile("cellucid_gz_")
  dir.create(folder)
  copy <- file.path(folder, "GSE1_cite.h5ad.gz")
  connection <- gzfile(copy, "wb")
  writeBin(c(as.raw(c(0x89, 0x48, 0x44, 0x46, 0x0d, 0x0a, 0x1a, 0x0a)), raw(64)), connection)
  close(connection)
  expect_argument_refusal(cellucid:::.classify_path(copy), "argument-file-compressed")
  # A format read as one stream names its compressed endings itself.
  rds <- file.path(folder, "object.rds.gz")
  saveRDS(list(1), rds)
  expect_identical(cellucid:::.classify_path(rds)$kind, "rds")
})

test_that("Cellucid's own files are said for what they are, in the registry's words", {
  # The web app and cellucid serve (Python) say the same sentence (cellucidFiles' said).
  registry <- jsonlite::fromJSON(registry_path(), simplifyVector = FALSE)
  expect_identical(vapply(registry$cellucidFiles, function(entry) entry$id, ""), c("library", "session"))
  folder <- tempfile("cellucid_own_")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  for (name in c("annotation.cellucid-session", "LAB.Cellucid-Library")) {
    entry <- cellucid:::.cellucid_file_of_name(name)
    expect_identical(entry$id, if (endsWith(name, "session")) "session" else "library")
    path <- file.path(folder, name)
    writeBin(charToRaw("CELLUCID_SESSION/5\n"), path)
    refusal <- expect_argument_refusal(cellucid:::.classify_path(path), "argument-file-own")
    expect_identical(conditionMessage(refusal), paste0(name, ": ", entry$said))
    expect_argument_refusal(cellucid_serve(path), "argument-file-own")
  }
  expect_null(cellucid:::.cellucid_file_of_name("cells.h5ad"))
})

test_that("an h5Seurat file is refused in the registry's words before it is served", {
  # The web app and cellucid serve (Python) refuse it with the same words:
  # the registry's refusal, which names the conversion route.
  registry <- jsonlite::fromJSON(registry_path(), simplifyVector = FALSE)
  h5seurat <- Filter(function(entry) identical(entry$id, "h5seurat"), registry$formats)[[1L]]
  expect_match(h5seurat$refusal, "SeuratDisk::LoadH5Seurat", fixed = TRUE)
  expect_match(h5seurat$refusal, "saveRDS", fixed = TRUE)
  folder <- tempfile("cellucid_h5seurat_")
  dir.create(folder)
  path <- file.path(folder, "pbmc.h5Seurat")
  writeBin(c(as.raw(c(0x89, 0x48, 0x44, 0x46, 0x0d, 0x0a, 0x1a, 0x0a)), raw(100)), path)
  refusal <- expect_argument_refusal(cellucid:::.classify_path(path), "argument-file-refused")
  expect_identical(conditionMessage(refusal), paste0("pbmc.h5Seurat: ", h5seurat$refusal))
})

test_that("a vlen-utf8 chunk's counts and lengths are checked against its bytes before anything is allocated", {
  # Unchecked, four bytes stating 2^31 - 1 strings would allocate a character
  # vector that long before a string is read.
  le <- function(value) writeBin(as.integer(value), raw(), size = 4L, endian = "little")
  good <- c(le(2L), le(2L), charToRaw("ab"), le(0L))
  expect_identical(cellucid:::.decode_vlen_utf8(good), c("ab", ""))
  expect_argument_refusal(cellucid:::.decode_vlen_utf8(le(.Machine$integer.max)), "zarr-vlen-truncated")
  expect_argument_refusal(cellucid:::.decode_vlen_utf8(c(le(-1L), le(0L))), "zarr-vlen-truncated")
  expect_argument_refusal(cellucid:::.decode_vlen_utf8(raw(2)), "zarr-vlen-truncated")
  expect_argument_refusal(cellucid:::.decode_vlen_utf8(c(le(1L), le(1000L), charToRaw("ab"))), "zarr-vlen-truncated")
  expect_argument_refusal(cellucid:::.decode_vlen_utf8(c(le(1L), le(-5L))), "zarr-vlen-truncated")
  expect_argument_refusal(cellucid:::.decode_vlen_utf8(c(le(2L), le(3L), charToRaw("abc"), raw(2))), "zarr-vlen-truncated")
})
