# The store cellucid_view() and cellucid_serve() serve from memory holds the
# arrays of the store cellucid_prepare(format = "zarr") writes, key for key
# and value for value: both are made by the one dataset plan (dataset-plan.R),
# the served one making each chunk only when it is asked for and leaving it
# uncompressed (it is read over loopback). Every array is read from both and
# compared -- dtype, shape and values -- by this package's test reader and by
# zarr-python (expect_same_arrays(), helper-objects.R).

store_path <- function(name = "data.zarr") file.path(tempfile("cellucid_served_"), name)

test_that("the served store of explicit inputs holds the prepared store's arrays", {
  skip_if_not_installed("Matrix")
  args <- prepare_fixture(store_path())
  args$latent_key <- "X_pca"
  folder <- suppressMessages(do.call(cellucid_prepare, args))
  given <- args[setdiff(names(args), c("out_path", "format"))]
  store <- suppressMessages(memory_store_of(cellucid:::.dataset_components(NULL, given)))
  expect_same_arrays(folder, store)
})

test_that("a Seurat object's served store holds its prepared store's arrays", {
  skip_without_seurat()
  object <- pbmc_seurat()
  folder <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "pbmc", dataset_name = "PBMC", priority_seed = NULL))
  store <- suppressMessages(memory_store_of(
    cellucid:::.dataset_components(object, list(dataset_id = "pbmc", dataset_name = "PBMC"))
  ))
  expect_same_arrays(folder, store)
})

test_that("a multimodal object's served MuData store holds its prepared store's arrays", {
  skip_without_seurat()
  object <- pbmc_multimodal()
  folder <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "pbmc", dataset_name = "PBMC", priority_seed = NULL))
  store <- suppressMessages(memory_store_of(
    cellucid:::.dataset_components(object, list(dataset_id = "pbmc", dataset_name = "PBMC"))
  ))
  expect_same_arrays(folder, store)
  expect_true("mod/ADT/X/data/0" %in% store$keys)
})

test_that("an object with no embedding is served as it is prepared, of one assay or several", {
  # cellucid_view() and cellucid_serve() show it with nothing drawn.
  skip_without_seurat()
  for (object in list(pbmc_seurat(), pbmc_multimodal())) {
    object@reductions <- list()
    folder <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "bare", dataset_name = "Bare", priority_seed = NULL))
    store <- suppressMessages(memory_store_of(
      cellucid:::.dataset_components(object, list(dataset_id = "bare", dataset_name = "Bare"))
    ))
    expect_same_arrays(folder, store)
    expect_false(any(grepl("^obsm/X_", store$keys)))
  }
})

test_that("a SingleCellExperiment's served store holds its prepared store's arrays", {
  skip_without_sce()
  object <- small_sce()
  folder <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "sce", dataset_name = "SCE", priority_seed = NULL))
  store <- suppressMessages(memory_store_of(
    cellucid:::.dataset_components(object, list(dataset_id = "sce", dataset_name = "SCE"))
  ))
  expect_same_arrays(folder, store)
})

test_that("a viewer is given the counts an object keeps beside its normalized values, from the object's own matrix", {
  # What Scrublet, the QC metrics, a normalization and a comparison of samples start from: layers/counts, as
  # cellucid_prepare(layers = "counts") writes it, without being asked, in every class that keeps counts.
  skip_without_seurat()
  skip_without_sce()
  sce <- small_sce(alt = FALSE)
  objects <- list(seurat = pbmc_seurat(), sce = sce, se = SummarizedExperiment::SummarizedExperiment(as.list(SummarizedExperiment::assays(sce)), colData = SummarizedExperiment::colData(sce)))
  if (seurat_v5()) {
    objects$split <- objects$seurat
    objects$split[["RNA"]] <- suppressMessages(split(objects$split[["RNA"]], f = rep(c("b", "a"), length.out = ncol(objects$split))))
  }
  for (name in names(objects)) {
    folder <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = objects[[name]], layers = "counts", dataset_id = "s", dataset_name = "S"))
    store <- served_store_of(objects[[name]])
    # Until the page reads it, it is laid out nowhere; what it holds is said beside it.
    expect_null(store$later_layouts[[1L]]$layouts, info = name)
    said <- jsonlite::fromJSON(text_of(cellucid:::.store_get(store, "layers/counts/.zattrs")))$cellucid_first_values
    values <- store_array(folder, "layers/counts/data")
    expect_equal(said, list(whole = TRUE, smallest = min(values), largest = max(values), past_one = sum(pmax(values, 1) - 1)), info = name)
    expect_same_arrays(folder, store)
    expect_identical(cellucid:::.native_layout_state(store$later_layouts[[1L]]$layouts, 0L)[[1L]], 2, info = name)
  }
})

test_that("counts that are no layer of the matrix shown, or a matrix of the caller's, are not shown beside it", {
  skip_without_sce()
  sce <- small_sce(alt = FALSE)
  has_counts <- function(store) "layers/counts/.zattrs" %in% store$keys
  # A value no store holds: left out, with why, where the same layer asked for is refused.
  broken <- sce
  SummarizedExperiment::assay(broken, "counts")[1L, 1L] <- Inf
  said <- notes_of(cellucid:::.serve_object(viewer <- new.env(), broken, list(dataset_id = "s", dataset_name = "S"), "s", TRUE, 1e6))
  expect_true("values-not-stored" %in% reasons_of(said$notes))
  expect_false(has_counts(viewer$store))
  expect_argument_refusal(served_store_of(broken, layers = "counts"), "argument-not-finite")
  # The matrix given in the object's place is shown alone; layers named are shown with the counts.
  expect_false(has_counts(served_store_of(sce, gene_expression = Matrix::t(SummarizedExperiment::assay(sce, "counts")))))
  SummarizedExperiment::assay(sce, "half") <- SummarizedExperiment::assay(sce, "counts") / 2
  both <- served_store_of(sce, layers = "half")
  expect_true(has_counts(both))
  # Of values not whole a few cells' are said too: what they are (a log1p, estimated counts) is read off them.
  said <- jsonlite::fromJSON(text_of(cellucid:::.store_get(both, "layers/half/.zattrs")), simplifyVector = FALSE)$cellucid_first_values
  expect_false(said$whole)
  expect_true(length(said$cells) > 0L && all((2 * unlist(said$cells)) %in% as.vector(as.matrix(SummarizedExperiment::assay(sce, "counts")))))
  # Counts alone are X.
  SummarizedExperiment::assay(sce, "logcounts") <- NULL
  expect_false(has_counts(served_store_of(sce)))
  # A Seurat v5 layer names its own genes: those of X are read, in X's order; one that lacks some is no layer of it.
  skip_without_seurat()
  skip_if_not(seurat_v5())
  object <- pbmc_seurat()
  counts <- SeuratObject::LayerData(object, assay = "RNA", layer = "counts")
  genes <- rownames(counts)
  more <- object
  suppressWarnings(SeuratObject::LayerData(more, assay = "RNA", layer = "data") <- SeuratObject::LayerData(object, assay = "RNA", layer = "data")[genes[1:40], ])
  folder <- dump_store(served_store_of(more))
  expect_identical(store_array(folder, "layers/counts/data"), store_array(dump_store(served_store_of(object, gene_identifiers = genes[1:40])), "layers/counts/data"))
  fewer <- object
  suppressWarnings(SeuratObject::LayerData(fewer, assay = "RNA", layer = "counts") <- counts[genes[1:40], ])
  said <- notes_of(cellucid:::.serve_object(viewer <- new.env(), fewer, list(dataset_id = "s", dataset_name = "S"), "s", TRUE, 1e6))
  expect_true("other-cells" %in% reasons_of(said$notes))
  expect_false(has_counts(viewer$store))
})

test_that("an object's genes x cells matrix is stored as the same cells x genes matrix", {
  # The object path never transposes the matrix (the indptr counted from the
  # row indices, the indices and data made block by block); the caller's
  # path takes cells x genes as it is. Both must write the same arrays.
  skip_without_sce()
  object <- small_sce(alt = FALSE)
  from_object <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A", priority_seed = NULL))
  logcounts <- SummarizedExperiment::assay(object, "logcounts")
  explicit <- suppressMessages(cellucid_prepare(
    priority_seed = NULL,
    store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A",
    gene_expression = Matrix::t(logcounts),
    var = as.data.frame(SummarizedExperiment::rowData(object))
  ))
  for (key in c("X/data", "X/indices", "X/indptr", "var/_index", "var/symbol")) {
    expect_identical(store_array(from_object, key), store_array(explicit, key), info = key)
  }
})

test_that("the served store holds what the object held when it was planned", {
  # R copies on change: an object changed after the viewer started is a new
  # object, and the served values -- even of the chunks first made after the
  # change -- stay those of the object as planned.
  skip_without_sce()
  object <- small_sce(alt = FALSE)
  folder <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A", priority_seed = NULL))
  store <- suppressMessages(memory_store_of(
    cellucid:::.dataset_components(object, list(dataset_id = "a", dataset_name = "A"))
  ))
  changed <- SummarizedExperiment::assay(object, "logcounts")
  changed@x[] <- 0
  SummarizedExperiment::assay(object, "logcounts") <- changed
  object$cluster <- NULL
  expect_same_arrays(folder, store)
})

test_that("a served store declares no compressor and no shuffle, and keeps its chunks' values as they are", {
  skip_without_sce()
  object <- small_sce(alt = FALSE)
  store <- suppressMessages(memory_store_of(
    cellucid:::.dataset_components(object, list(dataset_id = "a", dataset_name = "A"))
  ))
  served <- dump_store(store)
  meta <- jsonlite::read_json(file.path(served, "obsm", "X_umap", ".zarray"))
  expect_null(meta$compressor)
  expect_null(meta$filters)
  umap <- SingleCellExperiment::reducedDim(object, "UMAP")
  chunk <- cellucid:::.store_get(store, "obsm/X_umap/0.0")
  expect_identical(length(chunk), as.integer(4L * prod(unlist(meta$chunks))))
  # Row-major float32, the cells' coordinates in order.
  values <- readBin(chunk, "double", n = length(umap), size = 4L, endian = "little")
  expect_equal(values, as.vector(t(umap)), tolerance = 1e-6)
})

# A genes x cells matrix of `n_cells` cells, each holding `per_cell` values
# at genes spread over `n_genes`, every value distinct.
spread_matrix <- function(n_genes, n_cells, per_cell) {
  rows <- unlist(lapply(seq_len(n_cells), function(cell) {
    sort(((cell * 7L + seq_len(per_cell) * 13L) %% n_genes))
  }))
  Matrix::sparseMatrix(
    i = rows, p = seq(0, by = per_cell, length.out = n_cells + 1L), x = seq_along(rows) / 7,
    dims = c(n_genes, n_cells), index1 = FALSE
  )
}

test_that("every gene-major block is the matching slice of the transpose, at any boundary", {
  skip_if_not_installed("Matrix")
  matrix <- spread_matrix(n_genes = 37L, n_cells = 400L, per_cell = 9L)
  # Every gene kept in its order, then some genes kept in another order (the
  # rows of gene_identifiers, read in place): each block is the slice of the
  # transpose of exactly those rows.
  for (kept in list(seq_len(nrow(matrix)), c(30L, 2L, 17L, 3L, 36L, 9L))) {
    map <- rep.int(-1L, nrow(matrix))
    map[kept] <- seq_along(kept) - 1L
    origin <- kept - 1L
    transposed <- Matrix::t(matrix[kept, , drop = FALSE])
    pointers <- cellucid:::.native_row_pointers(matrix@i, map, length(kept))
    expect_identical(pointers, as.numeric(transposed@p))
    n <- length(transposed@x)
    # Boundaries inside genes, on gene starts, the first and last value, empty.
    for (range in list(c(0, n), c(0, 1), c(n - 1, n), c(5, 5), c(17, min(n, 950)), c(pointers[[4]], pointers[[5]]), c(min(101, n), n))) {
      block <- cellucid:::.native_gene_major_block(matrix, map, origin, pointers, range[[1]], range[[2]], 4L, "<f8")
      positions <- seq_len(range[[2]] - range[[1]]) + range[[1]]
      expect_identical(readBin(block[[1]], "integer", n = length(positions), size = 4L, endian = "little"),
                       transposed@i[positions], info = paste(c(length(kept), range), collapse = "-"))
      expect_identical(readBin(block[[2]], "double", n = length(positions), size = 8L, endian = "little"),
                       transposed@x[positions], info = paste(c(length(kept), range), collapse = "-"))
    }
    block <- cellucid:::.native_gene_major_block(matrix, map, origin, pointers, 30, 90, 8L, "<f4")
    expect_identical(decode_chunk(block[[1]], "<i8", 60L), as.numeric(transposed@i[31:90]))
  }
})

test_that("a served store made of many small gene-major blocks, evicted from its cache, holds the prepared arrays", {
  # Over two served chunks of values (2^18 each), so X's data and indices
  # span several chunks; a cache smaller than a block makes every block one
  # chunk, and evicts it.
  skip_if_not_installed("Matrix")
  matrix <- spread_matrix(n_genes = 401L, n_cells = 9000L, per_cell = 240L)
  colnames(matrix) <- paste0("c", seq_len(ncol(matrix)))
  rownames(matrix) <- paste0("g", seq_len(nrow(matrix)))
  components <- list(
    embeddings = list(X_umap = matrix(seq_len(2L * ncol(matrix)) / 3, ncol = 2L, dimnames = list(colnames(matrix), NULL))),
    gene_expression = cellucid:::.feature_major(matrix),
    dataset_id = "blocks", dataset_name = "Blocks"
  )
  plan_components <- cellucid:::.dataset_components(NULL, components)
  folder <- file.path(tempfile("cellucid_blocks_"), "blocks.zarr")
  plan <- suppressMessages(cellucid:::.plan_dataset(plan_components))
  disk <- cellucid:::.store_open(folder, zip = FALSE, zarr_format = 2L)
  plan$write(disk)
  cellucid:::.store_close(disk)
  for (cache_bytes in c(0, 600000, 268435456)) {
    store <- suppressMessages(memory_store_of(plan_components, cache_bytes = cache_bytes))
    expect_same_arrays(folder, store)
    expect_lte(store$cache$used, cache_bytes)
  }
  transposed <- Matrix::t(matrix)
  expect_identical(store_array(folder, "X/indices"), transposed@i)
  expect_equal(store_array(folder, "X/data"), transposed@x, tolerance = 1e-7)
})

test_that("a range of a served chunk is made alone, the same bytes as the chunk's", {
  # An expression matrix's entries come in chunks of .chunk_elements_served
  # (a request over loopback costs more than a small chunk moves); a Range of
  # one -- a gene, a subsample's first entries of a gene -- makes only the
  # values it covers, and the last chunk past the array is its padding.
  skip_if_not_installed("Matrix")
  matrix <- spread_matrix(n_genes = 401L, n_cells = 5000L, per_cell = 240L)
  colnames(matrix) <- paste0("c", seq_len(ncol(matrix)))
  rownames(matrix) <- paste0("g", seq_len(nrow(matrix)))
  components <- cellucid:::.dataset_components(NULL, list(
    embeddings = list(X_umap = matrix(seq_len(2L * ncol(matrix)) / 3, ncol = 2L, dimnames = list(colnames(matrix), NULL))),
    gene_expression = cellucid:::.feature_major(matrix),
    dataset_id = "ranges", dataset_name = "Ranges"
  ))
  store <- suppressMessages(memory_store_of(components, cache_bytes = 268435456))
  served <- cellucid:::.chunk_elements_served
  n_values <- length(matrix@x)
  expect_gt(n_values, served)
  made <- numeric(0)
  slice <- cellucid:::.native_raw_slice
  testthat::local_mocked_bindings(.native_raw_slice = function(bytes, offset, count, total) {
    made <<- c(made, count)
    slice(bytes, offset, count, total)
  }, .package = "cellucid")
  for (part in c("indices", "data")) {
    last <- (n_values - 1) %/% served
    for (chunk in c(0, last)) {
      key <- paste0("X/", part, "/", chunk)
      body <- cellucid:::.store_body(store, key)
      expect_identical(body$size, served * 4)
      whole <- body$read(0, body$size)
      for (range in list(c(6, 401), c(0, 4), c(served * 4 - 5, served * 4), c(4096 * 4 + 3, 9000 * 4 + 1))) {
        made <- numeric(0)
        expect_identical(body$read(range[[1]], range[[2]]), whole[(range[[1]] + 1):range[[2]]], info = key)
        # No more than the values the bytes cover was made.
        expect_lte(max(c(0, made)), (ceiling(range[[2]] / 4) - range[[1]] %/% 4) * 4)
      }
    }
    tail <- cellucid:::.store_get(store, paste0("X/", part, "/", last))
    held <- n_values - last * served
    expect_true(all(tail[(held * 4 + 1):length(tail)] == as.raw(0)))
  }
})

test_that("zarr-python read every pair of stores this file compared", {
  expect_zarr_python_compared()
})
