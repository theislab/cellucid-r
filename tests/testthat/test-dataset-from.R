# cellucid_prepare(data = ) reads Seurat (SeuratObject 4 and 5),
# SingleCellExperiment and SummarizedExperiment objects natively, with the
# mapping the web app applies to the same object saved with saveRDS().

store_path <- function(name = "data.zarr") file.path(tempfile("cellucid_object_"), name)

attrs_of <- function(store, key) store_json(store, file.path(key, ".zattrs"))

test_that("a Seurat object is written with its cells, embeddings, assay and graph", {
  skip_without_seurat()
  object <- pbmc_seurat()
  store <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "pbmc", dataset_name = "PBMC", priority_seed = NULL))
  expect_identical(store_array(store, "obs/_index"), colnames(object))
  expect_identical(store_array(store, "var/_index"), rownames(object))
  expect_identical(attrs_of(store, "")$`encoding-type`, "anndata")
  obsm <- list.dirs(file.path(store, "obsm"), full.names = FALSE, recursive = FALSE)
  expect_setequal(obsm, c("X_pca", "X_tsne"))
  tsne <- unname(SeuratObject::Embeddings(object, "tsne"))
  expect_equal(store_array(store, "obsm/X_tsne"), matrix(as_float32(tsne), nrow(tsne)))
  # meta.data columns, and the active identity.
  columns <- unlist(attrs_of(store, "obs")$`column-order`)
  expect_true(all(c("nCount_RNA", "groups", "RNA_snn_res.1", "active_ident") %in% columns))
  # X is the log-normalized data, gene-major CSC; one matrix per modality.
  data <- if (seurat_v5()) SeuratObject::LayerData(object, "data") else SeuratObject::GetAssayData(object, slot = "data")
  expect_equal(store_array(store, "X/indptr"), Matrix::t(data)@p)
  expect_equal(store_array(store, "X/data"), as_float32(Matrix::t(data)@x))
  expect_identical(list.files(file.path(store, "layers")), character(0))
  # var.features become highly_variable.
  expect_identical(
    sum(store_array(store, "var/highly_variable")),
    length(SeuratObject::VariableFeatures(object))
  )
  # The SNN graph, its diagonal removed, as the neighbor graph.
  expect_true(dir.exists(file.path(store, "obsp", "connectivities")))
})

test_that("a Seurat object's own record names it, and arguments override the object", {
  skip_without_seurat()
  object <- pbmc_seurat()
  object@misc$cellucid <- list(
    id = "pbmc-small", name = "PBMC small", citation = list(text = "Satija lab"),
    defaults = list(embedding2d = "X_tsne", latentKey = "X_pca")
  )
  store <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, priority_seed = NULL))
  expect_identical(store_array(store, "uns/cellucid/id"), "pbmc-small")
  expect_identical(store_array(store, "uns/cellucid/name"), "PBMC small")
  expect_identical(store_array(store, "uns/cellucid/citation/text"), "Satija lab")
  expect_identical(store_array(store, "uns/cellucid/defaults/embedding2d"), "X_tsne")
  expect_true(dir.exists(file.path(store, "uns/cellucid/outlierQuantiles")))

  # An argument replaces what the object holds; the launch defaults that
  # name its embeddings go with them.
  object@misc$cellucid$defaults <- NULL
  obs <- data.frame(kind = rep(c("x", "y"), length.out = ncol(object)), row.names = colnames(object))
  store <- suppressMessages(cellucid_prepare(
    priority_seed = NULL,
    store_path(), "zarr", data = object, dataset_name = "Renamed", obs = obs,
    embeddings = list(X_custom = matrix(1, ncol(object), 2, dimnames = list(colnames(object), NULL)))
  ))
  expect_identical(store_array(store, "uns/cellucid/name"), "Renamed")
  expect_identical(unlist(attrs_of(store, "obs")$`column-order`), "kind")
  expect_identical(list.dirs(file.path(store, "obsm"), full.names = FALSE, recursive = FALSE), "X_custom")
})

test_that("an object without an identity says what to add", {
  skip_without_seurat()
  object <- pbmc_seurat()
  expect_error(
    cellucid_prepare(store_path(), "zarr", data = object, priority_seed = NULL),
    "dataset_id and dataset_name are required.*misc\\$cellucid"
  )
})

test_that("the note reasons cellucid_prepare() gives are the shared list of this writer", {
  document <- jsonlite::read_json(system.file("prepare_note_reasons.json", package = "cellucid", mustWork = TRUE))
  expect_identical(document$schema, 1L)
  codes <- vapply(document$reasons, function(reason) reason$code, "")
  expect_false(anyDuplicated(codes) > 0L)
  writers <- lapply(document$reasons, function(reason) unlist(reason$writers))
  expect_true(all(vapply(document$reasons, function(reason) nzchar(reason$means), TRUE)))
  expect_true(all(vapply(writers, function(each) length(each) > 0L && all(each %in% c("python", "r")), TRUE)))
  # Every code cellucid_prepare() can give is listed for it, and none is listed for it that it cannot give.
  expect_setequal(cellucid:::.note_reasons, codes[vapply(writers, function(each) "r" %in% each, TRUE)])
  expect_error(cellucid:::.note(NA_character_, "not-a-reason", character(), "x"), "note_reasons")
})

test_that("the note reasons are cellucid-python's, byte for byte", {
  expect_shared_file("inst/prepare_note_reasons.json", "src/cellucid/prepare_note_reasons.json", repository = "cellucid-python")
})

test_that("an object with no embedding is written with an empty obsm, of one assay or several", {
  # The viewer opens it with nothing drawn and computes an embedding on request.
  no_embedding <- function(...) "no-embedding" %in% reasons_of(notes_of(cellucid_prepare(...))$notes)
  obsm_keys <- function(store) setdiff(list.files(file.path(store, "obsm"), all.files = TRUE, no.. = TRUE), c(".zattrs", ".zgroup"))
  skip_without_seurat()
  object <- pbmc_seurat()
  object@reductions <- list()
  store <- store_path()
  expect_true(no_embedding(store, "zarr", data = object, dataset_id = "a", dataset_name = "A", priority_seed = NULL))
  expect_identical(obsm_keys(store), character())
  expect_identical(store_array(store, "obs/_index"), colnames(object))
  expect_false(dir.exists(file.path(store, "uns", "cellucid", "defaults")))
  several <- pbmc_multimodal()
  several@reductions <- list()
  store <- store_path()
  expect_true(no_embedding(store, "zarr", data = several, dataset_id = "m", dataset_name = "M", priority_seed = NULL))
  # mudata's masks of the measured cells are all the root's obsm holds.
  expect_setequal(obsm_keys(store), c("RNA", "ADT"))
  expect_identical(attrs_of(store, "")$`encoding-type`, "MuData")
  skip_without_sce()
  sce <- small_sce()
  SingleCellExperiment::reducedDims(sce) <- list()
  store <- store_path()
  expect_true(no_embedding(store, "zarr", data = sce, dataset_id = "s", dataset_name = "S", priority_seed = NULL))
  expect_setequal(obsm_keys(store), names(cellucid:::.dataset_from(sce)$modalities))
  # An embedding default names an embedding, and there is none.
  expect_error(
    cellucid_prepare(store_path(), "zarr", data = sce, dataset_id = "s", dataset_name = "S", latent_key = "X_pca", priority_seed = NULL),
    "latent_key names an embedding, and there is none."
  )
})

test_that("an old or foreign object is refused with the line that fixes it", {
  skip_without_seurat()
  object <- pbmc_seurat()
  object@version <- package_version("2.3.4")
  expect_error(
    cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A", priority_seed = NULL),
    "UpdateSeuratObject"
  )
  expect_error(
    cellucid_prepare(store_path(), "zarr", data = list(a = 1), dataset_id = "a", dataset_name = "A", priority_seed = NULL),
    "must be a Seurat, SingleCellExperiment or SummarizedExperiment object; got a list object"
  )
  expect_error(
    cellucid_prepare(store_path(), "zarr", modalities = "RNA", embeddings = list(X_umap = diag(2)), dataset_id = "a", dataset_name = "A", priority_seed = NULL),
    "modalities chooses among the modalities of data"
  )
})

test_that("Seurat v5 split layers are joined, on a copy", {
  skip_without_seurat()
  skip_if(!seurat_v5(), "SeuratObject 5 is not installed (split layers are a v5 feature)")
  object <- pbmc_seurat()
  object[["RNA"]] <- split(object[["RNA"]], f = object$groups)
  expect_true(any(grepl("^counts\\.", SeuratObject::Layers(object[["RNA"]]))))
  store <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A", priority_seed = NULL))
  expect_identical(store_array(store, "obs/_index"), colnames(object))
  joined <- SeuratObject::JoinLayers(object[["RNA"]])
  data <- SeuratObject::LayerData(joined, "data")[, colnames(object)]
  expect_equal(store_array(store, "X/data"), as_float32(Matrix::t(data)@x))
  # The caller's object still has its split layers.
  expect_true(any(grepl("^counts\\.", SeuratObject::Layers(object[["RNA"]]))))
})

test_that("several assays are written as a Cellucid-ready MuData, the active one first", {
  skip_without_seurat()
  object <- pbmc_multimodal()
  # A column <key>_<assay> is that modality's obs['<key>'], as the web app reads the object; Seurat's own counts stay.
  object$score_RNA <- seq_len(ncol(object)) / 10
  store <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A", priority_seed = NULL))
  expect_identical(store_array(store, "mod/RNA/obs/score"), seq_len(ncol(object)) / 10)
  expect_false("score_RNA" %in% unlist(attrs_of(store, "obs")$`column-order`))
  expect_true("nCount_RNA" %in% unlist(attrs_of(store, "obs")$`column-order`))
  root <- attrs_of(store, "")
  expect_identical(root$`encoding-type`, "MuData")
  expect_identical(root$axis, 0L)
  expect_identical(unlist(attrs_of(store, "mod")$`mod-order`), c("RNA", "ADT"))
  expect_identical(store_array(store, "mod/ADT/var/_index"), paste0("prot", 1:5))
  expect_identical(store_array(store, "obsmap/ADT"), as.numeric(seq_len(ncol(object))))
  expect_false(dir.exists(file.path(store, "uns/cellucid/defaults")))

  # modality names the modality the viewer opens with.
  store <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A", modality = "ADT", priority_seed = NULL))
  expect_identical(store_array(store, "uns/cellucid/defaults/modality"), "ADT")
  expect_error(
    cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A", modality = "ATAC", priority_seed = NULL),
    "modality must name one of the modalities: c\\(\"RNA\", \"ADT\"\\)"
  )

  # The genes of one feature space cannot be given for several.
  expect_error(
    cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A", gene_identifiers = "CD3E", priority_seed = NULL),
    "c\\(\"gene_identifiers\"\\) describe the genes of one feature space.*modalities = \"RNA\""
  )

  # modalities chooses and orders; one modality is a plain AnnData.
  store <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A", modalities = "ADT", priority_seed = NULL))
  expect_identical(attrs_of(store, "")$`encoding-type`, "anndata")
  expect_identical(store_array(store, "var/_index"), paste0("prot", 1:5))
  expect_true("score_RNA" %in% unlist(attrs_of(store, "obs")$`column-order`))
  expect_error(
    cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A", modalities = "ATAC", priority_seed = NULL),
    "modalities names c\\(\"ATAC\"\\), which data does not hold"
  )
})

test_that("a modality measured on some cells is placed by obsmap", {
  skip_if_not_installed("Matrix")
  cells <- paste0("c", 1:6)
  rna <- Matrix::Matrix(matrix(1:18, 3, 6, dimnames = list(paste0("g", 1:3), cells)), sparse = TRUE)
  adt <- Matrix::Matrix(matrix(1:4, 2, 2, dimnames = list(c("p1", "p2"), cells[c(2, 5)])), sparse = TRUE)
  components <- list(
    dataset_id = "part", dataset_name = "Partial",
    embeddings = list(X_umap = matrix(seq_len(12), 6, 2, dimnames = list(cells, NULL))),
    modalities = list(
      list(name = "RNA", gene_expression = cellucid:::.feature_major(rna), var = NULL, cells = NULL),
      list(name = "ADT", gene_expression = cellucid:::.feature_major(adt), var = NULL, cells = cells[c(2, 5)])
    ),
    notes = character()
  )
  folder <- store_path()
  plan <- cellucid:::.plan_dataset(components)
  target <- cellucid:::.resolve_output_path(folder, "zarr", FALSE)
  target$zarr_format <- 2L
  cellucid:::.write_output(target, plan$write)
  expect_identical(store_array(folder, "obsmap/ADT"), c(0, 1, 0, 0, 2, 0))
  expect_identical(store_array(folder, "obsm/ADT"), matrix(c(0, 1, 0, 0, 1, 0), ncol = 1L))
  expect_identical(store_array(folder, "obsmap/RNA"), as.numeric(1:6))
  expect_identical(store_array(folder, "mod/ADT/obs/_index"), cells[c(2, 5)])
  expect_identical(store_array(folder, "varmap/ADT"), c(0, 0, 0, 1, 2))
  expect_identical(store_array(folder, "var/_index"), c("g1", "g2", "g3", "p1", "p2"))
})

test_that("a SingleCellExperiment is written with its assays, reducedDims, altExps and colPairs", {
  skip_without_sce()
  object <- small_sce()
  object@metadata$cellucid <- list(id = "sce", name = "SCE")
  store <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, priority_seed = NULL))
  expect_identical(attrs_of(store, "")$`encoding-type`, "MuData")
  expect_identical(unlist(attrs_of(store, "mod")$`mod-order`), c("main", "ADT"))
  # scater's reducedDims UMAP and PCA are X_umap and X_pca; beside them
  # mudata's masks of measured cells, one per modality.
  expect_setequal(list.dirs(file.path(store, "obsm"), full.names = FALSE, recursive = FALSE), c("X_umap", "X_pca", "main", "ADT"))
  expect_identical(store_array(store, "obsm/ADT"), matrix(1, ncol(object), 1L))
  columns <- unlist(attrs_of(store, "obs")$`column-order`)
  # Size factors: colData's sizeFactor where SingleCellExperiment keeps them
  # there, else obs['size_factor'] from int_colData.
  expect_identical(columns[1:3], c("cluster", "depth", "label"))
  factor_column <- intersect(columns, c("sizeFactor", "size_factor"))
  expect_length(factor_column, 1L)
  expect_equal(store_array(store, file.path("obs", factor_column)), SingleCellExperiment::sizeFactors(object))
  # logcounts is X (the other assays are not written); rowData is var.
  logcounts <- SummarizedExperiment::assay(object, "logcounts")
  expect_equal(store_array(store, "mod/main/X/data"), as_float32(Matrix::t(logcounts)@x))
  expect_false(dir.exists(file.path(store, "mod/main/layers/counts")))
  expect_identical(store_array(store, "mod/main/var/symbol"), paste0("S", 1:30))
  expect_true(dir.exists(file.path(store, "obsp/connectivities")))
})

# Scanpy's record of a graph (sc.pp.neighbors(use_rep = "X_pca")), as zellkonverter carries it into metadata(x).
scanpy_record <- function(graph = "connectivities") {
  list(
    connectivities_key = graph, distances_key = "distances",
    params = list(n_neighbors = 15L, method = "umap", random_state = 0L, metric = "minkowski", use_rep = "X_pca",
                  metric_kwds = list(p = 2.5))
  )
}

# uns['neighbors'] of a store, as plain values, its members by name (NULL without one).
stored_record <- function(store) {
  if (!dir.exists(file.path(store, "uns", "neighbors"))) return(NULL)
  is_array <- function(key) {
    file.exists(file.path(store, key, ".zarray")) ||
      (file.exists(file.path(store, key, "zarr.json")) && identical(store_json(store, file.path(key, "zarr.json"))$node_type, "array"))
  }
  read <- function(key) {
    if (is_array(key)) return(store_array(store, key))
    children <- setdiff(list.files(file.path(store, key), all.files = TRUE, no.. = TRUE), c(".zattrs", ".zgroup", "zarr.json"))
    stats::setNames(lapply(children, function(child) read(file.path(key, child))), children)
  }
  by_name(read("uns/neighbors"))
}

# A record with its members by name at every level (a Zarr group lists its members by name).
by_name <- function(record) if (is.list(record)) lapply(record[order(names(record))], by_name) else record

test_that("the graph's own record goes with it as uns['neighbors'], its params as the object holds them", {
  skip_without_sce()
  object <- small_sce(alt = FALSE)
  object@metadata$cellucid <- list(id = "sce", name = "SCE")
  # zellkonverter's names: the graph colPair 'connectivities', its record metadata(x)$neighbors.
  SingleCellExperiment::colPair(object, "connectivities") <- SingleCellExperiment::colPair(object, "snn")
  SingleCellExperiment::colPair(object, "snn") <- NULL
  object@metadata$neighbors <- scanpy_record()
  # A keyed record (sc.pp.neighbors(key_added = "small")) of a graph not written is named, not written.
  object@metadata$small <- list(connectivities_key = "small_connectivities", params = list(n_neighbors = 5L))
  written <- list(connectivities_key = "connectivities", params = scanpy_record()$params)
  said <- notes_of(cellucid_prepare(store_path(), "zarr", data = object, priority_seed = NULL))
  store <- said$value
  expect_equal(stored_record(store), by_name(written))
  expect_false(dir.exists(file.path(store, "uns", "small")))
  expect_identical(noted(notes_on(said$notes, "neighbors")), "record-of-unwritten-graph: metadata(x)$small")
  expect_identical(array_meta(store, "uns/neighbors/params/metric_kwds/p")$dtype, "<f8")
  expect_identical(array_meta(store, "uns/neighbors/params/n_neighbors")$dtype, "<i8")
  # The record of the graph under another key is its record.
  keyed <- object
  keyed@metadata$pca15 <- keyed@metadata$neighbors
  keyed@metadata$neighbors <- NULL
  store <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = keyed, priority_seed = NULL))
  expect_equal(stored_record(store), by_name(written))
  # Without a record none is written: nothing says how the graph was made.
  bare <- object
  bare@metadata$neighbors <- NULL
  expect_null(stored_record(suppressMessages(cellucid_prepare(store_path(), "zarr", data = bare, priority_seed = NULL))))
  # A graph given in place of the object's goes without the object's record, or with its own,
  # and what the object's records are not written is not said: they go with its graph.
  graph <- SingleCellExperiment::colPair(object, "connectivities", asSparse = TRUE)
  said <- notes_of(cellucid_prepare(store_path(), "zarr", data = object, connectivities = graph, priority_seed = NULL))
  expect_null(stored_record(said$value))
  expect_length(notes_on(said$notes, "neighbors"), 0L)
  given <- list(params = list(use_rep = "X_umap", n_neighbors = 3L))
  store <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, connectivities = graph, neighbors = given, priority_seed = NULL))
  expect_equal(stored_record(store), by_name(list(connectivities_key = "connectivities", params = given$params)))
  # What no AnnData stores, and parts of no Scanpy record, are left out and named; given, they are refused.
  odd <- object
  odd@metadata$neighbors$params$seen <- NA
  odd@metadata$neighbors$rp_forest <- list(x = 1)
  said <- notes_of(cellucid_prepare(store_path(), "zarr", data = odd, priority_seed = NULL))
  expect_equal(stored_record(said$value), by_name(written))
  expect_setequal(noted(notes_on(said$notes, "neighbors")), c(
    "record-of-unwritten-graph: metadata(x)$small",
    "no-stored-value: uns['neighbors']$params$seen",
    "not-a-record-part: uns['neighbors']$rp_forest"
  ))
  for (case in list(
    list(arguments = list(neighbors = scanpy_record()), message = "neighbors is the record of how connectivities was made, and no connectivities"),
    list(arguments = list(neighbors = "umap", connectivities = graph), message = "neighbors must be a named list"),
    list(arguments = list(neighbors = list(params = 15L), connectivities = graph), message = "neighbors$params must be a named list"),
    list(arguments = list(neighbors = list(params = list(random_state = NA)), connectivities = graph), message = "neighbors$params$random_state cannot be written"),
    list(arguments = list(neighbors = list(rp_forest = list()), connectivities = graph), message = "neighbors$rp_forest cannot be written")
  )) {
    expect_error(
      do.call(cellucid_prepare, c(list(store_path(), "zarr", dataset_id = "t", dataset_name = "T",
                                       embeddings = list(X_umap = matrix(as.double(seq_len(24)), 12L, 2L))), case$arguments)),
      case$message, fixed = TRUE
    )
  }
})

test_that("a Seurat object's graph keeps the record misc holds of it", {
  skip_without_seurat()
  object <- pbmc_seurat()
  object@misc$neighbors <- scanpy_record("RNA_snn")
  store <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "pbmc", dataset_name = "PBMC", priority_seed = NULL))
  expect_equal(stored_record(store), by_name(list(connectivities_key = "connectivities", params = scanpy_record()$params)))
  # A record of another graph is no record of this one.
  object@misc$neighbors <- scanpy_record()
  said <- notes_of(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "pbmc", dataset_name = "PBMC", priority_seed = NULL))
  expect_null(stored_record(said$value))
  expect_identical(noted(notes_on(said$notes, "neighbors")), "record-of-unwritten-graph: misc$neighbors")
})

test_that("a reducedDim scater names is read as scanpy's key, and written back under scater's name", {
  skip_without_sce()
  expect_shared_file("inst/reduced_dim_names.json", "tests/fixtures/reduced-dim-names.json")
  scater <- unlist(jsonlite::read_json(system.file("reduced_dim_names.json", package = "cellucid"))$names)
  object <- small_sce(alt = FALSE)
  coordinates <- function(columns) matrix(seq_len(ncol(object) * columns) / 7, ncol(object), columns)
  # Every name of the table, a name of no row (its case kept), and a umap after scater's UMAP:
  # read as the same key, the later one is not read, and says so.
  SingleCellExperiment::reducedDims(object) <- c(
    stats::setNames(lapply(seq_along(scater), function(at) coordinates(at + 1L)), unname(scater)),
    list(Diffmap = coordinates(3L), umap = coordinates(5L))
  )
  read <- cellucid:::.dataset_from(object)
  expect_identical(names(read$embeddings), c(names(scater), "X_Diffmap"))
  for (at in seq_along(scater)) {
    expect_equal(unname(read$embeddings[[names(scater)[[at]]]]), coordinates(at + 1L), info = names(scater)[[at]])
  }
  expect_identical(noted(notes_on(read$notes, "embeddings")), "key-read-twice: reducedDims$umap")
  # Both ways: each key is written under the name it is read from.
  expect_identical(vapply(names(read$embeddings), cellucid:::.computed_reduction_name, "", kind = "sce", USE.NAMES = FALSE),
                   c(unname(scater), "Diffmap"))
  # A Seurat object's reductions keep their names.
  expect_identical(cellucid:::.reduction_obsm_keys(c("PCA", "umap"), "seurat"), c("X_PCA", "X_umap"))
})

test_that("a reduction is read as the obsm key the shared cases say, one already named as a key as itself", {
  # The cases the web app's reader runs too (inst/reduced_dim_names.json, from data/anndata/transcode/sce.js).
  cases <- jsonlite::read_json(system.file("reduced_dim_names.json", package = "cellucid"))$keys
  expect_true(any(vapply(cases, function(case) identical(case$name, case$key), logical(1L))))
  for (case in cases) {
    expect_identical(cellucid:::.reduction_obsm_keys(case$name, case$kind), case$key, info = paste(case$kind, case$name))
  }
  skip_without_sce()
  # zellkonverter's names (an AnnData's obsm keys as they are): X_pca and X_umap are themselves, scanvi is X_scanvi,
  # and scater's PCA after X_pca is the same key, not read.
  object <- small_sce(alt = FALSE)
  coordinates <- function(columns) matrix(seq_len(ncol(object) * columns) / 7, ncol(object), columns)
  SingleCellExperiment::reducedDims(object) <- list(X_pca = coordinates(3L), X_umap = coordinates(2L), scanvi = coordinates(4L), PCA = coordinates(5L))
  read <- cellucid:::.dataset_from(object)
  expect_identical(names(read$embeddings), c("X_pca", "X_umap", "X_scanvi"))
  expect_identical(noted(notes_on(read$notes, "embeddings")), "key-read-twice: reducedDims$PCA")
  # Read for a session that names scanvi (the file's key), the reducedDim scanvi is obsm['scanvi'].
  expect_identical(names(cellucid:::.dataset_from(object, c("X_pca", "scanvi"))$embeddings), c("X_pca", "X_umap", "scanvi"))
  expect_identical(cellucid:::.named_reduction_keys(c("X_pca", "scanvi", "X_umap", "spatial", "X_scanvi"), "seurat"), c(spatial = "spatial"))
})

test_that("a reducedDim or reduction with a table's column names is read as a frame, by the shared cases", {
  # The cases the web app's reader runs too (inst/reduced_dim_names.json, from data/anndata/transcode/sce.js).
  cases <- jsonlite::read_json(system.file("reduced_dim_names.json", package = "cellucid"))$positional
  expect_gt(length(cases), 0L)
  for (case in cases) {
    expect_identical(cellucid:::.positional_column_names(unlist(case$columns)), case$positional, info = paste(unlist(case$columns), collapse = ","))
  }
  skip_without_sce()
  object <- small_sce(alt = FALSE)
  fates <- matrix(seq_len(ncol(object) * 2L) / 10, ncol(object), 2L, dimnames = list(NULL, c("Alpha", "Beta")))
  pcs <- matrix(seq_len(ncol(object) * 2L), ncol(object), 2L, dimnames = list(NULL, c("PC1", "PC2")))
  SingleCellExperiment::reducedDims(object) <- list(fates = fates, PCA = pcs)
  read <- cellucid:::.dataset_from(object)
  expect_s3_class(read$embeddings$X_fates, "data.frame")
  expect_identical(names(read$embeddings$X_fates), c("Alpha", "Beta"))
  expect_identical(rownames(read$embeddings$X_fates), colnames(object))
  expect_equal(read$embeddings$X_fates$Beta, unname(fates[, 2L]))
  expect_true(is.matrix(read$embeddings$X_pca))
  # Written as anndata keeps a data frame in obsm: its columns by name, float32, indexed by the cells; PCA an array.
  object@metadata$cellucid <- list(id = "sce", name = "SCE")
  store <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, priority_seed = NULL))
  attrs <- attrs_of(store, "obsm/X_fates")
  expect_identical(attrs$`encoding-type`, "dataframe")
  expect_identical(unlist(attrs$`column-order`), c("Alpha", "Beta"))
  expect_identical(store_array(store, "obsm/X_fates/_index"), colnames(object))
  expect_identical(array_meta(store, "obsm/X_fates/Beta")$dtype, "<f4")
  expect_equal(store_array(store, "obsm/X_fates/Beta"), as_float32(unname(fates[, 2L])))
  expect_identical(attrs_of(store, "obsm/X_pca")$`encoding-type`, "array")
  # A table is never the embedding the file opens on, nor its latent space.
  expect_error(suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, latent_key = "X_fates", priority_seed = NULL)),
               "latent_key must name one of the embeddings", fixed = TRUE)
  # Each column becomes an array of the group: a name no store can hold, or the index's, is refused before a write.
  for (bad in c("a/b", "_index", ".zattrs")) {
    named <- fates
    colnames(named)[[1L]] <- bad
    SingleCellExperiment::reducedDims(object) <- list(fates = named, PCA = pcs)
    path <- store_path()
    expect_error(suppressMessages(cellucid_prepare(path, "zarr", data = object, priority_seed = NULL)), "Embedding 'X_fates' column", fixed = TRUE, info = bad)
    expect_false(file.exists(path), info = bad)
  }
})

test_that("a reduction an apply wrote is read under the key it was written from", {
  skip_without_sce()
  object <- small_sce(alt = FALSE)
  coordinates <- matrix(seq_len(ncol(object) * 2L), ncol(object), 2L)
  SingleCellExperiment::reducedDims(object) <- list(DM_EigenVectors = coordinates, DiffusionMap = coordinates, other = coordinates)
  S4Vectors::metadata(object)$cellucid <- list(
    computed = list(list(id = strrep("a", 64L), method = "palantir", recipe = list(), keys = c("obsm/DM_EigenVectors", "uns/DM_EigenValues")))
  )
  # The record names DM_EigenVectors; scater's DiffusionMap is X_diffmap; any other is X_<name>.
  expect_identical(names(cellucid:::.dataset_from(object)$embeddings), c("DM_EigenVectors", "X_diffmap", "X_other"))
  expect_identical(cellucid:::.recorded_reduction_keys(object, "sce"), c(DM_EigenVectors = "DM_EigenVectors"))
  # Another modality's is written as <name>_<modality> and read by the prefix rule.
  S4Vectors::metadata(object)$cellucid$computed[[1L]]$keys <- "adt:obsm/DM_EigenVectors"
  expect_identical(cellucid:::.recorded_reduction_keys(object, "sce"), character())
})

test_that("a DelayedArray assay is read block by block", {
  skip_without_sce()
  skip_if_not_installed("DelayedArray")
  object <- small_sce(alt = FALSE)
  expected <- SummarizedExperiment::assay(object, "logcounts")
  SummarizedExperiment::assay(object, "logcounts") <- DelayedArray::DelayedArray(expected)
  said <- notes_of(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "d", dataset_name = "D", priority_seed = NULL))
  expect_equal(store_array(said$value, "X/data"), as_float32(Matrix::t(methods::as(expected, "CsparseMatrix"))@x))
  expect_true("read-in-blocks" %in% reasons_of(said$notes))
})

test_that("a SummarizedExperiment is written with or without an embedding, and an old SCE is refused", {
  skip_without_sce()
  object <- small_sce(alt = FALSE)
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = SummarizedExperiment::assay(object, "counts")),
    colData = SummarizedExperiment::colData(object)
  )
  bare <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = se, dataset_id = "a", dataset_name = "A", priority_seed = NULL))
  expect_identical(store_array(bare, "obs/_index"), colnames(se))
  expect_false(any(nzchar(setdiff(list.files(file.path(bare, "obsm")), c(".zattrs", ".zgroup")))))
  umap <- matrix(seq_len(2L * ncol(se)), ncol = 2L, dimnames = list(colnames(se), NULL))
  store <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = se, dataset_id = "a", dataset_name = "A", embeddings = list(X_umap = umap), priority_seed = NULL))
  expect_identical(store_array(store, "obs/_index"), colnames(se))
  object@int_metadata$version <- package_version("1.6.0")
  expect_error(
    cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A", priority_seed = NULL),
    "updateObject"
  )
})

test_that("an object's record names knn and expression as launch defaults, left out as Python leaves them", {
  declared <- cellucid:::.declared_components(
    list(id = "d", name = "D", defaults = list(knn = "connectivities", expression = "X", latentKey = "X_pca", bogus = 1)),
    "misc$cellucid"
  )
  expect_identical(declared$components$latent_key, "X_pca")
  expect_null(declared$components$knn)
  # Only a key that is no launch default is named.
  expect_identical(noted(declared$notes), "not-a-record-part: misc$cellucid$defaults$bogus")
})

test_that("an object's record of the cells' totals over all genes keeps its column named", {
  anndata <- cellucid:::.declared_components(
    list(id = "d", name = "D", totalCounts = list(field = "nCount_RNA", over = "all genes")), "misc$cellucid"
  )
  expect_identical(anndata$components$total_counts, "nCount_RNA")
  stored <- cellucid:::.declared_components(
    list(id = "d", name = "D", totalCounts = list(field = "total_counts", over = "stored genes")), "misc$cellucid"
  )
  expect_null(stored$components$total_counts)
  modalities <- cellucid:::.declared_components(
    list(id = "d", name = "D", totalCounts = list(RNA = list(field = "nCount_RNA", over = "all genes"),
                                                  ADT = list(field = "ADT:total_counts", over = "stored genes"))),
    "misc$cellucid"
  )
  expect_identical(modalities$components$total_counts, c(RNA = "nCount_RNA"))
})

test_that("an object's Scanpy colors go with the columns written", {
  skip_without_seurat()
  object <- pbmc_seurat()
  groups <- sort(unique(as.character(object$groups)))
  object@misc$groups_colors <- c("#aa0000", "#00aa00")[seq_along(groups)]
  object@misc$nCount_RNA_colors <- "#000000"
  object@misc$absent_colors <- "#000000"
  said <- notes_of(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "pbmc", dataset_name = "PBMC", priority_seed = NULL))
  store <- said$value
  expect_identical(store_array(store, "uns/groups_colors"), object@misc$groups_colors)
  expect_false(dir.exists(file.path(store, "uns/nCount_RNA_colors")))
  expect_false(dir.exists(file.path(store, "uns/absent_colors")))
  # Why each is left out, of the columns written: nothing of a column not written.
  expect_identical(noted(notes_on(said$notes, "obs_colors")), "colors-not-categorical: uns['nCount_RNA_colors']")
  # Too few for its categories: left out, saying why.
  object@misc$groups_colors <- "#aa0000"
  said <- notes_of(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "pbmc", dataset_name = "PBMC", priority_seed = NULL))
  expect_false(dir.exists(file.path(said$value, "uns/groups_colors")))
  expect_setequal(noted(notes_on(said$notes, "obs_colors")), c(
    "too-few-colors: uns['groups_colors']", "colors-not-categorical: uns['nCount_RNA_colors']"
  ))
  # obs_colors replaces them.
  store <- suppressMessages(cellucid_prepare(
    store_path(), "zarr", data = object, dataset_id = "pbmc", dataset_name = "PBMC", priority_seed = NULL,
    obs_colors = list(groups = rep("#123456", length(groups)))
  ))
  expect_identical(store_array(store, "uns/groups_colors"), rep("#123456", length(groups)))
})

test_that("a SingleCellExperiment's colors in metadata(x) are written at the MuData root", {
  skip_without_sce()
  object <- small_sce()
  object@metadata$cellucid <- list(id = "sce", name = "SCE")
  object@metadata$cluster_colors <- c("#010101", "#020202", "#030303")
  store <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, priority_seed = NULL))
  expect_identical(store_array(store, "uns/cluster_colors"), c("#010101", "#020202", "#030303"))
  expect_false(dir.exists(file.path(store, "mod/main/uns/cluster_colors")))
  # One feature space in priority order: the rows move, the categories and their colors do not.
  single <- small_sce(alt = FALSE)
  single@metadata$cluster_colors <- c("#010101", "#020202", "#030303")
  one <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = single, dataset_id = "sce", dataset_name = "SCE", priority_seed = 7))
  expect_identical(store_array(one, "obs/cluster/categories"), c("a", "b", "c"))
  expect_identical(store_array(one, "uns/cluster_colors"), c("#010101", "#020202", "#030303"))
  # cellucid_view() and cellucid_serve() serve the same plan, and take obs_colors as prepare does.
  expect_true("obs_colors" %in% cellucid:::.view_plan_arguments)
  served <- suppressMessages(memory_store_of(cellucid:::.dataset_components(
    single, list(dataset_id = "sce", dataset_name = "SCE", obs_colors = list(cluster = c("#0a0a0a", "#0b0b0b", "#0c0c0c")))
  )))
  expect_false(is.null(cellucid:::.store_get(served, "uns/cluster_colors/.zattrs")))
  expect_error(
    cellucid:::.dataset_components(single, list(obs_colors = list(cluster = 1:3))),
    "obs_colors\\$cluster must be a character vector of colors"
  )
})

test_that("the layers, assays and graphs of an object not written are named, counts beside data included, in v3 and v5 assays", {
  skip_without_seurat()
  set.seed(9)
  counts <- Matrix::rsparsematrix(10L, 12L, 0.4, rand.x = function(n) as.double(rpois(n, 3) + 1))
  dimnames(counts) <- list(paste0("g", 1:10), paste0("c", 1:12))
  logged <- counts
  logged@x <- log1p(logged@x)
  scaled <- matrix(rnorm(36L), 3L, 12L, dimnames = list(paste0("g", 1:3), colnames(counts)))
  creators <- list(Assay = SeuratObject::CreateAssayObject)
  if (seurat_v5()) creators$Assay5 <- SeuratObject::CreateAssay5Object
  for (class in names(creators)) {
    object <- suppressWarnings(SeuratObject::CreateSeuratObject(creators[[class]](counts = counts)))
    object <- set_assay_layer(object, "data", logged)
    object <- set_assay_layer(object, "scale.data", scaled)
    object[["umap"]] <- SeuratObject::CreateDimReducObject(
      embeddings = matrix(rnorm(24L), 12L, 2L, dimnames = list(colnames(counts), c("umap_1", "umap_2"))),
      key = "umap_", assay = "RNA"
    )
    components <- cellucid:::.dataset_from(object)
    expect_identical(noted(notes_on(components$notes, "gene_expression")), "one-matrix: assays$RNA$counts, assays$RNA$scale.data", info = class)
  }
  # An experiment's assays but the one written, and its colPairs but the graph written.
  skip_without_sce()
  sce <- small_sce(alt = FALSE)
  SingleCellExperiment::colPair(sce, "distances") <- SingleCellExperiment::colPair(sce, "snn")
  notes <- cellucid:::.dataset_from(sce)$notes
  expect_identical(noted(notes_on(notes, "gene_expression")), "one-matrix: assays$counts")
  expect_identical(noted(notes_on(notes, "connectivities")), "one-graph: colPairs$distances")
})
