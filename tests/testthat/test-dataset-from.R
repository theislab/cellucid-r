# cellucid_prepare(data = ) reads Seurat (SeuratObject 4 and 5),
# SingleCellExperiment and SummarizedExperiment objects natively, with the
# mapping the web app applies to the same object saved with saveRDS(). One
# object of each kind, written and read back, is in test-object-kinds.R.

store_path <- function(name = "data.zarr") file.path(tempfile("cellucid_object_"), name)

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
  expect_argument_refusal(
    cellucid_prepare(store_path(), "zarr", data = object, priority_seed = NULL),
    "argument-identity-missing"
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
  # A code of no list is a fault of the package itself, stopped where the note is made.
  expect_match(tryCatch(cellucid:::.note(NA_character_, "not-a-reason", character(), "x"), error = conditionMessage), ".note_reasons", fixed = TRUE)
})

test_that("the note reasons are cellucid-python's, byte for byte", {
  expect_shared_file("inst/prepare_note_reasons.json", "src/cellucid/prepare_note_reasons.json", repository = "cellucid-python")
})

test_that("a reduction that has no cell with a value in every column is left out and named", {
  skip_without_seurat()
  object <- pbmc_seurat()
  cells <- colnames(object)
  # Pseudotimes of subsamples: each column leaves some cells out, and every cell is left out by one.
  runs <- matrix(ifelse((row(diag(length(cells)))[, 1:2] + col(diag(length(cells)))[, 1:2]) %% 2 == 0, NA, 0.5), ncol = 2L, dimnames = list(cells, c("run_1", "run_2")))
  object[["runs"]] <- SeuratObject::CreateDimReducObject(embeddings = runs, key = "run_", assay = SeuratObject::DefaultAssay(object))
  store <- store_path()
  notes <- notes_of(cellucid_prepare(store, "zarr", data = object, dataset_id = "a", dataset_name = "A", priority_seed = NULL))$notes
  expect_true(any(grepl("'runs' has no cell with a value in every column and was not read", vapply(notes, conditionMessage, ""), fixed = TRUE)))
  expect_false("X_runs" %in% list.files(file.path(store, "obsm")))
  expect_true("X_tsne" %in% list.files(file.path(store, "obsm")))
})

test_that("a reduction of some of the cells is written with no position for the others, one that names none is left out", {
  skip_without_seurat()
  object <- pbmc_seurat()
  cells <- colnames(object)
  # Of every third cell, in an order of its own; and one of other cells.
  of <- rev(cells[seq(1L, length(cells), by = 3L)])
  part <- function(names, key) {
    values <- matrix(seq_len(2L * length(names)) / 2, ncol = 2L, dimnames = list(names, paste0(key, "_", 1:2)))
    SeuratObject::CreateDimReducObject(embeddings = values, key = paste0(key, "_"), assay = SeuratObject::DefaultAssay(object))
  }
  object@reductions$part <- part(of, "part")
  object@reductions$others <- part(paste0("x", of), "others")
  store <- store_path()
  notes <- notes_of(cellucid_prepare(store, "zarr", data = object, dataset_id = "a", dataset_name = "A", priority_seed = NULL))$notes
  said <- vapply(notes, conditionMessage, "")
  expect_false(any(grepl("'part'", said, fixed = TRUE)))
  expect_true(any(grepl(paste0("'others' has ", length(of), " rows for ", length(cells), " cells and names none of them, and was not read"), said, fixed = TRUE)))
  expect_false("X_others" %in% list.files(file.path(store, "obsm")))
  written <- store_array(store, "obsm/X_part")
  expect_identical(dim(written), c(length(cells), 2L))
  placed <- match(of, store_array(store, "obs/_index"))
  expect_equal(written[placed, ], unname(SeuratObject::Embeddings(object@reductions$part)))
  expect_true(all(is.nan(written[-placed, ])))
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
  expect_argument_refusal(
    cellucid_prepare(store_path(), "zarr", data = sce, dataset_id = "s", dataset_name = "S", latent_key = "X_pca", priority_seed = NULL),
    "argument-embedding-none"
  )
})

test_that("an old or foreign object is refused with the line that fixes it", {
  skip_without_seurat()
  object <- pbmc_seurat()
  object@version <- package_version("2.3.4")
  expect_argument_refusal(
    cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A", priority_seed = NULL),
    "argument-data-version"
  )
  expect_argument_refusal(
    cellucid_prepare(store_path(), "zarr", data = list(a = object, b = object), dataset_id = "a", dataset_name = "A", priority_seed = NULL),
    "argument-data-type"
  )
  expect_argument_refusal(
    cellucid_prepare(store_path(), "zarr", modalities = "RNA", embeddings = list(X_umap = diag(2)), dataset_id = "a", dataset_name = "A", priority_seed = NULL),
    "argument-modalities-without-data"
  )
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
  expect_argument_refusal(
    cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A", modality = "ATAC", priority_seed = NULL),
    "argument-modality-unknown"
  )

  # The genes of one feature space cannot be given for several.
  expect_argument_refusal(
    cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A", gene_identifiers = "CD3E", priority_seed = NULL),
    "argument-genes-several-modalities"
  )

  # modalities chooses and orders; one modality is a plain AnnData, which
  # keeps every cell column, the assay's own among them, under its name in the
  # object, and its colors.
  object$score <- 0
  object$score_ADT <- factor(rep(c("low", "high"), length.out = ncol(object)), levels = c("low", "high"))
  object@misc$score_ADT_colors <- c("#0000aa", "#aa0000")
  store <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A", modalities = "ADT", priority_seed = NULL))
  expect_true(all(c(names(object@meta.data), "active_ident") %in% unlist(attrs_of(store, "obs")$`column-order`)))
  expect_identical(store_array(store, "obs/score_ADT/categories"), c("low", "high"))
  expect_identical(store_array(store, "uns/score_ADT_colors"), c("#0000aa", "#aa0000"))
  expect_identical(attrs_of(store, "")$`encoding-type`, "anndata")
  expect_identical(store_array(store, "var/_index"), paste0("prot", 1:5))
  expect_argument_refusal(
    cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A", modalities = "ATAC", priority_seed = NULL),
    "argument-modality-unknown"
  )
})

test_that("a Seurat object is every cell of its table by the cells' own names, as the web app reads it", {
  skip_without_seurat()
  object <- pbmc_seurat()
  cells <- colnames(object)
  assay_of <- function(cells) {
    SeuratObject::CreateAssayObject(counts = Matrix::Matrix(
      matrix(rpois(3L * length(cells), 3), nrow = 3L, dimnames = list(paste0("part", 1:3), cells)), sparse = TRUE
    ))
  }
  # A sketch: an assay of a part of the cells, made the active one.
  sketch <- object
  sketch@assays$sketch <- assay_of(cells[c(3L, 1L, 7L)])
  sketch@active.assay <- "sketch"
  # A cell table written over with other row names, in the cells' order.
  numbered <- object
  rownames(numbered@meta.data) <- seq(1L, by = 3L, length.out = length(cells))
  named <- object
  rownames(named@meta.data) <- paste0("sample", seq_along(cells))
  for (read in list(sketch, numbered, named)) {
    store <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = read, dataset_id = "s", dataset_name = "S", priority_seed = NULL))
    expect_identical(store_array(store, "obs/_index"), cells)
    expect_equal(store_array(store, "obs/nCount_RNA"), as.double(object$nCount_RNA), ignore_attr = TRUE)
    expect_equal(store_array(store, "obs/active_ident/codes"), as.integer(SeuratObject::Idents(object)) - 1L, ignore_attr = TRUE)
    expect_equal(store_array(store, "obsm/X_tsne"), matrix(as_float32(SeuratObject::Embeddings(object, "tsne")), length(cells)))
    path <- tempfile(fileext = ".rds")
    saveRDS(read, path)
    web <- .cellucid_web_read_rds(path, "for (const key of ['obs/_index', 'obs/nCount_RNA']) out.push(Array.from(await opened.root.get(key).read()));")
    unlink(path)
    # The web app keeps a file's cells in an order of its own.
    expect_mapequal(stats::setNames(web[[2L]], unlist(web[[1L]])), as.list(stats::setNames(as.double(object$nCount_RNA), cells)))
  }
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

test_that("what Seurat computed on a sketch is written in its modality, on its cells; what it computed on every cell is the dataset's", {
  skip_if(!seurat_v5(), "SeuratObject 5 is not installed (an assay of a part of the cells, an Assay5)")
  object <- pbmc_seurat()
  cells <- colnames(object)
  sketched <- cells[seq(80L, 2L, by = -2L)]
  counts <- SeuratObject::LayerData(object[["RNA"]], "counts")[, sketched]
  object[["sketch"]] <- SeuratObject::CreateAssay5Object(counts = counts)
  # SketchData() leaves its assay the default one; ProjectData() adds the reductions of every cell.
  SeuratObject::DefaultAssay(object) <- "sketch"
  reduction <- function(names, assay, key) {
    values <- cbind(match(names, cells), -match(names, cells))
    dimnames(values) <- list(names, paste0(key, 1:2))
    suppressWarnings(SeuratObject::CreateDimReducObject(embeddings = values, key = key, assay = assay))
  }
  object[["umap"]] <- reduction(sketched, "sketch", "umap_")
  object[["full.umap"]] <- reduction(cells, "RNA", "fullumap_")
  ring <- Matrix::sparseMatrix(i = 1:40, j = c(2:40, 1L), x = 1:40 / 40, dims = c(40L, 40L), dimnames = rep(list(intersect(cells, sketched)), 2L))
  graph <- SeuratObject::as.Graph(ring + Matrix::t(ring))
  SeuratObject::DefaultAssay(graph) <- "sketch"
  object[["sketch_snn"]] <- graph

  for (seed in list(NULL, 0L)) {
    said <- notes_of(cellucid_prepare(
      store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A", priority_seed = seed,
      embedding_defaults = c("2d" = "sketch:X_umap"), latent_key = "sketch:X_umap", centroid_min_points = 2L
    ))
    store <- said$value
    expect_false(any(c("other-cells", "no-embedding") %in% reasons_of(said$notes)))
    named <- store_array(store, "obs/_index")
    own <- store_array(store, "mod/sketch/obs/_index")
    expect_setequal(own, sketched)
    expect_identical(store_array(store, "mod/sketch/obsm/X_umap"), cbind(match(own, cells), -match(own, cells)) + 0)
    expect_identical(store_array(store, "obsm/X_full.umap"), cbind(match(named, cells), -match(named, cells)) + 0)
    expect_false(dir.exists(file.path(store, "obsm/X_umap")))

    part <- function(name) store_array(store, paste0("mod/sketch/obsp/connectivities/", name))
    written <- Matrix::sparseMatrix(j = part("indices") + 1, p = part("indptr"), x = part("data"), dims = c(40L, 40L), dimnames = list(own, own))
    expect_equal(as.matrix(written)[sketched, sketched], as.matrix(graph)[sketched, sketched], tolerance = 1e-7)

    expect_identical(store_array(store, "uns/cellucid/defaults/embedding2d"), "sketch:X_umap")
    quantiles <- store_array(store, "uns/cellucid/outlierQuantiles/fields/groups")
    expect_identical(is.finite(quantiles), named %in% sketched)
  }

  # The sketch alone is one feature space of a part of the cells, which an AnnData has no place for.
  expect_argument_refusal(
    cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A", modalities = "sketch"),
    "argument-modality-cells"
  )
})

test_that("a column whose name another has is refused, in any table of an object", {
  skip_without_sce()
  for (table in c("colData", "rowData")) {
    object <- golden_sce()
    object@metadata$cellucid <- list(id = "twice", name = "Twice")
    # What cbind(colData(sce), more) leaves.
    slot <- get(table, asNamespace("SummarizedExperiment"))
    assign_to <- get(paste0(table, "<-"), asNamespace("SummarizedExperiment"))
    more <- S4Vectors::DataFrame(x = seq_len(nrow(slot(object))))
    object <- assign_to(object, value = cbind(slot(object), more, more))
    expect_argument_refusal(cellucid_prepare(store_path(), "zarr", data = object), "argument-key-twice", info = table)
  }
  skip_without_seurat()
  object <- pbmc_seurat()
  object@meta.data <- cbind(object@meta.data, x = 1, x = 2)
  expect_argument_refusal(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "s", dataset_name = "S"), "argument-key-twice")
  # A modality's own columns, which are named without the modality there.
  cases <- list(
    `argument-key-twice` = list(x_ADT = 1, x_ADT = 2), `argument-key-case` = list(x_ADT = 1, X_ADT = 2),
    `argument-key-path` = list(`a/b_ADT` = 1), `argument-column-infinite` = list(x_ADT = Inf)
  )
  for (code in names(cases)) {
    object <- pbmc_multimodal()
    object@meta.data <- do.call(cbind, c(list(object@meta.data), cases[[code]]))
    refusal <- expect_argument_refusal(
      suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "s", dataset_name = "S")), code, info = code
    )
    expect_match(conditionMessage(refusal), "Modality 'ADT' obs column", fixed = TRUE)
    # The line that renames them names them as the object does.
    line <- regmatches(conditionMessage(refusal), regexpr("names\\(data@meta[.]data\\).*(?=[.]$)", conditionMessage(refusal), perl = TRUE))
    if (!code %in% c("argument-key-case", "argument-key-path")) {
      expect_length(line, 0L)
      next
    }
    data <- object
    eval(parse(text = line))
    expect_no_error(suppressMessages(cellucid_prepare(store_path(), "zarr", data = data, dataset_id = "s", dataset_name = "S")))
  }
})

test_that("a SingleCellExperiment that names a gene twice is written with the names made unique, as an AnnData's are", {
  skip_without_sce()
  object <- golden_sce()
  object@metadata$cellucid <- list(id = "twice", name = "Twice")
  genes <- rownames(object)
  # 10x symbols name some genes twice (rownames(sce) <- rowData(sce)$Symbol), which Bioconductor allows.
  rownames(object)[[2L]] <- genes[[1L]]
  expect_message(
    store <- cellucid_prepare(store_path(), "zarr", data = object, priority_seed = NULL),
    paste0("Gene names: 1 duplicate name was made unique, e.g. '", genes[[1L]], "' \u2192 '", genes[[1L]], "-1'."), fixed = TRUE
  )
  expect_identical(store_array(store, "var/_index"), c(genes[[1L]], paste0(genes[[1L]], "-1"), genes[-(1:2)]))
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
    list(arguments = list(neighbors = scanpy_record()), code = "argument-neighbors-without-graph"),
    list(arguments = list(neighbors = "umap", connectivities = graph), code = "argument-neighbors-record"),
    list(arguments = list(neighbors = list(params = 15L), connectivities = graph), code = "argument-neighbors-params"),
    list(arguments = list(neighbors = list(params = list(random_state = NA)), connectivities = graph), code = "argument-neighbors-unwritten"),
    list(arguments = list(neighbors = list(rp_forest = list()), connectivities = graph), code = "argument-neighbors-unwritten")
  )) {
    expect_argument_refusal(
      do.call(cellucid_prepare, c(list(store_path(), "zarr", dataset_id = "t", dataset_name = "T",
                                       embeddings = list(X_umap = matrix(as.double(seq_len(24)), 12L, 2L))), case$arguments)),
      case$code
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
  # A Seurat object's reductions of those names are the same keys, but where a session names the key in capitals.
  skip_without_seurat()
  seurat <- pbmc_seurat()
  seurat@reductions <- stats::setNames(seurat@reductions[c("pca", "tsne")], c("PCA", "TSNE"))
  expect_identical(names(cellucid:::.dataset_from(seurat)$embeddings), c("X_pca", "X_tsne"))
  expect_identical(names(cellucid:::.dataset_from(seurat, "X_TSNE")$embeddings), c("X_pca", "X_TSNE"))
})

test_that("a reduction is read as the obsm key the shared cases say, one already named as a key as itself", {
  # The cases the web app's reader runs too (inst/reduced_dim_names.json, from data/anndata/transcode/sce.js).
  cases <- jsonlite::read_json(system.file("reduced_dim_names.json", package = "cellucid"))$keys
  expect_true(any(vapply(cases, function(case) identical(case$name, case$key), logical(1L))))
  for (case in cases) {
    expect_identical(cellucid:::.reduction_obsm_keys(case$name), case$key, info = case$name)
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
  expect_argument_refusal(suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, latent_key = "X_fates", priority_seed = NULL)), "argument-latent-key")
  # Each column becomes an array of the group: a name no store can hold, or the index's, is refused before a write.
  for (bad in c("a/b", "_index", ".zattrs")) {
    named <- fates
    colnames(named)[[1L]] <- bad
    SingleCellExperiment::reducedDims(object) <- list(fates = named, PCA = pcs)
    path <- store_path()
    expect_argument_refusal(suppressMessages(cellucid_prepare(path, "zarr", data = object, priority_seed = NULL)),
                            if (bad == "_index") "argument-frame-index-column" else "argument-key-path", info = bad)
    expect_false(file.exists(path), info = bad)
  }
})

test_that("a reduction an apply wrote is read under the key it was written from", {
  skip_without_sce()
  object <- small_sce(alt = FALSE)
  coordinates <- matrix(seq_len(ncol(object) * 2L), ncol(object), 2L)
  SingleCellExperiment::reducedDims(object) <- list(DM_EigenVectors = coordinates, DiffusionMap = coordinates, other = coordinates)
  S4Vectors::metadata(object)$cellucid <- list(
    computed = list(list(id = strrep("a", 64L), code = "", method = "palantir", recipe = list(), keys = c("obsm/DM_EigenVectors", "uns/DM_EigenValues"), tables = character(), follows = list()))
  )
  # The record names DM_EigenVectors; scater's DiffusionMap is X_diffmap; any other is X_<name>.
  expect_identical(names(cellucid:::.dataset_from(object)$embeddings), c("DM_EigenVectors", "X_diffmap", "X_other"))
  expect_identical(cellucid:::.recorded_reduction_keys(object, "sce"), c(DM_EigenVectors = "DM_EigenVectors"))
  # Another modality's is written as <name>_<modality> and read by the prefix rule.
  S4Vectors::metadata(object)$cellucid$computed[[1L]]$keys <- "adt:obsm/DM_EigenVectors"
  expect_identical(cellucid:::.recorded_reduction_keys(object, "sce"), character())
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

test_that("an object's record goes with the assays written, by the names of the file", {
  skip_without_seurat()
  object <- pbmc_multimodal()
  object$leiden_ADT <- factor(rep(c("0", "1"), length.out = ncol(object)))
  for (assay in c("RNA", "ADT")) {
    edge <- if (assay == "ADT") 3L else 2L
    graph <- Matrix::sparseMatrix(i = c(1L, edge), j = c(edge, 1L), x = 1, dims = rep(ncol(object), 2L), dimnames = rep(list(colnames(object)), 2L))
    object@graphs[[paste0(assay, "_snn")]] <- SeuratObject::as.Graph(graph)
  }
  object@misc$cellucid <- list(
    id = "both", name = "Both", totalCounts = list(ADT = list(field = "nCount_ADT", over = "all genes")),
    defaults = list(modality = "RNA", latentKey = "X_pca", embedding2d = "X_gone", obsKeys = c("groups", "leiden_ADT"), vectorFieldDefault = "gone")
  )
  written <- function(...) notes_of(cellucid_prepare(store_path(), "zarr", data = object, ..., priority_seed = NULL))
  default <- function(store, key) unlist(store_array(store, paste0("uns/cellucid/defaults/", key)))
  left <- function(said) vapply(Filter(function(note) identical(note$reason, "not-in-the-file"), said$notes), function(note) note$text, "")
  gone <- paste0(
    "misc$cellucid: ", c("embedding2d", "vectorFieldDefault"),
    " left out, it names what the file does not hold: '", c("X_gone", "gone"), "'."
  )

  several <- written()
  expect_identical(default(several$value, "modality"), "RNA")
  expect_identical(default(several$value, "obsKeys"), c("groups", "ADT:leiden"))
  expect_identical(store_array(several$value, "uns/cellucid/totalCounts/ADT/over"), "all genes")
  expect_identical(left(several), gone)

  # One assay is an AnnData: no modality to open on, one column of totals, the object's own names, its own graph.
  one <- written(modalities = "ADT")
  expect_identical(store_array(one$value, "uns/cellucid/id"), "both")
  expect_false(dir.exists(file.path(one$value, "uns/cellucid/defaults/modality")))
  expect_identical(default(one$value, "latentKey"), "X_pca")
  expect_identical(default(one$value, "obsKeys"), c("groups", "leiden_ADT"))
  expect_identical(store_array(one$value, "uns/cellucid/totalCounts/field"), "nCount_ADT")
  expect_identical(left(one), gone)
  expect_identical(store_array(one$value, "obsp/connectivities/indices"), c(2L, 0L))

  # What the caller names is refused where the file does not hold it.
  expect_argument_refusal(written(modalities = "ADT", latent_key = "X_gone"), "argument-latent-key")

  # The web app names the assay's column as it shows it.
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(object, path)
  web <- .cellucid_web_read_rds(path, "out.push(Array.from(await opened.root.get('uns/cellucid/defaults/obsKeys').read()));")
  expect_identical(unlist(web), c("groups", "ADT:leiden"))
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

test_that("the totals an object's record names go where the matrix written does not bear them out", {
  skip_without_sce()
  counts <- matrix(as.numeric(seq_len(300) %% 7), 5, 60, dimnames = list(paste0("g", 1:5), paste0("c", 1:60)))
  made <- function(assays, more = 3) {
    object <- SingleCellExperiment::SingleCellExperiment(assays, colData = S4Vectors::DataFrame(all_genes = colSums(counts) + more))
    SingleCellExperiment::reducedDim(object, "UMAP") <- t(counts[1:2, ])
    S4Vectors::metadata(object)$cellucid <- list(id = "d", name = "D", totalCounts = list(field = "all_genes", over = "all genes"))
    object
  }
  field <- function(store, key = "field") {
    place <- paste0("uns/cellucid/totalCounts/", key)
    if (dir.exists(file.path(store, place))) store_array(store, place)
  }
  written <- function(object, ...) notes_of(cellucid_prepare(store_path(), "zarr", data = object, ...))
  left <- function(said) noted(notes_on(said$notes, "total_counts"))

  whole <- written(made(list(counts = counts)))
  expect_identical(field(whole$value), "all_genes")
  expect_length(left(whole), 0L)
  # Normalized since: logcounts is written, which holds no counts.
  since <- made(list(counts = counts, logcounts = log1p(counts / 3)))
  said <- written(since)
  expect_null(field(said$value))
  expect_identical(left(said), "totals-of-other-values: metadata(x)$cellucid$totalCounts")
  expect_argument_refusal(written(since, total_counts = "all_genes"), "argument-total-counts-not-counts")
  expect_argument_refusal(written(since, total_counts_over = "source panel"), "argument-total-counts-not-counts")
  expect_identical(field(written(since, gene_expression = t(counts))$value), "all_genes")
  # A column that no longer fits the counts: the genes' own totals.
  said <- written(made(list(counts = counts), more = -3))
  expect_identical(field(said$value, "over"), "stored genes")
  expect_identical(left(said), "totals-of-other-values: metadata(x)$cellucid$totalCounts")

  # Of several experiments, the one normalized since.
  both <- since
  SingleCellExperiment::altExp(both, "ADT") <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
  SingleCellExperiment::mainExpName(both) <- "RNA"
  entry <- list(field = "all_genes", over = "all genes")
  S4Vectors::metadata(both)$cellucid$totalCounts <- list(RNA = entry, ADT = entry)
  said <- written(both)
  expect_null(field(said$value, "RNA/field"))
  expect_identical(field(said$value, "ADT/field"), "all_genes")
  expect_identical(left(said), "totals-of-other-values: metadata(x)$cellucid$totalCounts$RNA")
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
  # A modality's own column (<key>_<modality>) has its colors in the modality, under the name the viewer shows it by.
  SummarizedExperiment::colData(object)$state_main <- factor(rep_len(c("off", "on"), ncol(object)))
  object@metadata$state_main_colors <- c("#040404", "#050505")
  own <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, priority_seed = NULL))
  expect_identical(store_array(own, "mod/main/uns/state_colors"), c("#040404", "#050505"))
  expect_identical(list.dirs(file.path(own, "uns"), full.names = FALSE, recursive = FALSE), list.dirs(file.path(store, "uns"), full.names = FALSE, recursive = FALSE))
  given <- list(`main:state` = c("#060606", "#070707"))
  own <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, priority_seed = NULL, obs_colors = given))
  expect_identical(store_array(own, "mod/main/uns/state_colors"), given[[1L]])
  expect_argument_refusal(
    suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, obs_colors = list(state_main = given[[1L]]))),
    "argument-obs-colors-column"
  )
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
  expect_argument_refusal(
    cellucid:::.dataset_components(single, list(obs_colors = list(cluster = 1:3))),
    "argument-obs-colors-list"
  )
})

test_that("the layers, assays and graphs of an object not written are named, counts beside data included, in v3, v5 and split v5 assays", {
  skip_without_seurat()
  set.seed(9)
  counts <- Matrix::rsparsematrix(10L, 12L, 0.4, rand.x = function(n) as.double(rpois(n, 3) + 1))
  dimnames(counts) <- list(paste0("g", 1:10), paste0("c", 1:12))
  logged <- counts
  logged@x <- log1p(logged@x)
  scaled <- matrix(rnorm(36L), 3L, 12L, dimnames = list(paste0("g", 1:3), colnames(counts)))
  creators <- list(Assay = SeuratObject::CreateAssayObject)
  if (seurat_v5()) creators$split <- creators$Assay5 <- SeuratObject::CreateAssay5Object
  for (class in names(creators)) {
    object <- suppressWarnings(SeuratObject::CreateSeuratObject(creators[[class]](counts = counts)))
    object <- set_assay_layer(object, "data", logged)
    object <- set_assay_layer(object, "scale.data", scaled)
    object[["umap"]] <- SeuratObject::CreateDimReducObject(
      embeddings = matrix(rnorm(24L), 12L, 2L, dimnames = list(colnames(counts), c("umap_1", "umap_2"))),
      key = "umap_", assay = "RNA"
    )
    if (class == "split") object[["RNA"]] <- split(object[["RNA"]], f = rep(c("b", "a", "b"), 4L))
    components <- cellucid:::.dataset_from(object)
    expect_identical(noted(notes_on(components$notes, "gene_expression")), "one-matrix: assays$RNA$counts, assays$RNA$scale.data", info = class)
    # The note's own words write the counts.
    given <- function(notes, data, place) {
      said <- sub(paste0(".*", place, ": ([^;]*?)(;.*|\\)\\.)$"), "list(\\1)", notes_on(notes, "gene_expression")[[1L]]$text, perl = TRUE)
      eval(parse(text = said), list(data = data))
    }
    written <- cellucid:::.dataset_components(object, given(components$notes, object, "in its place"))$modalities[[1L]]$gene_expression
    expect_equal(as.matrix(written), t(as.matrix(counts)), info = class)
    written <- cellucid:::.dataset_components(object, given(components$notes, object, "beside it"))
    expect_equal(as.matrix(written$modalities[[1L]]$layers$counts$matrix), as.matrix(counts), info = class)
    expect_identical(noted(notes_on(written$notes, "gene_expression")), "one-matrix: assays$RNA$scale.data", info = class)
  }
  # An experiment's assays but the one written, and its colPairs but the graph written.
  skip_without_sce()
  sce <- small_sce(alt = FALSE)
  SingleCellExperiment::colPair(sce, "distances") <- SingleCellExperiment::colPair(sce, "snn")
  notes <- cellucid:::.dataset_from(sce)$notes
  expect_identical(noted(notes_on(notes, "gene_expression")), "one-matrix: assays$counts")
  written <- cellucid:::.dataset_components(sce, given(notes, sce, "in its place"))$modalities[[1L]]$gene_expression
  expect_equal(as.matrix(written), t(as.matrix(SummarizedExperiment::assay(sce, "counts"))))
  written <- cellucid:::.dataset_components(sce, given(notes, sce, "beside it"))$modalities[[1L]]$layers$counts
  expect_equal(as.matrix(written$matrix), as.matrix(SummarizedExperiment::assay(sce, "counts")))
  expect_identical(noted(notes_on(notes, "connectivities")), "one-graph: colPairs$distances")
})

test_that("a Seurat object's layers are its assay's own, or another assay of their name, on the written matrix's genes and cells", {
  skip_without_seurat()
  counts <- Matrix::rsparsematrix(10L, 12L, 0.4, rand.x = function(n) as.double(rpois(n, 3) + 1))
  dimnames(counts) <- list(paste0("g", 1:10), paste0("c", 1:12))
  object <- suppressWarnings(SeuratObject::CreateSeuratObject(SeuratObject::CreateAssayObject(counts = counts)))
  # As the tools that count spliced and unspliced reads leave them: an assay each, here with its genes in another order.
  object[["spliced"]] <- SeuratObject::CreateAssayObject(counts = (2 * counts)[10:1, ])
  object[["few"]] <- SeuratObject::CreateAssayObject(counts = counts[1:4, ])
  named <- list(dataset_id = "s", dataset_name = "S", embeddings = list(X_umap = matrix(seq_len(24L) / 2, 12L)))
  written <- function(...) suppressMessages(do.call(cellucid_prepare, c(list(store_path(), "zarr", data = object, ..., priority_seed = 3), named)))
  store <- written(modalities = "RNA", layers = c("counts", "spliced"))
  for (part in c("indices", "indptr")) {
    expect_identical(store_array(store, paste0("layers/spliced/", part)), store_array(store, paste0("X/", part)))
  }
  expect_identical(store_array(store, "layers/spliced/data"), 2 * store_array(store, "layers/counts/data"))
  # Of several modalities, each modality's own.
  store <- written(modalities = c("RNA", "few"), layers = list(few = "counts"))
  expect_true(dir.exists(file.path(store, "mod/few/layers/counts")))
  expect_identical(list.dirs(file.path(store, "mod/RNA/layers"), full.names = FALSE, recursive = FALSE), character())
  for (case in list(
    list("argument-layers-genes", modalities = "RNA", layers = "few"),
    list("argument-layer-unknown", modalities = "RNA", layers = "ambiguous"),
    list("argument-layers-each-once", modalities = "RNA", layers = c("counts", "counts")),
    list("argument-layers", modalities = c("RNA", "few"), layers = "counts"),
    list("argument-layers-modality", modalities = c("RNA", "few"), layers = list(spliced = "counts")),
    list("argument-layers", modalities = "RNA", layers = 3)
  )) {
    expect_argument_refusal(do.call(written, case[-1L]), case[[1L]])
  }
})

test_that("a refusal of the names of an object's own columns gives the line that renames them in the object", {
  skip_without_sce()
  data <- small_sce(alt = FALSE)
  data[["cell_id"]] <- seq_len(ncol(data))
  data[["cell_ID"]] <- seq_len(ncol(data))
  objects <- list(data)
  if (requireNamespace("SeuratObject", quietly = TRUE)) {
    seurat <- suppressWarnings(SeuratObject::CreateSeuratObject(counts = SummarizedExperiment::assay(data, "counts")))
    seurat$cell_id <- seq_len(ncol(seurat))
    seurat$cell_ID <- seq_len(ncol(seurat))
    objects <- c(objects, seurat)
  }
  for (data in objects) {
    path <- store_path("x.zarr")
    write <- function(data) cellucid_prepare(path, "zarr", data = data, dataset_id = "x", dataset_name = "X")
    refused <- expect_argument_refusal(suppressMessages(write(data)), "argument-key-case")
    eval(parse(text = sub("[.]$", "", sub("^.*at once: ", "", conditionMessage(refused)))))
    suppressMessages(write(data))
    expect_true(all(c("cell_id", "cell_ID_2") %in% list.files(file.path(path, "obs"))), info = class(data))
  }
})
