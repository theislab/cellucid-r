# One object of each kind cellucid_prepare(data = ) reads, written and read back:
# Seurat (SeuratObject 4 and 5), SingleCellExperiment, SummarizedExperiment, a
# matrix alone and a DelayedArray. The rules of what an object holds are in
# test-dataset-from.R; this file is the part of them CRAN runs (sets.R).

store_path <- function(name = "data.zarr") file.path(tempfile("cellucid_kind_"), name)

unname_cells <- function(matrix) {
  colnames(matrix) <- NULL
  matrix
}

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

test_that("what an alternative experiment keeps of the cells is named, by the web app too", {
  skip_without_sce()
  object <- small_sce()
  own <- methods::as(SingleCellExperiment::altExp(object, "ADT"), "SingleCellExperiment")
  own$leiden <- factor(rep(c("0", "1"), length.out = ncol(own)))
  SingleCellExperiment::reducedDim(own, "UMAP") <- matrix(1:24, ncol = 2L)
  SingleCellExperiment::colPair(own, "knn") <- S4Vectors::SelfHits(1:2, 2:1, nnode = ncol(own))
  S4Vectors::metadata(own)$cellucid <- list(id = "adt")
  SingleCellExperiment::altExp(object, "ADT") <- own
  named <- function(data, ...) {
    said <- notes_of(cellucid_prepare(store_path(), "zarr", data = data, ..., dataset_id = "s", dataset_name = "S", priority_seed = NULL))
    notes <- Filter(function(note) identical(note$reason, "of-a-modality"), said$notes)
    list(store = said$value, elements = vapply(notes, function(note) note$elements, ""), text = vapply(notes, function(note) note$text, ""))
  }
  record <- "altExps$ADT$metadata$cellucid$id"
  parts <- c("altExps$ADT$colData$leiden", "altExps$ADT$reducedDims$UMAP", "altExps$ADT$colPairs$knn")
  # Whether every experiment is written or one; one an argument replaces is not said.
  expect_identical(named(object)$elements, c(record, parts))
  # One written alone gives its own record where the object has none.
  one <- named(object, modalities = "ADT")
  expect_identical(one$elements, parts)
  expect_identical(named(object, modalities = "ADT", embeddings = list())$elements, parts[-2L])
  # The line each note gives writes it: the experiment's own field.
  alone <- suppressMessages(cellucid_prepare(store_path(), "zarr", data = object, modalities = "ADT", dataset_name = "S", priority_seed = NULL))
  expect_identical(store_array(alone, "uns/cellucid/id"), "adt")
  data <- object
  for (text in one$text[1:2]) eval(parse(text = sub(".*to write one with them: (.*)\\)\\.$", "\\1", text)))
  store <- named(data)$store
  expect_identical(store_array(store, "mod/ADT/obs/leiden/categories"), c("0", "1"))
  expect_equal(store_array(store, "obsm/X_UMAP_ADT"), matrix(1:24, ncol = 2L))
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(object, path)
  read <- unlist(.cellucid_web_read_rds(path, "out.push(...opened.conversion.notes);"))
  expect_length(grep("altExps$ADT$", read, fixed = TRUE), 4L)
  for (part in c("metadata$cellucid", "colData: leiden", "reducedDims: UMAP", "colPairs: knn")) {
    expect_true(any(startsWith(read, paste0("altExps$ADT$", part))), info = part)
  }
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

test_that("a matrix alone is X: its rows the genes, its columns the cells, sparse or dense", {
  counts <- Matrix::sparseMatrix(i = c(1, 3, 2, 3), j = c(1, 1, 2, 4), x = c(5, 1, 2, 7), dims = c(3, 4),
                                 dimnames = list(c("CD3E", "MS4A1", "NKG7"), paste0("cell", 1:4)))
  written <- function(data, ...) {
    suppressMessages(cellucid_prepare(store_path(), "zarr", data = data, ..., dataset_id = "m", dataset_name = "M", priority_seed = NULL))
  }
  sparse <- written(counts)
  dense <- written(as.matrix(counts))
  for (store in c(sparse, dense)) {
    expect_identical(store_array(store, "obs/_index"), colnames(counts))
    expect_identical(store_array(store, "var/_index"), rownames(counts))
  }
  expect_equal(store_array(sparse, "X/data"), c(5, 2, 1, 7))
  expect_equal(store_array(sparse, "X/indices"), c(0, 1, 0, 3))
  expect_equal(store_array(sparse, "X/indptr"), c(0, 1, 2, 4))
  expect_equal(store_array(dense, "X"), unname(t(as.matrix(counts))))
  # What a matrix does not hold is given beside it.
  umap <- matrix(1:8, ncol = 2L, dimnames = list(colnames(counts), NULL))
  store <- written(counts, embeddings = list(X_umap = umap), obs = data.frame(type = c("T", "B", "T", "B"), row.names = colnames(counts)))
  expect_equal(store_array(store, "obsm/X_umap"), unname(umap))
  # Cells without names are numbered as an AnnData's; genes without names are refused, as is a data frame.
  expect_identical(store_array(written(unname_cells(counts)), "obs/_index"), as.character(0:3))
  rownames(counts) <- NULL
  expect_argument_refusal(written(counts), "argument-gene-names-missing")
  expect_argument_refusal(written(data.frame(a = 1:2)), "argument-data-type")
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
  expect_argument_refusal(
    cellucid_prepare(store_path(), "zarr", data = object, dataset_id = "a", dataset_name = "A", priority_seed = NULL),
    "argument-data-version"
  )
})
