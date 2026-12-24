store_path <- function(name = "store.zarr") {
  file.path(tempfile("cellucid_"), name)
}

prepare_fixture_store <- function(..., name = "store.zarr") {
  args <- prepare_fixture(store_path(name))
  extra <- list(...)
  args[names(extra)] <- extra
  suppressMessages(do.call(cellucid_prepare, args))
}

test_that("the root, obs and var are AnnData elements with their encodings", {
  skip_if_not_installed("Matrix")
  store <- prepare_fixture_store()
  expect_identical(store_json(store, ".zgroup"), list(zarr_format = 2L))
  expect_identical(
    store_json(store, ".zattrs"),
    list(`encoding-type` = "anndata", `encoding-version` = "0.1.0")
  )
  for (group in c("obsm", "obsp", "varm", "varp", "layers", "uns")) {
    expect_identical(
      store_json(store, file.path(group, ".zattrs")),
      list(`encoding-type` = "dict", `encoding-version` = "0.1.0"),
      info = group
    )
  }

  obs <- store_json(store, "obs/.zattrs")
  expect_identical(obs$`encoding-type`, "dataframe")
  expect_identical(obs$`encoding-version`, "0.2.0")
  expect_identical(obs$`_index`, "_index")
  expect_identical(
    unlist(obs$`column-order`),
    c("cluster", "batch", "barcode", "score", "flag", "maybe", "n_genes")
  )
  expect_identical(store_array(store, "obs/_index"), paste0("cell_", 1:6))
  expect_identical(
    store_json(store, "obs/_index/.zattrs")$`encoding-type`,
    "string-array"
  )

  # A factor keeps its levels in their order; a repeated string column is a
  # categorical in code-point order; a unique one stays a string array.
  expect_identical(
    store_json(store, "obs/cluster/.zattrs"),
    list(ordered = FALSE, `encoding-type` = "categorical", `encoding-version` = "0.2.0")
  )
  expect_identical(store_array(store, "obs/cluster/categories"), c("c", "b", "a"))
  expect_identical(store_array(store, "obs/cluster/codes"), c(1L, 2L, 1L, 0L, 2L, 1L))
  expect_identical(store_json(store, "obs/cluster/codes/.zarray")$dtype, "|i1")
  expect_identical(store_array(store, "obs/batch/categories"), c("x", "y"))
  expect_identical(store_array(store, "obs/barcode"), c("AAA", "AAC", "AAG", "AAT", "ACA", "ACC"))

  score <- store_array(store, "obs/score")
  expect_identical(store_json(store, "obs/score/.zarray")$dtype, "<f8")
  expect_identical(score[-2], c(0.5, 1.25, -2, 3, 0))
  expect_true(is.nan(score[[2]]))
  expect_identical(store_array(store, "obs/flag"), c(TRUE, FALSE, TRUE, TRUE, FALSE, FALSE))
  expect_identical(store_json(store, "obs/maybe/.zattrs")$`encoding-type`, "nullable-boolean")
  expect_identical(store_array(store, "obs/maybe/mask"), c(FALSE, TRUE, FALSE, FALSE, TRUE, FALSE))
  expect_identical(store_array(store, "obs/maybe/values"), c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE))
  expect_identical(store_json(store, "obs/n_genes/.zattrs")$`encoding-type`, "nullable-integer")
  expect_identical(store_array(store, "obs/n_genes/values"), c(10L, 20L, 0L, 40L, 50L, 60L))

  expect_identical(store_array(store, "var/_index"), c("ENSG1", "ENSG2", "ENSG3", "ENSG4"))
  expect_identical(unlist(store_json(store, "var/.zattrs")$`column-order`), "symbol")
  expect_identical(store_array(store, "var/symbol/categories"), c("CD3E", "CD8A", "MS4A1"))
})

test_that("X is gene-major float32 CSC with int32 indices", {
  skip_if_not_installed("Matrix")
  args <- prepare_fixture(store_path())
  store <- suppressMessages(do.call(cellucid_prepare, args))
  expression <- args$gene_expression
  attributes <- store_json(store, "X/.zattrs")
  # What its first cells add up to is test-cell-totals-conformance.R's.
  attributes$cellucid_cell_totals <- NULL
  expect_identical(attributes, list(shape = list(6L, 4L), `encoding-type` = "csc_matrix", `encoding-version` = "0.1.0"))
  data <- store_json(store, "X/data/.zarray")
  expect_identical(data$dtype, "<f4")
  expect_identical(data$compressor, list(id = "zlib", level = 6L))
  expect_identical(data$zarr_format, 2L)
  expect_identical(data$order, "C")
  expect_identical(store_json(store, "X/indices/.zarray")$dtype, "<i4")
  expect_identical(store_json(store, "X/indptr/.zarray")$dtype, "<i4")
  expect_identical(store_array(store, "X/data"), as_float32(expression@x))
  expect_identical(store_array(store, "X/indices"), expression@i)
  expect_identical(store_array(store, "X/indptr"), expression@p)
})

test_that("embeddings, vector fields and the graph are stored as obsm and obsp", {
  skip_if_not_installed("Matrix")
  args <- prepare_fixture(store_path())
  args$vector_fields <- list(velocity = list(
    X_umap = args$embeddings$X_umap / 2,
    X_pca = args$embeddings$X_pca / 4
  ))
  store <- suppressMessages(do.call(cellucid_prepare, args))
  for (key in c("X_umap", "X_pca")) {
    meta <- store_json(store, file.path("obsm", key, ".zarray"))
    expect_identical(meta$dtype, "<f4", info = key)
    expect_identical(unlist(meta$chunks), unlist(meta$shape), info = key)
    expect_identical(store_array(store, file.path("obsm", key)), args$embeddings[[key]], info = key)
  }
  # Each field is stored under scVelo's name for it, '<field>_<basis>' for
  # the embedding 'X_<basis>', UMAP or not, as wide as that embedding.
  expect_identical(store_array(store, "obsm/velocity_umap"), args$embeddings$X_umap / 2)
  expect_identical(store_array(store, "obsm/velocity_pca"), args$embeddings$X_pca / 4)
  expect_setequal(
    list.dirs(file.path(store, "obsm"), full.names = FALSE, recursive = FALSE),
    c("X_umap", "X_pca", "velocity_umap", "velocity_pca")
  )

  expect_identical(
    store_json(store, "obsp/connectivities/.zattrs"),
    list(shape = list(6L, 6L), `encoding-type` = "csr_matrix", `encoding-version` = "0.1.0")
  )
  graph <- Matrix::sparseMatrix(
    i = store_array(store, "obsp/connectivities/indices") + 1L,
    p = store_array(store, "obsp/connectivities/indptr"),
    x = store_array(store, "obsp/connectivities/data"),
    dims = c(6L, 6L)
  )
  expect_identical(as.matrix(Matrix::t(graph)), as.matrix(args$connectivities))
})

test_that("uns['cellucid'] carries the metadata and only the defaults that were set", {
  skip_if_not_installed("Matrix")
  minimal <- prepare_fixture_store()
  expect_identical(store_array(minimal, "uns/title"), "Fixture")
  expect_identical(
    sort(list.dirs(file.path(minimal, "uns/cellucid"), full.names = FALSE, recursive = FALSE)),
    c("id", "name", "schema")
  )
  expect_identical(store_json(minimal, "uns/cellucid/schema/.zarray")$dtype, "<i8")
  expect_identical(store_array(minimal, "uns/cellucid/schema"), 1)
  expect_identical(
    store_json(minimal, "uns/cellucid/name/.zattrs"),
    list(`encoding-type` = "string", `encoding-version` = "0.2.0", `cellucid-every-chunk-stored` = TRUE)
  )

  full <- prepare_fixture_store(
    dataset_description = "Six cells.",
    citation_text = "Doe et al.",
    citation_url = "https://example.org/doe",
    source_name = "A lab",
    embedding_defaults = list("2d" = "X_umap", "3d" = list(key = "X_pca", columns = c(3, 1, 2))),
    latent_key = "X_pca",
    obs_keys = c("cluster", "score"),
    var_gene_id_column = "symbol",
    normalize_embeddings = FALSE,
    centroid_min_points = 3
  )
  cellucid <- file.path(full, "uns/cellucid")
  expect_identical(store_array(cellucid, "description"), "Six cells.")
  expect_identical(store_array(cellucid, "citation/text"), "Doe et al.")
  expect_identical(store_array(cellucid, "citation/url"), "https://example.org/doe")
  expect_identical(store_array(cellucid, "source/name"), "A lab")
  expect_false(dir.exists(file.path(cellucid, "source/url")))
  defaults <- file.path(cellucid, "defaults")
  expect_identical(
    sort(list.dirs(defaults, full.names = FALSE, recursive = FALSE)),
    sort(c(
      "embedding2d", "embedding3d", "geneIdColumn", "latentKey", "obsKeys",
      "normalizeEmbeddings", "centroidMinPoints"
    ))
  )
  expect_identical(store_array(defaults, "embedding2d"), "X_umap")
  expect_identical(store_array(defaults, "embedding3d/key"), "X_pca")
  expect_identical(store_array(defaults, "embedding3d/columns"), c(2, 0, 1))
  expect_identical(store_array(defaults, "obsKeys"), c("cluster", "score"))
  expect_identical(store_array(defaults, "normalizeEmbeddings"), FALSE)
  expect_identical(store_array(defaults, "centroidMinPoints"), 3)
  expect_identical(store_array(defaults, "geneIdColumn"), "symbol")
})

test_that("a latent key stores the outlier quantiles of every categorical obs column", {
  skip_if_not_installed("Matrix")
  store <- prepare_fixture_store(latent_key = "X_pca", centroid_min_points = 3)
  outliers <- file.path(store, "uns/cellucid/outlierQuantiles")
  expect_identical(
    store_json(store, "uns/cellucid/outlierQuantiles/.zattrs"),
    list(`encoding-type` = "dict", `encoding-version` = "0.1.0")
  )
  expect_identical(store_array(outliers, "latentKey"), "X_pca")
  expect_identical(store_json(outliers, "minPoints/.zarray")$dtype, "<i8")
  expect_identical(store_array(outliers, "minPoints"), 3)
  # cluster (b: 3 cells), batch (text with repeats: 3 and 3) and flag (3 and
  # 3) have a category of 3 cells; maybe (2, 2 and two NA) and barcode (all
  # different) have none; score and n_genes are numbers.
  expect_identical(
    sort(list.dirs(file.path(outliers, "fields"), full.names = FALSE, recursive = FALSE)),
    c("batch", "cluster", "flag")
  )
  meta <- array_meta(outliers, "fields/cluster")
  expect_identical(meta$dtype, "<f4")
  expect_identical(meta$shape, 6L)
  expect_identical(meta$shuffle, 4L)
  # The b cells (1, 3, 6) lie on a line through X_pca, at 7/3, 1/3 and 8/3
  # steps from their center; a and c have fewer than 3 cells.
  expect_identical(
    store_array(outliers, "fields/cluster"),
    as_float32(c(2 / 3, NaN, 1 / 3, NaN, NaN, 1))
  )

  # Without centroid_min_points a category needs 10 cells: none has.
  plain <- prepare_fixture_store(latent_key = "X_pca", name = "plain.zarr")
  outliers <- file.path(plain, "uns/cellucid/outlierQuantiles")
  expect_identical(store_array(outliers, "minPoints"), 10)
  expect_identical(list.dirs(file.path(outliers, "fields"), full.names = FALSE, recursive = FALSE), character(0))
  expect_false(dir.exists(file.path(prepare_fixture_store(name = "none.zarr"), "uns/cellucid/outlierQuantiles")))
})

test_that("a cell an embedding does not place (a NaN row) is written as given, and gets no outlier quantile", {
  skip_if_not_installed("Matrix")
  args <- prepare_fixture(store_path())
  # Cell 3 has no position in X_umap; cell 6 none in the latent space X_pca.
  args$embeddings$X_umap[3L, ] <- NaN
  args$embeddings$X_pca[6L, 2L] <- NA
  args$latent_key <- "X_pca"
  args$centroid_min_points <- 2
  store <- suppressMessages(do.call(cellucid_prepare, args))
  umap <- store_array(store, "obsm/X_umap")
  expect_true(all(is.nan(umap[3L, ])))
  expect_identical(umap[-3L, ], as_float32_matrix(args$embeddings$X_umap[-3L, ]))
  # cluster b is cells 1, 3, 6: with cell 6 unplaced, cells 1 and 3 are its
  # two placed cells, each at the same distance from their center.
  quantiles <- store_array(store, "uns/cellucid/outlierQuantiles/fields/cluster")
  expect_true(is.nan(quantiles[[6L]]))
  expect_identical(quantiles[c(1L, 3L)], as_float32(c(1, 1)))
})

test_that("an obs column may have any storable name in the outlier fields", {
  skip_if_not_installed("Matrix")
  args <- prepare_fixture(store_path())
  args$obs <- data.frame(.uns = factor(rep("a", 6L)), .unsorted = rep("b", 6L), check.names = FALSE)
  args$latent_key <- "X_pca"
  args$centroid_min_points <- 6
  store <- suppressMessages(do.call(cellucid_prepare, args))
  fields <- file.path(store, "uns/cellucid/outlierQuantiles/fields")
  expect_identical(store_array(fields, ".uns"), as_float32(c(6, 4, 2, 2, 4, 6) / 6))
  expect_identical(store_array(fields, ".unsorted"), store_array(fields, ".uns"))
})

test_that("consolidated metadata holds every metadata document of the store", {
  skip_if_not_installed("Matrix")
  store <- prepare_fixture_store()
  consolidated <- store_json(store, ".zmetadata")
  expect_identical(consolidated$zarr_consolidated_format, 1L)
  documents <- list.files(store, all.files = TRUE, recursive = TRUE, pattern = "^\\.z(group|attrs|array)$")
  expect_setequal(names(consolidated$metadata), documents)
  for (document in documents) {
    expect_identical(consolidated$metadata[[document]], store_json(store, document), info = document)
  }
})

test_that("a .zarr.zip is the same store, every entry stored", {
  skip_if_not_installed("Matrix")
  folder <- prepare_fixture_store()
  archive <- prepare_fixture_store(format = "zarr.zip", name = "store.zarr.zip")
  expect_true(file.exists(archive) && !dir.exists(archive))

  listing <- utils::unzip(archive, list = TRUE)
  files <- list.files(folder, all.files = TRUE, recursive = TRUE)
  expect_setequal(listing$Name, files)
  # Every chunk first, then the metadata documents, the consolidated metadata
  # last: the end of the archive, read when it opens, describes the store.
  documents <- basename(listing$Name) %in% c(".zarray", ".zattrs", ".zgroup", ".zmetadata")
  expect_false(any(documents[seq_len(sum(!documents))]))
  expect_identical(listing$Name[[nrow(listing)]], ".zmetadata")

  extracted <- tempfile("cellucid_unzip_")
  utils::unzip(archive, exdir = extracted)
  for (file in files) {
    expect_identical(
      readBin(file.path(extracted, file), "raw", file.size(file.path(extracted, file))),
      readBin(file.path(folder, file), "raw", file.size(file.path(folder, file))),
      info = file
    )
  }

  # Every central-directory record declares method 0 (stored), so a reader
  # can fetch an entry with one range request.
  bytes <- readBin(archive, "raw", file.size(archive))
  signature <- as.raw(c(0x50, 0x4b, 0x01, 0x02))
  starts <- which(bytes == signature[[1L]])
  starts <- starts[vapply(starts, function(at) identical(bytes[at + 0:3], signature), logical(1))]
  expect_length(starts, length(files))
  methods <- vapply(starts, function(at) readBin(bytes[at + 10:11], "integer", size = 2L, endian = "little"), integer(1))
  expect_true(all(methods == 0L))
})

test_that("chunks are padded to the full chunk shape at the edges, in both Zarr formats", {
  for (zarr_format in c(2L, 3L)) {
    root <- tempfile("cellucid_chunks_")
    store <- cellucid:::.store_open(root, zip = FALSE, zarr_format = zarr_format)
    cellucid:::.zarr_vector(store, "v", c(1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5), "<f4", target = 3)
    cellucid:::.zarr_vector(store, "s", c("été", "", "中文", "z"), "|O", target = 3)
    matrix <- matrix(seq_len(15) / 2, nrow = 5)
    cellucid:::.zarr_matrix(store, "m", matrix, "<f4", 2, 2)
    cellucid:::.zarr_vector(store, "zeros", numeric(5), "<f4", target = 3)
    cellucid:::.zarr_scalar(store, "zero", 0L, "<i4", NULL)
    cellucid:::.store_close(store)

    chunk_files <- function(key) {
      folder <- if (zarr_format == 2L) file.path(root, key) else file.path(root, key, "c")
      files <- list.files(folder, recursive = TRUE)
      sort(files[!startsWith(basename(files), ".") & basename(files) != "zarr.json"])
    }
    v <- array_meta(root, "v")
    s <- array_meta(root, "s")
    m <- array_meta(root, "m")
    expect_identical(v$chunks, 3L)
    expect_identical(v$shuffle, 4L)
    expect_identical(chunk_files("v"), c("0", "1", "2"))
    expect_identical(read_chunk(root, "v", v, 2L, 3L), c(7.5, 0, 0))
    expect_identical(store_array(root, "v"), c(1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5))
    expect_identical(read_chunk(root, "s", s, 1L, 3L), c("z", "", ""))
    expect_identical(store_array(root, "s"), c("été", "", "中文", "z"))
    expect_identical(s$shuffle, 0L)
    expect_identical(
      chunk_files("m"),
      if (zarr_format == 2L) c("0.0", "0.1", "1.0", "1.1", "2.0", "2.1") else c("0/0", "0/1", "1/0", "1/1", "2/0", "2/1")
    )
    expect_identical(read_chunk(root, "m", m, c(2L, 1L), 4L), c(7.5, 0, 0, 0))
    expect_identical(store_array(root, "m"), matrix)
    # A chunk of the fill value alone is stored too.
    expect_identical(chunk_files("zeros"), c("0", "1"))
    expect_true(file.exists(file.path(root, "zero", if (zarr_format == 2L) "0" else "c")))
    # Every array says so: a chunk it lacks was lost on the way to a reader.
    for (path in list.dirs(root, full.names = FALSE, recursive = FALSE)) {
      attributes <- if (zarr_format == 2L) store_json(root, file.path(path, ".zattrs")) else store_json(root, file.path(path, "zarr.json"))$attributes
      expect_identical(attributes[["cellucid-every-chunk-stored"]], TRUE, info = path)
    }
  }
  expect_identical(store_json(root, "s/zarr.json")$codecs, list(
    list(name = "vlen-utf8", configuration = structure(list(), names = character())),
    list(name = "gzip", configuration = list(level = 6L))
  ))
  expect_identical(store_json(root, "v/zarr.json")$codecs, list(
    list(name = "bytes", configuration = list(endian = "little")),
    list(name = "blosc", configuration = list(
      typesize = 4L, cname = "zlib", clevel = 6L, shuffle = "shuffle", blocksize = 0L
    ))
  ))
})

test_that("format 3 shuffles with the blosc codec, in the frames c-blosc writes", {
  # Each case: the value size, the bytes, and the header c-blosc writes for
  # them -- flags, then the block size -- and how many blocks follow.
  header <- function(frame) {
    word <- function(at) readBin(frame[at + 0:3], "integer", size = 4L, endian = "little")
    list(
      version = as.integer(frame[1:2]), flags = as.integer(frame[[3L]]), item_size = as.integer(frame[[4L]]),
      n_bytes = word(5L), block = word(9L), total = word(13L)
    )
  }
  set.seed(1L)
  cases <- list(
    # Under 128 bytes: copied whole (0x02), no split (0x10).
    list(size = 4L, bytes = writeBin(1:25, raw(), size = 4L, endian = "little"), flags = 0x73L, block = 100L),
    # Under 128 values: one stream (no split).
    list(size = 2L, bytes = writeBin(1:100, raw(), size = 2L, endian = "little"), flags = 0x71L, block = 200L),
    # One block, one stream per byte of a value.
    list(size = 4L, bytes = writeBin(1:1000 %% 7L, raw(), size = 4L, endian = "little"), flags = 0x61L, block = 4000L),
    # A float64 chunk of 2^18 values: two blocks of 1 MiB.
    list(size = 8L, bytes = writeBin(seq_len(262144) / 8, raw(), size = 8L, endian = "little"), flags = 0x61L, block = 1048576L),
    # A last, shorter block: one stream.
    list(size = 4L, bytes = writeBin(seq_len(300000) %% 977L, raw(), size = 4L, endian = "little"), flags = 0x61L, block = 1048576L),
    # Nothing to gain: copied whole.
    list(size = 4L, bytes = as.raw(sample.int(256L, 4096L, replace = TRUE) - 1L), flags = 0x63L, block = 4096L)
  )
  # A frame as a written store makes it: its planes deflated together (src/deflate.c).
  blosc_frame <- function(bytes, size, threads = 2L) {
    plan <- cellucid:::.blosc_planes(bytes, size)
    plan$finish(cellucid:::.native_deflate_chunks(plan$planes, 6L, threads))
  }
  for (case in cases) {
    frame <- blosc_frame(case$bytes, case$size)
    got <- header(frame)
    expect_identical(got$version, c(2L, 1L))
    expect_identical(got$flags, case$flags)
    expect_identical(got$item_size, case$size)
    expect_identical(got$n_bytes, length(case$bytes))
    expect_identical(got$block, case$block)
    expect_identical(got$total, length(frame))
    expect_identical(blosc_decode(frame), case$bytes)
  }
  # The same bytes on every run, on one thread or several.
  expect_identical(blosc_frame(cases[[4L]]$bytes, 8L, 1L), blosc_frame(cases[[4L]]$bytes, 8L, 2L))
})

test_that("chunks are deflated on every core, each to the zlib stream memCompress() makes", {
  set.seed(3L)
  chunks <- lapply(1:40, function(i) as.raw(sample.int(8L, 5000L + i, replace = TRUE)))
  one <- cellucid:::.native_deflate_chunks(chunks, 6L, 1L)
  # More than one thread, and never more than the process may use (two on CRAN).
  many <- max(2L, min(4L, cellucid:::.usable_cores()))
  several <- cellucid:::.native_deflate_chunks(chunks, 6L, many)
  expect_identical(one, several)
  expect_identical(lapply(one, memDecompress, type = "gzip"), chunks)
  expect_identical(cellucid:::.native_deflate_chunks(list(), 6L, many), list())
  # A store written on one thread and on several holds the same bytes.
  counts <- Matrix::rsparsematrix(200, 30, 0.3)
  dimnames(counts) <- list(paste0("c", 1:200), paste0("g", 1:30))
  input <- list(
    embeddings = list(X_umap = matrix(as.double(1:400), ncol = 2, dimnames = list(paste0("c", 1:200), NULL))),
    gene_expression = counts,
    dataset_id = "threads", dataset_name = "Threads"
  )
  written <- lapply(c(1L, many), function(threads) {
    path <- file.path(tempfile("cellucid-threads-"), "s.zarr.zip")
    local_mocked_bindings(.usable_cores = function() threads)
    suppressMessages(do.call(cellucid_prepare, c(list(path, "zarr.zip"), input)))
    bytes <- readBin(path, "raw", file.size(path))
    unlink(dirname(path), recursive = TRUE)
    bytes
  })
  expect_identical(written[[1L]], written[[2L]])
})

test_that("the native work's threads are the cores this process may use, at most its CPU quota, mc.cores and two under R CMD check", {
  # A Linux `status` file's affinity list, read as text on any platform.
  expect_identical(cellucid:::.allowed_cores(c("Name:\tR", "Cpus_allowed:\t00000d0f", "Cpus_allowed_list:\t0-3,8,10-11")), 7L)
  expect_identical(cellucid:::.allowed_cores("Cpus_allowed_list:\t5"), 1L)
  expect_identical(cellucid:::.allowed_cores(c("Name:\tR", "State:\tR (running)")), NA_integer_)
  expect_identical(cellucid:::.allowed_cores("Cpus_allowed_list:\t0-3;8"), NA_integer_)
  expect_identical(cellucid:::.allowed_cores(character(0)), NA_integer_)

  # A Slurm job's cpuset of 3 cores caps the threads at 3, whatever the host has.
  status <- tempfile("status-")
  writeLines(c("Name:\tR", "Cpus_allowed_list:\t2,7,40"), status)
  kept_options <- options(mc.cores = NULL)
  kept_limit <- Sys.getenv("_R_CHECK_LIMIT_CORES_", NA_character_)
  on.exit({
    options(kept_options)
    if (is.na(kept_limit)) Sys.unsetenv("_R_CHECK_LIMIT_CORES_") else Sys.setenv("_R_CHECK_LIMIT_CORES_" = kept_limit)
    unlink(status)
  }, add = TRUE)
  Sys.unsetenv("_R_CHECK_LIMIT_CORES_")
  expect_identical(cellucid:::.usable_cores(status, cgroups = character(0)), 3L)
  options(mc.cores = 2L)
  expect_identical(cellucid:::.usable_cores(status, cgroups = character(0)), 2L)
  options(mc.cores = 16L)
  expect_identical(cellucid:::.usable_cores(status, cgroups = character(0)), 3L)
  options(mc.cores = NULL)
  Sys.setenv("_R_CHECK_LIMIT_CORES_" = "TRUE")
  expect_identical(cellucid:::.usable_cores(status, cgroups = character(0)), 2L)
  Sys.setenv("_R_CHECK_LIMIT_CORES_" = "false")
  expect_identical(cellucid:::.usable_cores(status, cgroups = character(0)), 3L)
  # No affinity to read (macOS, Windows): every core.
  Sys.unsetenv("_R_CHECK_LIMIT_CORES_")
  expect_identical(cellucid:::.usable_cores(file.path(tempdir(), "no-such-status"), cgroups = character(0)),
                   max(1L, as.integer(parallel::detectCores())))

  # A cgroup CPU quota (a container's --cpus): quota over period, rounded up,
  # the smallest on the process's cgroup and those above it.
  expect_identical(cellucid:::.cgroup_cpu_limit("max", "100000"), NA_integer_)
  expect_identical(cellucid:::.cgroup_cpu_limit("-1", "100000"), NA_integer_)
  expect_identical(cellucid:::.cgroup_cpu_limit("50000", "100000"), 1L)
  expect_identical(cellucid:::.cgroup_cpu_limit("250000", "100000"), 3L)
  root <- tempfile("cgroup-")
  files <- c(
    "job/cpu.max" = "250000 100000",
    "job/step/cpu.max" = "max 100000",
    "job/step/task/cpu.max" = "max 100000",
    "cpu,cpuacct/docker/c1/cpu.cfs_quota_us" = "-1",
    "cpu,cpuacct/docker/c1/cpu.cfs_period_us" = "100000",
    "cpu,cpuacct/docker/cpu.cfs_quota_us" = "150000",
    "cpu,cpuacct/docker/cpu.cfs_period_us" = "100000"
  )
  for (name in names(files)) {
    dir.create(dirname(file.path(root, name)), recursive = TRUE, showWarnings = FALSE)
    writeLines(files[[name]], file.path(root, name))
  }
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  expect_identical(cellucid:::.cgroup_cpus("0::/job/step/task", root), 3L)
  expect_identical(cellucid:::.cgroup_cpus("4:cpu,cpuacct:/docker/c1", root), 2L)
  expect_identical(cellucid:::.cgroup_cpus(c("0::/job/step/task", "4:cpu,cpuacct:/docker/c1"), root), 2L)
  expect_identical(cellucid:::.cgroup_cpus("0::/elsewhere", root), NA_integer_)
  expect_identical(cellucid:::.cgroup_cpus(character(0), root), NA_integer_)
  # The cpuset's 3 cores, held to 2 by the quota.
  expect_identical(cellucid:::.usable_cores(status, cgroups = "4:cpu,cpuacct:/docker/c1", root = root), 2L)
})

test_that("dense expression is stored gene-major in tall strips", {
  args <- list(
    out_path = store_path(),
    format = "zarr",
    embeddings = list(X_umap = matrix(seq_len(6), ncol = 2)),
    dataset_id = "dense",
    dataset_name = "Dense",
    gene_expression = matrix(c(0, 1, 2, 3, 4, 5), nrow = 3, dimnames = list(NULL, c("g1", "g2"))),
    priority_seed = NULL
  )
  store <- do.call(cellucid_prepare, args)
  meta <- store_json(store, "X/.zarray")
  expect_identical(meta$dtype, "<f4")
  expect_identical(unlist(meta$shape), c(3L, 2L))
  expect_identical(store_array(store, "X"), unname(args$gene_expression))
  expect_identical(store_array(store, "obs/_index"), c("0", "1", "2"))
  expect_identical(store_array(store, "var/_index"), c("g1", "g2"))
})

test_that("NA and NaN of expression are a missing value, stored as NaN, and an infinity is refused", {
  skip_if_not_installed("Matrix")
  given <- as.matrix(prepare_fixture(store_path())$gene_expression)
  given[1L, 2L] <- NA
  given[3L, 1L] <- NaN
  for (matrix in list(given, methods::as(given, "CsparseMatrix"))) {
    store <- prepare_fixture_store(gene_expression = matrix)
    expect_identical(sum(is.nan(store_array(store, if (is.matrix(matrix)) "X" else "X/data"))), 2L)
    matrix[2L, 2L] <- Inf
    expect_argument_refusal(prepare_fixture_store(gene_expression = matrix), "argument-not-finite")
  }
})

test_that("a stored zero of sparse expression is dropped, and the matrix stays sparse", {
  skip_if_not_installed("Matrix")
  args <- prepare_fixture(store_path())
  expression <- args$gene_expression
  expression@x[c(2L, 5L)] <- 0
  args$gene_expression <- expression
  store <- suppressMessages(do.call(cellucid_prepare, args))
  kept <- Matrix::drop0(expression)
  expect_identical(store_json(store, "X/.zattrs")$`encoding-type`, "csc_matrix")
  expect_length(store_array(store, "X/data"), length(expression@x) - 2L)
  expect_identical(store_array(store, "X/data"), as_float32(kept@x))
  expect_identical(store_array(store, "X/indices"), kept@i)
  expect_identical(store_array(store, "X/indptr"), kept@p)
})

test_that("integer counts above 2^24 keep the whole X in float64, and nothing else does", {
  skip_if_not_installed("Matrix")
  sparse_dtype <- function(values, ...) {
    args <- prepare_fixture(store_path())
    args$gene_expression@x <- values
    extra <- list(...)
    args[names(extra)] <- extra
    store <- suppressMessages(do.call(cellucid_prepare, args))
    list(dtype = store_json(store, "X/data/.zarray")$dtype, data = store_array(store, "X/data"))
  }
  counts <- c(1, 2, 3, 2^24 + 1, 5, 6, 7, 8, -2^30)
  above <- sparse_dtype(counts)
  expect_identical(above$dtype, "<f8")
  expect_identical(above$data, counts)
  # 2^24 itself is a float32 integer; a fraction anywhere means the matrix
  # is not counts, and float32 is its type.
  expect_identical(sparse_dtype(c(1, 2, 3, 2^24, 5, 6, 7, 8, -2^24))$dtype, "<f4")
  expect_identical(sparse_dtype(c(1, 2, 3, 2^24 + 1, 5, 6, 7, 8, 0.5))$dtype, "<f4")
  # The type is decided on the genes stored, after gene_identifiers chose
  # them, as the Python writer decides it: ENSG1 holds the large count.
  expect_identical(sparse_dtype(counts, gene_identifiers = c("ENSG2", "ENSG3"))$dtype, "<f4")
  expect_identical(sparse_dtype(counts, gene_identifiers = c("ENSG1", "ENSG3"))$dtype, "<f8")

  dense <- function(values) {
    store <- cellucid_prepare(
      priority_seed = NULL,
      store_path(),
      format = "zarr",
      embeddings = list(X_umap = matrix(seq_len(4), ncol = 2)),
      dataset_id = "dense",
      dataset_name = "Dense",
      gene_expression = matrix(values, nrow = 2, dimnames = list(NULL, c("g1", "g2")))
    )
    list(dtype = store_json(store, "X/.zarray")$dtype, values = store_array(store, "X"))
  }
  integers <- dense(c(0L, 16777217L, 3L, 0L))
  expect_identical(integers$dtype, "<f8")
  expect_identical(integers$values, matrix(c(0, 16777217, 3, 0), nrow = 2))
  expect_identical(dense(c(0, 2^25, 3, 0.25))$dtype, "<f4")
  expect_identical(dense(c(TRUE, FALSE, TRUE, TRUE))$dtype, "<f4")
})

test_that("category codes take the type pandas gives them", {
  codes_dtype <- function(n_levels) {
    levels <- sprintf("t%05d", seq_len(n_levels))
    store <- cellucid_prepare(
      priority_seed = NULL,
      store_path(),
      format = "zarr",
      embeddings = list(X_umap = matrix(seq_len(4), ncol = 2)),
      dataset_id = "codes",
      dataset_name = "Codes",
      obs = data.frame(type = factor(levels[c(1L, n_levels)], levels = levels))
    )
    store_json(store, "obs/type/codes/.zarray")$dtype
  }
  # pandas compares the count with each type's maximum strictly.
  expect_identical(codes_dtype(126L), "|i1")
  expect_identical(codes_dtype(127L), "<i2")
  expect_identical(codes_dtype(32766L), "<i2")
  expect_identical(codes_dtype(32767L), "<i4")
  expect_identical(cellucid:::.ad_codes_dtype(2147483646), "<i4")
  expect_identical(cellucid:::.ad_codes_dtype(2147483647), "<i8")
})

test_that("expression is chunked for gene reads, per-cell arrays by cells and the graph for whole reads", {
  skip_if_not_installed("Matrix")
  n <- 70000L
  ring <- c(seq(2L, n), 1L)
  graph <- Matrix::sparseMatrix(
    i = c(seq_len(n), ring), j = c(ring, seq_len(n)), x = 1, dims = c(n, n)
  )
  expression <- Matrix::sparseMatrix(i = seq_len(n), j = rep(1:2, length.out = n), x = 1, dims = c(n, 2L))
  store <- cellucid_prepare(
    priority_seed = NULL,
    store_path(),
    format = "zarr",
    embeddings = list(X_umap = matrix(as.double(seq_len(2L * n)), ncol = 2)),
    dataset_id = "chunks",
    dataset_name = "Chunks",
    gene_expression = expression,
    var = data.frame(row.names = c("g1", "g2")),
    connectivities = graph
  )
  chunks <- function(key) unlist(store_json(store, file.path(key, ".zarray"))$chunks)
  # Expression, and every array of one row per cell, in 2^16 values (an
  # embedding: whole rows), the rest in 2^18 (Python's constants).
  expect_identical(chunks("X/data"), 65536L)
  expect_identical(chunks("X/indices"), 65536L)
  expect_identical(chunks("X/indptr"), 3L)
  expect_identical(chunks("obsp/connectivities/data"), 2L * n)
  expect_identical(chunks("obsp/connectivities/indices"), 2L * n)
  expect_identical(chunks("obsp/connectivities/indptr"), n + 1L)
  expect_identical(chunks("obsm/X_umap"), c(32768L, 2L))
  expect_identical(chunks("obs/_index"), 65536L)
})

test_that("repeated cell and gene names are made unique the anndata way", {
  skip_if_not_installed("Matrix")
  args <- prepare_fixture(store_path())
  colnames(args$gene_expression) <- c("A", "B", "A", "C")
  rownames(args$var) <- NULL
  rownames(args$gene_expression)[[3L]] <- "cell_1"
  args$obs <- NULL
  said <- notes_of(do.call(cellucid_prepare, args))
  store <- said$value
  expect_setequal(noted(said$notes), c("names-made-unique: cell_1", "names-made-unique: A"))
  expect_identical(store_array(store, "var/_index"), c("A", "B", "A-1", "C"))
  expect_identical(store_array(store, "obs/_index")[[3L]], "cell_1-1")
  # What each gene was called stays beside the index, and only where that is not its name.
  original <- function(store) {
    column <- "var/cellucid_original_name"
    store_array(store, paste0(column, "/categories"))[store_array(store, paste0(column, "/codes")) + 1L]
  }
  expect_identical(original(store), c("A", "B", "A", "C"))
  distinct <- suppressMessages(do.call(cellucid_prepare, prepare_fixture(store_path())))
  expect_false(dir.exists(file.path(distinct, "var", "cellucid_original_name")))

  # The genes of an object it wrote, some of them taken: the index stands, and each gene is still called what it was.
  kept <- data.frame(cellucid_original_name = c("A", "C"), row.names = c("A-1", "C"))
  args <- prepare_fixture(store_path())
  args$gene_expression <- args$gene_expression[, 3:4]
  colnames(args$gene_expression) <- rownames(kept)
  args$var <- kept
  store <- do.call(cellucid_prepare, args)
  expect_identical(store_array(store, "var/_index"), c("A-1", "C"))
  expect_identical(store_array(store, "var/cellucid_original_name"), c("A", "C"))
  # Its genes named anew, the column says nothing of them.
  args$out_path <- store_path()
  colnames(args$gene_expression) <- rownames(args$var) <- c("ENSG1", "ENSG2")
  expect_warning(store <- do.call(cellucid_prepare, args))
  expect_false(dir.exists(file.path(store, "var", "cellucid_original_name")))
})

test_that("gene_identifiers narrows X and var to the named genes", {
  skip_if_not_installed("Matrix")
  args <- prepare_fixture(store_path())
  args$gene_identifiers <- c("ENSG4", "ENSG2")
  store <- suppressMessages(do.call(cellucid_prepare, args))
  expect_identical(store_array(store, "var/_index"), c("ENSG4", "ENSG2"))
  expect_identical(
    store_array(store, "X/indptr"),
    args$gene_expression[, c(4, 2)]@p
  )

  by_symbol <- prepare_fixture(store_path())
  by_symbol$var_gene_id_column <- "symbol"
  by_symbol$gene_identifiers <- c("CD3E-1", "MS4A1")
  store <- suppressMessages(do.call(cellucid_prepare, by_symbol))
  expect_identical(store_array(store, "var/_index"), c("ENSG4", "ENSG3"))

  by_symbol$out_path <- store_path()
  by_symbol$gene_identifiers <- c("CD3E", "NOPE")
  expect_argument_refusal(
    do.call(cellucid_prepare, by_symbol),
    "argument-gene-identifiers-unknown"
  )
})

test_that("a required argument that was never supplied is reported as missing", {
  for (argument in c("out_path", "format")) {
    expect_true(identical(formals(cellucid_prepare)[[argument]], quote(expr = )), info = argument)
  }
  # Without data, the dataset's identity is required too; with it, it defaults
  # to what the object holds. A dataset needs no embedding.
  for (argument in c("data", "embeddings", "dataset_id", "dataset_name")) {
    expect_null(formals(cellucid_prepare)[[argument]], info = argument)
  }
  # Each argument that can be reported missing has its guidance, and only those do.
  expect_setequal(names(cellucid:::.required_argument_guidance), c("out_path", "format", "dataset_id", "dataset_name"))
  # The message lists each argument missing, one a line, with its guidance.
  expect_missing <- function(object, arguments) {
    refused <- expect_argument_refusal(object, "argument-required")
    guidance <- cellucid:::.required_argument_guidance[arguments]
    expect_identical(strsplit(conditionMessage(refused), "\n  - ", fixed = TRUE)[[1L]][-1L], paste0(arguments, ": ", guidance, "."))
  }
  expect_missing(cellucid_prepare(), c("out_path", "format", "dataset_id", "dataset_name"))
  expect_missing(
    cellucid_prepare(store_path(), "zarr", embeddings = list(X_umap = diag(2)), dataset_id = "a", priority_seed = NULL),
    "dataset_name"
  )
  # format has no default.
  expect_missing(
    cellucid_prepare(store_path(), embeddings = list(X_umap = diag(2)), dataset_id = "a", dataset_name = "A", priority_seed = NULL),
    "format"
  )
})

test_that("format chooses the output, and out_path must agree with it", {
  args <- list(
    embeddings = list(X_umap = diag(2)), dataset_id = "fmt", dataset_name = "Format"
  )
  write <- function(out_path, format) {
    do.call(cellucid_prepare, c(list(out_path = out_path, format = format), args))
  }
  folder <- write(store_path("a.zarr"), "zarr")
  expect_true(dir.exists(folder))
  archive <- write(store_path("a.zarr.zip"), "zarr.zip")
  expect_true(file.exists(archive) && !dir.exists(archive))
  # Matched as match.arg() matches: an unambiguous prefix names its choice.
  expect_true(file.exists(write(store_path("b.zarr.zip"), "zarr.")))

  root <- tempfile("cellucid_format_")
  for (given in list("h5ad", "z", NA, c("zarr", "zarr.zip"))) {
    refused <- expect_argument_refusal(write(file.path(root, "a.zarr"), given), "argument-format")
    # The message names both choices and what each is for, then what was given.
    expect_identical(conditionMessage(refused), paste0(cellucid:::.format_choices, "\nGot ", deparse(given), "."))
  }

  # A path of the other format, or of none, is refused with the path to write, its folders between forward slashes on Windows too.
  for (case in list(
    list(name = file.path(root, "a.zarr.zip"), format = "zarr", instead = file.path(root, "a.zarr")),
    list(name = file.path(root, "a.zarr"), format = "zarr.zip", instead = file.path(root, "a.zarr.zip")),
    list(name = file.path(root, "a.h5ad"), format = "zarr", instead = file.path(root, "a.zarr")),
    list(name = "dataset", format = "zarr.zip", instead = "dataset.zarr.zip")
  )) {
    refused <- expect_argument_refusal(write(case$name, case$format), "argument-out-path-suffix", info = case$name)
    expect_true(endsWith(conditionMessage(refused), paste0("'", gsub("\\", "/", case$instead, fixed = TRUE), "' instead.")), info = conditionMessage(refused))
  }
  expect_false(dir.exists(root))

  # A folder where one file is to be written is never replaced.
  taken <- store_path("taken.zarr.zip")
  dir.create(taken, recursive = TRUE)
  expect_argument_refusal(
    do.call(cellucid_prepare, c(list(out_path = taken, format = "zarr.zip", force = TRUE), args)),
    "argument-out-path-folder"
  )
  expect_true(dir.exists(taken))
})

test_that("a path is given back from the root with its links followed, whether or not its folder was there", {
  skip_if_not_installed("Matrix")
  root <- tempfile("cellucid_path_")
  dir.create(file.path(root, "real"), recursive = TRUE)
  root <- normalizePath(root, winslash = "/")
  before <- setwd(root)
  on.exit(setwd(before))
  # Windows lets few people make a link; the short names it gives its own temporary folder are followed the same way.
  linked <- .Platform$OS.type != "windows" && file.symlink(file.path(root, "real"), file.path(root, "link"))
  for (case in c(list(c("new", "new")), if (linked) list(c(file.path(root, "link", "new"), "real/new")))) {
    given <- file.path(case[[1L]], "data.zarr")
    whole <- file.path(root, case[[2L]])
    args <- prepare_fixture(given)
    for (time in c("first", "again")) {
      expect_identical(cellucid:::.saved_file(given)$path, file.path(whole, "data.zarr"), info = time)
      expect_identical(cellucid:::.require_web_cache_dir(case[[1L]], "web_cache_dir"), whole, info = time)
      args$force <- time == "again"
      expect_identical(suppressMessages(do.call(cellucid_prepare, args)), file.path(whole, "data.zarr"), info = time)
    }
  }
})

test_that("each mistake is refused with its reason before anything is written", {
  skip_if_not_installed("Matrix")
  refused <- function(code, ..., name = "store.zarr") {
    args <- prepare_fixture(store_path(name))
    changes <- list(...)
    for (key in names(changes)) args[key] <- list(changes[[key]])
    refusal <- expect_argument_refusal(suppressMessages(do.call(cellucid_prepare, args)), code)
    expect_false(file.exists(args$out_path))
    expect_identical(list.files(dirname(args$out_path), all.files = TRUE, no.. = TRUE), character())
    refusal
  }
  refused("argument-out-path-suffix", name = "store")
  refused("argument-out-path-suffix", format = "zarr.zip")
  refused("argument-format", format = "folder")
  refused("argument-identifier", dataset_id = "a b")
  refused("argument-text-character", dataset_name = "Fix\u200bture")
  refused("argument-url-text", citation_url = "https://x.org")
  refused("argument-url", source_name = "Lab", source_url = "example.org")
  refused("argument-embedding-none", embeddings = list(), latent_key = "X_pca")
  refused("argument-embedding-none", embeddings = list(), embedding_defaults = c("2d" = "X_umap"))
  refused("argument-cells-count", embeddings = list(),
          gene_expression = Matrix::Matrix(0, 5, 4, sparse = TRUE, dimnames = list(NULL, paste0("ENSG", 1:4))))
  refused("argument-cells-missing",
          embeddings = NULL, obs = NULL, gene_expression = NULL, var = NULL, connectivities = NULL)
  refused("argument-no-cell-placed", embeddings = list(X_umap = matrix(c(1, NA), ncol = 2)))
  refused("argument-not-finite", embeddings = list(X_umap = matrix(c(NaN, 1e39, 1, 2), ncol = 2)))
  refused("argument-embedding-rows", embeddings = list(X_umap = diag(6), X_b = diag(5)))
  refused("argument-key-path", embeddings = list(`X/umap` = diag(6)))
  refused("argument-key-case", embeddings = list(X_umap = diag(6), x_UMAP = diag(6)))
  refused("argument-frame-index-column", obs = data.frame(`_index` = 1:6, check.names = FALSE))
  # One refusal names every column to rename, with the line that does it.
  obs <- data.frame(`Unnamed: 0` = 1:6, Cluster = 1:6, `T/NK` = 1:6, cluster = 1:6, ` score` = 1:6, check.names = FALSE)
  obs[["\ufeffbatch"]] <- 1:6
  said <- conditionMessage(refused("argument-key-path", obs = obs))
  eval(parse(text = sub("[.]$", "", sub("^.*at once: ", "", said))))
  expect_identical(names(obs), c("Unnamed_ 0", "Cluster", "T_NK", "cluster_2", "score", "batch"))
  refused("argument-text-character", obs = data.frame(` score` = 1:6, check.names = FALSE))
  refused("argument-text-character", obs = stats::setNames(data.frame(1:6), "a\u200bb"))
  # Genes x cells, R's own orientation: said as such.
  turned <- Matrix::Matrix(0, 4, 6, sparse = TRUE)
  expect_match(conditionMessage(refused("argument-frame-rows", gene_expression = turned)), "transpose a genes x cells matrix", fixed = TRUE)
  refused("argument-cells-count", obs = data.frame(a = 1:5))
  refused("argument-cell-names-disagree", obs = data.frame(a = 1:6, row.names = paste0("c", 1:6)))
  others <- paste0("c", 1:6)
  refused("argument-cell-names-disagree", vector_fields = list(velocity = list(X_umap = matrix(0, 6, 2, dimnames = list(others, NULL)))))
  for (named in list(list(others, NULL), list(NULL, others))) {
    refused("argument-cell-names-disagree", connectivities = matrix(1, 6, 6, dimnames = named))
  }
  refused("argument-cells-count", gene_expression = Matrix::Matrix(0, 5, 4, sparse = TRUE))
  refused("argument-gene-names-disagree", var = data.frame(a = 1:4, row.names = paste0("g", 1:4)))
  refused("argument-genes-without-expression", gene_expression = NULL)
  refused("argument-connectivities-symmetric", connectivities = Matrix::sparseMatrix(i = 1, j = 2, x = 1, dims = c(6L, 6L)))
  refused("argument-connectivities-shape", connectivities = Matrix::Diagonal(5))
  refused("argument-vector-field-width", vector_fields = list(velocity = list(X_pca = matrix(0, 6, 2))))
  refused(
    "argument-vector-field-basis",
    embeddings = list(umap = diag(6)[, 1:2]),
    vector_fields = list(velocity = list(umap = matrix(0, 6, 2)))
  )
  refused(
    "argument-vector-field-key-read",
    vector_fields = list(X_velocity = list(X_umap = matrix(0, 6, 2)))
  )
  refused(
    "argument-vector-field-key-read",
    embeddings = list(X_umap = diag(6)[, 1:2], X_fwd_umap = diag(6)[, 1:2]),
    vector_fields = list(T_fwd = list(X_umap = matrix(0, 6, 2)))
  )
  refused(
    "argument-vector-field-key-twice",
    embeddings = list(X_umap = diag(6)[, 1:2], X_b_umap = diag(6)[, 1:2]),
    vector_fields = list(a_b = list(X_umap = matrix(0, 6, 2)), a = list(X_b_umap = matrix(0, 6, 2)))
  )
  refused("argument-embedding-unknown", vector_fields = list(velocity = list(X_tsne = matrix(0, 6, 2))))
  refused("argument-embedding-defaults-columns", embedding_defaults = c("3d" = "X_umap"))
  refused("argument-embedding-defaults-columns", embedding_defaults = list("2d" = list(key = "X_pca", columns = c(1, 1))))
  refused("argument-latent-key", latent_key = "X_scvi")
  refused("argument-obs-key-unknown", obs_keys = c("cluster", "nope"))
  refused("argument-vector-field-default-none", vector_field_default = "velocity")
  refused(
    "argument-vector-field-default",
    vector_fields = list(velocity = list(X_umap = matrix(0, 6, 2))),
    vector_field_default = "drift"
  )
  # The latent space is not shown when the file opens, so a field drawn only
  # on it cannot be the one the overlay opens on.
  refused(
    "argument-vector-field-default-undrawn",
    vector_fields = list(drift = list(X_pca = matrix(0, 6, 3))),
    latent_key = "X_pca",
    vector_field_default = "drift"
  )
  refused("argument-gene-column", var_gene_id_column = "nope")
  # A column that cannot name genes: decimals, true/false, dates.
  for (values in list(c(0.5, 1, 2, 3), c(TRUE, FALSE, TRUE, FALSE), as.Date("2026-01-01") + 0:3)) {
    refused("argument-gene-column-unusable", var = data.frame(odd = values, row.names = paste0("ENSG", 1:4)), var_gene_id_column = "odd")
  }
})

test_that("a column with no AnnData encoding fails the write and leaves nothing", {
  skip_if_not_installed("Matrix")
  args <- prepare_fixture(store_path())
  args$obs$day <- as.Date("2026-01-01") + 0:5
  expect_argument_refusal(
    suppressMessages(do.call(cellucid_prepare, args)),
    "argument-column-type"
  )
  expect_identical(list.files(dirname(args$out_path), all.files = TRUE, no.. = TRUE), character())

  # The row named is the one given, whatever order the store holds the cells in.
  for (row in 1:6) {
    args$obs$day <- replace(as.double(1:6), row, Inf)
    refused <- expect_argument_refusal(suppressMessages(do.call(cellucid_prepare, args)), "argument-column-infinite")
    expect_match(conditionMessage(refused), paste0("first at row ", row, ")"), fixed = TRUE)
  }

  # bit64's integers (identifiers past 2^53 among them): R writes no 64-bit
  # integer, so the column is refused saying how to keep the values exact.
  args$obs$day <- structure(as.double(1:6), class = "integer64")
  expect_argument_refusal(
    suppressMessages(do.call(cellucid_prepare, args)),
    "argument-column-type"
  )
})

test_that("force replaces a store only once the new one is complete", {
  skip_if_not_installed("Matrix")
  args <- prepare_fixture(store_path())
  store <- suppressMessages(do.call(cellucid_prepare, args))
  expect_argument_refusal(
    do.call(cellucid_prepare, args),
    "argument-out-path-exists"
  )

  # A failed replacement leaves the existing store as it was.
  before <- tools::md5sum(list.files(store, recursive = TRUE, all.files = TRUE, full.names = TRUE))
  failing <- args
  failing$force <- TRUE
  failing$obs$day <- as.Date("2026-01-01") + 0:5
  expect_argument_refusal(suppressMessages(do.call(cellucid_prepare, failing)), "argument-column-type")
  expect_identical(
    tools::md5sum(list.files(store, recursive = TRUE, all.files = TRUE, full.names = TRUE)),
    before
  )
  expect_identical(list.files(dirname(store), all.files = TRUE, no.. = TRUE), "store.zarr")

  args$force <- TRUE
  args$dataset_name <- "Replaced"
  suppressMessages(do.call(cellucid_prepare, args))
  expect_identical(store_array(store, "uns/title"), "Replaced")
  expect_identical(list.files(dirname(store), all.files = TRUE, no.. = TRUE), "store.zarr")

  # A folder that may not be written is refused by its name.
  shared <- store_path("shared")
  dir.create(shared, recursive = TRUE)
  Sys.chmod(shared, "0555")
  if (file.access(shared, 2L) != 0L) {
    for (name in c("data.zarr", "new/data.zarr")) {
      args$out_path <- file.path(shared, name)
      refused <- expect_argument_refusal(do.call(cellucid_prepare, args), "argument-out-path-unwritable")
      expect_match(conditionMessage(refused), "shared, where out_path", fixed = TRUE)
    }
  }

  # force never deletes a folder that is not a Zarr store.
  other <- store_path("notes.zarr")
  dir.create(other, recursive = TRUE)
  writeLines("keep me", file.path(other, "notes.txt"))
  args$out_path <- other
  expect_argument_refusal(do.call(cellucid_prepare, args), "argument-out-path-not-store")
  expect_true(file.exists(file.path(other, "notes.txt")))
})

test_that("force never replaces a symbolic link", {
  skip_if_not_installed("Matrix")
  skip_on_os("windows")
  args <- prepare_fixture(store_path())
  store <- suppressMessages(do.call(cellucid_prepare, args))
  # One that leads to a store, and one that leads nowhere.
  for (to in c(store, file.path(dirname(store), "gone.zarr"))) {
    link <- file.path(tempfile("link-"), "data.zarr")
    dir.create(dirname(link))
    expect_true(file.symlink(to, link))
    args$out_path <- link
    args$force <- FALSE
    expect_argument_refusal(do.call(cellucid_prepare, args), "argument-out-path-exists")
    args$force <- TRUE
    expect_argument_refusal(do.call(cellucid_prepare, args), "argument-out-path-link")
    expect_identical(Sys.readlink(link), to)
    expect_identical(list.files(dirname(link), all.files = TRUE, no.. = TRUE), "data.zarr")
  }
  expect_true(dir.exists(store))
})

test_that("the gene-name column is stored as it is, with a note on what the viewer changes", {
  skip_if_not_installed("Matrix")
  args <- prepare_fixture(store_path())
  args$var_gene_id_column <- "symbol"
  said <- notes_of(do.call(cellucid_prepare, args))
  store <- said$value
  expect_identical(noted(said$notes), "names-changed-when-read: var$symbol")
  expect_identical(store_array(store, "var/symbol/categories"), c("CD3E", "CD8A", "MS4A1"))
  expect_identical(store_array(store, "var/symbol/codes"), c(0L, 1L, 2L, 0L))
})

test_that("a launch default is written the same alone and beside any other", {
  skip_if_not_installed("Matrix")
  fixture <- prepare_fixture(store_path())
  space <- function(name) list(name = name, gene_expression = cellucid:::.feature_major(Matrix::t(fixture$gene_expression)), var = fixture$var)
  components <- list(
    dataset_id = "fixture", dataset_name = "Fixture", obs = fixture$obs,
    embeddings = c(fixture$embeddings, list(X_one = matrix(1:6 / 2, 6, 1))),
    vector_fields = list(velocity = list(X_umap = matrix(0, 6, 2))),
    modalities = list(RNA = space("RNA"), ADT = space("ADT"))
  )
  # Each argument, and the entry of uns['cellucid']['defaults'] it writes.
  given <- list(
    embedding1d = list(embedding_defaults = c("1d" = "X_one")),
    embedding2d = list(embedding_defaults = c("2d" = "X_umap")),
    embedding3d = list(embedding_defaults = list("3d" = list(key = "X_pca", columns = c(3, 1, 2)))),
    modality = list(modality = "ADT"),
    geneIdColumn = list(var_gene_id_column = "symbol"),
    latentKey = list(latent_key = "X_pca"),
    vectorFieldDefault = list(vector_field_default = "velocity"),
    obsKeys = list(obs_keys = c("cluster", "score")),
    normalizeEmbeddings = list(normalize_embeddings = FALSE),
    centroidMinPoints = list(centroid_min_points = 3)
  )
  # The defaults a plan writes, or what stopped it.
  written <- function(arguments) {
    caught <- new.env(parent = emptyenv())
    resolve <- cellucid:::.resolve_defaults
    local_mocked_bindings(.resolve_defaults = function(...) caught$defaults <- resolve(...), .package = "cellucid")
    tryCatch({
      suppressMessages(cellucid:::.plan_dataset(c(components, arguments)))
      caught$defaults
    }, error = conditionMessage)
  }
  alone <- lapply(given, written)
  for (name in names(given)) expect_identical(names(alone[[name]]), name, info = name)
  for (pair in utils::combn(names(given), 2L, simplify = FALSE)) {
    arguments <- c(given[[pair[[1L]]]], given[[pair[[2L]]]])
    if (all(names(arguments) == "embedding_defaults")) {
      arguments <- list(embedding_defaults = c(as.list(arguments[[1L]]), as.list(arguments[[2L]])))
    }
    expect_identical(written(arguments), c(alone[[pair[[1L]]]], alone[[pair[[2L]]]]), info = paste(pair, collapse = " + "))
  }
})

test_that("a default vector field is one drawn on an embedding shown when the file opens", {
  skip_if_not_installed("Matrix")
  # With no other default set.
  field <- list(vector_fields = list(velocity = list(X_umap = matrix(0, 6, 2))), vector_field_default = "velocity")
  store <- do.call(prepare_fixture_store, field)
  expect_identical(list.dirs(file.path(store, "uns/cellucid/defaults"), full.names = FALSE, recursive = FALSE), "vectorFieldDefault")
  expect_identical(store_array(file.path(store, "uns/cellucid/defaults"), "vectorFieldDefault"), "velocity")
  # X_pca is the latent space, so it is shown only because a slot names it.
  store <- prepare_fixture_store(
    embedding_defaults = c("3d" = "X_pca"),
    latent_key = "X_pca",
    vector_fields = list(drift = list(X_pca = matrix(0, 6, 3))),
    vector_field_default = "drift"
  )
  expect_identical(store_array(file.path(store, "uns/cellucid/defaults"), "vectorFieldDefault"), "drift")
  expect_identical(
    cellucid:::.best_guess_order(c("X_pca", "X_spatial", "X_other", "X_tsne")),
    c("X_tsne", "X_spatial", "X_other", "X_pca")
  )
  expect_identical(
    cellucid:::.shown_embedding_keys(
      list(X_pca = matrix(0, 2, 50), X_draw_graph_fa = matrix(0, 2, 8)),
      list(),
      NULL
    ),
    "X_draw_graph_fa"
  )
  # The R world's conventional UMAP names are the default, as Scanpy's
  # X_umap is: a SingleCellExperiment's UMAP, a Seurat object's wnn.umap.
  expect_identical(
    cellucid:::.shown_embedding_keys(
      list(X_PCA = matrix(0, 2, 50), X_TSNE = matrix(0, 2, 2), X_UMAP = matrix(0, 2, 2)),
      list(),
      NULL
    ),
    c("X_UMAP", "X_TSNE")
  )
  expect_identical(
    cellucid:::.shown_embedding_keys(
      list(X_umap = matrix(0, 2, 10), X_ref.umap = matrix(0, 2, 2), X_wnn.umap = matrix(0, 2, 3)),
      list(),
      NULL
    ),
    c("X_wnn.umap", "X_ref.umap")
  )
})

test_that("what a killed writer left is removed by the next one of the same computer and namespace", {
  parent <- tempfile("cellucid-staging-")
  dir.create(parent)
  on.exit(unlink(parent, recursive = TRUE), add = TRUE)
  target <- list(path = file.path(parent, "s.zarr"), parent = parent, zip = FALSE, zarr_format = 2L)
  # What a writer names its staging, seen while it writes; a killed one's is
  # the same with a process id that runs no more.
  staging <- NULL
  cellucid:::.write_output(target, function(store) {
    staging <<- list.files(parent, all.files = TRUE, no.. = TRUE)
    cellucid:::.ad_dict(store, "")
  })
  expect_length(staging, 1L)
  # .<name>.<computer>.<process-id namespace>.<process id>.partial, as cellucid-python names it.
  link <- if (identical(Sys.info()[["sysname"]], "Linux")) Sys.readlink("/proc/self/ns/pid") else ""
  namespace <- sub("^pid:\\[([0-9]+)\\]$", "\\1", link)
  expect_identical(staging, paste0(".s.zarr.", Sys.info()[["nodename"]], ".", namespace, ".", Sys.getpid(), ".partial"))
  unlink(target$path, recursive = TRUE)
  dead <- 999999999
  expect_true(cellucid:::.native_process_alive(Sys.getpid()))
  expect_false(cellucid:::.native_process_alive(dead))
  partial <- file.path(parent, sub(paste0(Sys.getpid(), ".partial"), paste0(dead, ".partial"), staging, fixed = TRUE))
  replaced <- sub("\\.partial$", ".replaced", partial)
  dir.create(partial)
  dir.create(replaced)

  # Another computer sharing the folder cannot ask whether that process runs.
  dir.create(target$path)
  local({
    local_mocked_bindings(.owner_host = function() "another-node", .package = "cellucid")
    cellucid:::.settle_staging(target)
  })
  expect_true(all(dir.exists(c(partial, replaced))))
  # Nor can a container of this computer, which numbers its processes on its
  # own (namespace "1" stands in for its number: the kernel gives none so).
  local({
    local_mocked_bindings(.owner_namespace = function() "1", .package = "cellucid")
    cellucid:::.settle_staging(target)
  })
  expect_true(all(dir.exists(c(partial, replaced))))
  # And what a container of this computer left is not judged here.
  theirs <- file.path(parent, paste0(".s.zarr.", Sys.info()[["nodename"]], ".1.", dead, ".partial"))
  dir.create(theirs)

  # The target gone (killed between moving the old store aside and moving the
  # new one in): the store moved aside is the only one, and is put back.
  unlink(target$path, recursive = TRUE)
  writeLines("the old store", file.path(replaced, "old"))
  cellucid:::.settle_staging(target)
  expect_identical(dir.exists(c(partial, replaced)), c(FALSE, FALSE))
  expect_identical(list.files(target$path), "old")
  # The target there: what was moved aside is of no use any more.
  dir.create(replaced)
  cellucid:::.settle_staging(target)
  expect_false(dir.exists(replaced))
  expect_identical(list.files(target$path), "old")
  expect_true(dir.exists(theirs))
})

test_that("a store that cannot be written whole is an error, and the one that was there stays", {
  parent <- tempfile("cellucid-full-")
  dir.create(parent)
  on.exit(unlink(parent, recursive = TRUE), add = TRUE)
  real <- cellucid:::.written
  held <- function(path) {
    files <- if (dir.exists(path)) list.files(path, recursive = TRUE, all.files = TRUE, full.names = TRUE) else path
    unname(tools::md5sum(files))
  }
  for (format in c("zarr", "zarr.zip")) {
    path <- file.path(parent, paste0("s.", format))
    write <- function() {
      cellucid_prepare(
        path, format = format, dataset_id = "s", dataset_name = "S", force = TRUE,
        embeddings = list(X_umap = matrix(as.numeric(1:12), 6, 2)), obs = data.frame(k = letters[1:6])
      )
    }
    write()
    before <- held(path)
    # Base R says that the disk took no more by a warning, from the write or from the close, and goes on.
    for (calls in c(1L, 4L)) {
      left <- calls
      local({
        local_mocked_bindings(.written = function(write, path) {
          left <<- left - 1L
          if (left > 0L) return(real(write, path))
          real({
            force(write)
            warning("problem writing to connection")
          }, path)
        }, .package = "cellucid")
        expect_write_refusal(write(), "write-cut")
      })
    }
    expect_identical(held(path), before)
    expect_identical(list.files(parent, all.files = TRUE, no.. = TRUE), basename(path))
    unlink(path, recursive = TRUE)
  }
  # A file replaced whole: what was there stays when the new one cannot be written.
  sets <- file.path(parent, "sets.gmt")
  cellucid_write_gmt(list(a = "CD3E"), sets)
  expect_write_refusal(cellucid:::.replace_whole(sets, function(partial) {
    writeLines("half", partial)
    warning("problem writing to connection")
  }), "write-cut")
  expect_identical(cellucid_read_gmt(sets), list(a = "CD3E"))
  expect_identical(list.files(parent, all.files = TRUE), c(".", "..", "sets.gmt"))
})

test_that("a file written again is the same file to everybody else: a link still leads to it, and who read it reads it", {
  skip_on_os("windows")
  parent <- tempfile("shared-")
  dir.create(file.path(parent, "mine"), recursive = TRUE)
  parent <- normalizePath(parent)
  sets <- file.path(parent, "sets.gmt")
  cellucid_write_gmt(list(a = "CD3E"), sets)
  Sys.chmod(sets, "640", use_umask = FALSE)
  link <- file.path(parent, "mine", "sets.gmt")
  chained <- file.path(parent, "mine", "chained.gmt")
  expect_true(all(file.symlink(c("../sets.gmt", link), c(link, chained))))
  cellucid_write_gmt(list(b = "CD3D"), chained)
  expect_identical(Sys.readlink(c(link, chained)), c("../sets.gmt", link))
  expect_identical(cellucid_read_gmt(sets), list(b = "CD3D"))
  expect_identical(file.mode(sets), as.octmode("640"))
  # A link whose file is not there yet: the file is made.
  unlink(sets)
  cellucid_write_gmt(list(c = "CD8A"), link)
  expect_identical(Sys.readlink(link), "../sets.gmt")
  expect_identical(cellucid_read_gmt(sets), list(c = "CD8A"))
  # A file that may not be written, and a link that leads nowhere but back.
  Sys.chmod(sets, "440", use_umask = FALSE)
  if (file.access(sets, 2L) != 0L) {
    expect_write_refusal(cellucid_write_gmt(list(d = "CD4"), sets), "write-not-allowed")
    expect_identical(cellucid_read_gmt(sets), list(c = "CD8A"))
  }
  loop <- file.path(parent, "mine", "loop.gmt")
  expect_true(file.symlink(loop, loop))
  expect_write_refusal(cellucid_write_gmt(list(e = "CD4"), loop), "write-link-loop")
  expect_identical(Sys.readlink(loop), loop)
  # A folder stands where the file goes, and a folder that takes no file.
  taken <- file.path(parent, "mine", "taken.gmt")
  dir.create(taken)
  expect_write_refusal(cellucid_write_gmt(list(e = "CD4"), taken), "write-not-moved")
  closed <- file.path(parent, "mine", "closed")
  dir.create(closed, mode = "0500")
  if (file.access(closed, 2L) != 0L) {
    expect_write_refusal(cellucid_write_gmt(list(e = "CD4"), file.path(closed, "s.gmt")), "write-not-allowed")
  }
  expect_identical(list.files(file.path(parent, "mine"), all.files = TRUE, no.. = TRUE), c("chained.gmt", "closed", "loop.gmt", "sets.gmt", "taken.gmt"))
  expect_identical(list.files(parent, all.files = TRUE, no.. = TRUE), c("mine", "sets.gmt"))
  # One file in place of a store of one file: the same.
  store <- file.path(parent, "s.zarr.zip")
  for (again in c(FALSE, TRUE)) {
    cellucid_prepare(
      store, format = "zarr.zip", dataset_id = "s", dataset_name = "S", force = again,
      embeddings = list(X_umap = matrix(as.numeric(1:12), 6, 2)), obs = data.frame(k = letters[1:6])
    )
    if (!again) Sys.chmod(store, "640", use_umask = FALSE)
  }
  expect_identical(file.mode(store), as.octmode("640"))
})

test_that("obs_colors writes Scanpy's colors of categorical columns, and is checked", {
  skip_if_not_installed("Matrix")
  # cluster: a factor of levels c, b, a; batch: text that repeats, a categorical
  # of x, y; barcode: unique text, a string array.
  store <- prepare_fixture_store(obs_colors = list(cluster = c("#000001", "#000002", "#000003"), batch = c("#0000aa", "#0000bb", "#0000cc")))
  expect_identical(store_array(store, "uns/cluster_colors"), c("#000001", "#000002", "#000003"))
  expect_identical(store_json(store, "uns/cluster_colors/.zattrs")$`encoding-type`, "string-array")
  # A longer list is kept as it is (Scanpy colors with its first ones).
  expect_identical(store_array(store, "uns/batch_colors"), c("#0000aa", "#0000bb", "#0000cc"))
  expect_setequal(list.dirs(file.path(store, "uns"), full.names = FALSE, recursive = FALSE), c("cellucid", "title", "cluster_colors", "batch_colors"))
  none <- prepare_fixture_store(obs_colors = list())
  expect_false(dir.exists(file.path(none, "uns/cluster_colors")))
  refusals <- list(
    list(list(cluster = c("#000001")), "argument-obs-colors-form"),
    list(list(barcode = c("#1", "#2", "#3", "#4", "#5", "#6")), "argument-obs-colors-form"),
    list(list(score = "#1"), "argument-obs-colors-form"),
    list(list(nope = "#1"), "argument-obs-colors-column"),
    list(list(cluster = 1:3), "argument-obs-colors-list"),
    list(list(cluster = c("#000001", "red", "#000003")), "argument-obs-colors-form"),
    list(list(cluster = c("#1", NA, "#3")), "argument-obs-colors-list"),
    list(c(cluster = "#1"), "argument-obs-colors"),
    list(list("#1"), "argument-obs-colors")
  )
  for (refusal in refusals) {
    path <- store_path()
    args <- prepare_fixture(path)
    args$obs_colors <- refusal[[1L]]
    expect_argument_refusal(suppressMessages(do.call(cellucid_prepare, args)), refusal[[2L]])
    expect_false(file.exists(path))
  }
})

test_that("descriptive text is written trimmed, an identifier still refused for a space at either end", {
  skip_if_not_installed("Matrix")
  # A space typed at either end of a name, description, citation text or
  # source name is removed, as the web app reads such text and
  # cellucid-python writes it; a space inside stays.
  store <- prepare_fixture_store(
    dataset_name = " PBMC  3k ", dataset_description = "One paragraph. \n",
    citation_text = "﻿Smith J. A study. 2024. ", citation_url = "https://doi.org/10.1/x",
    source_name = "GEO\t", source_url = "https://example.org/"
  )
  expect_identical(store_array(store, "uns/cellucid/name"), "PBMC  3k")
  expect_identical(store_array(store, "uns/cellucid/description"), "One paragraph.")
  expect_identical(store_array(store, "uns/cellucid/citation/text"), "Smith J. A study. 2024.")
  expect_identical(store_array(store, "uns/cellucid/source/name"), "GEO")
  expect_argument_refusal(prepare_fixture_store(dataset_name = "   "), "argument-text")
  expect_argument_refusal(prepare_fixture_store(dataset_id = "pbmc "), "argument-identifier")
})
