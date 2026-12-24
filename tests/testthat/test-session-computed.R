# Computed results in R (R/session-computed.R): the golden history's results
# written by their structure on R objects -- cellucid-python's
# tests/test_session_computed.py, case for case. The golden fixture and the
# small synthesized sessions are helper-golden-session.R's and
# helper-session-files.R's; the rest of the session format is test-sessions.R's.

# =============================================================================
# Computed results (R/session-computed.R)
# =============================================================================
#
# A session names the results of the computations its dataset was shown with
# (a clustering, an embedding, a neighbor graph, QC columns, a gene
# selection, PCA's scores, loadings and record) and carries their values
# beside its history when it was saved with them. The golden history holds
# one result of every structure a method writes (the web app's own kernels
# computed them) at the tips of eight branches, "Computed", "Prepare",
# "Trajectory" (from the tip of "Computed", whose results it holds too),
# "Embeddings" (from the tip of "Trajectory", likewise), "Clustering" (from the
# tip of "Embeddings"), "Cut" (from the tip of "Clustering", its leiden_R
# replacing the sub-clustering's, applied with overwrite), "Quality" (from
# the tip of "Cut": doublets, layout quality, the label tools, batch mixing
# and condition enrichment) and "Integration" (from the PCA of "Prepare": the
# corrections for batches, clusters on a corrected graph and how the batches
# mix before and after): each is written by its structure on the object's cells or genes, as
# history_golden.expected.json's computed.elements says (what the web app's
# copy and cellucid-python write too), on a SingleCellExperiment and on a
# Seurat object. The MuData golden holds a modality's results. Then the rules
# the goldens do not hold, on small sessions, and the structure table.

computed_expected <- function() golden_expected()$computed
golden_tips <- c("Computed", "Prepare", "Trajectory", "Embeddings", "Clustering", "Cut", "Quality", "Integration")

# Whether the shared sequence applies a tip with overwrite (the cut's leiden_R over the sub-clustering's).
golden_overwrite <- function(branch) {
  applied <- Filter(function(entry) isTRUE(entry$applied) && identical(entry$branch, branch), golden_expected()$apply$sequence)
  isTRUE(applied[[1L]]$overwrite)
}

computed_rows <- function(plan) {
  rows <- plan$rows[plan$rows$kind == "computed", ]
  stats::setNames(rows$status, rows$name)
}

# A categorical column of the object as expected.json says (`relabel`: the categories the session renames).
expect_golden_labels <- function(table, name, want, relabel = NULL) {
  column <- table[[sub("^obs/", "", name)]]
  categories <- unlist(want$categories)
  if (!is.null(relabel)) categories[match(names(relabel), categories)] <- unname(relabel)
  expect_s3_class(column, "factor")
  expect_identical(levels(column), categories, info = name)
  codes <- unlist(want$codes)
  expect_identical(as.integer(column) - 1L, ifelse(codes < 0L, NA_integer_, codes), info = name)
}

# How the golden checks read a SingleCellExperiment and a Seurat object.
sce_reader <- function(applied) {
  list(
    obs = function() SummarizedExperiment::colData(applied),
    embedding = function(key) SingleCellExperiment::reducedDim(applied, cellucid:::.computed_reduction_name(key, "sce")),
    record = function(key) S4Vectors::metadata(applied)[[key]]
  )
}
seurat_reader <- function(applied) {
  list(
    obs = function() methods::slot(applied, "meta.data"),
    embedding = function(key) unname(methods::slot(methods::slot(applied, "reductions")[[sub("^X_", "", key)]], "cell.embeddings")),
    record = function(key) methods::slot(applied, "misc")[[key]]
  )
}

# The golden's tips applied one after the other, as the shared sequence applies them (the cut's with
# overwrite): their plans' computed rows, and the object. What the cut replaces is the sub-clustering's until then,
# and the dendrogram of the sub-clustering's groups, which the cut's apply takes off the object, is there until then;
# from the cut on the object holds none, so no record of groups contradicts the column it names.
apply_golden_tips <- function(object, reader) {
  rows <- character()
  for (branch in golden_tips) {
    applied <- cellucid_apply_session(object, golden(), branch = branch, dry_run = FALSE, overwrite = golden_overwrite(branch))
    expect_true(attr(applied, "cellucid_apply_report")$applied, info = branch)
    rows <- c(rows, computed_rows(attr(applied, "cellucid_apply_report")$plan))
    object <- applied
    removed <- unlist(lapply(computed_expected()$removed, names), use.names = FALSE)
    if (branch == "Clustering") {
      for (replaced in computed_expected()$replaced) {
        expect_golden_labels(reader(object)$obs(), "obs/leiden_R", replaced[["obs/leiden_R"]])
        expect_equal(reader(object)$record("leiden_R"), expected_value(replaced[["uns/leiden_R"]]$value), tolerance = 0)
      }
      for (gone in computed_expected()$removed) {
        tree <- gone[["uns/dendrogram_leiden_R"]]$value
        expect_equal(reader(object)$record("dendrogram_leiden_R"), expected_value(tree), tolerance = 0)
        expect_setequal(unlist(tree$categories_ordered), levels(reader(object)$obs()$leiden_R))
      }
    }
    if (branch %in% c("Cut", "Quality", "Integration")) {
      expect_identical(removed, "uns/dendrogram_leiden_R")
      expect_null(reader(object)$record("dendrogram_leiden_R"))
      expect_length(levels(reader(object)$obs()$leiden_R), 13L)
    }
  }
  list(rows = rows, object = object)
}

# The golden dataset's SingleCellExperiment and Seurat object with every tip applied, made once a process: the tests
# read them, and R copies what one changes.
golden_sce_applied <- function() golden_once("tips-sce", function() apply_golden_tips(golden_sce(), sce_reader))
golden_seurat_applied <- function() golden_once("tips-seurat", function() apply_golden_tips(golden_seurat(), seurat_reader))

# The Seurat object of the golden dataset (its counts, obs and umap), its assay of the class SeuratObject makes, or
# what `assay` makes of the counts.
golden_seurat <- function(assay = identity) {
  dataset <- golden_expected()$dataset
  cells <- unlist(dataset$obs_names)
  genes <- unlist(dataset$var_names)
  metadata <- data.frame(row.names = cells)
  for (name in names(dataset$obs)) {
    categories <- unlist(dataset$obs[[name]]$categories)
    metadata[[name]] <- factor(categories[unlist(dataset$obs[[name]]$codes) + 1L], levels = categories)
  }
  object <- suppressWarnings(SeuratObject::CreateSeuratObject(counts = assay(golden_counts(dataset$X, genes, cells)), meta.data = metadata))
  # The session was saved on these columns alone (a Seurat object adds its own counts columns and identity).
  umap <- golden_umap(dataset)
  dimnames(umap) <- list(cells, c("umap_1", "umap_2"))
  object[["umap"]] <- suppressWarnings(SeuratObject::CreateDimReducObject(embeddings = umap, key = "umap_", assay = "RNA"))
  object
}

test_that("the golden session carries its computed results", {
  session <- golden()
  expected <- computed_expected()
  expect_identical(session$scope$intermediates, "include")
  carried <- session$computed
  expect_setequal(names(carried), vapply(expected$results, function(result) paste(result$id, result$code), ""))
  for (result in expected$results) {
    held <- carried[[paste(result$id, result$code)]]
    expect_identical(list(held$id, held$code), list(result$id, result$code))
    # A result of every cell has no scope's cells; the others are of the golden computations' cells.
    if (is.null(result$scope)) {
      expect_null(held$cells)
    } else {
      expect_identical(result$scope, expected$scope$digest)
      expect_identical(as.double(held$cells), as.double(unlist(expected$scope$cells)))
    }
    if (!result$carried) {
      expect_null(held$elements)
    } else {
      expect_identical(names(held$elements), unlist(result$keys))
    }
  }
  history <- cellucid_history(session)
  # The tips mount the results, Computed's, then Prepare's, then those Trajectory adds to Computed's, then those
  # Embeddings adds to Trajectory's, those Clustering adds to Embeddings', the cut, Quality's, and those Integration
  # adds to Prepare's.
  tips <- unique(unlist(lapply(golden_tips, function(branch) {
    vapply(cellucid_step_state(history, cellucid_branch(history, branch)$tip)$computed$results, function(result) result$id, "")
  })))
  expect_identical(tips, vapply(expected$results, function(result) result$id, ""))
  expect_identical(length(cellucid_step_state(history, history$head_id)$computed$results), 0L)
})

test_that("the computed results are written by structure on a SingleCellExperiment's cells and genes", {
  skip_without_sce()
  expected <- computed_expected()
  object <- golden_sce()
  plan <- cellucid_apply_session(object, golden(), branch = "Computed")
  rows <- computed_rows(plan)
  expect_identical(plan$rows$note[plan$rows$name == "obs/leiden_r0.5"], expected$recipe_only_notes$final)
  expect_identical(as.list(cellucid:::.computed_recipe_only_notes), expected$recipe_only_notes)
  # A dry run writes nothing.
  expect_false("leiden_2" %in% names(SummarizedExperiment::colData(object)))
  tips <- golden_sce_applied()
  recipe_only <- unlist(lapply(Filter(function(result) !result$carried, expected$results), function(result) unlist(result$keys)))
  removed <- unlist(lapply(expected$removed, names), use.names = FALSE)
  expect_setequal(names(tips$rows)[tips$rows == "write"], c(names(expected$elements), removed))
  expect_setequal(names(tips$rows)[tips$rows == "remove"], removed)
  expect_setequal(names(tips$rows)[tips$rows == "not-applied"], c(recipe_only, removed))
  applied <- tips$object
  # Each element's values in its home: the round-trip driver's rds-sce case (test-anndata-round-trip.R). A recipe-only
  # result has no values to write.
  expect_false("leiden_r0.5" %in% names(SummarizedExperiment::colData(applied)))
  # PCA and t-SNE are scater's reducedDims PCA and TSNE, any other embedding (ForceAtlas2's in 2D and 3D among them:
  # scater names none) its key without X_, and the selection is rowData's only (a SingleCellExperiment keeps no
  # variable features).
  expect_true(all(c("PCA", "TSNE", "umap_2", "draw_graph_fa", "draw_graph_fa_3d") %in% SingleCellExperiment::reducedDimNames(applied)))
  expect_false(any(c("tsne", "DRAW_GRAPH_FA") %in% SingleCellExperiment::reducedDimNames(applied)))
  # A density is a column of colData, its record and the layouts' in metadata, as scanpy keeps them in obs and uns.
  densities <- grep("^obs/.*_density", names(expected$elements), value = TRUE)
  expect_identical(sort(densities), c("obs/draw_graph_fa_3d_density_leiden_2", "obs/tsne_density_leiden_2", "obs/umap_density"))
  expect_true(all(sub("^obs/", "", densities) %in% names(SummarizedExperiment::colData(applied))))
  records <- c("tsne", "tsne_neighbors", "draw_graph", "draw_graph_3d", paste0(sub("^obs/", "", densities), "_params"))
  expect_true(all(records %in% names(S4Vectors::metadata(applied))))
  # The record: each result written, with its recipe and the elements of it the object holds.
  expect_identical(lapply(cellucid_computed_applied(applied), cellucid:::.computed_record_json), expected$record)
  # The viewer shows the object again as the session showed it: the embedding and the graph where it reads them.
  view <- cellucid:::.session_view(applied, list())
  expect_true(all(c("X_umap", "X_umap_2", "X_pca", "X_tsne", "X_draw_graph_fa", "X_draw_graph_fa_3d") %in% names(view$obsm)))
  # Again: every element is there from its result already, and nothing is written, but the first tip, which the later
  # ones go on from, calls a cluster by its own number that they named.
  again <- character()
  for (branch in golden_tips) {
    plan <- cellucid_apply_session(applied, golden(), branch = branch)
    writes <- plan$rows[!plan$rows$status %in% c("unchanged", "not-applied"), ]
    expect_identical(paste(writes$kind, writes$name), if (branch == "Computed") "categories-renamed 7" else character(), info = branch)
    again <- c(again, computed_rows(plan))
  }
  expect_setequal(names(again)[again == "unchanged"], names(expected$elements))
})

test_that("the computed results are written into a Seurat object: meta.data, feature metadata, reductions, graphs, misc", {
  skip_without_seurat()
  tips <- golden_seurat_applied()
  removed <- unlist(lapply(computed_expected()$removed, names), use.names = FALSE)
  # A layer is an Assay5's alone, which SeuratObject 4 does not have (the next test).
  elements <- setdiff(names(computed_expected()$elements), if (!seurat_v5()) "layers/decontXcounts")
  expect_setequal(names(tips$rows)[tips$rows == "write"], c(elements, removed))
  expect_setequal(names(tips$rows)[tips$rows == "remove"], removed)
  applied <- tips$object
  # Each element's values in its home, and Seurat's calls on them: the round-trip driver's rds-seurat case.
  expect_false("leiden_r0.5" %in% names(methods::slot(applied, "meta.data")))
  expect_s4_class(methods::slot(applied, "graphs")[["connectivities"]], "Graph")
  # The layouts are the reductions tsne, draw_graph_fa and draw_graph_fa_3d, each density a meta.data column, their
  # records in misc.
  expect_true(all(c("tsne", "umap_2", "draw_graph_fa", "draw_graph_fa_3d") %in% names(methods::slot(applied, "reductions"))))
  densities <- c("tsne_density_leiden_2", "umap_density", "draw_graph_fa_3d_density_leiden_2")
  expect_true(all(densities %in% names(methods::slot(applied, "meta.data"))))
  records <- c("tsne", "tsne_neighbors", "draw_graph", "draw_graph_3d", paste0(densities, "_params"))
  expect_true(all(records %in% names(methods::slot(applied, "misc"))))
  expect_identical(length(cellucid_computed_applied(applied)), length(computed_expected()$record))
  # The selection is the assay's variable features, which it had none of; PCA is the reduction pca of the assay.
  marked <- unlist(golden_expected()$dataset$var_names)[unlist(computed_expected()$elements[["var/highly_variable"]]$values)]
  expect_setequal(SeuratObject::VariableFeatures(applied), marked)
  expect_identical(methods::slot(methods::slot(applied, "reductions")[["pca"]], "assay.used"), "RNA")
})

test_that("a layer an assay has no place for is said with what to do, which then writes it", {
  skip_without_seurat()
  data <- golden_seurat(SeuratObject::CreateAssayObject)
  planned <- function(data) {
    rows <- cellucid_apply_session(data, golden(), branch = "Quality")$rows
    rows[rows$kind == "computed" & rows$name == "layers/decontXcounts", ]
  }
  row <- planned(data)
  expect_identical(row$status, "not-applied")
  # The R code the note gives, in the order it is to be run.
  code <- regmatches(row$note, gregexpr("install[.]packages\\([^)]*\\)|data\\[\\[.*\\)(?=[.]$)", row$note, perl = TRUE))[[1L]]
  if (!seurat_v5()) {
    expect_identical(code[[1L]], "install.packages(\"SeuratObject\")")
    expect_null(methods::getClassDef("Assay5", package = "SeuratObject"))
    return(invisible())
  }
  expect_length(code, 1L)
  suppressWarnings(eval(parse(text = code)))
  expect_identical(planned(data)$status, "write")
})

test_that("the reference mapping lands as each object keeps its kinds: a factor, numbers, two reductions and a record of matrices", {
  skip_without_sce()
  skip_without_seurat()
  expected <- computed_expected()
  mapping <- Filter(function(result) identical(result$method, "ingest"), expected$record)[[1L]]
  keys <- sub("^[a-z]+/", "", unlist(mapping$keys))
  names(keys) <- c("labels", "confidence", "projection", "placement", "record")
  grids <- expected$elements[[paste0("uns/", keys[["record"]])]]$value$density
  for (read in list(sce_reader(golden_sce_applied()$object), seurat_reader(golden_seurat_applied()$object))) {
    obs <- read$obs()
    mapped <- !is.na(obs[[keys[["labels"]]]])
    expect_identical(sum(mapped), length(unlist(expected$scope$cells)))
    expect_identical(levels(obs[[keys[["labels"]]]]), unlist(expected$elements[[paste0("obs/", keys[["labels"]])]]$categories))
    confidence <- obs[[keys[["confidence"]]]]
    expect_true(is.double(confidence) && all(confidence[mapped] >= 0 & confidence[mapped] <= 1) && all(is.na(confidence[!mapped])))
    expect_identical(dim(read$embedding(keys[["projection"]])), c(length(mapped), as.integer(mapping$recipe$params$n_pcs)))
    expect_identical(dim(read$embedding(keys[["placement"]])), c(length(mapped), 2L))
    # Each density grid a matrix of 64 rows of the second axis's bins, row by row as the session holds it.
    record <- read$record(keys[["record"]])
    for (side in c("reference", "query")) {
      expect_identical(dim(record$density[[side]]), c(64L, 64L), info = side)
      expect_identical(as.double(t(record$density[[side]])), as.double(unlist(grids[[side]]$values)), info = side)
    }
  }
})

test_that("a correction for batches rebuilds from its two tables: a gene's value times its batch's scale, plus its stratum's shift", {
  skip_without_sce()
  skip_without_seurat()
  expected <- computed_expected()
  combat <- Filter(function(result) identical(result$method, "combat"), expected$record)[[1L]]
  genes <- unlist(golden_expected()$dataset$var_names)
  # The counts and the cells' own labels, as they were when ComBat ran (the apply renames a category after).
  object <- golden_sce()
  counts <- as.matrix(SummarizedExperiment::assay(object))
  kinds <- as.character(SummarizedExperiment::colData(object)$cell_type)
  # The genes' tables and the loadings in each object's own homes.
  sce <- golden_sce_applied()$object
  seurat <- golden_seurat_applied()$object
  homes <- list(
    list(reader = sce_reader(sce), genes = function(key) SummarizedExperiment::rowData(sce)[[key]],
         loadings = attr(SingleCellExperiment::reducedDim(sce, cellucid:::.computed_reduction_name("X_pca_combat", "sce")), "rotation")),
    list(reader = seurat_reader(seurat), genes = function(key) methods::slot(seurat, "misc")[[key]],
         loadings = methods::slot(methods::slot(seurat, "reductions")[[cellucid:::.computed_reduction_name("X_pca_combat", "seurat")]], "feature.loadings"))
  )
  for (home in homes) {
    obs <- home$reader$obs()
    on <- !is.na(obs$leiden_bbknn)
    scale <- as.matrix(home$genes("combat_scale"))
    shift <- as.matrix(home$genes("combat_shift"))
    said <- home$reader$record("pca_combat")$combat
    expect_identical(colnames(scale), as.character(unlist(said$batches)))
    expect_identical(colnames(shift), as.character(unlist(said$strata)))
    corrected <- !is.na(scale[, 1L])
    values <- log1p(t(t(counts[, on]) / colSums(counts[, on])) * combat$recipe$params$target_sum)[corrected, ]
    batch <- as.character(obs$sample)[on]
    rebuilt <- values * scale[corrected, batch] + shift[corrected, paste(batch, kinds[on], sep = " & ")]
    # The components are of the rebuilt values, centered, on the loadings.
    components <- crossprod(rebuilt - rowMeans(rebuilt), home$loadings[match(genes[corrected], rownames(home$loadings)), ])
    computed <- home$reader$embedding("X_pca_combat")
    expect_equal(unname(components), unname(as.matrix(computed)[on, ]), tolerance = 1e-4)
  }
})

test_that("Harmony's record says each batch's cells and how far they moved, from the components it corrected", {
  skip_without_sce()
  skip_without_seurat()
  for (reader in list(sce_reader(golden_sce_applied()$object), seurat_reader(golden_seurat_applied()$object))) {
    obs <- reader$obs()
    on <- !is.na(obs$leiden_bbknn)
    batches <- reader$record("harmony")$batches
    names <- as.character(unlist(batches$name))
    batch <- factor(as.character(obs$sample)[on], levels = names)
    expect_identical(as.integer(unlist(batches$cells)), as.integer(table(batch)))
    before <- unname(as.matrix(reader$embedding("X_pca")))[on, ]
    distance <- sqrt(rowSums((unname(as.matrix(reader$embedding("X_pca_harmony")))[on, ] - before)^2))
    # A share of the space's spread: its cells' root mean square distance from its mean.
    spread <- sqrt(mean(rowSums(sweep(before, 2L, colMeans(before))^2)))
    expect_equal(as.double(unlist(batches$moved)), unname(as.vector(tapply(distance, batch, mean))) / spread, tolerance = 1e-4)
  }
})

test_that("an object that holds its own X_pca takes neither PCA's loadings nor its record", {
  skip_without_sce()
  skip_without_seurat()
  # expected.json's apply.with: the Prepare tip on a fresh object that holds obsm['X_pca'] of its own, in the three writers.
  entry <- golden_expected()$apply$with
  expect_identical(entry$holds, list(obsm = list("X_pca")))
  sce <- golden_sce()
  SingleCellExperiment::reducedDim(sce, "PCA") <- matrix(1, ncol(sce), 2L)
  seurat <- golden_seurat()
  own <- matrix(1, ncol(seurat), 2L, dimnames = list(colnames(seurat), c("PC_1", "PC_2")))
  seurat[["pca"]] <- suppressWarnings(SeuratObject::CreateDimReducObject(embeddings = own, key = "PC_", assay = "RNA"))
  for (object in list(sce, seurat)) {
    plan <- cellucid_apply_session(object, golden(), history = entry$history, branch = entry$branch, step = entry$step)
    expect_identical(list(plan$history, plan$branch, plan$step), unname(entry$expect))
    expect_identical(as_json_value(lapply(plan$requires, as.list)), entry$requires)
    expect_identical(as_json_value(plan_rows(plan)), entry$rows)
    applied <- cellucid_apply_plan(plan)
    expect_identical(attr(applied, "cellucid_apply_report")$applied, entry$applied)
    if (methods::is(applied, "Seurat")) {
      pca <- methods::slot(applied, "reductions")[["pca"]]
      expect_identical(list(unname(methods::slot(pca, "cell.embeddings")), nrow(methods::slot(pca, "feature.loadings")), methods::slot(pca, "stdev")),
                       list(unname(own), 0L, numeric()))
      expect_null(methods::slot(applied, "misc")[["pca"]])
    } else {
      expect_identical(SingleCellExperiment::reducedDim(applied, "PCA", withDimnames = FALSE), matrix(1, ncol(sce), 2L))
      expect_null(S4Vectors::metadata(applied)[["pca"]])
    }
  }
})

test_that("the follows rule and the eigenvalues' with rule give the shared rows on a SingleCellExperiment and a Seurat object", {
  skip_without_sce()
  skip_without_seurat()
  # expected.json's apply.follows: the trajectory's tip (or the merge after it) on a fresh object, one that holds a
  # column or a diffusion map of its own under the key where the case says. A graph of groups and its sizes are
  # written only where their column, as the apply leaves it, holds the categories they were computed by; the
  # eigenvalues only with their eigenvectors. The computed rows are the web app's and cellucid-python's.
  cases <- golden_expected()$apply$follows
  expect_gt(length(cases), 0L)
  # What an object holds of its own: an obs column (its stored clustering's values under the key), a diffusion map.
  holding <- function(object, holds) {
    seurat <- methods::is(object, "Seurat")
    for (key in unlist(holds$obs)) {
      if (seurat) object[[key]] <- object[["leiden"]][[1L]] else SummarizedExperiment::colData(object)[[key]] <- object$leiden
    }
    for (key in unlist(holds$obsm)) {
      own <- matrix(1, ncol(object), 2L, dimnames = list(colnames(object), c("DC_1", "DC_2")))
      if (seurat) {
        object[[cellucid:::.computed_reduction_name(key, "seurat")]] <- suppressWarnings(SeuratObject::CreateDimReducObject(embeddings = own, key = "DC_", assay = "RNA"))
      } else {
        SingleCellExperiment::reducedDim(object, cellucid:::.computed_reduction_name(key, "sce")) <- own
      }
    }
    object
  }
  for (entry in cases) {
    for (object in list(golden_sce(), golden_seurat())) {
      plan <- cellucid_apply_session(holding(object, entry$holds), golden(), history = entry$history, branch = entry$branch, step = entry$step)
      expect_identical(list(plan$history, plan$branch, plan$step), unname(entry$expect), info = entry$name)
      expect_identical(Filter(function(row) identical(row$kind, "computed"), as_json_value(plan_rows(plan))), entry$rows, info = entry$name)
    }
  }
})

test_that("a cell and cells are written as the shared cell references say", {
  # computed_cell_refs.json: a result's cell is its row among the object's cells, from 0 (scanpy's iroot), its cells
  # the object's names of them in their order (Palantir's waypoints). An R object is in its cells' original order,
  # so the row is the position; the browser's copy of a priority-ordered file holds the fixture's other rows.
  refs <- jsonlite::read_json(testthat::test_path("fixtures", "computed_cell_refs.json"), simplifyVector = FALSE)
  expect_shared_file("tests/testthat/fixtures/computed_cell_refs.json", "tests/fixtures/computed-cell-refs.json")
  names <- unlist(refs$obs_names)
  for (element in refs$elements) {
    if (identical(element$structure, "uns.cell")) {
      written <- cellucid:::.computed_cell(list(literals = list(form = "cell", cell = element$position)), length(names), element$key)
      expect_identical(written, as.integer(refs$original[[element$key]]))
    } else {
      written <- cellucid:::.computed_cells(list(parts = list(values = as.double(unlist(element$positions)))), names, element$key)
      expect_identical(written, unlist(refs$original[[element$key]]))
    }
  }
})

test_that("a cell named by its row is the same cell once the order is restored", {
  # A row names a cell only in the order it was written in: the file's own iroot and a cell its record of computed
  # results names, at the file's priority rows (computed_cell_refs.json's priority), name the same cells once
  # cellucid_restore_original_order() puts the rows back; cells named by name stay.
  refs <- jsonlite::read_json(testthat::test_path("fixtures", "computed_cell_refs.json"), simplifyVector = FALSE)
  names <- unlist(refs$obs_names)
  rows <- as.double(unlist(refs$priority$rows))
  stored <- refs$priority
  record <- list(
    priority = list(seed = refs$seed, specVersion = 1L, nObs = refs$n, levels = cellucid:::.prefix_levels(refs$n)),
    # As an importer carries an AnnData's uns['cellucid']['computed']: JSON text.
    computed = as.character(jsonlite::toJSON(list(list(id = strrep("0", 64), code = "", method = "dpt", recipe = setNames(list(), character()), keys = list("uns/iroot_2"))), auto_unbox = TRUE))
  )
  uns <- list(iroot = as.integer(stored$iroot), iroot_2 = as.double(stored$iroot), palantir_waypoints = unlist(stored$palantir_waypoints))
  obs <- data.frame(cellucid_original_position = rows, row.names = names[rows + 1])
  objects <- list(`data frame` = obs)
  if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
    objects$SingleCellExperiment <- SingleCellExperiment::SingleCellExperiment(colData = obs)
  }
  for (kind in names(objects)) {
    object <- cellucid:::.object_with_uns(cellucid:::.object_with_record(objects[[kind]], record), uns)
    back <- cellucid_restore_original_order(object)
    cells <- if (is.data.frame(back)) rownames(back) else colnames(back)
    expect_identical(cells, names, info = kind)
    expect_identical(cellucid:::.object_uns(back, "iroot"), as.integer(refs$original$iroot), info = kind)
    expect_identical(cellucid:::.object_uns(back, "iroot_2"), as.double(refs$original$iroot), info = kind)
    expect_identical(cellucid:::.object_uns(back, "palantir_waypoints"), unlist(refs$original$palantir_waypoints), info = kind)
  }
})

test_that("a key the object holds in another letter case is never written over", {
  skip_without_sce()
  # The shared row (computed_folded_row.json: an AnnData holding obsm['x_pca']). R reads a reducedDim
  # as X_<name>, so the clash here is a reducedDim Pca, obsm['X_Pca'].
  folded <- jsonlite::read_json(testthat::test_path("fixtures", "computed_folded_row.json"), simplifyVector = FALSE)
  expect_shared_file("tests/testthat/fixtures/computed_folded_row.json", "tests/fixtures/computed-folded-row.json")
  object <- golden_sce()
  SingleCellExperiment::reducedDim(object, "Pca") <- matrix(1, ncol(object), 2L)
  plan <- cellucid_apply_session(object, golden(), branch = folded$branch)
  rows <- Filter(function(row) row$name %in% vapply(folded$rows, function(item) item$name, ""), as_json_value(plan_rows(plan)))
  want <- lapply(folded$rows, function(row) {
    if (!is.null(row$note)) row$note <- sub("obsm['x_pca']", "obsm['X_Pca']", row$note, fixed = TRUE)
    row
  })
  expect_identical(rows, want)
  expect_identical(SingleCellExperiment::reducedDimNames(cellucid_apply_plan(plan)), c("umap", "Pca"))
})

# The MuData golden: one history over a dataset of two modalities, rna on every cell and adt on 500 of
# them (QC metrics and PCA on rna, then gene selection on adt, then neighbors of rna's components and PAGA by
# rna's own cell types).
mudata_path <- function(name) golden_path(paste0("history_golden_mudata", name))
mudata_expected <- function() jsonlite::read_json(mudata_path(".expected.json"), simplifyVector = FALSE)

# Each modality's own cell columns, as R keeps a modality's: <key>_<modality> in the object's one cell frame,
# NA on a cell the modality did not measure.
mudata_modality_columns <- function(dataset) {
  cells <- unlist(dataset$obs_names)
  columns <- list()
  for (modality in names(dataset$mod)) {
    measured <- match(cells, unlist(dataset$mod[[modality]]$obs_names))
    for (key in names(dataset$mod[[modality]]$obs)) {
      column <- dataset$mod[[modality]]$obs[[key]]
      categories <- unlist(column$categories)
      columns[[paste0(key, "_", modality)]] <- factor(categories[unlist(column$codes)[measured] + 1L], levels = categories)
    }
  }
  columns
}

# The MuData golden's dataset as a SingleCellExperiment: rna the main experiment, adt an altExp (on every
# cell: a SingleCellExperiment's altExps have its cells; the cells adt did not measure hold zeros).
mudata_sce <- function() {
  dataset <- mudata_expected()$dataset
  object <- golden_sce(c(dataset[c("obs_names", "obs", "obsm")], list(X = dataset$mod$rna$X, var_names = dataset$mod$rna$var_names)))
  for (name in names(columns <- mudata_modality_columns(dataset))) SummarizedExperiment::colData(object)[[name]] <- columns[[name]]
  SingleCellExperiment::mainExpName(object) <- "rna"
  adt <- dataset$mod$adt
  measured <- golden_counts(adt$X, unlist(adt$var_names), unlist(adt$obs_names))
  counts <- Matrix::Matrix(0, nrow(measured), ncol(object), sparse = TRUE, dimnames = list(rownames(measured), colnames(object)))
  counts[, colnames(measured)] <- measured
  SingleCellExperiment::altExp(object, "adt") <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = counts))
  object
}

# ... and as a Seurat object of two assays, adt over the cells it measured:
# an assay over some of the cells is an Assay5, which SeuratObject 4 does not have.
mudata_seurat <- function() {
  dataset <- mudata_expected()$dataset
  cells <- unlist(dataset$obs_names)
  metadata <- data.frame(row.names = cells)
  for (name in names(dataset$obs)) {
    categories <- unlist(dataset$obs[[name]]$categories)
    metadata[[name]] <- factor(categories[unlist(dataset$obs[[name]]$codes) + 1L], levels = categories)
  }
  for (name in names(columns <- mudata_modality_columns(dataset))) metadata[[name]] <- columns[[name]]
  rna <- dataset$mod$rna
  object <- suppressWarnings(SeuratObject::CreateSeuratObject(golden_counts(rna$X, unlist(rna$var_names), cells), assay = "rna", meta.data = metadata))
  adt <- dataset$mod$adt
  object[["adt"]] <- SeuratObject::CreateAssay5Object(counts = golden_counts(adt$X, unlist(adt$var_names), unlist(adt$obs_names)))
  umap <- golden_umap(dataset)
  dimnames(umap) <- list(cells, c("umap_1", "umap_2"))
  object[["umap"]] <- suppressWarnings(SeuratObject::CreateDimReducObject(embeddings = umap, key = "umap_", assay = "rna"))
  object
}

test_that("a modality's results go where R keeps a modality's: its cell columns named after it, its genes' columns in its feature metadata", {
  skip_without_sce()
  skip_without_seurat()
  skip_if(!seurat_v5(), "SeuratObject 5 is not installed (the adt assay covers some of the cells, an Assay5)")
  expected <- mudata_expected()
  session <- cellucid_read_session(mudata_path(".cellucid-session"))
  expect_identical(session$sha256, expected$sha256)
  for (name in c(".cellucid-session", ".expected.json")) {
    expect_shared_file(file.path("tests", "testthat", "fixtures", "history_golden", paste0("history_golden_mudata", name)),
                       file.path("tests", "fixtures", paste0("history-golden-mudata", name)))
  }
  elements <- expected$computed$elements
  for (object in list(mudata_sce(), mudata_seurat())) {
    seurat <- methods::is(object, "Seurat")
    for (entry in expected$apply$sequence) {
      plan <- cellucid_apply_session(object, session, history = entry$history, branch = entry$branch, step = entry$step, overwrite = entry$overwrite)
      expect_identical(list(plan$history, plan$branch, plan$step), unname(entry$expect))
      # The tip colors by cell_type, which the dataset is asked for (the expected file's requires is the
      # session header's, which names no field).
      expect_identical(as_json_value(lapply(plan$requires, as.list)), list(obs = list("cell_type"), var = list()))
      expect_identical(as_json_value(plan_rows(plan)), entry$rows, info = entry$name)
      object <- cellucid_apply_plan(plan)
      expect_identical(attr(object, "cellucid_apply_report")$applied, entry$applied, info = entry$name)
    }
    expect_identical(lapply(cellucid_computed_applied(object), cellucid:::.computed_record_json), expected$computed$record)
    # A modality's cell columns: the object's one cell frame, <key>_<modality>.
    obs <- if (seurat) methods::slot(object, "meta.data") else SummarizedExperiment::colData(object)
    var <- function(modality) {
      if (seurat) object[[modality]][[]] else SummarizedExperiment::rowData(if (modality == "rna") object else SingleCellExperiment::altExp(object, modality))
    }
    # The cells the proteins were not measured in have no value of theirs.
    on_cells <- function(name, wanted, n) round_trip_on_cells(name, wanted, n, list(expected = expected))
    for (name in names(elements)) {
      element <- elements[[name]]
      key <- sub("^[a-z]+:[a-z]+/", "", name)
      if (identical(element$structure, "layers.normalized")) {
        layer <- if (seurat) SeuratObject::LayerData(object[[element$modality]], key) else
          SummarizedExperiment::assay(SingleCellExperiment::altExp(object, element$modality), key)
        wanted <- expected_rows(element$rows, as.integer(unlist(element$shape))[[2L]])
        expect_equal(unname(t(as.matrix(layer))), on_cells(name, wanted, ncol(layer)), tolerance = 0, info = name)
      } else if (startsWith(element$structure, "obs.")) {
        expect_equal(obs[[paste0(key, "_", element$modality)]], on_cells(name, expected_column(element), nrow(obs)), tolerance = 0, info = name)
      } else if (startsWith(element$structure, "var.")) {
        expect_equal(unname(var(element$modality)[[key]]), expected_column(element), tolerance = 0, info = name)
      }
    }
    # rna is the default modality: its PCA is the dataset's (pca, PCA); adt's record is named after adt.
    want <- do.call(rbind, lapply(elements[["rna:varm/PCs"]]$rows, function(row) as.double(unlist(row))))
    rownames(want) <- unlist(expected$dataset$mod$rna$var_names)
    want <- want[rowSums(want != 0) > 0, , drop = FALSE]
    pca <- expected_value(elements[["rna:uns/pca"]]$value)
    hvg <- expected_value(elements[["adt:uns/hvg"]]$value)
    marked <- unlist(expected$dataset$mod$adt$var_names)[unlist(elements[["adt:var/highly_variable"]]$values)]
    if (seurat) {
      reduction <- methods::slot(object, "reductions")[["pca"]]
      expect_identical(methods::slot(reduction, "assay.used"), "rna")
      expect_equal(unname(methods::slot(reduction, "feature.loadings")), unname(want), tolerance = 0)
      expect_identical(rownames(methods::slot(reduction, "feature.loadings")), rownames(want))
      expect_equal(methods::slot(reduction, "stdev"), sqrt(pca$variance), tolerance = 0)
      expect_equal(methods::slot(object, "misc")[c("pca", "hvg_adt")], list(pca = pca, hvg_adt = hvg), tolerance = 0)
      expect_setequal(SeuratObject::VariableFeatures(object[["adt"]]), marked)
    } else {
      expect_identical(SingleCellExperiment::reducedDimNames(object), c("umap", "PCA"))
      embedding <- SingleCellExperiment::reducedDim(object, "PCA")
      expect_equal(attr(embedding, "rotation"), want, tolerance = 0)
      expect_equal(attr(embedding, "percentVar"), 100 * pca$variance_ratio, tolerance = 0)
      expect_equal(S4Vectors::metadata(object)[c("pca", "hvg_adt")], list(pca = pca, hvg_adt = hvg), tolerance = 0)
    }
  }
})

test_that("a modality's graph of groups is held to the modality's own column, as the browser's copy and Python plan it", {
  skip_without_sce()
  skip_without_seurat()
  skip_if(!seurat_v5(), "SeuratObject 5 is not installed (the adt assay covers some of the cells, an Assay5)")
  expected <- mudata_expected()
  session <- cellucid_read_session(mudata_path(".cellucid-session"))
  expect_true(length(expected$apply$follows) > 0L)
  for (case in expected$apply$follows) {
    for (make in list(mudata_sce, mudata_seurat)) {
      object <- make()
      held <- if (is.null(case$column)) NULL else {
        categories <- unlist(case$column$categories)
        factor(categories[unlist(case$column$codes) + 1L], levels = categories)
      }
      if (methods::is(object, "Seurat")) {
        metadata <- methods::slot(object, "meta.data")
        metadata$cell_type_rna <- held
        methods::slot(object, "meta.data") <- metadata
      } else {
        SummarizedExperiment::colData(object)$cell_type_rna <- held
      }
      plan <- cellucid_apply_session(object, session)
      rows <- Filter(function(row) identical(row$kind, "computed"), as_json_value(plan_rows(plan)))
      expect_identical(rows, case$rows, info = paste(case$name, class(object)[[1L]]))
    }
  }
})

# The cell columns and the uns records of a Seurat object or a SingleCellExperiment.
cell_columns <- function(object) as.data.frame(cellucid:::.object_cell_table(object), optional = TRUE)
uns_records <- function(object) if (methods::is(object, "Seurat")) methods::slot(object, "misc") else S4Vectors::metadata(object)

test_that("a modality's own column is renamed, relabeled and recolored where the object keeps it, as the browser's copy and Python plan it", {
  skip_without_sce()
  skip_without_seurat()
  skip_if(!seurat_v5(), "SeuratObject 5 is not installed (the adt assay covers some of the cells, an Assay5)")
  expected <- mudata_expected()
  want <- expected$apply$columns
  session <- cellucid_read_session(mudata_path(".cellucid-session"))
  was <- paste0(want$was, "_", want$modality)
  key <- paste0(want$key, "_", want$modality)
  for (object in list(mudata_sce(), mudata_seurat())) {
    kind <- class(object)[[1L]]
    before <- cell_columns(object)
    apply <- function(object) cellucid_apply_session(object, session, branch = want$branch, step = want$step)
    plan <- apply(object)
    expect_identical(as_json_value(plan_rows(plan)), want$rows, info = kind)
    applied <- cellucid_apply_plan(plan)
    after <- cell_columns(applied)
    # The column keeps its place, named after its modality as every one of a modality's.
    expect_identical(match(key, names(after)), match(was, names(before)), info = kind)
    expect_false(was %in% names(after), info = kind)
    categories <- unlist(want$column$categories)
    expect_identical(as.character(after[[key]]), categories[ifelse(unlist(want$column$codes) < 0, NA, unlist(want$column$codes) + 1L)], info = kind)
    expect_identical(levels(after[[key]]), categories, info = kind)
    records <- uns_records(applied)
    expect_identical(records[[paste0(key, "_colors")]][match(want$color$category, categories)], want$color$color, info = kind)
    # The records of rna, the default modality, are named as the dataset's: they follow the column.
    for (name in names(want$computed)) {
      expect_true(sub("^rna:uns/", "", name) %in% names(records), info = paste(kind, name))
      expect_false(sub("^rna:uns/", "", want$computed[[name]]) %in% names(records), info = paste(kind, name))
    }
    expect_identical(records$paga$groups, want$key, info = kind)
    expect_identical(as_json_value(attr(applied, "cellucid_apply_report")$provenance$renamed), want$renamed, info = kind)
    keys <- unlist(lapply(cellucid_computed_applied(applied), function(entry) entry$keys))
    expect_true(all(names(want$computed) %in% keys) && !any(unlist(want$computed) %in% keys), info = kind)
    # The viewer shows it under its new name, with its categories and colors; a second apply changes nothing.
    components <- cellucid:::.dataset_components(applied, list())
    expect_identical(levels(components$obs_by_modality$rna[[want$key]]), categories, info = kind)
    expect_identical(components$obs_colors$colors[[paste0("rna:", want$key)]], records[[paste0(key, "_colors")]], info = kind)
    saved <- tempfile(fileext = ".rds")
    saveRDS(applied, saved)
    expect_identical(cellucid_web_modality_column_of_rds(saved, "rna", want$key),
                     list(categories = categories, colors = records[[paste0(key, "_colors")]]), info = kind)
    unlink(saved)
    again <- apply(applied)
    expect_identical(as_json_value(plan_rows(again)), want$again, info = kind)
    expect_identical(cell_columns(cellucid_apply_plan(again)), after, info = kind)
    expect_identical(uns_records(cellucid_apply_plan(again)), records, info = kind)
  }
})

test_that("an element of a modality the object lacks, or of raw's genes, says why it is not applied", {
  skip_without_sce()
  # The MuData golden on an object whose second modality is another one, and a gene column of raw's genes.
  object <- mudata_sce()
  SingleCellExperiment::altExpNames(object) <- "prot"
  plan <- cellucid_apply_session(object, mudata_path(".cellucid-session"))
  rows <- plan$rows[plan$rows$name == "adt:var/highly_variable", ]
  expect_identical(rows$status, "not-applied")
  expect_identical(rows$note, paste0("mod['adt'].var['highly_variable'] is an element of the modality 'adt', which this object does not have; ",
                                     "apply the session to the MuData (or the object) it was made on."))
  raw <- cellucid:::.computed_place(object, list(slot = "raw.var", key = "highly_variable", modality = NULL, structure = "var.selection"))
  expect_identical(raw$reason, "raw.var['highly_variable'] is on the genes of the raw matrix, which an R object does not have; apply the session to the AnnData it was made on.")
  frame <- cellucid:::.computed_place(data.frame(row.names = "a"), list(slot = "var", key = "means", modality = NULL, structure = "var.numbers"))
  expect_identical(frame$reason, "A data frame holds no genes: apply the session to a Seurat object or a SingleCellExperiment to write it.")
})

test_that("a reduction is named as each package names its own", {
  expect_identical(vapply(c("X_pca", "X_umap", "X_tsne", "X_diffmap", "X_umap_2", "X_made", "DM_EigenVectors"), cellucid:::.computed_reduction_name, "",
                          kind = "sce", USE.NAMES = FALSE),
                   c("PCA", "UMAP", "TSNE", "DiffusionMap", "umap_2", "made", "DM_EigenVectors"))
  expect_identical(vapply(c("X_pca", "X_umap", "X_tsne"), cellucid:::.computed_reduction_name, "", kind = "seurat", USE.NAMES = FALSE),
                   c("pca", "umap", "tsne"))
})

# --- The rules, on small sessions --------------------------------------------------

computed_result <- function(id, elements, method = "leiden", n = 6L, scope = NULL, code = "") {
  list(
    id = id, code = code, method = method, asked = list(type = paste0("compute.", method), v = 1L, params = json_object()),
    recipe = list(method = method, params = json_object(), inputs = list(), scope = list(cells = scope, n = n), seed = 0L, keys = json_object()),
    elements = lapply(elements, function(element) list(
      slot = element$slot, key = element$key, modality = element$modality, role = element$role %||% "final", structure = element$structure,
      digest = strrep("d", 64L), about = element$about %||% json_object()
    )),
    summary = list(cells = n)
  )
}
`%||%` <- function(a, b) if (is.null(a)) b else a

computed_labels <- list(slot = "obs", key = "clusters", structure = "obs.labels",
                        literals = list(form = "column", kind = "categorical", categories = list("0", "1"), ordered = FALSE))
computed_embedding <- list(slot = "obsm", key = "X_made", structure = "obsm.embedding", literals = list(form = "array", shape = list(6L, 2L)),
                           about = list(shape = list(6L, 2L)))
computed_graph <- list(slot = "obsp", key = "connectivities", structure = "obsp.connectivities", role = "intermediate",
                       literals = list(form = "sparse", format = "csr", shape = list(6L, 6L)))
computed_record <- list(slot = "uns", key = "neighbors", structure = "uns.record", role = "intermediate",
                        literals = list(form = "value", value = list(connectivities_key = "connectivities", params = list(n_neighbors = 2L, method = "umap"))))

computed_parts <- function(element, n = 6L) {
  switch(element$slot,
    obs = list(codes = typed("Int8Array", (seq_len(n) - 1L) %% 2L)),
    obsm = list(values = typed("Float32Array", (seq_len(2L * n) - 1L) / 4)),
    obsp = list(
      indptr = typed("Int32Array", (seq_len(n + 1L) - 1L) * 2L),
      indices = typed("Int32Array", unlist(lapply(seq_len(n) - 1L, function(row) sort(c((row - 1L) %% n, (row + 1L) %% n))))),
      data = typed("Float32Array", rep(0.5, 2L * n))
    ),
    list()
  )
}

# A session of one step that lands `results`: each list(mounted, elements, cells, carried).
computed_session <- function(results, mapping = NULL, set = list(), opening = session_state(), history = "t1", inputs = json_object()) {
  value <- list(results = lapply(results, function(result) result$mounted), inputs = inputs)
  carried <- lapply(results, function(result) {
    n <- if (is.null(result$cells)) 6L else length(result$cells)
    list(id = result$mounted$id, code = result$mounted$code, cells = result$cells, elements = lapply(result$elements, function(element) {
      out <- list(slot = element$slot, key = element$key, modality = element$modality, role = element$role %||% "final")
      if (isTRUE(result$carried) && !is.null(element$parts)) {
        # An element given whole: its literals and its arrays as they are.
        out$literals <- element$literals
        out$parts <- element$parts
      } else if (isTRUE(result$carried)) {
        literals <- element$literals
        if (identical(element$slot, "obsm")) literals$shape <- list(n, 2L)
        if (identical(element$slot, "obsp")) literals$shape <- list(n, n)
        out$literals <- literals
        out$parts <- computed_parts(element, n)
      }
      out
    }))
  })
  fingerprint <- small_fingerprint()
  if (!is.null(mapping)) fingerprint$dataMapping <- mapping
  path <- tempfile(fileext = ".cellucid-session")
  session_file(path, fingerprint, list(list(id = history, name = "Computed", root = opening,
                                            steps = list(list(type = "compute.leiden", set = c(list(computed = value), set))))),
               computed = carried, intermediates = "include",
               genes = list(X = c("G1", "G2"), `mod/rna` = c("G1", "G2"), `mod/prot` = c("CD3", "CD19")))
}

mounted <- function(id, elements, cells = NULL, carried = TRUE, ...) {
  list(mounted = computed_result(id, elements, ..., n = if (is.null(cells)) 6L else length(cells), scope = if (is.null(cells)) NULL else strrep("0", 16L)),
       elements = elements, cells = cells, carried = carried)
}

test_that("a copy of what may change brings its own numbers, and one without reads only the dataset", {
  skip_without_sce()
  # A copy of a computed or a pushed field holds its numbers itself, whatever result, field or column has the name it was
  # made from; one that holds none names a column of the dataset, and never what a result or the person made. It is in
  # the type the viewer holds the column it copies (data/continuous-values.js): R's integers exactly, every other number
  # rounded to float32.
  score <- list(slot = "obs", key = "score", structure = "obs.numbers", literals = list(form = "column", kind = "numbers"),
                parts = list(values = typed("Float64Array", (0:5) / 10)))
  numbers <- (0:5) / 3
  of_count <- session_user_copy("user_3", "of count", "obs", "count")
  of_count$sourceField$sourceIndex <- 99L
  fields <- session_overlays(renamed_fields = list(list(source = "obs", key = "count", name = "count of the file")), user_fields = list(
    session_user_values("user_1", "my score", numbers, dtype = "Float64Array"), session_user_values("user_2", "count", (0:5) * 2),
    of_count, session_user_copy("user_4", "of floats", "obs", "floats"),
    session_user_copy("user_5", "of score", "obs", "score"), session_user_copy("user_6", "of made", "obs", "X_made[1]"),
    session_user_copy("user_7", "of pushed", "obs", "pushed"), session_user_values("user_8", "pushed", 0:5)
  ))
  left_out <- list(`of score` = cellucid:::.copy_absent_note("score"), `of made` = cellucid:::.copy_absent_note("X_made[1]"),
                   `of pushed` = cellucid:::.copy_absent_note("pushed"))
  for (carried in c(TRUE, FALSE)) {
    path <- computed_session(list(mounted(strrep("a", 64L), list(score, computed_embedding), carried = carried)), set = list(`field-overlays` = fields))
    for (own_score in c(FALSE, TRUE)) {
      data <- tiny_sce()
      data$floats <- rep(0.1, 6L)
      if (own_score) data$score <- rep(7, 6L)
      plan <- small_apply(path, data = data)
      rows <- plan$rows[plan$rows$kind == "user-field" & plan$rows$status == "not-applied", ]
      expect_identical(stats::setNames(as.list(rows$note), rows$name), left_out)
      pulled <- cellucid_pull(data, path, on_conflict = "suffix", return_summary = TRUE)
      expect_identical(pulled$summary$skipped[names(left_out)], left_out)
      for (written in list(cellucid_apply_plan(plan), pulled$data)) {
        expect_identical(written$`my score`, numbers)
        expect_identical(written$`of count`, as.double(0:5))
        expect_identical(written$`of floats`, cellucid:::.as_float32(rep(0.1, 6L)))
      }
    }
  }
})

test_that("a copy whose field the object no longer has is left out alone", {
  skip_without_sce()
  data <- tiny_sce()
  data$words <- rep(c("a", "b"), 3L)
  at_place <- function(field, index) {
    field$sourceField$sourceIndex <- index
    field
  }
  second <- rownames(data)[[2L]]
  fields <- session_overlays(user_fields = list(
    session_user_copy("user_1", "of gone", "obs", "gone"), session_user_copy("user_2", "of words", "obs", "words"),
    session_user_copy("user_3", "of a gene", "var", "g9"), at_place(session_user_copy("user_4", "of a gene moved", "var", second), 0L),
    session_user_copy("user_5", "of count", "obs", "count"), at_place(session_user_copy("user_6", "of its gene", "var", second), 1L),
    # The copy of a copy names what the first is of: no field of the person's own is a source.
    session_user_copy("user_7", "ring a", "obs", "ring b"), session_user_copy("user_8", "ring b", "obs", "ring a")
  ))
  plan <- small_apply(computed_session(list(), set = list(`field-overlays` = fields)), data = data)
  rows <- plan$rows[plan$rows$kind == "user-field", ]
  expect_identical(stats::setNames(rows$note, rows$name), c(
    `of gone` = cellucid:::.copy_absent_note("gone"), `of words` = cellucid:::.copy_not_numbers_note("words"),
    `of a gene` = cellucid:::.copy_gene_note("g9"), `of a gene moved` = cellucid:::.copy_gene_note(second), `of count` = NA, `of its gene` = NA,
    `ring a` = cellucid:::.copy_absent_note("ring b"), `ring b` = cellucid:::.copy_absent_note("ring a")
  ))
  expect_identical(cellucid_apply_plan(plan)$`of count`, as.double(data$count))
})

test_that("values stored by gene are written only on the genes they are of", {
  skip_without_sce()
  # Two objects of as many genes can list others, or the same ones in another order: a value would land on another gene.
  selection <- list(slot = "var", key = "selected", structure = "var.selection", literals = list(form = "column", kind = "booleans"),
                    parts = list(values = typed("Uint8Array", c(1L, 0L))))
  path <- computed_session(list(mounted(strrep("a", 64L), list(computed_labels, selection))))
  rows_on <- function(object) {
    applied <- cellucid_apply_session(object, path, dry_run = FALSE)
    rows <- attr(applied, "cellucid_apply_report")$plan$rows
    rows <- rows[rows$kind == "computed", ]
    expect_identical("selected" %in% names(SummarizedExperiment::rowData(applied)), rows$status[rows$name == "var/selected"] == "write")
    rows[c("name", "status", "note")]
  }
  object <- tiny_sce()
  expect_identical(rows_on(object)$status, c("write", "write"))
  other <- rows_on(object[2:1, ])
  expect_identical(other$status, c("write", "not-applied"))
  expect_identical(other$note[[2L]], cellucid:::.computed_other_genes_note)
  # Named as an R object names them, and made unique, they are the same genes.
  expect_identical(cellucid:::.gene_order_digest(c("HLA_A", "TBCE", "TBCE")), cellucid:::.gene_order_digest(c("HLA-A", "TBCE", "TBCE-1")))
})

test_that("a result on every cell and one on some of them", {
  skip_without_sce()
  sub_graph <- utils::modifyList(computed_graph, list(key = "sub"))
  sub_labels <- utils::modifyList(computed_labels, list(key = "sub_clusters"))
  path <- computed_session(list(
    mounted(strrep("a", 64L), list(computed_labels, computed_embedding)),
    mounted(strrep("b", 64L), list(sub_graph, sub_labels), cells = c(1, 2, 4), method = "neighbors")
  ))
  applied <- small_apply(path, dry_run = FALSE)
  rows <- attr(applied, "cellucid_apply_report")$plan$rows
  rows <- rows[rows$kind == "computed", ]
  expect_identical(rows$name, c("obs/clusters", "obsm/X_made", "obsp/sub", "obs/sub_clusters"))
  expect_identical(rows$status, rep("write", 4L))
  expect_identical(rows$cells, c(6L, 6L, 3L, 3L))
  data <- SummarizedExperiment::colData(applied)
  expect_identical(as.character(data$clusters), rep(c("0", "1"), 3L))
  expect_equal(unname(SingleCellExperiment::reducedDim(applied, "made")), matrix((seq_len(12L) - 1L) / 4, ncol = 2L, byrow = TRUE))
  # Some cells: the others have no category and no edge; an edge names its cells by their place in the object.
  expect_identical(as.integer(data$sub_clusters) - 1L, c(NA, 0L, 1L, NA, 0L, NA))
  graph <- methods::as(SingleCellExperiment::colPair(applied, "sub", asSparse = TRUE), "TsparseMatrix")
  edges <- paste(graph@i, graph@j)
  expect_setequal(edges, c("1 2", "1 4", "2 1", "2 4", "4 1", "4 2"))
})

test_that("a key the object holds of its own is never replaced, and an earlier apply's only with overwrite", {
  skip_without_sce()
  path <- computed_session(list(mounted(strrep("a", 64L), list(computed_labels, computed_embedding, computed_record))))
  own <- tiny_sce()
  SummarizedExperiment::colData(own)$clusters <- factor(rep("mine", 6L))
  S4Vectors::metadata(own)$neighbors <- list(mine = TRUE)
  for (overwrite in c(FALSE, TRUE)) {
    plan <- small_apply(path, own, overwrite = overwrite)
    rows <- plan$rows[plan$rows$kind == "computed", ]
    expect_identical(rows$status, c("not-applied", "write", "not-applied"))
    expect_identical(rows$note[[1L]], "The object already has obs['clusters'] that Cellucid did not write; it is never replaced.")
    expect_identical(rows$note[[3L]], "The object already has uns['neighbors'] that Cellucid did not write; it is never replaced.")
  }
  applied <- small_apply(path, own, dry_run = FALSE)
  expect_identical(as.character(SummarizedExperiment::colData(applied)$clusters), rep("mine", 6L))
  # The record names what the object holds of the result, and nothing it does not.
  record <- cellucid_computed_applied(applied)
  expect_identical(lapply(record, function(entry) entry$keys), list("obsm/X_made"))

  # Another session computed other values under the same keys: kept without overwrite, replaced with it.
  first <- small_apply(path, dry_run = FALSE)
  later <- computed_session(list(mounted(strrep("b", 64L), list(computed_embedding), method = "umap")))
  kept <- small_apply(later, first)
  expect_identical(kept$rows$status[kept$rows$kind == "computed"], "not-applied")
  expect_identical(kept$rows$note[kept$rows$kind == "computed"],
                   "An earlier apply wrote obsm['X_made'] from another computation; overwrite replaces it.")
  replaced <- small_apply(later, first, overwrite = TRUE, dry_run = FALSE)
  rows <- attr(replaced, "cellucid_apply_report")$plan$rows
  expect_identical(rows$status[rows$kind == "computed"], "replace")
  expect_identical(lapply(cellucid_computed_applied(replaced), function(entry) list(entry$id, entry$keys)),
                   list(list(strrep("a", 64L), c("obs/clusters", "uns/neighbors")), list(strrep("b", 64L), "obsm/X_made")))
})

test_that("the same result by another version of a method is other values", {
  skip_without_sce()
  # A method mended between two saves: the id says what was asked and stays, the code says what answered.
  id <- strrep("a", 64L)
  before <- paste0("umap:", strrep("0", 16L))
  after <- paste0("umap:", strrep("1", 16L))
  saved <- function(code) computed_session(list(mounted(id, list(computed_embedding), method = "umap", code = code)))
  recorded <- function(object) lapply(cellucid_computed_applied(object), function(entry) list(entry$id, entry$code, entry$keys))
  row <- function(plan) plan$rows[plan$rows$kind == "computed", c("status", "note")]
  first <- small_apply(saved(before), dry_run = FALSE)
  expect_identical(recorded(first), list(list(id, before, "obsm/X_made")))
  expect_identical(row(small_apply(saved(before), first))$status, "unchanged")
  SingleCellExperiment::reducedDim(first, "made")[] <- 0
  # The values the object holds are not the ones the new session names: said, and replaced only when asked.
  kept <- row(small_apply(saved(after), first))
  expect_identical(kept$status, "not-applied")
  expect_identical(kept$note, "An earlier apply wrote obsm['X_made'] from another computation; overwrite replaces it.")
  replaced <- small_apply(saved(after), first, overwrite = TRUE, dry_run = FALSE)
  expect_identical(row(attr(replaced, "cellucid_apply_report")$plan)$status, "replace")
  expect_equal(unname(SingleCellExperiment::reducedDim(replaced, "made")), matrix((seq_len(12L) - 1L) / 4, ncol = 2L, byrow = TRUE))
  expect_identical(recorded(replaced), list(list(id, after, "obsm/X_made")))
})

test_that("a session carries one result by each code its steps name", {
  skip_without_sce()
  id <- strrep("a", 64L)
  codes <- paste0("umap:", vapply(c("0", "1", "2"), strrep, "", times = 16L, USE.NAMES = FALSE))
  value <- function(code) list(results = list(computed_result(id, list(computed_embedding), method = "umap", code = code)), inputs = json_object())
  held <- function(code, at) list(id = id, code = code, cells = NULL, elements = list(
    list(slot = "obsm", key = "X_made", literals = computed_embedding$literals, parts = list(values = typed("Float32Array", rep(at, 12L))))
  ))
  path <- session_file(tempfile(fileext = ".cellucid-session"), small_fingerprint(),
                       list(list(id = "t1", name = "Mended", root = session_state(),
                                 steps = lapply(codes, function(code) list(type = "compute.umap", set = list(computed = value(code)))))),
                       computed = list(held(codes[[2L]], 2), held(codes[[1L]], 1)), intermediates = "include")
  expect_identical(names(cellucid_read_session(path)$computed), paste(id, codes[1:2]))
  # Each step is written with the values it names; one whose values the file holds only by another code, with those,
  # recorded as what they are.
  for (case in list(list("s1", 1, codes[[1L]]), list("s2", 2, codes[[2L]]), list("s3", 1, codes[[1L]]))) {
    applied <- small_apply(path, step = case[[1L]], dry_run = FALSE)
    expect_identical(unique(as.vector(SingleCellExperiment::reducedDim(applied, "made"))), case[[2L]], info = case[[1L]])
    expect_identical(cellucid_computed_applied(applied)[[1L]]$code, case[[3L]], info = case[[1L]])
  }
})

test_that("a recipe-only result is reported with how to get its values", {
  skip_without_sce()
  path <- computed_session(list(
    mounted(strrep("a", 64L), list(computed_labels)),
    mounted(strrep("b", 64L), list(computed_graph, computed_record), carried = FALSE, method = "neighbors")
  ))
  expect_null(cellucid_read_session(path)$computed[[paste0(strrep("b", 64L), " ")]]$elements)
  applied <- small_apply(path, dry_run = FALSE)
  rows <- attr(applied, "cellucid_apply_report")$plan$rows
  rows <- rows[rows$kind == "computed", ]
  expect_identical(rows$status, c("write", "not-applied", "not-applied"))
  expect_identical(rows$note[2:3], rep(cellucid:::.computed_recipe_only_notes[["intermediate"]], 2L))
  expect_false("connectivities" %in% SingleCellExperiment::colPairNames(applied))
  expect_identical(vapply(cellucid_computed_applied(applied), function(entry) entry$id, ""), strrep("a", 64L))
})

test_that("clusters refined twice are written though the refinement they replaced is shown no more", {
  skip_without_sce()
  refined <- utils::modifyList(computed_labels, list(key = "clusters_R"))
  shown <- strrep("a", 64L)
  replaced <- strrep("c", 64L)
  reads <- function(id, key, from, ...) {
    result <- mounted(id, list(refined), ...)
    result$mounted$recipe$inputs <- list(list(role = "restrict", slot = "obs", key = key, modality = NULL, from = list(result = from), columns = NULL))
    result
  }
  first <- reads(replaced, "clusters", shown)
  before <- stats::setNames(list(first$mounted$recipe), replaced)
  rows_of <- function(out) {
    rows <- attr(out, "cellucid_apply_report")$plan$rows
    rows[rows$kind == "computed", ]
  }
  for (carried in c(TRUE, FALSE)) {
    path <- computed_session(list(mounted(shown, list(computed_labels)), reads(strrep("b", 64L), "clusters_R", replaced, carried = carried)), inputs = before)
    applied <- small_apply(path, dry_run = FALSE)
    expect_identical(rows_of(applied)$status, c("write", if (carried) "write" else "not-applied"))
    expect_identical(rows_of(applied)$note, c(NA_character_, if (carried) NA_character_ else cellucid:::.computed_recipe_only_notes[["final"]]))
    expect_identical("clusters_R" %in% names(SummarizedExperiment::colData(applied)), carried)
  }
  # Applied over the refinement it replaced, it takes the name there too.
  once <- small_apply(computed_session(list(first)), dry_run = FALSE)
  again <- small_apply(computed_session(list(reads(strrep("b", 64L), "clusters_R", replaced)), inputs = before), once, dry_run = FALSE, overwrite = TRUE)
  expect_identical(rows_of(again)$status, "replace")
  expect_identical(vapply(cellucid_computed_applied(again), function(entry) entry$id, ""), strrep("b", 64L))
})

test_that("an array a notebook pushed is written by its structure, and one not in the file says why", {
  skip_without_sce()
  # No method is looked up: an embedding and a graph a notebook pushed into the viewer are written as any
  # result of their structures, on the cells they were pushed for.
  pushed_graph <- utils::modifyList(computed_graph, list(key = "given_graph", role = "final"))
  sub <- utils::modifyList(pushed_graph, list(key = "sub"))
  path <- computed_session(list(
    mounted(strrep("a", 64L), list(computed_embedding), method = "pushed"),
    mounted(strrep("b", 64L), list(sub), cells = c(1, 2, 4), method = "pushed"),
    mounted(strrep("c", 64L), list(pushed_graph), carried = FALSE, method = "pushed")
  ))
  applied <- small_apply(path, dry_run = FALSE)
  rows <- attr(applied, "cellucid_apply_report")$plan$rows
  rows <- rows[rows$kind == "computed", ]
  expect_identical(paste(rows$name, rows$status), c("obsm/X_made write", "obsp/sub write", "obsp/given_graph not-applied"))
  expect_equal(unname(SingleCellExperiment::reducedDim(applied, "made")), matrix((seq_len(12L) - 1L) / 4, ncol = 2L, byrow = TRUE))
  graph <- methods::as(SingleCellExperiment::colPair(applied, "sub", asSparse = TRUE), "TsparseMatrix")
  expect_setequal(paste(graph@i, graph@j), c("1 2", "1 4", "2 1", "2 4", "4 1", "4 2"))
  # Nothing computes a pushed array again: the row says to push it again.
  expect_identical(rows$note[[3L]], cellucid:::.computed_recipe_only_notes[["pushed"]])
  expect_false("given_graph" %in% SingleCellExperiment::colPairNames(applied))
  expect_identical(lapply(cellucid_computed_applied(applied), function(entry) list(entry$method, entry$keys)),
                   list(list("pushed", "obsm/X_made"), list("pushed", "obsp/sub")))
})

test_that("a key the session's own results present is not asked of the dataset", {
  skip_without_sce()
  mapping <- session_mapping(
    embeddings = list(
      enabled = list(list(key = "X_made", columns = list(0L, 1L)), list(key = "X_umap", columns = list(0L, 1L))),
      defaults = list(`1d` = NULL, `2d` = list(key = "X_made", columns = list(0L, 1L)), `3d` = NULL)
    ),
    knn = "connectivities"
  )
  results <- list(mounted(strrep("a", 64L), list(computed_labels, computed_embedding, computed_graph)))
  opening <- session_state(`active-field` = list(views = list(NULL)))
  path <- computed_session(results, mapping = mapping, opening = opening,
                           set = list(`active-field` = list(views = list(list(source = "obs", key = "clusters")))))
  plan <- small_apply(path)
  # The column its state is colored by is the session's own: not among the fields the dataset is asked for.
  expect_identical(plan$requires$obs, character())
  applied <- cellucid_apply_plan(plan)
  expect_true("clusters" %in% names(SummarizedExperiment::colData(applied)))
  expect_true("made" %in% SingleCellExperiment::reducedDimNames(applied))
  expect_true("connectivities" %in% SingleCellExperiment::colPairNames(applied))
  # The same mapping in a session that computed none of it is refused: the dataset does not have those keys.
  fingerprint <- small_fingerprint()
  # A session of the file the object was made from may say how its raw and its layers are read, which no object holds.
  fingerprint$dataMapping <- session_mapping(log1p = json_object(X = json_object(base = NULL), raw = json_object(base = NULL), `layer:data` = json_object(base = 2)))
  of_file <- session_file(tempfile(fileext = ".cellucid-session"), fingerprint,
                          list(list(id = "t1", name = "Plain", root = session_state(), steps = list())))
  expect_no_error(small_apply(of_file))
  fingerprint$dataMapping <- mapping
  plain <- session_file(tempfile(fileext = ".cellucid-session"), fingerprint,
                        list(list(id = "t1", name = "Plain", root = session_state(), steps = list())))
  expect_round_trip_refusal(small_apply(plain), "apply-mapping-missing")
})

test_that("a computed column is renamed and relabeled as the object's own", {
  skip_without_sce()
  # What names a column's numbered clusters, or orders them, says of which clusters it is (`of`), a highlight of one too.
  of <- strrep("0", 64L)
  overlays <- session_overlays(
    renamed_fields = list(list(source = "obs", key = "clusters", name = "groups")),
    renamed_categories = list(list(source = "obs", field = "clusters", category = "1", name = "one", of = of))
  )
  overlays$categoryOrders <- list(list(source = "obs", field = "clusters", categories = list("1", "0"), of = of))
  marked <- session_highlights(session_page("page_1", "QC", session_group(
    "highlight_1", "clusters: 1", c(1, 3, 5), kind = "category", field = list(source = "obs", key = "clusters", of = of), category = "1"
  )))
  path <- computed_session(list(mounted(strrep("a", 64L), list(computed_labels))), set = list(`field-overlays` = overlays, highlights = marked))
  applied <- small_apply(path, dry_run = FALSE)
  rows <- attr(applied, "cellucid_apply_report")$plan$rows
  rows <- rows[rows$domain %in% c("computed", "field-overlays"), ]
  expect_identical(paste(rows$kind, rows$name, rows$status),
                   c("computed obs/clusters write", "column-renamed groups write", "categories-renamed one write",
                     "categories-ordered clusters not-applied"))
  data <- SummarizedExperiment::colData(applied)
  expect_false("clusters" %in% names(data))
  expect_identical(as.character(data$groups), rep(c("0", "one"), 3L))
  expect_identical(data$cellucid_highlight__QC__clusters_1, rep(c(FALSE, TRUE), 3L))
})

test_that("an object with no place for an embedding or a graph says so, and takes the rest", {
  skip_without_sce()
  path <- computed_session(list(mounted(strrep("a", 64L), list(computed_labels, computed_embedding, computed_graph, computed_record))))
  frame <- as.data.frame(SummarizedExperiment::colData(tiny_sce()))
  plain <- SummarizedExperiment::SummarizedExperiment(
    assays = list(logcounts = SummarizedExperiment::assay(tiny_sce(), "logcounts")), colData = SummarizedExperiment::colData(tiny_sce())
  )
  # A SummarizedExperiment has no embedding the session's fingerprint could name: the plan is made of the rows alone.
  value <- cellucid_step_state(cellucid_history(cellucid_read_session(path)), "s1")$computed
  computed <- cellucid:::.computed_plan_rows(cellucid:::.computed_decide(value, plain, cellucid_read_session(path)$computed, FALSE), plain)
  statuses <- vapply(computed$rows, function(row) row$status, "")
  expect_identical(statuses, c("write", "not-applied", "not-applied", "write"))
  expect_match(computed$rows[[2L]]$note, "A SummarizedExperiment holds no embedding", fixed = TRUE)
  expect_match(computed$rows[[3L]]$note, "A SummarizedExperiment holds no neighbor graph", fixed = TRUE)
  on_frame <- cellucid:::.computed_plan_rows(cellucid:::.computed_decide(value, frame, cellucid_read_session(path)$computed, FALSE), frame)
  expect_match(on_frame$rows[[2L]]$note, "A data frame holds no embedding", fixed = TRUE)
  written <- cellucid:::.object_with_computed(frame, on_frame$writes)
  expect_identical(as.character(written$clusters), rep(c("0", "1"), 3L))
  expect_identical(attr(written, "neighbors")$connectivities_key, "connectivities")
})

# --- A trajectory's structures, on small sessions --------------------------------------

# One element of each structure a trajectory writes, given whole (its literals and arrays), on the 6 cells
# and 2 genes of tiny_sce(): a diffusion map and its eigenvalues, a root cell, Palantir's fates (a frame),
# eigenvectors, multiscale space and waypoints (cells), and gene trends (a frame of the genes).
trajectory_element <- function(slot, key, structure, literals, parts, role = "final", about = NULL) {
  list(slot = slot, key = key, structure = structure, role = role, literals = literals, parts = parts, about = about)
}
trajectory_array <- function(key, structure, columns, role = "intermediate") {
  values <- (seq_len(6L * columns) - 1L) / 8
  trajectory_element("obsm", key, structure, list(form = "array", shape = list(6L, columns)), list(values = typed("Float32Array", values)),
                     role = role, about = list(shape = list(6L, columns)))
}
trajectory_vector <- function(key, values, type = "Float32Array") {
  trajectory_element("uns", key, "uns.eigenvalues", list(form = "value", value = list(`$part` = "values", shape = list(length(values)))),
                     list(values = typed(type, values)), role = "intermediate")
}
trajectory_fates <- trajectory_element(
  "obsm", "palantir_fate_probabilities", "obsm.table",
  list(form = "frame", shape = list(6L, 2L), columns = list("Alpha", "Beta")), list(values = typed("Float32Array", rep(c(0.25, 0.75), 6L))),
  about = list(shape = list(6L, 2L), columns = list("Alpha", "Beta"))
)
trajectory_trends <- trajectory_element(
  "varm", "gene_trends_all", "varm.table",
  list(form = "frame", shape = list(2L, 3L), columns = list("0.0", "0.5", "1.0")), list(values = typed("Float32Array", c(1, 2, 3, NaN, NaN, NaN))),
  about = list(shape = list(2L, 3L), columns = list("0.0", "0.5", "1.0"))
)
trajectory_results <- function() {
  list(
    mounted(strrep("a", 64L), list(trajectory_array("X_diffmap", "obsm.components", 3L), trajectory_vector("diffmap_evals", c(1, 0.5, 0.25))), method = "diffmap"),
    mounted(strrep("b", 64L), list(trajectory_element("uns", "iroot", "uns.cell", list(form = "cell", cell = 4L), list())), method = "dpt"),
    mounted(strrep("c", 64L), list(
      trajectory_fates,
      trajectory_element("uns", "palantir_waypoints", "uns.cells", list(form = "cells"), list(values = typed("Uint32Array", c(5, 0, 2)))),
      trajectory_array("DM_EigenVectors", "obsm.components", 2L),
      trajectory_vector("DM_EigenValues", c(1, 0.9)),
      trajectory_array("DM_EigenVectors_multiscaled", "obsm.space", 2L)
    ), method = "palantir"),
    mounted(strrep("d", 64L), list(trajectory_trends), method = "gene-trends")
  )
}

# A Seurat object of tiny_sce()'s cells, genes, columns and umap.
tiny_seurat <- function() {
  sce <- tiny_sce()
  counts <- Matrix::Matrix(SummarizedExperiment::assay(sce, "logcounts"), sparse = TRUE)
  object <- suppressWarnings(SeuratObject::CreateSeuratObject(counts = counts, meta.data = as.data.frame(SummarizedExperiment::colData(sce))))
  umap <- small_umap()
  dimnames(umap) <- list(colnames(sce), c("umap_1", "umap_2"))
  object[["umap"]] <- suppressWarnings(SeuratObject::CreateDimReducObject(embeddings = umap, key = "umap_", assay = "RNA"))
  object
}

test_that("a trajectory's structures are written where R keeps them, and read back under their own keys", {
  skip_without_sce()
  skip_without_seurat()
  path <- computed_session(trajectory_results())
  components <- matrix((seq_len(18L) - 1L) / 8, ncol = 3L, byrow = TRUE)
  fates <- matrix(rep(c(0.25, 0.75), 6L), ncol = 2L, byrow = TRUE, dimnames = list(NULL, c("Alpha", "Beta")))
  trends <- matrix(c(1, 2, 3, NaN, NaN, NaN), nrow = 2L, byrow = TRUE, dimnames = list(c("G1", "G2"), c("0.0", "0.5", "1.0")))
  for (object in list(tiny_sce(), tiny_seurat())) {
    seurat <- methods::is(object, "Seurat")
    applied <- small_apply(path, object, dry_run = FALSE)
    rows <- attr(applied, "cellucid_apply_report")$plan$rows
    rows <- rows[rows$kind == "computed", ]
    expect_identical(rows$status, rep("write", 9L))
    # A cell and cells are on no axis: their rows count no cells.
    expect_identical(rows$cells[rows$name %in% c("uns/iroot", "uns/palantir_waypoints", "uns/diffmap_evals")], rep(NA_integer_, 3L))
    uns <- if (seurat) methods::slot(applied, "misc") else S4Vectors::metadata(applied)
    # scanpy's iroot: the root's row among the object's cells, from 0; Palantir's waypoints: the cells' names.
    expect_identical(uns$iroot, 4L)
    expect_identical(uns$palantir_waypoints, c("cell_5", "cell_0", "cell_2"))
    expect_equal(uns$diffmap_evals, c(1, 0.5, 0.25))
    expect_equal(uns$DM_EigenValues, c(1, 0.9), tolerance = 1e-7)
    if (seurat) {
      reductions <- methods::slot(applied, "reductions")
      expect_true(all(c("diffmap", "DM_EigenVectors", "DM_EigenVectors_multiscaled", "palantir_fate_probabilities") %in% names(reductions)))
      expect_equal(unname(methods::slot(reductions$diffmap, "cell.embeddings")), components)
      # Seurat names the columns by the key; the fates' own names are in the reduction's misc.
      expect_identical(methods::slot(reductions$palantir_fate_probabilities, "misc")$columns, c("Alpha", "Beta"))
      expect_equal(unname(methods::slot(reductions$palantir_fate_probabilities, "cell.embeddings")), unname(fates))
      # Gene trends: misc, genes by the grid, named (Seurat's feature metadata holds no matrix).
      expect_equal(uns$gene_trends_all, trends)
    } else {
      expect_true(all(c("DiffusionMap", "DM_EigenVectors", "DM_EigenVectors_multiscaled", "palantir_fate_probabilities") %in%
                        SingleCellExperiment::reducedDimNames(applied)))
      expect_equal(unname(SingleCellExperiment::reducedDim(applied, "DiffusionMap")), components)
      expect_equal(unname(SingleCellExperiment::reducedDim(applied, "palantir_fate_probabilities")), unname(fates))
      expect_identical(colnames(SingleCellExperiment::reducedDim(applied, "palantir_fate_probabilities")), colnames(fates))
      # Gene trends: a matrix column of rowData, genes by the grid.
      expect_equal(unname(SummarizedExperiment::rowData(applied)$gene_trends_all), unname(trends))
      expect_identical(colnames(SummarizedExperiment::rowData(applied)$gene_trends_all), colnames(trends))
    }
    # Read back, the viewer shows each under the key it was written from: a key without X_ stays as it is,
    # scater's DiffusionMap is X_diffmap, and the fates are a frame of their columns.
    obsm <- cellucid:::.session_view(applied, list())$obsm
    expect_setequal(names(obsm), c("X_umap", "X_diffmap", "DM_EigenVectors", "DM_EigenVectors_multiscaled", "palantir_fate_probabilities"))
    expect_s3_class(obsm$palantir_fate_probabilities, "data.frame")
    expect_identical(names(obsm$palantir_fate_probabilities), c("Alpha", "Beta"))
    expect_equal(obsm$palantir_fate_probabilities$Beta, rep(0.75, 6L))
    # The web app's reader of the object saved with saveRDS() reads the same keys, widths and columns.
    saved <- tempfile(fileext = ".rds")
    saveRDS(applied, saved)
    by_key <- function(entries) {
      entries <- lapply(entries, function(entry) {
        if (identical(entry$kind, "frame")) entry$columns <- as.character(unlist(entry$columns)) else entry$width <- as.integer(entry$width)
        entry
      })
      entries[order(vapply(entries, function(entry) entry$key, ""))]
    }
    expect_identical(by_key(cellucid_web_obsm_of_rds(saved)), by_key(cellucid:::.obsm_entries_of(obsm)))
    unlink(saved)
    # Again: every element is there from its result already; nothing is written.
    again <- attr(small_apply(path, applied, dry_run = FALSE), "cellucid_apply_report")
    expect_false(again$applied)
    expect_identical(unique(again$plan$rows$status[again$plan$rows$kind == "computed"]), "unchanged")
  }
})

test_that("a fate table an apply wrote is shown by its columns' names, and a session colouring by one applies to the object", {
  skip_without_sce()
  applied <- small_apply(computed_session(trajectory_results()), dry_run = FALSE)
  # cellucid_view() serves the object as cellucid_prepare() writes it: the fates an obsm data frame of the terminal states.
  store <- suppressMessages(cellucid_prepare(file.path(tempfile("cellucid_fates_"), "data.zarr"), "zarr", data = applied,
                                             dataset_id = "exact", dataset_name = "Fates", priority_seed = NULL))
  attrs <- jsonlite::read_json(file.path(store, "obsm", "palantir_fate_probabilities", ".zattrs"))
  expect_identical(attrs$`encoding-type`, "dataframe")
  expect_identical(unlist(attrs$`column-order`), c("Alpha", "Beta"))
  # A session made in that viewer colours by palantir_fate_probabilities[Beta]: the object holds it, and the apply goes on.
  colored <- function(key) {
    small_session(list(set = list(`active-field` = list(views = list(list(source = "obs", key = key))))),
                  root = session_state(`active-field` = list(views = list(NULL))))
  }
  plan <- small_apply(colored("palantir_fate_probabilities[Beta]"), applied)
  expect_identical(plan$requires$obs, "palantir_fate_probabilities[Beta]")
  # By position it names nothing: the object's fates are named.
  expect_round_trip_refusal(small_apply(colored("palantir_fate_probabilities[0]"), applied), "apply-field-missing")
})

test_that("a table of numbered columns an apply wrote keeps their names: the fate of cluster 1 is never read as cluster 2's", {
  skip_without_sce()
  skip_without_seurat()
  numbered <- trajectory_fates
  numbered$literals$columns <- numbered$about$columns <- list("1", "2")
  path <- computed_session(list(mounted(strrep("a", 64L), list(numbered), method = "palantir")))
  for (object in list(tiny_sce(), tiny_seurat())) {
    applied <- small_apply(path, object, dry_run = FALSE)
    expect_identical(cellucid_computed_applied(applied)[[1L]]$tables, "obsm/palantir_fate_probabilities")
    # What a session reads of the object, what the viewer is served, and what the web app reads of it saved with saveRDS().
    fates <- cellucid:::.session_view(applied, list())$obsm$palantir_fate_probabilities
    expect_s3_class(fates, "data.frame")
    expect_identical(names(fates), c("1", "2"))
    store <- suppressMessages(cellucid_prepare(file.path(tempfile("cellucid_fates_"), "data.zarr"), "zarr", data = applied,
                                               dataset_id = "exact", dataset_name = "Fates", priority_seed = NULL))
    attrs <- jsonlite::read_json(file.path(store, "obsm", "palantir_fate_probabilities", ".zattrs"))
    expect_identical(attrs$`encoding-type`, "dataframe")
    expect_identical(unlist(attrs$`column-order`), c("1", "2"))
    saved <- tempfile(fileext = ".rds")
    saveRDS(applied, saved)
    read <- Filter(function(entry) identical(entry$key, "palantir_fate_probabilities"), cellucid_web_obsm_of_rds(saved))[[1L]]
    expect_identical(read$kind, "frame")
    expect_identical(as.character(unlist(read$columns)), c("1", "2"))
  }
})

test_that("a program a person named is named so in every table of its result", {
  skip_without_sce()
  skip_without_seurat()
  # computed_column_names.json: gene programs named by one apply after another, in the usages of the cells and the
  # scores of the genes, and what each leaves of the names the object has, an enrichment's of the programs too.
  expect_shared_file("tests/testthat/fixtures/computed_column_names.json", "tests/fixtures/computed-column-names.json")
  shared <- cellucid_read_fixture("computed_column_names.json")
  elements <- lapply(shared$elements, function(element) {
    element$parts <- lapply(element$parts, function(part) typed(part$type, part$values))
    element
  })
  run <- unlist(shared$elements[[1L]]$about$columns)
  values <- lapply(shared$elements, function(element) {
    matrix(as.double(unlist(element$parts$values$values)), ncol = length(run), byrow = TRUE)
  })
  # The step's analyses as the shared file holds them, each typed array in them as a session holds one.
  typed_members <- function(value) {
    if (!is.list(value)) return(value)
    if (!is.null(value[["$typed"]])) return(typed(value[["$typed"]], value$values))
    value[] <- lapply(value, typed_members)
    value
  }
  analysis <- typed_members(shared$analysis)
  session_of <- function(apply) {
    renamed <- lapply(names(apply$renamed), function(column) {
      list(source = "obs", key = paste0("X_cnmf[", column, "]"), name = paste0("X_cnmf[", apply$renamed[[column]], "]"), of = strrep("d", 64L))
    })
    computed_session(list(mounted(shared$result, elements, method = "gene-programs")), history = apply$history,
                     opening = session_state(analysis = list(windows = list(), docked = NULL)),
                     set = list(analysis = analysis, `field-overlays` = session_overlays(renamed_fields = renamed)))
  }
  # Where each kind of object holds the two tables: the usages, their columns' names, and the scores.
  kinds <- list(
    list(make = tiny_sce,
         usages = function(object) SingleCellExperiment::reducedDim(object, "cnmf"),
         called = function(object) colnames(SingleCellExperiment::reducedDim(object, "cnmf")),
         scores = function(object) SummarizedExperiment::rowData(object)$cnmf_scores,
         put = function(object, usages, scores) {
           SingleCellExperiment::reducedDim(object, "cnmf") <- usages
           table <- SummarizedExperiment::rowData(object)
           table$cnmf_scores <- scores
           SummarizedExperiment::rowData(object) <- table
           object
         }),
    list(make = tiny_seurat,
         usages = function(object) methods::slot(object[["cnmf"]], "cell.embeddings"),
         called = function(object) methods::slot(object[["cnmf"]], "misc")$columns,
         scores = function(object) methods::slot(object, "misc")$cnmf_scores,
         put = function(object, usages, scores) {
           named <- colnames(usages)
           colnames(usages) <- paste0("cnmf_", seq_along(named))
           methods::slot(object, "reductions")$cnmf <- SeuratObject::CreateDimReducObject(embeddings = usages, key = "cnmf_", assay = "RNA",
                                                                                          misc = list(columns = named))
           methods::slot(object, "misc")$cnmf_scores <- scores
           object
         })
  )
  for (kind in kinds) {
    object <- kind$make()
    for (apply in shared$applies) {
      what <- paste0(class(object)[[1L]], ": ", apply$name)
      theirs <- "held" %in% names(apply) && is.null(apply$held)
      if (apply$fresh || theirs) object <- kind$make()
      if (theirs) {
        mine <- function(rows) matrix(0, length(rows), 1L, dimnames = list(rows, "mine"))
        object <- kind$put(object, mine(colnames(object)), mine(rownames(object)))
      } else if (!is.null(apply$held)) {
        kept <- function(table) {
          table <- table[, seq_along(apply$held), drop = FALSE]
          colnames(table) <- unlist(apply$held)
          table
        }
        object <- kind$put(object, kept(kind$usages(object)), kept(kind$scores(object)))
      }
      plan <- small_apply(session_of(apply), object)
      rows <- plan$rows[plan$rows$kind == "column-renamed", ]
      expect_identical(rows$name, vapply(apply$rows, function(row) row$name, ""), info = what)
      expect_identical(vapply(rows$from, function(from) from[[1L]], ""), vapply(apply$rows, function(row) row$from, ""), info = what)
      expect_identical(rows$status, vapply(apply$rows, function(row) row$status, ""), info = what)
      expect_identical(rows$note, vapply(apply$rows, function(row) row$note %||% NA_character_, ""), info = what)
      # What the step uses of the object names no column a computation made.
      expect_false(any(startsWith(as.character(plan$requires$obs), "X_cnmf")), info = what)
      expect_identical(plan$rows$status[plan$rows$kind == "analysis-result"], apply$enriched$status, info = what)
      object <- cellucid_apply_plan(plan)
      enriched <- cellucid:::.object_uns(object, shared$enrichment$key)
      expect_equal(enriched$params[names(shared$enrichment$params)], shared$enrichment$params, info = what)
      expect_identical(enriched$table$group, unlist(apply$enriched$groups), info = what)
      expect_setequal(enriched$table$set, unlist(shared$enrichment$sets))
      if (is.null(apply$columns)) next
      columns <- unlist(apply$columns)
      expect_identical(kind$called(object), columns, info = what)
      expect_identical(colnames(kind$scores(object)), columns, info = what)
      if (length(columns) != length(run)) next
      expect_equal(unname(kind$usages(object))[, , drop = FALSE], values[[1L]], ignore_attr = TRUE, info = what)
      expect_equal(unname(kind$scores(object)), values[[2L]], ignore_attr = TRUE, info = what)
      # What a session reads of the object, and the same step again.
      expect_identical(names(cellucid:::.session_view(object, list())$obsm$X_cnmf), columns, info = what)
      if (all(vapply(apply$rows, function(row) identical(row$status, "write"), TRUE)) && !any(grepl("/", unlist(apply$renamed), fixed = TRUE))) {
        again <- small_apply(session_of(apply), object, dry_run = FALSE)
        expect_false(attr(again, "cellucid_apply_report")$applied, info = what)
        expect_identical(kind$called(again), columns, info = what)
      }
    }
  }
})

test_that("an array whose columns metadata(x) names is shown, written and applied to by those names", {
  skip_without_sce()
  # totalVI's proteins as zellkonverter carries them: a reducedDim, its columns' names in metadata(x).
  object <- tiny_sce()
  cells <- colnames(object)
  proteins <- matrix(as.numeric(seq_len(2L * length(cells))), ncol = 2L, dimnames = list(cells, NULL))
  SingleCellExperiment::reducedDim(object, "denoised_proteins") <- proteins
  S4Vectors::metadata(object)$protein_names <- c("CD3", "CD19")
  view <- cellucid:::.session_view(object, list())
  entries <- cellucid:::.obsm_entries_of(view$obsm, view$column_names)
  expect_identical(entries[[match("X_denoised_proteins", vapply(entries, function(entry) entry$key, ""))]]$columns, c("CD3", "CD19"))
  named <- cellucid:::.parse_obsm_column_key("X_denoised_proteins[CD19]", entries)
  expect_equal(unname(cellucid:::.obsm_column_values(view$obsm, named, view$column_names)), unname(proteins[, 2L]))
  saved <- tempfile(fileext = ".rds")
  on.exit(unlink(saved))
  saveRDS(object, saved)
  # The web app's reader of the object saved with saveRDS() finds the array and its names under the same keys.
  web <- Filter(function(entry) identical(entry$key, "X_denoised_proteins"), cellucid_web_obsm_of_rds(saved))
  expect_identical(as.integer(web[[1L]]$width), 2L)
  expect_identical(unlist(cellucid_web_uns_text_of_rds(saved, "protein_names")), c("CD3", "CD19"))
  store <- suppressMessages(cellucid_prepare(file.path(tempfile("cellucid_proteins_"), "data.zarr"), "zarr", data = object,
                                             dataset_id = "exact", dataset_name = "Proteins", priority_seed = NULL))
  expect_true(dir.exists(file.path(store, "uns", "protein_names")))
  expect_identical(jsonlite::read_json(file.path(store, "obsm", "X_denoised_proteins", ".zarray"))$shape, list(length(cells), 2L))
})

test_that("a session of an object with a reduction of proteins is applied under names with each modality's after them, its proteins' own values said to have no place", {
  skip_without_sce()
  # The viewer shows such an object's genes as the modality rna and the table as prot.
  object <- tiny_sce()
  cells <- colnames(object)
  proteins <- matrix(as.numeric(seq_len(12L)), ncol = 2L, dimnames = list(cells, NULL))
  SingleCellExperiment::reducedDim(object, "protein_expression") <- proteins
  S4Vectors::metadata(object)$protein_names <- c("CD3", "CD19")
  pca <- function(modality) {
    of <- function(element) c(element, modality = modality)
    list(
      of(trajectory_array("X_pca", "obsm.latent", 2L)),
      of(trajectory_element("var", "highly_variable", "var.selection", list(form = "column", kind = "booleans"), list(values = typed("Uint8Array", c(1, 0)))))
    )
  }
  copy <- session_user_copy("protein", "CD19 kept", "var", "prot:CD19")
  copy$sourceField$sourceIndex <- 7L
  counted <- lapply(c("total_counts", "n_genes"), function(key) {
    c(trajectory_element("obs", key, "obs.numbers", list(form = "column", kind = "numbers"), list(values = typed("Float64Array", 0:5))), modality = "rna")
  })
  opening <- session_state()
  opening$colors <- list(views = list(list()))
  session <- computed_session(
    list(mounted(strrep("a", 64L), pca("rna")), mounted(strrep("b", 64L), pca("prot")), mounted(strrep("c", 64L), counted)),
    mapping = session_mapping(modality = "rna"), opening = opening,
    set = list(`field-overlays` = session_overlays(user_fields = list(copy), renamed_fields = list(list(source = "obs", key = "rna:total_counts", name = "UMIs"))),
               colors = list(views = list(list(list(field = list(source = "var", key = "prot:CD3"))))))
  )
  applied <- small_apply(session, object, dry_run = FALSE)
  plan <- attr(applied, "cellucid_apply_report")$plan
  expect_identical(computed_rows(plan), c(
    `obsm/X_pca_rna` = "write", `var/highly_variable` = "write", `obsm/X_pca_prot` = "write", `prot:var/highly_variable` = "not-applied",
    `obs/total_counts_rna` = "write", `obs/n_genes_rna` = "write"
  ))
  expect_match(plan$rows$note[plan$rows$name == "prot:var/highly_variable"], "keeps its proteins as 'X_protein_expression', which holds values for cells alone", fixed = TRUE)
  expect_identical(applied$`CD19 kept`, proteins[, 2L], ignore_attr = TRUE)
  expect_false("total_counts_rna" %in% colnames(SummarizedExperiment::colData(applied)))
  expect_identical(applied$UMIs, as.double(0:5))
  expect_identical(SummarizedExperiment::rowData(applied)$highly_variable, c(TRUE, FALSE))
  expect_false(attr(small_apply(session, applied, dry_run = FALSE), "cellucid_apply_report")$applied)
  expect_true(all(c("X_pca_rna", "X_pca_prot") %in% names(cellucid:::.session_view(applied, list(), modality = "rna")$obsm)))
  S4Vectors::metadata(object)$protein_names <- c("CD4", "CD19")
  expect_round_trip_refusal(small_apply(session, object), "apply-field-missing")
})

test_that("a matrix made of the counts of an object with a reduction of proteins is made for its genes, and said to have no place for its proteins", {
  skip_without_sce()
  object <- tiny_sce()
  SummarizedExperiment::assay(object, "counts") <- matrix(4, 2L, 6L, dimnames = dimnames(object))
  SingleCellExperiment::reducedDim(object, "protein_expression") <- matrix(as.numeric(seq_len(12L)), ncol = 2L, dimnames = list(colnames(object), NULL))
  S4Vectors::metadata(object)$protein_names <- c("CD3", "CD19")
  numbers <- function(slot, key, modality, values) {
    c(trajectory_element(slot, key, paste0(slot, ".numbers"), list(form = "column", kind = "numbers"), list(values = typed("Float32Array", values))), modality = modality)
  }
  made <- function(key, modality, structure, parts) {
    c(trajectory_element("layers", key, structure, list(form = "matrix", matrix = c(list(of = list(slot = "X", key = NULL)), parts)), json_object()), modality = modality)
  }
  ambient <- list(
    numbers("obs", "share", "rna", rep(0.5, 6L)),
    c(trajectory_element("obs", "clusters", "obs.labels", computed_labels$literals, list(codes = typed("Uint8Array", c(0, 1, 0, 1, 0, 1)))), modality = "rna"),
    c(trajectory_element("varm", "ratio", "varm.table", list(form = "frame", shape = list(2L, 2L), columns = list("0", "1")),
                         list(values = typed("Float32Array", c(1, 1, 3, 3)))), modality = "rna"),
    made("corrected", "rna", "layers.corrected", list(share = "share", groups = "clusters", ratio = "ratio"))
  )
  dsb <- list(
    numbers("obs", "dsb_noise", "prot", rep(0.5, 6L)), numbers("var", "dsb_mean", "prot", c(2, 2)), numbers("var", "dsb_sd", "prot", c(1, 1)),
    numbers("var", "dsb_slope", "prot", c(1, 1)),
    made("dsb", "prot", "layers.normalized", list(noise = "dsb_noise", mean = "dsb_mean", sd = "dsb_sd", slope = "dsb_slope"))
  )
  session <- computed_session(list(mounted(strrep("a", 64L), ambient), mounted(strrep("b", 64L), dsb)), mapping = session_mapping(modality = "rna"))
  applied <- small_apply(session, object, dry_run = FALSE)
  plan <- attr(applied, "cellucid_apply_report")$plan
  rows <- computed_rows(plan)
  expect_identical(rows[["layers/corrected"]], "write")
  expect_identical(unname(as.matrix(SummarizedExperiment::assay(applied, "corrected"))), matrix(c(2, 1), 2L, 6L))
  expect_identical(rows[["prot:layers/dsb"]], "not-applied")
  expect_match(plan$rows$note[plan$rows$name == "prot:layers/dsb"], "Keep them as an assay or an alternative experiment", fixed = TRUE)
  expect_equal(applied$dsb_noise_prot, rep(0.5, 6L))
})

test_that("a root cell or waypoints the object does not hold, and a frame column no file can name, are the session's defect", {
  skip_without_sce()
  outside <- computed_session(list(mounted(strrep("a", 64L), list(trajectory_element("uns", "iroot", "uns.cell", list(form = "cell", cell = 6L), list())))))
  expect_round_trip_refusal(small_apply(outside), "apply-cell-outside")
  waypoints <- computed_session(list(mounted(strrep("a", 64L), list(
    trajectory_element("uns", "palantir_waypoints", "uns.cells", list(form = "cells"), list(values = typed("Uint32Array", c(1, 7, 9))))
  ))))
  expect_round_trip_refusal(small_apply(waypoints), "apply-cell-outside")
  index <- trajectory_fates
  index$literals$columns <- list("Alpha", "_index")
  expect_round_trip_refusal(small_apply(computed_session(list(mounted(strrep("a", 64L), list(index))))), "apply-computed-column-index")
  folded <- trajectory_fates
  folded$literals$columns <- list("Beta", "beta")
  expect_round_trip_refusal(small_apply(computed_session(list(mounted(strrep("a", 64L), list(folded))))), "apply-computed-column-name")
})

test_that("an element with nowhere to go on a SummarizedExperiment or a data frame says why", {
  skip_without_sce()
  path <- computed_session(trajectory_results())
  value <- cellucid_step_state(cellucid_history(cellucid_read_session(path)), "s1")$computed
  carried <- cellucid_read_session(path)$computed
  plain <- SummarizedExperiment::SummarizedExperiment(
    assays = list(logcounts = SummarizedExperiment::assay(tiny_sce(), "logcounts")), colData = SummarizedExperiment::colData(tiny_sce())
  )
  frame <- as.data.frame(SummarizedExperiment::colData(tiny_sce()))
  for (object in list(plain, frame)) {
    rows <- cellucid:::.computed_plan_rows(cellucid:::.computed_decide(value, object, carried, FALSE), object)$rows
    statuses <- stats::setNames(vapply(rows, function(row) row$status, ""), vapply(rows, function(row) row$name, ""))
    # Eigenvectors have no place, so neither have their eigenvalues; a cell and cells are records.
    expect_identical(unname(statuses[c("obsm/X_diffmap", "uns/diffmap_evals", "obsm/palantir_fate_probabilities", "uns/iroot", "uns/palantir_waypoints")]),
                     c("not-applied", "not-applied", "not-applied", "write", "write"))
    trends <- Filter(function(row) identical(row$name, "varm/gene_trends_all"), rows)[[1L]]
    # A SummarizedExperiment keeps a table by gene in its rowData; a data frame holds no genes.
    expect_identical(trends$status, if (is.data.frame(object)) "not-applied" else "write")
    if (is.data.frame(object)) expect_identical(trends$note, "A data frame holds no genes: apply the session to a Seurat object or a SingleCellExperiment to write it.")
  }
})

# A graph of groups by obs['<groups>'] and each group's size, by `categories`.
paga_elements <- function(groups, categories) {
  about <- list(groups = groups, categories = as.list(categories))
  k <- length(categories)
  list(
    trajectory_element("uns", "paga", "uns.abstraction",
                       list(form = "value", value = list(groups = groups, connectivities = list(`$sparse` = "c", format = "csr", shape = list(k, k)))),
                       list(`c/indptr` = typed("Int32Array", c(0L, rep(1L, k))), `c/indices` = typed("Int32Array", 1L),
                            `c/data` = typed("Float32Array", 0.5)), about = about),
    trajectory_element("uns", paste0(groups, "_sizes"), "uns.sizes", list(form = "value", value = list(`$part` = "values", shape = list(k))),
                       list(values = typed("Int32Array", rep(1L, k))), about = about)
  )
}
paga_rows <- function(plan) {
  rows <- plan$rows[plan$rows$kind == "computed" & plan$rows$name != "obs/clusters", ]
  stats::setNames(paste(rows$status, rows$note), rows$name)
}
# Both rows not applied, each saying why by the categories the graph recorded and those its column holds now: the one
# rule's words, which the history golden compares across the three languages.
paga_stale <- function(groups, recorded, now) {
  rep(paste("not-applied", .computed_unaligned_note("paga", groups, length(recorded), recorded, now)), 2L)
}

test_that("a graph of groups is written only where its grouping, as the apply leaves it, has the categories it was computed by", {
  skip_without_sce()
  clusters <- mounted(strrep("a", 64L), list(computed_labels))
  by_clusters <- function(...) computed_session(list(clusters, mounted(strrep("b", 64L), paga_elements("clusters", c("0", "1")), method = "paga")), ...)
  written <- small_apply(by_clusters(), dry_run = FALSE)
  rows <- paga_rows(attr(written, "cellucid_apply_report")$plan)
  expect_identical(unname(rows), c("write NA", "write NA"))
  paga <- S4Vectors::metadata(written)$paga
  expect_identical(paga$groups, "clusters")
  # The session holds it as csr: it is kept by row.
  expect_s4_class(paga$connectivities, "dgRMatrix")
  expect_identical(S4Vectors::metadata(written)$clusters_sizes, c(1L, 1L))
  # A category renamed counts as itself.
  renamed <- session_overlays(renamed_categories = list(list(source = "obs", field = "clusters", category = "1", name = "one")))
  expect_identical(unname(paga_rows(small_apply(by_clusters(set = list(`field-overlays` = renamed))))), c("write NA", "write NA"))
  # Two categories merged: the graph is of groups the column no longer has.
  merged <- session_overlays(renamed_categories = list(list(source = "obs", field = "clusters", category = "1", name = "0")))
  expect_identical(unname(paga_rows(small_apply(by_clusters(set = list(`field-overlays` = merged))))),
                   paga_stale("clusters", c("0", "1"), "0"))
  # The object's own clusters: the grouping is not applied, nor its graph.
  own <- tiny_sce()
  SummarizedExperiment::colData(own)$clusters <- factor(rep(c("0", "1"), 3L))
  expect_identical(unname(paga_rows(small_apply(by_clusters(), own))),
                   rep("not-applied Computed by the groups of obs['clusters'], which is not applied.", 2L))
})

test_that("a graph of groups by a column the object holds is held to that column's categories", {
  skip_without_sce()
  paga_by <- function(groups, categories) computed_session(list(mounted(strrep("b", 64L), paga_elements(groups, categories), method = "paga")))
  # tiny_sce()'s leiden has the categories 0, 1, 2.
  expect_identical(unname(paga_rows(small_apply(paga_by("leiden", c("0", "1", "2"))))), c("write NA", "write NA"))
  expect_identical(unname(paga_rows(small_apply(paga_by("leiden", c("0", "2", "1"))))),
                   paga_stale("leiden", c("0", "2", "1"), c("0", "1", "2")))
  expect_identical(unname(paga_rows(small_apply(paga_by("lineage", c("0", "1"))))),
                   rep("not-applied Computed by the groups of obs['lineage'], which this object does not have.", 2L))
  expect_identical(unname(paga_rows(small_apply(paga_by("count", c("0", "1"))))),
                   c("not-applied uns['paga'] is by the groups of obs['count'], which this dataset does not hold as categories.",
                     "not-applied uns['count_sizes'] is by the groups of obs['count'], which this dataset does not hold as categories."))
  # Renamed in the session: the column under the key once the apply's renames are made.
  renamed <- session_overlays(renamed_fields = list(list(source = "obs", key = "leiden", name = "clusters")))
  path <- computed_session(list(mounted(strrep("b", 64L), paga_elements("clusters", c("0", "1", "2")), method = "paga")),
                           set = list(`field-overlays` = renamed))
  rows <- paga_rows(small_apply(path))
  expect_identical(unname(rows[c("uns/paga", "uns/clusters_sizes")]), c("write NA", "write NA"))
})

test_that("a table names its categories as its column does through every apply, and the web app reads it back", {
  skip_without_sce()
  skip_without_seurat()
  # computed_table.json: a table of rows of its own that names a labeling's categories, as each writer writes it.
  shared <- cellucid_read_fixture("computed_table.json")
  expect_shared_file("tests/testthat/fixtures/computed_table.json", "tests/fixtures/computed-table.json")
  numbers <- function(values) vapply(values, function(value) if (is.null(value)) NaN else as.double(value), 0)
  element <- shared$element
  element$parts <- lapply(element$parts, function(part) typed(part$type, numbers(part$values)))
  frame_of <- function(columns) {
    values <- lapply(columns, function(column) if (is.character(column$values[[1L]])) unlist(column$values) else numbers(column$values))
    names(values) <- vapply(columns, function(column) column$name, "")
    structure(values, class = "data.frame", row.names = .set_row_names(length(values[[1L]])))
  }
  written <- frame_of(shared$written)
  renamed <- frame_of(c(shared$renamed, shared$written[-(1:2)]))
  categories <- unlist(element$about$categories)
  cell_type <- factor(categories[c(1L, 2L, 3L, 1L, 2L, 3L)], levels = categories)
  object <- function(seurat) {
    if (!seurat) {
      sce <- tiny_sce()
      SummarizedExperiment::colData(sce)$cell_type <- cell_type
      return(sce)
    }
    data <- tiny_seurat()
    data$cell_type <- unname(cell_type)
    data
  }
  # Each a session of a history of its own: the names an object holds of one are not taken back by another.
  apply_named <- function(data, renames = list(), mounts = TRUE) {
    set <- if (length(renames) > 0L) {
      list(`field-overlays` = session_overlays(renamed_categories = lapply(names(renames), function(category) {
        list(source = "obs", field = "cell_type", category = category, name = renames[[category]])
      })))
    } else {
      list()
    }
    small_apply(computed_session(if (mounts) list(mounted(strrep("b", 64L), list(element), method = "liana")) else list(), set = set,
                                 history = paste(c("table", names(renames), renames), collapse = " ")), data, dry_run = FALSE)
  }
  status <- function(data) {
    rows <- attr(data, "cellucid_apply_report")$plan$rows
    rows$status[rows$name == "uns/liana_res"]
  }
  table_of <- function(data) cellucid:::.object_uns(data, "liana_res")
  for (seurat in c(FALSE, TRUE)) {
    first <- apply_named(object(seurat))
    expect_identical(status(first), "write")
    expect_equal(table_of(first), written, tolerance = 1e-7)
    follows <- cellucid_computed_applied(first)[[1L]]$follows[[1L]]
    expect_identical(follows$groups, "cell_type")
    expect_identical(unlist(follows$columns), c("source", "target"))
    # The web app reads the table of the object saved with saveRDS() as the data frame it is.
    saved <- tempfile(fileext = ".rds")
    saveRDS(first, saved)
    expect_equal(frame_of(cellucid_web_table_of_rds(saved, "liana_res")), written, tolerance = 1e-7)
    unlink(saved)
    # A category given the name another gives up: written so at once, and by a later apply over the table the object
    # holds, whether or not its step mounts the result, and whatever a person made of a column's text.
    fresh <- apply_named(object(seurat), shared$renames)
    expect_identical(status(fresh), "write")
    expect_equal(table_of(fresh), renamed, tolerance = 1e-7)
    for (mounts in c(TRUE, FALSE)) {
      held <- table_of(first)
      held$source <- factor(held$source)
      later <- apply_named(cellucid:::.object_with_uns(first, list(liana_res = held)), shared$renames, mounts)
      expect_identical(status(later), if (mounts) "unchanged" else character())
      expect_s3_class(table_of(later)$source, "factor")
      expect_identical(as.character(table_of(later)$source), renamed$source)
      expect_identical(table_of(later)$target, renamed$target)
      again <- apply_named(later, list(`T` = "T zelle"), mounts)
      expect_identical(table_of(again)$target, sub("^T$", "T zelle", renamed$target))
    }
    # Two categories made one are no longer the groups it was computed by.
    merged <- apply_named(first, list(`T cell` = "NK cell"))
    expect_identical(status(merged), "remove")
    expect_null(table_of(merged))
    expect_identical(status(apply_named(first)), "unchanged")
  }
  # A table no writer wrote is refused as the session's defect.
  refused <- function(change, code) {
    element <- change(element)
    expect_round_trip_refusal(small_apply(computed_session(list(mounted(strrep("b", 64L), list(element), method = "liana"))), object(FALSE)), code)
  }
  refused(function(element) {
    element$parts$target <- typed("Int8Array", c(0, 1, 2, 3, 0))
    element
  }, "apply-computed-table-text")
  refused(function(element) {
    element$parts$target <- typed("Int8Array", c(0, 1))
    element
  }, "apply-computed-table-rows")
  refused(function(element) {
    element$literals$columns[[1L]]$name <- "TARGET"
    names(element$parts)[names(element$parts) == "source"] <- "TARGET"
    element
  }, "apply-computed-column-name")
})

# A session whose step lands PAGA by a field of the person's own, run when it was called "mine", its categories "a", "b"
# and "c", with the codes 0, 1, 2, 0, 1, 2 (255: none); the step shows it as `key`, `categories` and `codes`.
own_paga_session <- function(categories = c("a", "b", "c"), codes = c(0, 1, 2, 0, 1, 2), key = "mine", cells = NULL, others = list(), more = list()) {
  ran <- c(0L, 1L, 2L, 0L, 1L, 2L)
  if (!is.null(cells)) ran <- ran[cells + 1L]
  result <- mounted(strrep("b", 64L), c(paga_elements("mine", c("a", "b", "c")), more), cells = cells, method = "paga")
  result$mounted$recipe$inputs <- list(list(role = "groups", slot = "obs", key = "mine", modality = NULL, from = list(own = strrep("e", 64L)), columns = NULL))
  result$mounted$own <- list(groups = list(field = "user_cat_1", values = cellucid:::.native_sha256(writeBin(ran, raw(), size = 4L, endian = "little")),
                                           categories = list("a", "b", "c")))
  fields <- c(list(session_user_category("user_cat_1", key, categories, codes)), others)
  computed_session(list(result), set = list(`field-overlays` = session_overlays(user_fields = fields)))
}
followed_by <- function(data) unlist(lapply(cellucid_computed_applied(data), function(entry) entry$follows), recursive = FALSE)

test_that("a graph by a field of the person's own follows that field", {
  skip_without_sce()
  rows <- function(..., data = tiny_sce()) unname(paga_rows(small_apply(own_paga_session(...), data)))
  unapplied <- function(note) rep(paste("not-applied", note), 2L)
  written <- c("write NA", "write NA")
  expect_identical(rows(), written)
  # The field and a category renamed since: written under the names of now, in scanpy's record and in Cellucid's.
  named <- own_paga_session(key = "types", categories = c("a", "B", "c"))
  out <- small_apply(named, dry_run = FALSE)
  expect_identical(unname(paga_rows(attr(out, "cellucid_apply_report")$plan)), written)
  expect_identical(levels(out$types), c("a", "B", "c"))
  uns <- S4Vectors::metadata(out)
  expect_identical(uns$paga$groups, "types")
  expect_identical(uns$types_sizes, rep(1L, 3L))
  expect_null(uns$mine_sizes)
  follower <- function(key) list(key = key, groups = "types", categories = c("a", "B", "c"))
  expect_identical(followed_by(out), list(follower("uns/paga"), follower("uns/types_sizes")))
  # Applied again it leaves the object as it is, the sizes held under the field's name of now.
  again <- small_apply(named, out, dry_run = FALSE)
  expect_false(attr(again, "cellucid_apply_report")$applied)
  expect_identical(paga_rows(attr(again, "cellucid_apply_report")$plan), c(`uns/paga` = "unchanged NA", `uns/mine_sizes` = "unchanged NA"))
  expect_identical(cellucid_computed_applied(again), cellucid_computed_applied(out))
  # A category merged into another, and the same names over other cells.
  expect_identical(rows(categories = c("a", "b"), codes = c(0, 1, 1, 0, 1, 1)), paga_stale("mine", c("a", "b", "c"), c("a", "b")))
  changed <- unapplied(cellucid:::.computed_grouping_changed_note("obs['mine']"))
  expect_identical(rows(codes = c(1, 0, 2, 0, 1, 2)), changed)
  # Computed on some of the cells, it is by those: a cell outside them may have any group.
  expect_identical(rows(codes = c(2, 1, 2, 0, 0, 255), cells = c(1L, 2L, 3L)), written)
  expect_identical(rows(codes = c(0, 2, 2, 0, 1, 2), cells = c(1L, 2L, 3L)), changed)
  # The object's own column of the field's name: the field is not applied, nor the graph by it.
  own <- tiny_sce()
  own$mine <- factor(rep(c("a", "b", "c"), 2L))
  expect_identical(rows(data = own), unapplied("Computed by the groups of obs['mine'], which is not applied."))
  # Another field called now what this one was called at the run: nothing says which of the two a record would mean.
  expect_identical(rows(key = "types", others = list(session_user_category("user_cat_2", "mine", "x", rep(0, 6L)))),
                   unapplied(cellucid:::.computed_grouping_name_note("obs['types']", "mine")))
})

test_that("a graph an earlier apply wrote by a field of the person's own stays while each cell keeps its group", {
  skip_without_sce()
  first <- small_apply(own_paga_session(), dry_run = FALSE)
  again <- function(..., overwrite = TRUE) {
    out <- small_apply(own_paga_session(...), first, dry_run = FALSE, overwrite = overwrite)
    rows <- unname(paga_rows(attr(out, "cellucid_apply_report")$plan))
    expect_identical("paga" %in% names(S4Vectors::metadata(out)), any(startsWith(rows, "unchanged")))
    list(rows, followed_by(out))
  }
  by <- function(categories) lapply(c("uns/paga", "uns/mine_sizes"), function(key) list(key = key, groups = "mine", categories = categories))
  unchanged <- c("unchanged NA", "unchanged NA")
  expect_identical(again(), list(unchanged, by(c("a", "b", "c"))))
  expect_identical(again(categories = c("a", "B", "c")), list(unchanged, by(c("a", "B", "c"))))
  # Not replaced, the column is the earlier apply's.
  swapped <- c(1, 0, 2, 0, 1, 2)
  expect_identical(again(codes = swapped, overwrite = FALSE), list(unchanged, by(c("a", "b", "c"))))
  expect_identical(again(codes = swapped), list(rep(paste("remove", cellucid:::.computed_grouping_changed_note("obs['mine']")), 2L), NULL))
})

# A value as the web app's codec writes it in a result's payload: a vector of several numbers as a list of them.
encoded_result <- function(value) {
  if (is.numeric(value) && length(value) > 1L) return(list(`$` = "numbers", values = typed("Float64Array", value)))
  if (!is.list(value)) return(value)
  if (is.null(names(value))) return(list(`$` = "array", items = lapply(value, encoded_result)))
  list(`$` = "object", keys = as.list(names(value)), values = unname(lapply(value, encoded_result)), nullPrototype = FALSE)
}

test_that("what was computed by numbered clusters stands only beside those clusters: their values say which they are", {
  skip_without_sce()
  changed <- cellucid:::.computed_grouping_changed_note("obs['clusters']")
  names <- c("uns/paga", "uns/clusters_sizes", "uns/umap_density_params", "uns/rank_genes_groups")
  clusters <- function(id, of) {
    result <- mounted(strrep(id, 64L), list(computed_labels))
    result$mounted$elements[[1L]]$digest <- of
    result
  }
  by_clusters <- function(id, elements, method, of = "first") {
    result <- mounted(strrep(id, 64L), elements, method = method)
    result$mounted$recipe$inputs <- list(list(role = "groups", slot = "obs", key = "clusters", modality = NULL, from = list(result = strrep("c", 64L)), columns = NULL))
    result$mounted$clusters <- list(groups = list(of = of))
    result
  }
  markers <- function(of) {
    result <- list(
      stats = list(
        genes = list("G1", "G2"),
        groups = list(list(groupName = "0", tested = TRUE, cellCount = 3L), list(groupName = "1", tested = FALSE, cellCount = 3L)),
        scoresByGroup = list(c(2, 1), c(0, 0)), pValuesByGroup = list(c(0.01, 0.2), c(0.5, 0.5)), adjustedPValuesByGroup = list(c(0.02, 0.2), c(0.5, 0.5)),
        log2FoldChangeByGroup = list(c(1.5, 0.5), c(0, 0)), pctInByGroup = list(c(100, 50), c(0, 0)), pctRefByGroup = list(c(0, 50), c(0, 0))
      ),
      metadata = list(
        method = "ttest", correction = "bh", pConvention = "normal", groupBy = "clusters", matrix = "mapped", matrixRead = list(matrix = "X", modality = NULL),
        values = NULL, groupCategories = c(0, 1), foldChange = list(mode = "log1p", base = NULL, by = "run"),
        grouping = list(field = "clusters", columns = list(list(key = "clusters", modality = NULL, made = TRUE, of = of)), categories = list("0", "1"))
      )
    )
    provenance <- c("arrays", "cells", "dataset", "genesBy", "genesReadFor", "mapping", "options", "pages", "values", "visible")
    provenance <- c(stats::setNames(vector("list", length(provenance)), provenance), list(code = "markers:0000000000000000"))
    list(kind = "markers", version = 2L, payload = encoded_result(result), provenance = provenance)
  }
  # A record that names the column and not its categories: where the cells of each group lie densest.
  density <- trajectory_element("uns", "umap_density_params", "uns.record",
                                list(form = "value", value = list(covariate = "clusters", components = list("1", "2"))), list())
  step <- function(results, analysis = NULL) {
    none <- list(windows = list(), docked = NULL)
    value <- if (is.null(analysis)) none else list(windows = list(), docked = list(modes = list(genesPanel = list(settings = json_object(), result = analysis))))
    computed_session(results, set = list(analysis = value), opening = session_state(analysis = none))
  }
  rows <- function(out) {
    rows <- (attr(out, "cellucid_apply_report")$plan %||% out)$rows
    rows <- rows[rows$kind %in% c("computed", "analysis-result"), ]
    stats::setNames(paste(rows$status, rows$note), rows$name)
  }
  all <- function(what, of = names) stats::setNames(rep(what, length(of)), of)
  read <- list(by_clusters("b", paga_elements("clusters", c("0", "1")), "paga"), by_clusters("e", list(density), "embedding-density"))
  first <- clusters("c", "first")
  second <- clusters("d", "second")
  held <- function(data) intersect(sub("uns/", "", names, fixed = TRUE), names(S4Vectors::metadata(data)))
  of_analyses <- function(data) lapply(cellucid_analyses_applied(data), function(entry) entry$clusters)

  # Beside the clusters they were computed by: written, and the object's record says of each by which it is.
  mine <- step(c(list(first), read), markers("first"))
  out <- small_apply(mine, dry_run = FALSE)
  expect_identical(rows(out), c(`obs/clusters` = "write NA", all("write NA")))
  expect_identical(lapply(followed_by(out), function(follower) follower$of), list("first", "first"))
  expect_identical(of_analyses(out), list(list(groups = "clusters", of = "first")))
  expect_identical(rows(small_apply(mine, out, overwrite = TRUE)), c(`obs/clusters` = "unchanged NA", all("unchanged NA")))
  # The clusters of another run stand under the name, as many and with the same numbers: none is written, and why.
  theirs <- step(c(list(second), read), markers("first"))
  other <- small_apply(theirs, dry_run = FALSE)
  expect_identical(rows(other), c(`obs/clusters` = "write NA", all(paste("not-applied", changed))))
  expect_identical(held(other), character())
  # A column of the object's own is no clusters of the session's: those not applied over it, or removed there.
  own <- tiny_sce()
  own$clusters <- factor(rep(c("0", "1"), 3L))
  left <- all(paste("not-applied", cellucid:::.computed_grouping_not_applied_note("obs['clusters']")))
  expect_identical(rows(small_apply(mine, own))[-1L], left)
  expect_identical(rows(small_apply(step(read, markers("first")), own)), left)
  # Which clusters were read not known: by their names, as a column of names is.
  unknown <- step(list(second, by_clusters("b", paga_elements("clusters", c("0", "1")), "paga", NULL)))
  expect_identical(rows(small_apply(unknown)), all("write NA", c("obs/clusters", names[1:2])))

  # In the object already: taken off by the apply that writes others over them, whether or not the step holds the results.
  taken_off <- function(session, taken) {
    later <- small_apply(session, out, dry_run = FALSE, overwrite = TRUE)
    done <- rows(later)
    done <- done[!startsWith(done, "not-applied")]
    expect_match(done[["obs/clusters"]], "^replace")
    expect_identical(done[names(done) != "obs/clusters"], all(paste("remove", changed), taken))
    expect_identical(intersect(held(later), sub("uns/", "", taken, fixed = TRUE)), character())
    expect_identical(cellucid_analyses_applied(later), list())
  }
  taken_off(step(list(second)), names[-3L])
  taken_off(theirs, names)
  # The same values by the new clusters are theirs from then on.
  equal <- small_apply(step(list(second), markers("second")), out, dry_run = FALSE, overwrite = TRUE)
  expect_identical(rows(equal)[["uns/rank_genes_groups"]], "unchanged NA")
  expect_identical(of_analyses(equal), list(list(groups = "clusters", of = "second")))
})

# scanpy's records that name the groups they were computed by: a dendrogram of them, which lists the last one first,
# and doublet scores by them.
naming_elements <- function(groups, categories) {
  drawn <- as.list(rev(categories))
  list(
    trajectory_element("uns", paste0("dendrogram_", groups), "uns.hierarchy", list(form = "value", value = list(
      groupby = list(groups), linkage = list(list(0, 1, 0.5, 2)), categories_ordered = drawn, dendrogram_info = list(ivl = drawn)
    )), list(), about = list(groups = groups, categories = as.list(categories))),
    trajectory_element("uns", "scrublet", "uns.record", list(form = "value", value = list(
      batched_by = groups, batches = stats::setNames(lapply(categories, function(name) list(threshold = 0.5)), categories)
    )), list())
  )
}
# The names both records call the groups by, in the order the run had them.
names_held <- function(data, column) {
  held <- S4Vectors::metadata(data)
  tree <- held[[paste0("dendrogram_", column)]]
  expect_identical(unlist(tree$groupby), column)
  expect_identical(held$scrublet$batched_by, column)
  expect_identical(tree$dendrogram_info$ivl, tree$categories_ordered)
  expect_setequal(names(held$scrublet$batches), unlist(tree$categories_ordered))
  names(held$scrublet$batches)
}

test_that("a category renamed is named anew wherever a record names it, in its form", {
  # The web app's rule (grouping-names.js), on the forms a record's names are kept in here. The column's categories as
  # the object holds them, as a run before an earlier rename had them, and after the apply.
  of_now <- list(lists = list(c("B", "NK", "T"), c("B", "NK cell", "T")), after = c("B", "Natural killer", "T"))
  renamed <- function(record, names = of_now) .renamed_grouping(record, character(), list(type = names))
  for (was in c("NK", "NK cell")) {
    named <- function(value) stats::setNames(value, c("T", was))
    markers <- list(params = list(groupby = "type", reference = "rest"), names = named(data.frame(1:2, 3:4)), scores = named(list(1, 2)),
                    pts = named(data.frame(0.5, 0.25, row.names = "g1")), pvals = matrix(0, 2L, 2L, dimnames = list(NULL, c("T", was))))
    out <- renamed(markers)
    expect_identical(out$names, stats::setNames(markers$names, c("T", "Natural killer")))
    expect_identical(out$scores, list(T = 1, `Natural killer` = 2))
    expect_identical(out$pts, stats::setNames(markers$pts, c("T", "Natural killer")))
    expect_identical(colnames(out$pvals), c("T", "Natural killer"))
    expect_identical(out$params, markers$params)
    for (listed in list(c("T", was, "B"), list("T", was, "B"), array(c("T", was, "B"), 3L))) {
      out <- renamed(list(groupby = "type", linkage = 0.5, categories_ordered = listed, dendrogram_info = list(ivl = listed, leaves = 2:0)))
      want <- listed
      want[[2L]] <- "Natural killer"
      expect_identical(list(out$categories_ordered, out$dendrogram_info$ivl), list(want, want))
    }
    expect_named(renamed(list(batched_by = "type", batches = stats::setNames(list(1, 2), c("B", was))))$batches, c("B", "Natural killer"))
    # An enrichment's table: a group stands in as many rows as it has sets, and a set of its name keeps it.
    table <- data.frame(group = c(was, was, "T"), set = c("NK", "b", "NK"), row.names = c("0", "1", "2"))
    out <- renamed(list(params = list(groupby = "type"), table = table))$table
    expect_identical(out, data.frame(group = c("Natural killer", "Natural killer", "T"), set = c("NK", "b", "NK"), row.names = c("0", "1", "2")))
  }
  # The group compared with, which is no column of the record; "rest" is every other cell, never a category.
  against <- list(params = list(groupby = "type", reference = "NK"), names = data.frame(B = 1, T = 2))
  expect_identical(renamed(against)$params$reference, "Natural killer")
  rest <- list(params = list(groupby = "type", reference = "rest"), names = data.frame(a = 1, rest = 2))
  expect_identical(renamed(rest, list(lists = list(c("a", "rest")), after = c("a", "others")))$params$reference, "rest")
  # Two categories that took each other's names are told by the order the record has them in.
  expect_identical(.category_names_after(c("a", "b"), list(lists = list(c("a", "b"), c("b", "a")), after = c("b", "a"))), c("b", "a"))
  expect_identical(.category_names_after(c("b", "a"), list(lists = list(c("a", "b"), c("b", "a")), after = c("a", "c"))), c("a", "c"))
  # Doublet scores hold each sample under its category's name as a store can name it: read by that key or by the
  # category's own name (as scanpy holds it in memory), and left as it is while the category is.
  for (case in list(c("NK", "NK", "NK/T", "NK_T"), c("NK_T", "NK/T", "NKT", "NKT"), c("NK/T", "NK/T", "NKT", "NKT"),
                    c("NK_T", "NK/T", "NK/T cells", "NK_T cells"), c("NK", "NK", "b", "b_2"))) {
    held <- list(batched_by = "type", batches = stats::setNames(list(1, 2), c("B", case[[1L]])))
    out <- renamed(held, list(lists = list(c("B", case[[2L]])), after = c("B", case[[3L]])))
    expect_identical(out$batches, stats::setNames(list(1, 2), c("B", case[[4L]])))
  }
  for (key in c("NK_T", "NK/T")) {
    held <- list(batched_by = "type", batches = stats::setNames(list(1, 2), c("B", key)))
    expect_named(renamed(held, list(lists = list(c("B", "NK/T")), after = c("Plasma", "NK/T")))$batches, c("Plasma", key))
  }
  # PAGA holds a group by its place; names no list holds, categories made one, two groups of one name, and a data
  # frame's column no store can name: the record as it is, whole.
  samples <- list(batched_by = "type", batches = list(B = 1, NK = 2))
  graph <- list(groups = "type", connectivities = 1)
  expect_identical(renamed(graph), graph)
  for (names in list(list(c("x", "y"), c("x", "z")), list(c("B", "NK"), character()), list(c("NK", "T"), c("B", "T")))) {
    expect_identical(renamed(samples, list(lists = names[1L], after = names[[2L]])), samples)
  }
  sets <- list(params = list(groupby = "type"), table = list(group = c("NK", "gone", "NK")))
  expect_identical(renamed(sets, list(lists = list(c("B", "NK")), after = c("B", "gone"))), sets)
  # An enrichment names its groups in its rows, which take any text.
  slashed <- list(params = list(groupby = "type"), table = list(group = c("NK/T", "gone", "NK/T")))
  expect_identical(renamed(sets, list(lists = list(c("B", "NK")), after = c("B", "NK/T"))), slashed)
  markers <- list(params = list(groupby = "type", reference = "rest"), names = data.frame(B = 1, NK = 2), pts = data.frame(B = 0.5, NK = 0.25))
  expect_identical(renamed(markers, list(lists = list(c("B", "NK")), after = c("B", "NK/T"))), markers)
})

test_that("names side by side are each written under a name a store holds", {
  # The same names as the web app's and cellucid-python's tests of theirs (portableNames, portable_names).
  names <- c("CD4/CD8", "CD4_CD8", "cd4_cd8", "", "..", ".zattrs", "CON", "v1.", "a:b?", "ok", strrep("\u00e9", 200L))
  expect_identical(.portable_names(names), c("CD4_CD8_2", "CD4_CD8", "cd4_cd8_3", "_", "__", "_.zattrs", "_CON", "v1_", "a_b_", "ok", strrep("\u00e9", 127L)))
})

test_that("a category given a name no file holds as a key says so once in its row", {
  skip_without_sce()
  held <- tiny_sce()
  S4Vectors::metadata(held)$scrublet <- list(batched_by = "cell_type", batches = list(B = list(threshold = 0.5), NK = list(threshold = 0.25)))
  renamed <- function(name) {
    path <- computed_session(list(), set = list(`field-overlays` = session_overlays(
      renamed_categories = list(list(source = "obs", field = "cell_type", category = "NK", name = name))
    )))
    out <- small_apply(path, held, dry_run = FALSE)
    rows <- attr(out, "cellucid_apply_report")$plan$rows
    list(rows[rows$kind == "categories-renamed", c("status", "note")], names(S4Vectors::metadata(out)$scrublet$batches))
  }
  slashed <- renamed("NK/T")
  expect_identical(as.list(slashed[[1L]]), list(status = "write", note = .unheld_key_note("NK/T", "NK_T", "scrublet")))
  expect_match(slashed[[1L]]$note, "doublet scores by this column name it \"NK_T\".", fixed = TRUE)
  expect_identical(slashed[[2L]], c("B", "NK_T"))
  plain <- renamed("NK T")
  expect_identical(as.list(plain[[1L]]), list(status = "write", note = NA_character_))
  expect_identical(plain[[2L]], c("B", "NK T"))
  # Where no record names a group by a key, there is nothing to say.
  S4Vectors::metadata(held)$scrublet <- NULL
  expect_identical(renamed("NK/T")[[1L]]$note, NA_character_)
})

test_that("a record names its groups as the object calls them through every apply that renamed them", {
  skip_without_sce()
  # Computed by leiden's 0, 1 and 2, or by the names a run on the object as it is now had for them.
  # Each of a history of its own: the names an object holds of one are not taken back by another.
  by_leiden <- function(categories, renames = character(), column = NULL) {
    result <- mounted(strrep("b", 64L), naming_elements("leiden", categories), method = "dendrogram")
    result$mounted$recipe$inputs <- list(list(role = "groupby", slot = "obs", key = "leiden", modality = NULL, from = "dataset", columns = NULL))
    computed_session(list(result), set = list(`field-overlays` = session_overlays(
      renamed_fields = if (is.null(column)) list() else list(list(source = "obs", key = "leiden", name = column)),
      renamed_categories = lapply(names(renames), function(was) list(source = "obs", field = "leiden", category = was, name = renames[[was]]))
    )), history = paste(c(categories, renames), collapse = " "))
  }
  applied <- function(path, data) {
    out <- small_apply(path, data, dry_run = FALSE)
    list(object = out, rows = unname(paga_rows(attr(out, "cellucid_apply_report")$plan)))
  }
  written <- c("write NA", "write NA")
  unchanged <- c("unchanged NA", "unchanged NA")
  first <- applied(by_leiden(c("0", "1", "2"), c(`1` = "one"), "clusters"), tiny_sce())
  expect_identical(first$rows, written)
  expect_identical(names_held(first$object, "clusters"), c("0", "one", "2"))
  # Its own names again, and names given since: the records follow, held already under the key of the column's new name.
  expect_identical(applied(by_leiden(c("0", "1", "2"), c(`1` = "one"), "clusters"), first$object)$rows, unchanged)
  then <- applied(by_leiden(c("0", "1", "2"), c(`2` = "two"), "clusters"), first$object)
  expect_identical(then$rows, unchanged)
  expect_identical(names_held(then$object, "clusters"), c("0", "one", "two"))
  # Computed on what the object was before both applies, between them, and is now; the object without the records.
  opened_again <- then$object
  S4Vectors::metadata(opened_again)[c("dendrogram_clusters", "scrublet")] <- NULL
  S4Vectors::metadata(opened_again)$cellucid$computed <- NULL
  for (categories in list(c("0", "1", "2"), c("0", "one", "2"), c("0", "one", "two"))) {
    again <- applied(by_leiden(categories), opened_again)
    expect_identical(again$rows, written)
    expect_identical(names_held(again$object, "clusters"), c("0", "one", "two"))
  }
  # Two categories that took each other's names in one apply.
  swap <- by_leiden(c("0", "1", "2"), c(`0` = "1", `1` = "0"))
  swapped <- applied(swap, tiny_sce())
  expect_identical(names_held(swapped$object, "leiden"), c("1", "0", "2"))
  expect_identical(applied(swap, swapped$object)$rows, unchanged)
  # The object holds the categories in another order: a dendrogram, by their places, is not written; doublet scores,
  # by their names, are.
  reordered <- tiny_sce()
  reordered$leiden <- factor(reordered$leiden, levels = c("2", "0", "1"))
  held <- applied(by_leiden(c("0", "1", "2"), c(`1` = "one")), reordered)
  expect_identical(held$rows, c(paste("not-applied", .computed_unaligned_note("dendrogram_leiden", "leiden", 3L, c("0", "1", "2"), c("2", "0", "1"))), "write NA"))
  expect_identical(names(S4Vectors::metadata(held$object)$scrublet$batches), c("0", "one", "2"))
  # A field of the person's own, renamed since with one of its categories.
  own <- own_paga_session(key = "types", categories = c("a", "B", "c"), more = naming_elements("mine", c("a", "b", "c")))
  out <- applied(own, tiny_sce())
  expect_identical(out$rows, rep("write NA", 4L))
  expect_identical(names_held(out$object, "types"), c("a", "B", "c"))
  expect_identical(applied(own, out$object)$rows, rep("unchanged NA", 4L))
})

# What a step calls the dataset's columns (`columns`, old name naming the new one) and categories (each c(column, category, name)).
names_step <- function(columns = character(), categories = list(), ...) {
  session_overlays(
    renamed_fields = lapply(names(columns), function(key) list(source = "obs", key = key, name = columns[[key]])),
    renamed_categories = lapply(categories, function(of) list(source = "obs", field = of[[1L]], category = of[[2L]], name = of[[3L]])), ...
  )
}

test_that("what a result was computed by is found by the session's name, whatever earlier applies called it", {
  # The web app's own cases (history-anndata-copy.test.mjs).
  skip_without_sce()
  clusters <- mounted(strrep("a", 64L), list(computed_labels))
  paga <- function(groups, categories) {
    result <- mounted(strrep("b", 64L), paga_elements(groups, categories), method = "paga")
    result$mounted$recipe$inputs <- list(list(role = "groups", slot = "obs", key = groups, modality = NULL, from = "dataset", columns = NULL))
    result
  }
  both <- list(clusters, paga("clusters", c("0", "1")))
  session <- function(results, ...) computed_session(results, set = list(`field-overlays` = names_step(...)))
  applied <- function(path, data) {
    out <- small_apply(path, data, dry_run = FALSE)
    rows <- attr(out, "cellucid_apply_report")$plan$rows
    rows <- rows[rows$kind != "presentation", ]
    from <- vapply(rows$from, function(from) if (length(from) > 0L) from[[1L]] else NA_character_, "")
    list(object = out, rows = paste(rows$name, from, rows$status, rows$note, sep = " | "))
  }
  held <- function(data) SummarizedExperiment::colData(data)

  # A computed column the apply writes and renames, renamed again by the next: found where it is, with what follows it.
  first <- applied(session(both, c(clusters = "types"), list(c("clusters", "0", "T"))), tiny_sce())
  again <- applied(session(both, c(clusters = "states"), list(c("clusters", "0", "T cells"))), first$object)
  expect_identical(again$rows, c(
    "obs/clusters | NA | unchanged | NA", "uns/paga | NA | unchanged | NA", "uns/clusters_sizes | NA | unchanged | NA",
    paste0("states | types | write | ", .renamed_column_note()), "T cells | T | write | NA"
  ))
  expect_false("types" %in% names(held(again$object)))
  expect_identical(levels(held(again$object)$states), c("T cells", "1"))
  expect_identical(S4Vectors::metadata(again$object)$paga$groups, "states")
  expect_true("states_sizes" %in% names(S4Vectors::metadata(again$object)))
  # A step before the result says nothing of the column it made: its names stay.
  expect_identical(applied(session(list()), again$object)$rows, character())

  # Two columns that exchanged names in an earlier apply: a result by one of them is by the session's, and is not
  # written under a name the other has now.
  swap <- c(leiden = "cell_type", cell_type = "leiden")
  exchanged <- applied(session(list(), swap), tiny_sce())$object
  expect_identical(levels(held(exchanged)$cell_type), c("0", "1", "2"))
  note <- .computed_grouping_name_note("obs['cell_type']", "leiden")
  expect_identical(applied(session(list(paga("leiden", c("0", "1", "2"))), swap), exchanged)$rows, c(
    paste(c("uns/paga", "uns/leiden_sizes"), "| NA | not-applied |", note), "cell_type | leiden | unchanged | NA", "leiden | cell_type | unchanged | NA"
  ))

  # A computed column that is not applied (the object holds another of its own under the key): what the session calls it
  # and its categories is not that other column's.
  own <- tiny_sce()
  own$clusters <- factor(rep(c("a", "b"), 3L))
  kept <- applied(session(list(clusters), c(clusters = "types"), list(c("clusters", "0", "T"))), own)$rows
  expect_identical(kept[-1L], paste(c("types | clusters", "T | 0"), "| not-applied |", .unapplied_column_note("clusters")))

  # The session opened on the copy, a name of it renamed there: the two renames are of one category, applied once or again.
  opened <- applied(session(list(), categories = list(c("leiden", "0", "T"))), tiny_sce())$object
  chained <- session(list(), categories = list(c("leiden", "0", "T"), c("leiden", "T", "T cells")))
  once <- applied(chained, opened)
  expect_identical(once$rows, "T cells | T | write | NA")
  expect_identical(applied(chained, once$object)$rows, c("T cells | 0 | unchanged | NA", "T cells | T | unchanged | NA"))

  # A text column's two values that exchange names do so at once, as a factor's levels do.
  text <- applied(session(list(), categories = list(c("label", "x0", "x1"), c("label", "x1", "x0"))), tiny_sce())$object
  expect_identical(text$label, rep(c("x1", "x0"), 3L))
})

test_that("a column named as a modality's is that modality's, whatever wrote it, and an apply finds it again", {
  skip_without_sce()
  object <- tiny_sce()
  SingleCellExperiment::mainExpName(object) <- "rna"
  SingleCellExperiment::altExp(object, "adt") <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = matrix(1, 1L, ncol(object), dimnames = list("CD3", colnames(object))))
  )
  mapping <- session_mapping(modality = "rna")
  mine <- session_user_category("f1", "mine_adt", c("a", "b"), rep(0:1, 3L))
  overlays <- names_step(c(cell_type = "types_rna"), list(c("cell_type", "T", "T cells")), user_fields = list(mine))
  path <- computed_session(list(), mapping = mapping, set = list(`field-overlays` = overlays), opening = session_state(mapping = mapping))
  rows <- function(data) {
    rows <- small_apply(path, data)$rows
    rows[rows$kind != "presentation", c("kind", "name", "status")]
  }
  first <- rows(object)
  expect_identical(paste(first$name, first$status), c("rna:types write", "T cells write", "adt:mine write"))
  applied <- small_apply(path, object, dry_run = FALSE)
  expect_identical(names(SummarizedExperiment::colData(applied)), c("types_rna", "leiden", "label", "count", "mine_adt"))
  expect_identical(levels(applied$types_rna), c("B", "T cells", "NK"))
  again <- rows(applied)
  expect_identical(paste(again$name, again$status), c("rna:types unchanged", "T cells unchanged", "adt:mine unchanged"))
  expect_false(attr(small_apply(path, applied, dry_run = FALSE), "cellucid_apply_report")$applied)
})

test_that("what a step uses is found under the name an earlier apply gave it", {
  # A column the step copies, or chose its cells by, which the object calls otherwise since an earlier apply.
  skip_without_sce()
  columns <- c(leiden = "clusters", count = "total")
  session <- function(...) computed_session(list(), set = list(`field-overlays` = names_step(columns, ...)))
  first <- small_apply(session(), dry_run = FALSE)
  out <- small_apply(session(user_fields = list(session_user_copy("user_1", "count (copy)", "obs", "count"))), first, dry_run = FALSE)
  expect_identical(out[["count (copy)"]], as.double(out$total))

  spec <- list(method = "stratified", k = 4, seed = 0, field = "leiden", allocation = "proportional", minPerCategory = 1)
  chosen <- function(data, column_of) {
    .session_known_cells(NULL, list(open = spec, genes = NULL), .session_view(data, list()), 6L, "s1", column_of)
  }
  expect_length(chosen(tiny_sce(), identity), 4L)
  expect_identical(chosen(first, function(key) columns[[key]]), chosen(tiny_sce(), identity))
})

test_that("an analysis's groups are named as their categories are called now", {
  groups <- c("b", "a", "small groups")
  places <- c(1, 0, -1)
  named <- function(column, fields = list()) {
    grouping <- list(field = "shown", columns = list(column), categories = list("a", "b"))
    markers <- list(stats = list(groups = lapply(groups, function(name) list(groupName = name))),
                    metadata = list(groupBy = "shown", grouping = grouping, groupCategories = places))
    enrichment <- list(source = list(analysis = "markers", of = "shown", grouping = grouping),
                       columns = Map(function(name, category) list(name = name, category = category), groups, places, USE.NAMES = FALSE))
    grouped <- .markers_grouped_by(markers)
    expect_identical(.enrichment_grouped_by(enrichment), grouped)
    .group_names_of(grouped, c(batch = "donor"), function(key) if (identical(key, "batch")) key,
                    function(column) list(lists = list(c("b", "a")), after = c("b", "A")), fields)
  }
  called <- function(column, ...) list(groupby = column, groups = c(..., "small groups"))
  # The dataset's column, its categories in another order now, by the names it had at the run; one it lacks as it ran.
  expect_identical(named(list(key = "batch", modality = NULL)), called("donor", "b", "A"))
  expect_identical(named(list(key = "gone", modality = NULL)), called("gone", "b", "a"))
  # A field of the person's own, by its categories' places while it says the same of each cell.
  codes <- .native_sha256(writeBin(c(0L, 1L, 0L), raw(), size = 4L, endian = "little"))
  fields <- list(user_1 = list(key = "types", status = "write", values = factor(c("A", "B", "A"))))
  own <- function(...) list(key = "shown", modality = NULL, user = "user_1", ...)
  expect_identical(named(own(values = codes), fields), called("types", "B", "A"))
  expect_identical(named(own(values = "of other cells"), fields), called("types", "b", "a"))
  expect_identical(named(own(values = codes)), called("shown", "b", "a"))
  # A result that does not say its groups' column, and one of a contrast, which has none.
  expect_round_trip_refusal(.grouped_by("shown", NULL, groups, places), "apply-result-content")
  expect_null(.enrichment_grouped_by(list(source = list(analysis = "differential", of = "T vs B"))))
})

test_that("an enrichment's programs are named as the columns of the table of that very result", {
  # By the result and the column's name at its run, whatever the enrichment called it then; as then where the step has
  # that result no more, though another has a table of the same name.
  id <- strrep("a", 64L)
  result <- list(source = list(analysis = "programs", of = "X_cnmf", result = id),
                 columns = list(list(id = "Program 2", name = "NK"), list(id = "Program 1", name = "Program 1")))
  named <- function(tables) .group_names_of(.enrichment_grouped_by(result), character(), function(key) NULL, function(column) NULL, list(), tables)
  names <- c(`Program 1` = "Interferon", `Program 2` = "NK/T")
  expect_identical(named(stats::setNames(list(names), id)), list(groupby = "X_cnmf", groups = c("NK/T", "Interferon")))
  as_ran <- list(groupby = "X_cnmf", groups = c("NK", "Program 1"))
  expect_identical(named(stats::setNames(list(names), strrep("b", 64L))), as_ran)
  expect_identical(named(list()), as_ran)
  result$source$result <- NULL
  expect_round_trip_refusal(.enrichment_grouped_by(result), "apply-result-content")
})

test_that("a field that is a column of an obsm element is the object's when it holds that column, and the session's when it computed it", {
  skip_without_sce()
  made <- utils::modifyList(computed_embedding, list(about = list(shape = list(6L, 2L))))
  colored <- function(key) {
    computed_session(list(mounted(strrep("a", 64L), list(made))),
                     opening = session_state(`active-field` = list(views = list(NULL))),
                     set = list(`active-field` = list(views = list(list(source = "obs", key = key)))))
  }
  # X_made is the session's own: its columns are not asked of the dataset.
  expect_identical(small_apply(colored("X_made[1]"))$requires$obs, character())
  # The object's umap reduction is obsm['X_umap'], of two columns: X_umap[1] is held, X_umap[2] is not.
  expect_identical(small_apply(colored("X_umap[1]"))$requires$obs, "X_umap[1]")
  expect_round_trip_refusal(small_apply(colored("X_umap[2]")), "apply-field-missing")
  # A copy of an obsm column's values, read as the viewer reads them.
  fields <- session_overlays(user_fields = list(session_user_copy("user_obs_value_1", "copy of umap 1", "obs", "X_umap[1]")))
  out <- cellucid_apply_plan(small_apply(small_session(list(set = list(`field-overlays` = fields)))))
  expect_identical(out$`copy of umap 1`, small_umap()[, 2L])
})

test_that("a session saved on a file applies to the object made from it, each obsm key with X_ or without", {
  skip_without_sce()
  skip_without_seurat()
  n <- 6L
  # The file's obsm: X_umap, spatial (a layout without X_) and scanvi (the latent, without X_; Suo's). The object made
  # from it holds each as the reduction the key is written as: umap (scater's UMAP), spatial and scanvi, which read
  # alone are X_spatial and X_scanvi.
  umap <- small_umap(n)
  spatial <- umap * 3 + 1
  scanvi <- cbind((seq_len(n) - 1) / 4, (n - seq_len(n)) / 2, (seq_len(n) - 1) * 3)
  sce <- tiny_sce(n)
  SingleCellExperiment::reducedDims(sce) <- list(UMAP = umap, spatial = spatial, scanvi = scanvi)
  seurat <- suppressWarnings(SeuratObject::CreateSeuratObject(Matrix::Matrix(SummarizedExperiment::assay(sce, "logcounts"), sparse = TRUE)))
  reduction <- function(values, key) {
    dimnames(values) <- list(colnames(seurat), paste0(key, seq_len(ncol(values))))
    suppressWarnings(SeuratObject::CreateDimReducObject(values, key = key, assay = "RNA"))
  }
  # as.Seurat() keeps a SingleCellExperiment's names, scater's UMAP among them.
  converted <- seurat
  seurat[["umap"]] <- reduction(umap, "UMAP_")
  converted[["UMAP"]] <- reduction(umap, "UMAP_")
  seurat[["spatial"]] <- converted[["spatial"]] <- reduction(spatial, "spatial_")
  seurat[["scanvi"]] <- converted[["scanvi"]] <- reduction(scanvi, "scanvi_")
  enabled <- function(...) lapply(c(...), function(key) list(key = key, columns = list(0L, 1L)))
  mapping <- session_mapping(embeddings = list(enabled = enabled("X_umap", "spatial"),
                                               defaults = list(`1d` = NULL, `2d` = list(key = "spatial", columns = list(0L, 1L)), `3d` = NULL)),
                             latent = "scanvi")
  # The cell order is digested on spatial; the step colors by scanvi[1] and copies scanvi[2].
  session_of <- function(mapping, digest = cellucid:::.apply_cell_order_digest(spatial)) {
    path <- tempfile(fileext = ".cellucid-session")
    fields <- session_overlays(user_fields = list(session_user_copy("user_obs_value_1", "scanvi 2", "obs", "scanvi[2]")))
    step <- list(set = list(`field-overlays` = fields, `active-field` = list(views = list(list(source = "obs", key = "scanvi[1]")))))
    root <- session_state(mapping = mapping, `active-field` = list(views = list(NULL)))
    session_file(path, session_fingerprint(n, 2L, dataset_id = "exact", data_mapping = mapping, embedding = "spatial", digest = digest),
                 list(list(id = "t1", name = "History 1", root = root, steps = list(step))))
  }
  path <- session_of(mapping)
  objects <- list(sce = sce, seurat = seurat, converted = converted)
  for (kind in names(objects)) {
    object <- objects[[kind]]
    plan <- small_apply(path, data = object)
    expect_identical(plan$requires$obs, "scanvi[1]", info = kind)
    out <- cellucid_apply_plan(plan)
    expect_identical(unname(out$`scanvi 2`), scanvi[, 3L], info = kind)
    # Read alone, each reduction is X_<name>; read against the session, under the key it names.
    expect_identical(names(cellucid:::.session_view(object, list())$obsm), c("X_umap", "X_spatial", "X_scanvi"), info = kind)
    expect_identical(names(cellucid:::.session_view(object, list(), c("X_umap", "spatial", "scanvi"))$obsm), c("X_umap", "spatial", "scanvi"), info = kind)
    # The cell order is checked on spatial, as on the file.
    expect_round_trip_refusal(small_apply(session_of(mapping, digest = "0123456789abcdef"), data = object), "apply-other-cell-order", info = kind)
    # A key a reduction is read as wins: a session naming X_scanvi and scanvi (two arrays of the file) finds the
    # object's one scanvi as X_scanvi, and no scanvi.
    both <- session_mapping(embeddings = list(enabled = enabled("X_scanvi", "X_umap"),
                                              defaults = list(`1d` = NULL, `2d` = list(key = "X_umap", columns = list(0L, 1L)), `3d` = NULL)),
                            latent = "scanvi")
    expect_round_trip_refusal(small_apply(session_of(both), data = object), "apply-mapping-missing", info = kind)
  }
})

# --- The structure table --------------------------------------------------------------

test_that("the structure table is the web app's byte for byte", {
  expect_shared_file("inst/computed_structures.json", "tests/fixtures/computed-structures.json")
})

test_that("every structure a method writes has a writer", {
  document <- cellucid:::.computed_structures()
  expect_identical(document$schema, 5L)
  for (name in names(document$structures)) {
    structure <- document$structures[[name]]
    expect_true(paste0(structure$form, "/", structure$axis %||% "") %in% names(cellucid:::.computed_writers),
                info = paste0(name, ": R/session-computed.R writes no ", structure$form, " on ", structure$axis %||% "nothing"))
    expect_true(startsWith(name, paste0(structure$slot, ".")), info = name)
  }
  # The golden histories and the shared table hold a result of every one, so each writer above is run on real values.
  expected <- computed_expected()
  elements <- c(expected$elements, mudata_expected()$computed$elements, unlist(unname(expected$replaced), recursive = FALSE), unlist(unname(expected$removed), recursive = FALSE))
  held <- unique(vapply(elements, function(element) element$structure, ""))
  table <- cellucid_read_fixture("computed_table.json")$element$structure
  expect_setequal(union(held, table), names(document$structures))
})
