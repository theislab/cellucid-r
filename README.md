<p>
  <img src="https://raw.githubusercontent.com/theislab/cellucid-python/main/cellucid-logo.svg" alt="Cellucid logo" width="240">
</p>

[![R-CMD-check](https://github.com/theislab/cellucid-r/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/theislab/cellucid-r/actions/workflows/R-CMD-check.yaml)
[![Documentation Status](https://readthedocs.org/projects/cellucid/badge/?version=latest)](https://docs.cellucid.com/en/latest/user_guide/r_package/index.html)
[![License: BSD-3-Clause](https://img.shields.io/badge/license-BSD--3--Clause-blue.svg)](https://opensource.org/licenses/BSD-3-Clause)

# Cellucid (R)

**Prepare, view and analyze single-cell data with Cellucid, from R.**

Cellucid is a free, open-source web app for single-cell data. Open a count matrix or an annotated file, find cell types, compare conditions and samples, and make figures.

The R package `cellucid` (repository: `cellucid-r`) opens a Seurat, SingleCellExperiment or SummarizedExperiment object in the Cellucid
viewer from R — in the RStudio or Positron Viewer pane or a browser, with no Python — and writes it (or your
embeddings, metadata, gene expression, neighbor graph and vector fields) as a **Cellucid-ready AnnData**: a standard
AnnData Zarr store that the Cellucid web app opens directly and Python's `anndata` reads like any other. Several assays
become a **Cellucid-ready MuData**.

Never used Cellucid? [Start here](https://docs.cellucid.com/en/latest/user_guide/web_app/h_analysis/11_screenshots.html): one analysis on a built-in sample, from a
click to a table, in the web app; from R, [explore a Seurat object](https://docs.cellucid.com/en/latest/user_guide/r_package/f_notebooks_tutorials/04_explore_a_seurat_object_from_r.html).

> **Active package version — 0.9.10** <!-- CELLUCID_VERSION -->
>
> Version 0.9.10 is the active Cellucid for R source and documentation version, <!-- CELLUCID_VERSION -->
> and it is the CRAN submission release. The CRAN package index is authoritative
> for registry availability; the Installation guide below gives both exact
> installation paths.

## Highlights

- **View an object from R**: `cellucid_view(seu)` serves the object from memory as the store `cellucid_prepare()`
  would write, uncompressed over loopback and making only what the viewer reads (a million-cell object's first
  gene in about a third of a second, never transposing its matrix), so a 100,000-cell object opens in under a
  second; do anything a person can do in the
  viewer from R -- every action of its catalog, `cellucid_act(viewer, "color.by", ...)` or its own function,
  `cellucid_color_by()`, `cellucid_highlight_cells()`, `cellucid_history_get()`, ... -- each one step of the
  viewer's history, labeled as R's; have the viewer compute in the browser with one
  `cellucid_compute_<method>()` for each of Compute's methods (`cellucid_compute_pca()`, `cellucid_compute_umap()`,
  ..., generated from the web app's action catalog), from the families Prepare, Integration (batch correction),
  Neighbors and embeddings, Tissue, Clustering, Trajectory, Scores, Quality, Conditions, Perturbation, Cell types and Ligand-receptor (scanpy's and Palantir's parameter names and keys; nothing is computed in R; the methods
  are listed in [the methods guide](https://docs.cellucid.com/en/latest/user_guide/web_app/h_analysis/14_compute_methods.html)); listen with `cellucid_on("selection", ...)`; ask for its session (its whole
  history) with `cellucid_request_session()` (then `cellucid_session_result()`), read it with
  `cellucid_read_session()` -- histories, branches, groups, steps, notes and turns as data frames (`cellucid_steps()`,
  `cellucid_groups()`, `cellucid_turns()`, ...), the methods paragraph and pseudocode of a branch -- and apply any step or branch back
  onto the object with `cellucid_apply_session()` (a plan first, then `cellucid_apply_plan()`; each apply recorded; what Compute made in
  the viewer -- clusterings, embeddings, graphs, QC columns, gene selections (also `VariableFeatures()`), PCA, a
  trajectory -- is written
  too, where R keeps that kind of data, and the Marker genes results as scanpy's `rank_genes_groups` and the
  Enrichment results as one table each, `enrichment`; saved with
  `saveRDS()`, the object opens in the web app with each of them in its place);
  group R's actions into one turn of the history with `cellucid_turn()`, hear every change with
  `cellucid_on("history_changed", ...)` and push a session file into the viewer with `cellucid_load_session()`, or run its steps
  again on another dataset with `cellucid_replay_session()`;
  write everything made in it (highlights, labels, scores, gene sets) back onto the
  object in one call with `cellucid_pull(seu, viewer)` (or from the web app's exports,
  `cellucid_pull(seu, "exports/")`), and send a column to it with `cellucid_push()` (an embedding with
  `cellucid_push_embedding()`, a neighbor graph with `cellucid_push_graph()`, a gene set with
  `cellucid_gene_set_save()`); `cellucid_serve()` for a cluster behind an SSH tunnel; in a
  Jupyter notebook (IRkernel) the viewer is the cell's output, the widget `cellucid-python` shows, with no port
- **Objects in, directly**: `cellucid_prepare(data = seu)` reads Seurat (v3–v5), SingleCellExperiment and
  SummarizedExperiment objects as the web app reads them, those anndataR makes from an AnnData among them; any
  argument given replaces that component. The neighbor graph is written with scanpy's record of it
  (`uns['neighbors']`) when the object holds one
- **One standard format**: an AnnData Zarr store (format 2, or 3 with `zarr_format = 3`) with consolidated
  metadata — a `.zarr` folder for GitHub (`format = "zarr"`), or one `.zarr.zip` file (`format = "zarr.zip"`) for
  everywhere else: single-file hosts (Zenodo, Figshare, Hugging Face, S3, a lab server), local files,
  `cellucid serve` and Jupyter
- **Fast in the browser**: gene-major expression (CSC), chunked for range reads, byte-shuffled where that helps
  and compressed with deflate, which browsers decompress natively; a `.zarr.zip` keeps its metadata at the end
  of the archive, so it opens with one read
- **Subsamples read only their cells**: the cells are stored (and served by `cellucid_view()`) in priority order
  (`priority_seed`, default 0), so a share the viewer opens is the first rows of every array and the first values
  of every gene; `cellucid_subsample_cells()` gives exactly the cells the viewer and Python's
  `cellucid.subsample_cells()` keep, and `cellucid_restore_original_order()` puts an object read from such a file
  back in the order its cells were given
- **Self-describing**: the dataset's id, name, citation, source, and launch defaults live in `uns['cellucid']`,
  with each categorical `obs` column's outlier quantiles in the latent space named by `latent_key`, so the
  viewer's outlier filter works as soon as the file opens
- **Light dependencies**: `jsonlite`, and `httpuv`, `later`, `promises` and `curl` for the viewer (optional: `Matrix`,
  `SeuratObject`, `SingleCellExperiment` / `SummarizedExperiment`, each needed only for its own objects;
  `IRkernel` and `IRdisplay` for the viewer in a Jupyter notebook)
- **Flexible inputs**: R objects, or raw matrices and data frames

Every value is stored as float32 (embeddings, expression, vector fields, the
graph; expression as float64 only for integer counts above 2^24, which float32
cannot hold exactly). `NA` in the expression matrix or in a column is a missing
value; an infinity is refused. A neighbor graph must be finite and exactly symmetric, with a
zero diagonal and non-negative weights; a stored zero in a sparse input is not
an edge and is dropped.

`gene_expression` is always interpreted as cells × genes. Cellucid validates
its row and column counts but never guesses or transposes orientation; for a
square matrix, shape alone cannot reveal a genes × cells input.

## Installation

Use the dedicated Installation guide to choose CRAN or GitHub based on current
registry availability. To install the active source directly from the official
GitHub repository:

```r
install.packages("remotes")
remotes::install_github("theislab/cellucid-r")
```

Source installation compiles a few small C routines (checksums, the outlier
quantiles, one-pass matrix checks, the decoders of a saved session, linked
against zlib) and therefore needs Rtools on Windows, the Xcode Command Line
Tools on macOS, or a C toolchain plus the R and zlib development headers on
Linux. A
platform CRAN binary, when available, does not require a local compiler.

Optional but recommended (sparse expression matrices and neighbor graphs):

```r
install.packages("Matrix")
```

See the dedicated [Installation guide](https://theislab.github.io/cellucid-r/articles/installation.html)
for requirements, verification, upgrades, and the CRAN availability status.

## Quickstart

```r
library(cellucid)

# View an object
viewer <- cellucid_view(seu)                 # a Seurat, SingleCellExperiment or SummarizedExperiment
cellucid_color_by(viewer, field = list(source = "obs", key = "seurat_clusters"))
cellucid_selection(viewer)                   # the cells you selected in the viewer
seu <- cellucid_pull(seu, viewer)            # every highlight, label and score made in the viewer, as meta.data columns
cellucid_push(viewer, seu$seurat_clusters, key = "clusters")  # a column, into the viewer, under a key it does not hold
cellucid_push_embedding(viewer, Embeddings(seu, "pca")[, 1:2], key = "X_pca_2d")  # an embedding of yours
cellucid_push_graph(viewer, seu[["RNA_snn"]], key = "snn")                # a neighbor graph of yours
cellucid_stop(viewer)                        # when you are done

# Write it for sharing
cellucid_prepare("pbmc.zarr", "zarr", data = seu, dataset_id = "pbmc", dataset_name = "PBMC")

# Or write components you hold as matrices

cellucid_prepare(
  out_path = "my_dataset.zarr",       # or "my_dataset.zarr.zip" with format = "zarr.zip"
  format = "zarr",
  embeddings = list(                  # obsm: any number, every column kept
    X_umap = umap,
    X_pca = pca
  ),
  dataset_id = "my-dataset",
  dataset_name = "My dataset",
  obs = obs,                          # data.frame, one row per cell
  var = var,                          # data.frame, one row per gene
  gene_expression = expr,             # cells × genes, sparse or dense
  connectivities = knn,               # optional cells × cells graph
  embedding_defaults = c("2d" = "X_umap"),
  latent_key = "X_pca"
)
```

A count matrix with its cells and genes is enough: an object with no reduction is written with an empty `obsm`, opens
in the viewer with nothing drawn, and Cellucid computes an embedding there.

In a Jupyter notebook show the viewer in one cell and call `cellucid_pull()` in
the next: R hears the viewer between cells. Seven runnable notebooks, each
with a Python twin and an "Open in Colab" badge, walk through the round trip:
[Notebook tutorials](https://docs.cellucid.com/en/latest/user_guide/r_package/f_notebooks_tutorials/index.html).

Open a `.zarr.zip` file from your computer in the web app at
<https://app.cellucid.com>, or a `.zarr` folder or `.zarr.zip` file published at
a web address with the **Link or server** address bar; read either in Python with
`anndata.read_zarr()`, a `.zarr.zip` as `anndata.read_zarr(zarr.storage.ZipStore(path, mode="r"))` (its cells in priority order: `cellucid.restore_original_order()` in Python, or
`cellucid_restore_original_order()` on what anndataR or zellkonverter read, gives them back in the order you
passed them). For anndataR, write the store with `zarr_format = 3`: it leaves out the byte-shuffled arrays of
Zarr format 2.

The store is written beside `out_path` under a temporary name and moved into
place only when it is complete; `force = TRUE` replaces an existing store.
Vector fields are stored under scVelo's names and drawn over the embedding they
are named for: `vector_fields = list(velocity = list(X_umap = v))` stores
`obsm['velocity_umap']`, and `X_branches = vb` stores `obsm['velocity_branches']`,
both listed by the viewer as the field `velocity`. `cellucid_transition_drift()` computes such a field
from a cell-cell transition matrix (CellRank's, for example), the computation of Python's
`compute_transition_drift()`. Repeated cell or gene names are made unique the way
anndata does it (`MATR3`, `MATR3-1`), and `var_gene_id_column` names the `var`
column, such as gene symbols beside Ensembl row names, that the viewer shows.

## AI apps on your computer

`cellucid_mcp()` is a local MCP server that lets an AI app on your computer
(Claude Code, Claude Desktop and others) work in a Cellucid viewer, with the web
app's own tools under your permission settings: every change is a step of
your history, asked in the viewer's confirm card (and in the app) when your
settings say so, and one Undo turn takes the agent's turn back. Register it
once:

```sh
claude mcp add cellucid -- Rscript -e "cellucid::cellucid_mcp()"
```

Agent access is off until then: the server's first start makes the agents
folder in your user cache, and only from then on does a viewer publish itself
there (until then no viewer writes anything for agents; delete the folder to
turn access off). It drives the newest viewer open on this computer
(`cellucid_view()` or `cellucid_serve()` in R, `show_anndata()` in Python);
`viewer =` names one, and `open = "data.zarr"` serves a file in a viewer of
its own. A viewer opened before the server first ran is reached once opened
again. A notebook widget's viewer (IRkernel) has no server and is not
reached. A dataset's
"Agents see names and summaries only" switch, set in the viewer, applies to
these agents too. See `?cellucid_mcp`.

## Documentation and ecosystem

- [R package guide](https://docs.cellucid.com/en/latest/user_guide/r_package/index.html)
  with pages for
  [Seurat](https://docs.cellucid.com/en/latest/user_guide/r_package/e_integrations_recipes/01_seurat_recipe.html)
  and
  [SingleCellExperiment](https://docs.cellucid.com/en/latest/user_guide/r_package/e_integrations_recipes/02_singlecellexperiment_recipe.html)
  objects, for viewing them from R (Viewing and loading), and
  [notebook tutorials](https://docs.cellucid.com/en/latest/user_guide/r_package/f_notebooks_tutorials/index.html)
- [Complete Cellucid documentation](https://docs.cellucid.com/en/latest/)
- [Live web application](https://app.cellucid.com) and
  [web viewer source](https://github.com/theislab/cellucid)
- [Python package](https://github.com/theislab/cellucid-python)
- [Official public demo datasets](https://github.com/theislab/cellucid-datasets)
- [Gene sets, networks, cell type models and gene names](https://github.com/theislab/cellucid-library)
- [Custom dataset repository examples](https://github.com/theislab/cellucid-demo-custom-datasets)
- [Community annotation repository](https://github.com/theislab/cellucid-annotation)
- [R package issues](https://github.com/theislab/cellucid-r/issues)
- Citation: `citation("cellucid")`

## Citation

<!-- BEGIN cellucid-citation (generated from CITATION.cff in theislab/cellucid; do not edit) source-sha256=4b12f9517a20c0e915bcfc2de6ea086f219d50316be1689c96bc0b8fffecf3ca body-sha256=e721926c2b021b04737611b6e36022204b765785262b709625d933ffaeb8d42c -->
If you use Cellucid, please cite it with the version you used:

Inecik, K. *Cellucid*, version x.y.z. https://www.cellucid.com

**Cite** at the foot of the web app and `citation("cellucid")` in R give it with your version. BibTeX and other formats: [Citing Cellucid](https://docs.cellucid.com/en/latest/citing.html).
<!-- END cellucid-citation -->

## Community

- Contributing: [CONTRIBUTING.md](https://github.com/theislab/cellucid-r/blob/main/CONTRIBUTING.md)
- Code of Conduct: [CODE_OF_CONDUCT.md](https://github.com/theislab/cellucid-r/blob/main/CODE_OF_CONDUCT.md)
- Security: [SECURITY.md](https://github.com/theislab/cellucid-r/blob/main/SECURITY.md)
- Support: [SUPPORT.md](https://github.com/theislab/cellucid-r/blob/main/SUPPORT.md)
- GitHub citation metadata: [CITATION.cff](https://github.com/theislab/cellucid-r/blob/main/CITATION.cff)

## License

BSD-3-Clause
