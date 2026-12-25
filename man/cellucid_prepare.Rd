% Hand-written and authoritative: this package runs no documentation generator.
% Edit this file directly. tests/testthat/test-current-contract.R rebuilds the
% \usage block below into a function and compares it to the real formals of
% cellucid_prepare(), so the two cannot drift apart.
\name{cellucid_prepare}
\alias{cellucid_prepare}
\title{Write single-cell data as a Cellucid-ready AnnData (or MuData) store}
\usage{
cellucid_prepare(
  out_path,
  format,
  data = NULL,
  embeddings = NULL,
  dataset_id = NULL,
  dataset_name = NULL,
  obs = NULL,
  obs_colors = NULL,
  var = NULL,
  gene_expression = NULL,
  layers = NULL,
  connectivities = NULL,
  neighbors = NULL,
  spatial = NULL,
  fullres_images = FALSE,
  vector_fields = NULL,
  modalities = NULL,
  gene_identifiers = NULL,
  total_counts = NULL,
  total_counts_over = NULL,
  dataset_description = NULL,
  citation_text = NULL,
  citation_url = NULL,
  source_name = NULL,
  source_url = NULL,
  embedding_defaults = NULL,
  latent_key = NULL,
  obs_keys = NULL,
  var_gene_id_column = NULL,
  vector_field_default = NULL,
  normalize_embeddings = NULL,
  centroid_min_points = NULL,
  modality = NULL,
  priority_seed = 0,
  zarr_format = NULL,
  force = FALSE
)
}
\arguments{
\item{out_path}{Required path of the store to write, ending in the suffix of
\code{format}: a folder whose name ends in \code{".zarr"} for
\code{format = "zarr"}, a file whose name ends in \code{".zarr.zip"} for
\code{format = "zarr.zip"}. A path that does not match \code{format} is refused
with the path to write instead. Missing parent folders are created.}
\item{format}{Required kind of output, with no default, because each suits a
different place and only you know where the store goes: \code{"zarr"} writes a
\code{.zarr} folder of small files, the way to publish on GitHub (no file over
100 MB, no Git LFS); \code{"zarr.zip"} writes the same store as one
\code{.zarr.zip} file, for everywhere else: single-file hosts (Zenodo,
Figshare, Hugging Face, S3, a lab server), local files, \code{cellucid serve}
and Jupyter. See the section \emph{Which format?}. Matched as
\code{match.arg()} matches. An \code{.h5ad} file is written by Python's
\code{cellucid.prepare(format = "h5ad")}; this package writes no HDF5, so it
depends on no HDF5 library.}
\item{data}{Optional single-cell object to write: a \pkg{Seurat} object
made by Seurat 3.0 or later (read with \pkg{SeuratObject} 4 or 5;
\code{Assay} and \code{Assay5} assays), a
\pkg{SingleCellExperiment}, or a \pkg{SummarizedExperiment}; or a matrix
(base, \pkg{Matrix}, \pkg{BPCells} or \pkg{DelayedArray}) whose rows are the
genes, named by its row names, and columns the cells. Every other
argument then defaults to what the object holds, and an argument given
replaces that one component; see the section \emph{Writing an object}. With
several assays (Seurat) or alternative experiments (SingleCellExperiment) the
store is a Cellucid-ready MuData. \pkg{SeuratObject} and
\pkg{SingleCellExperiment} are needed only for their own objects.}
\item{embeddings}{Optional named list mapping each \code{obsm} key to a numeric
matrix with one row per cell, such as \code{list(X_umap = umap, X_pca = pca)};
\code{list()} writes none (with \code{data}, none of the object's).
A numeric \code{data.frame}, a \pkg{Matrix} matrix, or a plain numeric vector
(one column) is accepted too. Each one is stored whole, every column, as a
float32 array at its own coordinates; the viewer chooses the columns it plots
and scales them to its view. Every value must be within the float32 range. A
row holding \code{NA} or \code{NaN} (or an infinity) is a cell the embedding
does not place (one computed on some of the cells): it is written as given, the
viewer leaves it out of that embedding's views, and in the latent space it gets
no outlier quantile; at least one cell must have finite coordinates. Each key
becomes a path in the store, see the note on names below.
A numeric \code{data.frame} whose column names are a table's, not only each
column's place (\code{PC1}, \code{PC2} or \code{UMAP_1}, \code{UMAP_2} are
places; the terminal states of a fate table are a table's), is written as an
\code{obsm} data frame of those columns (float32), as anndata keeps a data
frame in \code{obsm}: each column is a field of the cells,
\code{<key>[<name>]}, and the table is never the embedding the file opens on
nor its latent space. A reduction of \code{data} whose columns carry such
names (a \code{reducedDim}'s \code{colnames}) is written so too, and so is a
table \code{\link{cellucid_apply_session}} wrote into \code{data}, whatever
its columns are named (the fates of clusters \code{1}, \code{2}). The names
\code{data} keeps for a matrix's columns in \code{metadata(x)} or \code{misc}
(\code{<key>_columns}, totalVI's \code{protein_names}) are written with it.}
\item{dataset_id}{Portable identifier of the dataset, stored as
\code{uns['cellucid']['id']}: 1--180 ASCII letters, numbers, \code{.},
\code{_}, or \code{-}, beginning with a letter or number, not ending with
\code{.}, and not a Windows device name. Community annotations and dataset catalogs
are keyed on it.}
\item{dataset_name}{Non-empty name of the dataset, shown to the reader
verbatim and stored as \code{uns['cellucid']['name']} and \code{uns['title']};
see the note on displayed text below.}
\item{obs}{Optional \code{data.frame} of cell metadata, one row per cell. Every
column is stored, see the note on column encodings below.}
\item{obs_colors}{Optional named list of Scanpy's colors of categorical
\code{obs} columns, \code{list(cell_type = c("#1f77b4", "#ff7f0e"))}: one
color a category, in the column's category order (a factor's levels; a
character column's values in code-point order). Each is written as
\code{uns['<column>_colors']}, where Scanpy keeps them and the viewer opens
the column in them; a modality's own column is named as the viewer shows it,
\code{<modality>:<column>}, and its colors are written in that modality's
\code{uns}. From \code{data}: the colors the object holds for every
column written (\code{misc[["<column>_colors"]]} of a Seurat object,
\code{metadata(x)[["<column>_colors"]]}, where zellkonverter keeps
\code{uns}); one that cannot be written (not text, fewer colors than
categories, a color that is not hex, a column not written as a categorical)
is left out with a message. Given here, each entry must name a categorical
column written and give at least one hex color (\code{"#rrggbb"},
\code{"#rgb"} or \code{"#rrggbbaa"}, the forms the viewer reads) a category,
or it is refused; \code{list()} writes
none.}
\item{var}{Optional \code{data.frame} of gene metadata, one row per column of
\code{gene_expression}. Every column is stored. Supplying it without
\code{gene_expression} is an error.}
\item{gene_expression}{Optional cells x genes matrix: a \pkg{Matrix} sparse
matrix (stored as a gene-major \code{csc_matrix}), a dense numeric matrix
(stored as a dense array in tall, gene-major chunks), or a matrix held outside
R's memory -- a \pkg{BPCells} matrix or a \pkg{DelayedArray} backend such as
\pkg{HDF5Array} -- read block by block (see Details) and stored as a
\code{csc_matrix}. \code{NA} and \code{NaN} are a missing value (a gene not
measured in a cell), stored as NaN and drawn neutral gray; an infinity is
refused. Values are within the float32 range and stored as float32 -- or the whole matrix as
float64 when every value is a whole number and one exceeds \code{2^24} in
magnitude: integer counts float32 cannot hold exactly. That is decided on
the genes stored, after \code{gene_identifiers} selects them.
A stored zero of a sparse matrix is no value and is dropped; the matrix stays
sparse. Rows are always cells;
Cellucid never transposes the matrix, so transpose a genes x cells matrix with
\code{t()} first.}
\item{layers}{Optional: more matrices of the same cells and genes to store
beside \code{X}, each as \code{layers/<name>}, laid out and checked as
\code{gene_expression} is. The viewer opens on \code{X} and reads a layer when
one is chosen; it computes RNA velocity from the spliced and the unspliced
counts. With \code{data}, the names of what it holds, \code{c("spliced",
"unspliced")}: a layer of the Seurat assay written, or another assay of that
name (its \code{counts}, else its \code{data}, its genes put in the written
assay's order); an assay of a SingleCellExperiment or SummarizedExperiment. For
several modalities, the names by modality, \code{list(RNA = c("spliced",
"unspliced"))}. Without \code{data}, or for a matrix it does not hold, a named
list of cells x genes matrices, each with a column a column of
\code{gene_expression}; \code{gene_identifiers} selects the same genes of each.
Each adds about as much to the store as \code{X}. Default \code{NULL}: none,
and a note names the layers of \code{data} that were not written.}
\item{connectivities}{Optional cells x cells neighbor graph, a \pkg{Matrix}
sparse matrix or a numeric matrix, stored as
\code{obsp['connectivities']} (a float32 \code{csr_matrix}). It must be exactly
symmetric, with finite, non-negative weights; a stored zero is not an edge and
is dropped, and so is the diagonal (a self-loop is no edge: Seurat's
\code{RNA_snn} has 1 there). A directed graph (Seurat's \code{RNA_nn}) is
refused.}
\item{neighbors}{Optional Scanpy record of how \code{connectivities} was made,
a named list as \code{sc.pp.neighbors} writes \code{uns['neighbors']}:
\code{list(connectivities_key = , distances_key = , params = list(use_rep = ,
n_neighbors = , method = , metric = , ...))}. Written as
\code{uns['neighbors']}, the record Scanpy's \code{tl.umap},
\code{tl.diffmap}, \code{tl.paga}, \code{tl.draw_graph} and \code{Neighbors}
read the graph through, and the viewer reads \code{use_rep} as the latent
space the graph was made from. \code{connectivities_key} names
\code{obsp['connectivities']}; \code{params} are written as given, none
added (a vector of length one as a single value); \code{distances_key} is
left out with the distances. An entry no AnnData stores (\code{NA},
\code{NULL}, a factor) or a part of no Scanpy record is refused. Needs
\code{connectivities}; a \code{connectivities} given without it is written
with no record.}
\item{spatial}{Optional images of tissue sections, as Scanpy and squidpy keep
them in \code{uns['spatial']}:
\code{list(<section> = list(images = list(hires = pixels), scalefactors =
list(tissue_hires_scalef = , spot_diameter_fullres = )))}, written there. The
viewer draws them under the cells of \code{obsm['spatial']} (or
\code{X_spatial}), which must be among the embeddings. \code{pixels} is an
array of rows by columns by one, three or four colors, bytes or fractions from
0 to 1, stored as bytes with no opacity;
\code{scalefactors$tissue_<name>_scalef} is the pixels of that image a unit of
the coordinates is long. Default: those the object holds, see "Images of a
tissue" below. Of a section only its images and scale factors are written.}
\item{fullres_images}{Also write the images named \code{fullres}, whose pixels
the coordinates are, each with halved copies of itself down to one of at most
2,048 pixels (\code{fullres_2}, \code{fullres_4}, ...), so that the viewer
reads only what a view shows. \code{FALSE}, the default, leaves them out and
says so: one can be larger than the rest of the file.}
\item{vector_fields}{Optional per-cell vectors drawn over an embedding, keyed by
field and then by the embedding each array belongs to:
\code{list(velocity = list(X_umap = v2, X_umap_3d = v3, X_branches = vb))}. Each
array has one row per cell and one column per column of its embedding, and is
stored under scVelo's name for it, \code{obsm['<field>_<basis>']} for the
embedding \code{X_<basis>} (\code{velocity_umap}, \code{velocity_umap_3d},
\code{velocity_branches}), which the viewer lists as the field
\code{'<field>'} and draws over that embedding. The embedding's key must
therefore start with \code{X_}, and each stored key must read back as its own
field and embedding: a field named like an embedding (\code{X_...}), or a key
another embedding's longer basis claims (field \code{T_fwd} on \code{X_umap}
beside an embedding \code{X_fwd_umap}), is refused.}
\item{modalities}{Optional character vector naming the modalities of
\code{data} to write, in this order: Seurat assays or SingleCellExperiment
experiments (\code{"main"}, or the main experiment's name, and each
\code{altExpNames()}). \code{NULL} writes every one, the Seurat active assay
or the main experiment first. One modality is written as a plain AnnData, with
every cell column of \code{data} under its name there (\code{leiden_ADT}), and
that assay's own graph (\code{ADT_snn}) where \code{data} has one.}
\item{gene_identifiers}{Optional character vector of the genes to store, in the
order given. \code{NULL} stores every gene. The identifiers are matched against
the gene names the viewer shows (\code{var_gene_id_column}, or the \code{var}
row names) after repeated names were made unique, and must be distinct.}
\item{total_counts}{Optional name of the \code{obs} column holding each cell's
total count over \strong{all} its genes, computed before any gene was
selected (Seurat's \code{nCount_RNA}). The viewer normalizes a gene by it
(\code{x * 10,000 / total}) from this one column instead of reading every gene
to sum them, and the totals are of the whole cell where the file stores a
gene panel. Recorded as \code{uns['cellucid']['totalCounts']} with
\code{over = "all genes"}; refused unless the expression matrix holds counts
(whole numbers of at least 0, or counts a program such as RSEM or Salmon
estimated: their totals may hold fractions as they do) and every cell's total
is finite and at least the sum of its stored genes. With several modalities, a named
character vector of one column of the cells' \code{obs} per modality:
\code{c(RNA = "nCount_RNA")}. When \code{NULL} and the matrix holds whole counts,
each cell's sum over the genes stored is written as \code{obs['total_counts']}
(for a modality, \code{mod/<name>/obs/total_counts}, shown as
\code{<name>:total_counts}), recorded with \code{over = "stored genes"} --
unless \code{obs} already has a column of that name, which is kept as given
(and recorded only when it is exactly those sums). Where a cell has a missing
value no sum is written, for its stored genes are not its library: name the
column. The Python package's
\code{prepare(total_counts = )} takes the same.}
\item{total_counts_over}{Optional: what the column \code{total_counts} names
covers. \code{NULL} is \code{"all genes"}, every gene measured;
\code{"source panel"} is every gene of the source's gene panel -- a targeted
or integration panel, more genes than are stored but not the whole
transcriptome (the built-in atlas samples' 8,192 integration genes).
Recorded as the \code{over} of \code{uns['cellucid']['totalCounts']} and
checked as \code{"all genes"} is. With several modalities, one value for
every modality \code{total_counts} names, or a named character vector by
modality (\code{c(RNA = "source panel")}; a modality left out covers all
genes). Refused without \code{total_counts}. The Python package's
\code{prepare(total_counts_over = )} takes the same.}
\item{dataset_description}{Optional description of the dataset, shown
verbatim; stored as \code{uns['cellucid']['description']}.}
\item{citation_text}{Optional text that says how to cite the dataset, stored as
\code{uns['cellucid']['citation']['text']}. Required whenever
\code{citation_url} is supplied.}
\item{citation_url}{Optional absolute \code{http://} or \code{https://} address
of the publication, stored as \code{uns['cellucid']['citation']['url']}.}
\item{source_name}{Optional name of where the data comes from, stored as
\code{uns['cellucid']['source']['name']}. Required whenever \code{source_url} is
supplied.}
\item{source_url}{Optional absolute \code{http://} or \code{https://} address of
the source, stored as \code{uns['cellucid']['source']['url']}.}
\item{embedding_defaults}{Optional launch default: the embedding each view
dimension shows first, by \code{"1d"}, \code{"2d"}, or \code{"3d"}. A value is an
\code{obsm} key, plotted by its first columns, such as
\code{c("2d" = "X_umap")}, or \code{list(key = , columns = )} naming the 1-based
columns to plot, such as \code{list("3d" = list(key = "X_pca", columns = 1:3))}.
Stored as \code{uns['cellucid']['defaults']['embedding<d>d']}, columns
0-based. Without it the viewer chooses.}
\item{latent_key}{Optional \code{embeddings} key of the latent space the
viewer's outlier filter measures in, such as \code{"X_pca"} or
\code{"X_scVI"}: a latent space such as scVI or PCA, never a 2D or 3D layout.
The outlier quantiles of every categorical \code{obs} column (each cell's
distance to its category's center, as the share of its category at that
distance or closer) are computed here and stored in
\code{uns['cellucid']['outlierQuantiles']}, so the viewer filters outliers at
once instead of reading the whole latent space to compute them. See the
section \emph{Outlier quantiles}. Also stored as the launch default
\code{defaults['latentKey']}.}
\item{obs_keys}{Optional launch default: the \code{obs} columns the viewer
shows (of several modalities, one's own as \code{ADT:leiden}), in this order, and after them the columns Cellucid writes into the
file later (an apply, a copy, a save into the folder). Every column is stored
either way. Stored as \code{defaults['obsKeys']}.}
\item{var_gene_id_column}{Optional launch default: the \code{var} column whose
values name the genes in the viewer, such as gene symbols beside Ensembl row
names. \code{NULL}: the \code{var} row names name them; Data mapping in the
viewer can choose a column later. A column of text or
a factor names genes as it is, an integer column by its digits; a double or
logical column cannot name genes and is refused. Stored as
\code{defaults['geneIdColumn']}.}
\item{vector_field_default}{Optional launch default: the field of
\code{vector_fields} selected first, by the name used there (\code{"velocity"}),
which is the id the viewer lists. One of its embeddings must be shown when the
file opens: one named in \code{embedding_defaults} or found by the viewer's
default rule, or any other 1 to 3 column embedding that is not
\code{latent_key}. Stored as \code{defaults['vectorFieldDefault']}.}
\item{normalize_embeddings}{Optional launch default: \code{FALSE} shows
embeddings at their own coordinates instead of scaled to the view. Stored as
\code{defaults['normalizeEmbeddings']}.}
\item{centroid_min_points}{Optional positive integer: the fewest cells a
category needs to get outlier quantiles (10 when \code{NULL}). Stored as the
launch default \code{defaults['centroidMinPoints']}, and with
\code{latent_key} as \code{uns['cellucid']['outlierQuantiles']['minPoints']}.}
\item{modality}{Optional launch default for a multimodal store: the
modality the viewer opens with. Stored as \code{defaults['modality']}. Without
it the viewer opens the first modality named like gene expression
(\code{rna}, \code{gex}, \code{gene expression}, \code{gene_expression},
\code{sct}, any letter case), else the first. \code{var_gene_id_column} then
names a column of that modality's \code{var}. \code{gene_expression},
\code{var} and \code{gene_identifiers} describe one feature
space and are refused for an object of several: change its assay first, or
write one with \code{modalities}.}
\item{priority_seed}{The seed of the cells' priority order, a whole number in
[0, 2^32 - 1]. The cells are stored by ascending priority -- the
\code{"uniform"} rank of \code{\link{cellucid_subsample_cells}()} with this
seed -- so every subsample Cellucid opens with this seed is the first rows of
every array and reads nothing of the cells it leaves out. Each row's original
position is kept in \code{obs[['cellucid_original_position']]};
\code{\link{cellucid_restore_original_order}()} puts the cells back in the order
given. \code{NULL} stores the cells in the order given, without a priority.
An object in a Cellucid-ready file's stored order (its \code{cellucid$priority}
record describes its cells) is put back in its original order first, whatever
the seed, so every cell keeps its original position; a
\code{cellucid_original_position} column with no record that describes the
cells names no order and is not written (with a warning).
Python's \code{cellucid.prepare(priority_seed = )} takes the same values.}
\item{zarr_format}{Optional Zarr format of the store: \code{2} (the default,
when \code{NULL}), read by every \pkg{anndata} release since 0.8 and by
zarr-python 2 and 3, or \code{3}, read by \pkg{anndata} 0.11 and later
(zarr-python 3). The web app reads both equally fast. Python's
\code{cellucid.prepare(zarr_format = )} takes the same values.}
\item{force}{\code{TRUE} replaces an existing store at \code{out_path}, once the
new one is complete. An existing folder that is not a Zarr store, a
symbolic link, and the store a matrix of \code{data} is still read from (a
\pkg{DelayedArray} over it) are never replaced.}
}
\value{
Invisibly, the absolute path of the written store.
}
\description{
\code{cellucid_prepare()} writes a Seurat, SingleCellExperiment or
SummarizedExperiment object, or embeddings, cell and gene metadata, gene
expression, a neighbor graph, and vector fields as a \emph{Cellucid-ready
AnnData}: a standard AnnData store, written as AnnData Zarr (format 2, or 3
with \code{zarr_format = 3}), that Python's \pkg{anndata} reads without a
warning and the Cellucid web app opens directly, with the dataset's name,
citation, and launch defaults in \code{uns['cellucid']}.
}
\details{
The store is an AnnData Zarr group (Zarr format 2 unless \code{zarr_format = 3}):
\itemize{
  \item \code{X}: gene expression, gene-major float32 (float64 for integer
  counts above \code{2^24}), a \code{csc_matrix} with int32 \code{indices}
  and \code{indptr} and no stored zeros, or a dense array;
  \item \code{obs} and \code{var}: data frames, the index in \code{_index};
  \item \code{obsm}: every embedding and vector field, float32; empty for a
  dataset with no embedding, which the viewer opens with nothing drawn and
  computes one for on request;
  \item \code{obsp/connectivities}: the neighbor graph, float32 \code{csr_matrix};
  \item \code{uns/neighbors}: Scanpy's record of the graph, when one is given
  or the object holds one (\code{neighbors});
  \item \code{uns/spatial}: the images of tissue sections, bytes in chunks of
  256 pixels a side, and their scale factors (\code{spatial});
  \item \code{uns/title} and \code{uns/cellucid}: \code{schema} (1),
  \code{id}, \code{name}, and, when supplied, \code{description},
  \code{citation} (\code{text}, \code{url}), \code{source} (\code{name},
  \code{url}), \code{defaults} holding only the launch defaults that were
  set, with \code{latent_key}, \code{outlierQuantiles}, and in priority
  order \code{priority} (\code{seed}, \code{specVersion}, \code{nObs} -- the
  cell count it was written with, which a reader verifies it by --
  \code{levels});
  \item in priority order (the default, \code{priority_seed}): every per-cell
  element -- \code{obs}, \code{obsm}, \code{X}'s rows, both axes of
  \code{obsp} -- by ascending priority, \code{obs[['cellucid_original_position']]}
  (uint32) holding each row's original position, and beside a sparse
  \code{X} \code{varm[['cellucid_prefix_counts']]} (uint32, one column per
  level of \code{levels}): each gene's values in the rows below that level;
  \item the consolidated metadata (\code{.zmetadata}; format 3: the root
  \code{zarr.json}), so a store on a web host opens with one request.
}
Every element carries the \code{encoding-type} and \code{encoding-version}
attributes \pkg{anndata} 0.8 and later write. Every chunk of values wider
than one byte is byte-shuffled, so the similar high bytes of neighboring
values compress together -- except the expression values themselves, which
compress best as they are -- and every chunk is compressed with DEFLATE level 6,
which browsers decompress natively: in format 2 numcodecs' \code{Shuffle}
filter and the compressor \code{\{"id": "zlib", "level": 6\}}; in format 3
the \code{blosc} codec (byte shuffle, zlib level 6) for a shuffled array and
the \code{gzip} codec for every other, only codecs of the Zarr v3
specification (\code{numcodecs.shuffle} is not one). A chunk is the unit of every read: every array with one
row per cell (data frame columns and index, embeddings as a chunk of rows with
every column, masks, cell maps, outlier quantiles) holds 65,536
(\code{2^16}) values per chunk, so a subsample -- the first rows of a store in
priority order -- reads little beyond its own cells; so do the data and
indices of the expression matrix, which the viewer reads one gene (or its
first values) at a time; arrays read whole (\code{var}, the expression
matrix's pointers, the neighbor graph) hold up to 262,144 (\code{2^18}).
Every chunk is stored, also one of zeros alone, and every array says so
(\code{cellucid-every-chunk-stored} in its attributes), so the viewer names a
file that an upload or a copy lost instead of reading zeros. Python's \code{cellucid.prepare()} writes the same store,
element for element, from the same input.

A \code{.zarr.zip} holds the same files, byte for byte, as entries of one ZIP
archive at its top level, each stored without further compression, so the web
app reads any chunk with one range request. The chunks come first and the
metadata documents last, the consolidated metadata the very last entry: the
web app reads the end of an archive when it opens it, and with it everything
that describes the store.

The store is written beside \code{out_path} under a temporary name and moved
into place only once it is complete: a failed or interrupted call leaves
nothing at \code{out_path}, and with \code{force = TRUE} the store it replaces
stays untouched until then.

Note on column encodings: the columns of \code{obs} and \code{var} are stored
with \pkg{anndata}'s own rules. A factor is a categorical with its levels in
their order (\code{ordered} for an ordered factor). A character column is a
categorical, its levels in code-point order, when a value repeats or is
missing, and a string array otherwise. Category codes take the integer type
pandas gives them: int8 for fewer than 127 categories, int16 for fewer than
32,767, else int32. Every other column keeps its own type, as in Python: a
logical column is a boolean array, or a nullable boolean when it holds
\code{NA}; an integer column is int32 (R's integer), or a nullable integer
when it holds \code{NA}; a double column is float64 whether or not its values
are whole numbers, with \code{NA} stored as NaN, and must hold no infinite
value. Any other column, a
\code{Date} for example, is refused with the conversion that makes it storable
when it is given in \code{obs}; a column of an object given as \code{data} is
left out instead, with a message naming it, as the Python package leaves it out.

Note on cells: a dataset needs no embedding. The cells are counted from the
first of \code{embeddings}, \code{obs}, \code{gene_expression} and
\code{data} that is given; two that disagree are refused, naming both. With
none of them, the call is refused. \code{latent_key} and
\code{embedding_defaults} name embeddings and are refused when there are none.

Note on refusals: what cannot be written as given stops, before anything is
written, with an error of class \code{cellucid_argument_error} whose
\code{code} names the rule (\code{"argument-embedding-rows"},
\code{"argument-key-path"}), the one the Python package's \code{ArgumentError}
carries. A \code{priority_seed} out of its range is refused as
\code{\link{cellucid_subsample_cells}()} refuses a seed, with one of class
\code{cellucid_subsample_error}. A dataset that cannot be written stops with one
of class \code{cellucid_write_error}, whose \code{code} is \code{"write-cut"} for
a full disk or quota and \code{"write-not-moved"} when it cannot take its place;
what was at \code{out_path} stays.

Note on names: cell names are the row names \code{obs},
\code{gene_expression}, and the embeddings agree on; where several are set they
must be the same names in the same order, and with none the cells are named
\code{"0"} to \code{"n - 1"}. Gene names are the \code{var} row names, else the
column names of \code{gene_expression}. Repeated names are made unique the way
\pkg{anndata}'s \code{obs_names_make_unique()} and
\code{var_names_make_unique()} do it -- the second \code{"MATR3"} becomes
\code{"MATR3-1"} -- and what changed is said in a note (below). The gene names
as they were given are then kept in the store's \code{var}, as
\code{cellucid_original_name}: the viewer matches no gene by a name that two of
them have. Every
\code{obs} and \code{var} column name and every \code{obsm} key becomes a path
in the store, so it must be a portable file name on every platform: no slash,
backslash, colon, asterisk, question mark, quotation mark, \code{<}, \code{>},
\code{|}, or control character, no trailing space or dot, not a
Windows device name, not \code{_index} for a column, and distinct from its
neighbors by more than letter case (\code{"Sex"} and \code{"sex"} are one
folder on macOS and Windows).

Note on what is said: what of \code{data} is not written as \code{data}
holds it (a column of no AnnData encoding, an assay, layer or graph not read,
what an alternative experiment keeps of the cells, an entry of a record, colors that cannot color their column), what is changed
(repeated names made unique) and a matrix read block by block are each said
as a message of class \code{cellucid_note}. It carries the note as fields:
\code{component}, the argument the part belongs to (given, that argument
replaces what \code{data} holds of it, and its notes are not said);
\code{reason}, a code saying why (\code{"no-encoding"}, \code{"one-matrix"},
\code{"one-graph"}, \code{"record-of-unwritten-graph"},
\code{"no-stored-value"}, \code{"not-a-record-part"},
\code{"too-few-colors"}, \code{"names-made-unique"}, \code{"no-embedding"}
and others; the same code the Python package's \code{prepare()} gives the same
case; every code, its meaning and which package gives it are listed in
\code{system.file("prepare_note_reasons.json", package = "cellucid")});
\code{elements}, where each part is in \code{data}
(\code{"meta.data$day"}, \code{"reducedDims$umap"}, \code{"misc$small"});
and \code{text}, the sentence said. \code{suppressMessages()} silences them,
and \code{withCallingHandlers(..., cellucid_note = function(note) ...)} reads
them.

Note on displayed text: \code{dataset_name}, \code{dataset_description},
\code{citation_text}, and \code{source_name} are drawn as stored, with white
space at either end removed (a tab, a line end, a space of any kind or
\code{U+FEFF}), as the web app reads them; what remains must be free of control
characters (\code{U+0001}--\code{U+001F}, \code{U+007F}--\code{U+009F}) and of
the zero-width characters \code{U+200B}, \code{U+2060} and \code{U+FEFF}.
Identifiers (\code{dataset_id}, keys, column names) are never trimmed.

Note on required arguments: \code{out_path} and \code{format} carry no
default, and without \code{data} neither do \code{dataset_id} and
\code{dataset_name}, because no value of any of them is
a reasonable guess about someone else's dataset. Leaving one out is reported as
what it is -- \code{cellucid_prepare() is missing 1 required argument:} --
followed by the argument's name and what a valid value of it is.
}
\section{Writing an object}{
With \code{data}, the object's contents are read as the Cellucid web app reads
the same object saved with \code{saveRDS()}, so a session saved on either
applies to the other:
\itemize{
  \item cells and \code{obs}: Seurat \code{meta.data} (and
  \code{active.ident} as \code{active_ident}); \code{colData} (and the size
  factors); columns of a type AnnData does not store are left out and named;
  \item \code{obsm}: every Seurat reduction and every \code{reducedDim} as
  \code{X_<name>}, the name's letter case kept (\code{X_umap},
  \code{X_Diffmap}), but scater's names \code{PCA}, \code{UMAP},
  \code{TSNE} and \code{DiffusionMap} (which \code{as.Seurat()} keeps) as
  \code{X_pca}, \code{X_umap}, \code{X_tsne} and \code{X_diffmap}, and one already named
  \code{X_<name>} (as zellkonverter names an AnnData's obsm) as itself; one
  an apply wrote from a key without \code{X_} (\code{DM_EigenVectors}) is
  that key again, by the object's record; one computed on a Seurat assay of a
  part of the cells (\code{SketchData()}'s \code{sketch}) is that modality's
  own, on its cells (\code{sketch:X_umap} in the viewer, in
  \code{embedding_defaults} and in \code{latent_key}); any other that does not
  cover every cell, or one that is read as
  a key another is read as already, is left out and named;
  an object with none (a Seurat object with no reduction, a
  SingleCellExperiment with no \code{reducedDim}) is written with an empty
  \code{obsm};
  \item expression: an assay's log-normalized \code{data} (else
  \code{counts}) as \code{X}; \code{logcounts} (else \code{counts}, else
  the first assay) as \code{X}; Seurat v5 split layers joined. A
  Cellucid-ready AnnData holds one matrix per modality, so \code{counts}
  beside \code{data}, the other assays, and \code{scale.data} are not
  written, and are named;
  \item \code{var}: \code{meta.features} (Assay5 \code{meta.data}) with the
  variable features as \code{highly_variable}; \code{rowData};
  \item \code{obsp/connectivities}: the first symmetric neighbor graph the
  viewer's default rule would open with, its diagonal removed: one named
  \code{connectivities}, then Seurat's \code{<active assay>_snn}, then any
  other shared-nearest-neighbor graph (\code{<assay>_snn}, or \code{SNN}, in
  any case; a \code{colPair} the same), in code-point order; a graph passed
  over (not symmetric, or not over every cell) or not read (\code{RNA_nn}, a
  second \code{<assay>_snn}) is named; of the graphs of an assay of a part of
  the cells, one is that modality's by the same rule;
  \item \code{uns/neighbors}: Scanpy's record of that graph, \code{misc} or
  \code{metadata(x)}'s entry whose \code{connectivities_key} names it
  (\code{neighbors} first; one named \code{neighbors} with no key names
  \code{connectivities}); none when no entry names it, as nothing then says
  how the graph was made. An entry no AnnData stores, and a part of no Scanpy
  record, is left out and named, each in a note of its own, and so are records
  of other graphs;
  \item \code{obsm/spatial} and \code{uns/spatial}: the positions of the spots
  or cells on their slide and the images they lie on, see "Images of a tissue"
  below;
  \item identity and launch defaults: the object's own record,
  \code{misc$cellucid} or \code{metadata(x)$cellucid}, shaped as
  \code{uns['cellucid']}: \code{list(id = , name = , description = ,
  citation = list(text = , url = ), source = list(name = , url = ), defaults =
  list(embedding2d = "X_umap", latentKey = "X_pca", ...))}; a Seurat
  \code{project.name} other than \code{"SeuratProject"} names it too. A cell
  column it names is the object's (\code{leiden_ADT}) or the viewer's
  (\code{ADT:leiden}), whichever modalities are written; what it names and the
  store does not hold is left out, and so is its column of the cells' totals
  where the matrix written does not bear it out (normalized since, it holds no
  counts); a message says so;
  \item Scanpy's colors of each \code{obs} column written,
  \code{misc[["<column>_colors"]]} or \code{metadata(x)[["<column>_colors"]]},
  as \code{uns['<column>_colors']} (\code{obs_colors}).
}
Matrices kept outside R's memory (BPCells, HDF5Array and other DelayedArray
backends) stay there and are read a block at a time (about \eqn{2^{24}}
positions: whole cells, or whole genes when the backend keeps genes together),
never whole and never as one \code{dgCMatrix}: one pass counts each gene's
values (and refuses a value that cannot be stored), then each value is placed
at its gene's position, its cell's row beside it, and each gene sorted by row
(on every core the process may use: on Linux its affinity, such as a Slurm
job's or a container's cores, never the whole machine's; at most a cgroup CPU
quota, \code{getOption("mc.cores")} and two under \command{R CMD check}; its
prefix counts read from its sorted rows). The genes one pass places hold at
most a quarter of the memory this process may use (the machine's, or less
where a cgroup limits it, such as a Slurm job's \option{--mem}; 8 bytes a stored
value, 12 for float64 counts), and the pass reads only their rows; a larger
matrix takes one pass per quarter, twice when it is written, X's values being
written before its cells. Nothing else of the matrix is held, and
there is no limit on its stored values (more than \eqn{2^{31} - 1} are
written with 64-bit pointers). The bytes are those the same values in a
\code{dgCMatrix} give. Seurat objects
made before 3.0, and SingleCellExperiment objects before 1.8, are refused with
the line that updates them.

Several assays or experiments are written as a \emph{Cellucid-ready MuData}:
MuData's own Zarr layout (\code{mudata.read_zarr()} reads it), the cells'
\code{obs}, \code{obsm}, \code{obsp} and \code{uns['cellucid']} at the root,
each modality an AnnData under \code{mod/<name>} (gene-major \code{X} and
\code{var}), \code{mod-order} listing them, and
\code{obsmap}/\code{varmap} placing each modality's cells and features. R writes
MuData as Zarr only; Python's \code{cellucid.prepare(data = mdata)} writes the
same store, and \code{.h5mu}.
}
\section{Images of a tissue}{
\itemize{
  \item Seurat: each of \code{Images(object)} is a section by its name. The
  positions are its spots or centroids, x the column and y the row of the
  full image. A Visium image is written \code{lowres} when its longest side is
  at most 600 pixels, as Space Ranger makes it, else \code{hires}, with its
  \code{scale.factors} under Space Ranger's names.
  \item SpatialExperiment: \code{spatialCoords(x)} are the positions
  (\code{pxl_col_in_fullres} before \code{pxl_row_in_fullres} when they are
  named so, else in their order), and each row of \code{imgData(x)} an image,
  its sample the section. Reading an image kept as a file or a link needs the
  package SpatialExperiment.
  \item A record as Scanpy keeps it, \code{misc$spatial} or
  \code{metadata(x)$spatial} (what an AnnData brought along), is taken as it is
  where the object holds no image of its own.
}
}
\section{Which format?}{
Where the store goes decides \code{format}:
\itemize{
  \item a GitHub repository or its GitHub Pages site: \code{"zarr"}. GitHub
  refuses files over 100 MB, and a folder of small files publishes any size
  without Git LFS; GitHub answers over HTTP/2, 100 requests at a time, so a
  folder's one request per chunk costs nothing there.
  \item everything else -- a single-file host (Zenodo, Figshare, Hugging
  Face, S3, a lab web server), your own disk (the web app's file picker),
  \code{cellucid serve}, Jupyter: \code{"zarr.zip"}. One file is read in
  ranges that the web app merges into few requests; most single-file hosts
  answer over HTTP/1.1, six requests at a time, where a folder's one request
  per chunk makes many-gene and whole-matrix reads several times slower.
}
Measured on a 561,947-cell atlas, every read the web app makes, in total:
over GitHub's HTTP/2 (80 ms round trip, 50 MB/s) 8.0 s from the folder and
8.2 s from the \code{.zarr.zip}; over HTTP/1.1 (80 ms, 50 MB/s) 46.8 s and
9.0 s; from a local file in a browser 2.6 and 2.7 s.
In a browser, a local Zarr folder reads as fast as a single file. Python's
\code{cellucid.prepare(format = "h5ad")} writes an \code{.h5ad}, which goes
wherever a \code{.zarr.zip} goes; this package writes Zarr only, so it needs
no HDF5 library.
}
\section{Outlier quantiles}{
With \code{latent_key}, \code{uns['cellucid']['outlierQuantiles']} holds
\code{latentKey}, \code{minPoints} (\code{centroid_min_points}, or 10) and
\code{fields}: one float32 array of one value per cell for every \code{obs}
column the viewer shows as categorical -- a factor, a character column, a
logical column with or without \code{NA} -- in \code{obs} column order.
Its categories are its values; \code{NA} belongs to none. For each category of
at least \code{minPoints} cells, over the latent values as stored (float32):
the centroid is the column sums, accumulated cell by cell in cell order,
divided by the cell count; a cell's distance is the square root of its squared
differences from the centroid, accumulated column by column; its quantile is
the number of the category's cells at that distance or closer divided by the
cell count, both as float32. Every other cell is \code{NaN}. A column with no
category of \code{minPoints} cells gets no entry, and a numeric column never
does. The viewer's outlier filter hides the cells above a threshold of these
quantiles. Python's \code{cellucid.prepare()} stores the same bytes, and the
web app computes the same bytes for a file that stores none.
}
\examples{
umap <- matrix(c(0, 0, 1, 0, 0, 1, 1, 1), ncol = 2, byrow = TRUE)
pca <- matrix(c(0, 3, 1, 2, 5, 1, 4, 0, 2, 1, 1, 1), ncol = 3, byrow = TRUE)
obs <- data.frame(
  cluster = factor(c("A", "A", "B", "B")),
  score = c(0.1, 0.2, 0.3, 0.4),
  row.names = paste0("cell", 1:4)
)
expr <- matrix(
  c(0, 1, 2, 3, 4, 5, 0, 0),
  nrow = 4,
  dimnames = list(rownames(obs), c("ENSG01", "ENSG02"))
)
var <- data.frame(symbol = c("CD3E", "MS4A1"), row.names = colnames(expr))

store <- cellucid_prepare(
  out_path = file.path(tempdir(), "example.zarr"),
  format = "zarr",
  embeddings = list(X_umap = umap, X_pca = pca),
  dataset_id = "cellucid-example",
  dataset_name = "Cellucid example",
  obs = obs,
  var = var,
  gene_expression = expr,
  embedding_defaults = c("2d" = "X_umap"),
  latent_key = "X_pca",
  var_gene_id_column = "symbol",
  force = TRUE
)
list.files(store, all.files = TRUE, no.. = TRUE)

# A Seurat object, read as the web app reads it
if (requireNamespace("SeuratObject", quietly = TRUE)) {
  data("pbmc_small", package = "SeuratObject")
  cellucid_prepare(
    file.path(tempdir(), "pbmc_small.zarr"), "zarr",
    data = SeuratObject::UpdateSeuratObject(pbmc_small),
    dataset_id = "pbmc-small", dataset_name = "PBMC (small)",
    force = TRUE
  )
}

# The same store as one file
cellucid_prepare(
  out_path = file.path(tempdir(), "example.zarr.zip"),
  format = "zarr.zip",
  embeddings = list(X_umap = umap),
  dataset_id = "cellucid-example",
  dataset_name = "Cellucid example",
  force = TRUE
)
}
