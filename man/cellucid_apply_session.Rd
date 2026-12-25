% Hand-written and authoritative: this package runs no documentation generator
% for this page. Edit this file directly. tests/testthat/test-current-contract.R
% rebuilds every call of the \usage block below into a function and compares
% it to the real formals, so the two cannot drift apart.
\name{cellucid_apply_session}
\alias{cellucid_apply_session}
\alias{cellucid_apply_plan}
\alias{cellucid_history_applied}
\alias{cellucid_computed_applied}
\alias{cellucid_analyses_applied}
\title{Apply one step of a saved Cellucid history to an object: a plan first}
\usage{
cellucid_apply_session(
  data,
  session,
  history = NULL,
  branch = NULL,
  step = NULL,
  ...,
  dry_run = TRUE,
  overwrite = FALSE,
  keep_session = FALSE,
  timeout = 60
)

cellucid_apply_plan(plan)

cellucid_history_applied(data)

cellucid_computed_applied(data)

cellucid_analyses_applied(data)
}
\arguments{
\item{data}{The Seurat, SingleCellExperiment or SummarizedExperiment object
the session was saved on, its cells in their original order: a session names
every cell by its original position. An object read from a Cellucid-ready
store in its stored priority order is refused;
\code{\link{cellucid_restore_original_order}()} puts it back.}
\item{session}{A session \code{\link{cellucid_read_session}()} read, a
\code{.cellucid-session} file (what the viewer's Save session writes), or
what \code{\link{cellucid_request_session}()} returned: the session is then
collected first (in a Jupyter notebook in a later cell, since the viewer
answers between cells; elsewhere this waits for it).}
\item{history}{The history, by its name or id; \code{NULL} for the one the
viewer showed (the active history).}
\item{branch}{A branch of the history, by its name or id: its last step, or,
with \code{step}, the branch that step must be on.}
\item{step}{A step of the history, by its id (\code{"s4"};
\code{\link{cellucid_steps}()} lists them). With neither \code{branch} nor
\code{step}: the step the viewer showed (the history's head).}
\item{...}{The arguments \code{\link{cellucid_view}()} was given that choose
what is shown (\code{embeddings}, \code{obs}, \code{modalities}, \ldots), so
the object is checked against what the viewer showed.}
\item{dry_run}{\code{TRUE} (the default) returns the plan and changes
nothing; \code{FALSE} applies it at once.}
\item{overwrite}{Replace a column or gene set an earlier apply wrote with
other values. A column or gene set the person made is never replaced,
whatever this says.}
\item{keep_session}{Keep the whole session file, base64, in the apply's
record, so the history can be rebuilt from the object alone.}
\item{timeout}{Seconds to wait for a viewer's session, when \code{session}
is a request.}
\item{plan}{What \code{cellucid_apply_session(dry_run = TRUE)} returned.}
}
\value{
\code{cellucid_apply_session(dry_run = TRUE)}: a \code{cellucid_apply_plan},
a list of \code{session_sha256}, \code{history}, \code{branch} and
\code{step} (the ids chosen), \code{requires} (the obs columns and genes the
step's state uses: \code{obs}, \code{var}) and \code{rows}, a data frame of
one row per change, in domain order: \code{kind} (\code{"computed"},
\code{"column-renamed"},
\code{"categories-renamed"}, \code{"categories-merged"},
\code{"field-deleted"}, \code{"user-field"}, \code{"gene-set"},
\code{"highlight"}, \code{"column-colors"}, \code{"analysis-result"},
\code{"presentation"}),
\code{domain}, \code{name} (the column, category or gene set it writes, or
whose colors it writes; a computed element as \code{slot/key}:
\code{"obsm/X_umap"}, a modality's as \code{<modality>:slot/key}:
\code{"rna:var/highly_variable"}; a Marker genes or Enrichment result as the
\code{uns} key it is written under: \code{"uns/rank_genes_groups"},
\code{"uns/enrichment"}), \code{column}
(the column a category is in), \code{from} (a list column: the old name or
category), \code{cells} (the cells it labels, or the cells a computed
result or an analysis's result was computed on), \code{status} (\code{"write"}; \code{"unchanged"}: the
object holds it already; \code{"replace"}: an earlier apply's, with
\code{overwrite = TRUE}; \code{"remove"}: a result by a grouping an
earlier apply wrote, whose grouping column this apply changes;
\code{"not-applied"}) and \code{note} (why, in a sentence). Printing it shows the rows.

\code{cellucid_apply_plan()}, and \code{cellucid_apply_session(dry_run =
FALSE)}: the object with the plan written -- each computed result the
session carries the values of (see Details), its labels renamed in place
(and each column renamed in every record of \code{cellucid} that names it:
the launch defaults' \code{obsKeys}, \code{totalCounts},
\code{outlierQuantiles$fields}, \code{pulled}, the keys of
\code{computed}; \code{history_applied} keeps each record as written;
and in the records that name it, the object's own among them: a Marker
genes record's and an enrichment's \code{params$groupby}, a dendrogram's \code{groupby}
and its name \code{dendrogram_<column>}, PAGA's \code{groups} and
\code{<column>_sizes}, an embedding density's \code{covariate}, the
doublet scores' \code{batched_by}; a record of any other structure is left
as it is),
each Marker genes result as scanpy keeps it and each Enrichment result as
its settings and a table (see Details), each
user-defined field and highlight group a column of its cell metadata
(Seurat \code{meta.data}; \code{colData}), its gene sets in
\code{cellucid$gene_sets} (origin \code{"session"}) and as columns of the
feature metadata the data mapping reads (see Details) -- and a record of the
apply appended to \code{cellucid$history_applied} (Seurat
\code{misc$cellucid}; \code{metadata(x)$cellucid}). Its attribute
\code{"cellucid_apply_report"} is \code{list(plan, applied, provenance)}:
\code{plan} the plan's rows as \code{dry_run = TRUE} gives them (a record of
what was done: \code{cellucid_apply_plan()} refuses it), \code{applied}
\code{FALSE} when nothing was written (applying the same step again), and
\code{provenance} the record. Each apply replaces the report of the one
before it, so an object weighs what it holds whatever applies it took. R
copies on change: the object passed in is not changed. A plan whose object changed since it was made is
refused: make it again.
An object whose cells carry other labels or numbers in a column than when the
session was saved is the same dataset, and the session applies: a warning
names those columns, whose highlights, fields and results are written as they
were saved.

\code{cellucid_history_applied()}: every apply recorded on the object, and every
\code{\link{cellucid_pull}()} from a viewer that renamed something, oldest
first, each a list: \code{session_sha256} (\code{NULL} for a pull, which reads
no file), \code{history}, \code{branch},
\code{step}, \code{applied_at}, \code{cellucid_version}, \code{package}
(\code{"r"}), \code{columns} (the columns it wrote), \code{renamed} (each
rename it applied: \code{kind}, \code{column}, \code{from}, \code{to}),
\code{skipped} (each change not applied: \code{kind}, \code{name},
\code{note}), \code{expression} (the expression values of the step
applied, \code{list(normalize, log1p, target)}: what the person looked at
the genes in, normalized to 10,000 counts per cell or to the median of the
cells' totals, log1p, both, or neither for the values as stored; the target
is \code{list(rule, sum, cells)}, \code{rule} \code{"fixed"} (\code{sum}
10000, \code{cells} \code{NULL}) or \code{"median"} (the number used and
the cells it was taken over); \code{NULL} when the session holds none) and
\code{session} (the file, base64, with \code{keep_session = TRUE}). The
expression values are recorded, never applied: the object's expression
matrices keep their values. The Python package's
\code{uns['cellucid']['history_applied']} holds the same records. A record
holds no \code{source} (where the viewer opened the dataset, which may be a
private link); with \code{keep_session = TRUE} it keeps the whole file,
its \code{source} included unless the file was shared without one.

A record of an earlier apply that this version cannot read (another version
wrote it) is refused, with code \code{"object-record"}, by the functions
here that read it and by an apply, before anything is written. The message
says how to delete it; the columns and elements that apply wrote stay.

\code{cellucid_computed_applied()}: the computed results the object holds
from an apply, oldest first, each a list: \code{id} (the SHA-256 of the
result's recipe), \code{code} (what is behind its values: each method it was
computed by, its own and those of the results it read, with the fingerprint of
the version that ran; empty for an array a notebook pushed),
\code{method} (the method that made it), \code{recipe}
(everything its values depend on: the method's parameters, its inputs, the
cells it ran on, the seed and the keys), \code{keys} (the elements of it
the object holds, each \code{slot/key}: \code{"obs/leiden"},
\code{"obsm/X_umap"}, a modality's \code{<modality>:slot/key}; an obs
column renamed since by its new name), \code{tables} (of those, the data
frames, whose columns are read by name, \code{1} and \code{2} too, never as
places) and \code{follows} (of \code{keys}, each element by the categories of a grouping, with that grouping as computed:
\code{key}, \code{groups}, \code{categories}; of numbered clusters also
\code{of}, the SHA-256 that tells which clusters they are).
The Python package's \code{uns['cellucid']['computed']} holds the same records.

\code{cellucid_analyses_applied()}: the analysis results the object holds
from an apply, oldest first, each a list: \code{kind} (\code{"markers"}, a
Marker genes result, or \code{"enrichment"}), \code{key} (where it is:
\code{"rank_genes_groups"}, \code{"enrichment"}), \code{code} (every method
behind its numbers with the version that ran, as above, the computed results it
read among them) and \code{provenance}, what it was computed on (an enrichment:
what the result it read was):
\code{cells} (how many);
\code{scope} (the digest of the cells the viewer had open when they were
not every cell, else \code{NULL}); \code{gene_sample} (whether those were
the cells genes were read for); \code{matrix} (the matrix it read:
\code{"X"}, \code{"raw"} or \code{"layer:<name>"}) and \code{modality} (the
modality whose matrix that was, \code{NULL} in an object of one);
\code{fold_change}, what the fold changes are made of: \code{mode}
(\code{"log1p"}, undone before the ratio of the means; \code{"stored"}, the
ratio of the means of the values as tested, no log1p undone), \code{base} (the
log1p's, \code{NULL} for e) and \code{by}, why: \code{"run"} (the test took
the log1p itself), \code{"values"} or \code{"record"} (the matrix's own values,
or the file's \code{uns['log1p']}, say what they are), \code{"assumed"} (the
file does not say: values that are not counts were taken for log1p ones, as
scanpy takes them), \code{"negative"} (not taken so, since some are below 0),
\code{"set"} (in the viewer's data mapping) or \code{"chosen"} (in the
analysis's form), \code{NULL} where it is not known; and
\code{values}, what it made of that matrix before the test: \code{NULL} for
the values as stored, else \code{normalize} (each cell scaled to a total),
\code{log1p} (then the natural log of 1 + x), \code{target} (that total:
\code{rule}, \code{sum}, \code{cells}) and \code{totals} (the cell metadata
column each cell's own total was read from, \code{NULL} when it was the sum
of the cell's counts). A result of numbered clusters also has \code{clusters}:
\code{groups}, their column, and \code{of}, the SHA-256 that tells which
clusters they are. A test of counts reads them normalized and log1p,
which scanpy's \code{params} cannot say. Two lines make those values again
from \code{counts}, the matrix it read (genes by cells); with a column of
totals, that column stands for \code{Matrix::colSums(counts)}:
\preformatted{
tested <- cellucid_analyses_applied(object)[[1L]]$provenance$values
scaled <- counts \%*\% Matrix::Diagonal(x = tested$target$sum / Matrix::colSums(counts))
values <- log1p(scaled)
}
The Python package's \code{uns['cellucid']['analyses']} holds the same records.
}
\description{
What was made in the viewer, as it stood at one step of its history --
renamed fields and categories, user-defined fields (labels, annotations,
merged categories, pushed columns, copies of a column or a gene), gene sets
and highlight groups -- written onto the object it was saved on, after a
plan says what would change. The rules are the Python package's
\code{apply_cellucid_session_to_anndata()} and the web app's
\dQuote{Save AnnData with this state\ldots} copy
(\code{app/history/exports/anndata-copy.js}), row for row: the three are held
to one shared expected plan, the feature-metadata columns each writes
included.
}
\details{
Only what the chosen step needs is checked, before anything is written: the
dataset (its cell count, the data mapping the session was saved with and its
gene count, and the cells' order: a cell-order digest of the stored values of
the embedding the session names, which the object must have, or of the cells'
names when the session was saved on a dataset with no stored embedding; never
its id, which says how it was opened), the obs columns and genes the
step's state uses, and every value of the state against the keys this
version reads (a value it does not understand is refused, never applied in
part).

Applying the same step again changes nothing and says so (every row
\code{"unchanged"} or \code{"not-applied"}). A column the person made is
never replaced: its row says so and the rest applies. Presentation (filters,
colors, views, the camera, analyses) is reported, one row per domain that
differs from the history's opening, never applied. A session shared as its
steps only (without the values they leave behind) cannot be applied.

\strong{Computed results.} What Compute made in the viewer (a clustering,
an embedding, a neighbor graph, QC metrics and flags, a selection of highly
variable genes, PCA's scores, loadings and variance, a diffusion map, a
pseudotime and its root, a PAGA graph, fate probabilities, gene trends, the
record of each) is
written when the session file carries its values: one row an element,
\code{kind} \code{"computed"}, before every other row, so a computed column
renamed, relabeled or recolored in the session is, on the object. No method
is computed here. An element is written by its structure, from one table the
web app, the Python package and this package share
(\code{computed_structures.json}), where \code{\link{cellucid_view}()}
reads that kind of data from, so the object shows again as the session
showed it:
\itemize{
\item a cell column (a clustering as a factor, QC's numbers as doubles, its
whole numbers as integers, its flags as logicals) in the cell metadata;
\item a gene column (QC's per-gene numbers, a gene selection and its
statistics) in the feature metadata of the genes it is of (a Seurat assay's,
\code{rowData} of the experiment or of an altExp); a gene selection is also
the assay's \code{VariableFeatures()} when the assay holds none of its own
(none, or those an earlier apply's selection marked);
\item an embedding or latent space \code{X_<name>} as a reduction of a
Seurat object, named by the key without \code{X_} (\code{X_pca} is
\code{pca}, \code{X_umap_2d} \code{umap_2d}), or a \code{reducedDim} of a
SingleCellExperiment, named as scater names them (\code{X_pca} is
\code{PCA}, \code{X_umap} \code{UMAP}, \code{X_tsne} \code{TSNE},
\code{X_diffmap} \code{DiffusionMap}; another key is its name without
\code{X_}). A key without \code{X_} (Palantir's \code{DM_EigenVectors},
scANVI's \code{scanvi}) is a reduction or \code{reducedDim} of its own
name. Such a reduction an apply wrote is read back by
\code{\link{cellucid_view}()} and \code{\link{cellucid_prepare}()} under
its key, not \code{X_<key>}: the object's record says which reductions an
apply wrote;
\item a table of the cells (Palantir's \code{palantir_fate_probabilities},
one column a terminal state) as a reduction or a \code{reducedDim} too: the
reducedDim's \code{colnames} are the table's columns, and a Seurat
reduction, whose columns Seurat names by its key, keeps them in its
\code{misc$columns}. Read back, such a reduction is an obsm data frame of
those columns, its columns fields of the cells
(\code{palantir_fate_probabilities[Beta]});
\item a table of the genes (gene trends, \code{gene_trends_<lineage>}, one
column a point of the pseudotime grid) as a matrix column of the
experiment's \code{rowData}, or, in a Seurat object, whose feature metadata
holds no matrix, as a genes by grid matrix in \code{misc};
\item a root cell (scanpy's \code{iroot}) as its row among the object's
cells counted from 0, scanpy's value; a set of cells
(Palantir's \code{palantir_waypoints}) as the object's names of them; both
where the object keeps what an AnnData keeps in \code{uns};
\item PCA's loadings as that reduction's \code{feature.loadings} or the
reducedDim's \code{"rotation"} attribute, the rows of the genes it used (as
\code{RunPCA} and \code{runPCA} keep them), and its variance as the
reduction's \code{stdev} (the square root of each component's variance) or
the reducedDim's \code{"percentVar"} (each component's share, in percent);
\item a graph as a \code{Graph} in a Seurat object's \code{graphs} or a
\code{colPair};
\item a record (\code{neighbors}, \code{pca}, \code{hvg},
\code{outlier_thresholds}, \code{diffmap_evals}, \code{paga}, \ldots)
where the object keeps what an AnnData keeps in \code{uns} (Seurat
\code{misc}; \code{metadata(x)}); a PAGA graph's matrices as
\code{dgRMatrix}.
}
A graph of groups and each group's size (\code{uns['paga']},
\code{uns['<groups>_sizes']}) are by the categories of the column they were
computed on: they are written only where that column, as the apply leaves
the object, has those categories in order (a category the session renames
counts as itself). A grouping not applied, a column the object does not
have, or other categories (merged, added, reordered) leave both
\code{"not-applied"}, and the note says why. Ones an earlier apply wrote are
held to the same rule, by the grouping the object's record keeps with them
(\code{follows}), whether or not the step applied still shows their result:
the apply that replaces or relabels their column (a cut's \code{leiden_R}
with \code{overwrite = TRUE}) takes them off the object, their rows
\code{"remove"} with the same why. A dendrogram
(\code{uns['dendrogram_<groups>']}) follows its grouping the same way.
Clusters that are numbers are told apart by their cells: two runs both have a
cluster \code{3}. What was computed by one run's clusters, a Marker genes or
Enrichment result and an embedding density too, is written only beside those,
and the apply that writes another run's over them takes it off the object.
Eigenvalues go with their eigenvectors, as PCA's loadings go with its
scores.
A result of one modality of a dataset of several (a MuData; a Seurat
object's assays, a SingleCellExperiment's main experiment and altExps) goes
to that modality: its gene columns to its feature metadata, its reduction to
its assay. An R object has one cell frame, so a modality's cell column is
\code{<key>_<modality>} there (Seurat's own \code{nCount_RNA} convention;
\code{RNA:leiden}, the name the viewer shows, in the rows and in the record of
the apply, renamed, relabeled and recolored where it is),
and a reduction or record of a modality other than the default one (the
active assay, the main experiment) is \code{<name>_<modality>}. An element
of a modality the object does not have, and one on the genes of a raw matrix
(which an R object does not have), is \code{"not-applied"} and says why. A
cell outside the cells a result was computed on is \code{NA} in a column
(a stored \code{NaN} stays \code{NaN}), a row of \code{NaN} in an
embedding, and has no edge in a graph. A SummarizedExperiment holds no
embedding and no graph, and a data frame no genes either: those rows are
\code{"not-applied"} and say so. An embedding or a graph
\code{\link{cellucid_push_embedding}()} or \code{\link{cellucid_push_graph}()}
gave the viewer is always in the session with its values and is written the
same way; one the saving browser no longer held is \code{"not-applied"}:
push it again. A key the object already holds that Cellucid did not write is
never replaced, nor one it holds in another letter case (its row names it);
one an earlier apply wrote from another result is replaced only with
\code{overwrite = TRUE}; one from the same result is \code{"unchanged"}.
PCA's loadings and record go with its scores: when the scores are not
applied, neither are they. A result the session holds as its recipe only
(saved with Results or Intermediates set to compute again on open, or not
in the browser that saved it) is \code{"not-applied"}, and its note says how
to get its values: Cellucid computes it again when they are first needed,
and the session saved with them (Results or Intermediates set to Include in
the viewer's \strong{Save\ldots} dialog) applies.
A key of the session's data mapping (an embedding, the neighbor graph, the
latent space, the highly variable genes), or a column its state uses, that
the session's own computed results present is not asked of the object before
the apply writes it.

\strong{The object of a file's cells.} A session saved on a file names that
file's obsm keys, with \code{X_} or without: a Seurat object or
SingleCellExperiment of the same cells holds each as the reduction (or
\code{reducedDim}) the key is written as, by the rule above: \code{X_umap}
as \code{umap} (or \code{UMAP}, or \code{X_umap} itself, as
zellkonverter names it), and Suo's latent \code{scanvi} as \code{scanvi}.
Read alone, a reduction \code{<name>} is \code{X_<name>}; read for the
session, it is the key the session names that it is written as, so
\code{scanvi} is the session's \code{scanvi} (its latent space, an
embedding it shows, the embedding its cell order is digested on, a field
\code{scanvi[3]}). A key the reduction is read as wins: a session naming
both \code{X_scanvi} and \code{scanvi} (two arrays of its file) finds the
one reduction \code{scanvi} as \code{X_scanvi}, and \code{scanvi} absent.
The Python package applies the same session to the file under the same keys.

A field may be a column of an obsm element: column \code{i} of an array,
counted from 0, is \code{<key>[i]} (\code{X_pca[3]}, scanpy's PC4), and a
data frame's column is \code{<key>[<name>]}
(\code{palantir_fate_probabilities[Beta]}), as is that of a matrix whose
columns the object names where it keeps an AnnData's \code{uns}
(\code{metadata(x)}, Seurat's \code{misc}), unless the cell metadata holds
a column of that very name. The object holds such a field when it has that
column of that reduction (its \code{X_<name>}, as \code{\link{cellucid_view}()}
reads it, or the key the session names that it is written as); a column of an obsm element the session computed is the
session's own. Nothing is written for such a field: its reduction is the
element, and a copy of its values the person made is written as any field
of theirs. A copy of a field pushed or computed holds its own numbers in the
session. One of a numeric column of the dataset or of a gene names it, and is
read from the object, in the type the viewer holds the column it copies (an
integer column exactly, any other number and a gene rounded to float32, as the
viewer reads them); a field pushed or computed under the same name is never
read for it. Where the object has no such column or gene, the copy alone is
\code{not-applied}, and its note says why.

\strong{Marker genes results.} Each Marker genes result the step shows (the
docked panel's, then each window's) is written as scanpy keeps one, where
the object keeps what an AnnData keeps in \code{uns}: under
\code{rank_genes_groups}, the next under \code{rank_genes_groups_2},
\ldots, past a key the object holds of its own. It is a list of
\code{params} (\code{groupby}, \code{reference}, \code{method},
\code{use_raw}, \code{layer} when it read one, \code{corr_method}, in
scanpy's words; for Wilcoxon also \code{tie_correct}, whether ties count in
the scores, as scanpy's argument says it, and \code{cellucid_pvals}, the
p-value convention: \code{"exact"}, whose scores are the z of the exact
p-values and which scanpy has no test for, \code{"normal"} or
\code{"normal_tie"}), \code{names}, \code{scores}, \code{logfoldchanges},
\code{pvals} and \code{pvals_adj} (data frames, as R holds scanpy's record
arrays: one column a tested group, one row a gene, each group's genes by
score, highest first, then the genes it has no test for), and \code{pts}
(and \code{pts_rest} against the rest: data frames of the genes by the
groups, the share of a group's cells in which a gene is non-zero; left out,
as scanpy leaves them out without \code{pts=True}, where a group cannot be a
column's name in a file, such as \code{NK/T}, or the result names a gene
twice). One row each, \code{kind} \code{"analysis-result"}, before the analyses'
presentation row: \code{"unchanged"} when the object holds the same record
there from an earlier apply, \code{"replace"} with \code{overwrite = TRUE}
when it holds another, \code{"remove"} when an earlier apply wrote it of
numbered clusters this one writes others over, and \code{"not-applied"} with
the reason (another record without \code{overwrite}, a result the session left
out, clusters computed again since, a group of no name), and so is each Enrichment result's below. A row's \code{note} says the
cells the result was computed on when they are not every cell of the object,
the values it was tested on when they are not those its matrix stores
(normalized to 10,000, then log1p, for counts), and why its shares are left
out; \code{cellucid_analyses_applied()} reads the cells and the values. The
other analyses' settings and results are presentation.

\strong{Enrichment results.} Each Enrichment result the step shows is written
beside them, under \code{enrichment}, the next under \code{enrichment_2},
\ldots. It is a list of \code{params} (\code{method}: \code{"gsea"},
\code{"ora"} or \code{"ulm"}; \code{source}, the analysis it read, and its
\code{groupby} column or its \code{contrast}; the options that decided the
numbers), \code{gene_sets} or, for \code{"ulm"}, \code{network} (the library
file, its version, license and citation, and which of its genes the data
have) and \code{table}, a data frame with a row a group and set, each group's
sets strongest first: \code{group}, \code{set}, the method's numbers as the
viewer's CSV names them (\code{size}, \code{es}, \code{nes}, \code{pval},
\code{padj} and \code{log2err} of a GSEA), and \code{genes}, the genes that
make it, \code{";"} apart, by their names in the object. The strongest set of
each group, for a SingleCellExperiment:
\preformatted{
table <- S4Vectors::metadata(object)$enrichment$table
table[!duplicated(table$group), c("group", "set", "nes", "padj", "genes")]
}

A highlight group's column is
\code{cellucid_highlight__<page>__<group>}, from the page's name and the
group's label (each run of characters other than letters and digits one
underscore); a user-defined field's is its name. A step's state knows the
cells the viewer had open then: a cell outside them is \code{NA} in a
highlight column and in a field's, never "not selected".

A gene set written or replaced is also a \code{TRUE}/\code{FALSE} column of
the feature metadata of the genes the step's data mapping reads: the
modality it reads (a Seurat assay's \code{meta.features}, or an
\code{Assay5}'s \code{meta.data}; \code{rowData} of the main experiment, or
of \code{altExp(x, name)} when the mapping reads that alternative
experiment). The column is \code{cellucid_gene_set__<name>} (the highlight
columns' rule; \code{gene_set} when nothing of the name is left;
\code{_2}, \code{_3} on clashes among the step's gene sets, named in their
order), \code{TRUE} on each feature whose gene name, as the mapping names
genes, the set lists; genes the object does not have are left out, with a
warning. A new column is added after the existing ones, and an earlier
apply's (\code{"replace"}) is replaced in place; a column of that name
beside a gene set no apply wrote is the object's own and is never replaced
(a warning says so). A mapping that reads no expression matrix has no
features to mark, and one that reads the raw matrix's genes (an AnnData's
\code{raw.var}) reads a matrix an R object does not have: no session saved on
an R object reads the raw matrix, and a session saved on an AnnData whose step does is applied
here as its computed \code{raw.var} elements are. In both cases the gene
sets stay in \code{cellucid$gene_sets} only (a warning says why); the AnnData
it was saved on takes the columns in \code{raw.var}. A gene set the step no longer holds has no row: its record
and its column stay. These columns are not rows of the plan, and
\code{columns} in the apply's record lists cell-metadata columns only.

Colors go with the columns, where the object keeps what an AnnData keeps in
\code{uns} (Seurat \code{misc}, \code{metadata(x)} -- as zellkonverter
carries \code{uns} -- or a data frame's attributes), under Scanpy's name
\code{<column>_colors}: a categorical field written or replaced gets the
colors it is shown in, one \code{"#rrggbb"} a level in the factor's order,
every level, used or not -- in the view in focus at the step, the color the
person or an agent gave a level, else the color it opens with: its
\code{palette} (a field made from highlight pages takes its pages'), else
Cellucid's own category colors by position. A column of the object (a
factor) recolored in the view in focus gets the colors it is shown in, under
its name after the step's renames and in its levels' order after the step's
relabels: the color the person or an agent gave a level, else the color it
opens with -- the colors held for it, when there are at least as many as its
levels and each of the first ones is a hex color (\code{#rgb},
\code{#rrggbb} or \code{#rrggbbaa}; written as drawn, \code{"#rrggbb"} in
lowercase), a merged level taking its first source level's -- else
Cellucid's own colors by position; one \code{"column-colors"} row each (in
the \code{colors} domain, in the order the session lists them):
\code{"write"}, \code{"unchanged"} when the object holds those colors
already, or \code{"not-applied"} with the reason (a column that is not a
factor, or none of whose levels the session recolored). The plan's
\code{colors} row stays \code{"not-applied"} (every other color -- a
continuous field's color map or range, another view's -- is how the data
was shown) and says so when a field's or a column's colors went with its
column. Any other column written or replaced
gets none (colors left under its name described another column, and are
removed). A renamed column carries its colors (a character
vector; another form is removed); a factor whose levels merged keeps, for
each level, the color of the first level it was made from (colors that did
not cover its levels are removed); a text column relabeled loses its
colors; a column left as it is keeps them. The Python package and the web app
write the same, to \code{uns}.

\code{obs['cellucid_original_position']} (a Cellucid-ready store's record of
each cell's original position in priority order) is never written, renamed
or replaced: a plan that would is refused before anything is written, a dry
run included.

An apply that cannot be done stops, before anything is written, with an error
of class \code{cellucid_round_trip_error} whose \code{code} names the rule
(\code{"apply-other-cell-count"}, \code{"apply-other-cell-order"},
\code{"apply-field-missing"}), the one the Python package's
\code{RoundTripError} carries. A session file that is not there or is damaged,
and a history, branch or step it does not hold (\code{"no-such-step"}), stop
it with one of class \code{cellucid_session_error}; one of the arguments
\code{\link{cellucid_view}()} was given that breaks its rule, with one of
class \code{cellucid_argument_error}; and a session's data mapping that names
the genes by a column that cannot name them, with one of class
\code{cellucid_data_mapping_error}.
}
\seealso{
\code{\link{cellucid_read_session}()} and \code{\link{cellucid_histories}()}
for what a session holds; \code{\link{cellucid_request_session}()} to ask a
viewer for its session; \code{\link{cellucid_pull}()} for the state a session
shows as columns; the Python package's \code{apply_cellucid_session_to_anndata()}.
}
\examples{
path <- system.file("extdata", "history_golden.cellucid-session", package = "cellucid")
session <- cellucid_read_session(path)
cellucid_steps(cellucid_history(session))[, c("id", "branch", "label")]
\dontrun{
# The object the session was saved on:
plan <- cellucid_apply_session(sce, session)
plan
sce <- cellucid_apply_plan(plan)
# A bookmarked step, or a branch's last step:
sce <- cellucid_apply_session(sce, session, step = "s5", dry_run = FALSE)
sce <- cellucid_apply_session(sce, session, branch = "Without score", dry_run = FALSE)
cellucid_history_applied(sce)

# From the viewer:
request <- cellucid_request_session(v)
sce <- cellucid_apply_session(sce, request, dry_run = FALSE)
}
}
