# cellucid 0.9.10 <!-- CELLUCID_VERSION -->

Version 0.9.10 is the CRAN submission release. No version before it is on CRAN,
and 0.9.9 could be installed from GitHub only: if you come from 0.9.8, read its
news below too.

It is a patch release on 0.9.9 and stays in step with the Python package of the
same version. Stores written by `cellucid_prepare()` and sessions saved with
0.9.9 are read as before.

## Breaking changes

- **`cellucid_view()`, `cellucid_serve()` and the MCP server take the web app from its
  new address, app.cellucid.com.** An earlier version of the package looks for it at
  www.cellucid.com, which is the front page now, and opens no viewer: update it.

## The R package

- **`cellucid_layout_theme_set()` takes `"system"`:** the viewer is light or dark as
  the computer is set, and changes with it. `cellucid_layout_get()` says the theme
  chosen (`theme`) and the one shown (`theme_shown`).
- **No answer from the browser's storage is told as that, never as nothing kept.**
  While it gives none, `saved_states` of `cellucid_dataset_open()` and `kept_bytes`
  of `cellucid_datasets_list()` are `NULL`, where they were 0, and
  `cellucid_library_list()` says in `own_files_unread` that your own files may be
  missing from its list.
- **On a Linux computer set to Turkish, a viewer serves its pages and a pull finds
  its fields.** R writes the small letter of "I" as "ı" there, and the package
  compared the names of columns, files and headers by it.
- **`port = 0` never picks a port that browsers refuse.** They refuse some ports
  (1723 and 6000, for two) whoever listens there, and one start in some 5,300 got
  one of these: the page stayed empty. If you name such a port,
  `cellucid_view()` serves on it and says to open the viewer through a tunnel
  from another port.
- **A viewer starts with every file of the web app it needs.** The download could end
  too early, without a word, when all the files on their way came at the same moment.
  The page then fetched the others itself, and a later viewer with no network said
  that files are lost. That moment is rare, and nobody has reported it.
- **Messages, help pages and the citation write Cellucid with a capital** where the
  app or the project is meant. The package and `library(cellucid)` keep their name.

## In the web app

The viewer of this release has a new logo. A slow disk no longer makes it refuse a
file or call a computed result gone. Two figures of one view are the same figure, and
one asked for just after a change shows that change. A press acts also on a list or a
button that changes at that moment, and what R asks of a viewer that is out of sight is
answered at once. See the cellucid-python changelog for the details.

# cellucid 0.9.9

Version 0.9.9 is a patch release on 0.9.8 and stays in step with the Python
package of the same version. Stores written by `cellucid_prepare()` with 0.9.8
are read as before; sessions saved with 0.9.8 are not, and the web app of this
release opens no viewer of 0.9.8 (below).

## Highlights

- The viewer corrects for batches (Harmony, BBKNN, ComBat), scores the activity
  of pathways and transcription factors, predicts cell types by CellTypist's
  models, tests marker genes for published gene sets, finds the ligands and
  receptors that cell types express together, infers the copy number of a
  tumor's cells from their expression, and computes RNA velocity.
- Compute these again: `cellucid_compute_condition_enrichment()` without
  samples, `cellucid_compute_ingest(center = "reference")` where the
  reference's counts are in `raw`, and differential expression across samples of
  data whose `X` holds log values. All three were wrong in 0.9.8. Also the fold
  changes of Marker genes and Differential expression on normalized, logged
  values (a Seurat object's `data`, a store of `cellucid_prepare()`): the viewer
  showed the log2 ratio of the means of the logged values, which is smaller than
  the log2 fold change. It now reads from the values themselves that they are
  logged, and in which base. For logged TPM it needs what a matrix's first cells
  add up to, which `cellucid_prepare()` and a viewer now say
  (`cellucid_cell_totals`): prepare such a store again. Where the values do not
  show it (TPM cut to some genes), it takes values that are not counts for
  logged ones, as scanpy does, and says so: if yours are not logged,
  set them to As stored under Data mapping, Values. Values that show they are
  not logged, or that are below 0, get a log2 ratio of the means, named so.
  And Marker genes against a chosen group, if you used its "% ref": 0.9.5 to
  0.9.8 gave 0 to the groups listed before the chosen one.
- If you applied a session with a `gene_expression` of your own, look at its Marker
  genes: they can name cells (below).
- Save these again: an object `cellucid_apply_session()` changed, or an AnnData
  saved with a state, after you computed clusters a second time under the same
  name. It could hold the marker genes, the PAGA graph, its sizes, the dendrogram
  or the embedding density of the first clusters beside the second.
- Some numbers differ from 0.9.8's: marker genes are tested as scanpy does by
  default, and reference mapping centres by the reference's means and places
  the cells on its UMAP.
- Every error of the package has a class and a `code` to tell it by.
- A viewer in a browser tab opens seven to fourteen times faster.

## Breaking changes

- **The functions of the viewer's actions take by position only what the action
  requires; the rest goes by its whole name.** `cellucid_field_duplicate(viewer,
  "leiden", "mine")` stops and says so: write `name = "mine"`. The arguments stood
  in the alphabet's order, so a new one moved those after it, and a value given by
  position went to another argument. `cellucid_compute_leiden(viewer, key = "mine")`
  stops too, and asks whether you mean `key_added`.

- **Session files are format 5, and earlier ones are not read.**
  `cellucid_read_session()`, `cellucid_apply_session()` and the web app refuse
  a session saved with 0.9.8 or earlier, naming its version. Open it in the
  version that saved it, or make it again in this one. Saved states that 0.9.8
  or earlier kept in a browser can no longer be opened by any version.

- **Update the package with the web app.** `cellucid_view()` and
  `cellucid_serve()` load the viewer from www.cellucid.com, and the web app of
  this release opens no viewer of an earlier package: it says that the package
  is older and how to update it. From now on a page and a package that do not
  fit each other say so as the viewer opens, and which of them to update, and a
  call that waits for the viewer ends with the same words
  (`cellucid_viewer_error`, code `host-other-release`).

- **`cellucid_compute_condition_enrichment()` names its two conditions:**
  `condition = list(field = "organ", reference = "Bone_marrow", test = "Liver")`,
  where it took `categories` with the reference first.

- **While the view hides cells, a computation or an analysis that names no
  cells takes the cells shown.** `cellucid_compute_leiden(viewer)` and the other
  `cellucid_compute_*()` functions have `cells = "auto"`, as the forms of the
  viewer have: the visible cells while the view in focus hides any, else every
  open cell. Give `cells = "all"` to compute on every cell whatever is hidden.
  The step names the cells it took, and a line above Run says how many.
- **A highlight page, or some categories, are the cells of them the view shows**
  while it hides any, in `cells` of a computation and in the `options` of an
  analysis; they were every one. `cells = "all:page:Monocytes"`, or
  `among = "all"` beside `field` and `categories`, takes every one whatever is
  hidden. The step says which were taken.
- **Hiding cells no longer puts a result out of date.** What
  `cellucid_compute_list()`, `cellucid_compute_result()` and
  `cellucid_analysis_result()` answer says in `other_cells` when a result is of
  other cells than the viewer shows now; run it again for those.
- **Quick and Detailed draw the visible cells of a page** while the view hides
  any, and stay as drawn when a filter changes: `cellucid_analysis_list()` then
  says so in `other_cells`, and the new `cellucid_analysis_redraw(viewer,
  "detailed")` draws the cells shown now. Of the groups of a field,
  `options = list(cells = "all")` of `cellucid_analysis_detailed_set()` takes the
  hidden ones too.
- **On part of the cells, a computation makes its neighbor graph and its gene
  selection of those cells first** where the ones there were made on others: the
  file's own too, as its record says it was made. One
  named by hand is read as it is: `inputs_of_other_cells` of
  `cellucid_compute_price()` and the notes of the result say so.

- **What the app called a tracker is a history, and there are no aliases.**
  `cellucid_trackers()` is `cellucid_histories()`, `cellucid_tracker()` is
  `cellucid_history()` (its result has class `cellucid_history`), and
  `cellucid_history_tracker_start()`, `_use()`, `_rename()` and `_remove()` are
  `cellucid_history_start()`, `cellucid_history_use()`,
  `cellucid_history_rename()` and `cellucid_history_remove()`. A dataset's
  first history is "History 1".

- **The argument `tracker` is `history`** in `cellucid_apply_session()`,
  `cellucid_conversations()` and every `cellucid_history_*()` function that
  takes one (inside `a`, `b`, `target` and `include` too), and it is the first
  argument of `cellucid_branches()`, `cellucid_branch()`, `cellucid_steps()`,
  `cellucid_step()`, `cellucid_step_state()`, `cellucid_step_diff()`,
  `cellucid_groups()`, `cellucid_group()`, `cellucid_turns()`,
  `cellucid_notes()`, `cellucid_stale()`, `cellucid_journal()`,
  `cellucid_methods()` and `cellucid_pseudocode()`. In
  `cellucid_history_branch_apply()`, `cellucid_history_replay()`,
  `cellucid_history_verify()`, `cellucid_history_get()` and
  `cellucid_history_search()` it also stands earlier among the arguments, so
  name the arguments you pass.

- **What is returned says `history` too.** A session holds `histories` and
  `active_history` (were `trackers` and `active_tracker`), and the plan and
  report of an apply, `cellucid_history_applied()`,
  `cellucid_last_history_change()`, the `history_changed` and `session_loaded`
  events and the answers of the `cellucid_history_*()` functions hold `history`
  or `histories` where they held `tracker` or `trackers`.

- **The marker heatmap's clustering keys are `clusterGenes` and
  `clusterGroups`** (were `clusterRows` and `clusterCols`) in
  `cellucid_analysis_view_set()`.

- **`cellucid_compute_pca()`, `cellucid_compute_dendrogram()` and
  `cellucid_compute_gene_trends()` no longer take `show`:** they have nothing a
  view shows, and it changed nothing.

- **An object that 0.9.8 applied a session to takes no further one as it is.**
  `cellucid_apply_session()` and `cellucid_history_applied()` check what
  earlier applies recorded in the object, refuse the record 0.9.8 left and say
  how to delete it: `metadata(x)$cellucid$history_applied <- NULL`, or
  `object@misc$cellucid$history_applied <- NULL` for Seurat, and `$analyses` in
  the same place where it also wrote a Marker genes result. The columns and
  results it wrote stay.

## The R package

- **The first viewer on a computer opens after a download of 7 MB, not 73.** It
  downloads what the web app needs with no network, compressed, and leaves the
  rest (source maps, the app's sources) until the page asks for it. A later
  viewer asks one question, and an open one is served to its end, also after
  `cellucid_clear_web_cache()` or a newer viewer. When www.cellucid.com cannot
  be reached, or sends something else, what is kept is served, and when the
  folder cannot be written to, the viewer works all the same; a message says so.
  On a line of 50 Mbit/s or less, the first viewer of 0.9.8 stopped with "Timeout
  was reached". A package installed in the minutes before its web app is live says
  so, and to try again. A line that stands still is waited for, a message says so,
  and what it did not bring is asked for again; one that stays silent ends the call
  within half a minute, and the next viewer goes on from what is here. The folder
  can be shared with the Python package's (`web_cache_dir`). It has a new layout: `cellucid_clear_web_cache()`, once,
  removes the 73 MB that 0.9.8 left in it.
- **The web app is sent to the browser compressed,** and not at all when the page
  is loaded again: a third of the bytes through an SSH tunnel.
- `web_cache_dir` refuses the home folder, the working directory and a
  symbolic link, as `cellucid_clear_web_cache()` does: clearing it would take
  what is in it. `cellucid_clear_web_cache()` followed a link and removed the
  folder it led to; it now refuses one.
- `cellucid_field_from_table()` adds what is known of each category of a field
  (the age of each donor) as fields of the cells, or reads the number in its
  labels.
- `cellucid_field_combine()` makes one categorical field of what cells have in
  two others or more, and answers with how many categories it has and how many
  cells have none.
- **A copy of a pushed or a computed field is written with the numbers it had when you
  made it,** by `cellucid_pull()`, `cellucid_apply_session()` and the web app's Save
  AnnData. They looked for a field of the name it was copied from, and wrote the
  numbers that one had last, or those of a column of your object of that name, in
  0.9.8 too; and one copy of a PCA component stopped a whole session that was saved
  the usual way ("copies the obs column 'X_pca[0]', which must exist exactly once").
  A copy of a column of your data, or of a gene, is read from that column of the
  object, never from a field you pushed under the same name. If you have a column that
  0.9.8 wrote of such a copy, make the copy again and apply a session saved with this
  version.
- **A renamed column and a column you pushed under its former name no longer show each
  other's numbers** in the viewer. If the renamed one had not been looked at yet, both
  showed whichever was read first, in 0.9.8 too.
- `cellucid_load_session()` and `cellucid_replay_session()` take the web address
  of a session file, or one read with `cellucid_read_session()`, as well as a
  path. R downloads a file at an address, so a host that lets no web page read
  its files serves it too.
- `cellucid_replay_session()` applies the steps of a `.cellucid-session` file
  again on the dataset a viewer shows, which need not be the one they were
  recorded on: each step by name, in a new history, with a report of what became
  of every one and what to check, such as a name given to a cluster by its
  number. The Python package's `cellucid replay` does it without a window.
- `cellucid_history_script()` asks the open viewer for the steps of a branch as a
  Python script that repeats them with scanpy. The web app writes it, so a
  session file has to be open in a viewer (`cellucid_load_session()`); the
  **History** menu there copies and saves the same script. It reads your own gene
  sets, networks, ligand-receptor pairs and gene positions from the session file,
  which carries them. A group of a column of numbers, or of yes and no, is named
  in it by the text you see.
- `citation("cellucid")` lists Cellucid itself first, by the version you use, in
  place of a preprint that is not out yet; the package follows it as before.
- A gene can be named as people name it: an action given `PD-1` uses PDCD1 where
  the data have that, and `cellucid_action_result()` says so in a message of class
  `cellucid_action_names` (`request$said`). A name of several genes is refused with
  the genes it may be (code `"ambiguous-gene"`), and stays as it is in a list.
  `cellucid_genes_search()` says which genes a name is of (`called`).
- `cellucid_field_cut()` makes a new categorical field of ranges of a numeric
  column or a gene: at `edges`, or in `parts` of as many cells (`labels`,
  `name`). It answers with the edges and the cells in each range.
- `cellucid_figure_panel_add()`, `cellucid_figure_panel_set()`,
  `cellucid_figure_panel_remove()`, `cellucid_figure_page_set()`,
  `cellucid_figure_page_get()` and `cellucid_figure_page_export()` make one
  figure of several panels in the viewer (views, an analysis's plot, a computed
  result's plot, a text) at its printed size, and write it as an SVG, a PNG or a
  PDF; `cellucid_view_picture(source = "page")` shows it. The viewer's **Figure
  page** window arranges the same page by hand.
- Every figure the viewer saves can be a PDF, its page the figure's size and its
  text text: `cellucid_figure_export_set(download = "pdf")` for a view,
  `format = "pdf"` in `cellucid_analysis_export()` and
  `cellucid_figure_page_export()`.
- A script's computations are of every cell you asked for. A large dataset is on
  screen while the rest of its cells are still read, and `cellucid_compute_...()`,
  `cellucid_analysis_run()` or an export right after opening took the cells open so
  far. They begin once all are open now. `cellucid_dataset_summary()` says how many
  are to come (`cells$opening`), and with `when_open = TRUE` it answers when they are
  there.
- A long step of an agent of `cellucid_mcp()` says how far it is: the agent's app is told
  what Cellucid is doing while a call runs, as the viewer's own cards say it.
- The guide an agent reads from `cellucid_mcp()` says how your work reaches your own
  object from the session file too (`cellucid_apply_session(object, file)`), not only
  from a viewer that R opened.
- An agent app gets instructions of one page from `cellucid_mcp()`, with the guide
  behind them (`cellucid_guide`), and, where it cannot search its tools, a short
  list with a tool that finds the rest; `tools = "all"` or `"short"` decides it.
  Claude Code read only the first fifth of the instructions before.
- An agent of `cellucid_mcp()` is told every caution the page shows on an analysis's
  result, in the same words, and a run answers it with the top rows of the result and
  how many there are.
- An agent of `cellucid_mcp()` knows the samples: `datasets_list` listed none in a
  viewer of R. Their list is read from the internet once it is asked for. (A path
  names a dataset with Python's `cellucid mcp` only: R's opens no files itself yet.)
- `cellucid_mcp(summaries_only = TRUE)` turns "Agents see names and summaries only"
  on for every dataset the agent works on, before its first call is answered.
- `cellucid_field_summary()` and `cellucid_vector_field_summary()` are of the cells the
  view shows, as the analyses are, and say how many it hides (`hidden`). They were of
  every open cell; `visible_only = FALSE` gives those.
- An agent app that calls a tool by name through `cellucid_mcp()` and writes its
  arguments in the wrong place is told where they go: the tool ran with its
  defaults, and nothing said so.
- An agent app that asks `cellucid_mcp()` for a tool by a name there is not is told
  the nearest ones, beside the tools it named rightly. It was refused them all.
- An agent app that searches the tools of `cellucid_mcp()` by words is also told the
  names of the next fifteen, below the five it is given whole. A tool that says
  "remove" was not seen by an agent asked to close something.
- `cellucid_fields_list()` also answers the deleted fields, with the time each was
  deleted, and `cellucid_history_summary()` the newest edits in Recently deleted:
  its `recently_deleted` is now their number and a list.
- `cellucid_field_group()`, `cellucid_field_combine()`, `cellucid_field_from_table()`,
  `cellucid_field_create_from_pages()`, `cellucid_category_merge()` and
  `cellucid_category_delete()` answer how many cells
  each category they make holds (`cells`).
- `cellucid_mcp()` asks the person in Claude Code again. An app of MCP's
  protocol of 2026-07-28, as Claude Code is now, was asked in the viewer's card
  only, and the viewer named it "Local agent" instead of by its name.
- `cellucid_apply_session()` and `cellucid_pull()` go by the cells and genes of
  the object, not by its dataset id. A session saved on the same data under
  another id (a file, a link, a viewer given `dataset_id =`) was refused.
- `cellucid_apply_session()` writes values stored by gene (highly variable genes,
  loadings, trends) only on an object that lists the genes they were computed
  for, in their order. On as many other genes they landed on the wrong ones.
- `cellucid_apply_session()` refuses an object without the map that tells the
  session's cells (`apply-cell-order-missing`); it went on without comparing
  them.
- `cellucid_action_result()` of a `cellucid_push()`, `cellucid_push_embedding()`
  or `cellucid_push_graph()` says how the values were matched to the cells,
  `matched` `"name"` or `"position"`.

- **`cellucid_view()` and `cellucid_serve()` open a Cell Ranger `outs/` folder, a
  Space Ranger or Xenium one, and a MatrixMarket folder** (`matrix.mtx.gz` with
  its barcodes and features, named as 10x or as GEO names them), as the Python
  package does. 0.9.8 refused them.
- **Every error the package raises has a class and a `code` that names the rule
  broken:** `cellucid_argument_error`, `cellucid_viewer_error`,
  `cellucid_web_cache_error`, `cellucid_round_trip_error`,
  `cellucid_session_error`, `cellucid_subsample_error`, `cellucid_write_error`,
  `cellucid_protocol_error` and `cellucid_action_argument_error`, and
  `cellucid_action_refused` for what the viewer refused (with `reason` and
  `kind`). Most were plain errors, a GMT file or a folder that is not there among
  them (`pull-file-missing`, `write-folder-missing`), and `tryCatch(error = )` works
  as before.
  Tell them apart by `code`, never by the message; the codes are
  cellucid-python's. The codes of `cellucid_data_mapping_error` are written as
  the others are (`mapping-column-count`, where it was `column_count`), a
  `var_gene_id_column` that cannot name genes is a `cellucid_argument_error`,
  and a refused session request or load holds the viewer's `code` and `kind`.

- **A refused argument says the form it takes:** a gene named where a field of
  the cells is meant is answered with how to name it, and a list with its parts.
  `cellucid_highlight_cells(viewer, cells = cellucid_selection(viewer))`
  highlights what is selected, as every function with `cells` does; with nothing
  selected it says that the cells are none, where it said "must be array, not null". `cellucid_figure_export_set(viewer, title = )` works alone. A saved
  state asked for by its name is answered with its id, and the `mapping` of
  `cellucid_history_replay()` may give `fields` alone.

- **Values that name their cells are read by the names, in any order.**
  `TRUE`/`FALSE` or positions with cell names (`which(flags)`) named other cells
  where they stood in another order than the viewer's cells.
  `cellucid_push_graph()` reads the row and column names of a matrix, and
  `cellucid_subsample_cells()` the names of `groupby` and `basis` given beside an
  object. Where the names cannot be used the call is refused: a push by name to a
  viewer of a file, whose cell names R does not hold (it put the values in other
  cells), `cellucid_field_push(values = )` given a named vector
  (`cellucid_push()` takes it), and `cellucid_prepare()` and
  `cellucid_transition_drift()` given a graph, a vector field, a matrix or an
  embedding that names its cells otherwise than the rest.

- **`cellucid_push_graph()` takes a base matrix whatever your session has
  loaded.** Where no package had loaded Matrix yet, or with the Matrix that comes
  with R 4.1, it refused a square matrix as if it were none. With that Matrix, an
  assay that DelayedArray holds as a dense matrix also stopped
  `cellucid_prepare()` and `cellucid_view()`. A graph refused as no matrix is none
  now: where Matrix is not installed or the memory does not suffice, that is said.

- **`cellucid_subset(data, viewer)` refuses an object with fewer or more cells than
  the viewer's, whatever it is asked for.** After a filter of the object, the
  subset of the selection held other cells than the selected ones, without a word.

- **`cellucid_pull()` and `cellucid_subset()` take the object the viewer shows
  whatever its cell names are:** a SingleCellExperiment that names a cell twice, one
  without cell names, a Seurat object whose `meta.data` has other row names than the
  cells. Each was refused as if it held other cells or another order.

- **The names you give a Seurat object's identities come back.** The viewer shows
  `Idents()` as `active_ident`; `cellucid_pull()` and `cellucid_apply_session()`
  give the names you gave its categories to `Idents()`, and make a column of it
  where you named the field itself. `cellucid_subsample_cells(groupby =
  "active_ident")` groups by it.

- **A column whose name another column has is refused** by `cellucid_prepare()` and
  `cellucid_view()`, in `colData`, `rowData` and `meta.data` alike
  (`argument-key-twice`). The second was left out without a word. The columns of one
  assay among several (`score_ADT`) are checked as the others are, for a name no
  store holds and an infinity too.

- **`cellucid_push()` orders the categories of character labels as
  `cellucid_prepare()` does,** by code point. The computer's locale decided, and with
  it the colors.

- **`cellucid_methods()` of a session file cites the dataset,** in the web app's
  words. The citation was missing, and nothing said so. `session$citation` holds
  it; a file saved with an earlier version has none, so save it again.

- **A Seurat object's reduction `UMAP`, `PCA` or `TSNE` is `X_umap`, `X_pca` or
  `X_tsne`,** as a SingleCellExperiment's is, in `cellucid_view()`,
  `cellucid_prepare()`, `cellucid_apply_session()` and the web app. `as.Seurat()`
  keeps the capitals, and such an object showed `X_UMAP`: a session of the one
  form of the object did not find its embedding in the other.

- **`cellucid_prepare(force = TRUE)` never replaces the store its own matrix is
  read from** (`argument-out-path-source`). A matrix kept on disk is read while
  the new store is written, so nothing would be left to read afterwards.

- **`cellucid_apply_session()` reads a `gene_expression` you give it by its genes.**
  It took the rows of that matrix, which are the cells, for genes, in 0.9.8 too.
  **If you applied a session with a `gene_expression` and a `var` of your own, look
  at two things in the object:**
  - the Marker genes record (`rank_genes_groups`): it names cells in place of genes,
    and nothing said so, wherever there are at least as many cells as genes;
  - a column that is your copy of a gene: its values are another's where the number
    of cells is a whole multiple of the number of genes.

  Apply the session again with `overwrite = TRUE`. This version does not read a
  session of 0.9.8: with 0.9.8, put the matrix into the object as its assay and
  apply without `gene_expression`. In every other case the apply stopped with an
  error, and works now. An object's own matrix was always read rightly, but for one
  on disk (BPCells), of which a copied gene stopped the apply.

- **`cellucid_embedding_push(values = )` refuses a matrix.** It took one by
  columns where the viewer reads rows, so every cell was drawn at coordinates of
  others. `cellucid_push_embedding()` takes the matrix as it is, and was right; if
  you gave a matrix to `cellucid_embedding_push()`, push that embedding again.
  `cellucid_graph_push()`, which refused every real graph, takes the slots of a
  sparse matrix, and `cellucid_push_graph()` the matrix.

- `cellucid_analysis_dotplot_set()` takes `fields`: numeric columns of the
  cells (QC metrics, scores, activities) drawn by group beside the genes, or
  alone; `scale = "auto"`, the default, scales each row once what is drawn has
  more than one unit.
- **A matrix whose columns the object names in `metadata(x)` or `misc` shows them
  by name,** as zellkonverter carries totalVI's `protein_names`:
  `X_protein_expression[CD3]`. `cellucid_prepare()` writes the names with it.
- **A viewer in a Jupyter notebook whose kernel does not answer says what that may
  mean** after 15 seconds: a cell is still running, or the page is one exported
  from the notebook, which has no kernel.
- **When R's viewer cannot give something, the page says why.** A matrix that could
  not be laid out, or a file that could not be read, was known to R, and the page read
  "is not answering (HTTP 500) … try again later". The page now says R's own sentence;
  for an error nobody foresaw, it says that the R console shows it.
- **A viewer that cannot open leaves the keyboard with the notebook.** Its message
  took the focus from the cell a person was typing in, so the next keys, Ctrl+S
  among them, went to the viewer.

- **`cellucid_view()` and `cellucid_serve()` show an object's counts beside its
  normalized values.** Of an assay that has `data` (or `logcounts`) and `counts`
  0.9.8 showed the first alone, so doublets, QC metrics, a normalization and
  highly variable genes by `seurat_v3` refused or read log values; now they give
  what the Python package gives on the same counts. The counts are read from your
  object, not copied, and by the page only when a method asks.
- **A viewer adds no `total_counts` to your fields.** One stood among them for an
  assay that holds counts alone; the page sums the counts itself.
  `cellucid_prepare()` writes it as before.

- **A vector of genes is enough where a function takes a gene set:**
  `cellucid_compute_score_genes(viewer, gene_list = c("CD3D", "CD3E"))`. The
  score is named by `key_added`, else `score`.

- **A group an analysis is given has to exist.** A category its field has not
  (`categoriesA = list(mode = "subset", ids = list("CD4 T"))` where it is
  "CD4+ T") was taken, and the run then said "Too few cells", or left it out and
  said nothing. It is refused with the categories the field has.

- **`cellucid_pull()` names a neighbor graph or a PCA you computed as one it does
  not write,** with how to write it, as it does a UMAP. One that another step only
  needed first is not named.
- **The help pages say an argument that takes one of several forms rightly.** Of
  `list(mode = "all")` or `list(mode = "subset", ids = ...)` they said that
  `mode` is exactly "all" and that `ids` is always required.

- **`cellucid_pull()` says why something was not written once,** with every
  result it is true of.

- **`cellucid_serve(data, wait = TRUE)` keeps a script's viewer open.** `Rscript`
  ends after its last line, and the address `cellucid_serve()` printed ended with
  it. With `wait` it serves until `Ctrl+C` or the job's end, and a viewer opened by
  a script without it says so.

- **A refusal names the function to call.** The viewer's words named an action as
  Python's method (`compute_liana`); in R they name `cellucid_compute_liana()`. An
  option a computation needs and was not given is named as its parameter, with the
  value that says none (`batch_key`, `FALSE` for one sample). An unknown argument
  of `cellucid_view()` is answered with the ones that say how it opens too (`pane`).

- **The line `cellucid_prepare()` gives for writing another layer works for a
  Seurat object with split layers** (`counts.1`, `counts.2`): it joins them
  first.

- **`cellucid_prepare()` and `cellucid_view()` take `NA` and `NaN` in the
  expression matrix as a missing value,** as the web app always drew them, and
  refused them before. An infinity is still refused. Each cell's total is not
  computed for counts with a missing value; name your own column
  (`total_counts = "nCount_RNA"`). The viewer refuses to normalize such counts
  without one, where it divided by the sum of the genes that were there.

- `cellucid_prepare(total_counts = )` takes estimated counts (RSEM, Salmon,
  alevin), whose totals may hold fractions as they do. It refused any matrix
  with fractions. cellucid-python's `prepare(total_counts=)` takes them too.
- **`cellucid_methods()` names the seeds** of the steps that drew random numbers,
  as the web app does.
- **PCA's note no longer hints that the components after the elbow can be left out:**
  smaller cell types often need them. If you gave `n_pcs` the elbow in
  `cellucid_compute_neighbors()`, compute the neighbors again on all components.
  The (i) of Gene selection's Flavor says on which tissues Pearson residuals did
  better than the defaults, and on which worse.

- **`cellucid_methods()` names what each computation read, every option changed, and the
  steps that made the result:** "computed neighbors of X_pca_harmony", "Leiden clusters
  at resolution 1 from the neighbors of X_pca_harmony". Coloring the cells and opening
  an analysis are counted with the camera and not listed, and a category hidden and
  shown again with nothing computed in between is left out and counted. Read again a
  methods text you copied for a paper.

- **`cellucid_methods()` and `cellucid_pseudocode()` give a long run where it read
  its inputs,** before what was changed while it went. A step says where that is
  as `read_at` (`NULL` for any other step).
- **`cellucid_methods()` and `cellucid_pseudocode()` with no branch named give
  what the history shows,** the branch shown up to the step shown, as the web
  app's own copies and report do. They gave the main branch to its last step,
  steps undone since included. So do `cellucid_history_methods()` and
  `cellucid_history_pseudocode()`. A branch named is given to its last step, as
  before.

- **New: `cellucid_color_category_small_on_top()`** draws the groups of a
  categorical field from the largest to the smallest.

- **New: `cellucid_color_category_palette()` and `cellucid_highlight_box()`.**
  Sessions and the viewer's events carry Box selections (group type and tool
  `box`).

- **`cellucid_apply_session()`, `cellucid_prepare()` and `cellucid_view()` read
  a SingleCellExperiment whose row names repeat a gene** (10x symbols), which
  stopped with "duplicate 'row.names' are not allowed". The object keeps its
  row names, its genes are named as cellucid-python names them (made unique,
  with a message), and a Marker genes record that holds such a gene twice is
  left out with its reason, because an R data frame cannot hold it.

- **`cellucid_view()`, `cellucid_serve()` and `cellucid_prepare(data = )` take a
  matrix:** a base matrix, a `dgCMatrix` or a backed one, its rows the genes and
  its columns the cells. Its cells' metadata and embeddings are `obs` and
  `embeddings`, if you have them. A list or a data frame is refused with what to
  pass.

- **A session says which version of each method made a computed result**
  (`code`). `session$computed` is named `"<id> <code>"`,
  `cellucid_computed_applied()` lists the code, and `cellucid_apply_session()`
  replaces a result that another version of a method made with
  `overwrite = TRUE`, where it was reported as unchanged.
  `cellucid_analyses_applied()` lists the code of each analysis result.

- **`cellucid_apply_session()` takes a session of the file an object was made
  from when that session says how the file's `raw` or its layers are read.** An
  object's view holds neither, so it was refused, though nothing applied is
  read from them.
- **`cellucid_apply_session()` writes how a Marker genes result's Wilcoxon test
  ran** (`tie_correct`, `cellucid_pvals`) and the values it was tested on: the
  matrix it read, the total each cell was scaled to and whether log1p was
  taken, and what its fold changes are made of (`fold_change`: the log1p undone,
  its base, and why). `cellucid_analyses_applied()` reads them. The Python
  package does the same.
- **`cellucid_mapping_set(log1p = )` names the matrices it speaks of,** each with
  `values`: `"log1p"` (in `base`, e when left out), `"stored"` for values that
  are not logged, or `"automatic"` for what the file says. A matrix it does not
  name stays as it is, and a saved result says that its values were set so.

- **`cellucid_apply_session()` writes no result of clusters that were replaced.**
  Marker genes, an enrichment, PAGA, sizes, a dendrogram and an embedding density
  are written only beside the clusters they were computed by, told by their cells
  and not by their numbers; the plan's row says why one is left out. One an
  earlier apply wrote goes with the clusters it was by (`"remove"`).
  `cellucid_computed_applied()` and `cellucid_analyses_applied()` say which
  clusters each was of (`of`).

- **`cellucid_apply_session()` writes the step's Enrichment results,** each a
  list `enrichment` in `misc` or `metadata(x)`: `params`, the library file's
  record, and `table`, a data frame with a row a group and set and the genes
  behind it. `cellucid_analyses_applied()` lists them.

- **`cellucid_analysis_result()` takes `genes`,** the genes to read in every
  category of a differential expression, or in every group of the marker genes,
  each with why it was not tested where it was not, and `sets` for Enrichment.

- **New: `cellucid_analysis_compare_set()`** sets the viewer's new analysis,
  Compare results: the changes of one comparison against those of another, a
  point a gene, from the results the history already holds. It draws and does not
  test; whether two cell types respond differently is Differential expression's
  question, within one category against another. `draw = "heatmap"` draws every
  comparison at once, a column each, with stars where samples were tested.

- **New: `cellucid_compute_ulm()` and `cellucid_analysis_enrichment_set()`,** the
  activity of pathways and transcription factors, and Enrichment's options.
  `cellucid_library_list()` lists the published gene sets, networks,
  ligand-receptor pairs, cell type models and gene positions that methods read, each with its
  license and paper. A result made again reads the versions it was made with.

- **New: `cellucid_compute_copy_number()`,** the gains and losses of chromosome
  arms each cell carries, a tumor's among normal ones, inferred from expression
  as infercnvpy's `tl.infercnv` (inferCNV's approach): name the cell types that
  are surely normal in `reference`. Each cell gets a score, its mean on every
  chromosome arm, and a latent space to find a tumor's clones in. The viewer's
  new analysis, Genome heatmap, draws the groups along the genome, and clusters
  the cells by their copy number in one press.
- **New: `cellucid_compute_gene_programs()`,** which genes move together and in
  which cells, by consensus non-negative matrix factorization as the Python package
  cNMF does it. `cellucid_apply_session()` writes each cell's share of each
  program as a reduction (`cnmf`), each gene's score in each program, and the record,
  the programs by the names you gave them in the viewer.
  `cellucid_analysis_enrichment_set(viewer, options = list(source = "programs"))`
  tests what each program is.
  `cellucid_compute_result(viewer, by = …)` answers the mean of each in each
  category of a field.

- **New: `cellucid_compute_celltypist()`,** cell type prediction by one of
  CellTypist's published models or your own `.pkl`: each cell's type, its
  confidence and the next likely type, and one label for each cluster.
  `cellucid_apply_session()` writes CellTypist's own column names. *Your files*
  of a session include a model of cell types.

- **New: `cellucid_prepare(layers = c("spliced", "unspliced"))`** stores more
  matrices beside `X`, so that a store has what RNA velocity is computed from.
  A name is a layer of the Seurat assay written, another assay of the object,
  or an assay of a SingleCellExperiment; or give a named list of matrices.

- **New: `cellucid_compute_velocity()`,** RNA velocity from spliced and
  unspliced counts, by scVelo's stochastic or steady-state model: an arrow a
  cell on a layout, with its confidence and length, and in the viewer any gene's
  phase portrait. `cellucid_apply_session()`
  writes the arrows as a reduction of the object and the rest as cell and
  feature metadata, under scVelo's names.

- **New: `cellucid_compute_velocity_fates()`,** the chance that each cell's RNA
  velocity leads to each of the terminal states you name, by CellRank's
  kernels. `cellucid_apply_session()` writes them as the reduction
  `velocity_fate_probabilities`, a column a terminal state.

- **What you call a modality's own column is applied.** In an object of several
  assays or experiments, a session that renamed `RNA:leiden`, one of its
  categories or its colors, or that was colored by it, was refused or said the
  object had no such column. `cellucid_apply_session()` now changes the
  object's `leiden_RNA`, its colors and scanpy's records of it, and an apply
  made twice changes nothing the second time. A new name stays the modality's:
  "Cell type" is `Cell type_RNA`, shown as `RNA:Cell type`.
  `cellucid_prepare()`, `cellucid_view()` and the web app opening the `.rds`
  show such a column in its colors (`leiden_RNA_colors`), which they left out.

- **A result of a gene you renamed names it as the object does.** The marker genes and
  enrichments `cellucid_apply_session()` writes held your name for the gene, which the
  object has no row of.
- **scanpy's records follow a category `cellucid_apply_session()` renames:**
  the groups of a Marker genes record and its `params$reference`, a
  dendrogram's `categories_ordered` and the samples of the doublet scores, the
  object's own among them, as an enrichment's groups do. They kept the old name,
  which scanpy no longer finds in the column. Applying a session twice after a
  renamed grouping changes nothing the second time: `<column>_sizes` and
  `dendrogram_<column>` were written again.

- **`cellucid_apply_session()` says the order a field's categories are listed
  in,** in a row of the plan (`"categories-ordered"`, the categories in `from`).
  The column is left as it is, because its colors and records are read by its own
  order.

- **An analysis result says the names its groups have now.** Name the clusters in
  the viewer after you have found their markers, and the result read from the
  session or from the viewer says the new names, with every number as it was; it
  said those of the run. What was renamed since, with the names the run knew, is
  in `about$renamed_since` of `cellucid_analysis_result()`, and an action
  finds a group by either name.

- **`cellucid_apply_session()` takes a session with a highlight of a column you
  made.** Once a category of a merged, cut or grouped column was highlighted, it
  refused that state and every later one: it "uses the obs column", which your
  object lacks because the same state makes it.
- **`cellucid_apply_session()` finds what an earlier apply renamed.** On an
  object that already holds the names of an earlier step, a category renamed
  again gets its new name (it was left out: "no category"), a rename taken back
  in the history is taken back, and names that changed places are told apart,
  also in a text column. A name that could be two columns or two categories is
  `"not-applied"`, and its row says which two and what to do.

- **`cellucid_apply_session()` warns when the cells carry other labels** (or
  numbers) than when the session was saved, in a column its state uses:
  highlights and fields made from the column are applied as they were saved.
  The web app says the same when it opens the session, and
  `session$field_values` holds what is compared.

- **A column whose name has a space at an end is found under that name.** The
  viewer opens a file whose column is `"Cell type "`, and
  `cellucid_apply_session()` renames it and its categories in the object.
  `cellucid_prepare()` still refuses such a name.

- **Marker genes of a group named `NK/T` are written,** without the shares of
  cells (`pts`), which a file keeps in a column no file can name so, and so are
  those of a gene the object names twice, which R's data frames cannot name by
  row; both were left out whole. Doublet scores of such a sample are under
  `NK_T` and follow it when it is renamed.

- **`cellucid_compute_ingest()` centres the cells by the reference's means by
  default** (`center = "reference"`). In 0.9.8 the default was the cells' own
  means (`"query"`), as scanpy's ingest does, so the same mapping can now give
  other labels; `center = "query"` gives scanpy's result. The new default labels
  cells better when they hold only some of the reference's cell types, or hold
  them in other proportions. `center = "reference"` was wrong in 0.9.8 for a
  reference that keeps its counts in `raw` over more genes than its components,
  and is right now.

- **`cellucid_compute_ingest()` says when its labels are to be checked,** in one
  line of its notes for two signs: the mean confidence is under 0.8, or most cells
  lie outside the reference, farther from it than its own cells lie from each
  other, as cells of another protocol can (`share_outside` in the result's
  numbers).

- **`cellucid_compute_ingest()` leaves a gene that either dataset lacks out of
  both.** It was left out of the cells' side alone, which gave cells that lack
  many of the reference's genes wrong labels with a high confidence. How many of
  the components' genes both hold is in the result's record (`ingest$basis`:
  `genes`, `shared`, `left_out`).

- **The viewer corrects for batches:** `cellucid_compute_harmony(viewer,
  batch_key = "donor")` moves cells of the same kind from different batches onto
  each other in the space of the components, for one batch field or several;
  `cellucid_compute_bbknn(viewer, batch_key = "donor")` joins the batches in one
  neighbor graph, each cell with
  its nearest cells in every batch, and `cellucid_compute_combat(viewer,
  batch_key = "donor", covariates = "condition")` computes principal components
  of the selected genes with each gene's mean and spread evened out between
  batches, keeping the differences of the fields named. The next neighbors,
  UMAP and clusters read the correction. `cellucid_apply_session()` writes it:
  BBKNN's graph as the other neighbor graphs, Harmony's and ComBat's components as
  reductions, and `combat_scale` and `combat_shift`, which rebuild the corrected
  values, as `rowData` columns (Seurat: `misc`). After a correction the viewer
  offers **Carry over**, which computes the neighbors, UMAP and clusters from
  before it again on the corrected cells, beside the old ones.

- **The viewer finds the ligands and receptors that cell types express
  together:** `cellucid_compute_liana(viewer, groupby = "cell_type")` ranks
  every sender, receiver and pair as LIANA's `mt.rank_aggregate` does, from
  LIANA's consensus list, CellPhoneDB's or a table of your own, and across
  human and mouse by one-to-one orthologs.
  `cellucid_compute_interactions(viewer)` reads the strongest, or how many each
  two cell types have, and the viewer's new analysis, Communication, draws them.

- **The viewer reads perturbation screens:** `cellucid_compute_edistance(viewer)`
  says which knockouts, guides or drugs changed the cells and how much, by the
  energy distance to the control's cells with a permutation test, as pertpy's
  `DistanceTest`. The control is found by its name or named
  (`control = list(field = "gene_target", categories = "NT")`), and the result is
  a data frame with a row a perturbation. `cellucid_compute_mixscape(viewer)`
  then says in which cells it worked, as pertpy's `Mixscape`: the classes
  (`STAT1 KO`, `STAT1 NP`, `NT`) are columns of the cells, and a data frame
  holds each perturbation's share of perturbed cells.

- **A computed result can be a table of its own rows,** such as the
  interactions between cell types. `cellucid_apply_session()` writes it as a
  data frame in `metadata()` (Seurat: `misc`), and names its cell types as
  their column does, also after they are renamed.

- **`cellucid_compute_batch_mixing()` measures a second latent space beside the
  first** (`compare_to`): how well batches mix and cell types stay apart before
  and after an integration, in one run. Left out, it is the space the measured
  one was corrected from; `FALSE` compares nothing.

- **`cellucid_compute_condition_enrichment()` without samples was wrong on many
  datasets, and is right now.** On a dataset stored in priority order, which is
  what `cellucid_prepare()` writes, each cell was given the condition of another
  cell. Compute it again, and do not use a figure made from such a result. Runs
  with samples were right.

- **`cellucid_compute_ingest()` finds each cell's true nearest reference
  cells.** Cells far from their reference, of another donor or protocol, could
  miss most or all of them, and get another label.

- **`cellucid_compute_condition_enrichment(paired = TRUE)` compares the two
  conditions within each sample that has cells of both,** such as two organs of
  one donor, and leaves the other samples out. A sample with cells of both
  conditions is no longer refused: unpaired, it counts as two samples, and the
  result says how many do.

- **Every `cellucid_compute_*()` function takes a field of your own where it
  takes a column of the cells:** `cellucid_push(viewer, labels, "mine")`, then
  `cellucid_compute_paga(viewer, groups = "mine")`. Fields made from highlight
  pages, merged or duplicated work the same way. They were refused.
  `cellucid_apply_session()` writes a PAGA or a dendrogram by such a field under
  the name the field has now, while every cell is in the group it was computed
  in.

- **`cellucid_view()` takes `height`,** the pixels its output takes in a Jupyter
  notebook (600 by default), as `show_anndata()` does in Python.

- **`cellucid_prepare(force = TRUE)` never replaces a symbolic link,** as in
  Python; it put the new store in the link's place.

- **A command sent before the viewer is open is carried out once it is.** In
  0.9.8 `cellucid_color_by()`, `cellucid_highlight_cells()` or
  `cellucid_load_session()` right after `cellucid_view()` was refused: "The
  viewer shows a dataset R did not open".

- **`cellucid_load_session()` keeps its place among your commands.** A coloring
  sent just before it was given up, and an action sent just after it could land
  in the history shown before. A damaged file is said to be damaged, as on the
  page. A session saved with a share of the cells open is loaded on those cells,
  as the viewer's **Open…** does.

- **`cellucid_viewers()` lists the first started first, and
  `cellucid_stop_all()` stops every viewer** also when one does not stop. That
  one is then an error, stays listed and can be stopped again; it was dropped
  from the list with its server running.

- **`cellucid_stored_remove()` and `cellucid_my_datasets_forget()` reach what an
  open tab uses too.** It goes once that tab closes, and `held` in the result
  counts it.
- **`cellucid_on(viewer, "ready", handler)` registered once the viewer is ready
  runs the handler at once;** it never ran.

- **In a Jupyter notebook, a command the viewer refuses that no handler takes
  is warned once, with the next call that names the viewer,** and not at all
  when a cell has collected the refusal by then; it was warned between cells,
  where no cell showed it.

- **The commands of one cell act in the order you wrote them.** A
  `cellucid_color_by()`, a `cellucid_view_keep()` and a second
  `cellucid_color_by()` are all applied, `cellucid_color_continuous_range()`
  finds the gene colored just before it, and `cellucid_view_embedding_set()`
  for two views changes both, where a later command overtook or replaced one
  still loading. `cellucid_color_by()` and `cellucid_field_duplicate()` take
  `view`, the view they are for.

- **A viewer's binary message that is short, malformed or names cells beyond
  the dataset is refused,** and so is a categorical result with more categories
  than its code type holds, as in Python.

- **`cellucid_push()` and `cellucid_push_embedding()` refuse cell names that
  several of the viewer's cells share,** which gave the value to the first of
  them, and numbers too large for the viewer, which arrived as infinite.

- **`cellucid_views_state()` says how many cells each view shows after its
  filters** (`cells_shown` of `cells_open`).

- **A viewer published to local agents names its owner as the computer, its
  process namespace and the process** (record schema 3), as the Python package
  does, so `cellucid_mcp()` neither drives nor removes the record of a viewer
  in another container of the same computer. A record written by an earlier
  version is not read: open that viewer again.

- **`R CMD check` runs a short set of tests unless `NOT_CRAN` is `"true"`**
  (`tests/testthat/sets.R`), as CRAN asked: on this server its tests take 27 s
  where 0.9.8's took 294 s. CI and `NOT_CRAN=true` run every test, and
  `tools/check-cran.R` checks the package as CRAN does, failing past the tests'
  time bound.

- **An SSH tunnel may use another port on your computer.** With 8765 taken
  there, `ssh -L 9000:127.0.0.1:8765 …` and `http://127.0.0.1:9000/…` answered
  "Host header does not name this server". The viewer's server now answers to
  `localhost` and the loopback addresses on any port. Every other name is refused
  as before, which is what keeps other web pages from your data, and the refusal
  says how to declare a proxy's name (`allowed_hosts`).
- **The viewer opens seven to fourteen times faster in a browser tab**, as fast
  as from Python. A small dataset opened with `cellucid_view()` or
  `cellucid_serve()` is shown in 1.0 to 2.0 s instead of 14 to 15 s (Chromium,
  Firefox and WebKit, on one Linux server). Nothing changes in how it is
  called.

- **A 304 or 204 answer of the viewer's server no longer disturbs the next
  one** on the same connection.

- **`cellucid_serve()` never shows a chunk of a `.zarr` folder it could not
  read as empty.** A chunk the system does not open (no permission, a network
  drive's fault) is said as a failure, and a folder moved or removed while it
  is served as gone, where both read as empty values.

- **`vector_field_default` works with no other launch default set**, in
  `cellucid_prepare()` and `cellucid_view()`, where it stopped with
  "non-character object(s)".

- **`cellucid_prepare()`, `cellucid_view()` and `cellucid_serve()` take a Seurat
  slide with a second assay** (`Spatial` and `SCT`): the positions are
  `X_spatial` there, where they took the assay's name and the object was
  refused. An object whose `meta.data` has other row names than its cells
  (`1`, `2`) is read under the assay's names, where it was refused.
- **A reduction of some of the cells is written,** as the viewer shows it from the
  `.rds`: the other cells have no position in it. `cellucid_prepare()`,
  `cellucid_view()` and `cellucid_serve()` left it out, saying that an embedding
  has a position for every cell.
- **`cellucid_prepare()` leaves out a reduction that has no cell with a value
  in every column,** and says so; one such reduction (the pseudotimes of many
  subsamples) stopped the whole file.

- **An argument of the wrong form is refused in the package's own words:** a
  `timeout` that is not a number of seconds, in every function that takes one,
  and an `embeddings` of `cellucid_apply_session()` that is no named list. They
  stopped with an error of R's own, such as "subscript out of bounds".

- **A full disk no longer makes a broken store.** On a disk that filled,
  `cellucid_prepare()` said that the store was written, with warnings of R's
  own, and `force = TRUE` had put the cut files in place of the good store. It
  is now an error that names the file, and the store that was there stays. So
  are a session, a GMT file, the web app's cache and an agent's link file. If a
  disk or a quota filled while you wrote a store with an earlier version, write
  it again.

- **`cellucid_prepare()` cuts the expression matrix into chunks of 65,536
  values, four times as many as before.** A folder of a large dataset has about a
  quarter of the files, and every pass over the matrix in the viewer waits for a
  quarter of the requests: the first marker test of two cell types in 560,646
  cells took 16 s instead of 30. A large `.zarr.zip` on a web host opens in two
  thirds of the time. A hundred genes at once in a small or subsampled dataset on
  a slow host take longer. Write a store again to have it; one written before
  reads as it did.

- **A store that loses a piece on the way to a reader says so.** Every array
  `cellucid_prepare()` writes says that all its chunks are stored
  (`cellucid-every-chunk-stored` in its attributes), so the web app names a file
  that an upload or a copy left out, where it read zeros or the first category
  before. A store written with 0.9.8 does not say it; write it again to have the
  check.

- **A `cellucid_prepare(force = TRUE)` killed in the moment it replaced the old
  store no longer loses both:** the next one there puts the old store back.

- **A file written again keeps who may read it, and a symbolic link to it stays
  one.** `cellucid_write_gmt()` and the `file` of `cellucid_session_result()`
  write the file a link leads to, and it and a replaced `.zarr.zip` have the
  permissions and the group of the file that was there. A prepared `.zarr`
  folder has your umask's, as before.

- **Showing an object with a temporary folder too full for its scratch files no
  longer ends the R session** ("caught bus error"): it is an error that says to
  free some space or set `TMPDIR`.

- **`cellucid_prepare()` no longer removes the unfinished store another
  computer, or another container of the same computer, is writing** in the same
  folder. The name of an unfinished store now holds the computer, its process
  namespace and the process that write it, as in the Python package.

- **`cellucid_prepare()` and the viewer use the cores and the memory they may
  use, not the whole machine's.** Compressing a store's chunks and laying out
  an expression matrix ran a thread for each core `parallel::detectCores()`
  counted, and a backed matrix's placing pass and a served store's cache were
  sized from the physical memory, so in a Slurm job, a container or under
  `taskset` they started far more threads than they had cores (96 on a 96-core
  node where the job had 8) and sized their work from 754 GiB where the job may
  hold 100 GiB, past which the kernel kills it. On Linux the cores are now
  those the process may run on (its affinity), at most a cgroup CPU quota (a
  container's `--cpus`), `getOption("mc.cores")` where it is set and two under
  `R CMD check` as before; the memory is the machine's or the smallest cgroup
  limit on the process (a job's `--mem`, a container's `--memory`; cgroup v1
  and v2), whichever is less. A laptop sees no change.

- **A session made on an `.h5ad` that keeps its proteins in `obsm` applies to
  the same data in R** (a `reducedDim` of proteins, as zellkonverter reads it).
  A result of the proteins or of the RNA is written under its modality's name
  (`reducedDim(x, "X_pca_prot")`, `total_counts_rna`), and a copy of a protein
  is read from the table. What has one value a protein is reported and not
  written: keep the proteins as an `altExp` or an assay for that.

- **An address given to `cellucid_view()` is said to be one,** with the link that
  opens it in the web app, where it was "Nothing exists at".

- **`cellucid_prepare()` into a folder you may not write in names the folder,**
  before anything is read, where it stopped with "cannot open the connection".

- **A path is given back whole, whether or not its folder was there.**
  `cellucid_prepare("results/data.zarr")` returned that relative path when it
  made the folder `results`, and the absolute one when the folder was there;
  likewise with a folder below a symbolic link, or under a short name of
  Windows (`RUNNER~1`). It is now the absolute path with its links followed each
  time, also of a file that `save_to` names. A `web_cache_dir` that is not there
  yet is held to the folder it was named in, whatever `setwd()` does later.

- **Names beyond ASCII in an R session that is not UTF-8** (Windows before R
  4.2, a Latin-1 locale elsewhere). `cellucid_load_session()` of a web address
  named the file wrongly to the viewer ("cafÃ©" for "café"), the link
  `cellucid_serve()` writes for a web address led nowhere, and on Linux and
  macOS a file whose name held such a character was answered with an error.

- **A Xenium folder is named among what the web app opens directly** when
  `cellucid_serve()` is given one, with how to read it in R
  (`Seurat::LoadXenium()`).

- **`cellucid_view()` and `cellucid_serve()` open a SpatialData store,** a
  Zarr folder of images, shapes and tables: the viewer asks which table opens
  and shows its cells on the image of their tissue.

- **A tissue image of more values than a byte's is written as it is drawn,**
  from black to white over the range of its whole numbers (two of every thousand
  cut at each end, so that one hot pixel does not darken it), where those past
  255 were all white. Four numbers in `tissue_<image>_placement` of a section's
  `scalefactors` place an image that begins elsewhere than the coordinates or
  whose pixels are not square.
- **What an `altExp()` keeps of the cells itself is named.** `cellucid_prepare()`,
  `cellucid_view()` and `cellucid_serve()` read an alternative experiment's
  assays and `rowData`, and passed over its `colData` (your clusters of the ADT
  counts, say), `reducedDims` and `colPairs` without a word. A message now lists
  them (`reason` `"of-a-modality"`), with the line that puts one beside the
  object's own, where it is written.

- **An object's record goes with the assays you write.** With
  `misc$cellucid$defaults$modality = "RNA"`, `modalities = "ADT"` was refused for
  an argument you never gave. The record (`misc$cellucid`,
  `metadata(x)$cellucid`) now names each column as the file does, `leiden_ADT` or
  `ADT:leiden`, and takes the totals of the assays written. What it names and the
  file does not hold is left out, and a message says so (`reason`
  `"not-in-the-file"`); what you name is refused as before. An `altExp()` written
  alone gives its own record where the object has none.

- **An object normalized since its record was made can be prepared again.** A
  record that names the cells' totals of counts
  (`misc$cellucid$totalCounts`) stopped `cellucid_prepare()` at a
  `total_counts` you never gave once the matrix written was the normalized one.
  The totals are now left out, and a message says how to write the counts with
  them (`reason` `"totals-of-other-values"`). So are totals that no longer fit
  the counts. A `total_counts` you pass is refused as before.

- **One assay is written with its own graph:** `modalities = "ADT"` writes
  `ADT_snn`, where it wrote the active assay's `RNA_snn`.

- **The images of a tissue go with the object.** `cellucid_prepare()`,
  `cellucid_view()` and `cellucid_serve()` read the images of a Seurat object's
  Visium slides and a SpatialExperiment's `imgData(x)`, with their scale factors,
  and the spots' positions as `obsm['spatial']`: the viewer opens on the tissue,
  its image under the cells. They were left out. The new argument `spatial`
  gives the images of an object that holds none, and `fullres_images = TRUE`
  also writes full-resolution ones, with halved copies of each.

- **What `cellucid_prepare()` refuses is said better.** Every column of `obs` or
  `var` the store cannot hold is named at once (`Unnamed: 0`, `T/NK`, `Cluster`
  beside `cluster`), with the line that renames them in your object
  (`data@meta.data`). An infinity in a column of
  `obs` is named by its row in your data, where it was the row of the store. A
  genes x cells matrix is said to be one, with `t()`.

- **`cellucid_pull()` right after `cellucid_action_result()` brings what a
  computation or an edit made.** The viewer answers a command once its results
  are sent; a computed grouping that nothing had shown yet, and so never came,
  is sent too.

- **A printed apply plan reads on any screen:** its changes by what happens to
  them, each with its whole note, where a wide table broke into three.

- **`cellucid_pull()` writes the names you gave your clusters.** A category
  renamed in the viewer, or a column, is renamed in the object, with its colors
  and the records of scanpy's that name it. A message says each, or the summary's
  `renamed_columns` and `renamed_categories`; a name taken back in the viewer is
  taken back by the next pull, and `renames = FALSE` leaves every name. They
  needed a session applied.

- **`cellucid_pull()` says what it did not write.** A message, or the summary's
  `skipped` where you ask for the summary, names a
  computed embedding, graph or gene statistic, a column whose values are not
  in the browser, and a new name another column has, each with why.
  It was silent, and removed a column pulled earlier when the viewer, opened
  again, did not hold its values.

- **Reading a saved session's computed results into a SingleCellExperiment is
  faster.** Each pass over an object's modalities read them once for every
  element it placed, and every SingleCellExperiment getter checks the whole
  object again, about 4 ms a call; they are now read once a pass. Sessions with
  many computed results are read about a quarter faster.

- **Applying a session is faster on many cells.** That the object's cells, and
  the columns the session was made from, are those it was saved on is now worked
  out in C: a few milliseconds for 100,000 cells, where it took most of the time
  of `cellucid_apply_session()`.

- **A table a session wrote keeps the names of its columns when they are
  numbers.** Palantir's fates of the clusters `1` and `2`, applied to a
  SingleCellExperiment or a Seurat object, were read back by `cellucid_view()`,
  `cellucid_prepare()` and the next apply as a matrix whose columns count from
  0, so `palantir_fate_probabilities[1]` was the fate of cluster 2. The record
  on the object says which elements are tables (`tables` in
  `cellucid_computed_applied()`).

- **`cellucid_prepare()` keeps the gene names as you gave them** where it makes
  repeated ones unique (`cellucid_original_name` in the store's `var`), so that
  the viewer still knows a name of two genes (below). Prepare such an object
  again.

- **Opening a viewer no longer moves R's random numbers.** With `port = 0`, the
  free port was drawn with R's own generator, so what an analysis drew after
  `set.seed()` depended on whether a viewer had been opened, and two sessions
  with the same seed drew the same port.

- **`web_source_url` may end with a slash.**

- **A column whose name holds a character nobody sees is refused by
  `cellucid_prepare()`,** a space at its end or a zero-width character, with the
  line that renames every such column. Such a name was written as it was.

- **A figure or a table to a path.** `cellucid_figure_export(viewer, save_to =
  "figures/umap.svg")` writes the file where your script runs; the browser
  downloads nothing. So do `cellucid_analysis_export()`,
  `cellucid_figure_page_export()`, `cellucid_cells_export()`,
  `cellucid_field_export()`, `cellucid_history_report()`, `cellucid_history_share()`
  and `cellucid_history_anndata_save()`, and `cellucid_view_picture()` and
  `cellucid_analysis_picture()`, whose PNG had to be decoded by hand. `save_to` is a
  file's path, whose ending chooses the format, or a folder; the answer's `saved` is
  the file's path.

- **`cellucid_library_file("my_model.pkl")` hands a file of your own to a function
  that reads the library:** a CellTypist model, gene sets, a network or
  ligand-receptor pairs. A model is read for its numbers and names, and nothing in
  it is run.

- **A field given by its name alone is the column of the cells:**
  `cellucid_color_by(viewer, field = "seurat_clusters")`.

- **The note of the layers or assays not read says how to write one,** for
  example the counts beside the log-normalized data.

- **`cellucid_view()` of a dataset leaves a viewer of `cellucid_serve()`
  running;** only a viewer it showed before is stopped.

- **What Seurat computed on a sketch is written.** The reductions and the
  neighbor graph of an assay of a part of the cells (`SketchData()`) were left
  out, so a sketched object opened with nothing drawn. They are that modality's
  now, on its cells, and `embedding_defaults` and `latent_key` may name them
  (`"sketch:X_umap"`), as in cellucid-python.

- **A file is opened by its name, and a damaged HDF5 file is refused before it is
  served:** an HDF5 file named `data.txt` was served, which cellucid-python and
  the web app refuse, and an `.h5ad` file that is empty, cut off or no HDF5 file
  was refused only by the browser.

- **What a function of `cellucid_on()` prints appears under the viewer in a
  notebook,** its messages, its warnings and how it failed with it. It runs
  between cells, where Jupyter shows no output.

- **A gene set you scored in the viewer comes back with `cellucid_pull()`,** and
  `cellucid_gene_sets()` lists it: the sets of a Gene signature and of Compute's
  scores. Only sets sent from R and a marker genes result's did.

## In the web app

A link can open a session: `https://www.cellucid.com/?session=` and the address
of a session file open the dataset with the colors, filters, highlights, results
and steps saved in it; Share… makes the link. A category or a highlight whose
name a spreadsheet would run as a formula has an apostrophe before it in a saved
CSV, which `cellucid_pull()` takes off again.

The gene search finds the features of every assay at once, with the assay's name
beside each result, so one view can show the gene CD3E and the next the protein
CD3. A protein is colored, filtered and highlighted by while the RNA stays
mapped, as its raw counts or as their centered log ratio within each cell
(Seurat's `NormalizeData(normalization.method = "CLR", margin = 2)`), which
every test and computation on proteins reads. Detailed compares it over your
clusters, Correlation draws it against its gene, and Dot plot draws genes and
proteins together, each with a color scale and a cutoff of its own. Marker genes,
scores and the other analyses over a list of genes read one assay, and say of a
protein named there which one to map. PCA of proteins leaves the
isotype controls and the hashtags out. Two values as axes (`cellucid_compute_value_axes()`) makes
a map of two of them, CD4 against CD8a, to gate cells on with the lasso.
Weighted neighbors (`cellucid_compute_weighted_neighbors()`) joins the RNA and
the proteins in one neighbor graph, as Seurat's `FindMultiModalNeighbors()`
does, which the next UMAP and clusters read; `RNA.weight` says how much each
cell leans on its RNA. DSB (`cellucid_compute_dsb()`) normalizes the proteins by
the droplets with no cell of the run's raw matrix, as the package dsb does, so 0
is background for every protein; `cellucid_apply_session()` writes the values as
the layer (Seurat) or assay `dsb` of the proteins. Hashtag samples
(`cellucid_compute_hashtags()`) says which sample each cell of a pooled run is
of, and which cells are doublets of two, as Seurat's `HTODemux()` does, under
its names (`hash.ID`). A
[tutorial](https://docs.cellucid.com/en/latest/user_guide/web_app/h_analysis/27_tutorial_surface_proteins.html)
walks a public CITE-seq file from its counts to gated cells.

A file with a 2D and a 3D map whose names rank the same (`X_umap_2d` and
`X_umap_3d`) opens on the 2D one; it opened on the 3D one. **Map**, at the top
of **Coloring & filtering**, is the one place for the map of the selected view: 2D
and 3D while it has both, as keys 2 and 3, a menu while there are several maps,
and **Make a UMAP** while there is none.

Of two cells at one place, the same one is seen on every map. After a change of
map, a file whose cells stand in priority order was drawn in another order.

Four samples are new, one for a question each: conditions compared patient by
patient (Kang), a tissue section with its picture (Maynard), a CRISPR screen with
proteins (Papalexi) and T cell clones (Wu). The picker says beside each sample
which maps it has.

A replay on a subset of a file, or on the file with its cells in another order,
no longer highlights or fills in other cells: a step that names cells by
position is applied only where the cells are the same, whatever the dataset's
id, and is flagged with what differs otherwise. Check the selections of a
replay on such a copy made with an earlier version. A replay on another dataset
runs an analysis on the settings it was recorded with, or flags it: where a
category it compares is not there, it compared whatever the form held and was
reported as applied. **Use instead** in the report now reaches its groups.

A result of an analysis says when the groups it was made of are others now: two
of your own groups merged, the field sent again or deleted. It stayed as if up to
date; run again what you changed so. A merge of two other groups, which a
comparison did not read, leaves it up to date. A new order or color of a group is in every
result at once, a run is of what there was when it was started, and another matrix
says how many results it closes (`closed_results`).

Opening another share of the cells (**Subsampling**, `cellucid_cells_open()`)
keeps every highlight page the same page, so the analyses comparing it and their
results stay. A highlight and a label set by hand keep the cells closed
meanwhile and have them again once they are open; they kept only those of the
smallest share. A stratified share is drawn by the column you name, whatever
you renamed. Composition of a renamed column that the subsample was balanced by
is refused, as under the column's own name: its p-values were of the
subsample's design.

A visit to the app begins with your last dataset and your work on it, or, the
first time, with a window of the ways to open data; no sample opens by itself, and
**Start over** closes what is open. One field under the logo (`Ctrl+K`) finds any
gene, field, analysis, setting or dataset by its name. Coloring & filtering now stands right under Session, a dataset opens at smaller
points, flat in 1D and 2D and lit in 3D, and Reset camera resets the camera
alone; in 3D both put every cell in the picture. A gene opens with its zeros in gray, one
shown as raw counts on a log color scale, and the
legend says that it shows raw counts and offers them normalized and log1p. The
legend has category palettes, among them ones that stay apart for colorblind
readers, its color maps are matplotlib's of the same names, and a highlight
tints the other cells toward the background. Box is a
fifth selection tool, drawn with the mouse or the keys. A section of tissue
stands the way up of its image, with a scale bar where the length of its unit is
known and over the image the file keeps of it (`cellucid_view_tissue_set()`),
with the spots of a Visium section at their true size,
the sections of a file that lie on top of each other can be laid side by side
(`cellucid_compute_arrange_sections()`), and the spots of a Visium image in an
object opened as an `.rds` file are in place whichever version of Seurat read
the image. Compute › Tissue says which cells lie beside which in each section
(`cellucid_compute_tissue_neighbors()`), as squidpy's `spatial_neighbors_knn`,
and which cell types lie beside which more, or less, than chance
(`cellucid_compute_neighborhood_enrichment()`), as its `nhood_enrichment`,
how far that reaches (`cellucid_compute_co_occurrence()`), as its `co_occurrence`,
and more in one condition than in another across donors
(`cellucid_compute_neighborhood_change()`),
which genes follow the tissue (`cellucid_compute_spatial_genes()`), as its
`spatial_autocorr`, and which niches the tissue has
(`cellucid_compute_niches()`), the cells grouped by the types around them.
The labels on the plot can be given a size, and figures follow it.

Enrichment tests a Marker genes or Differential expression result for gene sets
(preranked GSEA as fgsea, over-representation) and for the activity of pathways
and transcription factors (as decoupler's `ulm`), with the reference library's
sets or your own file. Compute › Scores scores every cell for the pathways of
PROGENy, the factors of CollecTRI or a network of your own by the same model,
and colors the cells by any of them. Compute › Cell types predicts cell
types by CellTypist's models, with the genes behind each label; the row was
Reference mapping, now the second method in it
(`cellucid_analysis_open(viewer, analysis = "cell-types")`). Compute ›
Quality says how much of each cell is ambient RNA, and which genes that is, as
decontX does (`cellucid_compute_decontx()`), by the raw droplets of the run where
you give them, and shows genes without it when you choose the corrected counts;
`cellucid_apply_session()` writes it all into your object under decontX's names,
the counts without it as the layer (Seurat) or assay `decontXcounts`.
Community annotation turns such a prediction into suggestions for the field being
annotated, with the model and its cells as evidence and without a vote; a label
nobody upvoted is never the consensus. Publish waits for a GitHub that takes more
than a second to write.

Differential expression across samples and the map of samples read the file's
counts wherever they are (`matrix = "auto"`: a layer named counts, else `raw`, else
`X`). They took the matrix shown before: compute again what you compared across
samples in a file with log values in `X`.

Save… makes the view a dataset of your own catalog opens on: Keep › Starting
view, or `cellucid_history_share(content = "starting-view")`, whose answer holds
the entry for `datasets.json`.

The (i) beside a Compute row's Method says what the method chosen does and when
to take it.

A score with a sign opens in a color map whose middle is 0.

Marker genes against a chosen group give every group the right "% ref", the share
of the chosen group's cells expressing the gene. In 0.9.5 to 0.9.8 it was 0 for
each group listed before the chosen one, in the table, the CSV file
(`pct_nz_reference`), the filter Max % in reference and the ranking by % in − % ref.
Run it again if you used one of these. Scores, p-values, fold changes and "% in" were
right, as was every number against the rest, and `rank_genes_groups` never held this
share of a chosen group. A gene measured in no cell of a group has no "% in" there,
where it was 0.

Marker genes and differential expression test as scanpy does by default, on
normalized, log1p values when the matrix holds counts. Gene and cell cycle scores
(`cellucid_compute_score_genes()`, `cellucid_compute_score_genes_cell_cycle()`) take
the same values unless you name others, where they took those the view showed, so
scores of raw counts change. The cell cycle also writes `phase_agreement`, the share
of ten draws of its control genes that give a cell its phase. An exact p-value is an
option: that of `wilcox.test(exact = TRUE)` in R 4.6, ties included, for a gene
fewer than 99 cells express, and a close approximation for the others. Pseudobulk leaves
out genes with too few counts first, as edgeR's `filterByExpr` does, and says when
several of its samples are of one donor by another column, or when one group's
samples are far shallower than the other's; Composition and condition enrichment
say the first too. The log2 ratio of a cell type with no cells in one condition is
infinite in Composition's table and CSV file (`read.csv()` reads it as `Inf`), where
both were blank. In a t-test, a gene that does not vary within either group comes
first. Samples are tested by limma-trend or, where their depths differ
much, by edgeR's quasi-likelihood. Paired samples can be tested together with
those in one group only, as limma's `duplicateCorrelation` does. With samples, differential expression also compares
several groups with a reference (`compare = "any"`, `reference`) in one model, each
corrected by itself, or tests any difference among them, the change with a number
such as age, and changes beyond a smallest one (`treat`); it adjusts for sex,
batch or age, and compares within every cell type in one run
(`cellucid_analysis_differential_set()`). `within = "against"` tests what the condition
changes in one cell type against what it changes in another, on raw counts, by
edgeR's quasi-likelihood: two lists of genes cannot say it. With few donors that
result says how many of the genes found may be wrong. Of two groups the result says how many more genes a
study of more donors would find. `cellucid_analysis_samples_set()` shows
beforehand what sets the samples apart: a map of them by the expression of every
cell type and by their shares of the types, and how much of it each field
(condition, sex, site, depth) explains. Composition is tested as speckle's propeller
does, with sex, batch or age adjusted for (`adjustFor` of
`cellucid_analysis_composition_set()`), and a rare cell type is no longer called
different for being counted in fewer cells. When one type's change only moved the
shares of the others, the result says so and names the options of the test without it.
Every comparison of two goes one way: above 0 is more in the group named first, and
where no reference is chosen, it is the one named like a control (untreated, healthy,
before), else the one listed first. With `reference`, each of several
conditions is compared with one of them; the same donors in more than two conditions
can be paired. The proportions also follow a number, such as age or the days after a
treatment (`condition`, `compareAs`), within each donor where `paired`. A published gene set is scored by its
name (`cellucid_compute_score_genes(gene_list = list(name = "Interferon gamma
response", library = "hallmark-human"))`). Condition enrichment adjusts for
several fields, numbers among them, by the same rule (`covariates` in the place of
`covariate`): a sample with no value of one, and a field that says nothing more,
are left out and named in the result, where they stopped the run.
  Detailed, Correlation and a figure's legend say when a gene's values are raw counts.
  Detailed's plot of a gene follows the values shown.
Least cells of a gene leaves genes out before a gene
selection, as scanpy's `filter_genes` does, seurat's selection reads a matrix
that is not counts as log1p values, as scanpy does, and the ribosomal share
counts every gene that starts with RPS or RPL, so these numbers can differ from
0.9.8's. A name that a file gives to two genes (10x's `MATR3`) finds neither
in a gene set, network, interaction list, cell type model or reference, which took
the first of the two whichever it was, unless your Ensembl ids say which it is; the
  result says how many genes that left out. Neighbors computed in an object that has
  a graph already say, in the `notes` of their result, that the next UMAP and
  clusters read the object's own graph, and how to have them read the new one
  (`show = TRUE`, or `graph =` in each step). DPT and Palantir start at a cell named
  by its name in the object (`root = list(field = , category = , cell = )`), which
  was refused with "Count must be a finite number". `cellucid_history_verify()` said
  "not reproduced" of every history that compared highlight pages, though each number
  was the same: run it again on one you took for not reproducible. Reference mapping's
  form names the components the run projects on. A deleted field is never an input of a computation; each cell's total
still comes from the column it came from.
UMAP's `min_dist` can be at most 1.8 times its `spread`, and one above says so
before the run.
A marker heatmap of one or two groups shows their means.
Run again finds a category renamed since, and a session whose computed result
comes out different when it is made again opens with the new values and says so.
An analysis set to a cluster of a clustering computed again since asks you to
choose again, and `cellucid_analysis_differential_set()` and the others refuse a
category the field does not have, with the ones it has.
The gene names chosen under Data mapping name the genes of `raw` too, so QC metrics
finds the mitochondrial genes of a CELLxGENE file, whose counts are there.
Differential expression and Composition say when samples in both groups were not
paired, with a button that pairs them. Differential expression also follows a number
within each donor (`compare = "number"`, `paired = TRUE`), such as days measured several times.
Where genes are read for some of the open cells, Differential expression with
Replicates, Samples, Marker genes and Dot plot say which samples and groups they are
without, "2 of 4 vs 10 of 14 samples": in the viewer, in the CSV, and in the `about`
of a result that `cellucid_action_result()` returns.

A Compute row says "First gene selection" of what Run computes first, and "Needs"
only of what you have to choose.
A gene search that finds nothing says which column of the genes' data holds the
name, as `feature_name` holds the symbols of a file named by Ensembl ids, and
names the genes by it in one press. An empty view offers the coordinates the
data stores as a table ("Show coords"), which no view turns on by itself.
Numbers below a million are written out, a color bar's ends too (79,500).

A figure of a view is on white from the start; Background: Match viewer takes
what is behind the cells on screen, its grid or floor with it, as does
`cellucid_figure_export_set(viewer, background = "viewer")`.
A figure draws every cell the view shows, whatever the level of detail.
A figure can be given a height as well as a width, titles its axes by the
embedding's components, in the coordinates the object holds, and draws the connectivity edges, the volumetric smoke and, in a
vector figure, the near cells of a 3-D view over the far ones as on screen. A dot
plot takes a second field, Split by: each cell type once for each condition, the rows of
Seurat's `DotPlot(split.by = )`. State › Session has Save… and Open… in place of Share… and Load…, a
save waits for a gene still loading and holds the work as it was when it began,
and opening or moving panels is no longer a step of the history. A session
opened on other data says so on its card and names the dataset it was saved on,
and a session file cut short is refused before another dataset opens. What the app
chose by itself (the point size, level of detail) is chosen again where a
session is opened. Once this browser has kept its files, www.cellucid.com opens
without a connection, with the files on this computer. What a file holds and
Cellucid leaves out is counted in the Dataset box, with each part and why behind
the (i); `cellucid_dataset_summary()` returns the list (`not_read`). A notification stays
while you read it and stands beside an open dialog, and a viewer's tab opened
again after its session stopped says that R no longer knows this viewer and how
to open it again. In Community annotation the first Publish from GitHub sync
goes through for a person with an empty profile, and a half-written suggestion or
edit is kept. See the documentation and the cellucid-python changelog for the details.

# cellucid 0.9.8

Version 0.9.8 is the CRAN resubmission release: CRAN archived 0.9.7 because
its check created `~/.cache/cellucid`. 0.9.8's check, examples and tests
write nothing outside R's temporary directory; a person's own use writes the
web app's cache to `tools::R_user_dir("cellucid", "cache")` the first time a
viewer starts, and a link file once they connect an agent app.

It is a patch release on 0.9.7 and stays in step with the Python package of
the same version. Stores written by `cellucid_prepare()` and sessions saved
(format 4) with 0.9.7 are read as before. The viewer protocol is still schema
5: use this release with the web app of this release.

## Highlights

- A viewer publishes itself to local agents only once `cellucid_mcp()` (or
  Python's `cellucid mcp`) has started on this computer: until then it
  writes no link file.
- The viewer computes: from raw counts to clusters, trajectories, gene scores,
  doublets, quality checks, a comparison of conditions and mapping onto a
  reference, in the browser. `cellucid_compute_<method>()` asks it from R.
- `cellucid_apply_session()` writes what was computed onto a Seurat object or
  a SingleCellExperiment, where R keeps that kind of data. Saved with
  `saveRDS()`, the object opens in the web app with every result in its place.
- A column renamed in the viewer is renamed in scanpy's records too, and an
  object no longer grows with each session applied to it.
- An object with no reduction can be viewed, served and written.
- An object anndataR made from an AnnData can be viewed, written and given a
  session.

## The R package

- **Agent access is turned on by starting `cellucid_mcp()`, and nothing is
  written before it.** A viewer with a server (`cellucid_view()` outside a
  notebook, `cellucid_serve()`) made the agents folder and wrote its record
  for local agents there whenever it started (`~/.cache/cellucid/agents` on
  Linux, `~/Library/Caches/cellucid/agents` on macOS). `cellucid_view()`'s
  example and the "Viewing data from R" vignette start such a viewer, so
  `R CMD check` created `~/.cache/cellucid`, against the CRAN Repository
  Policy, and CRAN archived 0.9.7. Now `cellucid_mcp()` makes the folder when
  it starts, as cellucid-python's `cellucid mcp` does, and that turns agent
  access on; a viewer publishes only into a folder that exists and never
  makes it. A viewer opened before the server first ran is reached once it is
  opened again (the agent is told so), and deleting the folder turns access
  off. Where the folder is, the record and the endpoint are unchanged.
  `CELLUCID_AGENTS=off` is removed: nothing is published unless the person
  turned access on. `tests/testthat/test-user-filespace.R` runs every
  example (`\donttest` included), the vignettes' code and a viewer in an R
  whose home folder is empty, and fails on anything written there.
- **`cellucid_prepare()`, `cellucid_view()` and `cellucid_serve()` take an
  object with no embedding** (a Seurat object with no reduction, a
  SingleCellExperiment or SummarizedExperiment with no `reducedDim`, of one
  assay or several): it is written or served with an empty `obsm`, and the
  viewer opens it with nothing drawn and computes an embedding on request.
  `embeddings` is no longer required without `data`; the cells come from the
  first of `embeddings`, `obs`, `gene_expression` and `data`, and a refusal
  names the two that disagree ("obs has 2 rows, but embedding 'X_umap' has
  3."). `latent_key` and `embedding_defaults` are refused when there is no
  embedding.
- The viewer's `ready` event may carry `dimensions = NULL`; the data mapping
  accepts a mapping that enables no embedding and reports it
  (`.data_mapping_report()`: `no_embedding`), its refusals being
  `no_default` and `default_not_enabled` (shared fixture version 10).
- **Sessions bound by the cells' names.** A session saved on a dataset with
  no stored embedding (its cell-order digest over the obs names) is read, and
  `cellucid_apply_session()` checks it against `colnames()` of the object, as
  the web app and cellucid-python check them.
- **`cellucid_stale()` and the `stale` column of `cellucid_steps()` give what
  the web app's history read when it wrote the session** (each input compared
  by the part of its value the step read): a rename no longer makes a result
  out of date in R while the app shows it up to date. Each entry is
  `list(step, cause, inputs, reasons)` (`inputs` formerly `domains`; it can
  name `"history"`, the branch a kept view shows); `session$stale` holds the
  file's `StaleStep` records. The package's own whole-value comparison is
  removed. `cellucid_read_session()` checks the stale steps against the
  trackers; a file in which no step is stale names none.
- **An object no longer grows with each apply.** The report
  `cellucid_apply_session()` leaves on the object
  (`attr(, "cellucid_apply_report")`) keeps the plan's rows, whether it wrote
  and its record, not the object and session the plan was made on. Each report
  held the object before it, with that object's own report: a 263 KB object
  weighed 125 MB after six applies. After seventeen it now weighs 1.8 MB, and
  one more apply of the same step adds nothing. `cellucid_apply_plan()` refuses a report's
  plan and says to make one with `dry_run = TRUE`.
- **scanpy's records follow a column `cellucid_apply_session()` renames**, the
  object's own among them: a Marker genes record's `params$groupby`, a
  dendrogram's `groupby` and its name `dendrogram_<column>`, PAGA's `groups`
  and `<column>_sizes`, an embedding density's `covariate` and the doublet
  scores' `batched_by`. A Marker genes result grouped by a column an earlier
  apply renamed names the column as the object holds it. A record of any other
  structure is left as it is.
- **`cellucid_apply_session()` names a category by its label, as the viewer
  shows it**: a session's `"2"` renames a factor level `2`, its `"true"` a
  logical column's `TRUE`, and a recolor of the number 2 colors the level `"2"`.
- **An object anndataR made from an AnnData is read** by
  `cellucid_apply_session()`, `cellucid_prepare()` and `cellucid_view()`, which
  refused it: a `LinearEmbeddingMatrix` reduced dimension (`obsm['X_pca']` with
  `varm['PCs']`) as its sample factors, its feature loadings as the loadings,
  and the records an AnnData keeps as JSON text in `uns['cellucid']` as the
  lists they say.
- **`cellucid_prepare()` keeps scanpy's record of the neighbor graph it
  writes**, as `prepare()` does in Python, so scanpy's `tl.umap`, `tl.diffmap`
  and `Neighbors` read the graph of a store written in R. It is the record a
  SingleCellExperiment holds in `metadata(x)` or a Seurat object in `misc`,
  under `neighbors` or the name whose `connectivities_key` names the graph
  written, its `params` as the object holds them. The new `neighbors` argument
  gives the record of a `connectivities` given. With no record, none is
  written. (`tl.umap` also needs the record to name its `method`, as scanpy's
  own does.)
- **A modality's own cell columns are written as that modality's.**
  `cellucid_prepare()`, `cellucid_view()` and `cellucid_serve()` of an object
  of several modalities write a column `<key>_<modality>` (as
  `cellucid_apply_session()` names a modality's result) as `obs['<key>']` of
  that modality; Seurat's `nCount_<assay>` and `nFeature_<assay>` stay the
  cells'.
- Tests: `test-anndata-round-trip.R` runs this package's cases of the
  round-trip table the three repositories share: sessions applied to a
  SingleCellExperiment and a Seurat object, with Seurat's own calls on the
  result, and prepared stores read back by anndataR. Suggests gains anndataR,
  rhdf5, Seurat, ggplot2 and reticulate for it.
- **The viewer computes the Prepare methods**:
  `cellucid_compute_qc_metrics()`, `cellucid_compute_qc_flags()`,
  `cellucid_compute_normalize_total()` (size factors),
  `cellucid_compute_highly_variable_genes()` (five flavors, binomial deviance
  by default) and `cellucid_compute_pca()` (generated).
  `cellucid_compute_remove()` and `cellucid_compute_result()` accept a result
  named by a modality's element or by raw's gene axis;
  `cellucid_compute_result()` takes `top` and `component`. The help of every
  `cellucid_compute_*()` function's `key_added` says how a method with fixed
  keys takes a name.
- **The viewer computes a trajectory**: `cellucid_compute_diffmap()`,
  `cellucid_compute_palantir_diffmap()`, `cellucid_compute_dpt()`,
  `cellucid_compute_paga()`, `cellucid_compute_palantir()` and
  `cellucid_compute_gene_trends()` (generated from the action catalog), and
  `cellucid_compute_umap()` gains `init_pos` (`"pca"`, `"spectral"`,
  `"paga"`) and `init_paga`. A root is `list(field =, category =)`, with
  `cell` beside them for one cell: a 1-based position or a cell name, sent as
  the cell's original position; the help says so. Terminal states are
  `list(field =, categories =)`.
- **`cellucid_apply_session()` writes the embeddings**: t-SNE as scater's
  reducedDim `TSNE` (Seurat's reduction `tsne`), ForceAtlas2 as
  `draw_graph_fa` and `draw_graph_fa_3d` (no scater name: the key without
  `X_`), each density a `colData` / `meta.data` column, their records in
  `metadata` / `misc`; a record's `None` (a density's `covariate` over every
  cell) is kept as `NULL`. The golden history's "Embeddings" branch is applied
  to a SingleCellExperiment and a Seurat object.
- **The viewer computes the other embeddings**: `cellucid_compute_tsne()`,
  `cellucid_compute_draw_graph()` (ForceAtlas2, in 2 or 3 dimensions) and
  `cellucid_compute_embedding_density()` (generated from the action
  catalog). t-SNE computes its own neighbors first (`tsne_neighbors`) and
  reads them again while only its layout's options change.
- **`cellucid_apply_session()` writes every Trajectory result**: a diffusion
  map and Palantir's eigenvectors and multiscale space as reductions (a
  SingleCellExperiment's `X_diffmap` is scater's `DiffusionMap`), Palantir's
  fate probabilities as a reduction whose columns keep the terminal states'
  names (`colnames` of the reducedDim, a Seurat reduction's `misc$columns`),
  gene trends as a matrix column of `rowData` (Seurat: `misc`), eigenvalues
  with their eigenvectors, the root cell as scanpy's `iroot` (its row from 0;
  in R the root is `colnames(x)[metadata(x)$iroot + 1]`), Palantir's
  waypoints as cell names, and a PAGA graph and its groups' sizes, the
  graph's matrices as `dgRMatrix` (an array of one value inside a record keeps
  its dimension, `array(x, 1)`). A PAGA graph and its sizes are written only
  where their grouping column, as the apply leaves the object, has the
  categories they were computed by (a category the session renamed counts as
  itself, also on an object an earlier apply of the same session relabeled);
  otherwise the row says why. `inst/computed_structures.json` is schema 4: a
  structure says the form it takes in its slot (a data frame, one cell,
  cells), whether it follows a grouping, and where a Seurat, SingleCellExperiment
  or SummarizedExperiment object keeps it; this version reads schema 4 only.
  The history model's computed element `literals` name a data frame, one
  cell and cells.
- **A reduction is read back under its own key.** A reduction the apply wrote
  under a key without `X_` (`DM_EigenVectors`) is read back under that key by
  `cellucid_view()`, `cellucid_prepare()` and the apply itself (the object's
  own record says which), and a reducedDim or reduction whose columns carry a
  table's names is read as an `obsm` data frame. `cellucid_prepare()` and
  `cellucid_view()` write an embedding given as a numeric data frame whose
  column names are a table's (not `PC1`…, `UMAP_1`…) as an `obsm` data frame
  of those columns, each a field of the cells; such a table is never the
  embedding a file opens on nor its latent space. A data frame with columns
  `x` and `y` given as an embedding is therefore now a table.
  `cellucid_prepare()` refuses an embedding table whose column names no store
  can hold (`a/b`, `_index`, a Zarr metadata name, two names that differ only
  in letter case) before anything is written.
- **A column of an `obsm` element is a field** (`X_pca[3]`, counted from 0,
  or `palantir_fate_probabilities[Beta]`), by the name rule the web app and
  cellucid-python share (the cases of `obsm_column_fields.json`, a test
  fixture each repository holds): a session's field that is one is held by
  an object that has that column of that reduction; one of an element the
  session computed is the session's own; a copy of one is read from the
  reduction.
- **`cellucid_compute_options(viewer, method = ...)`** lists every option of a
  Compute method (its default, the values it takes, its help, whether the
  agents' tool lists it). `cellucid_compute_palantir_diffmap()`'s `n_eigs` is
  said as Palantir's count, `n_eigs - 1` columns a connected part.
- The guide's "Compute in the viewer" names the rule
  `cellucid_compute_<method>()` and points to the generated method reference,
  which lists every method.
- **Fixed: `cellucid_restore_original_order()` left a cell the object names
  by its row pointing at another cell.** It moves `iroot`, and each `uns.cell`
  element its `cellucid$computed` record names (also as the JSON text an
  importer carries), with the cells.
- **Fixed: a copy of any continuous column of the cells but the first
  refused the apply.** A copy is found by its name alone (its `sourceIndex` is
  not compared with its position in the cell metadata).
- A copy of a field is written as the viewer holds it: an integer column
  exactly, every other number and a gene rounded to float32.
- **An R object a session was applied to, saved with `saveRDS()`, opens in the
  browser with every result where the session showed it**: the web app reads
  `misc` / `metadata(x)`, loadings and gene tables back from where the apply
  wrote them.
- **`cellucid_expression_transform_set()` gains `target`** (`"fixed"` or
  `"median"`). `cellucid_apply_session()` and `cellucid_history_applied()`
  read and record the step's expression target (`list(rule, sum, cells)`)
  beside `normalize` and `log1p`; a session's expression value without it is
  refused.
- **`cellucid_apply_session()` writes every result Compute's Prepare makes**,
  reading the shared structure table (each element written by the
  form and axis of its slot): QC metrics and flags as cell columns (numbers as
  doubles, whole numbers as integers, flags as logicals, `NA` outside the
  cells they were computed on), QC's per-gene numbers and a gene selection as
  columns of the feature metadata (a Seurat assay's, `rowData` of the
  experiment or of an altExp), PCA as the reduction `pca` of a Seurat object
  (with its `feature.loadings` and `stdev`) or the `reducedDim` `PCA` of a
  SingleCellExperiment (with its `rotation` and `percentVar`), and each record
  (`hvg`, `pca`, `outlier_thresholds`) in `misc` / `metadata()`; PCA's record
  holds each selected gene's `mean` and `std` (`NaN` outside the selection),
  as the web app writes them. A gene
  selection is also the assay's `VariableFeatures()` when the assay has none
  of its own.
- **A SingleCellExperiment's reduced dimensions are written under scater's
  names**: `X_umap` is `UMAP` (it was `umap`), `X_pca` `PCA`, `X_tsne` `TSNE`.
- **`cellucid_prepare(data = )` and `cellucid_view()` read scater's reducedDims
  `PCA`, `UMAP` and `TSNE` as `X_pca`, `X_umap` and `X_tsne`**, the names
  `cellucid_apply_session()` writes them under, so an object a session was
  applied to shows the session's keys again (they were `X_PCA`, `X_UMAP`). Of
  two reducedDims read as one key (a `umap` beside `UMAP`), the first is read
  and the other named. The table is `inst/reduced_dim_names.json`, the web
  app's, which the browser's `.rds` reader follows too.
- The scanpy names of a Marker genes result's test and correction are read
  from `inst/rank_genes_groups_names.json`, the web app's table, instead of a
  copy written here.
- **`cellucid_apply_session()` places a gene set's column on the gene axis of
  the step's data mapping**, not the one the session was saved with. A step
  that reads the raw matrix's genes (an AnnData's `raw.var`) keeps its sets in
  the record and warns that an R object has no raw matrix, as its computed
  `raw.var` elements are not applied.
- The methods text and pseudocode `cellucid_methods()` and
  `cellucid_pseudocode()` write from a session cite each computation's own
  references, apart by semicolons, and name the median an Expression values
  step froze (the session's step sentences, made by the web app).
- `cellucid_compute_price()`'s answer holds `passed_over`: stored latent spaces
  of no recognized name the run could read instead of computing PCA.
- `cellucid_compute_price()` answers what most runs take (`ms`) apart from the
  most this one can (`most_ms`, with why in `most_why`), for gene programs and
  mapping onto a reference; the line before Run in the viewer says the first.
- **Several modalities.** A session of a dataset with several modalities
  applies to a Seurat object of several assays and to a SingleCellExperiment
  with altExps: a modality's gene columns go to its assay or altExp, its cell
  columns are `<key>_<modality>` in the one cell frame, and its reduction is
  that assay's. An element of a modality the object lacks, or of a raw
  matrix's genes, is not applied and its row says why.
- **Marker genes results** of the applied step are written as scanpy keeps
  one, `rank_genes_groups` (then `rank_genes_groups_2`, …) in `misc` /
  `metadata()`: `params`, data frames of `names`, `scores`,
  `logfoldchanges`, `pvals` and `pvals_adj` (one column a tested group), and
  `pts` / `pts_rest`. It is recorded in `cellucid$analyses`; applying again
  leaves it unchanged, and `overwrite = TRUE` replaces one an earlier apply
  wrote.
- A computed element whose key the object holds in another letter case is
  never written over; PCA's loadings and record are not applied when its
  scores are not.
- The agents' tool list (`cellucid mcp`) has the five Prepare methods, and its
  instructions say that a dataset with no embedding opens and how
  `compute_umap` makes one.
- The shared golden history the package is tested against
  (`tests/testthat/fixtures/history_golden/`) holds a Prepare branch, real
  Marker genes results and a MuData golden on two modalities; it also holds a
  reference mapping (`compute.ingest`) and PCA's record with its means, and
  stores its analyses as the web app exports them.

- **`cellucid_apply_session()` writes what Compute made in the viewer.** A
  session names the results of the computations its dataset was shown with
  (neighbors, UMAP, Leiden clusters) and carries their values when it was
  saved with them (Share: Results, and Intermediates for a neighbor graph).
  Each element the file carries is one row of the plan (`kind` `"computed"`,
  named `slot/key`) and is written where `cellucid_view()` reads that kind
  of data from: a clustering as a factor column, an embedding `X_<name>` as
  a Seurat reduction or a `reducedDim`, a graph as a Seurat `Graph` or a
  `colPair`, a record (`neighbors`, `umap`, `leiden`) in `misc` or
  `metadata(x)`. A cell outside the cells a result was computed on is `NA`
  in a column, a row of `NaN` in an embedding, and has no edge. Elements are
  written by structure from one table shared with the web app and
  cellucid-python (`inst/computed_structures.json`), never by method, and no
  method is computed in R: a result the file holds as its recipe only is
  `"not-applied"`, with how to get its values. An embedding or a graph
  `cellucid_push_embedding()` or `cellucid_push_graph()` gave the viewer is
  always in the session with its values and is written the same way. A key
  the object holds that Cellucid did not write is never replaced. A computed column renamed or
  relabeled in the session is, on the object. `cellucid_computed_applied()`
  lists the results an object holds (`cellucid$computed`), each with its
  recipe. `cellucid_read_session()` gives the carried values as
  `session$computed`, and its `scope` the new `intermediates`.
- A session's data mapping, or a column its state uses, that the session's
  own computed results present is no longer asked of the object: the apply
  writes it.
- `cellucid_methods()` follows a computation's step with what to cite for it
  in square brackets, and `cellucid_pseudocode()` with a `# Cite:` line, as
  the web app's exports do.

- **`cellucid_push_embedding()` and `cellucid_push_graph()` send an embedding
  or a neighbor graph to an open viewer**, beside `cellucid_push()` for a
  column: a matrix of 2 or 3 coordinates a cell (rows in order, or named by
  cell), and a symmetric sparse or dense matrix over every cell. The viewer
  keeps each as it keeps one it computed itself (listed in the data mapping,
  shown in a view or drawn as edges, one step of the history); pushing a key
  again replaces it, and a key the dataset's file stores, or one the viewer
  computed, is refused. They are the viewer's `embedding.push` and
  `graph.push` actions (`cellucid_embedding_push()`,
  `cellucid_graph_push()`), as cellucid-python's `viewer.push_embedding()`
  and `viewer.push_graph()` are.
- **Compute from R.** `cellucid_compute_neighbors()`,
  `cellucid_compute_umap()` and `cellucid_compute_leiden()` have the viewer
  compute a neighbor graph, a UMAP and Leiden clusters in the browser (the
  web app's `compute.*` actions, with scanpy's parameter names; nothing is
  computed in R), with `cellucid_compute_price()`, `cellucid_compute_list()`,
  `cellucid_compute_result()`, `cellucid_compute_remove()` and
  `cellucid_compute_cancel()`. Their help pages say what the four parameters
  every method has do (`cells`, `key_added`, `if_exists`, `show`) and what
  each of a method's own options does; `cellucid_compute_umap()` takes
  `alpha`.
- `cellucid_stored_list()` names the hosts whose requests the viewer spaces
  apart (`request_spacing`: each host, the spacing and when it was kept), and
  `cellucid_stored_remove(viewer, request_spacing = "zenodo.org")` forgets
  one host's.
- The viewer's server sends the cross-origin isolation headers with the web
  app it serves. Every answer to a path of the app (the page, every script,
  every other file, a `HEAD`, an error) carries
  `Cross-Origin-Opener-Policy: same-origin`,
  `Cross-Origin-Embedder-Policy: require-corp` and
  `Cross-Origin-Resource-Policy: cross-origin`, all three or none, as a host
  of the app does and as cellucid-python's server does: a viewer in a browser
  tab at a loopback address (`pane = "browser"`) is cross-origin isolated,
  which is what lets a page share memory with its worker threads. The pages
  the build's inventory lists as served without them (the window Google's
  sign-in runs in) carry none, and neither do the data routes
  (`/_cellucid/...`), the viewer channel and the agents' endpoint, which no
  embedder policy checks; CORS stays the one rule for who reads the data.
  `serve_web_ui = FALSE` sends none. The two packages' tests run one shared
  table of requests (`tests/testthat/fixtures/isolation_headers_conformance.json`,
  cellucid-python's byte for byte).
- The web asset inventory (`cellucid-web-assets.json`) is exactly
  `{version, build_id, pages_without_isolation_headers, assets}`: the new
  field is a sorted list of the inventory's own HTML pages, and a listed path
  that is anything else is refused with the inventory, as is an inventory
  without the field. Use this release with the web app of this release.
- In a Jupyter notebook the widget's frame allows `cross-origin-isolated`
  (the front end is cellucid-python's, byte for byte): in a notebook page that
  is itself cross-origin isolated, Chromium and Safari isolate the framed app
  only where its frame allows it. In any other notebook the app in the output
  is not isolated, as before.
- A `HEAD` is answered with its headers alone. httpuv writes whatever body an
  answer holds, so the viewer's server sent the whole body after a `HEAD`'s
  headers (a key of the store, a served file, a page of the app), and a
  client that kept its connection read those bytes as the start of its next
  answer. A `HEAD` now states the length its `GET` would send and sends
  nothing after its headers, and nothing is made or read for it. In a
  notebook, a `HEAD`'s answer states that length as well, as
  cellucid-python's does.
- A plain request for the viewer channel (`GET /_cellucid/ws` without an
  upgrade) is answered `426`, as cellucid-python answers it; it was a `404`.
- A cells x genes `DelayedArray` (`gene_expression =`, or an assay
  transposed with `t()`) is read under its transposition, each block
  transposed in memory, never through DelayedArray's transposed view: on
  R 4.1 and 4.2 (Bioconductor 3.14 to 3.16) with the matrixStats 1.x CRAN
  serves them, a sparse block read through that view stopped
  `cellucid_prepare()` with "Argument 'useNames' must be either TRUE or
  FALSE".
- The viewer token stays out of what is logged or pasted. A printed viewer
  showed its address with the token (`address:`), and a wait that timed out
  said `No viewer is connected: open <the address with its token>`; a printed
  viewer lands in knitted reports and logs, an error in bug reports. Both now
  say the address without the token and name `viewer$viewer_url`, the
  address that opens it (`.public_viewer_url()`, which
  `cellucid_debug_connection()` uses too). The address with it is said only
  where you are told to open it: `cellucid_serve()`'s message,
  `cellucid_view(pane = "none")` (which printed nothing, though its help
  said it prints the address) or a viewer opened outside an interactive
  session, and `cellucid_mcp(open = )` on stderr.
- A Zarr store whose declared id or name cannot be read (a damaged chunk)
  is refused with that sentence ("… Write the store again, or give
  dataset_id = yourself."), unless the caller names that field:
  `cellucid_serve()` and `cellucid_view()` no longer need from the store a
  field given as `dataset_id =` or `dataset_name =`, as cellucid-python.

- A viewer names what opened it to the web app (`_cellucid/info`'s
  `runtime`, and the agents folder's record): `cellucid_view()` and
  `cellucid_serve()` say `r`, `cellucid_mcp(open = )` says `r-mcp` (it said
  `r`), so the viewer's sentences name "the R session" or "the agent app's
  cellucid_mcp() server" ("… which opened this viewer, stopped (its server
  no longer answers). … Restart the cellucid_mcp() server in the agent
  app."), not "the notebook or R session". The shared viewer protocol file
  lists every runtime with its label and language.
- `cellucid_field_summary()` takes `within`: summarize over the cells of some
  categories of another field, or in a range of a continuous field or gene,
  without filtering the viewer.
- `cellucid_history_summary()` returns the notes on the tracker, each branch,
  group and turn in full (each with its id, text, author and time), not their
  counts; a turn's former `summary` is the first of its `notes`. A received
  session's branch notes were otherwise unreadable to an agent or a script.
- `cellucid_field_restore()` and `cellucid_field_purge()` take `which`: when
  two deleted fields have one name, which of them, in the order the web app's
  **Deleted fields** lists them (named by the name alone, the request was
  refused with no way to name either).
- The identity a Zarr store declares (`uns/cellucid` id and name) is read
  checking every count and length its vlen-utf8 chunk states against the
  bytes it holds: four bytes stating 2^31 - 1 strings allocated a
  character vector that long before anything was read. Such a chunk is
  refused as a damaged store.
- A viewer stopped with `cellucid_stop()` says **Viewer stopped** on its
  frozen last view (the web app of this release), as one whose R session went
  away does; it froze without a word.
- Offline, the cached web app is served as before, now saying so also when
  `quiet`, and the error when nothing can be served names what is missing
  ("no copy of it is cached in …" or "the copy cached in … does not check
  out (…)") and how to get the app, in the words cellucid-python now uses too.
- A new build of the web app is staged from the files the cache already holds
  unchanged, and the others are downloaded six at once (one at a time, the
  1,209 files of a build took minutes); the build the cache holds is used as
  before, as cellucid-python now does too.
- `cellucid_prepare()` refuses a `bit64::integer64` column saying to write
  identifiers `as.character()` (the viewer reads integers past 2^53 as
  text) or counts within 2^53 `as.numeric()`, and refuses an element name
  longer than 255 bytes in UTF-8, the longest file name every platform takes.
- `cellucid_apply_session()` takes a logical column's categories as `false`
  and `true`, as the viewer shows them: a label renamed in the viewer is
  written (the column becomes text) instead of "holds numbers, not
  categories".
- The embeddings a store opens with treat every width alike, as the web app
  and cellucid-python now do (shared conformance fixture, version 9): the
  default rule names the UMAP's width and every other width takes its
  best-ranked array, so `X_umap` beside `X_umap_3d` names both 2D and 3D
  (`.resolve_embedding_slots`, checked against every `embeddingSlots` case).
- The default neighbor graph rule takes a MuData modality's own graph
  (`'<modality>:connectivities'` of the modality a dataset opens with) after
  the dataset's `connectivities`, as the web app and cellucid-python now do
  (shared data-mapping conformance fixture, version 8): a MuData whose graph
  is in a modality, as scanpy and cellucid-python's `prepare()` write it,
  opens with that graph in the viewer.
- `cellucid_mapping_set()` (the viewer's `mapping.set`) moves the genes groups
  it does not name with a named expression matrix or modality, as the
  viewer's Data mapping panel does: a gene-name or highly-variable column the
  new matrix's var axis has is kept, else that axis's default. A session
  saved on `X` with `highly_variable` restores onto a file that opens on
  `raw.X`.
- `cellucid_freeze()` is removed. `cellucid_stop()` tells an open page to
  freeze before it stops serving it; called on its own, `cellucid_freeze()`
  froze a page R still served, and cellucid-python has no such call.
- `cellucid_prepare(total_counts_over =)` (new) says what the column
  `total_counts` names covers: `"all genes"` (the default) or
  `"source panel"`, every gene of the source's gene panel -- a targeted or
  integration panel, more genes than are stored but not the whole
  transcriptome -- recorded as the `over` of `uns['cellucid']['totalCounts']`
  (the specification's third value) and kept when an object carrying the
  record is prepared again. With several modalities, one value or
  `c(RNA = "source panel")`. cellucid-python's `prepare(total_counts_over=)`
  is the same.
- `cellucid_prepare()` writes a column's colors (`obs_colors =`, or those
  an object holds) only when each category's is hex (`#rrggbb`, `#rgb`,
  `#rrggbbaa`), the forms the viewer reads: a palette holding a named color
  (`"red"`) was written and the viewer opened the column in its own colors.
  Given as `obs_colors =`, it is refused; held by the object, left out with a
  message. cellucid-python's `prepare()` checks the same.
- `cellucid_view()` and `cellucid_serve()` refuse a file Cellucid does not
  open in the web app's words, as cellucid-python does: "<path> is not a file
  Cellucid opens (an .h5ad file, …, an .rds file, … or a .zarr.zip archive)."
  It listed one hand-picked ending per format (`.rds.gz`, `.rdata.gz`, and the
  refused `.h5seurat`).
- `cellucid_view()` and `cellucid_serve()` say why a viewer could not bind
  its address in cellucid-python's sentence, with R's spelling: a `host`
  this machine cannot serve from ("Host 'x' is not an address this machine
  can serve from. Use host = \"127.0.0.1\" ...") and a chosen `port` already
  in use ("Port 9000 is already in use on 127.0.0.1, ..."). A bad host was
  said as a port taken ("Could not serve on not a host:8765 (Failed to
  create server). Choose another port, ...").
- `cellucid_prepare()` and `cellucid_view()` write a dataset's name,
  description, citation text and source name with white space at either end
  removed, as the web app now reads them (it refused a whole file whose
  description ended in a space); identifiers keep the strict rule. The same
  in cellucid-python.
- `cellucid_prepare(data = seurat)` names every layer of an assay it does not
  write: `counts` beside the `data` it writes, and `scale.data`, in a v3
  assay as in a v5 one (`assays$RNA layers not read: c("counts",
  "scale.data")`), as cellucid-python names the layers and `raw` of an
  AnnData. A v3 assay's were left out unsaid, and a v5 assay's `counts`.
- US spelling throughout the package's messages and help ("neighbor graph",
  "normalizes", "catalog", "labeled"), as in the web app and the Python
  package. Names are US too: `cellucid_expression_transform_set(normalize =)`,
  `cellucid_vector_field_summary(neighbors =)` and its result's `neighbors`,
  `center` in `cellucid_camera_framing()`'s groups, and the expression values
  `list(normalize, log1p)` a session and `cellucid_apply_session()`'s record
  hold (a step recorded with `normalise` replays as `normalize`).
- A change the viewer applied without a step of its history now says why.
  The viewer's `action_result` carries `unrecorded` (`"unchanged"`: it was so
  already; `"retracted"`: it put back the step just before it, which was
  taken out; `"off"`: the History settings leave this kind of change out;
  `"paused"`; `"elsewhere"`: another tracker was shown meanwhile;
  `"no-history"`: the dataset's history has not started), kept as
  `request$unrecorded` and printed with the request; `cellucid_action_result()`
  returns the outcome and warns it (class `cellucid_action_not_recorded`), as
  in "cellucid_color_by(): it changed nothing (it was so already), so no step
  was recorded." A read records no step by nature and warns nothing. Before,
  `request$step` was `NULL` with no reason, whether the change happened or
  not (cellucid-python's `ActionRequest.unrecorded`; the shared viewer
  protocol fixture says so).
- `cellucid_dataset_summary()` lists every embedding the viewer's data
  mapping offers, on or off, with its obsm `key`, `columns`, `width`,
  `enabled`, `usable` and `reason`: the names `cellucid_view_embedding_set()`
  and `cellucid_mapping_set()` take (it listed the embeddings shown by name
  and dimension only).
- `cellucid_apply_session()` writes every categorical user field with the
  colors it is shown in, where the object keeps what an AnnData keeps in
  `uns`, under Scanpy's name `<key>_colors` (Seurat `misc`, `metadata(x)` --
  which zellkonverter carries to `uns` -- or a data frame's attribute; one
  `#rrggbb` a level, every level): in the view in focus at the applied step,
  the color the person or an agent gave a level (the session's `colors`
  value), else the color it opens with -- its `palette` (read and checked: a
  field made from highlight pages opens in its pages' colors), else
  Cellucid's own category colors by position (the web app's
  `getCategoryColor`, ported in `R/category-colors.R` and pinned by the
  shared fixture `category_default_colors.json` in the three repositories).
  The plan's colors row stays `not-applied` -- every other color is how the
  data was shown -- and says so when a field's colors went with its column.
  A column's colors follow it in every write of an apply and a pull: a
  column without categories (a highlight group, a continuous field) has none
  (stale colors under its name are removed); a renamed column carries its
  colors; merged levels keep their first level's color (colors that did not
  cover the levels are removed); a text column relabeled loses them; a
  column a viewer pull removes takes them along. `cellucid_pull()` of a
  session file writes a field's colors the same way, under the column name
  it writes. Before, no colors were written but a highlight-page field's
  palette (a grouped or merged field's chosen colors never reached the
  object), and a rename or a merge left colors that described another
  column. cellucid-python and the web app's **Save AnnData with this state…**
  write the same.
- A column of the object (`seurat_clusters`, `cell_type`; a factor) recolored
  in the view in focus is written with the colors it is shown in too, in the
  same place: one `column-colors` row of the apply plan per column, the levels
  recolored, the rest in the colors the column opens with (its own
  `<column>_colors` as the viewer draws them, else Cellucid's), under the
  column's name once the apply's renames are made; `unchanged` when the
  object holds them already; `not-applied`, saying why, for a column that is
  not a factor or one with none of the levels recolored. Before, the colors a
  person gave a dataset column never reached the object. And
  `cellucid_pull()` from a live viewer writes a categorical field's colors:
  each categorical result of the viewer protocol carries the colors the view
  in focus shows it in (`colors`, one `#rrggbb` a category), checked when it
  arrives. Before, a viewer pull wrote no colors. cellucid-python and the web
  app's copy do the same.
- A viewer given another `dataset_id =` than the one its object declares
  (`cellucid_view(object, dataset_id = )`, or a Zarr store's own id) takes
  its own session back: `cellucid_apply_session(object, request)` refused
  it, since the session is saved under the id served and the object declares
  its own. A viewer's request now names the id it served the object under
  for an object declaring the id the viewer's data declared (the viewer
  keeps it, `declared_id`); `cellucid_apply_session()` and `cellucid_pull()`
  of a session file take `dataset_id =` among the arguments
  `cellucid_view()` was given, the id the object was shown under, and the
  refusal says to name it. A session of another dataset is refused as
  before, and the cell count, data mapping and cell order are checked as
  always.
- The object's cellucid record is read by its exact name: `misc$cellucid` and
  `metadata(x)$cellucid` were read with `$`, which matches a partial name, so
  an object holding a `cellucid_highlight__..._colors` entry (as Scanpy writes
  after plotting a highlight column, carried over by zellkonverter) and no
  record was read as if that were its record: every apply and pull of it was
  refused ("The object's cellucid record must be a list"), and
  `cellucid_prepare()` refused it too ("misc$cellucid must be a list ...").
- `cellucid_category_delete()` moves the cells into `"Unassigned"` by default
  (the one spelling of cells without a label, as Create categorical's; it was
  `"unassigned"`).
- `cellucid_pull()` of a field's obs-column CSV keeps the field's categories
  and their order: the web app writes a third row, `categories`, holding each
  categorical column's categories in the field's order as a JSON array of
  strings, and the factor's levels are that list. They came back in the order
  the rows first showed them, so Pancreas `clusters` lost its trajectory
  order and a category no cell held was lost. A label the row does not list,
  a categorical column without a list and a CSV without the row (the two-row
  layout of earlier exports) are refused; export the field again.
- `cellucid_view_rename()` (new, generated from the viewer's `view.rename`)
  names a view or, with `NULL`, takes its name away; it shows beside the
  view's number in the viewer and titles its panel in an all-views figure.
  `cellucid_view_keep(name = ...)` keeps and names a view in one step;
  `cellucid_views_state()` and `cellucid_view_picture()` give each view's
  name (`label`).
- `cellucid_vector_field_summary()` (new, generated from the viewer's
  `vector-field.summary`): where the cells of each category are heading
  along a vector field (RNA velocity) in the embedding a view shows: their
  speed against the average cell, how aligned their arrows are, the mean
  direction, and the categories their arrows lead into.
  `cellucid_view_picture()` takes `source = "screen"` (the view as drawn,
  the vector field's flow included) or `source = "export"` (the whole figure
  as the viewer's Export would write it now, with its Figure export
  settings, nothing written) and `cellucid_annotation_suggestions()`
  takes `pull` (it pulls the repository first when the browser never did).
- `cellucid_annotation_publish(viewer, votes = list(...), suggestions = list(...))`
  (new, generated from the viewer's `annotation.publish`) votes and suggests
  community annotation labels together, published as one commit of the
  person's file and asked of them once (cellucid-python's
  `annotation_publish()`); `cellucid_annotation_vote()` and
  `cellucid_annotation_suggest()` are removed with the viewer's actions.
- `cellucid_history_saved_open()` (new, generated from the viewer's
  `history.saved.open`, an agent's opening of a saved state to continue it):
  the viewer refuses it from R, as `cellucid_dataset_open()`, since a
  notebook's viewer shows the dataset its notebook serves.
- `cellucid_layout_panel_dock_all()` (new, generated from the viewer's
  `layout.panel.dock-all`, the sidebar's new **Dock all** button): docks
  every floating sidebar section back into its place, as one step.
- `cellucid_prepare()` records each cell's total count (its library size)
  when `X` holds counts: `obs['total_counts']`, the sum of each row of `X` as
  written, with `uns['cellucid']['totalCounts']` (`over = "stored genes"`),
  so the web app normalizes a gene from one column instead of reading every
  gene once. `total_counts` names the object's own column computed over every
  gene (`"nCount_RNA"`; several modalities: `c(RNA = "nCount_RNA")`),
  recorded `over = "all genes"` and refused when it is below a cell's stored
  genes' sum or `X` holds no counts; each counts modality of a multimodal
  object gets its own `mod/<name>/obs/total_counts`. The same as
  cellucid-python's `prepare(total_counts=)`, byte for byte.
- `cellucid_prepare()`, `cellucid_view()` and `cellucid_serve()` of an object
  keep Scanpy's colors of the columns they write: each categorical `obs`
  column's colors the object holds (`misc[["<column>_colors"]]` of a Seurat
  object, `metadata(x)[["<column>_colors"]]`, where zellkonverter keeps
  `uns`, and where `cellucid_apply_session()` writes them) are written as
  `uns['<column>_colors']`, so the viewer opens the column in them instead of
  Cellucid's colors. `obs_colors` (new) gives or replaces them
  (`list(cell_type = c("#1f77b4", ...))`; `list()` writes none). Colors that
  cannot color the written column (not text, fewer than its categories, a
  column not written as a categorical) are left out with a message, or
  refused when given. Before, every column's colors were dropped. The same
  rule as cellucid-python's `prepare(obs_colors=)`; the Cellucid-ready
  AnnData specification states it.
- `cellucid_apply_session()` records the expression values the genes were
  shown in at the step applied: each record of `cellucid$history_applied`
  (`cellucid_history_applied()`) has `expression`, `list(normalize, log1p)`
  as the step's **Expression values** held it (`NULL` for a session without
  them), so a notebook knows what the person looked at. Recorded, never
  applied: the object's expression values stay as stored. The same field as
  cellucid-python's `apply_cellucid_session_to_anndata()` and the web app's
  **Save AnnData with this state…** (history model, shared golden
  provenance).
- One spelling, as in the web app: the help and messages say color, colored,
  coloring (they said "colour" in places), and so do the generated functions'
  titles and the step names a saved history holds.
- US spelling everywhere else too: DESCRIPTION, the help, the vignettes and
  the messages said `neighbour graph`, `catalogue`, `labelled` and `centre`
  in places; now "neighbor", "catalog", "labeled", "center".
- A refusal the viewer answers when the person stops a dataset's or a saved
  state's loading has the code `canceled` (it was `cancelled`), as the web app
  spells it; `history.branch.cancel` still answers `cancelled`.
- The methods paragraph writes a share of the cells as the web app's
  `formatShare` does: whole from 10% (never 100% short of every cell), two
  significant figures below ("5.5%", where it said "6%"; "99%" for 19,999 of
  20,000 cells, where it said "100%").
- The action catalog shipped with the package (`inst/action_catalog.json`)
  is the web app's of this release: an action may declare what it captures
  (`captures`), so a camera path keyframe is never marked stale when the
  camera moves on.
- `cellucid_figure_export_get()` reads the viewer's Figure export settings,
  by the names `cellucid_figure_export_set()` takes.
- `cellucid_figure_export_set(frame = "cells")` frames every cell the figure
  draws, as the viewer's **Fit the cells** does, so a plot takes the cells'
  shape instead of a narrow pane's; `svg_strategy` is never `NULL` (an SVG is
  full vector until another strategy is chosen), as the viewer's
  `figure-export.set` version 2.
- `cellucid_figure_export_set()` sizes the figure as it is printed, as the
  viewer's `figure-export.set` version 3: `width` is the figure's width in
  millimetres (or `size_preset = "single-column"`, `"one-and-half-column"`,
  `"double-column"`), which the figure fills at its own height, and
  `font_sizes` are points; `height` is gone. "180 mm wide" is `width = 180`.
- `cellucid_highlight_category()` takes `categories`, one or more labels of
  one field (was `category`, one): each becomes a group of the page in one
  step of the viewer's history, one undo for all of them, as the viewer's
  action `highlight.category` version 2 does.
- `cellucid_highlight_cells()` without `label` makes a group named
  "Highlight" (the viewer's list shows its cell count), not "Highlight (N
  cells)"; its help page and the `cellucid_mcp()` tool say so.
- `cellucid_analysis_export()` writes an analysis's result table as the
  viewer's expanded view's CSV button does (marker genes, with `all = TRUE`,
  every gene of every group); `cellucid_category_merge()` takes `label`, the
  merged category's name (giving the `into` category's own name keeps it).
- `cellucid_camera_framing()` says where cells sit in a view and gives
  cameras framing the whole view, each category of a field and the
  categories named together, from an azimuth and elevation;
  `cellucid_camera_path_play()`, `cellucid_camera_path_stop()` and
  `cellucid_camera_path_get()` play, stop and read the viewer's camera path.
- `cellucid_field_group()` makes a new categorical field of groups of a
  field's categories in one step (`groups`: a list of `list(label =,
  categories =)`; `rest`, `name`); `cellucid_dataset_open()` takes `count` or
  `fraction` (and `method`, `seed`, `field`, `allocation`, `embedding`) to
  open a subsample at once, and `cellucid_cells_open()` takes `fraction`
  beside `count`.
- `cellucid_camera_path_keyframe_add()` takes `hold` and
  `cellucid_camera_path_hold_set()` sets a keyframe's hold (or every
  keyframe's): the seconds the camera rests there before moving on.
- `cellucid_camera_path_stop()` stops a path `cellucid_camera_path_play()` is
  still playing, at once (it waited for the path to end and was then
  refused), and returns `stopped`; `FALSE` when nothing played. It and
  `cellucid_analysis_cancel()` are documented as stopping work under way
  (the catalog's new effect `control`).
- A camera path that `cellucid_camera_path_play()` (or an agent) is playing
  when the person stops the turn, or the call is canceled, stays where the
  film stopped, as `cellucid_camera_path_stop()` leaves it, and the play's
  step holds that camera; any other change stopped is still rolled back.
- `cellucid_camera_path_playback_set()` takes `captions`: a playing camera
  path shows each named keyframe's label as a caption over the plot (on by
  default); `cellucid_camera_path_get()` reads it.
- A looping camera path that `cellucid_camera_path_play()` started belongs
  to the turn that started it: the person's Stop of that turn stops it where
  the camera is. A stopped path's playback bar shows where the film stopped.
- A parameter the viewer refuses for its form says the form ("must be a
  name with no space at its start or end", "must be a view name such as
  \"View 2\"", "must be like \"s3\""), in the error a call raises, instead of
  "does not have the expected form".
- `cellucid_view(path, ...)` and `cellucid_serve(path, ...)` take
  `knn_key` (the `obsp` graph drawn) and `expression_source` (`"X"`,
  `"raw"` or `"layer:<name>"`, the matrix genes are read from), the launch
  defaults cellucid-python's `serve_anndata()` states for a file; R refused
  both.
- `cellucid_wait_event(viewer, event, timeout, predicate)` returns the next
  event of a kind, as Python's `viewer.wait_for_event()`.
- `cellucid_on()` takes `"message"`, every event before its own handlers with
  its kind as `event` (Python's `on_message`), and refuses an event the viewer
  never sends with the list of those it does, the names Python's hooks take
  (pinned to the shared protocol fixture); it partially matched (`"sel"`
  was `"selection"`) and refused with R's generic words.
- `cellucid_debug_connection()` reports `viewer_url` without the viewer
  token (the report is what you paste when asking for help; the page's own
  debug snapshot left it out already); `viewer$viewer_url` is the address to
  open. Python's `debug_connection()` does the same.
- `cellucid_mcp()` advertises `tools.listChanged: false` and never sends
  `notifications/tools/list_changed`: the agent's tool list is the same
  whatever the person's settings (the viewer tells the agent those after its
  tool results), so changing a setting or reloading the page no longer
  makes the agent app rewrite its cached prompt and drop the agent's earlier
  reasoning (a permission change made the next turn cost about 4× its cached
  price on Opus 5.5). The viewer channel's `agent_tools_changed` event is
  gone, as in cellucid-python.
- The agents folder's owner is checked by user id, as cellucid-python checks
  it: a user with no name (a container's or a cluster job's uid without a
  passwd entry) had its own folder refused as "another user owns it", so no
  viewer was published and `cellucid_mcp()` found none.
- A session file holding a value nested more deeply than R's stacks follow is
  refused with "This session file holds a value nested more deeply than this
  package reads …" (R 4.4 and later; cellucid-python says the same), not R's
  "evaluation nested too deeply" error.
- The tests compare each file this package shares with the web app (the
  action catalog, the MCP tools, the history model, the input formats, the
  viewer protocol, the conformance fixtures, the category
  colors, the golden history, the round-trip fixtures) with the web
  repository's file, and each file it shares with cellucid-python alone (the
  notebook widget's front end, `local_agents.json`, the transition-drift
  fixture, the MuData cross-writer harness) with cellucid-python's, byte for
  byte, through one helper (`expect_shared_file()`). Where a sibling is not
  checked out (an installed package, a CRAN check) the comparison is skipped
  and says why; CI fetches both siblings at `main` and sets
  `CELLUCID_REQUIRE_SIBLINGS=1`, which makes a missing one a failure. A
  difference names the one command that makes every copy agree
  (`node scripts/sync-shared-files.mjs` in the web repository).
- `cellucid_action_result()` of `cellucid_push_embedding()` and
  `cellucid_push_graph()` holds the landing's `notes`, and whether it was
  `shown`: asked with `cellucid_embedding_push(..., show = TRUE)`, or an
  embedding the view took because it showed none.
- `cellucid_compute_remove()` can change the PAGA overlay's result in its
  step, and `cellucid_mapping_set()` the vector field's choice and switch
  (when the mapping takes the field away).
- **The viewer's clustering, scores and doublets.**
  `cellucid_compute_leiden()` takes `restrict_to = list(field = ...,
  categories = c(...))` (sub-clustering, as scanpy's
  `tl.leiden(restrict_to=...)`, written as `leiden_R`) and `resolutions`
  (several resolutions in one step, one result each, `leiden_r<resolution>`,
  its answer a `rungs` list). `cellucid_compute_dendrogram()`,
  `cellucid_compute_score_genes()`, `cellucid_compute_score_genes_cell_cycle()`,
  `cellucid_compute_scrublet()`, `cellucid_compute_layout_quality()`,
  `cellucid_compute_label_purity()`, `cellucid_compute_label_propagation()`,
  `cellucid_compute_label_agreement()`, `cellucid_compute_batch_mixing()` and
  `cellucid_compute_condition_enrichment()` are generated from the action
  catalog. A method's labeling or embedding argument takes `FALSE` where the
  method offers an explicit "none" (doublets' `batch_key = FALSE`: one sample;
  layout quality's `basis2 = FALSE`; condition enrichment's
  `sample_key = FALSE`), beside a field's name and `NULL`; condition
  enrichment's `condition` is `list(field = ..., categories = c(reference,
  test))`. `cellucid_compute_result()` takes `by`, a categorical field: each
  column of the cells a result wrote, by that field's categories; it answers
  `reference`, `reference_line` and `differs_from_reference` in place of
  `scanpy` and `differs_from_scanpy`.
- **`cellucid_compute_ingest()`** (reference mapping: `reference =` names the
  dataset as `cellucid_dataset_open()` does, a sample, a dataset of My
  datasets or a link; `labels`, `embedding`, `reference_pcs`, `center`,
  `weigh`, `reference_cells`, …), **`cellucid_compute_make(viewer, result)`**
  (a result's values made again from its recipe) and
  **`cellucid_analysis_picture()`** (a PNG of an analysis's plot or of a
  computed result's diagnostic, `result`, `diagnostic`, `pick`; 800 x 600 by
  default) are generated from the action catalog;
  `cellucid_analysis_export()` takes `format = "csv"`, `"png"` or `"svg"` and a
  computed result's diagnostic (`result`, `diagnostic`, `pick`), and
  `cellucid_analysis_open(analysis = "reference")` opens the Reference
  mapping row. The agents' tool list (`cellucid mcp`) has `compute_ingest`,
  `compute_make` and `analysis_picture`.
- **`cellucid_apply_session()` writes a sub-clustering, a ladder's rungs, the
  cell cycle, a gene score, a dendrogram, doublets (a sample with no threshold
  leaves `predicted_doublet` `NA`), layout quality (of two layouts compared
  too), label purity, label propagation, labeling agreement, batch mixing and
  condition enrichment (its index cells as cell names)** (`metadata(x)` of a
  SingleCellExperiment, `misc` of a Seurat object; a dendrogram by the
  categories of its labeling, as a PAGA record, the structure
  `uns.hierarchy`) as the web app's copy and cellucid-python do, held to the
  shared golden history; the note of an element by groups no longer held names
  no method. It drops `in_place` (the web app's record of what saves into a
  Zarr folder wrote) from the object it writes; the history model's apply row
  status gains `remove` (below).
- **`cellucid_apply_session()` writes reference mapping's results as
  values**: each label carried (a factor of the reference's categories, under
  the reference's own key) and its confidence (`<label>_confidence`, doubles)
  in the cell frame, the projection (`X_pca`) and the placement (under the
  reference embedding's own key) as reductions, named as every reduction the
  apply writes (Seurat's `pca`, scater's `PCA`), and the record `ingest` in
  `misc` / `metadata()`, its two density grids as 64 x 64 matrices, as
  cellucid-python writes them, held to the shared golden history. A result
  carried as its recipe alone is not applied, and says how to get its values.
- **`cellucid_apply_session()` takes off an element by a grouping that an
  earlier apply wrote** (a PAGA, its groups' sizes, a dendrogram) when the
  apply replaces or relabels its grouping column (row status `"remove"`, with
  why), and drops it from the object's record of computed results
  (`cellucid_computed_applied()`), so a dendrogram never stays beside a column
  of other groups. The rule holds every such element the object holds,
  whether or not the step applied shows its result, and a category any
  earlier apply renamed counts as itself. `cellucid_computed_applied()`
  entries hold `follows`: the grouping of each element computed by one
  (`key`, `groups`, `categories` of a PAGA, its groups' sizes, a dendrogram).
  The same rule as cellucid-python's and the web app's, held to the shared
  golden history's `apply.chains`.
- **A column renamed by `cellucid_apply_session()` is renamed in every record
  of `cellucid` that names it** (Seurat `misc$cellucid`,
  `metadata(x)$cellucid`): the launch defaults' `obsKeys`, `totalCounts`,
  `outlierQuantiles$fields`, `pulled` and the keys of `computed`;
  `history_applied` keeps each record as written. A computed column renamed
  by an earlier apply is `"unchanged"` when the step is applied again.
- **`cellucid_conversations()` gives each conversation's `figures`**: the
  pictures of its figures the file carries, by figure id, each
  `list(mime_type, bytes)` (`bytes` a raw vector of a JPEG). A file whose
  figure picture is not of a conversation it holds, not one of its figures,
  held twice, not `image/jpeg`, or not a JPEG, is refused as damaged, as the
  web app refuses it; `cellucid_apply_session()` leaves the pictures out.
- **`cellucid_pull()` writes every obs column the viewer computed** (origin
  `computed`: Leiden's labels, QC metrics, a score) under its key, with
  `fields`, and loses `scores`: a Gene signature's scores are computed columns.
  The viewer protocol's origins are `computed`, `markers`, `notebook` and
  `user` (`analysis` is gone).
- **Columns `cellucid_apply_session()` writes are listed by the viewer** when
  `cellucid_view()` names `obs_keys`, beside those columns.
- **Fixed: `cellucid_apply_session()` and `cellucid_pull()` refused a session
  whose data mapping names an obsm key without `X_`** (Suo's latent
  `scanvi`: "latent uses obsm['scanvi'], which this dataset does not have"),
  on the very object of that file's cells. A key is written as a reduction by
  one rule (`X_<name>` as `<name>`, or scater's name; a key without `X_` as a
  reduction of its own name), and an object's reductions are now read for a
  session under the key it names that each is written as: Suo's `scanvi` is
  the session's `scanvi` (its latent space, an embedding it shows, the
  embedding its cell order is digested on, a field `scanvi[3]`), as
  cellucid-python applies it to the file. Read alone, a reduction is still
  `X_<name>`. A reduction or `reducedDim` already named `X_<name>` (as
  zellkonverter names an AnnData's obsm) is now that key, not `X_X_<name>`, in
  `cellucid_view()`, `cellucid_prepare()` and the web app's reader alike
  (`reduced_dim_names.json` gains the `keys` cases both run).
- **`cellucid_prepare()`'s notes are records.** Each thing it says of `data`
  (a column it cannot store, an assay, layer or graph it does not read, a
  record entry it leaves out, colors that cannot color their column, names
  made unique, a matrix read block by block, a dataset with no embedding) is
  a message of class `cellucid_note` carrying `component`, `reason` (a code,
  the same as cellucid-python's `prepare()` gives the same case), `elements`
  (where each part is in `data`) and `text`. `cellucid_view()` and
  `cellucid_serve()` say them the same way. Read them with
  `withCallingHandlers(..., cellucid_note = )`; `suppressMessages()` silences
  them as before.
- A note about a part of `data` an argument replaces (an `embeddings =`, an
  `obs =`, a `connectivities =`) is no longer said, as cellucid-python's
  `prepare()` leaves it out.
- The neighbors record's note says what no AnnData stores and what is no part
  of Scanpy's record on a line each, as cellucid-python's does.
- A SingleCellExperiment's assays other than the one written (`counts`
  beside `logcounts`) are named, as a Seurat assay's layers are; so is every
  graph or `colPair` not read, a second shared-nearest-neighbor graph
  included.
- `inst/prepare_note_reasons.json` lists every reason code a `cellucid_note`
  carries, its meaning and which package gives it. It is cellucid-python's
  file, byte for byte: the two packages give the same code for the same case.
- **A highlight group's column has one name in every writer**:
  `cellucid_highlight__<page>__<group>`, from its page's name and its label.
  `cellucid_pull()` from a viewer or a `.cellucid-session` file writes that
  name (it wrote `cellucid_highlight__<group id>`), as
  `cellucid_apply_session()`, the web app's copy and its cell exports do;
  `highlight_prefix` still replaces `cellucid_highlight__`. The history model
  holds the rule and its examples (`x-highlightColumns`).
- The renamed column's note is made from `inst/computed_structures.json`'s
  `groupings` (each kind's `title`).
- **A history step has two texts**: its `label`, one line of the narrowest
  history row ("Leiden at 0.5", "Min %: 10"), and its `sentence`, what was
  done, on which cells and fields, with which inputs and results.
  `cellucid_methods()` writes each step's sentence; `cellucid_steps()` gains
  a `sentence` column. The history model is version 5 (`sentence`, `views`);
  the domains the methods paragraph lists are read from it. The golden
  histories follow the short labels.
- The default name of a page `cellucid_highlight_page_combine()` makes is
  "A and B" or "A or B" (shared action catalog).

## In the web app

- `cellucid_field_create_from_pages()` takes `rest`, a categorical column
  whose category the cells on no page keep (splitting one label is one
  call), and `cellucid_highlight_page_delete()` takes `pages`, several pages
  deleted in one step. A session file given to `cellucid_serve()` is refused
  with a sentence naming the web app's way in: a dropped session file now
  loads there, its dataset opened with it.

The viewer of this release computes: a new Compute section of its Analysis
panel calculates QC metrics and outlier flags, size factors, a gene selection,
PCA, a neighbor graph, a UMAP in 2 or 3 dimensions, a t-SNE, a ForceAtlas2 layout
in 2 or 3 dimensions, the density of cells in an embedding, Leiden clusters
and a trajectory
(diffusion maps, diffusion pseudotime from a root chosen as a category,
clicked on the plot or named by the cell's name, PAGA with its graph drawn
over the cells, Palantir's pseudotime and fates, and gene trends along a
pseudotime) in the
browser, from the counts or a latent space the object or file stores, with
scanpy's parameter names and keys and the same result in every browser. An
object with no reduction opens to an empty view from which Compute makes
one, and the Expression values can be normalized to the median of the cells'
totals. What is computed is colored, filtered,
mapped and analysed like stored data, is a step of the history, travels in a
session and is written back onto the object by `cellucid_apply_session()`.
Every column of a reduction is a field of the cells (`X_pca[3]`,
`palantir_fate_probabilities[Beta]`).
Leiden sub-clusters a labeling's categories and computes a ladder of
resolutions in one step, which four tools drawn on the plot fill in (Cut,
Join, Separate, Scrub); a dendrogram of the groups equals scanpy's bit for
bit; gene and cell-cycle scores (scanpy's module score, and the Gene
signature analysis's flavours, on which that analysis now scores) and
doublets found sample by sample, never pooled. Quality checks say how much of
each cell's neighborhood a layout keeps (one layout, or two compared), how
cleanly a labeling keeps together and how well batches mix (scib's LISI); a
labeling is carried to unlabelled cells (scikit-learn's label spreading) and
two are compared (ARI, NMI, each category matched); condition enrichment
tests where one condition's cells gather against another's across samples, as
miloR runs Milo (edgeR's quasi-likelihood test). Reference mapping carries
an annotated reference's labels onto the cells, one labeling or several in one
run, each label with its confidence, and places them on the reference's embedding, as scanpy's `tl.ingest` does;
the reference (a sample, a dataset of My datasets, a link, or a dataset
`cellucid_serve()` serves) is read beside the dataset shown, its principal
components computed on it first where it stores none, and PCA's record keeps
each gene's mean and standard deviation. An agent's pictures, of a view, an
analysis's plot or a computed result's plot, show in the chat as figure cards
kept as recipes: drawn again after a reload, exported with the conversation
as a ZIP and carried by a shared session file; the Claude and ChatGPT view
card shows every picture. Plots draw at the largest sample's size without
holding the page. Density ink, a new look for crowded maps, adds overlapping
cells up like ink instead of drawing one over another. A state can be saved into the
AnnData or MuData Zarr folder it was opened from (Chrome and Edge), never
touching the folder's own elements.
A computation's price counts every part of a run at a measured rate, and its
memory is given back the moment it ends. The PAGA graph's and the vector
field's switches stay as you set them where nothing can be drawn, and the
line says why.

It opens a dataset with no starting view (an object
served from R among them) colored by its best categorical field: a cell
type, another annotation, a lineage, clusters, the tissue, a condition or the
cell-cycle phase, never a sample, batch, id or quality flag; the analyses'
default fields and the agent chat's starters follow the same order. The
Filters list names the smaller side of a legend, a highlight group is named
by what it holds ("NK + ILCP") with its count beside it, a category name cut
short in the legend shows whole on a click, a background you never picked
follows the theme, a drag brought back to where it began leaves no history
step, and Load... names an autosave by its latest step. A dataset opened
whole is shared whole, and a sample opened in volumetric smoke keeps its
starting view. Analyses name
every gene and group of a dot plot, rank tied volcano-plot genes by their
test statistic and list their display options in the expanded view; PNG
figures record their DPI and a Hybrid SVG draws its points at 300 dpi. A
local server (`cellucid_serve()`, `cellucid_view()`) is never paced as a host
that blocks networks. A gene colors a kept view (it did nothing), and a
cell near the camera is drawn up to 160 pixels across (was 128), whole and
opaque however near the camera comes. See the
documentation and the cellucid-python changelog
for the details.

# cellucid 0.9.7

Version 0.9.7 is the CRAN submission release.

It is a patch release on 0.9.6 and stays in step with the Python
package of the same version. Stores written by `cellucid_prepare()` in 0.9.6
are read as before. Session files are format 4: a session saved with 0.9.6 or
earlier (format 3 or before) is refused, saying which format it is. The viewer
protocol is schema 5: use this release with the web app of this release.

## The R package

- **Every action of the viewer, from R.** `cellucid_act(viewer, "<type>",
  ...)` sends any action of the catalogue (`inst/action_catalog.json`, byte
  for byte the web app's, pinned in the three repositories), and each of its
  177 actions has its own generated function with a help page
  (`cellucid_color_by()`, `cellucid_highlight_cells()`,
  `cellucid_category_rename()`, `cellucid_history_get()`,
  `cellucid_view_picture()`, `cellucid_dataset_open()`, ...), among them
  `cellucid_history_anndata_save(viewer, file)`, which has the viewer write
  a new Cellucid-ready AnnData `.zarr.zip` of its dataset with the state
  shown applied (downloaded by the browser), and
  `cellucid_history_saved_delete(viewer, saved)`, which deletes a saved
  state of the viewer's browser by its id. A change is one step
  of the viewer's history, labelled as R's; `cellucid_history_undo()`,
  `cellucid_history_redo()` and `cellucid_history_jump()` move the history
  and record no step. The functions of acts outside the viewer's state and
  history record no step either, and Undo does not take them back (their
  help pages say so): writing a file the browser downloads
  (`cellucid_history_share()`, `cellucid_history_report()`,
  `cellucid_history_anndata_save()`, `cellucid_figure_export()`,
  `cellucid_cells_export()`, `cellucid_field_export()`), publishing
  (`cellucid_annotation_vote()`, `cellucid_annotation_suggest()`,
  `cellucid_dataset_share_link()`; a vote or suggestion publishes only itself
  and is asked of the person first), and what
  the browser keeps (`cellucid_history_save()`,
  `cellucid_history_saved_delete()`, `cellucid_my_datasets_forget()`,
  `cellucid_stored_remove()`). `cellucid_history_tour_start()` and
  `cellucid_history_tour_stop()` play the viewer's guided tour;
  `cellucid_stored_list()` and `cellucid_annotation_suggestions()` read;
  `cellucid_datasets_list()` gives each dataset's size. A request returns at once; `cellucid_action_result()`
  collects the outcome or stops with the viewer's reason. Cells are given as
  R gives them (1-based positions, `TRUE`/`FALSE`, cell names). The
  functions, their help pages and the NAMESPACE exports are written by
  `Rscript tools/generate-actions.R`. A notebook's viewer refuses
  `dataset.open`.
- **Removed, no aliases:** `cellucid_highlight()` (use
  `cellucid_highlight_cells()`), `cellucid_clear_highlights()`
  (`cellucid_highlight_clear_all()`), `cellucid_color_by(viewer, "name")`
  (`cellucid_color_by(viewer, field = list(source = "obs", key = "name"))`),
  `cellucid_set_visibility()` (`cellucid_cells_visibility_set()`),
  `cellucid_reset_camera()` (`cellucid_camera_reset(viewer, view = "live")`),
  `cellucid_set_data_mapping()` (`cellucid_mapping_set()`) and
  `cellucid_push_gene_set()` (`cellucid_gene_set_save()`). `cellucid_push()`
  sends `field.push` and returns its request.
- **Reading web sessions.** `cellucid_read_session()` reads every format-4
  file the web app writes (the history, the current state only, or the steps
  only), checked whole against the history model
  (`inst/history_model.schema.json`, pinned in the three repositories), in
  time near linear in the steps. A damaged file says what is wrong, and a
  file from a newer Cellucid asks you to update the package. The history as
  data frames and records: `cellucid_trackers()`, `cellucid_tracker()`,
  `cellucid_branches()`, `cellucid_branch()`, `cellucid_groups()`,
  `cellucid_group()`, `cellucid_steps()` (with the columns `kind`, `v` and
  `group`), `cellucid_step()`, `cellucid_step_state()`,
  `cellucid_step_diff()`, `cellucid_stale()`, `cellucid_notes()`,
  `cellucid_turns()`, `cellucid_journal()`, `cellucid_conversations()`, and
  `cellucid_methods()` and `cellucid_pseudocode()` in the web app's wording.
  `session$chrome` holds the selection tool, read only. A squashed step's
  record says why it was made (`squashed`), and the trackers table whether
  each records (`recording`, `paused_at`). Removed, no aliases:
  `cellucid_session_trackers()`, `cellucid_session_steps()`,
  `cellucid_session_state()`.
- **Applying a history, a plan first.** `cellucid_apply_session(data,
  session, tracker = NULL, branch = NULL, step = NULL, ..., dry_run = TRUE,
  overwrite = FALSE, keep_session = FALSE)` returns a `cellucid_apply_plan`
  (one row per change, with its status and why), following the same rules as
  cellucid-python row for row. `cellucid_apply_plan(plan)` (or
  `dry_run = FALSE`) writes it onto a Seurat, SingleCellExperiment or
  SummarizedExperiment object and records the apply in
  `cellucid$history_applied` (`cellucid_history_applied()`). Applying again
  changes nothing, and a column you made is never replaced. A steps-only file
  is read, not applied. Each gene set written or replaced is also a
  `TRUE`/`FALSE` column `cellucid_gene_set__<name>` of the feature metadata
  of the gene axis the data mapping reads (a Seurat assay's, `rowData()` of
  the main experiment or of an `altExp()`), `TRUE` on the set's genes, as
  cellucid-python and the web app's "Save AnnData with this state..." write
  it (pinned by the shared golden history's `apply.sequence[].var_columns`);
  missing genes, a mapping reading the raw matrix and a column of that name
  the object owns are warned. A plan that would write, rename or replace the
  cell-metadata column `cellucid_original_position` is refused, dry runs
  included. Removed, no aliases: `expected_dataset_id`,
  `apply_labels`, `add_highlights`, `highlights_prefix`,
  `add_user_defined_fields`, `user_defined_prefix`,
  `include_deleted_user_defined_fields`, `store_metadata`, `return_summary`
  (of `cellucid_apply_session()`). `cellucid_pull()` lost
  `expected_dataset_id`. The packaged demo session is
  `extdata/history_golden.cellucid-session`.
- **The viewer's history, live.** `cellucid_turn(viewer, label, code)` makes
  every action `code` sends one turn of the history and returns the turn's
  id, for `cellucid_history_turn_undo()` or a note on the turn. Follow every
  change with
  `cellucid_last_history_change()` and `cellucid_on(viewer,
  "history_changed", ...)`. `cellucid_load_session()` and
  `cellucid_load_session_result()` push a session file into the viewer.
  New events: `action_result`, `history_changed` and `session_loaded`;
  `command_error` names the request it refused.
- **`cellucid_mcp()`**, run by an agent app as
  `Rscript -e "cellucid::cellucid_mcp()"`: a local MCP server for Claude
  Code, Claude Desktop and Cursor, with the web connector's tools,
  permissions, confirm cards (also asked in the app as an MCP elicitation),
  turns, Stop and Undo turn. It drives R's and Python's viewers alike, and
  Python's `cellucid mcp` drives R's. The protocol is written in the package:
  the handshake of 2024-11-05 to 2025-11-25 and the per-request 2026-07-28
  protocol, with elicitation, progress, cancellation and
  `tools/list_changed`. Every R viewer with a server is published to agent
  apps on this computer through a record readable by your user only (a folder
  others own or may write in is refused), and `CELLUCID_AGENTS=off` publishes
  nothing. A dataset's "Agents see names and summaries only" switch, set in
  the viewer, applies to these agents too. New Imports: promises (already
  httpuv's). Its arguments: `open` serves a file in a viewer of its own
  (`port`, `browser`, `web_source_url`, `web_cache_dir` as for
  `cellucid_view()`), `viewer` names a published viewer by viewer id,
  dataset id or dataset name, and with neither it drives the most recently
  opened viewer whose page is open. A page reloaded or closed mid-call fails
  the call with one sentence, and a page back makes the app list the tools
  again. A notebook widget's viewer is not published. A Windows console is
  refused: an agent app starts the server over a pipe.
- `cellucid_serve()` and `cellucid_view()` refuse a `.cellucid-session` or
  `.cellucid-library` file, saying what it is.
- A session's cell sets are read in the three encodings the web app writes;
  the reader of category-relative encodings, which nothing writes, is
  removed.
- Downloading the web app for a viewer accepts a JavaScript file served as
  `text/javascript` (RFC 9239) where the asset list says
  `application/javascript`; a file of another kind is still refused.
- Releasing: publishing a GitHub Release `vX.Y.Z` is the one way to release
  the package. `.github/workflows/release.yaml`, now "Publish to CRAN", runs
  on a published release only (its manual run is gone) and refuses, before
  building, a draft, a release marked pre-release, a `DESCRIPTION` version
  other than `X.Y.Z`, a tag other than `v` and that version, and a commit not
  on `main`; then it checks, attaches and submits the tarball as before. A
  failed run is re-run with "Re-run jobs" (`publishing.md`).

## In the web app

The viewer of this release adds History v2 (a branch graph with branches,
trackers, recording on and off, groups and squash, notes and bookmarks,
Recently deleted, replay on another dataset), Share... and Load... of
format-4 session files in State > Session, "Save AnnData with this
state..." in the History menu (a new `.zarr.zip` of the dataset with the
state shown applied by the same rules as `cellucid_apply_session()`), My
datasets with export and import, and agents: a chat bar with your own key, a connector for Claude and
ChatGPT, and the per-dataset switch "Agents see names and summaries only".
A replay's report offers other names for fields, categories and genes not
found ("Use instead", "Replay again with these names"), results left out of
a shared file are computed again when it opens, and the history warns when
it holds more memory than the device has room for. Agents can also play the
guided tour, make the report, export figures, cells and fields, manage what
the browser keeps, and vote on and suggest community annotation labels.
See the documentation and the cellucid-python changelog for the details.

# cellucid 0.9.6

Version 0.9.6 is the CRAN submission release.

It is a patch release on 0.9.5 and stays in step with the Python package of
the same version. Stores written by `cellucid_prepare()` in 0.9.5 and sessions
saved with 0.9.5 are read as before. The viewer protocol is schema 2: use this
release with the web app of this release.

## The R package

- **`cellucid_subsample_cells()`** (native code) gives exactly the cells the
  viewer and Python keep.
- **`cellucid_prepare()` stores cells in priority order** (`priority_seed`,
  default 0; `NULL` keeps the order given), with the same record, position
  column and prefix counts as Python, byte for byte; smaller chunks for
  shares; a cells × genes matrix is ordered without holding the whole block
  (36M values: peak 1.31 GB, 1.22 GB without priority order).
- **`cellucid_restore_original_order()`** for data frames, Seurat (every
  assay, reduction, graph and identity reordered) and SingleCellExperiment.
- **The notebook widget from R.** In Jupyter (IRkernel), `cellucid_view()`
  shows the same widget as Python over IRkernel's comm, with no server or
  port (needs IRkernel, IRdisplay and anywidget). Tested end to end in
  JupyterLab; Google Colab's R runtime is supported but not yet tested
  there. `cellucid_serve()` and `pane = "browser"` say in a notebook why they
  cannot answer there.
- **Served in priority order.** `cellucid_view()` / `cellucid_serve()` serve
  an object in priority order without copying its matrix or neighbour graph
  (1M cells: 0.3 GB beyond the object, was 1.4 GB); the same object served by
  R and Python holds identical bytes. A file given by path is served as it
  is, with a strong `ETag`; for a file not in priority order R says, as it
  starts, how to send only a share's cells.
- **BPCells and DelayedArray matrices are never read whole.** A matrix held
  outside R's memory (a Seurat v5 BPCells layer, an HDF5Array or other
  DelayedArray assay, or one passed as `gene_expression`) is read a block at a
  time by `cellucid_prepare()`, `cellucid_view()` and `cellucid_serve()`: one
  pass counts its values, then each gene's values are placed by cell and sorted
  in C, a quarter of the machine's memory at a time, each pass reading only its
  genes' rows. It is no longer joined into one `dgCMatrix` of doubles (12-24
  bytes a value), and the 2^31 - 1 value limit is gone. The bytes written are
  those of the same values in memory. Measured (16 GB Apple M1 Pro): 1M cells
  x 2.2 billion values from BPCells prepared in 413 s at 7.3 GB peak (refused
  before; joined it needed 26-53 GB); 1M cells x 400M values served (laid out)
  in 18 s; 100k cells x 220M values prepared in 64 s at 3.8 GB peak, against
  67 s and 6.1 GB for the same matrix converted to a dgCMatrix first.
  A DelayedArray block's conversion no longer warns
  "omp_pause_resource() failed to relinquish resources" once a block (SparseArray
  on an OpenMP runtime that cannot release its threads, such as macOS's): that
  one warning is muffled there, and every other warning is still raised.
  A DelayedArray block is read with `read_block()` (sparse when its backend
  is) rather than coerced to a `dgCMatrix`: up to Bioconductor 3.18 (R 4.1 to
  4.3) that coercion dropped `NA` and `NaN`, so they were written as zeros
  instead of refused.
- **Genes asked while the viewer lays a matrix out.** An object's expression
  matrices are laid out for the viewer on every core, and a gene asked before
  the layout ends is made from its progress: the values already laid out are
  copied and those of the cells not reached yet found by one scan of the
  matrix's values in its own order, on every core, the layout standing
  meanwhile; a burst of genes waits for the layout once that is sooner. `cellucid_prepare()` makes a genes x cells matrix's gene-major
  arrays on every core as well. In a notebook, the widget has at most two of
  the page's fetch messages with IRkernel at once, the rest gathered into the
  next (IRkernel spends about 1.7 ms on each message it reads).
- **Round trip.** `cellucid_pull(object, viewer or paths)` (Seurat
  `meta.data`, SCE/SE `colData`, data frames; `NA` for cells not open),
  `cellucid_push()`, `cellucid_push_gene_set()`, `cellucid_subset()`,
  `cellucid_gene_sets()`, `cellucid_results()`, `cellucid_write_gmt()` /
  `cellucid_read_gmt()`; `cellucid_highlight()` takes obs names and a label.
- **One session API.** `cellucid_request_session()`, then
  `cellucid_session_result()` or `cellucid_apply_session(object, request)`;
  `cellucid_session()` is removed and `cellucid_apply_session()` takes a file
  or a request, no longer a viewer. Sessions saved on a share apply.
- `cellucid_set_data_mapping()` no longer waits or takes `timeout`; a
  `command_error` no hook handles is a warning.
- **The same subsample size on every platform.** `cellucid_subsample_cells(
  fraction = )` takes the fraction's shortest decimal in exact integer
  arithmetic, a tie going to the even digit as in Python and the web app: on
  Windows the C library wrote 2^-25 as `...313`, and 2^-25 of 50,331,648
  cells came out 2 cells instead of 1.
- **`cellucid_stop()` delivers the close after the freeze.** It sends the open
  page `freeze`, then closes the channel (1001) and waits for the page to
  answer the close (at most a second) before stopping the server: httpuv
  writes the second of two frames sent together a turn of its loop later,
  and stopping at once dropped the close.
- **A refused WebSocket is closed.** httpuv opens a WebSocket whose handshake
  the server refused (a page on another origin, 403; a `Host` that does not
  name the server, 421) all the same; the server now closes it at once (1008)
  instead of leaving it open until it failed to say hello.
- Windows: the package builds again with R 4.1's 32-bit toolchain (Rtools 4.0
  does not declare `GetTickCount64()`; the layouts' clock is the performance
  counter), with no compiler warning.

## In the web app

- **Subsampled reading.** *Cells to open* (Session › Open data) opens a seeded
  share of a dataset's cells by the file's default method or by `uniform`,
  `blocks`, `stratified` or `spatial`; only the parts of the file that hold
  them are read, and the view, filters, analyses, genes, exports and sessions
  work on those cells. A link can name a share (`cells=10%&sample=blocks&seed=0`).
  `cellucid_subsample_cells()` gives exactly the same cells.
- **Too large for the device, progressive opening, Apply in place.** A
  dataset that would not fit opens fitted, with **Open all cells**; slow
  openings show a first view at once and grow in place; a larger or smaller
  share is applied in place, reading only the cells added.
- **R objects and MatrixMarket folders** opened in the browser are read whole
  once, converted in priority order and kept in the browser's storage, so they
  open again in milliseconds; every kept file is checked as it is read.
- **Analyses on a share** match an independent reference on the same cells;
  results go *Stale* when the open cells change and are not saved, exported or
  sent to R until run again.
- **Up to 100 million cells in 3D** on a 16 GB laptop, with levels of detail
  that are uniform samples of the cells.
- **Genes and failures said plainly.** *Gray for zero* in the legend, *Genes
  read for* under Cells to open, and a gene chosen is shown or the app says
  why; a data host's failure names the provider, its host and the status,
  with **Try again** where it may help.

# cellucid 0.9.5

Version 0.9.5 is the CRAN submission release.

It is a patch release on 0.9.4 and stays in step with the Python package of
the same version. It breaks with every earlier release: the prepared export
format is removed, and `cellucid_prepare()` writes a Cellucid-ready AnnData
instead, a standard AnnData Zarr store that Python's anndata reads and the
Cellucid web app opens directly. The contract is the documentation's
"Cellucid-ready AnnData specification" page. An export written by 0.9.4 is not
read by the matching web app; prepare the data again with this release.

## Writing a Cellucid-ready AnnData (breaking)

- `cellucid_prepare(out_path, format, embeddings, dataset_id, dataset_name,
  ...)` takes a required `format` right after `out_path`: `"zarr"` (a `.zarr`
  folder of small files, the way to publish on GitHub: no file over 100 MB, no
  LFS) or `"zarr.zip"` (the same store as one `.zarr.zip` file, for hosts that
  serve single files or a local file). It has no default: a missing `format`
  is reported with the other missing required arguments, naming both choices.
  A value is matched as `match.arg()` matches, anything else is refused with
  the choices, and `out_path` must end in the suffix of `format`. `zarr_format
  = 3` writes Zarr v3 (`zarr.json` documents, `c/...` chunk keys, consolidated
  metadata in the root `zarr.json`); Zarr v2 is the default. There is no
  `"h5ad"`: the package writes no HDF5 and depends on no HDF5 library;
  Python's `cellucid.prepare(format = "h5ad")` writes `.h5ad`.
- The store holds `X` gene-major (CSC from a sparse matrix, stored zeros
  dropped) in float32, or float64 when the genes kept hold integer counts
  above 2^24; `obs` and `var` with anndata's own encodings and pandas'
  category code widths (int8 below 127 categories, int16 below 32,767, int32
  beyond); every embedding whole in `obsm` (float32, unnormalized);
  `obsp/connectivities` as symmetric float32 CSR; and `uns[["cellucid"]]`
  (`schema`, `id`, `name`, `description`, `citation`, `source`, and only the
  launch `defaults` that were set) with `uns[["title"]]`. Chunks hold 2^16
  values for `X` and 2^18 for arrays read whole, deflated at level 6 after a
  byte shuffle on every multi-byte array except the expression values: in Zarr
  v2 numcodecs' `shuffle` filter and zlib; in Zarr v3 only codecs of the v3
  specification, the `blosc` codec (byte shuffle, zlib level 6, the frames
  c-blosc writes) on shuffled arrays and gzip on the others. A `.zarr.zip`
  stores chunks first in grid order and the consolidated metadata last, with
  fixed timestamps and permissions. The store is written beside its target and
  moved into place when complete.
- R and Python write identical Zarr v2 and v3 stores from the same input:
  every metadata document (encodings, dtypes, shapes, chunks, codecs, fill
  values) and every value, checked by `tests/testthat/test-cross-writer.R`.
  Every `NaN` and `NA` in a float array is written as numpy's canonical quiet
  NaN on every platform (R's `NaN` has its sign bit set on x86-64).
- New arguments: `out_path`, `format`, `zarr_format`, `citation_text`,
  `citation_url`, `latent_key` (the `embeddings` entry the outlier filter
  measures in) and `normalize_embeddings`. Choose the columns an embedding
  opens on with `embedding_defaults = list("3d" = list(key = "X_pca", columns
  = 1:3))`.
- Removed with the export format: the `latent_space` (name an embedding with
  `latent_key`), `out_dir`, `obs_categorical_dtype`, `var_quantization`,
  `obs_continuous_quantization`, `compression`, `var_gene_name_columns`,
  `source_citation` (now `citation_text` and `citation_url`), `created_at` and
  `centroid_outlier_quantile` arguments, `cellucid_embedding()` (store the
  whole array), and the cross-process export lock and transaction journal.

## Seurat and Bioconductor objects, several modalities

- `cellucid_prepare(data = )` writes a Seurat (Seurat 3 and later,
  SeuratObject 4 and 5, `Assay` and `Assay5`, split layers joined on a copy),
  SingleCellExperiment (1.8 and later) or SummarizedExperiment object
  directly; every other argument defaults to what the object holds and an
  argument given replaces that component. The mapping is the web app's for the
  same object saved with `saveRDS()`: `meta.data`/`colData` as `obs`,
  reductions/`reducedDims` as `X_<name>`, `data` (else `counts`) or
  `logcounts` (else `counts`) as `X` (one matrix per modality, as the
  Cellucid-ready AnnData contract has it), `var.features` as
  `highly_variable`, the first symmetric SNN graph or `colPair` as
  `obsp/connectivities`, and `misc$cellucid`/`metadata(x)$cellucid` as the
  identity and launch defaults. BPCells and DelayedArray (HDF5Array) matrices
  are read in blocks of whole cells, joined once at the end. Objects too old
  to read are refused with the line that updates them, and one without an
  embedding with the line that computes one. An assay holding the dataset's
  cells in another order than its `meta.data` (a Seurat v5 layer with its own
  cells, `modalities = "ADT"`) is reordered to the dataset's cells, and an
  assay holding only some of the cells is refused with what to do (keep those
  cells, or write it beside an assay of every cell as a MuData). An AnnData's
  `X` is checked to have a row per cell before anything is written. A factor
  with an `NA` level (`addNA()`) is written with those cells missing (code
  -1), as pandas stores them; they get no outlier quantile.
- Several Seurat assays, or a SingleCellExperiment's alternative experiments,
  are written as a Cellucid-ready MuData (Zarr only; R writes no HDF5):
  MuData's own layout, which `mudata.read_zarr()` reads and Python's
  `cellucid.prepare(data = mdata)` writes identically
  (`tests/testthat/test-cross-writer.R`). `modalities` chooses the modalities
  and their order (the active assay or main experiment first by default), and
  the launch default `modality` names the one the viewer opens with; without
  it the viewer applies the shared rule (the first named `rna`, `gex`, `gene
  expression`, `gene_expression` or `sct`, else the first), pinned by the
  data-mapping conformance fixture.
- New arguments `data`, `modalities` and `modality`; `embeddings`,
  `dataset_id` and `dataset_name` are now required only without `data`.
- `gene_identifiers` keeps genes of an object's genes x cells matrix without
  copying its rows: the kept genes are positions the gene-major arrays read
  in place.
- The viewer opens an object on its UMAP under the R world's conventional
  names, as on Scanpy's `X_umap`: after `X_umap_1d`/`X_umap_2d`/`X_umap_3d`,
  the first 1- to 3-column one of `X_umap` (a Seurat `umap` reduction),
  `X_UMAP` (a SingleCellExperiment `UMAP` reducedDim), `X_wnn.umap` and
  `X_ref.umap` is the default UMAP. The rule is the shared data-mapping
  conformance fixture's (version 6).

## The viewer

- `cellucid_view()` opens a Seurat, SingleCellExperiment or
  SummarizedExperiment object, or any file the web app reads (registry:
  `inst/input_formats.json`), in the RStudio or Positron Viewer pane or a
  browser; `cellucid_serve()` serves it for a browser elsewhere (an SSH
  tunnel) and prints the address. No Python is involved. An object is served
  from memory as the Cellucid-ready AnnData (or MuData) Zarr store
  `cellucid_prepare()` writes for it -- the same plan, the same arrays and
  values, every array read back from both and compared (dtype, shape, values)
  by `tests/testthat/test-served-store.R`, with zarr-python where one is found
  -- uncompressed: it declares no compressor and no shuffle, since the browser
  reads it over loopback, where deflating each chunk on R's one main thread
  cost far more than the bytes it saved (files `cellucid_prepare()` writes
  stay compressed). Every chunk is made only when the viewer asks for it, in
  one native pass from its R vector (`src/chunks.c`); only chunks made by a
  transform (text, a dense matrix block) are kept, in a least-recently-used
  cache of `cache_bytes`. An object's sparse expression matrices are laid out
  gene-major once, in the background from the moment the viewer starts (`X`
  first), on a native thread into memory-mapped scratch files removed as
  soon as they are mapped (never a copy in R's memory), as cellucid-python
  does; a gene asked for before is made at once from the object (the block
  of genes around it, one binary search a cell), exactly as it will be laid
  out. A served expression matrix's entries come in chunks of 2^18 values
  (1 MiB: a browser's `fetch` over loopback moves 46-79 MB/s in requests of
  64 KiB, 300-510 MB/s in requests of 1 MiB), and a `Range` of a chunk is
  made alone. On 1,000,000 cells (100 values a cell) in Chromium, the first
  picture takes 1.7 s, 100 genes 0.63 s and a differential expression read
  of 50 genes over 133,334 cells 0.17 s (blocks of genes made within
  `cache_bytes` had taken 2.6 s, 38.8 s and 30.5 s). A 100,000-cell object
  starts serving in 0.7 s and shows its first view (cells, annotations, UMAP)
  in 0.1 s more. A file is
  served from disk with exact `Range` answers. The server (`httpuv`) runs in
  the background, so the console stays usable; it mirrors the routes of
  cellucid-python's server, refuses a `Host` that does not name it (421;
  checked unless the server is bound to a non-loopback IP address with no
  `allowed_hosts`, cellucid-python's rule) and a WebSocket from a foreign
  origin (403), and defaults to port 8765 (the address Google sign-in
  accepts), taking the next free port when that one is taken. Several viewers
  run at once; `cellucid_stop()`, `cellucid_stop_all()` and
  `cellucid_viewers()` manage them.
- The viewer channel: one WebSocket per viewer (`/_cellucid/ws`, the protocol
  of the web app's `data/viewer-protocol.js`, pinned by the shared fixture
  `tests/testthat/fixtures/viewer_protocol.json`). `cellucid_highlight()`,
  `cellucid_clear_highlights()`, `cellucid_color_by()`,
  `cellucid_set_visibility()`, `cellucid_reset_camera()`, `cellucid_freeze()`
  and `cellucid_set_data_mapping()` send commands (queued until the viewer
  connects); a highlight and a visibility change are binary frames, their
  cells little-endian `uint32` checked and written in one native pass (two
  million cells: 7.6 MB in 0.02 s, highlighted in the viewer 0.21 s after the
  call; ten million: 0.07 s and 0.93 s); `cellucid_on()`, `cellucid_off()`, `cellucid_selection()` (cell
  positions and names), `cellucid_wait_ready()` and `cellucid_session()` (the
  viewer's `.cellucid-session` file) take its events. Events (`hover`,
  `click`, `selection`) name cells by 1-based position, as every command
  does, and also by name (`cell_name`) for an object. An event naming a cell the
  dataset does not have closes the channel (1008), and nothing a socket sends
  after such a close is delivered. The channel is pinged every 20 seconds (a
  `ping` command, whose `pong` is not delivered to hooks), as
  cellucid-python's is, so a proxy does not close an idle viewer; a socket
  that does not say hello within 60 seconds is closed.
- The viewer id, token and request ids come from the operating system's
  cryptographic generator (`src/random.c`), not R's: `set.seed()` cannot
  predict the token, and opening a viewer leaves the caller's `.Random.seed`
  as it was.
- The viewer page's address names a host program's viewer with `?viewer=true`,
  and `/_cellucid/info` names the program serving it: `runtime = "r"`, which
  the viewer shows in its Dataset box ("R"). Both are pinned in the shared
  viewer protocol file (`page`, `runtimes`).
- The viewer's server answers the store's bytes with `Content-Encoding:
  identity` (httpuv would gzip a range on R's main thread and drop its
  `Content-Length`), and a `HEAD` carries the `Content-Length` of
  its `GET`, so the web app's Zarr reader can size every key. A range of a
  file is never read whole into memory: the whole file is sent from disk by
  httpuv, a range of up to 8 MiB is read with one seek, and a longer one is
  copied block by block (8 MiB) into a file httpuv sends and removes. A
  request path that is not valid percent-encoded UTF-8 (`%00`, a lone `%ff`)
  is answered 400, and a failed request 500 without the internal error text
  (which goes to the R console).
- A dense genes x cells assay is served through its transpose block by block,
  never transposed whole, and so is a sparse one (its gene-major blocks,
  above); `cellucid_view()`'s help page states what `cache_bytes` holds.
- The web app is downloaded at first use from www.cellucid.com into
  `file.path(tools::R_user_dir("cellucid", "cache"), "web")`, checked file by
  file against the build's SHA-256 inventory with cellucid-python's rules, and
  replaced whole when a new build is published; a verified cache is used
  offline. `cellucid_clear_web_cache()` removes it. Each file is asked for as
  stored (`Accept-Encoding: identity`, as Python's web cache asks), since
  www.cellucid.com (GitHub Pages) gzips what a client accepts gzipped and
  declares the compressed length; the test source gzips as GitHub Pages does.
- New `cellucid_debug_connection(viewer, timeout = 5)`: the report
  cellucid-python's `AnnDataViewer.debug_connection()` gives (the server's
  routes, the store's `HEAD` and first byte, a ping and a debug snapshot over
  the channel), which makes the `pong` and `debug_snapshot` events reachable.
- `quiet = TRUE` also silences the notes reading an object writes; cells given
  as `TRUE`/`FALSE` with an `NA` are refused; a `misc$cellucid$citation` that
  is not a list is named in a note; a failed `VariableFeatures()` is named
  rather than giving no highly variable genes; a Zarr store whose own identity
  cannot be read is said to be damaged; a server that does not stop is
  reported and kept listed, so `cellucid_stop_all()` can try again; unloading
  the package stops every viewer first; web assets are checked against their
  digest once and then served from disk.

## Sessions

- New `cellucid_apply_session(data, session, ...)`: a saved session's
  highlight groups (one `TRUE`/`FALSE` column each) and user-defined fields
  (factors, or copied numbers) added to a Seurat object's `meta.data` or an
  experiment's `colData`, with the session recorded in `misc$cellucid$session`
  / `metadata(x)$cellucid$session`. `session` is a `.cellucid-session` file or
  an open viewer. The rules are cellucid-python's
  `apply_cellucid_session_to_anndata()`, check for check, held to the same
  web-app-written session file (`tests/testthat/fixtures/session_format2/`,
  pinned in both repositories); every check runs before anything is added. The
  session reader is new: the file's framing and manifest, the data mapping
  rules (now run against the shared conformance fixture's `dataMapping` and
  `mappingModality` cases in R too), and the cell-set and user-defined-code
  codecs in C.

## Outlier quantiles, vector fields and graphs

- With `latent_key`, `cellucid_prepare()` stores the latent-space outlier
  quantiles of every factor, character or logical `obs` column in
  `uns[["cellucid"]][["outlierQuantiles"]]` (`latentKey`, `minPoints` =
  `centroid_min_points` or 10, and one float32 array per field, `NaN` where a
  cell has none), so the viewer filters outliers without reading the latent
  space. They are computed in C (`src/latent_outliers.c`), byte for byte what
  Python's `prepare()` stores and what the web app computes, pinned by the
  shared conformance fixture
  (`tests/testthat/fixtures/latent_outlier_conformance.json`).
- Vector fields follow scVelo's naming on any embedding: `vector_fields =
  list(velocity = list(X_umap = v))` writes `obsm[["velocity_umap"]]`, with as
  many columns as the embedding. An embedding whose key does not start with
  `X_`, an array of another width, two fields that would share a key, and a
  key the viewer would read as another field or as an embedding are refused
  before anything is written. `vector_field_default` names the field
  (`"velocity"`) and must be drawn on an embedding the viewer shows when the
  store opens.
- New `cellucid_transition_drift(transition_matrix, embedding,
  normalize_rows)` computes each cell's drift in an embedding's coordinates
  from a cell-cell transition matrix (CellRank's, for example): `T %*% E - E`,
  with the rows of `T` divided by their sums first when `normalize_rows =
  TRUE` (required; a zero row sum is refused). It is Python's
  `compute_transition_drift()` operation for operation, held to the same
  results by a shared conformance fixture
  (`tests/testthat/fixtures/transition_drift_conformance.json`). Store the
  result with `cellucid_prepare(vector_fields = list(T_fwd = list(X_umap =
  drift)))`.
- A sparse neighbour graph's stored zeros are dropped (`Matrix::drop0()`)
  instead of refusing the graph; duplicate coordinates are still refused.

## Windows R 4.1: 32-bit R and sessions that are not UTF-8

- On 32-bit R (the i386 half of Windows R 4.1) every gzip or zlib stream was
  refused with "inflate: a stream of 4 GiB or more is not one session frame",
  so `cellucid_apply_session()` and serving a `.zarr.zip` failed: the check
  cast `UINT32_MAX` to `R_xlen_t`, an `int` there, which made it -1. The
  inflater now hands zlib its input and output in pieces and refuses only an
  output longer than one R raw vector, and every size the C code takes from R
  is checked as a double before it is cast to `R_xlen_t` or multiplied.
- In an R session whose native encoding is not UTF-8 (Windows R before 4.2,
  which runs in CP1252; a C or ISO-8859 locale elsewhere), every message,
  warning and error reaches its handler with the package's exact text.
  `message()`, `warning()` and `stop()` re-encoded it to the code page, so the
  arrow (U+2192) of the note on repeated names ("1 duplicate name was made
  unique, e.g. ...") arrived as `<U+2192>`. They are raised as condition
  objects now, and a test refuses a `stop()`, `warning()` or `message()` given
  strings.
- In such a session, a Seurat or Bioconductor object whose `meta.data`,
  `colData` or `rowData` column is named with a character the code page lacks
  (Greek, Cyrillic, CJK) was refused as "obs column '<U+03B1>' contains a
  character that cannot appear in a file name": the columns were rebuilt with
  `as.data.frame()`, which turns each name into a symbol. They are kept as
  they are.
- Repeated cell and gene names holding such characters are made unique
  without a warning per name, and a name is never taken for its escape
  (`"<U+03B1>"`): the hash set behind the rule, the served store's keys and
  its chunk cache are keyed by each string's UTF-8 bytes.
- Text read from bytes is read as UTF-8 in every session: a Zarr folder's
  metadata (and the consolidated metadata the server makes for a folder that
  has none), the browser's text frames and binary event headers, the web
  build's inventory and the server's own JSON. In a code-page session a
  non-ASCII character was misread as several.
- The viewer's server decodes a request path as UTF-8, so a served key with a
  non-ASCII character (an `obs` column named in Greek) is found, and hands
  httpuv each file it streams by its UTF-8 name, the only one httpuv opens: in
  a CP1252 session a store, the web app's cache or the temporary folder under
  a user folder with an accented name was not served.
- Categories of a character column are sorted in code-point order whatever
  each string's encoding, as Python's `prepare()` sorts them: a radix sort
  compares the bytes as R holds them, so a latin1 e-acute sorted after a UTF-8
  Greek letter.
- A dataset name, description, source or citation held in latin1 or the
  native encoding is reported in the usual words when it carries a defect (a
  trailing space); reading its characters as UTF-8 failed with "missing value
  where TRUE/FALSE needed". Data-mapping keys and session field names are
  compared by code point the same way.

## Package

- The installation guide names the one extra step SeuratObject needs on R
  older than 4.4: install Matrix 1.6-5 first
  (`remotes::install_version("Matrix", version = "1.6-5")`), because
  SeuratObject 5 needs Matrix 1.6-4 or later and CRAN's current Matrix needs
  R 4.4. CI checks those R versions the same way.
- Messages, errors, warnings and `print()` of a viewer make a count and its
  noun agree ("1 row", "1 cell"; they read "1 rows"): the noun comes from one
  internal `.plural()`, and a test refuses `paste0(n, " cells")`.
- `cellucid_serve()` and `cellucid_view()` refuse an h5Seurat file before
  serving it, in the words of the input format registry the web app and
  `cellucid serve` use too: it is not opened; read it with
  `SeuratDisk::LoadH5Seurat()` and pass the object, or save it with
  `saveRDS()`.
- R 4.1 or later (was 4.3); CI checks R 4.1, 4.2, 4.3, oldrel, release and
  devel, with every suggested package (SeuratObject 4 and 5,
  SingleCellExperiment) and with none. Imports `httpuv`, `later` and `curl`
  for the viewer; SeuratObject, SingleCellExperiment, SummarizedExperiment,
  S4Vectors and DelayedArray are suggested, with testthat 3.2.1 or later (the
  tests mock values as well as functions). A test refuses base R functions and
  syntax newer than R 4.1, checked against the list R 4.1 itself writes; the
  fixture SHA-256 pins and the citation checks use the package's own SHA-256,
  so they run on every supported R (they needed `tools::sha256sum()`, which
  is R 4.5, or a system tool).
- `SystemRequirements: zlib`: the C code links zlib (`-lz`) for the session
  codecs and the exact gzip and zlib inflater, so a Linux build needs its
  development headers (`zlib1g-dev`, `zlib-devel`).
- Large matrices are checked in one pass in C (finiteness, float32 range,
  stored zeros, the dtype rule) with no copy, and a SHA-256 in C checks the
  web build on every R version.
- Every JSON text read (Zarr metadata, the viewer's frames, the web build's
  inventory) is parsed with `jsonlite::parse_json()`, which never reads a
  string that names a file or URL from that file or URL, as `fromJSON()` does.
- A gzip or zlib stream is inflated in C with exact checks; base R's
  `memDecompress()` never returns on two concatenated gzip members, which a
  damaged Zarr chunk could hold.
- Tutorials on docs.cellucid.com, each run end to end: "Explore a Seurat
  object from R" (`cellucid_view()`, commands from the console, the cells you
  select back in R), "Share a SingleCellExperiment on GitHub"
  (`cellucid_prepare(data = sce, format = "zarr")`) and "CITE-seq: a Seurat
  object with RNA and ADT" (a Cellucid-ready MuData, the Modality select).

# cellucid 0.9.4

Version 0.9.4 is the CRAN submission release.

It is a patch release on 0.9.3, which was tagged but never published on CRAN,
stays in step with the Python package of the same version, and writes the same
export format 3: an export written by 0.9.3 does not need to be prepared again.

- `cellucid_prepare(obs_categorical_dtype = "uint32")` writes 32-bit
  categorical codes (`obs/{index}.codes.u32`, missing marker 4,294,967,295)
  for fields with more than 65,535 categories, such as barcodes, byte for byte
  as the Python package does. The error for a field that does not fit the
  declared width names the width that does, for example
  "Pass obs_categorical_dtype='uint32'.".
- `cellucid_prepare()` exports a categorical field where no category reaches
  `centroid_min_points` with quantized outlier quantiles, publishing every
  quantile as missing, instead of stopping partway through the export with
  "it contains no finite values".

# cellucid 0.9.3

Version 0.9.3 is the CRAN submission release.

It carries every change of 0.9.2, which was tagged but never published on
CRAN, and stays in step with the Python package of the same version.

`cellucid_prepare()` writes export format v3, byte for byte the format
`cellucid-python` 0.9.3 writes. Opening a v3 export needs the Cellucid web app
release that reads format 3, and an export written by an earlier version is
regenerated with this one.

- Exports any number of embeddings per dimension. `cellucid_prepare()` takes a
  required named list `embeddings` in place of `X_umap_1d`, `X_umap_2d`, and
  `X_umap_3d`, which are removed. A matrix of 1, 2, or 3 columns is plotted
  whole; the new `cellucid_embedding(values, columns, label, source_key)`
  names the 1-based columns of a wider array (published 0-based), a display
  label, and the key the array came from. `embedding_defaults`, for example
  `c("2d" = "X_umap")`, names the embedding each dimension shows first and is
  required for every dimension with more than one.
- Writes each embedding to `embeddings/{index}_{dimension}d.bin`, ordered by
  dimension and then by id in code-point order, and declares it in
  `dataset_identity.json` version 3 under `embeddings.items` with its label,
  dimension, file, and `source` (`key` and 0-based `columns`). The export root
  holds no payload files any more; `embeddings/` is reconciled against its
  declaration as a sixth surface, beside `obs/`, `var/`, `connectivity/`,
  `vectors/`, and the root itself.
- Binds vector fields to embedding ids: `vector_fields = list(velocity =
  list(X_umap = v2, X_umap_3d = v3))`. Each array is scaled by the factor of
  the embedding it is bound to and written to
  `vectors/{fieldIndex}_{embeddingIndex}.bin`; a field id no longer has to
  follow the `<field>_umap_<n>d` grammar.
- Writes `obs_manifest.json` and `var_manifest.json` as `compact_v2`. A
  categorical entry's centroids are keyed by embedding id
  (`centroidsByEmbedding`).
- Names genes from an integer `var` column by its digits (`7157L` is
  `"7157"`), as the Cellucid viewer and `cellucid serve` read the same column;
  a double or logical column is refused with the reason ("floating-point
  values cannot name genes").
- Computes latent-space outlier quantiles in C with the rule `cellucid-python`
  and the web app share, bit for bit: values rounded to float32 and widened to
  double, centroid sums in cell order, squared distances in column order, the
  share as float32. A shared conformance fixture
  (`tests/testthat/fixtures/latent_outlier_conformance.json`) pins the bytes
  in all three. Quantiles can differ from earlier releases only where two
  distances tie within rounding.
- Accepts repeated gene names. They are made unique the way anndata's
  `var_names_make_unique()` does it -- the second `MATR3` becomes `MATR3-1` --
  with the one rule `cellucid-python` and the web app also apply, and an empty
  name (`NA` or `""`) takes the row's name from `rownames(var)`. What changed
  is reported as a message and recorded in `var_manifest.json`.
  `gene_identifiers` matches the names after they were made unique.
- Adds `var_gene_name_columns`: further `var` columns the viewer offers as
  alternative gene names. Each one is stored as metadata in the new
  `gene_name_sets` list of `var_manifest.json`, which replaces the manifest's
  `var_gene_id_column` key (the argument of that name is unchanged and selects
  the default set); no expression payload is duplicated.

- `citation("cellucid")` now lists the Cellucid preprint first, followed by
  the package manual entry. The preprint is a placeholder until it is published
  on bioRxiv and says so; the entry is generated from the `preferred-citation`
  block that every Cellucid repository's `CITATION.cff` shares.

# cellucid 0.9.2

Version 0.9.2 is the CRAN submission release.

It carries the changes prepared as 0.9.1, which was never published; the number
moved to stay in step with the Python package.

- Exposes `cellucid_prepare()` as the single public preparation entry point.
- Publishes complete prepared generations transactionally and rejects mixed or
  stale output directories.
- Serializes independent R and Python exporters with one persistent exact-target
  lock and recovers ownership after process death without leaking native
  handles.
- Requires exact embedding, observation, gene, vector, and categorical-storage
  inputs before writing any scientific artifact.
- Preserves symmetric positive connectivity weights, exact empty graphs, and
  portable edge-index widths without reinterpreting the source graph.
- Rejects non-finite or non-representable float32 values and duplicate
  scientific identifiers before publication, and says how many and where: a
  refusal counts the offending values and names the first few positions.
  `cellucid-python` reports the same counts; each writer prints positions the
  way its own caller indexes them, and names the categories its own language
  distinguishes.
- Applies the float32 range check wherever a value can enter, not only at the
  write. A quantized field below the smallest subnormal was published as zero,
  and an embedding or `latent_space` coordinate was normalized into range before
  the writer saw it; both ends are now one predicate, checked at the source, as
  in `cellucid-python`.
- Names every payload by its integer position on its axis, so no exported
  filename carries dataset content and every dataset has the same directory
  listing: `var/0.values.f32`, `obs/1.codes.u8`, `vectors/0_2d.bin`, and the
  fixed neutral names under `connectivity/`. Each manifest entry declares its
  own index as its first element -- `[index, name]` and
  `[index, name, minValue, maxValue]` for `fields`, `[index, key]` and
  `[index, key, minValue, maxValue]` for `_continuousFields`, and
  `[index, key, categories, dtype, sentinel, centroids]` with the two outlier
  bounds appended for `_categoricalFields` -- and `pathPattern`,
  `codesPathPattern`, and `outlierPathPattern` substitute `{index}`. The writer
  proves that each axis directory uses exactly the indices `0` through `N-1`
  once each, and that the directory holds exactly the payloads its manifest
  declares, before the generation is published. `obs/` is written by both
  manifest arrays, so those two arrays share one index space. The `cellucid`
  Python package writes the identical layout.
- Reconciles the export root against the generation as well, so the
  `points_<n>d.bin` coordinate payloads are covered by the same guarantee as
  every other payload. They are declared in `dataset_identity.json` rather than
  in an axis manifest, and their declared name and their written name are two
  independent spellings of the `compression` setting, so an export that
  published coordinates under a name the viewer is not told to fetch used to
  succeed and then fail in the browser with no points. The root must now hold
  exactly the manifests, the axis directories, and the declared point payloads
  the generation created, and nothing else.
- Writes `_obsSchemas` as a JSON object in every generation, including one that
  carries no observation field at all. `jsonlite` renders an empty *unnamed*
  list as `[]`, so an export prepared from an `obs` with no columns, or with
  `obs_keys = character(0)`, published `"_obsSchemas":[]`; the viewer calls
  `requireRecord()` on that field and refused the dataset with "expected an
  object", while the `cellucid` Python package wrote `{}` from the same input
  and loaded. The manifest validator now asserts the kind rather than only the
  contents, so the two writers cannot part company here again.
- Reads every manifest back out of the staging directory before publishing and
  requires it to parse to exactly the payload that was validated. Everything
  else in the package validates the payload in memory, which proves nothing
  about the file a reader opens: `jsonlite::toJSON()` writes a non-finite double
  as the JSON *string* `"NaN"`, and an empty unnamed list as an array, so a
  manifest could be well-formed, publish cleanly, and still say something other
  than what was checked. A file that is not valid UTF-8, does not parse, or
  disagrees with the payload on any node's kind, keys, length, or value now
  fails the export and names the node, instead of reaching a browser.
- Drops every filename rule from gene names, `obs_keys`, and vector field ids,
  because none of them names a file any more: no portable-ASCII restriction, no
  case-insensitive collision rule, and no Windows device-name rule. `HLA-DRB1/2`
  and `CON` are exported and recorded exactly as supplied. What each identifier
  must still be is what it is for -- a non-empty string, distinct within its
  axis, and text the viewer can draw exactly as stored. `dataset_id` names the
  export directory, so it alone remains a portable filename component.
- Accepts any vector field key matching `<field>_umap_<1|2|3>d`, with no
  character restriction on `<field>`, matching the `cellucid` Python package
  exactly. Vector fields are emitted in code-point order of their ids on both
  writers, so the same input receives the same payload index in either
  language.
- Requires every string the viewer prints verbatim to read on screen as the
  value it stores. A string category label, an exported gene name, an exported
  `obs` key, a vector field id, `dataset_name`, `dataset_description`,
  `source_name`, `source_url`, and `source_citation` are rejected when they
  carry a control character, one of the zero-width
  characters `U+200B`, `U+2060`, or `U+FEFF`, or leading or trailing whitespace
  of any kind including `U+00A0` NO-BREAK SPACE. An empty category label is
  rejected, as are two labels in one field that a whitespace-collapsing
  renderer draws identically. Nothing is trimmed: trimming would rewrite an
  annotation the caller never asked to change, and would merge `"Liver "` into
  a separate `"Liver"` category and move cells between them. The message names
  every offending label in the field at once and gives the one-line repair. The
  `cellucid` Python package enforces the identical rule.
- Extends the `dataset_name` check, which previously missed `U+0080`-`U+009F`
  control characters and non-ASCII whitespace such as `U+00A0`, to the same
  shared rule.
- Derives quantized continuous payloads and bounds from the viewer's exact
  float32 value domain.
- Publishes a constant continuous field instead of refusing the export. A gene
  expressed at one level in every exported cell -- very often zero, once an
  atlas is subset to one lineage -- and an `obs` column a subset flattened are
  both ordinary data, and quantization now has a named case for them:
  `minValue == maxValue` with every code `0`, which the viewer decodes back to
  the exact constant rather than to an approximation of it. `.quantize_continuous()`
  takes an explicit branch for it and never derives a scale, so nothing divides
  by `maxValue - minValue`. Native-double variation finer than float32
  resolution is one float32 value and is published the same way, in place of
  the previous rejection. The `cellucid` Python package implements the
  identical case.
- Documents the two scopes the gene identifier rules have here, matching the
  `cellucid` Python package. Being drawable is a property of a name the viewer
  shows, so it covers the genes `gene_identifiers` selects; a `var` row left out
  reaches no manifest and is not checked. Distinctness spans the whole `var`,
  because `gene_identifiers` addresses `var` rows by identifier and a repeated
  one names no single row.
- Records whatever `var_gene_id_column` selects faithfully. `cellucid_prepare()`
  performs no symbol lookup and ships no mapping, so the caller decides what a
  gene is called.
- Reports an identifier defect in the same words the `cellucid` Python package
  uses. Each axis passes one singular noun -- `Gene`, `Observation field`,
  `Vector field` -- so the sentence composes as
  `Gene identifier at position 1 ...` instead of
  `Gene identifiers identifier at position 1 ...`, and a repeated key is
  reported as `Gene key 'ACTB' is duplicated.` on both writers. The checks that
  speak about a whole axis add their own plural, so no caller has to guess
  which number a message will need.
- Prints a set of values in a message as a list the caller can paste back into
  the failing call, `c(0, 1, 1)` and `c("score", "n_counts")`. Without the
  boundary, `columns not in obs: a, b. Available columns: x` cannot be read
  back as two lists; with Python's `['score', 'n_counts']` the boundary was
  there but the syntax inside it belonged to the other language. Every message
  that shows a set of values now renders it through one function, so
  `gene_identifiers`, `var_gene_id_column`, and the payload-manifest checks no
  longer each print a set their own way. The `cellucid` Python package prints
  the same sets as Python lists, for the same reason.
- Requires `obs_categorical_dtype`, `dataset_name`, and `dataset_id` as
  arguments with no default, and reports one that was never supplied as
  missing. `cellucid_prepare(dataset_name = "Atlas")` answered
  `dataset_id must be exactly one string.`, which describes a value the caller
  never passed and names nothing valid; it now answers
  `cellucid_prepare() is missing 1 required argument:` followed by
  `dataset_id` and what a valid identifier is. Every argument left out is named
  in that one message, in signature order, as the `cellucid` Python package
  names them in one `TypeError`. A value that *was* supplied and is wrong still
  reports the value: `dataset_id = NULL` remains
  `dataset_id must be exactly one string.`
- Defaults `dataset_description` to `NULL` and accepts `NULL` and `""` alike,
  both publishing `""`. It previously defaulted to `""` and rejected `NULL`,
  while every other optional identity argument in the same signature --
  `source_name`, `source_url`, `source_citation`, `created_at` -- took `NULL`
  for "not supplied". The `cellucid` Python package accepts `None` and `""` for
  it and publishes `""` for both.
- Reports an empty or padded `dataset_id` against the rule it actually breaks.
  `dataset_id = ""` answered
  `dataset_id must be one non-empty string without leading or trailing whitespace.`,
  naming whitespace a value with no characters cannot carry; it now answers
  `dataset_id '' is not a portable identifier. Use 1-180 ASCII letters, numbers, '.', '_', or '-', beginning with a letter or number and not ending with '.'.`
  Nothing that was accepted before is rejected now, and nothing that was
  rejected before is accepted.
- Writes one fixed gzip header for every compressed payload, so a `.gz` no
  longer records the machine that produced it. `gzfile()` leaves the header to
  zlib, which stamps its own build platform into the member's `OS` field --
  `0x03` on Unix, `0x0b` on Windows -- so the same input produced different
  export bytes depending on the operating system the export ran on. Each member
  now carries the ten bytes the `cellucid` Python package writes: no filename,
  a Unix-epoch timestamp, the extra-flags value RFC 1952 assigns to the
  requested level, and `OS = 0xff`, the code that names no operating system.
  The compressed payload, the level the caller chose, and the CRC32 and length
  trailer are untouched, and the deflate stream is still whatever the zlib
  underneath R produces at that level -- so a member matches the Python
  package's byte for byte when the two zlib builds agree, and differs only in
  the deflate bytes when they do not.
- Adds `tests/testthat/test-gzip-header.R`, which reads the ten header bytes of
  a written `.gz` directly at every compression level, and proves the member
  still decompresses to exactly the payload that went in.
- Adds `tests/testthat/test-writer-parity.R`, which holds this writer to the
  half of the two-writer contract it owns: a `vectors/` payload is the scaled
  value rounded to float32 once and not the twice-rounded value, a
  `points_<dim>d.bin` payload is the normalized value rounded once, a
  categorical centroid is measured from coordinates that were never rounded,
  and a `dataset_identity.json` vector field entry carries its keys in the
  documented order.
- Refuses to select row numbers as gene identifiers. A `data.frame` always has
  row names, so the old `is.null(rownames(var))` test could not fire, and
  `var <- data.frame(symbol = c("CD8A", "MS4A1"))` with the default
  `var_gene_id_column = NULL` exported two genes named `"1"` and `"2"` -- the
  automatic row-name sequence that `rownames()` materializes. Those strings are
  unique and drawable, so every later check passed and nothing reported the
  substitution; a wet-lab user then searched `CD8A` in the viewer and found
  nothing. `cellucid_prepare()` now distinguishes automatic row names from row
  names a caller set, and answers `var has only automatic row names, so
  rownames(var) would name the genes '1' to '2'. Set rownames(var) to the gene
  identifiers, or pass var_gene_id_column.` Explicit row names are untouched,
  including ones that happen to read as numbers. The `cellucid` Python package
  already refused the same input, because a default pandas `RangeIndex` yields
  integers where its gene identifiers must be strings.
- Refuses a `data.frame` whose columns carry a class wherever it accepts one in
  place of a matrix. `as.matrix()` keeps the numbers and drops the attribute
  that says what they mean, so a frame of one `units` column in metres and one
  in kilometres became a matrix of equal numbers. `latent_space`,
  `gene_expression`, and the embeddings already rejected such a frame;
  `vector_fields` accepted it and published a 45-degree arrow for data pointing
  0.06 degrees off axis, with no error and nothing downstream able to notice.
  All four axes now apply the one rule. `is.numeric()` answers `FALSE` for
  `Date`, `POSIXct`, `difftime`, and `factor`, so those were already refused;
  what this reaches is every classed numeric with no `is.numeric()` method,
  such as `units::units` and `bit64::integer64`.
- Refuses a classed value for every argument that names an identifier or a
  numeric setting, as the string and logical arguments already did. A classed
  character vector passed as `obs_keys` or `gene_identifiers`, or held in the
  column `var_gene_id_column` selects, reached the check that compares the
  written var manifest against the staged gene names -- `identical()` compares
  attributes -- and failed it with an internal message naming a staging path.
  A classed number passed as `compression`, `var_quantization`,
  `obs_continuous_quantization`, or `centroid_outlier_quantile` reached the
  manifest writer and failed with jsonlite's `No method asJSON S3 class:`,
  which names no argument. Both now report the argument and its rule before any
  file is staged, and the identifier message is
  `<argument> must be a native character vector.`

# cellucid 0.9.0

- Initial GitHub package release.
