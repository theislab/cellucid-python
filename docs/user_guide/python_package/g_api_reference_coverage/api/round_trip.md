# Round trip (results back from the viewer, columns and gene sets into it)

```{eval-rst}
.. currentmodule:: cellucid
```

What a person makes in Cellucid -- highlight groups (by lasso, box, neighbors, radius,
category and range picks), labels and annotations, clusters made from pages,
gene-signature scores, gene sets -- comes back into your `AnnData` (or
`MuData`) in one call, and what you compute in Python goes into the viewer
the same way. {doc}`../../../web_app/l_sessions_sharing/14_bring_your_work_back`
compares this with the other ways. R's `cellucid_pull()`, `cellucid_push()` and friends do the same
for Seurat, SingleCellExperiment and data frames
({doc}`../../../r_package/g_api_reference_coverage/01_public_functions_and_classes`).

| You want… | Call… |
|---|---|
| everything made in a live viewer, as `obs` columns and gene sets | {meth}`AnnDataViewer.pull` (or {func}`pull` with the viewer) |
| the same from the web app's exports, without a viewer | {func}`pull` with the exported files or their folder |
| the cells of a highlight group or the last selection, as an AnnData | {meth}`AnnDataViewer.subset` |
| the last selection, with obs names | {attr}`AnnDataViewer.selection` |
| every gene set the viewer holds | {meth}`AnnDataViewer.gene_sets` |
| a column (labels or a score) shown in the viewer | {meth}`AnnDataViewer.push` |
| an embedding or a neighbor graph computed in the notebook, shown in the viewer | {meth}`AnnDataViewer.push_embedding`, {meth}`AnnDataViewer.push_graph` |
| a gene set offered in the viewer | {meth}`viewer.gene_set_save(name=..., genes=...) <cellucid.jupyter.ViewerActions.gene_set_save>` |
| a GMT file | {func}`write_gmt` / {func}`read_gmt` |
| cells highlighted from Python, by row, mask or obs name | {meth}`viewer.highlight_cells(cells=...) <cellucid.jupyter.ViewerActions.highlight_cells>` |

---

## Nothing waits

The viewer sends what is made as it is made: once its dataset opens (and
whenever its channel opens again) every result and then an inventory, and
each change after. {attr}`AnnDataViewer.results` is that copy, and `pull`,
`subset`, `gene_sets` and `selection` read it at once, with no request. In a
notebook the widget hears the viewer between cells, so a lasso drawn and
`viewer.pull(adata)` run in the next cell finds it; a browser-tab
{class}`AnnDataViewer` works the same way.

- **One page, one dataset.** The copy is of one *epoch*: one page's account
  of one dataset it opened. A reloaded page, or the viewer shown again in
  another output, replaces what an older page sent, whatever its revisions.
  While the person has another dataset open in the viewer (one picked in it
  instead of the notebook's), `results` and everything reading it raise,
  naming the dataset to open again: that dataset's cells are not `adata`'s.
- **Pushes and mappings wait for the viewer, not the cell.** `push`,
  `gene_set_save` and `mapping_set` (like every action) send at once and
  return their request. A column of a format only the browser reads goes once
  the viewer has said how many cells it has -- so a notebook run top to bottom
  ("Run All") works. The field or set is listed in `viewer.results`, and the
  mapping is {attr}`AnnDataViewer.data_mapping`, from a later cell; anything
  refused fails its request (`request.result()` raises with the reason) and
  is printed unless a `command_error` hook handles it.
- **Sessions in two steps.** A session (the viewer's history) is asked for,
  then collected -- the one way, in a notebook (in a later cell) and a browser
  tab alike: `request = viewer.request_session()`, then `request.result()` or
  `viewer.apply_session_to_anndata(adata, request)`, which returns the plan
  (`plan.apply()` writes it) (R: `cellucid_request_session()`, then
  `cellucid_session_result()` or `cellucid_apply_session(object, request)`,
  then `cellucid_apply_plan()`).

## Fast path

```python
import cellucid

viewer = cellucid.show_anndata(adata, dataset_name="My study", dataset_id="my-study-v1")
# … lasso cells, label clusters, score a gene signature in the viewer, then:
summary = viewer.pull(adata)
summary.columns                       # every obs column written, and what it holds
summary.renamed_categories            # clusters you gave cell types, by column
summary.skipped                       # what the viewer holds and was not written, and what writes it
adata.uns["cellucid"]["gene_sets"]    # every gene set, by name

viewer.push(adata.obs["leiden"], key="leiden_notebook")  # the clusters, as a field in the viewer
viewer.gene_set_save(name="T cells", genes=["CD3E", "CD3D", "IL7R"])
t_cells = viewer.subset(adata, "Lasso")               # a highlight group, by its label
```

Without a notebook, export from the web app (Highlights: **CSV** or
**.h5ad**; a field's **Export** button; a gene set editor's **Export**;
**State › Session › Save…**), then:

```python
cellucid.pull(adata, "~/Downloads/cellucid-exports")   # a folder, a file, or a list of files
```

---

## What `pull` writes

| Result | `obs` column | dtype |
|---|---|---|
| a highlight group | `cellucid_highlight__<page>__<group>`, from its page's name and its label (`highlight_prefix`; the name every Cellucid writer gives a group) | `bool` |
| a user-defined categorical field (labels, annotations, clusters) | `<key>` (`field_prefix`) | `category`, the field's categories in its own order |
| a user-defined continuous field | `<key>` (`field_prefix`) | `float32` |
| an obs column a computation made in the viewer (Compute: Leiden's labels, a QC metric, a Gene signature's score, named after its set; `fields`) | `<key>` (`field_prefix`) | as the viewer lists it: `category` with its colors, or `float32` |
| a new name you gave a column of the dataset, or a category of it (`renames`) | that column, renamed in place | as it was |
| the cells the filters leave visible (`visibility=True`) | `cellucid_visible` | `bool` |
| a gene set: one you scored in the viewer (Gene signature, Compute's scores), one pushed to it, one of the marker genes result shown (`gene_sets`) | -- | `uns["cellucid"]["gene_sets"][name]`: `genes`, `symbols` (from a viewer whose Data mapping names the genes by a var column), `description`, `origin`, `pulled_from`, `id` |

- **Your names.** Clusters you gave cell types in the viewer get them in the
  object, and so does a column you renamed, as an apply writes them: the
  colors go along, the records of scanpy's that name the column or its
  categories follow, and two categories given one name are one.
  `summary.renamed_columns` and `summary.renamed_categories` say each. A name
  another column has is not taken, and `summary.skipped` says so
  (`obs/leiden`). Rename further, or take a name back, and the next pull
  follows; `renames=False` leaves every name as it is. Each is recorded with
  the applies' ({func}`~cellucid.history_applied`). A session file's names are
  written by applying it.
- **What it leaves out is said.** `summary.skipped` names everything else the
  viewer holds of the dataset, by where it belongs (`obs/total_counts`,
  `obsm/X_umap`), and why: a computed embedding,
  graph or gene statistic, which is no `obs` column (a graph or a PCA only where
  you ran it, not where a UMAP needed it first); a column computed earlier
  whose values are not in the browser. The first is written by applying
  the session (`viewer.request_session()`, then
  `viewer.apply_session_to_anndata(adata, request)`:
  {doc}`../../e_jupyter_hooks/11_session_bundles_apply_session_to_anndata`),
  the last by coloring by it and pulling again.
- **Genes by identifier.** A gene set's `genes` are the var index, as
  `adata.var_names` holds them. When the viewer's Data mapping names the
  genes by a var column (such as a CELLxGENE dataset's `feature_name`),
  `symbols` holds the names it shows for them; named by the var index, the
  identifiers are the names and there is no `symbols`.
  {meth}`AnnDataViewer.gene_sets` returns the identifiers, or with
  `symbols=True` the names shown. A gene set name used twice is
  `"name (2)"`, `"name (3)"`…, as everywhere in Cellucid.
- **Missing values.** A cell with no category or no value is missing (`NaN`).
- **Subsamples.** When the viewer opened a subsample, every result names
  cells by their row in `obs` (original positions). A cell the viewer did not
  open is `<NA>` in a highlight column (the nullable `boolean` dtype) and
  missing in a field's: unknown, not "not selected".
- **The cells in the viewer's order.** A viewer names a cell by its
  original position: an object's own row, or, for a file `prepare()` wrote
  (cells stored in priority order, `uns["cellucid"]["priority"]` verified
  against its cells), the original position its record gives the row. `pull` and `subset` from a
  viewer refuse an object holding the viewer's cells in another order --
  that file read with `anndata.read_zarr` as stored (put it back with
  {func}`~cellucid.restore_original_order`), or an object sorted since -- and an
  object whose cells the viewer's dataset does not have; nothing is written.
  R's `cellucid_pull()` and `cellucid_subset()` refuse the same.
- **Again and again.** `uns["cellucid"]["pulled"]` records every column a
  pull wrote: where it came from (`pulled_from`: `"viewer"`, or the file's
  name) and the result it holds (`kind`, `id`). A pull of the same result
  writes the same column again, whatever suffix it took. With `prune=True`
  (the default) a viewer pull removes the columns -- and the gene sets -- of
  an earlier viewer pull whose result the viewer no longer holds. A result
  left out of a pull (`highlights=False`, a pushed field without
  `include_pushed`) keeps its column; a file's columns are never removed.
- **Conflicts.** A column of the same name that no pull from the same source
  wrote is a conflict: `on_conflict="error"` (the default) raises and writes
  nothing, `"replace"` overwrites it, `"suffix"` writes `<name>_2` beside it
  (and the next pull writes `<name>_2` again). Session files follow the same
  rule.
- **Pushed columns.** A field this notebook pushed comes back only with
  `include_pushed=True`: `adata` holds it already.
- **Colors.** A column's colors go with it, where Scanpy keeps them
  (`uns["<column>_colors"]`, under the name the column is written to): a
  categorical field gets the colors it is shown in, one a category in its
  order — from a live viewer, the colors its view in focus shows (each
  categorical result carries them, `colors`); from a session file, in the
  view in focus, a category's color the person or an agent chose, else its
  `palette`, else Cellucid's own category colors; any other column a pull
  writes gets none (colors left under its name described another column and
  are removed), and a column a viewer pull removes takes its colors with it.
  The obs-column CSV carries no colors. The rule is the apply's
  ({ref}`apply-column-colors`); R writes the same.
- **One call, one write.** Every column is built first and `obs` changes
  once: a pull that fails, or that you interrupt, leaves `adata` as it was. A
  MuData takes the columns it adds on its global `obs`; a modality's own
  column is renamed in the modality.

{func}`apply_cellucid_session_to_anndata` plans, then writes, the state at
any step of a saved session (its highlight groups and fields, with the same
column rules, its gene sets and its renames). `pull` of a `.cellucid-session`
file writes the highlight groups and user-defined fields of the state the
session shows (its active history's head), checked against `adata` as an
apply checks it (the dataset, the cells and their order, the fields that
state uses), names them with every other column of the pull, and adds the
session's gene sets; the renames, and what was computed there (a score with
its gene set in `uns['<score>']`), are the apply's to write.

---

## The web app's exports

| Export | File | Read back as |
|---|---|---|
| Highlights › **CSV** | a `highlight` column `cellucid_highlight__<page>__<group>` per group of the page (`true`/`false`), a row per open cell | one `bool` column per group, under the file's name |
| a field's **Export** | the field under its name, of kind `categorical` (with its categories as its legend lists them, an ordered column's in its own order) or `continuous`, a row per open cell | a `category` column with the categories in that order, or a `float` column |
| Highlights › **.h5ad** | the highlighted cells as an AnnData, in the dataset's own order (ascending original position): obs names, every obs field (continuous ones as `float32` or `float64`, as the viewer holds them), each group as a `bool` column (named as in the CSV), the genes by identifier (the var index; the shown names in `var['symbol']` when they differ), the expression rows (CSR, `float32`) of the matrix the data mapping reads, every `obsm` element whose columns are fields or that an embedding shown is drawn from, whole and in `obsm` alone (`float32` or `float64`, as stored). A key an HDF5 file cannot name -- one holding `/`, or `.` -- is written renamed (`/` as `_`), and the app says which | `anndata.read_h5ad` |
| a gene set editor's **Export**, Marker genes › GMT | GMT, genes by identifier | {func}`read_gmt`, `uns["cellucid"]["gene_sets"]` |
| Save session | `.cellucid-session` | {func}`apply_cellucid_session_to_anndata` |

An obs-column CSV declares itself, so nothing is guessed from its values:

```text
obs_name,leiden,cellucid_highlight__QC__Doublets,score
kind,categorical,highlight,continuous
categories,"[""10"",""0"",""2""]",,
AAACCTG-1,0,true,0.25
AAACGGG-1,10,false,
```

The header row names the columns (`obs_name` first); the kind row (`kind`
first) gives each column's kind: `highlight` (`true`, `false`, or empty for
unknown), `categorical` (labels -- `0`, `1`, `10` or `True` stay labels;
empty: no category) or `continuous` (numbers; empty: no value). The
categories row (`categories` first) lists each `categorical` column's
categories as its legend lists them, as a JSON array of strings in one CSV cell,
and is empty for the other kinds; a column the dataset marks as ordered lists
them in its own order, whatever order its legend was given. The column is read
back with exactly those categories, in that order -- a trajectory's order, or a
category no cell holds (`2` above), comes back as written, never in the order
the rows happen to show. A label the list does not name, a list that is not
a JSON array of distinct strings, a categorical column without a list and
another column with one are refused, naming the column. A CSV without a
kind row or a categories row is refused, saying what the first rows hold.
The categories travel as text (as the cells do), and whether they are
ordered does not travel: the `.h5ad` export keeps both. A cell the file does
not list is unknown (`<NA>`, or missing), as an unopened cell of a subsample;
a cell the file names that `adata` does not have is refused, naming it.

GMT files follow one rule in the web app, Python and R: cells are
tab-separated and trimmed; each run of tabs and line breaks inside a name,
description or gene is written as one space; a line without a name reads as
`Set <n>`; a name used again is `name (2)`, `name (3)`…; each gene is kept
once. {func}`write_gmt` writes a name that repeats an earlier one, once
cleaned, as {func}`read_gmt` will name it.

---

## Pushing into the viewer

{meth}`AnnDataViewer.push` takes a `pandas.Series` aligned by its index
(obs names: every cell, or some, the rest without a value) or an array of one
value per cell. Categorical, string, object and `bool` values become a
categorical field (a `bool` column's labels are `"false"` and `"true"`, as R
pushes a logical one); numbers a continuous one. Pushing the same key again
replaces it; a field of that key the notebook did not push is never replaced
(the viewer refuses it, and the request's `result()` raises the reason). A pushed column is saved with the
session (a step of its history, the column's values in that step's state).

`result()["matched"]` says how the values were matched to the cells: `"name"`
for a Series or a DataFrame aligned by its index, `"position"` for one value
per cell in order. An array of another object of as many cells fits by
position, and only you can tell that it is of these: push a Series where the
two may differ.

{meth}`AnnDataViewer.push_embedding` takes an array of one row of 2 or 3
coordinates per cell in `obs` order (`adata.obsm["X_tsne"]`), or a
`pandas.DataFrame` indexed by obs names (every cell, or some: a cell not
named has no position). {meth}`AnnDataViewer.push_graph` takes a SciPy sparse
matrix or a square array over every cell in `obs` order
(`adata.obsp["connectivities"]`), or a `pandas.DataFrame` whose rows and columns
are obs names in any order; it must be symmetric with weights that are finite and not negative, and the
viewer refuses one that is not, saying why. Each is given the key it gets in
the viewer (`"X_pca_2d"`, `"scanpy_connectivities"`): pushing the same key again
replaces it, and a key the dataset's file stores, or one the viewer computed,
is never replaced. The viewer keeps a pushed embedding or graph as it keeps
one it computed itself: it is listed in the data mapping, shown in a view or
drawn as edges, and is one step of the history.

```python
viewer.push_embedding(adata.obsm["X_pca"][:, :2], "X_pca_2d")
viewer.push_graph(adata.obsp["connectivities"], "scanpy_connectivities")
```

{meth}`viewer.gene_set_save(name=..., genes=...) <cellucid.jupyter.ViewerActions.gene_set_save>`
(the `gene-set.save` action) adds a gene set (or replaces the one of that
name), its genes by identifier (`adata.var_names`) or by the names the viewer
shows when a var column names them (identifiers first): Gene signature and
Dot plot offer it under **From notebook**, and it is saved with the session
(its `gene-sets` state).

---

## The wire (for developers)

Results travel on the viewer channel ({doc}`../../e_jupyter_hooks/05_architecture_viewer_channel`,
protocol schema 6, `viewer-protocol.json`):

- the `result` event (binary): a header `{type, epoch, revision,
  kind, id, nObs, meta, cells, values}` and a body of `cells` original
  positions (`uint32`, strictly ascending, none when `cells` is `null`) then
  `values` (one per named cell, or per cell of the dataset when `cells` is
  `null`; a code type's largest value is "no category", `NaN` "no value").
  Kinds: `highlight`, `categorical` (`key`, `categories`, `colors` — one
  `#rrggbb` a category, the colors its view in focus shows it in — and
  `origin`), `continuous`, `geneSet` (`genes` by
  identifier, the var index, and `symbols`, the names shown in the same
  order when a var column names the genes, else `null`), `visibility`
  (`visible`), `subset` (`open`, the open cells), `names` (the names given to
  the dataset's `obs` columns and their categories, each by the dataset's own:
  `columns` of `{key, name}` and `categories` of `{column, category, name}`,
  with the `history`, `branch` and `step` that hold them; sent with nothing
  renamed too, so a name taken back is known), `unsent` (what the viewer
  holds and does not send, its `id` as the page finds it, `obsm/X_umap`, and
  its `reason`: `no-values` or `not-obs`). A field's or gene set's
  `origin` says who made it: `user` (the person), `notebook` (pushed),
  `markers` (a Marker genes result) or `computed` (an obs column a Compute
  method wrote, a Gene signature's scores among them, its `id` the
  key the viewer finds it by, `obs/<key>`; sent once the viewer has read it,
  and read for that when its values are in the browser);
- `result_removed {epoch, revision, kind, id}` and `results {epoch, dataset,
  revision, nObs, items}`, the inventory ending a snapshot: after a dataset
  opens (a page reload included) and whenever the channel opens again the
  viewer sends every result and the inventory, so a notebook's copy is
  replaced whole. `dataset` is the id of the notebook's dataset the results
  describe, or `null` while another one is open in the viewer (then `items`
  is empty and no result, selection, hover or click is sent);
- an `epoch` (16 hexadecimal characters, drawn at random) is one page's
  account of one dataset: a new page, and every dataset a page opens, start
  one, with revisions from 1. The notebook keeps one epoch's results; an
  event of another epoch starts afresh. Within an epoch revisions grow with
  every result and removal: a frame whose revision the notebook already holds
  is one it applied;
- a pushed column (`field.push`, a binary `action`) and a gene set
  (`gene-set.save`) are actions: each is answered by its `action_result`
  (the outcome names the field or set it made; the `result` it made follows
  as for any result) or by a `command_error` with its `requestId`;
- `color_by {field, source, symbol, cells_read}`: a gene by its identifier,
  and the name the viewer shows for it when a var column names the genes
  (`symbol`; `null` otherwise, and for an obs field); for a gene read for a
  sample of the open cells (a large dataset stored cell by cell opens every
  cell on the map and reads a gene for the first of them:
  {ref}`genes-on-a-sample-of-the-cells`), how many of the open cells it is
  read for (`cells_read`; `null` when every open cell's are, and for an obs
  field), sent again when that grows.
  {attr}`AnnDataViewer.results` is the live copy; `viewer.register_hook("result", …)` runs on each.
  Nothing in the round trip is a request the notebook waits on.

---

## API reference

```{eval-rst}
.. autofunction:: pull

.. autofunction:: write_gmt

.. autofunction:: read_gmt

.. autoclass:: PullSummary
   :members:

.. autoclass:: Selection
   :members:

.. autoclass:: ViewerResult
   :members:

.. autoexception:: RoundTripError
   :show-inheritance:

.. autoexception:: DataMappingError
   :show-inheritance:
```

A pull, a push, an apply of a session and a subset of the viewer's cells that
cannot be done raise {class}`~cellucid.RoundTripError` (a `ValueError`) before
anything is written; its `code` names the rule (`"object-cell-order"`,
`"pull-csv-cell-unknown"`, `"push-embedding-width"`), the same one
`cellucid-r`'s error of class `cellucid_round_trip_error` carries.

The viewer methods ({meth}`AnnDataViewer.pull`,
{attr}`AnnDataViewer.results`, {attr}`AnnDataViewer.selection`,
{attr}`AnnDataViewer.obs_names`, {meth}`AnnDataViewer.subset`,
{meth}`AnnDataViewer.gene_sets`, {meth}`AnnDataViewer.push`, and the action
methods such as `gene_set_save` and `highlight_cells`) are documented with the
class in {doc}`viewers`.
