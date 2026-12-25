# Python → frontend actions

This page documents how your notebook Python code **controls and reads** the
embedded Cellucid viewer.

Everything a person can do in the viewer, and everything an agent reads from
it, is an **action** of one catalog: color by a field, highlight cells,
filter, rename a category, push a column, move the camera, read the history,
read a field's categories. The catalog is defined once in the web app, and
the Python package is generated from it: the viewer has **one method per
action** (`viewer.color_by(...)`, `viewer.highlight_cells(...)`,
`viewer.history_get()`, …) and one generic call, `viewer.act(type, **params)`.
A notebook's action is applied exactly as a person's click is: one step of the
viewer's history, labeled as the notebook's, undone like any other.

Under the hood:
- the viewer opens one authenticated channel to Python (the viewer channel,
  {doc}`05_architecture_viewer_channel`): over the notebook widget's comm, or
  a WebSocket to a browser-tab viewer's server;
- Python sends each action as one `action` command: a JSON text frame, or one
  binary frame when its parameters hold arrays (cells, a column's values);
- the viewer answers each action once, with its outcome (and a read's result)
  or with the one sentence that says why it did not apply it;
- an action sent before the viewer has connected waits and is sent, in order,
  when it connects; nothing is sent twice.

If you’re new, start with the quickstart: {doc}`02_quickstart_minimal_roundtrip`.

## At a glance

**Audience**
- Wet lab / beginner: use the “Fast path recipes”.
- Computational users: read “Parameters” and “Knowing whether an action applied”.
- Developers: read “Message schema” + {doc}`05_architecture_viewer_channel`.

## Fast path recipes (copy/paste)

### Color by an obs field (or a gene)

```python
viewer.color_by(field={"source": "obs", "key": "cell_type"})
viewer.color_by(field={"source": "var", "key": "CD3E"})
```

### Highlight cells

Cells are rows of `obs` (0-based), a boolean mask, or obs names:

```python
viewer.highlight_cells(cells=[0, 10, 42], label="Three cells")
viewer.highlight_cells(cells=adata.obs["leiden"] == "3", label="Leiden 3")
```

### Clear every highlight

```python
viewer.highlight_clear_all()
```

### Reset the camera of the live view

```python
viewer.camera_reset(view="View 1")
```

### Hide a set of cells, then show every cell again

```python
viewer.cells_visibility_set(cells=[0, 10, 42], visible=False)
viewer.cells_visibility_set(cells=None, visible=True)
```

### Show a column computed in Python

```python
viewer.push(adata.obs["leiden"], key="leiden_notebook")   # a name the viewer does not hold yet
```

### Compute in the viewer: from QC to a trajectory

The viewer computes these in the browser, as scanpy would, and adds them to
the dataset it shows ({doc}`../../web_app/h_analysis/14_compute_methods`);
nothing is computed in Python. There is one method a Compute method,
`viewer.compute_<method>()` with the method's id written with underscores
(`viewer.compute_qc_metrics()`, `viewer.compute_umap()`,
`viewer.compute_dpt()`), each with the method's options under scanpy's (or
Palantir's) names. The method reference
({doc}`../../web_app/h_analysis/15_compute_method_reference`), generated from
the viewer's own list of methods, names every one with its options. Each is
one step of the viewer's history; a method that needs what the dataset lacks
computes it first, as a step of its own (a UMAP of a raw count matrix
computes a gene selection, PCA and neighbors first):

```python
qc = viewer.compute_qc_metrics()
flags = viewer.compute_qc_flags(nmads=5)
genes = viewer.compute_highly_variable_genes(cells="visible", n_top_genes=4000)
umap = viewer.compute_umap(cells="visible", min_dist=0.3, show=True)
clusters = viewer.compute_leiden(cells="visible", resolution=0.5, show=True)
# next cell
flags.result()                    # outliers, by each metric, and the groups thresholded
clusters.result()                 # its name ('leiden_r0.5'), clusters, modularity, cells, what to cite
viewer.compute_list().result()    # every computed result, each by its name and state
viewer.compute_result(result="obsm/X_pca", component=1).result()   # PC1's top genes
```

`cells` is what a method is computed on: `"all"`, `"visible"`,
`"page:Monocytes"` or `{"field": "cell_type", "categories": ["CD14 monocyte"]}`.
Left out, it is the cells the view in focus shows while it hides any, else every
open cell; a page or some categories are the visible cells of them in the same
way, and `"all:page:Monocytes"`, or `"among": "all"` beside the categories, is
every one ({ref}`which-cells-a-run-takes`). The analyses' `options` take the same
values.

**Your own neighbors, in a file that has a graph.** Unlike scanpy's functions,
each step left to Automatic reads the graph the viewer has **mapped**, which is
the one the file stores until another takes its place. Compute yours with
`show=True` and it does, or name it in each step; its result says in `notes`
when the next steps read another
({ref}`compute-neighbors`):

```python
neighbors = viewer.compute_neighbors(n_neighbors=30, key_added="k30", show=True)
umap = viewer.compute_umap(show=True)                  # of the 30 neighbors
again = viewer.compute_leiden(graph="connectivities")  # of the graph the file stores
# next cell
umap.result()["reads"]            # what it was computed from
```

A pseudotime starts from a **root**: a category of a field, whose earliest
cell the viewer finds on the diffusion map, or one cell of it beside the
category, as its row counted from 0 or its obs name. The cell is sent as its
original position; the category travels with it, so the step replays on
another dataset from that category's earliest cell
({ref}`compute-root`):

```python
dpt = viewer.compute_dpt(root={"field": "clusters", "category": "Ductal"}, show=True)
picked = viewer.compute_dpt(root={"field": "clusters", "category": "Ductal", "cell": "AGCTTGAAGGTGATAT"},
                            if_exists="keep")
fates = viewer.compute_palantir(root={"field": "clusters", "category": "Ductal"},
                                terminal_states={"field": "clusters", "categories": ["Alpha", "Beta", "Delta", "Epsilon"]})
# next cell
dpt.result()                      # its name, the root cell, the cells reached and not
```

**Labels of your own** are named like any column of `obs`: a field you pushed,
one made from highlight pages, a merged or a duplicated one
({ref}`compute-own-fields`). Push clusters from the notebook, then compute by
them:

```python
viewer.push(adata.obs["my_clusters"], key="my_clusters")
paga = viewer.compute_paga(groups="my_clusters", show=True)
# next cell
paga.result()                     # how many groups and connections, what it read, what to cite
```

**Two conditions, across samples** (Milo). Name the field, the reference and
the test (a change above 0 is more of the test's cells), and the field that
says which sample each cell is from. Where one donor gave cells of both, `paired=True` compares the two
within each such donor and leaves the others out
({doc}`../../web_app/h_analysis/14_compute_methods`):

```python
enrichment = viewer.compute_condition_enrichment(
    condition={"field": "organ", "reference": "Bone_marrow", "test": "Liver"},
    sample_key="sample_ID", paired=True)
# next cell
enrichment.result()               # neighborhoods tested and changed, samples in both conditions, samples left out
```

**The activity of pathways and transcription factors.** Name a network of the
library ({doc}`../../web_app/h_analysis/20_gene_set_library`), or hand over your
own, a table's file or a list of edges under a name ({ref}`compute-ulm`):

```python
activity = viewer.compute_ulm(network="collectri-human", show=True)
mine = viewer.compute_ulm(network=cellucid.library_file("my_network.csv"), tmin=2)
typed = viewer.compute_ulm(network={
    "name": "typed",
    "edges": [{"source": "TNFa", "target": "NFKBIA", "weight": 1.0}, {"source": "TNFa", "target": "CXCL8", "weight": 0.8}],
}, tmin=2)
# next cell
activity.result()                 # the factors scored, how many of the network's genes were found, what to cite
```

**Cell types, by a CellTypist model.** Name a model of the library, or hand over
the `.pkl` of your own with {func}`cellucid.library_file`: it is read for its
numbers and names, and nothing in it is run ({ref}`compute-celltypist`):

```python
types = viewer.compute_celltypist(model="celltypist-immune-all-low", over_clustering="leiden", show=True)
own = viewer.compute_celltypist(model=cellucid.library_file("my_model.pkl"), if_exists="keep")
# next cell
types.result()                    # the clusters voted on, how many of the model's genes the data hold, what to cite
```

**The ligands and receptors the types express together.** The rows are LIANA's;
`compute_interactions` reads the strongest, or how many each two types have
({ref}`compute-liana`):

```python
pairs = viewer.compute_liana(groupby="majority_voting")
# next cell
pairs.result()                    # the types, the interactions between them, how many of the list's pairs were found, what to cite
strongest = viewer.compute_interactions(source=["Classical monocytes"], target=["CD16+ NK cells"], top=10)
# next cell
strongest.result()["rows"]
```

After the session is applied, `li.pl.dotplot(adata, ...)` draws `adata.uns["liana_res"]`.

**The copy number of a tumor's cells.** Name the field of the cell types and those
that are surely normal ({ref}`compute-copy-number`):

```python
copies = viewer.compute_copy_number(
    reference={"field": "cell_type", "categories": ["T cell", "Macrophage", "Fibroblast"]},
    groupby="cell_type", show=True)
# next cell
copies.result()                   # windows, chromosomes, normal cells, how many genes have a position, what to cite
```

The result of an applied session is each cell's `obs['cnv_score']`, a data frame of
the chromosome arms in `obsm['cnv_arms']`, `obsm['X_cnv_pca']`, and in `uns['cnv']` a
data frame with each group's mean of every window along the genome.

`viewer.compute_price(method="pca")` says what a run would take before it
starts (the passes over the matrix, what is read and held). Its `ms` is the time
most runs take; where the data decide how long a run goes on, `most_ms` is the most
it can take and `most_why` says why that shows only as it runs.
`viewer.compute_options(method="leiden").result()` lists every option of a
method (its default, the values it takes, its help), and
`viewer.compute_cancel()` stops the one under way. To bring the results into
Python, apply the viewer's session to your AnnData
({doc}`11_session_bundles_apply_session_to_anndata`): QC columns, the gene
selection, PCA, the clusters, the embedding and the graph are written under
scanpy's own keys, and a trajectory under scanpy's and Palantir's (the root as
`uns['iroot']`, the fates as a data frame in `obsm`, each lineage's gene
trends as a data frame in `varm`).

### Marker genes, then what they have in common

An analysis is set, then run, in the Analysis panel. Enrichment reads the
panel's Marker genes (or Differential expression) result
({doc}`../../web_app/h_analysis/21_analysis_mode_enrichment`):

```python
viewer.analysis_markers_set(options={"groupBy": "clusters"})
viewer.analysis_run(analysis="markers")
viewer.analysis_enrichment_set(options={"method": "gsea", "geneSets": "reactome-human"})
enrichment = viewer.analysis_run(analysis="enrichment")
# next cell
enrichment.result()               # the strongest sets of each group, what they were read from, what to cite
```

The gene sets of a GMT file of your own, or sets you name here:

```python
viewer.analysis_enrichment_set(options={"geneSets": cellucid.library_file("my_sets.gmt")})
viewer.analysis_enrichment_set(options={"geneSets": {"name": "typed", "sets": [{"name": "T cells", "genes": ["CD3D", "CD3E"]}]}})
```

Enrichment reads gene programs too: which genes move together, then what each
program is. `source` says so, and `programs` names a result where there are
several:

```python
programs = viewer.compute_gene_programs(n_programs=10)
# next cell
programs.result(timeout=1800)     # each program's best genes, how firmly they are found, where to color by them
viewer.analysis_enrichment_set(options={"source": "programs", "geneSets": "hallmark-human"})
viewer.analysis_run(analysis="enrichment")
```

### Normalized values: to 10,000 or to the median

The values the genes are shown and analyzed in are the session's Expression
values; a gene selection or a PCA that normalizes the counts takes the same
target:

```python
viewer.expression_transform_set(normalize=True, log1p=True)   # to 10,000 counts per cell
viewer.expression_transform_set(target="median")              # the median of the cells' totals, kept as a number
```

`target` is `"fixed"` (10,000) or `"median"`; a call may name the target
alone, and the step records the number the median was taken as.

### Read something back

A read changes nothing and answers with its result:

```python
request = viewer.fields_list()
# next cell (a notebook widget hears the viewer between cells)
request.result()
```

(keep-a-picture-of-a-view)=
### Save a figure, a table or a picture to a file

What the viewer writes goes to the browser's downloads. Say `save_to` and it is
written where your script runs instead:

```python
figure = viewer.figure_export(save_to="figures/umap.svg")
markers = viewer.analysis_export(analysis="markers", save_to="tables/markers.csv")
picture = viewer.view_picture(width=1600, height=1200, save_to="umap.png")
# next cell
figure.result()["saved"]      # the file's path, from the root
```

| Method | Writes |
|---|---|
| `figure_export()` | the figure as the Figure export panel has it (`figure_export_set()`), `.svg` or `.png`; without an ending, what the panel's Download says (several files in one `.zip`) |
| `figure_page_export()` | the figure page, `.svg` or `.png` |
| `analysis_export()` | an analysis's table (`.csv`) or its plot (`.svg`, `.png`) |
| `cells_export()`, `field_export()` | the highlighted cells (`.csv`, `.h5ad`), one field (`.csv`) |
| `history_report()` | the history's report (`.html`), or with `as_="methods"` its methods text (`.txt`) |
| `history_share()` | the history to share (`.cellucid-session`) |
| `history_anndata_save()` | the data with what you computed (`.zarr.zip`) |
| `view_picture()`, `analysis_picture()` | a picture of a view, or of a plot (`.png`) |

- **A file's path:** its folders are made, and a file there is replaced once the
  new one is whole. A folder you may not write in is refused before the viewer
  starts. Its ending chooses the `format` where the method takes one; a
  path without an ending gets the file's own, and another one is refused.
- **A folder** (one that is there, or a path that ends in `/`): the file keeps the
  viewer's name for it, numbered where that is taken: `umap (2).svg`.

The file is written when the viewer answers, whether or not you collect the
request; `result()` raises {class}`~cellucid.WriteError` when it could not be
(a full disk). Without `save_to` a picture is in
the answer, as base64 (`result()["png"]`).

`IPython.display.Image("umap.png")` at the end of the cell shows the picture in the
notebook, and in a page exported from it, where the viewer itself cannot open.

```{important}
An action sent before the viewer has connected waits in Python and is sent as
soon as the viewer connects; the viewer applies it once its dataset is open.
After `viewer.stop()` an action raises {class}`~cellucid.ViewerError`. To act only once the
viewer shows the data, register a hook:

```python
@viewer.on_ready
def _ready(event):
    viewer.color_by(field={"source": "obs", "key": "cell_type"})
```
```

## Every action is a method

The methods are generated from the catalog the package ships
(`cellucid/action_catalog.json`, byte for byte the web app's), so the Python
API names every action the viewer has and nothing it lacks:

```python
from cellucid.jupyter import action_catalog

sorted(action_catalog())            # every action type: 'camera.reset', 'color.by', ...
action_catalog()["color.by"]["summary"]
```

A method's name is its action's type with dots and dashes as underscores
(`filter.category.visibility` → `viewer.filter_category_visibility(...)`);
its docstring is the action's title, summary and the description of each
parameter. `viewer.act("color.by", field=...)` is the same action named in
data. The full list is in {doc}`../g_api_reference_coverage/api/viewers`.

## Parameters

The parameter an action is about, the first it requires, may be given by
position: `viewer.color_by("leiden")`, `viewer.highlight_cells(cells, label="Beta")`,
`viewer.category_rename("leiden", category="3", name="Beta")`. The others are
keyword arguments, and so is a flag, which says nothing without its name:
`viewer.layout_sidebar_show(shown=False)`. They are checked against the action before
anything is sent: a parameter the action does not have, or a required one
that is missing, raises
{class}`~cellucid.jupyter.ActionArgumentError` (a `ValueError`) naming the
action's parameters; an unknown action raises it with the nearest names. Its
`code` names the rule (`"action-parameter-missing"`). Values are checked by the
viewer, which answers with the reason when it refuses one.

- **Fields, genes and categories are named**, never positions: a field is
  `{"source": "obs", "key": "cell_type"}` (or `"var"` and a gene name as the
  viewer shows it), and `"cell_type"` alone is that column of `obs`; a
  category by its label, a highlight page by its name. A step therefore
  replays on another dataset with the same names.
- **Cells** (the `cells` of `highlight_cells`, `cells_visibility_set`,
  `cells_values`, …) are 0-based rows of `obs` -- original positions,
  whatever subsample the viewer opened --, given as a list of ints, a NumPy
  integer array (the fast form for millions of cells), a boolean mask of every
  cell, a boolean `pandas.Series` (its index's cells that are True), obs
  names, or `viewer.selection`. A Series that names its cells is read by the names, never
  by place. Order is kept; a cell named twice, a negative row or one beyond the
  dataset is refused. They travel as `uint32` in a binary frame.
- **One number per cell** (`field_push(values=...)`) travels as its value
  type: `uint8`/`uint16`/`uint32` codes or `float32`/`float64` as they are,
  booleans as `uint8`, other integers as `float64`. A Series whose index names
  cells is refused here: `viewer.push()` reads the names.
- Everything else is JSON: NumPy scalars and arrays, tuples and pandas
  indexes are turned into Python values and lists.
- **Optional parameters** default to the action's own default where it is a
  single value (`tool="annotation"`, `all_branches=False`), else to `OMIT`:
  left out, the viewer decides. `None` is sent as JSON `null` (for
  `mapping_set(knn=None)`, "no neighbor graph", unlike leaving `knn` out).
- A parameter the catalog calls `in` (the analysis actions: which window)
  is written `in_`.

## Knowing whether an action applied

Every action returns an `ActionRequest` at once; nothing waits for the viewer.
The viewer answers each request once:

```python
request = viewer.color_by(field={"source": "obs", "key": "cell_type"})
# next cell
request.done          # True once the viewer answered
request.result()      # the outcome (None for most changes; a read's result)
request.step          # {"id": "s4", "label": "Color: cell_type"}: the history step
request.unrecorded    # None: a step was made (or why a change made none)
request.said          # (): what a gene's other name was read as
```

`request.result(timeout=60.0)` waits for the answer (in a browser-tab viewer,
or from a thread of your own). In a notebook widget the answer arrives once
the cell that sent the action has finished, so call it in a later cell; in the
same cell it raises at once and says so. When the viewer did not apply the
action -- a field that does not exist, a category that is not there, a value
out of range -- `result()` raises `cellucid.jupyter.ActionError` with the
viewer's reason (`error.reason`), for example:

```text
ActionError: The viewer did not apply color.by: There is no field "CD8A"; fields like it: CD8, CD8B.
```

A change the viewer applied but recorded no history step for is answered with
why, in `request.unrecorded` (`None` when it made a step, and for a read, which
records none by nature):

| `unrecorded` | Why no step |
| --- | --- |
| `"unchanged"` | It changed nothing: it was so already (coloring by the field the cells are colored by). |
| `"retracted"` | It put back what the step just before it changed, so that step was taken out. |
| `"off"` | The viewer's History settings do not record this kind of change; Undo does not take it back. |
| `"paused"` | The history's recording is paused; Undo does not take it back. |
| `"elsewhere"` | Another history was shown meanwhile. |
| `"no-history"` | The dataset's history has not started yet. |

`result()` then returns the outcome all the same and warns
`cellucid.jupyter.ActionNotRecordedWarning` (a `UserWarning`; `.unrecorded`
names the reason):

```text
ActionNotRecordedWarning: viewer.color_by(...): it changed nothing (it was so already), so no step was recorded.
```

Silence it with
`warnings.filterwarnings("ignore", category=cellucid.jupyter.ActionNotRecordedWarning)`.

**A gene can be named as people name it.** `PD-1`, `CD20` or `HER2` is no
gene's name in most data. Where an action names a gene, the viewer looks such a
name up among the common names of genes and uses the gene your data have; the
history step holds the data's own name. `request.said` says it, and `result()`
warns `cellucid.jupyter.ActionNamesWarning` (`.said`):

```text
ActionNamesWarning: viewer.color_by(...): "PD-1" is "PDCD1" in this dataset.
```

A name of several genes is never guessed: an action that wants one gene raises
`ActionError` with the genes it may be (`error.code == "ambiguous-gene"`), and
in a list of genes the name is left as it is, and said.

If the viewer cannot read the common names (no way to the library), it says that
too: in `request.said`, after the sentence of an `ActionError`, and as `note` in what
`viewer.genes_search(...)` answers. The names your data have work all the same.

**Your actions apply in the order you sent them**, as if each had ended before
the next began, also while the viewer still reads a gene: a color range set
right after `color_by(gene)` is that gene's, and an undo takes back the
coloring. A second `color_by` of the same view directly after the first replaces
it, unless it names something the dataset does not have; with another action
between them (`color_by(A)`, `view_keep()`, `color_by(B)`) both are applied, in
order. A computation runs beside the actions that follow it, so collect its
`result()` before you color by what it adds: until then the field is not there,
and the refusal names the computation still under way. A
session file you push (`viewer.load_session(...)`) is loaded in its place too:
what you ask after it is carried out in the history it brings.

Nothing has to collect a request: an action applies whether or not anyone
waits for it. A refusal nobody collects is still reported -- Cellucid prints
it, in a notebook at the end of the next cell you run:

```text
[Cellucid] viewer.color_by(...) did not take effect in the viewer: There is no field "CD8A"; fields like it: CD8, CD8B.
[Cellucid] The viewer is unchanged. Handle this in code with @viewer.on_command_error.
```

To act on refusals in code, register a hook, which also silences that notice:

```python
rejected = []

@viewer.on_command_error
def record(event):
    rejected.append(event)        # {"command": "action", "requestId": ..., "reason": ...}
```

Record rather than raise: hooks run on the viewer channel's thread, so raising
there only logs the error and drops the event instead of failing your cell.
`event["requestId"]` is the failed request's `request.request_id`. See
{doc}`07_frontend_to_python_events` for the exact records.

## Python conversions kept as their own methods

A few methods turn Python objects into an action's parameters:

| Python method | What it does | Action |
|---|---|---|
| `viewer.push(values, key=None)` | Shows a pandas column or an array as a field: labels, clusters and bools as a categorical, numbers as a continuous field, aligned by obs names | `field.push` |
| `viewer.push_embedding(values, key)` | Shows an array of 2 or 3 coordinates per cell (or a DataFrame indexed by obs names) as an embedding of the cells, kept as one the viewer computed | `embedding.push` |
| `viewer.push_graph(graph, key)` | Shows a symmetric SciPy sparse matrix or square array over every cell (or a DataFrame whose rows and columns are obs names) as a neighbor graph of the cells | `graph.push` |
| `viewer.request_session()` | Asks for the viewer's whole history as a session file ({doc}`10_session_bundles_request_session_bundle`) | (the `requestSessionBundle` command) |
| `viewer.apply_session_to_anndata(adata, request, ...)` | Plans applying a step of that session to an AnnData; `plan.apply()` writes it ({doc}`11_session_bundles_apply_session_to_anndata`) | (none: Python) |
| `viewer.load_session(path)` | Adds a saved session's histories, from a file or its web address, beside the viewer's ({doc}`10_session_bundles_request_session_bundle`) | (the binary `load_session` command) |
| `viewer.replay_session(session, history=, branch=, mapping=)` | Applies the steps of a session of any dataset again, by name, in a new history ({ref}`history-replay-code`) | (the binary `load_session` command, with `replay`) |
| `with viewer.turn(label):` | Makes every action sent inside the block one turn of the history | (`turn` and `turnLabel` on each `action`) |

Diagnostics / utilities:

| Python method | Purpose | Command |
|---|---|---|
| `viewer.act(type, **params)` | Any action, named in data | `action` |
| `viewer.send_message(message)` | Low-level escape hatch; returns `True` (sent) or `False` (queued) | `message["type"]` |
| `viewer.debug_connection()` | End-to-end connectivity report | `ping`, `debug_snapshot` |
| `viewer.stop()` | Freeze the view, stop answering it (a browser-tab viewer: stop its server), unregister hooks, and report any failure | `freeze` |

## The history

Each action a notebook applies is a step of the viewer's history, labeled as
the notebook's (Python or R), beside the person's own steps and an agent's.
`viewer.history_get()` reads it: the histories, the branches, every step with
who took it and what it did, and the step shown now
(`viewer.history_get(all_branches=True)` for every branch). Undo, redo and
jumps are actions too, as the viewer's own buttons do them:
`viewer.history_undo()` and `viewer.history_redo()` answer `{"moved", "head"}`
(`moved` false when there was no step to move to), `viewer.history_jump(step="s3")`
shows any step `history_get()` lists and answers `{"head"}`. They move the
history and record no step, so `request.step` is `None`. Every other part of
the history is an action of the same family (`viewer.history_branch_switch(...)`,
`viewer.history_note_add(...)`, `viewer.history_bookmark_set(...)`, …), as the
State panel and agents use them.

A **turn** groups a notebook's actions: every action sent inside
`with viewer.turn(label):` carries the turn's id (`python-` and 12
hexadecimal digits, which the block yields) and its label, and the State
panel shows those steps as one group, undone together, as it does an agent's
turn. Turns do not nest: opening one inside another raises
{class}`~cellucid.ViewerError`.

```python
with viewer.turn("Mark the T cells") as turn_id:
    viewer.color_by(field={"source": "obs", "key": "cell_type"})
    viewer.highlight_cells(cells=adata.obs["cell_type"] == "T cell", label="T cells")
```

`viewer.history` follows the history as it changes: `last_change` (the
latest `history_changed` event), `history`, `head` and `branch` from it,
`on_change(callback)`, and `read()`, which asks for the history as a session
(`viewer.request_session()`). The whole history travels with the session file
({doc}`10_session_bundles_request_session_bundle`), a saved one is added to
the viewer with `viewer.load_session(path)`, and the state at any of its
steps can be written onto an AnnData
({doc}`11_session_bundles_apply_session_to_anndata`). How the history looks and
works in the viewer: {doc}`../../web_app/m_state_history/index`.

## Message schema (what actually crosses the boundary)

### Commands carry no credentials

The viewer channel is authenticated once, when the viewer opens it, and
belongs to that one viewer, so a command is only its own fields below.
`viewer.send_message({...})` refuses a message that names `viewerId` or
`viewerToken`.

### `action`

```json
{ "type": "action", "requestId": "...", "action": "color.by", "params": { "field": { "source": "obs", "key": "cell_type" } },
  "turn": null, "turnLabel": null }
```

`action` is the action's dotted type; `params` its parameters; `turn` and
`turnLabel` the notebook turn it belongs to (both text inside
`viewer.turn(...)`, both null outside one). The viewer answers with one `action_result` (binary: its outcome as UTF-8 JSON, the
history step `{id, label}` or `null`, and why a change made no step,
`unrecorded`, or `null`, and `said`, what a gene's other name was read as) or one `command_error` carrying the same
`requestId`.

### An `action` with arrays is one binary frame

When the parameters hold arrays -- cells, a column's values -- the action
travels as one binary frame: a little-endian `uint32` header length, the
UTF-8 JSON header (padded with spaces to a multiple of 4 bytes, so the body
starts on a 4-byte boundary and the viewer reads the arrays in place), then
each array's elements, little-endian, one after another:

```json
{ "type": "action", "requestId": "...", "action": "highlight.cells",
  "params": { "color": "#e41a1c" }, "turn": null, "turnLabel": null,
  "arrays": [ { "path": ["cells"], "type": "uint32", "length": 3 } ] }
```

`path` names where the array goes in `params` (keys, and list indices for a
list of objects, ending in a key `params` does not hold); `type` is `uint8`,
`uint16`, `uint32`, `float32` or `float64`. A frame that breaks these rules
closes the channel (1008), as a malformed event does in the other direction.
Two million cells are 8 MB written in one pass.

### `take_files` (sent before an action with `save_to`)

```json
{ "type": "take_files", "requestId": "..." }
```

The files the `action` of the same `requestId` writes come to Python, each as one
binary `action_file` (its name, then its bytes) before the action's answer, and
the browser downloads nothing.

### `requestSessionBundle` (used by `viewer.request_session()`)

```json
{ "type": "requestSessionBundle", "requestId": "..." }
```

Answered by a binary `session_bundle` event (the `.cellucid-session` file of
format 5) or by a `command_error` with the same `requestId`.

### `load_session` (used by `viewer.load_session()` and `viewer.replay_session()`)

One binary frame: the header below, padded the same way, then the
`.cellucid-session` file. `name` is the file's name, without a folder. A session
given by its web address is downloaded by the program: the page gets the bytes.

```json
{ "type": "load_session", "requestId": "...", "name": "my-session.cellucid-session", "replay": null }
```

`replay` is `null` to load the file. To replay it on the dataset shown it is
`{"history": ..., "branch": ..., "mapping": ...}`: which history and branch, by
name or id, and the names to use in place of recorded ones, each `null` for the
default.

Answered by a `session_loaded` event (`{history: {id, name}, head, report}`) or by a
`command_error` with the same `requestId`.

### `freeze` (used by `viewer.stop()`)

```json
{ "type": "freeze" }
```

### `ping` / `debug_snapshot` (internal, used by `viewer.debug_connection()`)

```json
{ "type": "ping", "requestId": "..." }
```

```json
{ "type": "debug_snapshot", "requestId": "..." }
```

## Performance notes

- **Huge cell lists** travel as binary frames, 4 bytes a cell: pass a NumPy
  array (`np.flatnonzero(mask)`) or the mask itself rather than a list for
  millions of cells, so the cells are checked and written in vectorized
  passes.
- **High-frequency actions** (a highlight every mousemove) are not
  recommended: each is a step of the history. Prefer debouncing and batching.
- If you want to drive many interactions, use hooks to *decide* what to do,
  and send actions only when needed.

## Edge cases and footguns

- **Cells are rows**: they refer to row positions of `obs`, not stable cell
  IDs; pass obs names when the order of your object may differ.
- **Fields and categories are names**: a misspelt name is refused by the
  viewer with what it has ("its categories are …").
- **Viewer not displayed yet**: actions wait and are sent when it connects.
- **Viewer stopped**: an action, and `viewer.send_message(...)`, raise
  {class}`~cellucid.ViewerError`.
- **Another dataset shown**: while the person shows a dataset the notebook
  did not open in the viewer, the notebook's actions are refused.
- **Multiple viewers**: make sure you are sending actions to the same
  `viewer` instance whose output you are looking at.

## Troubleshooting

If “nothing happens” when sending actions:

1. Confirm the viewer is displayed and ready (in a new cell):
   ```python
   viewer.state.ready      # None until the dataset has opened
   ```
2. Collect the request: `request.result()` raises with the viewer's reason
   when it refused the action.
3. Run:
   ```python
   viewer.debug_connection()
   ```
   - `channel_connected` False: the viewer has not opened its channel (for a
     browser-tab viewer the report also runs a ping/pong).
4. Check whether the viewer refused actions rather than ignoring them:
   ```python
   viewer.debug_connection()["recent_events"]["command_errors"]
   ```
5. If the channel is connected and nothing was refused, but an action is
   ignored: re-run the cell to create a fresh viewer, which also has the
   newest web app.
6. Use the full guide: {doc}`14_troubleshooting_hooks`

## Next steps

- Viewer → Python events: {doc}`07_frontend_to_python_events`
- Robust callback patterns: {doc}`08_writing_robust_callbacks`
- Full reference: {doc}`16_reference`
