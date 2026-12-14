# Hooks, Selections and Sessions

**Audience:** analysts who want the viewer and R to work together
**What you'll do:** act on an open viewer, react to what you do in it, and
bring a selection or a whole session back to R.

Every viewer has a channel (a WebSocket) to the R session that opened it.
Actions sent before the page has connected wait and go out in order as soon as
it does.

## Actions

Everything a person can do in the viewer -- and everything an agent reads
from it -- is an action of one catalog, and every action is a function of
this package, generated from the catalog (`inst/action_catalog.json`, the
web app's own, with its help page: `?cellucid_highlight_cells`):

```r
viewer <- cellucid_view(seu)

cellucid_color_by(viewer, field = list(source = "obs", key = "seurat_clusters"))
cellucid_highlight_cells(viewer, cells = WhichCells(seu, idents = "B"), color = "#377eb8")
cellucid_cells_visibility_set(viewer, cells = seu$nCount_RNA < 500, visible = FALSE)
cellucid_highlight_clear_all(viewer)
cellucid_camera_reset(viewer, view = "live")
cellucid_mapping_set(viewer, modality = "ADT")   # a Seurat object with an ADT assay
```

Each is one step of the viewer's history, labeled as R's, undone like a
person's click. `cellucid_act(viewer, "color.by", field = ...)` sends any
action named in data (its arguments are written `.viewer` and `.action`, so
no action parameter is partially matched to them). Fields, genes and
categories are named, never positions. Cells are given by name, by 1-based
position, or as `TRUE`/`FALSE` per cell, and travel as original positions in
one binary frame. Every action returns a request, invisibly, at once:

```r
request <- cellucid_fields_list(viewer)
fields <- cellucid_action_result(request)   # in a notebook: in a later cell
request$step                                # the history step a change made
request$unrecorded                          # or why a change made none
```

`cellucid_action_result(request, timeout = 60)` returns the outcome (a read's
result, as lists) or stops with the viewer's reason when it did not apply the
action. A change the viewer applied but recorded no history step for keeps
why in `request$unrecorded` -- `"unchanged"` (it was so already),
`"retracted"` (it put back the step just before it, which was taken out),
`"off"` (the History settings do not record this kind of change),
`"paused"` (recording is paused), `"elsewhere"` (another tracker was shown
meanwhile) or `"no-history"` (the dataset's history has not started) -- and
`cellucid_action_result()` returns its outcome with a warning of class
`cellucid_action_not_recorded` ("cellucid_color_by(): it changed nothing (it
was so already), so no step was recorded."); a read records no step by
nature and warns nothing. A refusal nobody collects arrives as a `command_error` naming its
request (a warning unless a hook handles it). `cellucid_mapping_set()` changes
only the groups it names; the mapping the viewer then shows becomes
`viewer$data_mapping`. An object is served with one
matrix per assay (its `data` layer, else `counts`) and no layers, so the
mapping's `expression` stays `"X"`; change the modality, the graph (`knn`) or
the embeddings instead. A file given by path may hold layers
(`expression = "layer:counts"`).

**Compute in the viewer.** There is one function a Compute method,
`cellucid_compute_<method>()` with the method's id written with underscores
(`cellucid_compute_qc_metrics()`, `cellucid_compute_umap()`,
`cellucid_compute_dpt()`): each has the viewer compute it in the browser, as
scanpy (or Palantir) would, and add it to the dataset it shows
({doc}`../../web_app/h_analysis/14_compute_methods`); nothing is computed in
R. The method reference
({doc}`../../web_app/h_analysis/15_compute_method_reference`), generated from
the viewer's own list of methods, names every one with its options. Each is
one step of the history (a method that needs what the dataset lacks computes
it first, as a step of its own: a UMAP of a raw count matrix computes a gene
selection, PCA and neighbors first):

```r
cellucid_compute_qc_metrics(viewer)
cellucid_compute_qc_flags(viewer, nmads = 5)
request <- cellucid_compute_leiden(viewer, cells = "visible", resolution = 0.5, show = TRUE)
cellucid_action_result(request, timeout = 600)   # its name ("leiden_r0.5"), clusters, modularity, what to cite
cellucid_action_result(cellucid_compute_list(viewer))   # every computed result, by its name and state
```

A pseudotime starts from a **root**: a category of a field, whose earliest
cell the viewer finds on the diffusion map, or one cell of it beside the
category, as its position counted from 1 or its cell name. The cell is sent
as its original position; the category travels with it, so the step replays
on another dataset from that category's earliest cell
({ref}`compute-root`):

```r
cellucid_compute_dpt(viewer, root = list(field = "clusters", category = "Ductal"), show = TRUE)
cellucid_compute_dpt(viewer, root = list(field = "clusters", category = "Ductal", cell = "AGCTTGAAGGTGATAT"),
                     if_exists = "keep")
cellucid_compute_palantir(viewer, root = list(field = "clusters", category = "Ductal"),
                          terminal_states = list(field = "clusters", categories = c("Alpha", "Beta", "Delta", "Epsilon")))
```

`cellucid_compute_price(viewer, method = "leiden")` says what a run would
take before it starts, `cellucid_compute_options(viewer, method = "leiden")`
lists every option of a method (its default, the values it takes, its help),
and `cellucid_compute_cancel(viewer)` stops the one under way. `cellucid_expression_transform_set(viewer, normalize = TRUE,
log1p = TRUE, target = "median")` sets the values the genes are shown in and
the total a gene selection or a PCA normalizes to (`"fixed"`: 10,000;
`"median"`: the median of the cells' totals, kept as a number). Applying the
viewer's session writes the results onto the object (below).

```{figure} ../../../_static/screenshots/r_package/cellucid-view-driven-from-r.png
:alt: Cellucid opened by cellucid_view() on a Seurat object in an R session, after R called cellucid_color_by(viewer, ...) and cellucid_highlight_cells(viewer, ...) on the Ductal cells: the points are colored by clusters with the Ductal cells highlighted, and the Dataset box names the object.
:width: 1440px

`cellucid_view()` on a Seurat object of the Pancreas sample, opened in a
browser tab, after R ran `cellucid_color_by()` on `clusters` and
`cellucid_highlight_cells()` on the Ductal cells. The Dataset box reads *Zarr v2
folder · R*: the object is served from memory by this R session.
```

## The history

Each action R sends is one step of the viewer's history, labeled **R** in the
viewer's **State › History** list, beside the person's own steps and an
agent's. R reads the history and moves it as the viewer's own buttons do:

```r
history <- cellucid_action_result(cellucid_history_get(viewer))
history$head                     # the step shown now
length(history$steps)            # the steps from the first to the one shown
cellucid_history_undo(viewer)    # back one step, as Undo does
cellucid_history_redo(viewer)    # forward again
cellucid_history_jump(viewer, step = "s3")   # show any step history_get() lists
```

`cellucid_history_get(viewer, all_branches = TRUE)` lists every branch, not
only the path to the step shown; each step says what it did (`label`), who
took it (`origin`, with `agent` or `host`), its pseudocode line (`code`), when,
what it changed (`touches`) and whether it no longer applies (`status`,
`note`). Undo,
redo and jumps record no step; their outcome is `head` (and `moved`, false
when there was nothing to move to). The history is changed through the
generated `cellucid_history_*()` functions (`cellucid_history_note_add()`,
`cellucid_history_branch_switch()`, `cellucid_history_turn_undo()`, …), the
same actions the State panel and agents use. How the history works in the
viewer: {doc}`../../web_app/m_state_history/index`.

### Turns

```r
turn <- cellucid_turn(viewer, "Mark the B cells", {
  cellucid_color_by(viewer, field = list(source = "obs", key = "seurat_clusters"))
  cellucid_highlight_cells(viewer, cells = WhichCells(seu, idents = "B"))
})
cellucid_history_note_add(viewer, target = list(turn = turn), text = "B cells by cluster.")
cellucid_history_turn_undo(viewer, turn = turn)   # every step of the turn, at once
```

`cellucid_turn(viewer, label, code)` makes every action sent while `code`
runs one turn of the history: the State panel shows its steps as one group,
labeled `label` and by R, and undoes them together, as it does an agent's
turn. It returns the turn's id (`"r-"` and 12 hexadecimal digits),
invisibly. Turns do not nest; a turn whose code stops on an error closes all
the same.

### What changed, and a session pushed in

```r
cellucid_on(viewer, "history_changed", function(change) message(change$kind, " ", change$head))
cellucid_last_history_change(viewer)   # list(kind, tracker, head, step, branch)

request <- cellucid_load_session(viewer, "pbmc.cellucid-session")
cellucid_load_session_result(request)  # list(tracker = list(id, name), head)
```

The viewer tells every change of its history as a `history_changed` event:
`kind` is `"step"` (a step recorded; `step` is its id), `"moved"` (undo,
redo, a jump, a branch switched to), `"edited"` (a note, a bookmark, a branch
renamed, locked, archived or deleted), `"tracker"` (a tracker started, used,
renamed or removed) or `"loaded"` (a session loaded); `tracker` is the
tracker in use, `head` the step shown and `branch` the active branch.
`cellucid_last_history_change()` returns the latest (`NULL` before the
first).

`cellucid_load_session(viewer, path)` sends a `.cellucid-session` file saved
on the dataset the viewer shows: its trackers are added beside the person's
own, and the viewer shows the file's active tracker, as opening the file in
the viewer does. `cellucid_load_session_result(request, timeout = 60)`
returns what the viewer shows then, or stops with the viewer's reason
(another dataset's session, a damaged file); in a Jupyter notebook, collect
it in a later cell.

## Events

```r
cellucid_on(viewer, "selection", function(event) {
  message(length(event$cells), " cells selected with the ", event$source)
})
cellucid_on(viewer, "click", function(event) str(event))
```

The events are `selection`, `hover`, `click`, `ready`, `data_mapping`,
`command_error`, `action_result` (an action's answer, which also completes its
request), `pong`, `debug_snapshot`, `session_bundle`, `result`,
`result_removed` and `results` (what the viewer made, as
`cellucid_results()` lists it), `color_by` (the field it colors by),
`history_changed` (every change of its history) and `session_loaded` (a
session `cellucid_load_session()` pushed in, loaded); `message` catches every
one of them, before its own handlers, with its kind as `event` (Python's
`on_message`). Any other name is refused, as Python's hooks refuse it: a
misspelt event would never be heard. A handler runs
whenever R is idle; one that fails gives a warning and the others still run.
`cellucid_off(viewer, "hover")` removes a kind's handlers.
`cellucid_wait_event(viewer, "click", timeout = 30, predicate = NULL)` waits
for the next event of a kind (one the predicate accepts) and returns it, as
Python's `viewer.wait_for_event()`; like every wait, it cannot work inside a
Jupyter notebook cell, where a handler does.

Cells are 1-based positions in every event, as the actions take them: a
`selection` gives `cells` and `cell_names`, a `hover` or `click` gives `cell`
and `cell_name`. (Python's events are 0-based, as Python indexes.) `pong` and
`debug_snapshot` answer `cellucid_debug_connection(viewer)`, the report to read
first when a viewer stays blank or does not react; the channel's own
keep-alive pings, every 20 seconds, raise no event.

## A selection back in R

```r
selected <- cellucid_selection(viewer)
selected$cells        # 1-based positions
selected$cell_names   # the object's cell names
sub <- subset(seu, cells = selected$cell_names)
```

A selection of any size arrives at once (millions of cells decode in a fraction
of a second).

## The session

```r
request <- cellucid_request_session(viewer)
session <- cellucid_session_result(request, file = "pbmc.cellucid-session")
cellucid_trackers(session)
tracker <- cellucid_tracker(session)
cellucid_steps(tracker)[, c("id", "branch", "label", "origin")]
```

`cellucid_request_session()` asks the viewer for its whole session -- its
history: every step a person, an agent or R took, each tracker and branch,
its notes, bookmarks and turns, and the state each step leaves (highlights,
colors, filters, annotations, the camera) -- and `cellucid_session_result()`
saves it as a `.cellucid-session` file (session format 4: the whole history,
every tracker and branch with its notes and Recently deleted, without the
conversations; the viewer's **Share…** writes a chosen part of the same) and
returns it read and checked whole: the
one way, in an R console and in a Jupyter notebook (there, collect it in a
later cell: the viewer answers between cells). Open it again in the web app
with the same dataset, under the same dataset id.
`cellucid_session_result()` stops with what to do when the viewer is not open
or does not answer within `timeout` seconds; the request stays open, so it can
be collected again.

A saved file is read with `cellucid_read_session(path)`, which checks it
whole first: a damaged file is refused with "This session file is damaged: "
and what is wrong; a file of format 3, saved by an earlier Cellucid, is
refused with the viewer's own sentence; and a file written by a newer
Cellucid than this package with "This session was written by a newer
Cellucid (X) than this package reads (Y); update the cellucid package to
read it." The history reads as data frames and records, function for
function cellucid-python's `cellucid.history`:

| Function | What it returns |
|---|---|
| `cellucid_trackers(session)`, `cellucid_tracker(session, tracker = NULL)` | Every tracker, one row each (`id`, `name`, `active`, `removed`, `start`, `head`, `active_branch`, `main_branch`, `recording`, `paused_at` (both derived from the tracker's `paused`: `NULL` while it records, else `at`, `by` and `draft`), `steps`, `branches`, `groups`, `created_at`); one tracker by name or id (the active one by default) |
| `cellucid_branches(tracker)`, `cellucid_branch(tracker, branch = NULL)` | Every branch (`id`, `name`, `base`, `tip`, `main`, `locked`, `archived`, `n_notes`, `created_at`); one branch's record |
| `cellucid_groups(tracker)`, `cellucid_group(tracker, group)` | Every group, a named run of consecutive steps of one branch (`id`, `name`, `branch`, `first`, `last`, `steps`, `n_notes`, `created_at`); one group's record by name or id, with its steps' ids |
| `cellucid_steps(tracker, branch = NULL)` | Every step in step order, or a branch's path from the root to its tip: `id`, `branch`, `parent`, `kind` (`root`, `action`, `outside`, `squashed`), `type`, `v` (the version of the action's parameters), `label` (its history row), `sentence` (what it did in full, as the methods paragraph says it), `code`, `origin`, `agent`, `model`, `host`, `turn`, `at`, `status`, `stale`, `bookmark`, `group`, `n_notes` -- the columns of Python's `Tracker.steps` |
| `cellucid_step(tracker, step)`, `cellucid_step_state(tracker, step)` | One step's record (a squashed step's `squashed` says why it was made, who acted and what the replaced steps carried: `carried`, their note ids and bookmarks; a squash in mid-branch keeps the last replaced step's id); the state after it, a named list by state domain |
| `cellucid_step_diff(tracker, a, b, other = NULL)` | What differs between two steps, one row per change (`domain`, `name`, `line`, in the web app's words) |
| `cellucid_stale(tracker)` | The results stale at the head, in path order: `list(step, cause, inputs, reasons)` each (the step it is stale from, the inputs that changed and why, one sentence each), as the web app's history read them when it wrote the file: it compares each input by the part of its value the step read, so a rename never makes a result out of date (`session$stale` holds the records) |
| `cellucid_notes(tracker)`, `cellucid_turns(tracker)`, `cellucid_journal(tracker)` | Every note; every turn (a notebook's or an agent's group of steps); every edit of the history itself |
| `cellucid_methods(tracker, branch = NULL)`, `cellucid_pseudocode(tracker, branch = NULL)` | A branch (main by default) as methods text and as pseudocode, as the web app writes them: the tracker's first note opens the methods; groups are headings in the methods and `# --- QC ---` … `# --- end of QC ---` in the pseudocode; a bookmark is `# Bookmark: <name>` (one a squashed step kept from a merged step adds "(on a step merged into this one)"); a squashed step is said as what it stands for and holds only values |
| `cellucid_conversations(session, tracker = NULL)` | The agent conversations the file kept with a tracker, each with the pictures of its figures (`figures`: id → `list(mime_type, bytes)`) |

`?cellucid_trackers` and `?cellucid_read_session` describe every column and
field. A file shared as its steps only (without the values they leave
behind) reads, but has no states: `cellucid_step_state()` refuses it.

## Writing a step back onto the object

```r
session <- cellucid_read_session("pbmc.cellucid-session")
plan <- cellucid_apply_session(seu, session)   # dry run: one row per change
plan
seu <- cellucid_apply_plan(plan)
cellucid_history_applied(seu)

# Another step, a branch's last step, or the viewer's session, applied at once:
seu <- cellucid_apply_session(seu, session, step = "s5", dry_run = FALSE)
seu <- cellucid_apply_session(seu, session, branch = "Without score", dry_run = FALSE)
seu <- cellucid_apply_session(seu, cellucid_request_session(viewer), dry_run = FALSE)
```

`cellucid_apply_session(data, session, tracker = NULL, branch = NULL,
step = NULL, ..., dry_run = TRUE, overwrite = FALSE, keep_session = FALSE,
timeout = 60)` applies the state one step left -- by default the step the
viewer showed (the active tracker's head); `branch` takes a branch's last
step, `step` any step (on `branch` when both are given) -- to the object it
was saved on. `session` is a session `cellucid_read_session()` read, a file,
or a `cellucid_request_session()` request (collected first; in a notebook, in
a later cell). The rules are cellucid-python's
`apply_cellucid_session_to_anndata()`, row for row: both are held to one
shared expected plan.

**A plan first.** With `dry_run = TRUE` (the default) nothing is written:
the `cellucid_apply_plan` returned lists every change, one row each, in
domain order -- `computed` (an element of what Compute made, below),
`column-renamed`, `categories-renamed`, `categories-merged`,
`field-deleted` (recorded, never applied: the column stays), `user-field` (a
column per field the session made: a factor, or numbers), `gene-set`,
`highlight` (one `TRUE`/`FALSE` column per group,
`cellucid_highlight__<page>__<group>` from the page's name and the group's
label) and `presentation` -- with its `status`:

| Status | Meaning |
|---|---|
| `write` | The object lacks it; applying writes it |
| `unchanged` | The object holds exactly it already |
| `replace` | A column or gene set an earlier apply wrote holds other values, and `overwrite = TRUE` |
| `remove` | An element by a grouping (a PAGA, its groups' sizes, a dendrogram) an earlier apply wrote, whose grouping column this apply replaces or relabels away from the categories it was computed on: taken off the object; `note` says why |
| `not-applied` | Not written; `note` says why (a column the person made, an earlier apply's column without `overwrite`, a deletion, presentation) |

`cellucid_apply_plan(plan)`, or `dry_run = FALSE`, writes the plan all at
once: labels renamed in place (a renamed column's colors and scanpy's records
that name it -- a Marker genes record's `params$groupby`, a dendrogram's
`groupby` and its name `dendrogram_<column>`, PAGA's `groups` and
`<column>_sizes`, an embedding density's `covariate`, the doublet scores'
`batched_by` -- name it by its new name; a record of any other structure is
left as it is), each user-defined field and highlight group a
column of the cell metadata (Seurat `meta.data`, `colData`), the gene sets in
`cellucid$gene_sets` (origin `"session"`) and, each set written or replaced,
one `TRUE`/`FALSE` column of the feature metadata (below). R copies on change: the object
passed in is not changed, and the one returned carries the attribute
`"cellucid_apply_report"`, `list(plan, applied, provenance)`. The report's
`plan` keeps the plan's rows, not the object it was made on, and each apply
replaces the report of the one before, so an object weighs what it holds
whatever applies it took. `cellucid_apply_plan()` refuses a report's plan: make
one with `dry_run = TRUE` to apply again. A plan whose
object changed since it was made is refused: make it again.

A category is named by its label as the viewer shows it: a session's `"2"`
renames a factor level `2`, and its `"true"` a logical column's `TRUE`.

- **Applying again changes nothing.** The same step applied twice gives
  every row `unchanged` or `not-applied`, and `applied` is `FALSE`.
- **A column the person made is never replaced**, whatever `overwrite` says:
  its row says so and the rest applies.
- **Presentation is reported, never applied.** Each other domain whose value
  at the step differs from the tracker's opening (filters, colors, views,
  the camera, analyses, the expression values) is one `presentation` row:
  how the data was shown, not the data.
- **What Compute made is written where R keeps that kind of data, and the web
  app reads it back from there**: save the object with `saveRDS()`, open the
  `.rds` in the browser (or with `cellucid_view("object.rds")`), and every
  element below is where the session showed it
  ({doc}`../../web_app/b_data_loading/17_open_r_objects`). `cellucid_view(object)`
  and `cellucid_prepare()` write a Cellucid-ready AnnData of the object
  instead: its cell and gene columns, its reductions, one neighbor graph with
  its record, and the columns' colors; the other records and the gene tables
  stay in the object. A session names
  the results of the computations its dataset was shown with and carries
  their values when it was saved with them (the Share dialog's **Results**,
  and **Intermediates** for a neighbor graph or a PCA). Each element is one
  `computed` row, named `slot/key`, written by its structure, from one table
  shared with the web app and cellucid-python (no method is computed in R):

  | Element | Seurat | SingleCellExperiment |
  |---|---|---|
  | A cell column: a clustering, a propagated labeling or a reference mapping's labels (a factor), QC's numbers, a score, a layout's quality, a purity, a LISI, an enrichment's change or a mapping's confidence (doubles), QC's whole numbers (integers), a flag (logicals: QC's, `predicted_doublet`, an agreement, an enrichment's call; `NA` where a cell has none) | `meta.data` | `colData` |
  | A gene column: QC's per-gene numbers, a gene selection and its statistics | the assay's feature metadata; a gene selection also its `VariableFeatures()` when the assay holds none of its own | `rowData` (of the experiment or of an altExp) |
  | An embedding or latent space `X_<name>` | the reduction `<name>`, the key without `X_` (`X_pca` is `pca`, `X_umap_2d` `umap_2d`) | the `reducedDim` under scater's name (`X_pca` is `PCA`, `X_umap` `UMAP`, `X_tsne` `TSNE`), else the key without `X_` (`X_draw_graph_fa` is `draw_graph_fa`, `X_draw_graph_fa_3d` `draw_graph_fa_3d`) |
  | An embedding or latent space without `X_` (`DM_EigenVectors`, `scanvi`) | the reduction of its own name, read back under its key by the object's record of what an apply wrote | the `reducedDim` of its own name, read back the same way |
  | PCA's loadings and variance | the reduction's `feature.loadings` (the genes it used) and `stdev` | the reducedDim's `"rotation"` and `"percentVar"` attributes |
  | A graph | a `Graph` in `graphs` | a `colPair` |
  | A record (`neighbors`, `pca`, `hvg`, `outlier_thresholds`, `tsne`, `draw_graph`, `umap_density_params`, `scrublet`, `cell_cycle`, `<labels>_vs_<reference>_agreement`, `<condition>_enrichment`, `ingest`, …); a `None` in it (a density's `covariate` over every cell) is kept as `NULL` | `misc` | `metadata(x)` |
  | Cells a result names (condition enrichment's index cells `<condition>_enrichment_index`, Palantir's waypoints) | `misc`: cell names | `metadata(x)`: cell names |

  A result of one modality of a dataset of several (a Seurat object's
  assays, a SingleCellExperiment's main experiment and altExps) goes to that
  modality: its gene columns to its feature metadata, its reduction to its
  assay. An R object has one cell frame, so a modality's cell column is
  `<key>_<modality>` there (`total_counts_rna`, Seurat's own `nCount_RNA`
  convention), where cellucid-python writes `mod['rna'].obs['total_counts']`;
  a reduction or record of a modality other than the default one is
  `<name>_<modality>`. An element of a modality the object does not have, or
  on the genes of a raw matrix (which an R object does not have), is
  `not-applied` and says why. A cell outside the cells a result was computed
  on is `NA` in a column, a row of `NaN` in an embedding, and has no edge.
  PCA's loadings and record go with its scores: when the scores are not
  applied, neither are they. A key the object holds that Cellucid did not
  write is never replaced, nor one it holds in another letter case (its row
  names it). A result the file holds as its recipe only is `not-applied`, and
  its note says how to get its values. An embedding or a graph
  `cellucid_push_embedding()` or `cellucid_push_graph()` gave the viewer is
  always in the session with its values and is written the same way. A
  SummarizedExperiment and a data frame hold no embedding and no graph:
  those rows say so. `cellucid_computed_applied(object)` lists the results an
  object holds, each with its recipe; `session$computed` what the file
  carries. The rules are cellucid-python's
  ({doc}`../../python_package/e_jupyter_hooks/11_session_bundles_apply_session_to_anndata`).
- **A trajectory is written by the same rule**:

  | Result | Seurat | SingleCellExperiment |
  |---|---|---|
  | Diffusion map `X_diffmap` | reduction `diffmap` | reducedDim `DiffusionMap` (scater's name) |
  | Palantir's `DM_EigenVectors`, `DM_EigenVectors_multiscaled` | reductions of those names | reducedDims of those names |
  | Fate probabilities `palantir_fate_probabilities` | a reduction; the terminal states' names in its `misc$columns` (Seurat names the columns by the key) | a reducedDim whose `colnames` are the terminal states |
  | Gene trends `gene_trends_<lineage>` | `misc$gene_trends_<lineage>`, genes by the pseudotime's bins | a matrix column of `rowData` |
  | Eigenvalues `diffmap_evals`, `DM_EigenValues` | `misc` | `metadata(x)` |
  | Root `iroot` | `misc$iroot`: the root's row among the cells, **counted from 0** (scanpy's value) | `metadata(x)$iroot` |
  | Waypoints `palantir_waypoints` | `misc`: cell names | `metadata(x)` |
  | PAGA `paga`, `<groups>_sizes` | `misc`; `connectivities` and `connectivities_tree` as `dgRMatrix` (scanpy keeps them by row) | `metadata(x)` |
  | Dendrogram `dendrogram_<groups>` | `misc` | `metadata(x)` |

  `iroot` is 0-based because it is scanpy's. In R, the root cell is
  `colnames(x)[metadata(x)$iroot + 1]`. An array of one value inside a record
  keeps its dimension (`array(x, 1)`), so it is told from a single value.
  A PAGA graph is by the categories of its grouping column: it is written
  only where that column, as the apply leaves the object, still has those
  categories in order (a category renamed in the session counts as itself,
  whether this apply renamed it or an earlier apply of the same session did;
  a column renamed takes it along, under its new name).
  When the grouping was not applied, the object has no such column, or two
  categories were merged, the rows for `paga` and its sizes are
  `"not-applied"` and say why ("…; Compute it again on the column as it is
  now."). One an earlier apply wrote is held to the same rule: the apply
  that replaces or relabels its column (a cut's `leiden_R` with
  `overwrite = TRUE` over the sub-clustering's) takes it off the object,
  its row `"remove"` with the same why. A dendrogram follows its grouping the
  same way. A modality's graph of groups is held to the object's
  `<groups>_<modality>` column's categories, in order.
  Read back (`cellucid_view()`, `cellucid_prepare(data = )`, or the `.rds`
  opened in the browser), every reduction comes back under the key it was
  written from: `DiffusionMap` is `X_diffmap`, and `DM_EigenVectors` stays
  `DM_EigenVectors` (the object's own record says which reductions an apply
  wrote). A reduction whose columns carry a table's names (the fate table) is
  an obsm data frame, and each of its columns is a field of the cells,
  `palantir_fate_probabilities[Beta]`; any obsm column is such a field
  (`X_pca[3]` is column 3 counted from 0, scanpy's PC4), and a session that
  colors by one applies to an object that has that column of that reduction
  ({ref}`obsm-columns-as-fields`).
- **Marker genes results are written as scanpy keeps them.** Each Marker
  genes result the step shows is written under `rank_genes_groups` (the next
  `rank_genes_groups_2`, …, past a key the object holds of its own) in `misc`
  or `metadata(x)`: a list of `params` (scanpy's words), `names`, `scores`,
  `logfoldchanges`, `pvals` and `pvals_adj` (data frames, as R holds scanpy's
  record arrays: one column a tested group, one row a gene, each group's genes
  by score, best first) and `pts` / `pts_rest`. One `analysis-result` row
  each: `unchanged` when the object holds the same record from an earlier
  apply, `replace` with `overwrite = TRUE`, `not-applied` with the reason.
  Each written is recorded in `cellucid$analyses`.
- **Each apply that writes is recorded.** One provenance record is appended
  to `cellucid$history_applied` (Seurat `misc$cellucid`;
  `metadata(x)$cellucid`): the session's SHA-256, the tracker, branch and
  step, when, the package and its version, the columns it wrote, what it
  renamed, what it did not apply, and the expression values the genes were
  shown in at the step (`expression`: `list(normalize, log1p, target)`,
  `target` being `list(rule, sum, cells)`: `"fixed"` with 10,000, or
  `"median"` with the median it was taken as and its cells; `NULL` when the
  session holds none) -- what the person looked at, recorded and never
  applied: the object's expression values stay as stored, and
  `NormalizeData()` (`scale.factor = 1e4`) gives normalized and log1p
  together. `cellucid_history_applied(seu)` reads
  them, oldest first; `keep_session = TRUE` also keeps the session file
  itself (base64), so the history can be rebuilt from the object alone.
  cellucid-python's `uns['cellucid']['history_applied']` holds the same
  records.
  The web app's record of what saves into a Zarr folder in place wrote
  (`in_place`) belongs to that folder: the apply drops it from the object it
  writes. Saving into a folder in place is the web app's (Chrome, Edge); the
  package writes a whole copy.
- **Gene sets mark their genes.** Each set written or replaced is one
  `TRUE`/`FALSE` column, `cellucid_gene_set__<name>`, of the feature
  metadata of the gene axis the step's data mapping reads: the assay's for a Seurat
  object (`meta.features`, or an Assay5's `meta.data`), `rowData()` of the
  main experiment, or of the `altExp()` the mapping names, for a
  SingleCellExperiment or SummarizedExperiment (a data frame has none).
  `TRUE` on each row whose gene, as the mapping names genes, the set lists;
  a gene the object does not have is left out, with a warning. The name is
  cellucid-python's: the set's name with each run of characters other than
  ASCII letters and digits one `_`, trimmed (`gene_set` when nothing is
  left), `_2`, `_3` on a clash, given over every set of the step in order. A
  mapping that reads no expression gets no column, and neither does one that
  reads the raw matrix's genes (an AnnData's `raw.var`, where
  cellucid-python and the browser's copy put them): R's readers present one
  matrix per modality and no raw matrix, so no session saved on an R object
  reads it, and a session saved on an AnnData whose step does keeps its sets
  in the record, with a warning that says why, as its computed `raw.var`
  elements are not applied. A set an earlier apply wrote and
  that is replaced (`overwrite = TRUE`) has its column replaced in place; a
  column of that name beside a set no apply wrote is the object's own and is
  never replaced (a warning says so). A set the step no longer holds gets no
  row: its record and column stay. The columns are not rows of the plan; the
  shared fixture pins them (`apply.sequence[].var_columns`), as it pins the
  web app's **Save AnnData with this state…**.
- **Colors go with the columns**, where the object keeps what an AnnData
  keeps in `uns` (Seurat `misc`, `metadata(x)` -- as zellkonverter carries
  `uns` -- or a data frame's attributes), under Scanpy's name,
  `<column>_colors`: a categorical field gets the colors it is shown in, one
  `#rrggbb` a level in the factor's order, every level, used or not (in the
  view in focus at the step, a level's color the person or an agent chose,
  else its `palette` -- a field made from highlight pages opens in its pages'
  colors -- else Cellucid's own category colors); any other column written
  gets none (colors left under its name described
  another column and are removed). A column of the object (a factor, such as
  `seurat_clusters`) recolored in the view in focus gets the colors it is
  shown in too, under its name after the step's renames and in its levels'
  order after the step's relabels: a level's color the person or an agent
  chose, else the color it opens with -- its own `<column>_colors` as the
  viewer draws them (`#rrggbb` in lowercase), when there is one a level,
  else Cellucid's -- one `column-colors` row of the plan each (`unchanged`
  when the object holds them already; `not-applied`, saying why, for a
  column that is not a factor or one with none of the levels recolored). A
  renamed column carries its colors (a
  character vector; another form is removed), merged levels keep their first
  level's color (colors that did not cover the levels are removed), a text
  column relabeled loses them, and a column left as it is keeps them. The
  rule is cellucid-python's ({ref}`apply-column-colors`); `cellucid_pull()`
  of a session file writes a field's colors the same way, under the column
  name it writes, and `cellucid_pull()` from a live viewer writes a
  categorical field with the colors its view in focus shows it in (the
  viewer's result carries them).
- **The priority-order column is never touched.** A plan that would write,
  rename or replace the cell-metadata column `cellucid_original_position`
  (each cell's original position in a store written in priority order) is
  refused before anything is written, dry runs included.
- **Only what the chosen step needs is checked**, before anything is written:
  the cell count, the dataset id (the one the object was shown under:
  `dataset_id =` when a viewer was given another id than the one the object
  declares -- `cellucid_apply_session(object, request)` names it itself for
  an object declaring the id the viewer's data declared -- else the one its
  cellucid record names, when it names one), the data mapping the session was saved with and its gene count, the
  cells' order when the object has the embedding the session names (a
  cell-order digest of its stored values), or, for a session saved on a
  dataset shown with no stored embedding, by the cells' names (`colnames()`:
  an object whose cells were reordered or renamed is refused, saying the cell
  names differ), and the obs columns and genes the step's state uses.
- **An object of a file's cells takes a session saved on that file**, whose
  obsm keys it names with `X_` or without. The object holds each key as the
  reduction (or `reducedDim`) the table above writes it as: `X_umap_2d` as
  `umap_2d`, `X_umap` as `umap` or scater's `UMAP` (or as `X_umap` itself,
  zellkonverter's name, which is read as that key), and Suo's latent `scanvi`
  as `scanvi`. Read alone, as `cellucid_view()` reads it, a reduction
  `<name>` is `X_<name>`; read for a session, it is the key the session names
  that it is written as, so `scanvi` is the session's latent space `scanvi`,
  and the same holds for an embedding the session shows, the one its cell
  order is digested on, and a field `scanvi[3]`. A key the reduction is read
  as wins: a session naming both `X_scanvi` and `scanvi` (two arrays of its
  file) finds the object's one `scanvi` as `X_scanvi`, and `scanvi` absent.
  cellucid-python applies the same session to the file itself, under the
  same keys.
- **An object anndataR made from an AnnData applies.** cellucid-r itself
  reads no AnnData into an R object; Bioconductor's anndataR does
  (`anndataR::read_h5ad("atlas.h5ad", as = "SingleCellExperiment")` or
  `as = "Seurat"`). Its `LinearEmbeddingMatrix` reduced dimension (`X_pca`
  with its loadings) and the JSON text an AnnData keeps Cellucid's records as
  are read as what they say, by the apply, `cellucid_prepare()` and
  `cellucid_view()`. Two limits are anndataR's own (1.2.3): it leaves out the
  byte-shuffled arrays of a Zarr format 2 store, so give it an `.h5ad` or Zarr
  format 3; and it reads a Marker genes record's tables as plain lists, which
  scanpy no longer reads as its record once the object is written out again.

A step's state knows the cells the viewer had open then: a cell outside them
is `NA` in a highlight column and in a field's, never "not selected". A
session shared as its steps only cannot be applied. An object read from a
Cellucid-ready store in its stored priority order is refused until
`cellucid_restore_original_order()` puts its cells back. If `cellucid_view()`
was given arguments that change what is shown (`embeddings`, `obs`,
`modalities`, …), pass the same ones after the session.
