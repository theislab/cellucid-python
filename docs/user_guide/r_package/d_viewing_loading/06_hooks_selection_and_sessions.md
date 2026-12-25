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
cellucid_camera_reset(viewer, view = "View 1")
cellucid_mapping_set(viewer, modality = "ADT")   # a Seurat object with an ADT assay
```

Each is one step of the viewer's history, labeled as R's, undone like a
person's click. The argument after `viewer` is what the action is about, the first
it requires, as in Python: `cellucid_color_by(viewer, "seurat_clusters")`. What an action
does not require is given by its whole name, `cellucid_field_duplicate(viewer, "leiden",
name = "mine")`: a value without one stops and says which names there are.
`cellucid_act(viewer, "color.by", field = ...)` sends any
action named in data (its arguments are written `.viewer` and `.action`, so
no action parameter is partially matched to them). Fields, genes and
categories are named, never positions; `field = "seurat_clusters"` alone is
that column of the cells. Cells are given by name, by 1-based
position, as `TRUE`/`FALSE` per cell, or as `cellucid_selection(viewer)`, and
travel as original positions in one binary frame. Positions or `TRUE`/`FALSE` that
name their cells are read by the names, in any order. Every action returns a request, invisibly, at once:

```r
request <- cellucid_fields_list(viewer)
fields <- cellucid_action_result(request)   # in a notebook: in a later cell
request$step                                # the history step a change made
request$unrecorded                          # or why a change made none
request$said                                # what a gene's other name was read as
```

`cellucid_action_result(request, timeout = 60)` returns the outcome (a read's
result, as lists) or, when the viewer did not apply the action, stops with an
error of class `cellucid_action_refused`: its `reason` is the viewer's words,
its `code` the rule the action broke (`"no-such-field"`, or the protocol's
`"protocol-action-type"`) and its `kind` the kind of refusal (`"no-target"`,
`"bad-params"`, ...), each `NULL` when the viewer named none. Tell refusals
apart by `code`: `tryCatch(cellucid_action_result(request), cellucid_action_refused = function(e) e$code)`.
The `command_error` event carries the same `code` and `kind`. One code is no
refusal: `"viewer-answer-not-sent"` says that the viewer carried the action out and
could not send its answer. A change the viewer applied but recorded no history step for keeps
why in `request$unrecorded` -- `"unchanged"` (it was so already),
`"retracted"` (it put back the step just before it, which was taken out),
`"off"` (the History settings do not record this kind of change),
`"paused"` (recording is paused), `"elsewhere"` (another history was shown
meanwhile) or `"no-history"` (the dataset's history has not started) -- and
`cellucid_action_result()` returns its outcome with a warning of class
`cellucid_action_not_recorded` ("cellucid_color_by(): it changed nothing (it
was so already), so no step was recorded."); a read records no step by
nature and warns nothing. A gene can be named as people name it: `PD-1` in an
action is read as `PDCD1` where your data have that, the history step holds the
data's own name, and `cellucid_action_result()` says so in a message of class
`cellucid_action_names` ("cellucid_color_by(): "PD-1" is "PDCD1" in this
dataset."; the sentences are in `request$said`). A name of several genes is
never guessed: an action that wants one gene stops with the genes it may be
(`code` `"ambiguous-gene"`), and in a list of genes the name is left as it is,
and said. If the viewer cannot read the common names (no way to the library), it
says that too, after the sentence of a refusal as well, and `cellucid_genes_search()`
answers it as `note`; the names your data have work all the same. A refusal nobody
collects arrives as a `command_error` naming its request (a warning unless a hook
handles it; in a Jupyter notebook, where the viewer is heard between cells, the
warning comes once, with the next call that
names the viewer, and not at all when `cellucid_action_result()` has collected the
refusal by then). `cellucid_mapping_set()` changes
only the groups it names; the mapping the viewer then shows becomes
`viewer$data_mapping`. Its `log1p` says how the values of the matrices it names
are read, and leaves the others:
`cellucid_mapping_set(viewer, log1p = list(list(matrix = "X", values = "log1p")))`,
with a `base` where it is not e, `"stored"` for values that are not logged, and
`"automatic"` for what the file says. An object is served with each assay's `data` layer as
`X` (else its `counts`), the `counts` beside it, and the layers you named in
`layers =`: `expression = "layer:counts"` colors by the counts. The methods of
**Compute** that need counts find them without this.

**In the order you write them.** The commands of one R session act as if each
had ended before the next began, also while a gene is still being read: a
coloring by a gene followed at once by its color range gets both, and an undo
right after a coloring takes back that coloring. Of two colorings of the same view
in a row, the newer replaces the older, unless it names something the dataset
does not have; with another command between them (color by one gene, keep the
view, color by another), both are applied, in order. A computation runs beside
the commands that follow it, so collect its answer with
`cellucid_action_result()` before you color by what it adds: until then the
field is not there, and the refusal names the computation still under way.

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

`cells` is what a method is computed on: `"all"`, `"visible"`,
`"page:Monocytes"` or `list(field = "cell_type", categories = list("CD14 monocyte"))`.
Left out, it is the cells the view in focus shows while it hides any, else every
open cell; a page or some categories are the visible cells of them in the same
way, and `"all:page:Monocytes"`, or `among = "all"` beside the categories, is
every one ({ref}`which-cells-a-run-takes`). The analyses' `options` take the same
values.

**Your own neighbors, in a file that has a graph.** Each step left to Automatic
reads the graph the viewer has **mapped**, which is the one the file stores
until another takes its place. Compute yours with `show = TRUE` and it does, or
name it in each step; its result says in `notes` when the next steps read
another ({ref}`compute-neighbors`):

```r
cellucid_compute_neighbors(viewer, n_neighbors = 30, key_added = "k30", show = TRUE)
umap <- cellucid_compute_umap(viewer, show = TRUE)             # of the 30 neighbors
cellucid_compute_leiden(viewer, graph = "connectivities")      # of the graph the file stores
cellucid_action_result(umap)$reads                             # what it was computed from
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

**Labels of your own** are named like any column of the cells: a field you
pushed, one made from highlight pages, a merged or a duplicated one
({ref}`compute-own-fields`). Push clusters from R, then compute by them:

```r
cellucid_push(viewer, sce$my_clusters, "my_clusters")
cellucid_compute_paga(viewer, groups = "my_clusters", show = TRUE)
```

`cellucid_action_result(request)$matched` says how a push was matched to the
cells: `"name"` for a named vector or a matrix with row names, `"position"` for
one value per cell in order. Values of another object of as
many cells fit by position, and only you can tell that they are of these: name
them where the two may differ.

**Two conditions, across samples** (Milo). Name the field and the two
conditions, the reference and the one tested over it, and the field that says which sample each cell
is from. Where one donor gave cells of both, `paired = TRUE` compares the two
within each such donor and leaves the others out
({doc}`../../web_app/h_analysis/14_compute_methods`):

```r
request <- cellucid_compute_condition_enrichment(viewer,
  condition = list(field = "organ", reference = "Bone_marrow", test = "Liver"),
  sample_key = "sample_ID", paired = TRUE)
cellucid_action_result(request, timeout = 600)   # neighborhoods tested and changed, samples in both, samples left out
```

**The activity of pathways and transcription factors.** Name a network of the
library ({doc}`../../web_app/h_analysis/20_gene_set_library`), or hand over your
own, a table's file or a list of edges under a name ({ref}`compute-ulm`):

```r
request <- cellucid_compute_ulm(viewer, network = "collectri-human", show = TRUE)
cellucid_action_result(request, timeout = 600)   # the factors scored, how many of the network's genes were found, what to cite
cellucid_compute_ulm(viewer, tmin = 2, network = cellucid_library_file("my_network.csv"))
cellucid_compute_ulm(viewer, tmin = 2, network = list(name = "typed", edges = list(
  list(source = "TNFa", target = "NFKBIA", weight = 1), list(source = "TNFa", target = "CXCL8", weight = 0.8)
)))
```

**Cell types, by a CellTypist model.** Name a model of the library, or hand over
the `.pkl` of your own with `cellucid_library_file()`: it is read for its numbers
and names, and nothing in it is run ({ref}`compute-celltypist`):

```r
request <- cellucid_compute_celltypist(viewer, model = "celltypist-immune-all-low", over_clustering = "leiden", show = TRUE)
cellucid_action_result(request, timeout = 600)   # the clusters voted on, how many of the model's genes the data hold, what to cite
cellucid_compute_celltypist(viewer, model = cellucid_library_file("my_model.pkl"), if_exists = "keep")
```

**The ligands and receptors the types express together.** The rows are LIANA's;
`cellucid_compute_interactions()` reads the strongest, or how many each two types
have ({ref}`compute-liana`):

```r
cellucid_compute_liana(viewer, groupby = "majority_voting")
request <- cellucid_compute_interactions(viewer, source = "Classical monocytes", target = "CD16+ NK cells", top = 10)
cellucid_action_result(request, timeout = 600)$rows
```

**The copy number of a tumor's cells.** Name the field of the cell types and those
that are surely normal ({ref}`compute-copy-number`):

```r
request <- cellucid_compute_copy_number(viewer,
  reference = list(field = "cell_type", categories = c("T cell", "Macrophage", "Fibroblast")),
  groupby = "cell_type", show = TRUE)
cellucid_action_result(request, timeout = 600)   # windows, chromosomes, normal cells, how many genes have a position, what to cite
```

**Marker genes, then what they have in common.** An analysis is set, then run,
in the Analysis panel. Enrichment reads the panel's Marker genes (or
Differential expression) result
({doc}`../../web_app/h_analysis/21_analysis_mode_enrichment`); its gene sets are
an entry of the library or your own:

```r
cellucid_analysis_markers_set(viewer, options = list(groupBy = "clusters"))
cellucid_analysis_run(viewer, analysis = "markers")
cellucid_analysis_enrichment_set(viewer, options = list(method = "gsea", geneSets = "reactome-human"))
request <- cellucid_analysis_run(viewer, analysis = "enrichment")
cellucid_action_result(request, timeout = 600)   # the strongest sets of each group, what they were read from, what to cite

cellucid_analysis_enrichment_set(viewer, options = list(geneSets = cellucid_library_file("my_sets.gmt")))
cellucid_analysis_enrichment_set(viewer, options = list(geneSets = list(
  name = "typed", sets = list(list(name = "T cells", genes = c("CD3D", "CD3E")))
)))
```

Enrichment reads gene programs too: which genes move together, then what each
program is. `source` says so, and `programs` names a result where there are
several:

```r
request <- cellucid_compute_gene_programs(viewer, n_programs = 10)
cellucid_action_result(request, timeout = 1800)  # each program's best genes, how firmly they are found, where to color by them
cellucid_analysis_enrichment_set(viewer, options = list(source = "programs", geneSets = "hallmark-human"))
cellucid_analysis_run(viewer, analysis = "enrichment")
```

`cellucid_compute_price(viewer, method = "leiden")` says what a run would
take before it starts. Its `ms` is the time most runs take; where the data decide
how long a run goes on, `most_ms` is the most it can take and `most_why` says why
that shows only as it runs. `cellucid_compute_options(viewer, method = "leiden")`
lists every option of a method (its default, the values it takes, its help),
and `cellucid_compute_cancel(viewer)` stops the one under way. `cellucid_expression_transform_set(viewer, normalize = TRUE,
log1p = TRUE, target = "median")` sets the values the genes are shown in and
the total a gene selection or a PCA normalizes to (`"fixed"`: 10,000;
`"median"`: the median of the cells' totals, kept as a number). Applying the
viewer's session writes the results onto the object (below).

**A figure, a table or a picture in a file.** What the viewer writes goes to the
browser's downloads. Say `save_to` and it is written where your script runs instead:

```r
figure <- cellucid_figure_export(viewer, save_to = "figures/umap.svg")
markers <- cellucid_analysis_export(viewer, analysis = "markers", save_to = "tables/markers.csv")
picture <- cellucid_view_picture(viewer, width = 1600L, height = 1200L, save_to = "umap.png")
cellucid_action_result(figure)$saved   # the file's path, from the root
```

`save_to` is a file's path (its folders are made, a file there is replaced, and its
ending chooses the `format` where the function takes one) or a folder, for the file
under the viewer's name for it. The functions that take it, and what happens without
an ending or on a full disk (here an error of class `cellucid_write_error`), are as
{ref}`in Python <keep-a-picture-of-a-view>`. Without `save_to` a picture is in the
answer, as base64 (`$png`).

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
cellucid_last_history_change(viewer)   # list(kind, history, head, step, branch)

request <- cellucid_load_session(viewer, "pbmc.cellucid-session")
cellucid_load_session_result(request)  # list(history = list(id, name), head)

request <- cellucid_replay_session(viewer, "other_donor.cellucid-session")
cellucid_load_session_result(request, timeout = 600)$report
```

The viewer tells every change of its history as a `history_changed` event:
`kind` is `"step"` (a step recorded; `step` is its id), `"moved"` (undo,
redo, a jump, a branch switched to), `"edited"` (a note, a bookmark, a branch
renamed, locked, archived or deleted), `"history"` (a history started, used,
renamed or removed) or `"loaded"` (a session loaded); `history` is the
history in use, `head` the step shown and `branch` the active branch.
`cellucid_last_history_change()` returns the latest (`NULL` before the
first).

`cellucid_load_session(viewer, session)` sends a `.cellucid-session` file (its
path, its web address, or what `cellucid_read_session()` returned for it) saved
on the dataset the viewer shows: its histories are added beside the person's
own, and the viewer shows the file's active history, as opening the file in
the viewer does. What you ask of the viewer after it is carried out in that
history. `cellucid_load_session_result(request, timeout = 60)`
returns what the viewer shows then, or stops with the viewer's reason
(another dataset's session, a damaged file), as a `cellucid_viewer_error` with
the `code` and `kind` the viewer named (`"viewer-load-refused"` where it named
none); in a Jupyter notebook, collect it in a later cell. A file at a web
address is downloaded by R, so a host that lets no web page read its files serves
it too; an address that gives no session stops with the code `"session-address"` or
`"session-download"`, and its message never repeats the address, which can hold
a key. To open a session with its own dataset, follow its link in the browser
({ref}`a-link-that-opens-a-session`).

`cellucid_replay_session(viewer, session, history, branch, mapping)` applies the
steps of a session again on the dataset the viewer shows, which need not be the
one they were recorded on: each step by name, in a new history. Its result has
the `report` of every step too: whether it was applied, why it did not match, and
what to check. The results in a folder without a window are the command line's
`cellucid replay` ({ref}`history-replay-code`).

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
session `cellucid_load_session()` or `cellucid_replay_session()` pushed in, loaded or
replayed); `message` catches every
one of them, before its own handlers, with its kind as `event` (Python's
`on_message`). Any other name is refused, as Python's hooks refuse it: a
misspelt event would never be heard. A handler runs
whenever R is idle; one that fails gives a warning and the others still run. In
a notebook, what a handler prints, says with `message()` or warns appears under
the viewer.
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
cellucid_histories(session)
history <- cellucid_history(session)
cellucid_steps(history)[, c("id", "branch", "label", "origin")]
```

`cellucid_request_session()` asks the viewer for its whole session -- its
history: every step a person, an agent or R took, each history and branch,
its notes, bookmarks and turns, and the state each step leaves (highlights,
colors, filters, annotations, the camera) -- and `cellucid_session_result()`
saves it as a `.cellucid-session` file (session format 5: every history of
the dataset, each branch with its notes and Recently deleted, without the
conversations; the viewer's **Save…** writes a chosen part of the same) and
returns it read and checked whole: the
one way, in an R console and in a Jupyter notebook (there, collect it in a
later cell: the viewer answers between cells). Open it again in the web app
with the same dataset, however it is opened.
`cellucid_session_result()` stops with what to do when the viewer is not open
or does not answer within `timeout` seconds; the request stays open, so it can
be collected again. The error's class is `cellucid_viewer_error`, and its
`code` names the reason (`"viewer-timeout"`, `"viewer-stopped"`, `"host-other-release"`,
`"viewer-not-answered"` in a notebook cell that asked too early); a session the
viewer could not send has the `code` and `kind` the viewer named, else
`"viewer-session-refused"`.

A saved file is read with `cellucid_read_session(path)`, which checks it
whole first: a damaged file is refused with "This session file is damaged: "
and what is wrong; a file of another session format than 5 is
refused with the viewer's own sentence; and a file written by a newer
Cellucid than this package with "This session was written by a newer
Cellucid (X) than this package reads (Y); update the Cellucid package to
read it." Each refusal is an error of class `cellucid_session_error` whose
`code` names the rule the file breaks, the web app's and `cellucid-python`'s
code for the same file (`"session-chunk-twice"`, `"bundle-signature"`,
`"session-newer"`). The history reads as data frames and records, function for
function `cellucid-python`'s `cellucid.history`:

| Function | What it returns |
|---|---|
| `cellucid_histories(session)`, `cellucid_history(session, history = NULL)` | Every history, one row each (`id`, `name`, `active`, `removed`, `start`, `head`, `active_branch`, `main_branch`, `recording`, `paused_at` (both derived from the history's `paused`: `NULL` while it records, else `at`, `by` and `draft`), `steps`, `branches`, `groups`, `created_at`); one history by name or id (the active one by default) |
| `cellucid_branches(history)`, `cellucid_branch(history, branch = NULL)` | Every branch (`id`, `name`, `base`, `tip`, `main`, `locked`, `archived`, `n_notes`, `created_at`); one branch's record |
| `cellucid_groups(history)`, `cellucid_group(history, group)` | Every group, a named run of consecutive steps of one branch (`id`, `name`, `branch`, `first`, `last`, `steps`, `n_notes`, `created_at`); one group's record by name or id, with its steps' ids |
| `cellucid_steps(history, branch = NULL)` | Every step in step order, or a branch's path from the root to its tip: `id`, `branch`, `parent`, `kind` (`root`, `action`, `outside`, `squashed`), `type`, `v` (the version of the action's parameters), `label` (its history row), `sentence` (what it did in full, as the methods paragraph says it), `code`, `origin`, `agent`, `model`, `host`, `turn`, `at`, `status`, `stale`, `bookmark`, `group`, `n_notes` -- the columns of Python's `History.steps` |
| `cellucid_step(history, step)`, `cellucid_step_state(history, step)` | One step's record (a squashed step's `squashed` says why it was made, who acted and what the replaced steps carried: `carried`, their note ids and bookmarks; a squash in mid-branch keeps the last replaced step's id); the state after it, a named list by state domain |
| `cellucid_step_diff(history, a, b, other = NULL)` | What differs between two steps, one row per change (`domain`, `name`, `line`, in the web app's words) |
| `cellucid_stale(history)` | The results stale at the head, in path order: `list(step, cause, inputs, reasons)` each (the step it is stale from, the inputs that changed and why, one sentence each), as the web app's history read them when it wrote the file: it compares each input by the part of its value the step read, so a rename never makes a result out of date (`session$stale` holds the records) |
| `cellucid_notes(history)`, `cellucid_turns(history)`, `cellucid_journal(history)` | Every note; every turn (a notebook's or an agent's group of steps); every edit of the history itself |
| `cellucid_methods(history, branch = NULL)`, `cellucid_pseudocode(history, branch = NULL)` | What the history shows (the branch shown up to the step shown, so no undone step), or a branch named to its tip, as methods text and as pseudocode, as the web app writes them: the history's first note opens the methods; groups are headings in the methods and `# --- QC ---` … `# --- end of QC ---` in the pseudocode; a bookmark is `# Bookmark: <name>` (one a squashed step kept from a merged step adds "(on a step merged into this one)"); a squashed step is said as what it stands for and holds only values |
| `cellucid_history_script(viewer, branch = , file = )` | The steps as a Python script for scanpy ({ref}`history-script`), which the web app writes: open the session in a viewer first (`cellucid_load_session()`) and read the answer with `cellucid_action_result()`: its `text` |
| `cellucid_conversations(session, history = NULL)` | The agent conversations the file kept with a history, each with the pictures of its figures (`figures`: id → `list(mime_type, bytes)`) |

`?cellucid_histories` and `?cellucid_read_session` describe every column and
field. A file shared as its steps only (without the values they leave
behind) reads, but has no states: `cellucid_step_state()` refuses it. A
history, branch, step or group the session does not hold is an error of class
`cellucid_session_error` too (`"no-such-history"`, `"no-such-step"`).

## Writing a step back onto the object

{doc}`../../web_app/l_sessions_sharing/14_bring_your_work_back` says when to use
this and when `cellucid_pull()`.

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

`cellucid_apply_session(data, session, history = NULL, branch = NULL,
step = NULL, ..., dry_run = TRUE, overwrite = FALSE, keep_session = FALSE,
timeout = 60)` applies the state one step left -- by default the step the
viewer showed (the active history's head); `branch` takes a branch's last
step, `step` any step (on `branch` when both are given) -- to the object it
was saved on. `session` is a session `cellucid_read_session()` read, a file,
or a `cellucid_request_session()` request (collected first; in a notebook, in
a later cell). The rules are `cellucid-python`'s
`apply_cellucid_session_to_anndata()`, row for row: both are held to one
shared expected plan.

**A plan first.** With `dry_run = TRUE` (the default) nothing is written:
the `cellucid_apply_plan` returned lists every change, one row each, in
domain order -- `computed` (an element of what Compute made, below),
`column-renamed`, `categories-renamed`, `categories-merged`,
`categories-ordered` (the order the categories are listed in, recorded, never
applied: the colors and records are read by the column's own), `field-deleted` (recorded, never applied: the column stays), `user-field` (a
column per field the session made: a factor, or numbers; a copy of a
pushed or a computed field holds its own, and one of a column of the dataset or
of a gene is read from the object, `not-applied` where the object has none), `gene-set`,
`highlight` (one `TRUE`/`FALSE` column per group,
`cellucid_highlight__<page>__<group>` from the page's name and the group's
label) and `presentation` -- with its `status`:

| Status | Meaning |
|---|---|
| `write` | The object lacks it; applying writes it |
| `unchanged` | The object holds exactly it already |
| `replace` | A column or gene set an earlier apply wrote holds other values, and `overwrite = TRUE` |
| `remove` | An element by a grouping (a PAGA, its groups' sizes, a dendrogram) an earlier apply wrote, whose grouping column this apply replaces or relabels away from the categories it was computed on, or a Marker genes or Enrichment result of numbered clusters it writes others over: taken off the object; `note` says why |
| `not-applied` | Not written; `note` says why (a column the person made, an earlier apply's column without `overwrite`, a deletion, presentation) |

`cellucid_apply_plan(plan)`, or `dry_run = FALSE`, writes the plan all at
once: labels renamed in place (a renamed column's colors and the records that
name it -- a Marker genes record's and an enrichment's `params$groupby`, a
dendrogram's `groupby` and its name `dendrogram_<column>`, PAGA's `groups` and
`<column>_sizes`, an embedding density's `covariate`, the doublet scores'
`batched_by` -- name it by its new name, and a renamed category where they name
one -- the Marker genes' groups and `params$reference`, the `group` column of
an enrichment's `table` (of gene programs: the column's name in the table of
programs), a dendrogram's
`categories_ordered` and `dendrogram_info$ivl`, the doublet scores' `batches`;
a record of any other structure is left as it is), each user-defined field and highlight group a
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

A column is named as the viewer shows it too. In an object of several
modalities, a modality's own column, `leiden_RNA` of a Seurat object's `RNA`
assay, is `RNA:leiden` in the plan's rows and in the record of the apply.
Renamed "Cell type" it is `RNA:Cell type`, the object's column
`Cell type_RNA`, and its colors are `Cell type_RNA_colors`.

- **Applying again changes nothing.** The same step applied twice gives
  every row `unchanged` or `not-applied`, and `applied` is `FALSE`.
- **A later step finds what an earlier one renamed.** The object holds the
  names of the step you applied before; the session names each column and
  category as its dataset did. `history_applied` says what each apply renamed,
  so a category renamed again, a rename taken back, names that changed places
  and categories made one are told apart; a name that could be two columns or
  two categories is `not-applied` and says which. The rule is `cellucid-python`'s
  ({ref}`names-an-object-holds`).
- **A name no file can hold as a key** (`NK/T`) stays the category's, and
  scanpy's records that use it as one say so: doublet scores by sample are
  under `NK_T`, and Marker genes with such a group are written without their
  shares of cells (`pts`; {ref}`names-no-file-holds`).
- **A column the person made is never replaced**, whatever `overwrite` says:
  its row says so and the rest applies.
- **Presentation is reported, never applied.** Each other domain whose value
  at the step differs from the history's opening (filters, colors, views,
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
  their values when it was saved with them (the Save dialog's **Results**,
  and **Intermediates** for a neighbor graph or a PCA). Each element is one
  `computed` row, named `slot/key`, written by its structure, from one table
  shared with the web app and `cellucid-python` (no method is computed in R):

  | Element | Seurat | SingleCellExperiment |
  |---|---|---|
  | A cell column: a clustering, a propagated labeling, a prediction's or a reference mapping's labels, or the hashtag samples (a factor), QC's numbers, a score, a layout's quality, a purity, a LISI, an enrichment's change, or a prediction's or a mapping's confidence (doubles), QC's whole numbers (integers), a flag (logicals: QC's, `predicted_doublet`, an agreement, an enrichment's call; `NA` where a cell has none) | `meta.data` | `colData` |
  | A gene column: QC's per-gene numbers, a gene selection and its statistics | the assay's feature metadata; a gene selection also its `VariableFeatures()` when the assay holds none of its own | `rowData` (of the experiment or of an altExp) |
  | An embedding or latent space `X_<name>` | the reduction `<name>`, the key without `X_` (`X_pca` is `pca`, `X_umap_2d` `umap_2d`) | the `reducedDim` under scater's name (`X_pca` is `PCA`, `X_umap` `UMAP`, `X_tsne` `TSNE`), else the key without `X_` (`X_draw_graph_fa` is `draw_graph_fa`, `X_draw_graph_fa_3d` `draw_graph_fa_3d`) |
  | An embedding or latent space without `X_` (`DM_EigenVectors`, `scanvi`) | the reduction of its own name, read back under its key by the object's record of what an apply wrote | the `reducedDim` of its own name, read back the same way |
  | A table of the cells (`<network>_ulm`, `palantir_fate_probabilities`, `celltypist_probabilities`) | the reduction of its own name, its columns' names in `Misc(object[["<name>"]], "columns")` | the `reducedDim` of its own name, a column a name |
  | PCA's loadings and variance | the reduction's `feature.loadings` (the genes it used) and `stdev` | the reducedDim's `"rotation"` and `"percentVar"` attributes |
  | A table of the genes (`gene_trends_<lineage>`, `combat_scale`) | `misc`: a matrix, genes by the table's columns | a matrix column of `rowData` |
  | A graph | a `Graph` in `graphs` | a `colPair` |
  | Counts without ambient RNA (`decontXcounts`), made from the object's own counts | a layer of the assay (`Assay5`; an older `Assay` holds none: convert it with `as(…, "Assay5")`, which needs SeuratObject 5) | an assay |
  | Proteins normalized by dsb (`dsb`), made from the object's own protein counts, of a protein assay or altExp | a layer of that assay, as above | an assay of that altExp |
  | A record (`neighbors`, `pca`, `hvg`, `outlier_thresholds`, `tsne`, `draw_graph`, `umap_density_params`, `scrublet`, `decontX`, `cell_cycle`, `<labels>_vs_<reference>_agreement`, `<condition>_enrichment`, `ingest`, …); a `None` in it (a density's `covariate` over every cell) is kept as `NULL` | `misc` | `metadata(x)` |
  | A table of its own rows (`liana_res`, `celltypist_clusters`, `celltypist_cluster_genes`), a data frame | `misc` | `metadata(x)` |
  | Cells a result names (condition enrichment's index cells `<condition>_enrichment_index`, Palantir's waypoints) | `misc`: cell names | `metadata(x)`: cell names |

  A result of one modality of a dataset of several (a Seurat object's
  assays, a SingleCellExperiment's main experiment and altExps) goes to that
  modality: its gene columns to its feature metadata, its reduction to its
  assay. An R object has one cell frame, so a modality's cell column is
  `<key>_<modality>` there (`total_counts_rna`, Seurat's own `nCount_RNA`
  convention), where `cellucid-python` writes `mod['rna'].obs['total_counts']`;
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
  object holds, each with its recipe and the version of every method behind its
  values (`code`); `session$computed` what the file
  carries. The rules are `cellucid-python`'s
  ({doc}`../../python_package/e_jupyter_hooks/11_session_bundles_apply_session_to_anndata`).
- **Gene programs** (`X_cnmf`) are a reduction `cnmf` of a Seurat object, the
  programs' names in its `misc$columns`, with each gene's score in each program
  in `misc$cnmf_scores` (genes by programs) and the record in `misc$cnmf`; in a
  SingleCellExperiment a reducedDim `cnmf` whose `colnames` are the programs, a
  matrix column `cnmf_scores` of `rowData`, and `metadata(x)$cnmf`. A program the
  session named is named so in both tables (a `column-renamed` row).
- **A trajectory is written by the same rule**:

  | Result | Seurat | SingleCellExperiment |
  |---|---|---|
  | Diffusion map `X_diffmap` | reduction `diffmap` | reducedDim `DiffusionMap` (scater's name) |
  | Palantir's `DM_EigenVectors`, `DM_EigenVectors_multiscaled` | reductions of those names | reducedDims of those names |
  | Fate probabilities `palantir_fate_probabilities`, `velocity_fate_probabilities` | a reduction; the terminal states' names in its `misc$columns` (Seurat names the columns by the key) | a reducedDim whose `colnames` are the terminal states |
  | Gene trends `gene_trends_<lineage>` | `misc$gene_trends_<lineage>`, genes by the pseudotime's bins | a matrix column of `rowData` |
  | RNA velocity's arrows `velocity_<basis>` | a reduction of that name | a reducedDim of that name |
  | Eigenvalues `diffmap_evals`, `DM_EigenValues` | `misc` | `metadata(x)` |
  | Root `iroot` | `misc$iroot`: the root's row among the cells, **counted from 0** (scanpy's value) | `metadata(x)$iroot` |
  | Waypoints `palantir_waypoints` | `misc`: cell names | `metadata(x)` |
  | PAGA `paga`, `<groups>_sizes` | `misc`; `connectivities` and `connectivities_tree` as `dgRMatrix` (scanpy keeps them by row) | `metadata(x)` |
  | Dendrogram `dendrogram_<groups>` | `misc` | `metadata(x)` |

  `iroot` is 0-based because it is scanpy's. In R, the root cell is
  `colnames(x)[metadata(x)$iroot + 1]`. An array of one value inside a record
  keeps its dimension (`array(x, 1)`), so it is told from a single value.
  Values stored by gene (a gene selection, loadings, trends) are written only on an
  object that lists the genes they were computed for, in their order: elsewhere
  their rows are `"not-applied"` and say so, and what is on the cells is written.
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
  its row `"remove"` with the same why. When the grouping is a
  {ref}`field of the person's own <compute-own-fields>` (made from highlight
  pages, merged, duplicated or pushed), which the same apply writes as a column,
  the graph is held to its cells: it is written, under the name the field has
  now, while every cell it was computed on is in the group it was in, whatever
  its categories are called now, and `"not-applied"` with why otherwise. A dendrogram follows its
  grouping the same way. Clusters that are numbers are told apart by their
  cells: as many clusters of another run under the same name are other groups,
  for these and for a Marker genes or Enrichment result alike
  ({ref}`why <numbered-clusters-in-an-object>`). A modality's graph of groups follows the object's
  `<groups>_<modality>` column.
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
  Each written is recorded in `cellucid$analyses`, which
  `cellucid_analyses_applied(object)` reads: which version of each method made
  it (`code`), the cells, the matrix and the values it was tested on, and what its fold changes are made of
  (`fold_change`: `mode`, `log1p` undone or `stored`; its `base`; and `by`, what said so, `assumed` where nothing did; NULL for an
  enrichment of gene programs, which has none).
  A test of counts reads them normalized and log1p,
  which `params` cannot say, so the row's `note` says them ("Tested on X
  normalized to 10,000, then log1p."), and two lines make them again:

  ```r
  tested <- cellucid_analyses_applied(object)[[1L]]$provenance$values
  scaled <- counts %*% Matrix::Diagonal(x = tested$target$sum / Matrix::colSums(counts))
  values <- log1p(scaled)
  ```

  (`counts`: the matrix it read, genes by cells. When `tested$totals` names a
  column of the cells, that column stands for `Matrix::colSums(counts)`.)
- **Enrichment results are written as one table.** Each Enrichment result the
  step shows is written under `enrichment` (the next `enrichment_2`, …) beside
  them: a list of `params`, the settings that decided the numbers; `gene_sets`
  (`network` for the method Activity), the library file with its version,
  license and citation; and `table`, a data frame with a row a group and set,
  each group's sets strongest first
  ({ref}`the whole record <enrichment-in-a-file>`). The strongest set of each
  group, with the genes that make it (`object@misc$enrichment` in Seurat):

  ```r
  table <- S4Vectors::metadata(object)$enrichment$table
  table[!duplicated(table$group), c("group", "set", "nes", "padj", "genes")]
  ```

  Its rows, statuses and notes are those of a Marker genes result, and
  `cellucid_analyses_applied(object)` lists it beside them, with the cells,
  matrix and values of the result it read.
- **Each apply that writes is recorded.** One provenance record is appended
  to `cellucid$history_applied` (Seurat `misc$cellucid`;
  `metadata(x)$cellucid`): the session's SHA-256, the history, branch and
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
  A record another version wrote, which this one cannot read, is refused with
  code `object-record` before anything is written, and the message says how to
  delete it. The Python package's `uns['cellucid']['history_applied']` holds the same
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
  `cellucid-python`'s: the set's name with each run of characters other than
  ASCII letters and digits one `_`, trimmed (`gene_set` when nothing is
  left), `_2`, `_3` on a clash, given over every set of the step in order. A
  mapping that reads no expression gets no column, and neither does one that
  reads the raw matrix's genes (an AnnData's `raw.var`, where
  `cellucid-python` and the browser's copy put them): R's readers present one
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
  rule is `cellucid-python`'s ({ref}`apply-column-colors`); `cellucid_pull()`
  of a session file writes a field's colors the same way, under the column
  name it writes, and `cellucid_pull()` from a live viewer writes a
  categorical field with the colors its view in focus shows it in (the
  viewer's result carries them).
- **The priority-order column is never touched.** A plan that would write,
  rename or replace the cell-metadata column `cellucid_original_position`
  (each cell's original position in a store written in priority order) is
  refused before anything is written, dry runs included.
- **Only what the chosen step needs is checked**, before anything is written:
  the cell count, the data mapping the session was saved with and its gene
  count (never the dataset id, which says how it was opened), the
  cells' order by the embedding the session names (a cell-order digest of its
  stored values; an object without that embedding is refused, since its cells
  cannot be confirmed), or, for a session saved on a dataset shown with no
  stored embedding, by the cells' names (`colnames()`: an object whose cells
  were reordered or renamed is refused, saying the cell names differ), and the
  obs columns and genes the step's state uses.
- **An object whose cells carry other labels or numbers** than when the session
  was saved, in an obs column its state rests on, is applied to with a warning
  that names the column: highlights, fields and results made from it are as
  they were saved (`session$field_values` holds what is compared).
- **An object of a file's cells takes a session saved on that file**, whose
  obsm keys it names with `X_` or without. The object holds each key as the
  reduction (or `reducedDim`) the table above writes it as: `X_umap_2d` as
  `umap_2d`, `X_umap` as `umap` or `UMAP` (or as `X_umap` itself,
  zellkonverter's name, which is read as that key), and Suo's latent `scanvi`
  as `scanvi`. Read alone, as `cellucid_view()` reads it, a reduction
  `<name>` is `X_<name>`; read for a session, it is the key the session names
  that it is written as, so `scanvi` is the session's latent space `scanvi`,
  and the same holds for an embedding the session shows, the one its cell
  order is digested on, and a field `scanvi[3]`. A key the reduction is read
  as wins: a session naming both `X_scanvi` and `scanvi` (two arrays of its
  file) finds the object's one `scanvi` as `X_scanvi`, and `scanvi` absent.
  The Python package applies the same session to the file itself, under the
  same keys.
- **An object anndataR made from an AnnData applies.** The R package itself
  reads no AnnData into an R object; Bioconductor's anndataR does
  (`anndataR::read_h5ad("atlas.h5ad", as = "SingleCellExperiment")` or
  `as = "Seurat"`). Its `LinearEmbeddingMatrix` reduced dimension (`X_pca`
  with its loadings) and the JSON text an AnnData keeps Cellucid's records as
  are read as what they say, by the apply, `cellucid_prepare()` and
  `cellucid_view()`. Give it an `.h5ad`. Two limits are anndataR's own (1.2.3):
  it leaves out the byte-shuffled arrays of a Zarr format 2 store; and it reads
  a Marker genes record's tables as plain lists (from Zarr format 3 as nothing),
  which scanpy no longer reads as its record once the object is written out
  again. A third is anndata's (0.12.19): its `write_zarr()` in Zarr format 2, the
  default, stores no value for a `0` or `False` in `uns` (a seed, a count),
  which Python and the web app read as what it was and R as `NA`.

A step's state knows the cells the viewer had open then: a cell outside them
is `NA` in a highlight column and in a field's, never "not selected". A
session shared as its steps only cannot be applied. An object read from a
Cellucid-ready store in its stored priority order is refused until
`cellucid_restore_original_order()` puts its cells back. If `cellucid_view()`
was given arguments that change what is shown (`embeddings`, `obs`,
`modalities`, …), pass the same ones after the session.
