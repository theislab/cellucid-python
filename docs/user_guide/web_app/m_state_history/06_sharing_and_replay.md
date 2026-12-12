# Sharing, loading and replaying

**Audience:** everyone
**Time:** 10 minutes
**What you'll learn:**
- What **Share…** writes, and how to choose exactly what a file holds
- How to save the dataset itself, with what you did written in, as a new AnnData file
- What happens when you load a history someone shared
- How to replay a history on another dataset ("run my workflow on my next sample")
- How to apply one branch's steps again, and how to verify that a branch reproduces

---

## Share a history

**State › Session › Share…** opens **Share this history**. **Save file** writes
a `.cellucid-session` file of the dataset shown with what you chose; nothing
is uploaded, and the dataset itself is never in it.

**Share** decides what kind of file it is:

| Choice | What the file holds | Opens as |
|---|---|---|
| **History** (the default) | The trackers and branches ticked, with every value their steps name | The same steps, on the same dataset |
| **Current state** | Only what is shown now, as one step ("Shared state"): no notes, conversations, agents or times | The state, without how you got there |
| **Steps only** | The steps without cells or values: a replay plan | A replay on any dataset ({ref}`history-replay-another-dataset`) |

**Include** (for **History** and **Steps only**):

- the trackers and branches: every tracker with its main branch and the
  branch it shows is ticked; tick or untick others (archived branches are
  not ticked);
- **Notes and bookmarks** (ticked);
- **Conversations** with agents, with how many there are (not ticked); a
  conversation shared or saved while an agent's turn runs (an agent asked to
  share "with our conversation") ends where the file took it, with a note
  saying it was saved during that turn; opened, a conversation is received:
  its turns offer no **Try again** and its agent's question no choices
  (they were the sender's);
- **Recently deleted** (not ticked).

Then **Results** (**Include** the analysis results and the values of what
Compute made, clusters and embeddings, or **Compute on open** from their
settings; always computed again for **Steps only**), **Intermediates** (the
neighbor graphs, PCAs and other arrays computed on the way to a result:
**Compute on open**, or **Include**; the line is shown when the branches
ticked hold one, and **What's inside** names them by their methods, "2
(neighbors, PCA), computed again when first needed"), **Times**
(**Exact**, **Dates**, or **None**; **None** by default for **Current state**)
and **Dataset** (**Name and where** it opens, the file name, link or server, or
**Name only**).

**Results left out** (**Compute on open**) are computed again once the file is
opened, for each analysis shown at the step it opens on: each run is an
ordinary step by *Session*, which Undo takes back. A notification says what
was computed again (*Computed again on open (left out of the file): …*), and
says why when its inputs differ from the shared result's (the cells open, the
filters, the genes). An analysis that is not shown there cannot draw, so it
is not run: it says so, keeps its settings without a result, and is tried
again the next time the file is opened. Run it yourself to see its result.

**What Compute made** ({doc}`../h_analysis/14_compute_methods`) travels with
the history in one of two ways. With its values, the file holds the column,
the embedding or the graph itself, and opening it shows them at once, with
nothing computed. Without them, the file holds the recipe (the method, its
parameters, what it read and the cells it ran on): the result is listed and
named as before, and is computed again the first time its values are needed,
for instance when the step shown colors by it. By default a shared file
carries the values of the results you asked for and the recipes of the
intermediates, since a neighbor graph is large and quick to make again (a
PCA computed again reads the expression matrix again, so it is priced and
asked first); the
session a notebook collects from the viewer (`viewer.request_session()`,
`cellucid_request_session()`) carries both, so applying it writes them. A
result whose values this browser no longer holds travels as its recipe
whatever is chosen: saving never computes. An embedding or a graph a notebook
pushed into the viewer (`viewer.push_embedding()`, `cellucid_push_graph()`)
is data, not a computation: it is always in the file with its values, since
nothing could compute it again.

**Which steps are out of date travels too.** The file says which steps are
stale at each tracker's head, with the step that made each one stale and why,
as the history read them when it saved (each input compared by the part the
step read: a rename never makes a result stale). Python
(`tracker.stale()`) and R (`cellucid_stale()`) read that list as it is, so a
notebook says what the app says.

The line above the buttons counts what the file will hold (`14 steps · 2
branches · 3 results`). **What's inside** lists each kind of content with its
count: branches, cell sets and values, analysis results, notes and bookmarks,
conversations, agents and models, the names of people, Recently deleted,
times, and what is said of the dataset. Read it before you send a file.

Changes made while recording is paused become one step first
({ref}`history-recording-paused`). A conversation, a note or your name
({ref}`history-settings`) is in the file only when you include it.

---

(history-save-anndata)=
## Save AnnData with this state

**⋯ › Save AnnData with this state…**, in the **History** header, writes the
state shown into the data, where you choose:

- **As a new file (.zarr.zip)**: a Cellucid-ready AnnData
  ({doc}`../../python_package/c_data_preparation_api/09_cellucid_ready_anndata_specification`)
  of the whole dataset with the state written in. Python, R and any AnnData
  tool read it, and Cellucid opens it like any other file. The dataset's own
  file is never written over.
- **Into the folder** the dataset was opened from, when it is an AnnData or
  MuData Zarr folder opened from this computer and the browser can write into
  it (Chrome and Edge): what the state made is added to that folder, and
  nothing the folder holds of its own is rewritten
  ({ref}`history-save-anndata-in-place`).

The dialog asks where; the folder is chosen first where it is offered.

What is shown is what is saved. Changes made while recording is paused become
one step first, as for **Share…**. The state is then applied to the dataset
by the same rules as `apply_cellucid_session_to_anndata()` in Python and
`cellucid_apply_session()` in R
({doc}`../../python_package/e_jupyter_hooks/11_session_bundles_apply_session_to_anndata`):

| In the state | In the new file |
|---|---|
| A renamed field or category | The obs column or category renamed in place. scanpy's records that name a renamed column name it by its new name, the dataset's own among them: marker genes, a dendrogram, PAGA, an embedding density, doublet scores. A record of any other kind is left as it is. A category is named by its label as you see it, whether the column stores it as text, a number or true/false |
| A field you made (labels, a copy, a pushed column) | One obs column, named by the field's key; a field of categories also keeps the colors it is shown in, `uns['<key>_colors']` (Scanpy's place for a column's colors): in the view in focus, the colors you or an agent gave its categories, the rest as it opens (a field made from highlight pages in its pages' colors, any other in Cellucid's own); a column without categories has none there |
| The colors of a column renamed or relabeled | Carried with it: to the new name, and a merged category keeps its first category's color ({ref}`the full rule <apply-column-colors>`) |
| A column of the dataset you or an agent recolored, in the view in focus | Its colors, `uns['<column>_colors']`, as it is shown: the categories recolored in their new colors, the rest as the column opens (the file's colors for it, else Cellucid's own), under the column's and categories' names after the save's renames; the plan's `column-colors` row says `write`, `unchanged`, or why not (a column that is not categorical, a modality's column, none of its categories there) |
| A highlight group, on any page | One true/false obs column, `cellucid_highlight__<page>__<group>` |
| What Compute made: Leiden clusters, a UMAP, the neighbor graph | Under scanpy's own keys, as scanpy writes them: `obs['leiden']` (a categorical), `obsm['X_umap']`, `obsp['connectivities']` and `obsp['distances']`, with their records `uns['leiden']`, `uns['umap']` and `uns['neighbors']`, so scanpy, scVelo and CellRank read the file as their own. A result computed on some of the cells leaves the others without a category, with NaN coordinates and without edges. Each result written is recorded with its recipe in `uns['cellucid']['computed']` ({ref}`the structures <computed-results-in-a-file>`) |
| A gene set | Kept in `uns['cellucid']['gene_sets']`, and one true/false column, `cellucid_gene_set__<name>`, true on the genes the set lists, on the genes the data mapping reads: `var`, or `raw.var` when it reads the raw matrix |
| Filters, colors, views, the camera, analyses, the expression values | Not written: they are how the data was shown, not the data (X keeps its values); the colors of the fields you made, and of the dataset's columns recolored, go with their columns (above) |
| The save itself | One record added to `uns['cellucid']['history_applied']`, with the package `web`, the step applied, its expression values (`expression`: `{normalize, log1p, target}`, what the genes were shown in, the target `{rule, sum, cells}`) and the SHA-256 of the "Current state only" session file of that state |

Everything else is copied as the dataset stores it: every cell, whichever
cells are open, every layer, `raw`, every embedding and graph, every value
with its type. A dataset of several modalities (a MuData, or an R object with
several assays) is saved as a Cellucid-ready MuData: the labels and
highlights go to its global obs, and the gene set columns to the var of the
modality the data mapping reads. It works for every format Cellucid opens.

A few things to know:

- **Computed results that are not here.** A result this browser does not hold
  the values of (opened from a file that carried its recipe only, or removed
  to make room) is left out of the copy, and the save's Details say so:
  **Make** it in **Analysis › Computed**, then save again. A copy never
  computes.
- **A computed column you renamed, relabeled or recolored** is written with
  those changes, as a column of the dataset is.
- **Cells not opened.** When only part of the cells are open (a subsample),
  a cell that was never opened has no known value: it is missing in a
  field's column and `<NA>` in a highlight's, never "not selected".
- **Gene set columns.** They go on the genes the data mapping reads, where
  a computed gene column of that matrix goes: `var` for `X` or a layer,
  `raw.var` for the raw matrix (whose genes can be more than var's, as
  scanpy keeps them after `adata.raw = adata`). When it reads no expression
  matrix, the sets are kept in `uns['cellucid']['gene_sets']` only. A gene
  the dataset does not have is left out of the column. A column of that
  name that Cellucid did not write is the dataset's own and is never
  replaced.
- **The cells' order.** The cells stay in the order the file stores them. A
  file Cellucid prepared keeps its priority order, so put the cells back in
  their original order after reading it (below).
- **A copy of a copy.** What the file holds already is not written again. A
  save that adds nothing says *nothing new applied* and adds no record. Open
  a copy, then the session that made it, and make one of its results again:
  the new values are shown in the place of the copy's, under the same key,
  and your next save writes them. Made again on the copy alone, with no step
  of the state naming that result, it is a new result under a new key
  (`leiden_2`), saved beside the copy's. Data the file holds of its own,
  which no save or apply wrote, is never replaced.

**Where the file goes.** When the browser offers a save dialog (Chrome and
Edge do), you choose the name; it starts as "<dataset> with this
state.zarr.zip", and the file is written as it is made. Otherwise, and
always when an agent or a notebook asks for the copy, the file is
downloaded once it is whole. Closing the save dialog without a name saves
nothing.

**While it runs**, a notification shows how much is read, with **Cancel**.
It ends with one line, such as *Saved PBMC with this state.zarr.zip (412 MB):
5 changes applied, 2 items left out (see Details).* **Details** lists
everything left out, one line each: filters, colors and the other parts of
the state that are not data, a gene set's genes missing from the dataset, and
anything of the dataset the browser cannot copy.

**Cancel** stops it at once. The file you named is abandoned, never finished,
so no partial file is left under that name. A copy meant for a download is
removed from the browser's storage, and nothing is downloaded.

**It is refused, before anything is written**, with one sentence, when:

- no dataset is open;
- a gene set or a field has a name a file cannot hold (a `/` in it, for
  instance): rename it, then save;
- the dataset's matrix is still being read (a MatrixMarket folder streaming
  in): save once every cell's values are in;
- you choose the file the dataset is open from: a copy is always a new file;
- a change would write, rename or replace `obs['cellucid_original_position']`
  (each row's original position in a file stored in priority order), for
  instance a field renamed to that name: the copy keeps that column as the
  dataset holds it;
- another copy is being saved: wait for it, or cancel it.

**Read it in Python.** `anndata.read_zarr` reads a `.zarr.zip` through
zarr's `ZipStore` (a MuData: `mudata.read_zarr` the same way):

```python
import anndata, cellucid, zarr

adata = anndata.read_zarr(zarr.storage.ZipStore("PBMC with this state.zarr.zip", mode="r"))
adata = cellucid.restore_original_order(adata)   # a file stored in priority order: cells back in their order
adata.write_h5ad("PBMC with this state.h5ad")   # the same data as one .h5ad
cellucid.history_applied(adata)[-1]["package"]   # 'web'
```

**Show it from R** with `cellucid_view("PBMC with this state.zarr.zip")`.

Agents, Python and R save a copy with the action `history.anndata.save`
(`viewer.history_anndata_save(file=...)` in Python,
`cellucid_history_anndata_save()` in R). Their copy replaces a result an
earlier copy or apply wrote only with `overwrite` true, as the packages' own
apply does. An agent asks you first: it writes a
file ({doc}`../g_agents/03_permissions_and_what_agents_see`).

(history-save-anndata-in-place)=
### Into the folder it was opened from

**Into the folder** adds the state to the AnnData or MuData Zarr folder the
dataset was opened from, in the folder's own Zarr format (2 or 3). Each
element is written as the new file would write it (computed results under
scanpy's keys, fields, highlight groups and gene sets as columns, the colors
of the columns it writes, Cellucid's records in `uns['cellucid']`), as new
elements beside the folder's own. **Nothing the folder holds of its own is
rewritten or removed.** An element an earlier save into the folder wrote, and
only such an element, is replaced when the state holds a newer result under
its key, or removed when the step saved no longer holds the result it wrote.
Each element a save writes is marked twice, by an attribute of its own
(`cellucid-in-place`) and in `uns['cellucid']['in_place']`; once another
program rewrites it, it is the folder's own
({ref}`the specification <in-place-saves>`).

**Before anything is written** a question lists, one line a group, what the
save **adds**, **replaces** (what an earlier save into the folder wrote),
**removes**, what it **leaves to a copy** and what it does not save, each
group's names behind a click. **Save into the folder** writes it; Cancel
writes nothing. When something is left to a copy, **Save a copy instead**
stands beside them: it saves the copy in that click and leaves the folder as
it is. What is left to a copy is a change to the folder's own
columns: a renamed column, a relabeled or merged category of one, new colors
over the folder's own `uns['<column>_colors']`. A copy (**As a new file**)
writes those. A column Cellucid wrote, renamed since, is left to a copy too.

**Where it is offered.** The choice is off, with one line saying why, when the
browser cannot write into a folder of this computer (`Needs Chrome or Edge.`:
Firefox and Safari have no such access), when the dataset is not a Zarr
folder opened from this computer (`Only a Zarr folder opened from this
computer.`: a file, a `.zarr.zip`, a link, a served store), or when the page
no longer holds the folder (`Open the folder with Open… first.`).

**The browser's leave.** The first save into a folder asks the browser's
permission to write to it, in the same click; refused, nothing is written
(`The browser did not allow writing to <folder>.`). An agent's save into the
folder asks you first under a permission of its own, *Writing into a
dataset's folder*, apart from writing files
({doc}`../g_agents/03_permissions_and_what_agents_see`); its Allow is the
click the browser needs.

**After the save** the open dataset reads the folder as the save left it,
without opening it again: the saved elements are the folder's own from then
on (the same keys, the same values), and what this browser keeps of the
folder is found again. Reopened later, or read by Python, R or scanpy, the
folder holds the state's results as its own elements. A computation may then
replace an element an earlier save wrote under the same key (Leiden run again
writes `leiden`, not `leiden_2`); the next save into the folder writes it.

**A save cut short.** Elements are written under their final names, and the
folder's consolidated metadata, written last, makes them part of the dataset
at once: a save that only adds, stopped anywhere, leaves the folder as anndata
read it before; one that replaces leaves each element whole or absent. A
journal at the folder's root (`.cellucid-in-place.json`) lets the next save
finish an interrupted one first, which the dialog says (`Its last save did
not finish; this one does.`); if finishing it changed what the page had read,
it asks you to open the folder again. If another program changed the folder
since, the interrupted save is not finished and nothing is written: the
failure card says so and offers **Remove the record**, which removes the
journal alone; the next save then writes into the folder as it is. **Cancel**
stops a save until its last write makes the elements part of the dataset;
after that the save finishes and is said done. One save into a folder runs at
a time, across tabs.

Agents, Python and R save into the folder with `history.anndata.save` and
`in_place: true`; left out, a copy is saved. The Python and R packages
themselves write a whole copy (`apply_cellucid_session_to_anndata()`, then
`write_zarr`; `cellucid_apply_session()`), never into a folder in place, and
leave the folder's record of in-place saves out of what they write.

---

## Load a shared history

**State › Session › Load… › Open a session file…** reads the file and adds its
trackers **beside yours**: nothing you have is replaced, and a tracker whose
name you already use gets "(shared)". Its step is shown as soon as its values
are read. A notification says *Loaded "T cell analysis" from analysis.cellucid-session
beside yours.* with **Undo**, which removes the loaded trackers to Recently
deleted.

A line above the graph says where the tracker in use comes from, until you
dismiss it (`✕`):

- `Shared · "T cell analysis" · 3 branches`, with **▶ Tour** and **Methods**;
- `Shared as a state, without its history · "T cell analysis"` for a file of
  the current state only.

A file saved on a sample, a link or a server opens its dataset first. A file
of another dataset is refused with the reason
({doc}`../l_sessions_sharing/10_troubleshooting_sessions`); its steps can
still be replayed on the dataset shown (below). A file of steps only opens as
a replay. The saving and loading details, refusals and limits are in
{doc}`../l_sessions_sharing/index`.

---

(history-replay-another-dataset)=
## Replay a history on another dataset

A replay applies the steps of a saved history again, **by name**, on the
dataset shown, in a new tracker: color by the same field, hide the same
categories, keep the same genes. It is how you run the same workflow on your
next sample. Start one from:

- **Load… › Replay here** on a saved state of this browser (of this dataset
  or another);
- **Load… › Replay a session file here…** for a session file;
- **⋯ › Replay a saved history…** in the **History** header, which opens
  **Load…**.

The branch replayed is the history's main branch. A notification shows the
progress, with **Cancel**; a stopped replay keeps the steps applied before it.
Then one sentence says how it went (`Replayed 16 steps: 14 applied; 2 steps
did not match.`), and the report opens by itself when a step did not match.

**What a step does on the other dataset:**

| Step | On the other dataset |
|---|---|
| An action whose names exist there | Applied again (`✓`), or changed nothing because the state already was so (`=`) |
| An action naming a field, category or gene the dataset lacks, or cells by position | Kept in the new tracker, flagged with the reason (`✗`, *Did not match here: …*); it changes nothing |
| A step that holds only values (changes made while paused, merged steps, a fresh start, a shared state) | Flagged: its values belong to the dataset it was recorded on |
| A change made outside the history | Skipped (`–`) |
| A step recorded by a newer Cellucid | Flagged (*Recorded with a newer Cellucid*) |
| A step the file recorded with another version of its action (its parameters of another shape) | Shown with its values, counted when the file is loaded, and flagged (*Recorded with another version (…): shown, not replayable.*); never run |
| A step flagged where it was recorded | Kept, flagged |

Nothing is put back from the source: every step is applied again from what
the dataset shows. The new tracker's line above the graph says
`Replayed from Sample A: every step matched`, or how many did not match, with
**Report…**.

**The replay report** lists each step replayed with its mark (`✓` applied,
`=` changed nothing here, `✗` not applied with why, `–` skipped, `■` stopped);
clicking a step that was not applied shows it in the graph. The report is kept
with the tracker, so a saved and loaded replay reports the same.

**Use other names.** A step that did not apply because a field, a category or
a gene it names is not here offers **Use instead ▾**: the fields, the field's
categories, or the genes that match what you type, as this dataset has them.
A name missing in several steps is chosen once. Then:

- **Replay again with these names** shows where the replay started and
  replays the same steps from the same source (the saved state or the session
  file) in a new tracker, which keeps the names chosen (with any it was given
  before) and reports again. The first replay's tracker stays beside it:
  remove it when you no longer need it;
- **Keep as is** closes the report and keeps the replay as it is.

Where the replay came from (the saved state's id, or the session file's
name) is kept with the tracker. **Replay again** reads the steps from that
source: a saved state of this browser works any time; a session file only
while this page still holds it, so after a reload replay the file again from
**Load… › Replay a session file here…**. Only fields, categories and genes
are offered; a view named by a step is not mapped yet. The names chosen are
used for this replay only: the next sample starts without them.

From Python and R, `viewer.history_replay(saved=...)` and
`cellucid_history_replay()` replay a saved state too, and take a `mapping` of
other names to use for fields, categories and genes.

---

(history-apply-branch-here)=
## Apply a branch's steps here

**Apply its steps here**, in a branch's menu, applies that branch's own steps
(since it parted) again, by name, on the step shown, as a new branch: a
cherry-pick of a line of work onto another. It is a replay within the same
dataset, with the same marks for steps that do not apply.

---

(history-verify-branch)=
## Verify a branch

**Verify**, in a branch's menu, replays the branch from its start, on this
dataset, into a scratch tracker that is not kept, and compares every part of
the state at its end with the branch's last step (times and generated ids
aside: a field a step made again under a new id, with its colors and
filters, is the same field). It says either `“Main” reproduced exactly (14 steps).` or which parts
differ and from which step (`Not reproduced: Highlights differs from step 9
(“…”).`). Use it before you publish a workflow.

The replay runs on what you see, and at its end you are back on the step you
were on. A step that could not run at all, because its field could not be read
(the host is failing, or the store changed on its host), gives no verdict: it
says `“Main” was not verified, because step 3 (“Colored by sex”) could not
run: …`, and nothing else changes. Verify again once the data can be read.

---

## Next

- {doc}`../l_sessions_sharing/index`: session files in depth: what they hold,
  identity checks, troubleshooting.
- {doc}`04_tour_methods_and_report`: tour, pseudocode, methods paragraph,
  report.
