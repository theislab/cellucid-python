# Sharing, loading and replaying

**Audience:** everyone
**Time:** 10 minutes
**What you'll learn:**
- What **Save…** writes, and how to choose exactly what a file holds
- How to save the dataset itself, with what you did written in, as a new AnnData file
- What happens when you load a history someone shared
- How to replay a history on another dataset ("run my workflow on my next sample")
- How to apply one branch's steps again, and how to verify that a branch reproduces

---

## Save a history

**State › Session › Save…** opens **Save**. **Save to** is **A file** (the
default) or **This browser** ({ref}`save-in-this-browser`). For a file,
**Save file** writes a `.cellucid-session` file of the dataset shown with what
you chose; nothing is uploaded, and the dataset itself is never in it.

**Keep** decides what kind of file it is:

| Choice | What the file holds | Opens as |
|---|---|---|
| **History** (the default) | The histories and branches ticked, with every value their steps name | The same steps, on the same dataset |
| **Current state** | Only what is shown now, as one step ("Shared state"): no notes, conversations, agents or times | The state, without how you got there |
| **Steps only** | The steps without cells or values, nor the rows of a table of facts: a replay plan | A replay on any dataset ({ref}`history-replay-another-dataset`) |
| **Starting view** (a file only) | What is shown now, without steps, panels, theme or anything you made | What a catalog of your own opens the dataset on ({ref}`own-catalog-starting-view`) |

**Include** (for **History** and **Steps only**):

- the histories and branches: every history with its main branch and the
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
(neighbors, PCA), computed again when first needed"), **Your files** (gene sets
or a network you opened from a file of your own: **Include**, or **Leave out**,
and the file names them only; the line is shown when a step ticked used one,
{doc}`../h_analysis/20_gene_set_library`), **Times**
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
*Compare results* is run last, on the results computed again. Where it compared
one that is no longer shown (a run you ran over since), nothing computes that one
again, and the notification says so: include the results to share such a
comparison.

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
stale at each history's head, with the step that made each one stale and why,
as the history read them when it saved (each input compared by the part the
step read: a rename never makes a result stale). Python
(`history.stale()`) and R (`cellucid_stale()`) read that list as it is, so a
notebook says what the app says.

The line above the buttons counts what the file will hold (`14 steps · 2
branches · 3 results`): of the results, those the file carries, one that many
steps hold counted once. **What's inside** lists each kind of content with its
count: branches, cell sets and values, analysis results, notes and bookmarks,
conversations, agents and models, the names of people, Recently deleted,
times, and what is said of the dataset. Read it before you send a file.

Changes made while recording is paused become one step first
({ref}`history-recording-paused`). A conversation, a note or your name
({ref}`history-settings`) is in the file only when you include it.

A field or a gene still loading when you press **Save file** is waited for, so
what is saved is what you last chose: the line above the buttons says *Waiting
for 1 change still loading, then it saves.* A session still being put back is
waited for too, and the file then holds its histories. One save runs at a time.
Closing the dialog, or **Cancel**, stops one that is not written yet.

(save-in-this-browser)=
### Save in this browser

**Save to** › **This browser** keeps the history shown in this browser under
a name, where **Open…** lists it beside the autosaves
({doc}`03_saved_states_and_autosave`). **Keep** chooses the same three: the
**History** (every history and branch, with every value), the **Current
state** (one step), or the **Steps only**. **Name** is the name it is listed
under; left empty, it is the dataset's name and the time. The file's choices
(what to include, results, times, the dataset) are not shown: a save in this
browser keeps everything the choice holds and never leaves it. **Save** (or
`Enter`) keeps it and closes the dialog, saying *Saved* name *in this
browser.* Agents, Python and R do the same with `history.save`.

---

(history-save-anndata)=
## Save AnnData with this state

This is the way that needs no code; {doc}`../l_sessions_sharing/14_bring_your_work_back`
compares it with the ones in Python and R.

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
one step first, as for **Save…**. The state is then applied to the dataset
by the same rules as `apply_cellucid_session_to_anndata()` in Python and
`cellucid_apply_session()` in R
({doc}`../../python_package/e_jupyter_hooks/11_session_bundles_apply_session_to_anndata`):

| In the state | In the new file |
|---|---|
| A renamed field or category | The obs column or category renamed in place. The records that name a renamed column name it by its new name, the dataset's own among them: marker genes, an enrichment, a dendrogram, PAGA, an embedding density, doublet scores. A record of any other kind is left as it is. A category is named by its label as you see it, whether the column stores it as text, a number or true/false |
| A field you made (labels, a copy, a pushed column) | One obs column, named by the field's key; a field of categories also keeps the colors it is shown in, `uns['<key>_colors']` (Scanpy's place for a column's colors): in the view in focus, the colors you or an agent gave its categories, the rest as it opens (a field made from highlight pages in its pages' colors, any other in Cellucid's own); a column without categories has none there |
| The colors of a column renamed or relabeled | Carried with it: to the new name, and a merged category keeps its first category's color ({ref}`the full rule <apply-column-colors>`) |
| A column of the dataset you or an agent recolored, in the view in focus | Its colors, `uns['<column>_colors']`, as it is shown: the categories recolored in their new colors, the rest as the column opens (the file's colors for it, else Cellucid's own), under the column's and categories' names after the save's renames; the plan's `column-colors` row says `write`, `unchanged`, or why not (a column that is not categorical, none of its categories there) |
| A highlight group, on any page | One true/false obs column, `cellucid_highlight__<page>__<group>` |
| What Compute made: Leiden clusters, a UMAP, the neighbor graph | Under scanpy's own keys, as scanpy writes them: `obs['leiden']` (a categorical), `obsm['X_umap']`, `obsp['connectivities']` and `obsp['distances']`, with their records `uns['leiden']`, `uns['umap']` and `uns['neighbors']`, so scanpy, scVelo and CellRank read the file as their own. A result computed on some of the cells leaves the others without a category, with NaN coordinates and without edges. Each result written is recorded with its recipe in `uns['cellucid']['computed']` ({ref}`the structures <computed-results-in-a-file>`) |
| A gene set | Kept in `uns['cellucid']['gene_sets']`, and one true/false column, `cellucid_gene_set__<name>`, true on the genes the set lists, on the genes the data mapping reads: `var`, or `raw.var` when it reads the raw matrix |
| A Marker genes or Enrichment result shown | `uns['rank_genes_groups']`, as scanpy keeps it, or `uns['enrichment']`: its settings, its library file and a table with a row a group and gene set ({ref}`the records <marker-genes-in-a-file>`) |
| Filters, colors, views, the camera, the other analyses, the expression values | Not written: they are how the data was shown, not the data (X keeps its values); the colors of the fields you made, and of the dataset's columns recolored, go with their columns (above) |
| The save itself | One record added to `uns['cellucid']['history_applied']`, with the package `web`, the step applied, its expression values (`expression`: `{normalize, log1p, target}`, what the genes were shown in, the target `{rule, sum, cells}`) and the SHA-256 of the "Current state" session file of that state |

Everything else is copied as the dataset stores it: every cell, whichever
cells are open, every layer, `raw`, every embedding and graph, every value
with its type. A dataset of several modalities (a MuData, or an R object with
several assays) is saved as a Cellucid-ready MuData: the fields and
highlights you made go to its global obs, and the gene set columns to the var
of the modality the data mapping reads. A modality's own column
(`rna:leiden`) you renamed, relabeled or recolored is so in the modality:
`mod['rna'].obs`, its colors in `mod['rna'].uns`. It works for every format Cellucid opens.

A few things to know:

- **Computed results that are not here.** A result this browser does not hold
  the values of (opened from a file that carried its recipe only, or removed
  to make room) is left out of the copy, and the save's (i) says so:
  **Make** it in **Analysis › Computed**, then save again. A copy never
  computes.
- **Results of clusters you computed again.** What was computed by the earlier
  clusters (marker genes, an enrichment, PAGA, a dendrogram, an embedding
  density) is left out, and the save's (i) says so: cluster 3 is of other cells
  now. Compute it again on the clusters as they are, then save again.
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

**While it runs**, a notification shows how far it is, how fast it reads and
how long is left, with **Cancel**; its **(i)** says the step under way and how
much is read. It ends with one line, such as *Saved in 12 s · 412 MB · 2 left
out*. Its **(i)** then says it in full (*Saved PBMC with this state.zarr.zip
(412 MB): 5 changes applied, 2 items left out.*) and lists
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
(`viewer.history_anndata_save(save_to="PBMC with this state.zarr.zip")` in Python,
`cellucid_history_anndata_save()` in R; without `save_to` the browser downloads it). Their copy replaces a result an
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
folder opened from this computer (`Only an AnnData Zarr folder opened from this
computer.`: a file, a `.zarr.zip`, a link, a served store), when it is an
AnnData whose proteins are a modality ({ref}`anndata-protein-tables`: a copy
writes it as a MuData), or when the page
no longer holds the folder (`Open the folder with Open data › Open… first.`).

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
not finish; this one does.`); if finishing it changed the folder, the dataset
shows the folder as it is now and the save stops there: **Save** again to
write yours, with no reopen (should the dataset not be able to take the
folder in, the card says to open the folder again first). If another program changed the folder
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

## Open a shared history

How to open a session file, which dataset it opens first and what becomes of
your own work is in {doc}`../l_sessions_sharing/03_save_restore_ux`. A link
opens one too: {ref}`a-link-that-opens-a-session`.

A line above the graph says where the history in use comes from, until you
dismiss it (`✕`):

- `Shared · "T cell analysis" · 3 branches`, with **▶ Tour** and **Methods**;
- `Shared as a state, without its history · "T cell analysis"` for a file of
  the current state only.

A file of another dataset is refused with the reason
({doc}`../l_sessions_sharing/10_troubleshooting_sessions`); its steps can
still be replayed on the dataset shown (below).

---

(history-replay-another-dataset)=
## Replay a history on another dataset

A replay applies the steps of a saved history again, **by name**, on the
dataset shown, in a new history: color by the same field, hide the same
categories, keep the same genes. It is how you run the same workflow on your
next sample. Start one from:

- **Open… › Replay here** on a saved state of this browser (of this dataset
  or another);
- **Open… › Replay a session file here…** for a session file;
- **⋯ › Replay a saved history…** in the **History** header, which opens
  **Open…**.

The branch replayed is the history's main branch. A notification shows the
progress, with **Cancel**; a canceled replay keeps the steps applied before it,
and its card says how many (`Canceled, 3 of 16 steps applied`). Otherwise one sentence says how it went (`Replayed 16 steps: 14 applied; 2 steps
did not match.`), and the report opens by itself when a step did not match or there is something
to check.

**What a step does on the other dataset:**

| Step | On the other dataset |
|---|---|
| An action whose names exist there | Applied again (`✓`), or changed nothing because the state already was so (`=`) |
| An action naming a category by a number alone: a cluster, `0` | Applied, with a note to check it (*It names "0" in leiden by number …*). Clusters are numbered anew in every dataset, the largest first, so cluster 0 there and cluster 0 here are different cells, and a name given to the one is put on the other. A category you chose with **Use instead** has no note |
| An action naming a field or category that an earlier save or apply renamed in the dataset (a copy saved from the same history) | Applied to it, under the name it has there |
| An action naming groups of an analysis (its groups to test, Group A), or the group of a result it shows | Applied to the groups of the field they were chosen of. The analysis is set to that field with them, also where it shows another one here |
| An action naming a field, category or gene the dataset lacks | Kept in the new history, flagged with the reason (`✗`, *Did not match here: …*); it changes nothing |
| An action naming cells by their position (a lasso, a pushed column) | Applied where the cells are the same ([below](#history-replay-same-cells)), else kept, flagged with what differs |
| A step that holds only values (changes made while paused, merged steps, a fresh start, a shared state) | Flagged: its values belong to the dataset it was recorded on |
| A change made outside the history | Skipped (`–`) |
| A step recorded by a newer Cellucid | Flagged (*Recorded with a newer Cellucid*) |
| A step the file recorded with another version of its action (its parameters of another shape) | Shown with its values, counted when the file is loaded, and flagged (*Recorded with another version (…): shown, not replayable.*); never run |
| A step flagged where it was recorded | Kept, flagged |

(history-replay-same-cells)=
**When the cells are the same.** A position names a cell of one file, so
Cellucid checks that the cells here are the ones the history was saved on: the
file holds as many, and each lies where it did on the map the history was saved
with (or has its name, for a dataset with no map). Which of them are open does
not matter, nor does the dataset's ID: a subset of a file, or its cells in
another order, keeps the ID and has other cells, and the same cells under
another ID are the same. What cannot be confirmed is not applied: after a map
is computed again, the step says *These cells cannot be confirmed to be the
same, because the map differs (X_umap)*. Then make the step again here (the
same lasso, the same push), or replay on the file it was recorded on. A step
that names cells by what they are (a category, a range of a gene) is applied on
any cells.

Nothing is put back from the source: every step is applied again from what
the dataset shows. The new history's line above the graph says
`Replayed from Sample A: every step matched` (and how many are to check), how
many did not match, or how many were applied where the replay stopped, with
**Report…**; while the steps are applied it says `Replay from Sample A: not
finished`.

**The replay report** lists each step replayed with its mark (`✓` applied,
`=` changed nothing here, `✗` not applied with why, `–` skipped, `■` stopped);
clicking a step that was not applied shows it in the graph. The report is kept
with the history, so a saved and loaded replay reports the same.

An analysis runs only on the settings it was recorded with: where a step that
set one of them did not apply (Group A is a category that is not here), the
run is not applied either, says which step that was, and a figure panel of its
result is not added.

**Use other names.** A step that did not apply because a field, a category or
a gene it names is not here offers **Use instead ▾**: the fields, the field's
categories, or the genes that match what you type, as this dataset has them.
A name missing in several steps is chosen once. A step says one missing name at a
time: of its groups, the field first, then a group. Then:

- **Replay again with these names** shows where the replay started and
  replays the same steps from the same source (the saved state or the session
  file) in a new history, which keeps the names chosen (with any it was given
  before) and reports again. The first replay's history stays beside it:
  remove it when you no longer need it;
- **Keep as is** closes the report and keeps the replay as it is.

Where the replay came from (the saved state's id, or the session file's
name) is kept with the history. **Replay again** reads the steps from that
source: a saved state of this browser works any time; a session file only
while this page still holds it, so after a reload replay the file again from
**Open… › Replay a session file here…**. Only fields, categories and genes
are offered; a view named by a step is not mapped yet. The names chosen are
used for this replay only: the next sample starts without them.

(history-replay-code)=
### From a command line, Python or R

**Without a window**, the results in a folder:

```bash
cellucid replay pbmc.cellucid-session new_donor.h5ad --out "new donor"
```

```python
made = cellucid.replay("pbmc.cellucid-session", "new_donor.h5ad", "new donor")
made.matched                          # whether every step found what it names
made.steps[["label", "outcome", "reason", "note"]]
```

The steps are applied in this web app, held in a Chrome, Edge or Chromium of
your computer that nobody sees (it needs no screen or graphics card, so a
cluster's node will do; {ref}`the browser it uses <without-a-window>`). The
folder then holds

- the new history as a session file, which opens on the new dataset;
- its methods text;
- the table (CSV) and the plot (PNG) of each analysis that has a result;
- the figure of the view, with every cell in it unless the history turned the
  camera or framed the figure;
- `replay report.csv`: every step, what became of it, why it did not match and
  what to check.

Nothing in the folder is written over: a name already there is numbered. A step
that does not match is reported, and the next one is tried; the command then
ends with status 3 instead of 0, so a script over many samples can tell
({doc}`../../python_package/g_api_reference_coverage/api/cli`). Other names for
fields, genes and categories go in a file (`--mapping names.json`) or in
`mapping=`:

```json
{"fields": [{"from": "cell_type", "to": "celltype"}],
 "categories": [{"field": "leiden", "from": "0", "to": "3"}],
 "genes": []}
```

A step that read another file by its path, as an agent's `compute_ingest` reads a
reference (`atlases/lung.h5ad`), looks for it in the folder of the new dataset and
in the folders you name (`--folder`, `folders=`), and in no other. Where it is in
none of them the step does not match, and the report says which file it was.

**In an open viewer**, `viewer.replay_session("pbmc.cellucid-session")` in Python
and `cellucid_replay_session(viewer, "pbmc.cellucid-session")` in R do the same as
**Replay a session file here…**, with the same `history`, `branch` and `mapping`;
the result has the report. `viewer.history_replay(saved=...)` and
`cellucid_history_replay()` replay a saved state of the browser.

R has no replay without a window of its own: a browser nobody sees is driven
over two pipes of its own, which base R cannot give a process it starts. Where the
Python package is installed, `system2("cellucid", c("replay", ...))` runs the
command above.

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
dataset, into a scratch history that is not kept, and compares every part of
the state at its end with the branch's last step (times, generated ids and the
colors an analysis kept of its groups aside: a field a step made again under a
new id, with its colors and filters, is the same field). It says either `“Main” reproduced exactly (14 steps).` or which parts
differ and from which step (`Not reproduced: Highlights differs from step 9
(“…”).`). Use it before you publish a workflow.

The replay runs on what you see, and at its end you are back on the step you
were on. A step that could not run at all, because its field could not be read
(the host is failing, or the store changed on its host), gives no verdict: it
says `“Main” was not verified, because step 3 (“Color: sex”) could not
run: …`, and nothing else changes. Verify again once the data can be read.

---

## Next

- {doc}`../l_sessions_sharing/index`: session files in depth: what they hold,
  identity checks, troubleshooting.
- {doc}`04_tour_methods_and_report`: tour, pseudocode, methods paragraph,
  report.
