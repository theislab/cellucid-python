# Compute: the methods

**Audience:** wet lab + computational users (anyone who would otherwise run scanpy first)
**What you’ll learn:**
- What each Compute method calculates, and what it adds to the dataset
- Which options matter, and what the numbers a result answers mean
- Where a result differs from scanpy’s, and why

**Prerequisites:**
- A dataset loaded
- For the methods here, a latent space in the file (an integrated latent such as scVI or Harmony, or PCA)

---

## What Compute is

The analyses of this panel answer a question with a table or a plot. **Compute
is different: it calculates new data and adds it to the dataset**, as scanpy
does: a neighbor graph, an embedding, a column of clusters. What it adds is
data like any the file stores. You color and filter by a computed column, show
a computed embedding in a view, draw a computed graph’s edges, run Marker genes
on computed clusters, save it in a session and write it into a saved AnnData.

Each method stands for one scanpy function and takes that function’s
parameters under their scanpy names, so a result can be said in one scanpy
line. The exact list of options, defaults, keys and numbers of every method is
{doc}`15_compute_method_reference`, which is generated from the app’s own
method list.

| Method | scanpy | Adds |
|---|---|---|
| {ref}`Neighbors <compute-neighbors>` | `sc.pp.neighbors` | The neighbor graph: `obsp['distances']`, `obsp['connectivities']`, `uns['neighbors']` |
| {ref}`UMAP <compute-umap>` | `sc.tl.umap` | An embedding: `obsm['X_umap']` (`X_umap_3d` in three dimensions) |
| {ref}`Leiden clusters <compute-leiden>` | `sc.tl.leiden` | A column of clusters: `obs['leiden']` |

**A method computes what it needs first.** UMAP and Leiden clusters are
computed from a neighbor graph. When the dataset has none, neighbors are
computed first with their defaults, on the same cells, as a step of their own
in the history. Run Neighbors yourself only to choose its latent space or its
number of neighbors.

**The same result everywhere.** A result depends on the data, the options and
the seed, and on nothing else: not on the browser, not on the number of cores,
not on whether the page shares memory with its workers. That is what lets a
result be found again instead of computed again, be replayed on another
machine, and be named in a methods section.

**Each result answers numbers** about itself (how many cells, how many
clusters, how well the neighbor search did), and says in a sentence when
something about it should be known before building on it.

(compute-running)=
## Running a method

Compute is the last section of the Analysis panel. It has **one row a family
of methods** (Neighbors and embeddings, Clustering) and a last row,
**Computed**, that lists what was computed. One row of the panel is open at a
time, as for the analyses.

An open family row shows, top to bottom:

1. **Method**, when its family has more than one (Neighbors and embeddings
   offers Neighbors and UMAP).
2. **The options that matter most**, then **More options** for the rest.
   Every option has an (i) that says what it does. Nothing is recorded while
   you change options: the form is a draft.
3. **The status line**: one short line that says what a run would need and
   what it would cost on this computer, before you start it.
   - `561,947 cells · about 4 s`: it runs on these cells, in about this time.
   - `Needs neighbors · about 12 s`: the dataset has no neighbor graph, so
     neighbors are computed first; the time is for both.
   - `Updates neighbors first · about 15 s`: the graph was computed from
     something that has changed since.
   - `561,947 cells · computed already`: the result is kept in this browser;
     Run shows it.
   - `Cannot run as set`: Run would be refused (no latent space, a name the
     file stores). Run is off until the form changes.
   - `May not fit in this browser`: a price is never a refusal; Run stays
     yours to press.

   The **(i)** at the end of the line opens the detail: a table of the run
   as it stands (each step, what is made first, what is found computed
   already, the time of each, the cells, the most memory it holds, what it
   reads from the file, how many workers it runs on), and, when Run is off
   or a run may not fit, the whole sentence that says why and what would
   fit.
4. **Run**. Run records one step in the history when the result arrives (and
   one for each thing computed first). Undo takes it back.

**While it runs** the status line says so instead: `Leiden clusters · 42% ·
~5 s`, and **Cancel** stands beside Run. The line's (i) lists the run's
steps and which one is running. A second run waits its turn and says where
it stands: `Queued, 2nd · UMAP`. One computation runs at a time, on every
core. A run that fails says so on the line (`Neighbors failed`), with the
reason behind the (i).

**You keep working while it runs.** Open another row, color by a field, run
an analysis, undo: nothing waits for a computation. The result arrives as a
step at the point the history is at then. With **Show when done** on (it is
on in the form) the result is shown in the view in focus when it arrives
(the new embedding, the view colored by the new clusters), if you are still
where you were when you pressed Run. If you did something else in the view
meanwhile (colored by another field, filtered, selected cells, moved the
camera, changed what a view shows, moved to another view, undid a step), or
are drawing a lasso or dragging a selection when it arrives, the result is
added, nothing you are looking at changes and your gesture goes on: a
notification says
`UMAP computed` with a **Show** button, and the result's row in the Computed
list shows it the same way (its first button: **Show**, **Color by** or
**Use as graph**). Opening another row of the panel or changing a setting is
not doing something else. Turn Show when done off before Run to
have the result added with nothing shown changing in any case; you show it
later from the Computed list. Cancel stops a
computation at once and adds nothing; what it had already computed first
(the neighbors) stays.

**The time on the status line is an estimate.** The first time a method runs
on a computer, it is worked out from rates Cellucid ships with: what the
method took on one reference machine, the middle of three browsers; on
another computer the first estimate can be off by its speed.
From then on it follows what this browser measured on this computer, on the
number of workers the run will take.

**From the keyboard**: a row's header opens it with Enter, Tab reaches the
options, the line's (i), Run and Cancel in that order, and Enter presses the
one in focus. A screen reader hears the line when a run starts, at each
step and each quarter of its way, and when it ends, not at every percent.
The notification's **Show** is reached with Tab and pressed with Enter; a
screen reader hears what it shows (`Show, UMAP computed`).

(compute-computed-list)=
## The Computed list

The **Computed** row's header counts the results: **Computed (3)**. Open, it
lists them, the computations under way first.

Each result is two short lines: its name, then its method with its state
beside it (the cells it was computed on are the first of its numbers, in its
details). The name is where the result is found in the dataset,
as scanpy would write it: `obs/leiden`, `obsm/X_umap`, and for neighbors the
graph itself, `obsp/connectivities` (its distances and its `uns` record are
listed in its details and go with it). The same name is what an agent, Python
and R give to read or remove a result.

| State | Means |
|---|---|
| ready | Its values are here. |
| not made yet | The dataset names it (a session, a history move) but its values are not in this browser. They are computed when first needed, or with **Make**. |
| out of date | Something it was computed from has changed since: the cells shown, a filter, the data mapping. Its details say what, and at which step. |
| input changed | A result it was computed from is out of date or was computed again. |
| values changed | It was computed again by a newer version of Cellucid and came out different. |

Click a result (or press Enter on it) for its buttons, on one line, and its
details:

- **Show**, **Color by** or **Use as graph**, by what the result is: an
  embedding is shown in the view in focus, a clustering colors it, a graph
  becomes the data mapping's neighbor graph. Each is the ordinary action,
  and a step you can undo.
- **Run again**: the same method with the same options, on the data as it is
  now. It replaces the result under its name. A result **not made yet** has
  **Make** here instead: it computes the values from the result's own recipe
  and records no step.
- **Remove**: takes the result out of the dataset. When other results were
  computed from it, a dialog lists them and removes them with it. Undo brings
  a removal back; what the file stores is never removed. An analysis set to a
  result you remove keeps the setting and says the field is not in this
  dataset; what it already shows stays.
- **Before relying on it**: what is out of date and why, and anything the
  method itself reports (a neighbor search under its recall, cells left out).
- **Numbers**: what the method answers about the whole result (cells,
  clusters, modularity, recall).
- **Computed from**: every value the result depends on, as a table: its
  options as they were resolved, the arrays it read, its cells, its seed.
- **In scanpy**: the line that asks scanpy for the same, and **where it
  differs from scanpy**.

An embedding or a graph a notebook pushed is listed here too, with **Show**
or **Use as graph** and **Remove**; it was computed by no method, so it has
nothing to run again. Its details say what it is (an embedding or a neighbor
graph), its dimensions, who pushed it and where it is written.

(compute-kept)=
## Where results are kept, and where they go

**In this browser.** What a method computes is written to this browser's
storage, not kept in the page's memory, and read from there like data the
file stores. Come back to the same dataset and its results are still there.
**Session › Stored › Manage** lists a dataset's computed data as one row,
with each result behind *Results*, and removes what you tick. When the
browser needs room, results nothing refers to go first; one a step of your
history still names is **not made yet** from then on and is computed again,
with the same values, the first time something reads it. A dataset whose
file gives no version (for example a web address whose host says neither a date nor a
strong `ETag` for it, so a later visit could not tell the same bytes from
others) keeps its results for as long as it is open.

**In the history.** Every computation is a step: undo, redo and branch
across it; a step whose input changed is flagged, with the step that changed
it. The methods text, the pseudocode and the report say each computation
with what to cite ({doc}`../m_state_history/index`).

**In a session file.** A saved or shared session carries each result either
with its values or as its recipe (what it was computed from); the Share
dialog's **Results** and **Intermediates** choices decide which
({doc}`../l_sessions_sharing/02_what_gets_saved_and_restored`). A result
shared as its recipe is computed again where the file is opened, with the
same values.

**In a saved AnnData.** *Save AnnData with this state* writes every computed
result under the keys above, so scanpy reads the file as its own
(`sc.tl.leiden(adata)`'s `obs['leiden']`, `obsm['X_umap']`,
`obsp['connectivities']`, `uns['neighbors']`), and records what Cellucid
computed in `uns['cellucid']['computed']`
({ref}`history-save-anndata`). A result that is **not made yet** is left out
of the copy, which says so: **Make** it first.

**In Python and R.** `viewer.compute_neighbors()`, `viewer.compute_umap()`
and `viewer.compute_leiden()` (R: `cellucid_compute_neighbors()`, …) run a
method in the open viewer; `apply_cellucid_session_to_anndata()` and
`cellucid_apply_session()` write a session's computed results onto your
object. Nothing is computed in Python or R.

**For agents.** An agent has a tool for each method (`compute_neighbors`,
`compute_umap`, `compute_leiden`) and for what surrounds them
(`compute_price` before a run, `compute_list`, `compute_result`,
`compute_remove`, `compute_cancel`). It sees the same price you do and reads
a result's numbers; a long run asks you first, like any heavy work.

(compute-shared-options)=
## Options every method has

- **Cells**: what the method is computed on. *All open cells* (the default),
  *Visible cells* (the cells the view in focus shows, after its filters), a
  highlight page, or some categories of a categorical field. The cells it is
  not computed on get no value: a missing label, a row of NaN in an
  embedding, no edge in a graph. Computing Leiden clusters on the categories
  `T cells` of `cell_type` is how one cluster is split further.
- **Name** (scanpy’s `key_added`): the name the result is written under. Left
  blank, it is the method’s usual name: `neighbors`, `X_umap`, `leiden`. **A
  key the file stores is never replaced**: on a file that already has
  `obs['leiden']`, the usual name becomes `leiden_2`, and a name you type that
  the file stores is refused with one that is free.
- **When the key exists**: what happens when an earlier *computed* result has
  the name. *Replace it* (the default): the earlier one leaves with this
  step, and Undo brings it back. *Keep both*: the new one gets the next free
  number.
- **Show when done**: color by the new clusters, show the new embedding or
  draw the new graph in the view in focus once it is computed. Without it the
  result is added and nothing shown changes. If you do something else in the
  view meanwhile, or are drawing a lasso or dragging a selection when it
  arrives, the result is added without being shown; its notification offers
  **Show**, and so does its row in the Computed list.

(compute-neighbors)=
## Neighbors

**What it computes.** For every cell, its nearest cells in a latent space, and
from them the weighted neighbor graph (UMAP’s fuzzy simplicial set, the graph
scanpy computes) that UMAP, clustering and the later methods read.

**Options that matter.**

- **Latent space** (`use_rep`): the `obsm` array cells are compared in. Left
  to Automatic it is the latent space the data mapping names, else the best
  one by its name: a batch-integrated latent (`X_scVI`, `X_scANVI`,
  `X_pca_harmony`, `X_scanorama`, …) before `X_pca`, `X_pca` before `X_lsi`.
  An array named as an embedding (`X_umap`, `X_tsne`) is never taken.
- **Neighbors** (`n_neighbors`, 15): how many neighbors a cell has, the cell
  itself counted, as in scanpy. Fewer keep small groups apart; more give a
  smoother graph and broader clusters.
- Under More options: **Columns used** (`n_pcs`, the first columns of the
  latent space only) and the **Seed**.

**What it writes.** `obsp['distances']` (each cell’s neighbors with their
distances), `obsp['connectivities']` (the weighted, symmetric graph) and
`uns['neighbors']` (scanpy’s record of how the graph was made), under
scanpy’s own keys and in scanpy’s own form, so scanpy’s functions read them
as they read their own (`sc.tl.umap` and `sc.tl.diffmap` were run on the
record with scanpy 1.11.5). With a name `K` the
keys are `K_distances`, `K_connectivities` and `uns['K']`, as scanpy writes
them.

**Reading its numbers.** *Recall* says how many of each cell’s true nearest
neighbors the search found, measured on 2,000 cells searched exactly: the
mean, and the value for the hardest hundredth of the cells. The search aims
for a mean of 95% and 80% for the hardest hundredth; a result under that says
so. *Cells left out* counts cells whose latent row holds a value that is not
a number: they have no neighbors.

**How it differs from scanpy, and why.**

- *Its own search.* scanpy searches with pynndescent, compiled code that does
  not run in a browser and whose result depends on the threads it runs on.
  Cellucid’s search follows the same method (a forest of random-projection
  trees, then rounds of neighbor exchange), written so that the result is one
  result on any number of cores and in every browser. Under 5,600 cells it
  compares every pair, which is exact and cheaper there.
- *Wider lists.* The search keeps more candidates a cell than it returns,
  because recall follows the width of the lists, more so in latent spaces of
  many dimensions.
- *Exactly symmetric weights*, and a cell with fewer neighbors than asked for
  is weighed by the ones it has.
- *Euclidean distance and UMAP weights only*: the one combination every later
  method here reads.

**Cite.** McInnes, Healy & Melville (2018) for the graph’s weights, and Dong,
Charikar & Li (2011) for the search; the full references are in the
{ref}`method reference <compute-reference-neighbors>`.

(compute-umap)=
## UMAP

**What it computes.** A layout of the cells in two or three dimensions in
which cells joined in the neighbor graph lie near each other. Read which
cells are together; distances between far groups, and the sizes of groups,
mean little.

**Options that matter.**

- **Dimensions** (`n_components`, 2 or 3). Each is a result of its own:
  `X_umap` and `X_umap_3d`. A view shows either.
- **Minimum distance** (`min_dist`, 0.5): how tightly neighbors are packed.
  Smaller values draw dense, separate clumps; larger values keep the broad
  shape.
- Under More options: the **Neighbor graph** it is computed from, **Spread**,
  **Epochs** (`maxiter`, 300), **Learning rate** (`alpha`, 1),
  **Repulsion** (`gamma`), **Negative samples** and the **Seed**.

**What it writes.** `obsm['X_umap']` (or `obsm['X_umap_3d']`) and
`uns['umap']` with the curve parameters scanpy records. The embedding is
enabled in the data mapping at once, so every view can show it; *Show when
done* shows it in the view in focus. A dataset that had no embedding to show
shows this one.

**How it differs from scanpy, and why.**

- *It starts from PCA, not from a spectral layout.* The start is the
  principal components of the latent space the graph was made from. A
  spectral start needs an eigendecomposition of the whole graph, which is the
  slowest part of a UMAP at millions of cells and differs between libraries;
  the principal components are read once and give the same start everywhere.
- *Every epoch moves all cells from the positions the epoch before left.*
  umap-learn moves cells in place in whatever order its threads reach them,
  so its result changes with the thread count. Here an epoch is a function of
  the epoch before, on any number of cores.
- *300 epochs at every size.* umap-learn runs 500 for small datasets and 200
  for large ones. On the reference datasets the layout keeps each cell's
  neighbors as well as umap-learn’s does, within 0.005 of its
  trustworthiness (the measurements are in the developer docs’ Compute
  decision record).
- *Three dimensions are `X_umap_3d`.* scanpy writes any UMAP as `X_umap`, so
  a 3D run replaces the 2D one. Here both stand side by side, under the names
  the data mapping already reads.
- A cell whose latent row holds a value that is not a number gets no
  position.

**Cite.** McInnes, Healy & Melville (2018); the full reference is in the
{ref}`method reference <compute-reference-umap>`.

(compute-leiden)=
## Leiden clusters

**What it computes.** Clusters of cells that are densely joined in the
neighbor graph: the usual step before naming cell types. It writes one
categorical column, with the clusters numbered `0`, `1`, … from the largest.

**Options that matter.**

- **Resolution** (1): how fine the clusters are. Higher values give more,
  smaller clusters. **Each resolution is a column of its own**: 1 writes
  `leiden`, 0.5 writes `leiden_r0.5`, so several can be compared side by
  side, colored by, and tested for markers.
- **Cells**: computing on some categories of a field clusters those cells
  alone, on the part of the graph that joins them.
- Under More options: the **Neighbor graph**, **Iterations** (2) and the
  **Seed**.

**What it writes.** `obs['leiden']` (or `leiden_r<resolution>`), a categorical
column, and `uns['leiden']` with scanpy’s record of the parameters.

**Reading its numbers.** *Clusters*, the *largest* and the *smallest* cluster
in cells, and the *modularity*: how much denser the clusters are inside than
chance would make them, the quantity the algorithm maximizes. Modularities
compare runs at one resolution, not across resolutions. *Cells in no cluster*
counts cells that have no edge to another of the cells clustered.

**How it differs from scanpy, and why.**

- *Its own implementation.* scanpy calls leidenalg or igraph, which are
  compiled libraries under the GPL. Cellucid implements the published
  algorithm (Traag, Waltman & van Eck) so that it runs in the browser and
  gives one result on every machine. Cells are not grouped label for label
  as either library groups them. The modularity reached was higher than
  igraph's and leidenalg's at the same two iterations at resolutions 0.5
  and 1 on a dataset of half a million cells, and at resolution 2 within
  the spread between its own seeds of igraph's (the numbers are in the
  developer docs’ Compute decision record).
- *Two iterations by default*, as scanpy recommends with its igraph flavor;
  scanpy’s older default runs until an iteration changes nothing.
- *A cell with no edge is in no cluster.* scanpy makes such a cell a cluster
  of one. Here its label is missing, so a thousand cells without neighbors
  do not become a thousand clusters.
- *A resolution other than 1 has its own column name*, where scanpy writes
  every run as `leiden`.

**Cite.** Traag, Waltman & van Eck (2019); the full reference is in the
{ref}`method reference <compute-reference-leiden>`.

---

## Related pages

- Every option, default, key and number: {doc}`15_compute_method_reference`
- Marker genes of computed clusters: {doc}`08_analysis_mode_genes_panel`
- Which stored arrays are the embeddings, the neighbor graph and the latent
  space: {doc}`../b_data_loading/index`
- Sessions and what they keep of a computed result: {doc}`../l_sessions_sharing/index`
