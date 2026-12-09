# Tutorial: an agent clusters an atlas and shows you

**Audience:** anyone who wants an agent to run a standard analysis while they
watch, and to keep what it showed
**Time:** about 10 minutes, most of it reading the agent's reply
**What you'll do:** on the He lung atlas, ask the chat's agent to cluster the
cells from the scVI latent, find each cluster's marker genes and how the
clusters connect, and show you; read its reply's figures, see one go out of
date and come back, reopen the chat after a reload, export it, share it, write
it onto your own object in Python or R, and replay the same steps on another
atlas

**Prerequisites:**
- A browser, and an API key of Anthropic or OpenAI for the chat
  ({doc}`../g_agents/01_chat_bar`). Its use is billed to your account
- {doc}`14_compute_methods` explains each method the agent runs;
  {doc}`../g_agents/03_permissions_and_what_agents_see` what it may do without
  asking you, and what it is sent

This is scanpy's clustering workflow, `sc.pp.neighbors(adata, use_rep="scvi")`,
`sc.tl.umap`, `sc.tl.leiden`, `sc.tl.rank_genes_groups` and `sc.tl.paga`, run
by an agent with {doc}`Compute <14_compute_methods>`'s tools in the chat. Each
of its changes is one step of the history, marked as the agent's, that you can
undo; every result is added to the dataset under scanpy's keys
(`obsp['neighbors_2_connectivities']`, `obsm['X_umap_2']`, `obs['leiden']`,
`uns['paga']`). The pictures the agent shows you are figures of its reply:
each is kept as the recipe that drew it, not as an image, and is drawn again
from it.

% Every step below is walked by cellucid's
% tests/browser/agent-workflow4.spec.mjs in each browser engine, with a
% scripted model; tests/browser/live-agents/workflow4.spec.mjs runs it with
% Claude Haiku, Sonnet and Opus.

:::{admonition} The data
:class: note

The developing human lung, from
[He et al. (2022)](https://doi.org/10.1016/j.cell.2022.11.005), as the sample
picker's **Developing human lung (He)** sample publishes it: 71,650 cells,
cell types (`cell_type`, and the levels `LVL0` to `LVL3`), samples
(`sample_ID`), an scVI latent space (`scvi`), a PCA, a neighbor graph and
UMAPs in one, two and three dimensions. Step 8 replays the workflow on the
**Developing human gonad (Garcia)** sample, from
[Garcia-Alonso et al. (2022)](https://doi.org/10.1038/s41586-022-04918-4)
(219,731 cells), which holds the same kinds of data.
:::

---

## 1. Open the atlas and the chat

In the **Session** panel, under **Sample dataset**, choose **Developing human
lung (He)**. Click **Ask an agent** at the foot of the plot (or press `/`),
open **Chat settings**, choose the provider, paste your key and choose a
model ({doc}`../g_agents/01_chat_bar`).

## 2. Ask

Write:

> Cluster this atlas from its scVI latent, find each cluster's markers and how
> the clusters connect; show me.

The agent works through the tools one at a time, each a line of its turn that
says what it is doing and then what it did. A whole answer is these steps;
models differ in how they take them, and you can ask for any step one left
out:

1. **Neighbors** of `scvi` (`compute_neighbors`): a graph of each cell's 15
   nearest cells in the latent space, written (unless the agent names it) as
   `obsp['neighbors_2_connectivities']` and `['neighbors_2_distances']` (the
   file stores a graph of its own as `connectivities`, which is never
   replaced). Its line says the share of true neighbors the search found.
2. **UMAP** of that graph (`compute_umap`), shown in the view in focus. He
   stores UMAPs of its own, and a model may show those instead: ask for a
   UMAP of the new graph if you want one.
3. **Leiden** clusters of the same graph (`compute_leiden`), colored by.
4. **Marker genes** grouped by the clusters (`analysis_markers_set`, then
   `analysis_run`): the genes of each cluster against the rest, in the
   Analysis panel.
5. **PAGA** by the clusters (`compute_paga`): how strongly each pair of
   clusters is joined in the graph, written as `uns['paga']`, and its graph
   drawn over the cells (**Show PAGA graph**,
   {doc}`../c_core_interactions/09_paga_graph_overlay`).
6. Two pictures: one of the view (`view_picture`), and one of PAGA's
   **Connectivity of the groups** (`analysis_picture`), the plot its row in
   **Computed** draws. A model often shows only the view; then ask "Show me
   PAGA's connectivity of the clusters too".

Work estimated to take longer than about ten seconds on your device asks
first: a card under the chat says what the agent asks to do and how long it
should take. **This chat** lets it go on in this chat without asking again
({doc}`../g_agents/03_permissions_and_what_agents_see`).

A careful agent names the graph it made when it computes the UMAP, the
clusters and PAGA. Left unnamed, a method reads the dataset's mapped graph
(**Data mapping**), which is the one the file stores until a computed graph is
shown; ask it to use the new graph if its lines say otherwise.

## 3. Read the reply and its figures

The reply shows its pictures where it writes them, each as a **figure card**:
the picture, its caption, and one line saying what it is of, such as
`After step 7` (the step the history was at when it was drawn). Click the line to see the
recipe: the tool and its parameters, the size, the step, and what the card is
compared by. Click the picture to open it large; **PNG** there downloads it.

Each card follows what it shows:

- **Color by `cell_type`** in **Coloring & filtering**. The view's card now
  says `Of step 7 · changed since`, keeping the picture as drawn: the view
  shows something else. **Show step 7** takes the history back to that step,
  and the card is `After step 7` again.
- The PAGA card stays `After step 7` throughout: it is of PAGA's own result,
  which coloring does not change. Computing another result does not change it
  either; computing PAGA again does.

## 4. Reload

Reload the page and choose **Continue where you left off**. The chat comes
back as you left it. What is kept in this browser is the conversation's text
and each figure's recipe, never a picture: each card draws its picture again
from its recipe, at the size it was drawn.

The page computes again, from their recipes, the results the state shown
needs (the layout shown, the clusters colored by, the PAGA graph drawn). A
diagnostic card whose result's values are not here yet says `Not made here`,
with **Make**, which computes them from the recipe (no step) and draws the
picture.

## 5. Export the chat

**Export the chat (Markdown)** in the chat's header downloads a ZIP:
`conversation.md` with each figure written as an image line
(`![…](figures/f1.jpg)`) and the recipe under it, and `figures/` with each
picture as a JPEG at the size it was drawn, on the plot's background. A figure
of a step the history no longer shows is drawn at its step, and the step shown
is put back. A chat without figures exports as one `.md` file.

## 6. Share it

In the **State** panel, **Share…**, tick **Conversations**: the summary line
adds how many figures go and the size of their pictures. Choose the
**Results**:

- **Include**: the results' values go with the file. Whoever opens it sees
  the conversation with the pictures you saw, of the steps they were of.
- **Compute on open**: the file is smaller; the page that opens it shows the
  pictures as shared while it computes the results again, and each card is of
  the step shown once it has.

**Save file** writes the `.cellucid-session`. Opened with **Load… › Open a
session file…**, the chat panel shows the shared conversation
({doc}`../m_state_history/06_sharing_and_replay`).

## 7. Write it onto your own object

The History's **⋯ › Save AnnData with this state…** writes a copy of the atlas
with every result under scanpy's keys
({ref}`history-save-anndata`). To write the same results onto your own
AnnData, the session shared with **Include** is applied by cellucid-python,
computing nothing; the figures in the file are read and left alone (a picture
changes no data):

```python
import anndata, cellucid

adata = cellucid.restore_original_order(anndata.read_zarr("he.zarr"))
cellucid.apply_cellucid_session_to_anndata(adata, "he-workflow4.cellucid-session", dry_run=False)
adata.obs["leiden"].value_counts()                     # the clusters, as the browser computed them
adata.uns["paga"]["connectivities"]                    # PAGA's joins between them

session = cellucid.read_session("he-workflow4.cellucid-session")
for conversation in session.conversations():
    for figure, (mime_type, data) in conversation["figures"].items():
        open(f"{figure}.jpg", "wb").write(data)       # the pictures the reply showed
```

In R, on a SingleCellExperiment or a Seurat object of the same cells, each of
the atlas's embeddings a reduction:

```r
library(cellucid)
sce <- cellucid_apply_session(sce, "he-workflow4.cellucid-session", dry_run = FALSE)
SingleCellExperiment::colPair(sce, "neighbors_2_connectivities")
S4Vectors::metadata(sce)$paga
```

Each writes the values the copy holds
({doc}`../../python_package/e_jupyter_hooks/11_session_bundles_apply_session_to_anndata`,
{doc}`../../r_package/d_viewing_loading/06_hooks_selection_and_sessions`).

## 8. Run the same workflow on another atlas

In the **State** panel, **Load…**, save the history as **Steps only**: a
replay plan with no cells and no values. Open **Developing human gonad
(Garcia)** from the sample picker, then **Load… › Replay here** on that saved
state. Every step runs again on Garcia by name, in a new tracker: neighbors of
Garcia's own `scvi`, its UMAP, its Leiden clusters, the marker genes of those
clusters, and PAGA of them, drawn over its cells
({ref}`history-replay-another-dataset`). The replay's line says
`every step matched`.

---

## Related pages

- The chat, its turns and its figures: {doc}`../g_agents/01_chat_bar`
- What an agent may do without asking, and what it is sent: {doc}`../g_agents/03_permissions_and_what_agents_see`
- What each method computes and how it differs from scanpy: {doc}`14_compute_methods`
- The PAGA graph over the cells: {doc}`../c_core_interactions/09_paga_graph_overlay`
- Sharing, loading and replaying a history: {doc}`../m_state_history/06_sharing_and_replay`
- The same clustering by hand, from a raw 10x file: {doc}`16_tutorial_counts_to_clusters`
