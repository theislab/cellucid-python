# Tutorial: a trajectory on Pancreas

**Audience:** anyone who wants to order cells along a developmental process
**Time:** about 15 minutes, most of it reading the results
**What you’ll do:** on the Pancreas sample, order the cells from a progenitor
type by diffusion pseudotime, start again from a cell you click, compute
Palantir's pseudotime with each cell's fates, draw PAGA's graph of the clusters
over the cells, follow the genes along each lineage, check the order against
RNA velocity, and save it all, in the browser, with nothing installed

**Prerequisites:**
- A browser. The data is the **Pancreatic endocrinogenesis (scVelo)** sample;
  your own data works the same way ({ref}`tutorial-trajectory-own-data`)
- {doc}`14_compute_methods` explains each method; {ref}`compute-root` the root

This is the trajectory workflow of scanpy and Palantir, done with
{doc}`Compute <14_compute_methods>`: a diffusion map, diffusion pseudotime
(DPT) from a root, Palantir's pseudotime and fates, PAGA, and gene trends.
Every step adds data to the dataset under scanpy's or Palantir's keys
(`obs['dpt_pseudotime']`, `uns['iroot']`, `obsm['palantir_fate_probabilities']`,
`uns['paga']`, `varm['gene_trends_Beta']`) and is one step of the history you
can undo. The numbers below are those of the references the methods are
tested against (scanpy 1.11.5, Palantir 1.4.6 and scVelo 0.3.4, run on the
same file); the same steps on the same file give the same results in every
browser.

% Every step below is walked by cellucid's
% tests/browser/compute-workflow-trajectory.spec.mjs in each browser engine, and
% each number written in bold is one its references hold
% (tests/compute-tutorial-contract.test.mjs).

:::{admonition} The data
:class: note

The pancreas of mouse embryos at E15.5, from
[Bastidas-Ponce et al. (2019)](https://doi.org/10.1242/dev.173849), as
scVelo's pancreas vignette uses it: **3,696 cells**, 3,753 genes, the
clusters `clusters` (Ductal, Ngn3 low EP, Ngn3 high EP, Pre-endocrine, and
the endocrine Alpha, Beta, Delta and Epsilon cells), a neighbor graph, a PCA
and three UMAPs, each with its RNA velocity (`velocity_umap`). Endocrine cells
arise from ductal progenitors through Ngn3-expressing precursors, so the
process has one start and four ends. What the sample holds:
{doc}`../b_data_loading/10_standard_pancreas_dataset`.
:::

---

## 1. Open the sample

Choose **Pancreatic endocrinogenesis (scVelo)** among the samples of the window
Cellucid begins with (with another dataset open: **Session › Open data › Sample
dataset**). It opens on its 2D UMAP (`X_umap`), an embedding
its velocity was projected on; press `3` for the one in 3D. In
**Coloring & filtering**, color by `clusters`.

## 2. DPT from the ductal cells

Open the **Analysis** panel, then **Compute › Trajectory**. **Method** is
**DPT**. Its line says `Needs a root`: a pseudotime starts somewhere, and only
you can say where.

Under **Root**, choose the field `clusters` and the category **Ductal**. The
word beside **Root** says **Earliest cell**: the run takes the Ductal cell at
the end of the first diffusion component facing away from the other cells,
the cell a scanpy tutorial picks by hand. The line now says
`First diffusion map · ~…`: the sample stores no diffusion map, so one is
computed first, from the sample's neighbor graph. Press **Run**.

```{figure} ../../../_static/screenshots/analysis/compute-trajectory-root-ductal.png
:alt: The Trajectory row open on DPT on the Pancreas sample at the narrowest sidebar: Root with the word Earliest cell, its field clusters and its category Ductal, Pick on the plot and By name under them, and the status line First diffusion map above Run.
:width: 488px

DPT with its root set to the Ductal cells of `clusters`.
```

Two steps land: **diffusion map** (`obsm['X_diffmap']`, 15 components) and
**DPT** (`obs['dpt_pseudotime']`, and the root in `uns['iroot']`). With **Show
when done** on, the view is colored by the pseudotime, from 0 at the root to 1 at
the farthest cell. In **Computed**, open the DPT result:
**Root cell** is the cell it started from, **561**, ringed on the plot while
the details are open, and **Cells not reached** is **2**. The sample's neighbor graph
falls into three connected parts: the cells, and two cells with no neighbor
in it, which the root cannot reach and which have no pseudotime.

Its plot, **Pseudotime by group**, puts the clusters in order of their median
pseudotime: Ductal, Ngn3 low EP, Ngn3 high EP, Pre-endocrine, then the four
endocrine types, each above Pre-endocrine. That is the known order of
endocrinogenesis, found from the root alone.

```{figure} ../../../_static/screenshots/analysis/tutorial-pancreas-dpt.png
:alt: The Pancreas 2D UMAP colored by dpt_pseudotime, the root cell ringed, and the DPT result opened in Computed with its plot Pseudotime by group.
:width: 1440px

The Pancreas UMAP colored by diffusion pseudotime, its root ringed.
```

The same in scanpy, from the same root, as the result's **In scanpy** lines
say it (the first line gives scanpy a record of the graph where the file has
none; this sample stores one, so it changes nothing here):

```python
adata.uns.setdefault("neighbors", {"connectivities_key": "connectivities", "distances_key": "distances", "params": {"method": "umap", "n_neighbors": int(adata.obsp["connectivities"].nnz / adata.n_obs)}})
sc.tl.diffmap(adata, n_comps=15, random_state=0)
cells = np.flatnonzero(adata.obs["clusters"] == "Ductal"); first = adata.obsm["X_diffmap"][:, 1]
root = int(cells[np.nanargmin(first[cells])] if np.nanmean(first[cells]) <= np.nanmean(np.delete(first, cells)) else cells[np.nanargmax(first[cells])])
adata.uns["iroot"] = root
sc.tl.dpt(adata, n_dcs=10)
```

## 3. The root, clicked

A root can be a cell you choose. With the DPT result's details still open, its
root is ringed on the plot. In the Trajectory row, press **Pick on the plot**:
the word says **Click a cell · Esc**. A drag still turns the view; a click
takes a cell. Click the ringed cell. The word says **Picked cell**, and the
category beside it is **Ductal**, the cell's own.

Under More options, set **When the key exists** to **Keep both**, and press
**Run**. The new pseudotime is `dpt_pseudotime_2`, and its values are the
first one's, byte for byte: the same root gives the same result.

A picked cell is recorded with its category. Replayed on another dataset, the
step starts from the earliest cell of the same category, since the cell's
position names another cell there, and the replay says so
({ref}`compute-root`).

## 4. Palantir: a pseudotime with fates

DPT orders the cells, but does not say which end each cell is heading to.
Palantir does. In **Compute › Trajectory**, choose **Palantir**. Set **Root**
as before (`clusters`, **Ductal**). Under **Terminal states**, choose
**Categories of…**, the field `clusters` and its **Alpha**, **Beta**, **Delta**
and **Epsilon**: the four ends of the process. (Left at **Found automatically**,
Palantir's rule finds too few
ends on this sample to tell fates apart; the result would say so.) The
line says `First Palantir map · up to …`: Palantir's diffusion maps are
computed first, from the sample's PCA, and the time is of the most refinements
the run can make. Press **Run**.

```{figure} ../../../_static/screenshots/analysis/compute-trajectory-palantir-terminal-states.png
:alt: Palantir's form in the Trajectory row on the Pancreas sample at the narrowest sidebar: Root the earliest Ductal cell of clusters, and Terminal states by categories of clusters with Alpha, Beta, Delta and Epsilon ticked in its open list.
:width: 564px

Palantir, from the Ductal cells to the four endocrine types.
```

It writes `palantir_pseudotime`, `palantir_entropy` (how undecided a cell's
fate still is), and `palantir_fate_probabilities`, one column a fate. Each
fate is a field of its own: in the color menu, under
`obsm['palantir_fate_probabilities']`, color by
`palantir_fate_probabilities[Beta]` and the cells heading to Beta light up,
the Beta cells brightest. Color by `palantir_entropy`: it is high in the
ductal cells, whose fate is still open, and low in the endocrine types, which
have reached theirs.

In **Computed**, open the result. **Fates by group** gives each cluster's mean
probability of each fate: each endocrine type is led by its own fate. The
pseudotime orders the clusters as DPT did.

```{figure} ../../../_static/screenshots/analysis/tutorial-pancreas-palantir.png
:alt: Three views of the Pancreas 2D UMAP in a grid: colored by palantir_fate_probabilities[Beta], by palantir_pseudotime, and by palantir_entropy.
:width: 1440px

Palantir's Beta fate, its pseudotime and its entropy.
```

The same in Palantir, from the same root:

```python
palantir.utils.run_diffusion_maps(adata, n_components=10, knn=30, pca_key="X_pca", seed=0)
palantir.utils.determine_multiscale_space(adata)
cells = np.flatnonzero(adata.obs["clusters"] == "Ductal"); first = adata.obsm["DM_EigenVectors"][:, 1]
root = int(cells[np.nanargmin(first[cells])] if np.nanmean(first[cells]) <= np.nanmean(np.delete(first, cells)) else cells[np.nanargmax(first[cells])])
early_cell = adata.obs_names[root]
palantir_of = adata[np.isfinite(adata.obsm["DM_EigenVectors_multiscaled"]).all(axis=1)].copy()
terminal_states = palantir.utils.find_terminal_states(palantir_of, ["Alpha","Beta","Delta","Epsilon"], "clusters")
palantir.core.run_palantir(palantir_of, early_cell, terminal_states=terminal_states, num_waypoints=1200, knn=30, max_iterations=25, use_early_cell_as_start=False, seed=0)
for key in ("palantir_pseudotime", "palantir_entropy"): adata.obs[key] = palantir_of.obs[key]
adata.obsm["palantir_fate_probabilities"] = palantir_of.obsm["palantir_fate_probabilities"].reindex(adata.obs_names); adata.uns["palantir_waypoints"] = palantir_of.uns["palantir_waypoints"]
```

Palantir's own neighbor search stops on a cell with no coordinates (a row of NaN, which Cellucid's diffusion maps
hold for a cell with no edge), so the lines run it on the cells that have them and write its results back on every
cell.

## 5. PAGA: how the clusters connect

In **Compute › Trajectory**, choose **PAGA**, set **Groups** to `clusters`
and press **Run**. Its notes say that the sample's graph has no
distances beside it, so each of its entries was counted as an edge both ways
(scanpy counts each cell's nearest neighbors from the distances a neighbors run
keeps).

With **Show when done** on, the graph is drawn over the cells: a node at each
cluster's centroid, sized by its cells and colored as the legend colors it,
and an edge between two clusters joined more than chance would join them. The
**PAGA graph** block of the **Visualization** panel now appears. Move **Edge
threshold** to **0.10** (one step of the history): the weak edges go, and the
strong links between the clusters stay. The line under the block says how
many groups and edges it draws: **8 groups · 10 of 14 edges**, the pairs of
clusters joined at 0.10 or more among the 14 PAGA joins at all. Choose
**Tree** in **Edges** for the spanning tree alone.

```{figure} ../../../_static/screenshots/analysis/tutorial-pancreas-paga.png
:alt: The Pancreas 2D UMAP colored by clusters with the PAGA graph at threshold 0.1 over it, and the PAGA graph block of the Visualization panel with its line 8 groups · 10 of 14 edges.
:width: 1440px

PAGA's graph of the clusters at threshold 0.1, over the cells.
```

In the **Figure export** panel open **Download**, choose **SVG** and press
**Export**: the figure
draws the same graph, one node a cluster and the same edges, with a key in
its legend ({doc}`../c_core_interactions/09_paga_graph_overlay`).

## 6. Gene trends along each lineage

In **Compute › Trajectory**, choose **Gene trends**. **Pseudotime** says
`Automatic: palantir_pseudotime`, the pseudotime computed last, and the
lineages are its four fates. The sample keeps only the **3,753** genes its
source selected as highly variable, and stores no selection of them, so turn
**Only the selected genes** off to follow every one of them (left on, a gene
selection would be computed first). Press **Run**.

It writes, for each lineage, `varm['gene_trends_Beta']` (each gene's trend
over 100 bins of the pseudotime) and each gene's trend strength and peak
(`var['gene_trend_strength_Beta']`, `var['gene_trend_peak_Beta']`). Open the
result and expand **Gene trends**; choose **Beta** in **Lineage** and **By
peak** in **Order**. The genes are ordered by where they peak: *Neurog3* (Ngn3) peaks
early, in the precursors, and *Ins2*, insulin, at the end of the Beta lineage.
Each lineage ends on its own hormone: *Gcg*, glucagon, in Alpha; *Sst* in
Delta; *Ghrl* in Epsilon. Its table lists every gene followed by its strength:
the genes the process switches most come first.

```{figure} ../../../_static/screenshots/analysis/tutorial-pancreas-gene-trends.png
:alt: The gene trends result's diagnostic expanded on the Beta lineage of the Pancreas sample: every gene's trend along Palantir's pseudotime as a heat map, the genes ordered by their peak.
:width: 1440px

Every gene of the Beta lineage, in the order they peak.
```

## 7. Check the order against RNA velocity

The sample carries each cell's RNA velocity projected on the UMAP, an
estimate of where each cell is heading that knows nothing of the root. In
**Visualization › Vector field**, turn **Show overlay** on, and color by
`dpt_pseudotime`. Where the order is right, the flow runs toward larger values:
from the ductal cells into the endocrine types.

The references measure it as the share of cells whose velocity points up the
pseudotime's gradient on the UMAP: **0.637** for scanpy's DPT from this root
(**0.627** on average over the seeds of scanpy's diffusion map), and **0.750**
to **0.755** for Palantir's own from the same root. Cellucid's DPT from this
root is scanpy's, to float32 rounding, and so has its share; Cellucid's
Palantir is held to at least **0.66**, and its DPT to at least **0.61**, in
every browser.

```{figure} ../../../_static/screenshots/analysis/tutorial-pancreas-velocity.png
:alt: The Pancreas 2D UMAP colored by dpt_pseudotime with the velocity overlay on, the flow running from the ductal cells to the endocrine types.
:width: 1440px

The velocity overlay over the pseudotime: the flow runs up the order.
```

## 8. Keep it

Everything you computed is in the history and in this browser. Choose the
dataset under **My datasets** in the window Cellucid begins with, and it is
back; chosen among the samples instead, press **Continue** under *Continue
where you left off?*. To take it elsewhere:

- **A session** (**State › Session › Save…**, then **Save file**): the whole
  history with the computed results. The diffusion maps are intermediates:
  shared with **Compute on open**, they travel as their recipes and are
  computed again where the file is opened ({ref}`compute-kept`).
- **An AnnData** (the History's **⋯ › Save AnnData with this state…**): every
  result under scanpy's and Palantir's keys. `uns['iroot']` is the root's row
  in the saved file, so scanpy reads the file as its own:

  ```python
  # the PAGA graph, at the places uns['paga'] holds
  sc.pl.paga(adata, pos=adata.uns["paga"]["pos"], threshold=0.1, show=False)
  # DPT from the written uns['iroot'] and obsm['X_diffmap']
  sc.tl.dpt(adata, n_dcs=10)
  ```

  scanpy writes infinity for the two cells the root cannot reach, where
  Cellucid's column has no value.

  The PAGA is written only while `clusters` holds the categories it was
  computed on: rename a category and it is still written; merge two and it is
  left out, saying why.
- **Python or R**: `cellucid.apply_cellucid_session_to_anndata()` (Python) or
  `cellucid_apply_session()` (R), called with `dry_run=False` (R:
  `dry_run = FALSE`), writes the session's results onto your own
  object: the fates as a data frame (Python) or a reduction whose columns are
  the terminal states (R), the trends of each lineage, the root as scanpy's
  `iroot`, computing nothing
  ({doc}`../../python_package/b_concepts_mental_models/05_sessions_to_anndata_design`,
  {doc}`../../r_package/d_viewing_loading/06_hooks_selection_and_sessions`).

(tutorial-trajectory-own-data)=
## Your own data

Every step works on any dataset with a categorical field that names the start
of a process. With no neighbor graph, DPT computes neighbors first; with no
latent space either, a gene selection and PCA. Choose the root's category from
what you know of the biology (a stem or progenitor type), or click the cell
you trust most. Name the terminal states when you know the ends; leave them to
Automatic to see what Palantir finds. A dataset whose graph falls into several
parts is ordered within the root's part only: the other cells are counted as
not reached.

From a notebook the same steps are one call each:

```python
viewer.compute_dpt(root={"field": "clusters", "category": "Ductal"}, show=True)
viewer.compute_palantir(root={"field": "clusters", "category": "Ductal"},
                        terminal_states={"field": "clusters", "categories": ["Alpha", "Beta", "Delta", "Epsilon"]})
viewer.compute_paga(groups="clusters", show=True)
viewer.compute_gene_trends(pseudotime="palantir_pseudotime", use_mask=False)
```

and in R `cellucid_compute_dpt(viewer, root = list(field = "clusters",
category = "Ductal"))`, and so on.

---

## Related pages

- What each method computes, its options and how it differs from scanpy and Palantir: {doc}`14_compute_methods`
- Every option, default, key and number: {doc}`15_compute_method_reference`
- The PAGA graph over the cells: {doc}`../c_core_interactions/09_paga_graph_overlay`
- Fates and diffusion components as fields: {ref}`obsm-columns-as-fields`
- The vector field: {doc}`../i_vector_field_velocity/index`
- From a raw 10x file to clusters, the workflow before this one: {doc}`16_tutorial_counts_to_clusters`
