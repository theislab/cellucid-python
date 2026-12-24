# Tutorial: refine an atlas at full size

**Audience:** anyone who has an atlas with cell types and wants to refine it
in place, without leaving the browser
**Time:** about 15 minutes in Chrome, most of it the doublets run
**What you’ll do:** open the Suo atlas (560,646 cells) from a folder on your
computer, sub-cluster one cell type by drawing a line across it, check every
sample for doublets, save both into the folder the atlas was opened from, and
read the result in scanpy and in R

**Prerequisites:**
- Chrome or Edge. Saving into the folder needs a browser that can write to
  a folder of this computer; in
  Firefox and Safari every step works the same and the last saves a copy
  instead ({ref}`tutorial-refine-other-browsers`)
- The Suo atlas as a Zarr folder (step 1, about 590 MB)
- {doc}`14_compute_methods` explains each method; {ref}`compute-drawing` the
  drawing tools

This is the refining workflow of an atlas: a cell type that holds more than
one population is split by Leiden restricted to its cells, the samples are
checked for doublets, and both are written into the dataset under scanpy's
keys (`obs['leiden_R']`, `obs['doublet_score']`, `obs['predicted_doublet']`,
`uns['scrublet']`), so that scanpy reads the folder as its own and a Seurat
object can take the same results (step 5). Every
step is one step of the history you can undo, and the same steps on the same
folder give the same results in every browser.

% Every step below is walked by cellucid's
% tests/browser/compute-workflow-refine.spec.mjs in each browser engine (the
% save into the folder in Chromium, the copy in Firefox and WebKit, the second
% save, scanpy's plots, the packages' applies of the session); each step's time
% at Suo is held to its price by tests/browser/compute-scale.spec.mjs.

:::{admonition} The data
:class: note

The developing human immune system, from
[Suo et al. (2022)](https://doi.org/10.1126/science.abo0510), as the sample
picker's **Suo** sample publishes it: 560,646 cells from 25 samples
(`sample_ID`), 1,800 genes, 68 cell types (`cell_type`), a latent space
(`scanvi`), a neighbor graph and UMAPs in one, two and three dimensions. The
cells are stored in priority order, so a subsample shows the whole atlas at
once ({doc}`../b_data_loading/index`).
:::

---

## 1. Open the atlas from a folder

The sample picker opens Suo from the web, where nothing can be written back.
To refine it in place, take its folder: clone
[cellucid-datasets](https://github.com/theislab/cellucid-datasets) (or
download it as a ZIP and unpack it), and find `anndata/suo.zarr`. Work on a
copy of that folder if you want to keep the original as it is.

In the **Session** panel, under **File or folder**, click **Open…**, then
**Folder…**, and choose the `suo.zarr` folder itself
({doc}`../b_data_loading/03_browser_file_picker_tutorial`). The
**Subsampling** section of the Session panel starts `100% cells` once every cell
is open; a computer that cannot hold them all opens a subsample, and every
step below then works on its cells
({doc}`../b_data_loading/21_subsampled_loading`). The folder opens on its 2D
UMAP (`X_umap_2d`); in **Coloring & filtering**, color by `cell_type`.

## 2. Cut a cell type by drawing

Open the **Analysis** panel, then **Compute › Clustering**, and press **Draw
on the plot**. The tools are **Cut**, **Join**, **Separate** and **Scrub**;
**Cut** is chosen, and the line under them says `Draw a line across a
cluster`.

Draw a line across one cell type, from one side of it to the other, along
its longest extent. The cells near the line, on each side, are the two sides;
the cell type is the one most of them hold. The line says `Finding the
resolution` while that cell type alone is clustered at a ladder of rising
resolutions, then `Running at resolution …`, and the step lands: the cell
type is sub-clustered at the lowest resolution that splits the two sides
cleanly, the view is colored by the new column `leiden_R`, and the line says
`Split at resolution …`. Its (i) names the cell type, the resolution and the
clusters it made.

```{figure} ../../../_static/screenshots/analysis/tutorial-suo-cut-line.svg
:alt: Placeholder for a screenshot of Suo's 2D UMAP colored by cell_type, a line drawn across the long axis of one cell type, and the Clustering row with Draw on the plot on, Cut chosen, the line saying Finding the resolution.
:width: 480px

A line drawn across one cell type of Suo, with Cut.
```

Not every line splits a cell type. Where no resolution parts the line's two
sides cleanly, the line says `No resolution splits it cleanly` and nothing is
recorded: try the next cell type, or another line, since which cells fall on
each side is what decides it. The search on a type of 55,000 cells takes a
few seconds, and the step it leads to two or three more.

`leiden_R` is scanpy's column of a sub-clustering
(`sc.tl.leiden(adata, restrict_to=("cell_type", ["<the type cut>"]), key_added="leiden_R")`):
every other cell keeps its cell type, and the type cut is replaced by its
clusters, `<type>,0`, `<type>,1`, …, the largest first, in new colors. A
cell of the type with no edge to another of its cells keeps the type's own
name. In **Computed**, the Leiden result says
how many clusters it made and how many cells kept their category.

```{figure} ../../../_static/screenshots/analysis/tutorial-suo-leiden-r.svg
:alt: Placeholder for a screenshot of Suo's 2D UMAP colored by leiden_R after the cut, the cut cell type's clusters in new colors, and the line Split at resolution followed by the resolution found.
:width: 480px

The cut cell type, now clusters of `leiden_R`.
```

**Undo** (the History's, or Ctrl+Z) takes the cut back, and the view is
colored by `cell_type` again; **Redo** brings the same clusters. The step is
an ordinary Leiden step: replayed, by a session or an agent, it makes the
same clusters with no drawing. The other tools work the same way
({ref}`compute-drawing`): **Join** merges one cluster into another, **Separate**
finds the lowest resolution that keeps two regions you draw apart, and
**Scrub** recolors the view over a ladder of resolutions.

Press **Draw on the plot** again (or Escape) to leave drawing.

## 3. Check the samples for doublets

A doublet is two cells read as one. Doublets form within a capture, so each
sample is scored on its own. In **Compute › Prepare**, choose **Doublets**.
The line says `Needs a sample field`: a sample field is never guessed.
Choose `sample_ID` under **Sample field** (the fields named like samples are
listed first). The line now prices the run, `up to …`: until the run
has chosen each sample's genes, the most work it can do; press **Run**.

Each of the 25 samples is scored on its own: its genes selected, its
principal components found, doublets simulated from pairs of its cells, and
each cell scored by how many of its nearest neighbors are simulated
doublets. In Chrome the run takes about seven minutes on a computer doing
nothing else (410 s on the machine the tests run on, sixteen cores) and up to
twenty on a busy one with eight cores; Firefox takes longer. The
page stays responsive, and the run's progress and **Cancel** are on the row.

It writes `obs['doublet_score']`, `obs['predicted_doublet']` and
`uns['scrublet']` as scanpy writes them. Color by `doublet_score`: a doublet
of two cell types sits between them. In **Computed**, open the Doublets
result. Its numbers say how many cells were scored and how many are called
doublets (on Suo, 127 of the 560,646, with a threshold found in all 25
samples, the same in every browser); its plot, **Doublet scores by sample**, overlays a sample's observed
and simulated scores with its threshold, and its table has a row a sample:
its cells, the doublets simulated, the threshold, the cells called and
Scrublet's detected and detectable rates. A sample whose rate stands out from
the others is worth a second look before the next analysis.

```{figure} ../../../_static/screenshots/analysis/tutorial-suo-doublets.svg
:alt: Placeholder for a screenshot of the Doublets result open in Computed on Suo: its numbers, the Doublet scores by sample plot of the first sample with its threshold, and the table of samples with their rates.
:width: 480px

Doublet scores by sample, with each sample's threshold and rates.
```

To keep the doublets out of what follows, choose **Use › Hide the flagged cells
of predicted_doublet** on their row in **Computed**: the filter hides them in every view and every
analysis.

## 4. Save into the folder

Everything so far is in the history and in this browser. To apply it to an
R or Python object of your own later (step 5), share the session first,
before the save makes the results the folder's own: **State › Session ›
Save…**, **Results** and **Intermediates** on **Include**, then **Save
file** (`suo-refine.cellucid-session` below).

To write it into the atlas itself, open the History's **⋯** menu and choose **Save AnnData
with this state…**. The dialog asks where: **Into the folder suo.zarr** is
chosen, with the line `Adds to it; nothing it holds is rewritten.` Press
**Save**, and a question lists what the save does, one line a group, each
group's names behind a click: what it **adds** (`obs/leiden_R` with its
record `uns/leiden_R` and its colors `uns/leiden_R_colors`,
`obs/doublet_score`, `obs/predicted_doublet`, `uns/scrublet`) and, beside
them, Cellucid's records in `uns['cellucid']`. Press **Save into the folder**. The first time, the
browser asks whether Cellucid may change files in the folder: allow it.

```{figure} ../../../_static/screenshots/analysis/tutorial-suo-save-into-folder.svg
:alt: Placeholder for a screenshot of the question Save into suo.zarr? with its Adds group open, listing obs/leiden_R, uns/leiden_R, uns/leiden_R_colors, obs/doublet_score, obs/predicted_doublet and uns/scrublet, and the button Save into the folder.
:width: 480px

What the save adds to the folder, asked before anything is written.
```

The save ends with one line, `Saved into suo.zarr: … added.` The elements
are written beside the folder's own; nothing the folder held is rewritten or
removed, and the folder's lists of contents are updated last, so a save cut
short leaves the folder as it was. The open atlas now reads the folder as the
save left it: `leiden_R` and the doublet columns are the folder's own.

Save again after another cut, and the save **replaces** only what the first
save wrote: color by `leiden_R`, cut one of its clusters (the Cut refines
`leiden_R` and writes it again), and save into the folder. The question adds
nothing; under what it **replaces** it lists `obs/leiden_R`, `uns/leiden_R`
and `uns/leiden_R_colors`, each written by the first save
({ref}`history-save-anndata-in-place`).

## 5. Read it in scanpy and in R

The folder is a standard AnnData Zarr store. In Python:

```python
import anndata, cellucid, scanpy as sc

adata = anndata.read_zarr("suo.zarr")
adata = cellucid.restore_original_order(adata)   # the cells back in their source order
sc.pl.embedding(adata, basis="umap_2d", color=["leiden_R", "doublet_score"])
sc.pl.scrublet_score_distribution(adata)          # each sample's scores and threshold
adata.obs.groupby("sample_ID", observed=True)["predicted_doublet"].mean()   # the rate called by sample
```

`leiden_R` is a categorical column with its colors in
`uns['leiden_R_colors']`, so scanpy draws it in the colors the browser
showed, and `uns['leiden_R']` is scanpy's record of its parameters.
`uns['scrublet']` holds each sample's record under `batches`, as `sc.pp.scrublet(adata, batch_key="sample_ID")`
writes it.

In R, `cellucid_view("suo.zarr")` shows the folder in the viewer, as it is
now. To work on the result in Seurat there are two ways, by what you have:

**You have a Seurat object of these cells.** Write the results onto it with
the session shared before the save. cellucid-r reads the session, not the
folder, writes the same columns and computes nothing. The object (or a
SingleCellExperiment) holds Suo's cells in their source order, each of the
file's embeddings a reduction named as cellucid-r writes its key (`X_umap_2d`
as `umap_2d`, the latent `scanvi` as `scanvi`):

```r
library(cellucid)
seurat <- cellucid_apply_session(seurat, "suo-refine.cellucid-session", dry_run = FALSE)
head(seurat[[c("leiden_R", "doublet_score", "predicted_doublet")]])
```

**You have only the saved atlas.** Neither Seurat nor cellucid-r turns an
AnnData into a Seurat object; Bioconductor's
[anndataR](https://bioconductor.org/packages/anndataR) does. Give it an
`.h5ad`, written from the `adata` read above: of a Zarr format 2 folder
Cellucid wrote, such as this one, anndataR (1.2.3) leaves out every array
stored byte-shuffled, the cells' columns and embeddings among them.

```python
adata.write_h5ad("suo-refined.h5ad")
```

```r
seurat <- anndataR::read_h5ad("suo-refined.h5ad", as = "Seurat")
head(seurat[[c("leiden_R", "doublet_score", "predicted_doublet")]])
```

anndataR keeps the AnnData's own names for the embeddings (`X_umap_2d`); the
graph is the Seurat graph `RNA_connectivities`.

Python's `cellucid.apply_cellucid_session_to_anndata(adata, "suo-refine.cellucid-session", dry_run=False)`
writes them onto your own AnnData the same way (left to its default, either
call only reports what it would write)
({doc}`../../r_package/d_viewing_loading/06_hooks_selection_and_sessions`,
{doc}`../../python_package/e_jupyter_hooks/11_session_bundles_apply_session_to_anndata`).

(tutorial-refine-other-browsers)=
## In Firefox and Safari

Steps 1 to 3 are the same. Firefox and Safari cannot write to a folder of
this computer, so in step 4 **Into the folder** is off, its line saying
`Needs Chrome or Edge.`, and **As a new file (.zarr.zip)** is chosen: the
same elements are written into a copy of the atlas, which scanpy reads with
`anndata.read_zarr(zarr.storage.ZipStore("suo with this state.zarr.zip", mode="r"))`
({ref}`history-save-anndata`).

(tutorial-refine-own-data)=
## Your own atlas

Every step works on any AnnData or MuData Zarr folder with a categorical
field and a neighbor graph: `cellucid.prepare()` and `cellucid_prepare()`
write one, and a folder scanpy wrote (`adata.write_zarr()`) opens as it is.
The cut reads the neighbor graph the dataset maps; with none, compute
**Neighbors** first (a stroke never starts a step you did not ask for).
Doublets read the counts ({ref}`compute-reading-the-matrix`) and need a field
that says which sample each cell was captured in; a dataset of one capture
is checked as **One sample**. Saving into the folder never touches what the folder held:
only what a save into it wrote is ever replaced.

From a notebook the same steps are one call each:

```python
viewer.compute_leiden(restrict_to={"field": "cell_type", "categories": ["Primitive erythrocyte"]}, resolution=0.1)
viewer.compute_scrublet(batch_key="sample_ID")
viewer.history_anndata_save(in_place=True)
```

and in R `cellucid_compute_scrublet(viewer, batch_key = "sample_ID")`, and so
on.

---

## Related pages

- What each method computes, its options and how it differs from scanpy: {doc}`14_compute_methods`
- The drawing tools, Cut, Join, Separate and Scrub: {ref}`compute-drawing`
- Every option, default, key and number: {doc}`15_compute_method_reference`
- Saving into the folder, what it writes and what it never touches: {ref}`history-save-anndata-in-place`
- From a raw 10x file to clusters: {doc}`16_tutorial_counts_to_clusters`; a trajectory: {doc}`17_tutorial_trajectory_pancreas`
