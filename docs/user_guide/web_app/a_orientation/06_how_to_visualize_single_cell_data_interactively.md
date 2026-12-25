# How to visualize single-cell data interactively

**Audience:** anyone with a single-cell dataset — an `.h5ad` from Scanpy, a
Seurat or SingleCellExperiment object, or just a file someone sent you  
**Time:** 5 minutes to a first view  
**What you'll learn:** the three ways to open your own data in Cellucid, and
which one to pick

---

## Pick the route that matches what you have

| You have | Route | Install |
| --- | --- | --- |
| An `.h5ad` file of any size, an AnnData or MuData Zarr store, an `.h5mu`, a Loom or 10x file or folder, or a Seurat / SingleCellExperiment `.rds` | [Open it in the browser](#route-1-open-a-file-in-the-browser) | Nothing |
| An AnnData in Python (Scanpy), or an `.h5ad` you open often | [Serve it from Python](#route-2-serve-it-from-python) | `pip install cellucid` |
| A Seurat or SingleCellExperiment object in an R session | [View or write it from R](#route-3-view-or-write-it-from-r) | the `cellucid` R package |

Every route ends in the same viewer, with millions of cells drawn on the GPU in
1D, 2D or 3D. Your data stays on your machine: nothing is uploaded.

## Route 1: open a file in the browser

1. Open [app.cellucid.com](https://app.cellucid.com).
2. Press **Open a file…** and pick your file (or **Open a folder…** for a Zarr
   store, a Cell Ranger `outs/` folder, a Xenium output folder, a SpatialData
   store or a MatrixMarket folder), or drop it on the page.

The data needs no embedding: a count matrix with its cells and genes opens,
to an empty view from which Compute makes one
({doc}`../h_analysis/16_tutorial_counts_to_clusters`). An embedding the file
stores (in AnnData, an array in `obsm`; in a Seurat object, a reduction) is
shown as it is: the `X_umap` that `sc.tl.umap()` writes is read as it is; see {doc}`../b_data_loading/03_browser_file_picker_tutorial` for the
exact rule and how a large file is read, and
{doc}`../b_data_loading/17_open_r_objects` and
{doc}`../b_data_loading/18_open_loom_and_10x` for the other formats.

## Route 2: serve it from Python

From a terminal, for an `.h5ad` file of any size:

```bash
pip install cellucid
cellucid serve my_dataset.h5ad --dataset-name "My dataset" --dataset-id my-dataset
```

Open the viewer URL it prints. The server hands the file to the browser as it
is on disk, and the browser reads only what each view needs, with range
requests. `--dataset-name` and `--dataset-id` can be left out when the file
declares its own (`uns['cellucid']['name']` and `['id']`).

Inside a Jupyter notebook, show an AnnData you already have in memory:

```python
from cellucid import show_anndata

viewer = show_anndata(adata, dataset_name="My dataset", dataset_id="my-dataset")
```

The viewer opens in the output cell and can be driven from Python
(`viewer.color_by(field={"source": "obs", "key": "leiden"})`). See
{doc}`../../python_package/a_landing_pages/04_quick_start_3_levels`.

## Route 3: view or write it from R

`cellucid_view(obj)` shows a Seurat or SingleCellExperiment object in RStudio
or Positron, served from memory
({doc}`../../r_package/d_viewing_loading/04_view_in_rstudio_positron`).

`cellucid_prepare()` writes your object's embeddings, metadata and (optionally)
gene expression into a Cellucid-ready AnnData Zarr store (`.zarr`). In the
viewer, press **Open a folder…** in the window it begins with (with a dataset
open: **Session › Open data › Open… › Folder…**) and pick that folder, or drop it
on the page. The recipes extract everything from a
Seurat or SingleCellExperiment object:

- {doc}`../../r_package/e_integrations_recipes/01_seurat_recipe`
- {doc}`../../r_package/e_integrations_recipes/02_singlecellexperiment_recipe`

## What to do once it is open

- **Color by anything**: a cluster column, a QC metric, or a gene, from
  **Coloring & filtering**.
- **Filter** to a subset of categories or a value range, and the plot follows.
- **Compare** two colorings, two subsets or the 2D and 3D layout side by side
  with **Keep view** under **Compare views**.
- **Select cells** by category, along the neighbor graph, within a radius, or
  with a lasso or a box, and compare the selection in **Analysis**
  (differential expression, marker genes, gene-set scores).
- **Export a figure** as vector SVG or high-resolution PNG.

{doc}`03_quick_tour_60_seconds` walks through each of these.

## Share it

A dataset written to a public GitHub repository opens from a link, a README
badge or an embedded frame on a web page; see
{doc}`../l_sessions_sharing/13_share_links_badges_and_embeds`. To send your exact
view — camera, colors, filters and selections — save a session file.

See also {doc}`07_cellucid_and_other_viewers` for how Cellucid relates to other
interactive single-cell viewers.
