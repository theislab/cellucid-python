# Open a dataset and color by clusters

This tutorial gets you to the first “real success state”:
- a dataset loads in Cellucid
- you can color points by a cluster/label column
- you understand what to do if that column is missing or looks wrong

It assumes **zero knowledge** of Cellucid, and only minimal Python.

---

## At a glance

**Audience**
- Wet lab / beginner: follow the “Minimal cells” and the UI steps.
- Computational users: scan the “Data requirements” and “Edge cases”.

**Time**
- If you already have UMAP + clusters: ~5–10 minutes
- If you need to compute them: ~20–40 minutes (dataset-dependent)

**Prerequisites**
- `pip install cellucid`
- Only to compute a UMAP or clusters here (Steps 2–3): `pip install scanpy igraph`
- A dataset in one of these forms:
  - an in-memory `AnnData`
  - a `.h5ad` file
  - a Zarr store (a folder, or zipped as `.zip`)
  - (also opened by path, without conversion: a MuData `.h5mu` or MuData Zarr,
    a `.loom` file, a 10x `.h5` file or Cell Ranger `outs/` folder, a Xenium output folder, a
    SpatialData store, a MatrixMarket folder, an R object `.rds`/`.rda`; see
    {doc}`24_citeseq_mudata_prepare_and_show` and
    {doc}`25_serve_loom_10x_and_matrixmarket`)

---

## Minimal cells (copy/paste)

If you already have `adata`:

```python
from cellucid import show_anndata

viewer = show_anndata(
    adata,
    height=650,
    dataset_name="My study",
    dataset_id="my-study-v1",
)
viewer
```

If you have a file:

```python
from cellucid import show_anndata

viewer = show_anndata(
    "my_dataset.h5ad",
    height=650,
    dataset_name="My study",
    dataset_id="my-study-v1",
)
viewer
```

Then inside the viewer UI:
- open **Coloring & filtering**; under **Color by**, open **Categorical fields**
- choose your cluster column (often called `leiden`, `louvain`, `cell_type`, `seurat_clusters`, etc.)

If you don’t have a cluster column or UMAP, continue with the step-by-step sections below.

---

## Step 0 — Get an `AnnData` (three safe options)

### Option A: you already have `adata` in memory

You can skip this step.

### Option B: load a `.h5ad` from disk

```python
import anndata as ad

adata = ad.read_h5ad("my_dataset.h5ad")
adata
```

### Option C: use a small demo dataset (downloads data)

```{warning}
Some demo datasets download files from the internet. If your environment has restricted network access, use Option A or B instead.
```

Example (Scanpy PBMC3k):

```python
import scanpy as sc

adata = sc.datasets.pbmc3k()
adata
```

---

## Step 1 — Sanity-check the dataset *before* opening the viewer

Cellucid assumes that:
- each row in `adata` is one cell (`adata.n_obs`)
- each column in `adata` is one feature/gene (`adata.n_vars`)
- per-cell metadata lives in `adata.obs`
- embeddings live in `adata.obsm`

Run:

```python
print("cells:", adata.n_obs)
print("genes:", adata.n_vars)
print("obs columns:", list(adata.obs.columns)[:10], "...")
print("obsm keys:", list(adata.obsm.keys()))
```

### What you need for this tutorial

You need:
- **one embedding** (2D or 3D recommended) in `adata.obsm`
- **one “cluster labels” column** in `adata.obs` (categorical/string is fine)

---

## Step 2 — Make sure you have an embedding (UMAP is the common case)

### If you already have a UMAP embedding

The viewer opens on a UMAP without being told which one:
- `X_umap`, the key `sc.tl.umap()` writes, at the dimension its column count
  states (2 or 3 columns);
- or `X_umap_1d`, `X_umap_2d`, `X_umap_3d`, which each fill their own dimension.

If one of those keys exists, you can proceed. Any other embedding in `obsm`
(`X_tsne`, `X_draw_graph_fa`, two columns of `X_pca`) can be picked after
opening, under **Session › Data mapping**, or named up front with
`embedding_defaults=`.

### If you do NOT have UMAP (compute it with Scanpy)

```{note}
This is the “standard recipe” for many single-cell workflows. If you already computed UMAP elsewhere (Seurat, scVI, etc.), you do not need to recompute—just ensure the embedding is present in `adata.obsm`.
```

Minimal Scanpy pipeline:

```python
import scanpy as sc

sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000)

sc.pp.pca(adata)  # reads the highly variable genes; adata keeps every gene
sc.pp.neighbors(adata)
sc.tl.umap(adata)
```

Now you should have:

```python
list(adata.obsm.keys())
```

and `X_umap` should appear.

---

## Step 3 — Make sure you have a cluster/label column

### If you already have a cluster column

Common names:
- `leiden`, `louvain`
- `cell_type`, `celltype`
- `seurat_clusters`
- `cluster`, `clusters`

You can list categorical-looking fields quickly:

```python
import pandas as pd

categorical_like = [
    c for c in adata.obs.columns
    if isinstance(adata.obs[c].dtype, pd.CategoricalDtype)
    or pd.api.types.is_object_dtype(adata.obs[c])
    or pd.api.types.is_string_dtype(adata.obs[c])
]
categorical_like[:25]
```

### If you do NOT have a cluster column (compute Leiden)

```{note}
Clustering is not “required” for Cellucid, but it is one of the easiest ways to start exploring. If you already have labels from another tool, prefer those.
```

```python
import scanpy as sc

# Requires that neighbors graph exists (sc.pp.neighbors)
sc.tl.leiden(adata, key_added="leiden", flavor="igraph", n_iterations=2, directed=False)
adata.obs["leiden"].value_counts().head()
```

---

## Step 4 — Open the viewer from Python

```python
from cellucid import show_anndata

viewer = show_anndata(
    adata,
    height=650,
    dataset_name="My dataset (tutorial)",
    dataset_id="my-study-v1",
)
viewer
```

```{tip}
If you want Cellucid to use a specific gene identifier column (e.g. gene symbols stored in `adata.var["gene_symbols"]`), pass:

`show_anndata(adata, var_gene_id_column="gene_symbols", dataset_name="My dataset", dataset_id="my-dataset")`
```

---

## Step 5 — Color by clusters (UI steps)

In the viewer:

1) Open **Coloring & filtering**; under **Color by** sit three selectors,
   **Categorical fields**, **Numeric fields** and **Gene expression**
2) Open **Categorical fields** and find your cluster column (e.g. `leiden`)
3) Select it

### What success looks like

- the points take the colors of your column's categories (a dataset with a
  cell type or cluster column opens colored by one already)
- the legend shows the cluster names and colors
- the number of categories matches what you expect (roughly)

### Optional: set color-by from Python (only if you want automation)

This is useful in teaching notebooks where you want the viewer to land in a known state.

```python
@viewer.on_ready
def _set_default_color(_event):
    viewer.color_by(field={"source": "obs", "key": "leiden"})
```

```{note}
If the field name is wrong or missing, the viewer stays as it was and reports a
`command_error`: Cellucid prints it to `sys.stderr` (or hands it to your
`@viewer.on_command_error` hook instead). Use the UI field selector to confirm the real
field name.
```

---

## Interface reference

```{figure} ../../../_static/screenshots/filtering/panel-clusters-unfiltered.png
:alt: The Coloring & filtering panel with the clusters field selected: the line Map, Color by with its three field selectors, the Legend heading with Show all and Hide all, Show centroids, Show labels, Palette, Order and Small groups on top above the eight-category legend, the Outlier filter at 100 percent below it, Show cell info, and Filters reading Showing all 3,696 cells above No filters active.
:width: 532px

Selecting a categorical observation field colors the embedding and exposes its complete category legend.
```

---

## Edge cases (common “gotchas”)

### “I don’t see my cluster column in the field list”

Possible causes:
- the column is not in `adata.obs` (it might be in a separate table)
- the column contains non-scalar objects (lists/dicts), which don’t convert cleanly to categories
- the column name is different than you think (case/underscores)

Confirm in Python:
```python
print("leiden" in adata.obs.columns)
print(adata.obs.dtypes.head(20))
```

### “My clusters are numeric (0/1/2/...) and the viewer treats them as continuous”

If a column is numeric, Cellucid treats it as a **continuous** field.

Fix: convert to categorical in Python:
```python
adata.obs["leiden"] = adata.obs["leiden"].astype("category")
```

### “I have too many categories”

If your field has hundreds/thousands of categories (e.g. raw barcodes, per-cell IDs), categorical coloring becomes unusable.

Best practice:
- don’t use unique-per-cell identifiers as “cluster” fields
- aggregate or filter categories before visualizing

### “Some cells are missing / invisible”

This is usually filters, not coloring.
See web-app docs:
- {doc}`../../web_app/e_filtering/index`

---

## Troubleshooting (symptom → diagnosis → fix)

### Symptom: “The viewer output is empty or says it can’t load”

Likely causes (most common first):
1) `show_anndata` raised (an exception in the cell output: an option that
   names something the dataset does not hold, an expression value that is not
   finite)
2) the notebook cannot show widgets (JupyterLab or Notebook 7 without
   `anywidget` where the notebook server runs)
3) the browser cannot load the app from app.cellucid.com

How to confirm (in a new cell):
```python
viewer.debug_connection()
```

Fix:
- install `anywidget` in the notebook server's environment and reload the page
  ({doc}`../e_jupyter_hooks/03_supported_environments_matrix`)
- on a network that blocks app.cellucid.com, host a copy of the app and pass
  `web_source_url=`

### Symptom: “Color-by works, but categories look wrong”

Likely causes:
- labels are not what you think (e.g. mixed dtypes, trailing spaces)
- you’re using a different column (similar name)
- there are missing values (`NaN`) that show up as “missing”

How to confirm:
```python
adata.obs["leiden"].astype(str).value_counts().head(20)
```

Fix:
- clean labels (strip whitespace, unify casing)
- convert to categorical explicitly

---

## Next steps

- {doc}`12_find_marker_genes_and_export_a_figure` (go from clusters → marker genes → figure)
- {doc}`13_compare_two_groups_and_interpret_results` (compare groups safely)
- {doc}`21_prepare_a_cellucid_ready_anndata` (a reproducible, shareable file)
