# Seurat Recipe

**Audience:** Seurat users (wet lab + computational)
**Time:** 5 minutes
**What you'll do:** view a Seurat object in the Cellucid viewer from R, then
write it as a Cellucid-ready AnnData (or MuData) to share.

```{note}
The R package `cellucid` reads Seurat objects natively: pass the object as `data`.
`SeuratObject` must be installed (it is when Seurat is); `cellucid` itself does
not depend on it.
```

## Prerequisites

- A Seurat object `seu` (Seurat 3 or later; SeuratObject 4 or 5) with at least
  one reduction to plot (UMAP is typical).
- R packages: `cellucid`, `SeuratObject`.

## View it, then write it

```r
library(cellucid)

# seu <- readRDS("my_seurat_object.rds")

viewer <- cellucid_view(seu)          # the RStudio / Positron Viewer pane, else the browser
cellucid_stop(viewer)

store <- cellucid_prepare(
  "seurat_dataset.zarr", "zarr",
  data = seu,
  dataset_id = "seurat-dataset",
  dataset_name = "My Seurat dataset",
  latent_key = "X_pca",
  obs_keys = c("seurat_clusters", "orig.ident", "nCount_RNA")
)
```

Open `seurat_dataset.zarr` on a web host, or write `seurat_dataset.zarr.zip`
with `format = "zarr.zip"` and open it with **Open… › File…**
({doc}`../d_viewing_loading/01_open_stores_in_cellucid_web_app`).

## What each part becomes

The mapping is the web app's for the same object saved with `saveRDS()`, so a
session saved on the `.rds` in the browser applies to the prepared store and to
`cellucid_view(seu)`.

| Seurat | In the store |
| --- | --- |
| `seu[[]]` (`meta.data`) | `obs`, a row a cell of the object, also where the active assay holds a part of them (a sketch); the row names are the cells' names, or the assay's where the table's name no cell; factors stay categoricals with their level order; `Idents(seu)` as `active_ident` |
| every reduction (`Embeddings(seu, "umap")`, …) | `obsm['X_<name>']` (`X_umap`, `X_pca`, `X_tsne`), every column, float32; scater's names, which `as.Seurat()` keeps (`PCA`, `UMAP`, `TSNE`, `DiffusionMap`), are `X_pca`, `X_umap`, `X_tsne` and `X_diffmap`; a reduction already named `X_<name>` is that key, and one an apply wrote from a key without `X_` (`DM_EigenVectors`) is that key again |
| the active assay's `data` layer (else `counts`) | `X`, gene-major float32 CSC (the assay's other layers, `counts` beside `data`, only as `layers =` names them) |
| `meta.features` (Assay5 `meta.data`), `VariableFeatures()` | `var`, with `highly_variable` |
| `seu@graphs[["<active assay>_snn"]]`, its diagonal removed | `obsp['connectivities']`: the first symmetric graph, `<active assay>_snn` (with one assay written by `modalities =`, that one's), then any other `_snn` graph, then any other |
| `seu@misc$cellucid` | the dataset's identity and launch defaults (`uns['cellucid']`); a default that names what the store does not hold is left out, and so are the totals of counts where the matrix written is normalized; a message says so |
| the images of Visium slides (`Images(seu)`) with their `scale.factors`, and the positions of their spots | `uns['spatial']`, drawn under the cells of `obsm['spatial']`, or `obsm['X_spatial']` where one of several assays is named `Spatial` ({doc}`../../web_app/c_core_interactions/10_tissue_sections`) |
| `project.name` (unless `"SeuratProject"`) | the dataset name when none is given |
| several assays (RNA, ADT, …) | one modality each: a Cellucid-ready MuData, the active assay first |

Seurat v5 split layers (`counts.1`, `data.ctrl`, after `split()`) are joined on
a copy; your object is not changed. `scale.data` is not read: it is dense, holds
only the variable genes, and is derived from `data`. Layers kept on disk by
BPCells stay on disk: `cellucid_prepare()` and `cellucid_view()` read them a
block at a time (whole cells, or whole genes for a matrix stored by genes) and
never hold the matrix, or one `dgCMatrix` of it, in memory. One pass counts each
gene's values (a value that cannot be stored is refused here), then each value
is placed at its gene's position and each gene sorted by cell. A pass places at
most a quarter of the memory this process may use of values (8 bytes a stored value, 12 for
float64 counts) and reads only those genes' rows; a larger matrix takes one pass
per quarter, twice when it is written (the values are written before the
cells). There is no limit on the
number of stored values: a million cells of 2.2 billion values were prepared
from BPCells in about 7 minutes at a 7.3 GB peak on a 16 GB laptop.
`cellucid_view()` lays the matrix out before the viewer opens (400 million
values: 18 s), into scratch files of 8 bytes a stored value in R's temporary
folder (removed when the viewer stops).

## Choices and variants

- **Name the dataset once, in the object.**
  `seu@misc$cellucid <- list(id = "pbmc-v1", name = "PBMC", citation = list(text = "…", url = "https://…"), defaults = list(embedding2d = "X_umap", latentKey = "X_pca"))`;
  `cellucid_prepare()` and `cellucid_view()` then need no `dataset_id` or
  `dataset_name`.
- **Replace one part.** Any argument replaces what the object holds:
  `obs = seu[[c("seurat_clusters", "orig.ident")]]` stores only those columns;
  `embeddings = list(X_umap = Embeddings(seu, "umap"))` only that embedding.
- **The counts, or another layer, beside it.** `X` is `data` when the assay has
  it. `cellucid_view()` shows the counts beside it without being asked; in a
  file, `layers = "counts"` stores them as well, and
  `layers = c("spliced", "unspliced")` the two assays velocyto's reads leave in
  an object, for RNA velocity ({ref}`layers-r-prepare`).
- **Another layer in its place.** Name the assay and give the matrix as
  cells x genes: `modalities = "RNA", gene_expression =
  Matrix::t(SeuratObject::GetAssayData(seu, "counts", assay = "RNA"))`. Where
  the assay's layers are split (`counts.1`, `counts.2`), join them first:
  `GetAssayData(SeuratObject::JoinLayers(seu, assay = "RNA"), …)`.
- **One assay of several.** `modalities = "RNA"` writes a plain AnnData, which
  keeps every column of `meta.data` under its own name (`leiden_ADT` too);
  `modalities = c("SCT", "ADT")` chooses and orders the modalities, and
  `modality = "ADT"` opens the viewer on one. See
  {doc}`../d_viewing_loading/07_multimodal_assays`.
- **A sketched object** (`SketchData()`) is written with every cell; the
  sketch is a modality of its own cells, with what was computed on it. See
  {doc}`../d_viewing_loading/07_multimodal_assays`.
- **Only some genes.** `gene_identifiers = c("CD3E", "MS4A1", …)` (one assay).
- **A 3D UMAP.** `RunUMAP(seu, dims = 1:30, n.components = 3, reduction.name = "umap3d")`
  is stored as `X_umap3d`.

## Troubleshooting

- *An object with no reduction* is written (or served) with an empty `obsm`:
  the viewer opens it with nothing drawn and computes an embedding on request
  ({doc}`../../web_app/h_analysis/14_compute_methods`). To show your own, run
  `seu <- Seurat::RunUMAP(seu, dims = 1:30)` first, or pass
  `embeddings = list(X_umap = coordinates)`.
- *"This Seurat object was made by Seurat 2.x"* — `seu <- SeuratObject::UpdateSeuratObject(seu)`.
- *"This Seurat object has Seurat v5 assays … which SeuratObject 4.x cannot read"* —
  `install.packages("SeuratObject")`.
- *"dataset_id and dataset_name are required"* — pass both, or set
  `seu@misc$cellucid`.
- A message *"From the Seurat object: … not read"* names each part left out and
  why (a metadata column of a type AnnData does not store, a reduction that
  covers neither every cell nor the cells of its assay, a graph that is not
  symmetric).
- More: {doc}`../c_data_preparation_api/11_troubleshooting_prepare`.
