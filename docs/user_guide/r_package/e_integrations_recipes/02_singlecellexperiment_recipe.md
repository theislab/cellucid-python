# SingleCellExperiment Recipe

**Audience:** Bioconductor users
**Time:** 5 minutes
**What you'll do:** view a SingleCellExperiment (or SummarizedExperiment) in the
Cellucid viewer from R, then write it as a Cellucid-ready AnnData (or MuData).

```{note}
The R package `cellucid` reads SingleCellExperiment and SummarizedExperiment
objects natively: pass the object as `data`. `SingleCellExperiment` (with
`SummarizedExperiment`) must be installed; `cellucid` itself does not depend on
them.
```

## Prerequisites

- A SingleCellExperiment `sce` (SingleCellExperiment 1.8 or later) with at least
  one reduced dimension, for example from `scater::runUMAP()`.
- R packages: `cellucid`, `SingleCellExperiment`.

## View it, then write it

```r
library(cellucid)

viewer <- cellucid_view(sce)
cellucid_stop(viewer)

store <- cellucid_prepare(
  "sce_dataset.zarr", "zarr",
  data = sce,
  dataset_id = "sce-dataset",
  dataset_name = "My SCE dataset",
  latent_key = "X_pca"
)
```

## What each part becomes

| SingleCellExperiment | In the store |
| --- | --- |
| `colnames(sce)`, `colData(sce)` | the `obs` index and columns (`Rle` columns expanded); size factors as `sizeFactor` (or `size_factor`) |
| `reducedDims(sce)` | `obsm['X_<name>']`, the name's case kept (`X_Diffmap`), but scater's `PCA`, `UMAP`, `TSNE` and `DiffusionMap` are `X_pca`, `X_umap`, `X_tsne` and `X_diffmap`, the keys scanpy writes; `cellucid_apply_session()` writes those back under scater's names. A reducedDim already named `X_<name>` (as zellkonverter names an AnnData's obsm) is that key. A reducedDim an apply wrote under its own key (`DM_EigenVectors`) comes back under that key, and one whose `colnames` are a table's names (not `PC1`, `UMAP_1`: Palantir's fates) is an `obsm` data frame, each column a field of the cells |
| `logcounts` (else `counts`, else the first assay) | `X`, gene-major float32 CSC (the other assays only as `layers =` names them) |
| a SpatialExperiment's `spatialCoords(spe)`, and the images of `imgData(spe)` | `obsm['spatial']` (`obsm['X_spatial']` where one of several experiments is named `Spatial`), and `uns['spatial']`, drawn under its cells ({doc}`../../web_app/c_core_interactions/10_tissue_sections`) |
| `rownames(sce)`, `rowData(sce)` | the `var` index and columns |
| `altExps(sce)` | one modality each, the main experiment (`mainExpName()`, else `"main"`) first: a Cellucid-ready MuData. What an altExp keeps of the cells itself (its `colData`, `reducedDims`, `colPairs`) is not written, and a message names it with the line that puts it beside the object's own (`sce[["leiden_ADT"]] <- altExp(sce, "ADT")[["leiden"]]`) |
| `colPairs(sce)` | `obsp['connectivities']`: the pair named `connectivities`, then one named like `snn`, then any other: the first that is symmetric, its diagonal removed |
| `metadata(sce)$cellucid` | the dataset's identity and launch defaults |

Assays backed by HDF5Array or another DelayedArray backend (or BPCells) stay on
disk: they are read a block at a time and never held whole, or as one
`dgCMatrix`, in memory, exactly as for a Seurat object's BPCells layers (see the
Seurat recipe): one pass counts the values, then they are placed a quarter of
the memory this process may use at a time, each pass reading only its genes' rows.
There is no limit on the number of stored values; `cellucid_view()` lays the
matrix out before the viewer opens, into scratch files of 8 bytes a stored
value. A **SummarizedExperiment** has no reduced
dimensions: pass `embeddings = list(X_umap = coordinates)`.

A `counts` assay beside `logcounts` is shown by `cellucid_view()` without being
asked, and stored in a file with `layers = "counts"`
({ref}`layers-r-prepare`); to write it instead, pass
`gene_expression = Matrix::t(SummarizedExperiment::assay(sce, "counts"))` (of
an object with `altExps`, with `modalities = mainExpName(sce)`).

## Troubleshooting

- *An object with no `reducedDim`* is written (or served) with an empty `obsm`:
  the viewer opens it with nothing drawn and computes an embedding on request.
  To show your own, `sce <- scater::runUMAP(sce)`, or pass `embeddings`.
- *"This SingleCellExperiment was made by SingleCellExperiment 1.6"* —
  `sce <- updateObject(sce)`.
- *"… has unnamed assays and was not read"* — name them with `assayNames(sce) <- …`.
- More: {doc}`../c_data_preparation_api/11_troubleshooting_prepare`.
