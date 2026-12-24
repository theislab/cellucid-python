# Multimodal Assays (RNA + ADT, RNA + ATAC)

**Audience:** CITE-seq and multiome users
**What you'll do:** view and write an object with several feature spaces.

A Seurat object with several assays, or a SingleCellExperiment with alternative
experiments, is viewed and written as a **Cellucid-ready MuData**: one
modality per assay, the cells' metadata, embeddings and neighbor graph shared.
Gene search finds the features of every modality, so a gene and its protein
can be shown side by side; the **Modality** choice in Data mapping says whose
genes markers, dot plots and the other analyses read.

```r
viewer <- cellucid_view(cite)                 # RNA and ADT assays
cellucid_prepare("cite.zarr", "zarr", data = cite,
                 dataset_id = "cite", dataset_name = "CITE-seq")
```

## Which modalities, in which order

- By default every assay is written, the **active assay first** (Seurat), or
  the **main experiment first** (SingleCellExperiment, named by
  `mainExpName()`, else `main`).
- `modalities = c("RNA", "ADT")` chooses and orders them; one name writes a
  plain AnnData of that assay, with every cell column of the object under its
  name there (`leiden_ADT`). The object keeps them in one table, so no two share
  a name. Python's `prepare()` writes a MuData's modality with its own columns
  too, and renames one the MuData's `obs` has as well
  ({ref}`how <one-modality-obs-names>`). Its graph is that assay's own,
  `ADT_snn`, where the object has one.
- The object's own record (`misc$cellucid`, `metadata(x)$cellucid`) goes with the
  modalities written, by the names of the file: a column `leiden_ADT` it names
  is `ADT:leiden` in a MuData and `leiden_ADT` in the AnnData of the one assay,
  which has no modality to open on and takes that assay's column of totals. What
  it names and the file does not hold is left out, and a message says so, as is
  a column of totals of counts where the matrix written is normalized; what
  you name as an argument is refused. An `altExp()` written alone gives its own
  record where the object has none.
- The viewer opens on `modality = "ADT"` when you name one, else on the first
  modality named like gene expression (`rna`, `gex`, `gene expression`,
  `gene_expression`, `sct`, any case), else the first.

## What is written

| Element | Holds |
| --- | --- |
| `obs`, `obsm`, `obsp/connectivities`, `uns['cellucid']` | the cells: shared by every modality |
| `obsm/<modality>` | which cells each modality measured (mudata's masks) |
| `mod/<name>` | each modality: gene-major `X`, the layers named in `layers =` (in a viewer also its `counts`, where `X` is another matrix), its `var`, and its own cell columns: one the object keeps as `<key>_<modality>` (as `cellucid_apply_session()` names a modality's result, `total_counts_rna`) is that modality's `obs['<key>']`, and its colors (`<key>_<modality>_colors` in `misc` or `metadata(x)`) are that modality's `uns['<key>_colors']`. Seurat's `nCount_<assay>` and `nFeature_<assay>` stay columns of the cells |
| `obsmap/<name>` | each cell's row in the modality, `0` where it was not measured |
| `mod` attribute `mod-order` | the modality order |

A Seurat assay of a part of the cells is a modality of those cells: the
`sketch` of `SketchData()`, which Seurat leaves the default assay. What was
computed on it is written in it, with a row for each of its cells: its
reductions (`mod/sketch/obsm/X_umap`, which the viewer shows as `UMAP (sketch)`)
and one neighbor graph (`mod/sketch/obsp/connectivities`). The reductions of
every cell that `ProjectData()` adds are the dataset's. To open on one of the
sketch: `embedding_defaults = c("2d" = "sketch:X_umap")`.

It is MuData's own Zarr layout: `mudata.read_zarr("cite.zarr")` reads it in
Python, and `cellucid.prepare(data = mdata)` writes the same bytes from the same
data. R writes MuData as Zarr only (no `.h5mu`; this package depends on no HDF5
library). The contract is
{ref}`the Cellucid-ready MuData section <r-cellucid-ready-mudata>` of the
specification.

The gene arguments (`gene_expression`, `var`, `gene_identifiers`)
describe one feature space, so with several they are refused: change the assay
in the object first, or write one modality.
