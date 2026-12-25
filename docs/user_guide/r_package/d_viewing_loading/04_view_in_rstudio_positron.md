# View an Object in RStudio or Positron

**Audience:** anyone with a Seurat or SingleCellExperiment object in R
**Time:** 2 minutes
**What you'll do:** open the object in the Cellucid viewer in the IDE's Viewer
pane, with nothing written to disk and no Python.

## The one line

```r
library(cellucid)
library(SeuratObject)
data("pbmc_small")

viewer <- cellucid_view(pbmc_small)
#> Dataset id 'pbmc_small' (community annotations go by it); name it with dataset_id = , or in misc$cellucid / metadata(x)$cellucid.
#> Opened pbmc_small in the Viewer pane. If it stays blank (no WebGL in the pane), view it with pane = "browser".
```

`cellucid_view()` takes a Seurat, SingleCellExperiment or SummarizedExperiment
object, a matrix (its rows the genes, its columns the cells), or the path of any file the web app opens (an `.h5ad`, a `.zarr` folder
or `.zarr.zip`, a MuData or SpatialData store, a Loom or 10x `.h5`, an `outs/` or MatrixMarket
folder, an `.rds`).
In RStudio and Positron it opens in the Viewer pane; in a Jupyter notebook in the cell's
output ({doc}`08_view_in_jupyter_notebooks`); elsewhere in your browser.
Choose with `pane = "viewer"`, `"browser"`, `"notebook"` or `"none"` (the
address to open is printed instead, as it is when R has no browser to open).

The 80 cells of `pbmc_small` appear on their t-SNE, with the PCA and the
metadata columns (`groups`, `RNA_snn_res.1`, `active_ident`, …) under
**Color by**, and the 230 genes searchable.

## What happens

In RStudio, Positron or an R console (in a Jupyter notebook no server starts:
see {doc}`08_view_in_jupyter_notebooks`):

1. The object is read as `cellucid_prepare(data = pbmc_small)` reads it
   ({doc}`../e_integrations_recipes/01_seurat_recipe`), into the same
   Cellucid-ready AnnData, held in memory. No chunk is made yet.
2. A small web server starts in the background (port 8765, the one local
   address Google accepts for opening Google Drive files; the next free port
   when it is taken).
3. The first time, the Cellucid web app is downloaded from app.cellucid.com
   (about 7 MB) into `file.path(tools::R_user_dir("cellucid", "cache"), "web")`,
   every file checked against the published list's SHA-256. Later viewers reuse
   it; a new build published downloads only the files it changed. The tab starts
   the app as app.cellucid.com does: from its page bundle, a few dozen files
   asked for at once, with each worker from its own bundle.
4. The viewer reads the store with range requests; each chunk is made when it
   is asked for, uncompressed (the store declares no compressor: the browser
   reads it over loopback, where deflating on R's one thread cost far more than
   the bytes it saved; `cellucid_prepare()` files stay compressed). An object's
   expression matrix is laid out gene-major once, in the background from the
   moment the viewer starts, on every core the process may use (a Slurm
   job's or a container's cores, never the whole machine's) and into memory-mapped scratch
   files (never a copy in R's memory); a gene read before the layout ends is
   made from the layout's progress: the values already laid out are copied and
   those of the cells not reached yet are found by one scan of the matrix's
   values in its own order (on the same cores, the layout standing meanwhile), so
   the viewer never waits for it unless the layout ends sooner. Measured in
   Chromium on a 1,000,000-cell object (100 values a cell): first picture
   1.7 s, first gene 48 ms, 100 more genes 0.63 s and a differential
   expression read of 50 genes over 133,334 cells 0.17 s (where blocks of
   genes made within `cache_bytes` took 2.6 s, 38.8 s and 30.5 s).

With the app's own files the server sends the three cross-origin isolation
headers (`Cross-Origin-Opener-Policy: same-origin`,
`Cross-Origin-Embedder-Policy: require-corp`,
`Cross-Origin-Resource-Policy: cross-origin`), as a host of the app does, so
a browser may let the page share memory with its worker threads:

- **In a browser tab** (`pane = "browser"`, or the address opened by hand)
  at `http://127.0.0.1:<port>` the page is cross-origin isolated.
- **In the Viewer pane** the page is a frame of the IDE's own page, and a
  frame is isolated only when the page around it is; the project has not
  measured RStudio's or Positron's. Where it is not isolated the app runs on
  buffers handed between threads, with the same results at a cost in memory
  and time that grows with the dataset. What shares memory is Compute
  ({doc}`../../web_app/h_analysis/14_compute_methods`): on the largest
  sample dataset (about 560,000 cells) on a 16 GB laptop, neighbors, a UMAP and
  Leiden clusters took 45 to 62 s together on a page that shares memory and
  65 to 106 s on one that does not. For the largest datasets, prefer
  `pane = "browser"`.
- The headers go on every answer to a path of the app (the page, every
  script, a `HEAD`, an error) and on none of the dataset's own routes
  (`/_cellucid/…`), which the page reads with `fetch` and the viewer channel;
  the one page the app's build lists as served without them is the window
  Google's sign-in runs in. `serve_web_ui = FALSE` sends none. The rule,
  answer by answer, is the Python package's too:
  {ref}`server-isolation-headers`.

The console stays usable while the viewer is open: the server answers the
viewer whenever R is idle. Run `cellucid_stop(viewer)` when you are done, or
`cellucid_stop_all()`. Viewing the same dataset again (the same dataset id)
stops the viewer shown before and says so: a re-run after `NormalizeData()`
does not keep the earlier object's matrices and chunk cache in memory.

```{note}
The object is read when the viewer starts. Changing it afterwards does not
change what the viewer shows; view it again.
```

## Choose what is shown

`cellucid_view()` takes the arguments of `cellucid_prepare()` that choose what
is shown:

```r
viewer <- cellucid_view(
  seu,
  dataset_id = "pbmc-v1", dataset_name = "PBMC",
  latent_key = "X_pca",                    # the outlier filter's space
  embedding_defaults = c("2d" = "X_umap"),
  obs_keys = c("seurat_clusters", "orig.ident"),
  modalities = c("RNA", "ADT")             # several assays: see Multimodal assays
)
```

Community annotations are kept under the dataset id, so give a dataset you
annotate with others a stable `dataset_id`. Sessions and saved states go by the
cells and genes, whatever the id.

Without one, an object is named by its own record (`misc$cellucid` of a Seurat
object, `metadata(x)$cellucid` of a SingleCellExperiment), else after the
expression you passed (`seu`). A file is named by its own record only when it
is a Zarr store (`uns['cellucid']`); an `.h5ad` or `.h5mu` is named after the
file, because the R package reads no HDF5. Python's `serve_anndata()` and
`show_anndata()` read that record from an `.h5ad` and `.h5mu` too, and refuse a
file that names no dataset, so the same file can go by two ids: pass
`dataset_id =` (and `dataset_name =`) to keep its annotations in one place.

## A file given by path

A path is served from disk as it is, and the browser reads the file itself.
The R package has no HDF5 reader (no `rhdf5` or `hdf5r` among its
dependencies) and no reader of Zarr chunks, so it cannot put a file's cells
in **priority order** the way it serves an object, or Python serves a file.
When the file's cells are not in priority order already (a Zarr store
`cellucid_prepare()` wrote is; an `.h5ad` or `.h5mu` may be, which R cannot
tell), `cellucid_view()` and `cellucid_serve()` say so as they start: a
subsample the viewer opens (Session › *Cells to open*) then reads the
storage blocks that hold its cells, with the cells around them, as it does
from a link. For a subsample that reads only its own cells:

- read the file into R and view the object — `Seurat::Read10X_h5()`,
  `SeuratDisk::LoadLoom()`, `zellkonverter::readH5AD()`,
  `MuDataSeurat::ReadH5MU()` — which is served in priority order;
- write it once in priority order with `cellucid_prepare()`, and serve that;
- or serve the file from Python (`cellucid serve <path>`, `show_anndata()`),
  which serves `.h5ad`, `.h5mu`, Loom, Cell Ranger `.h5`/`outs/`, Xenium folders and
  AnnData and MuData Zarr stores in priority order, read on the kernel.

An `.rds` or `.rda` file and a MatrixMarket folder (`matrix.mtx.gz` with its
barcodes and features) are read whole once by the browser, into a store in
priority order, and need none of this. A Cell Ranger `outs/` folder opens with
its projections and clusterings, a Space Ranger one with its slide, a Xenium one
with its cells in the tissue: `cellucid_view("sample1/outs")`.

The viewer is told the file's size and its version — a strong `ETag` made of
its size, modification time, status-change time and identity (inode; on
Windows NTFS's change time and file index), read from the file opened when
the viewer asks, as the Python server reads it — and keeps what it reads of the file under that version: its byte
cache, its gene indexes and an `.rds` converted once last across visits, so
opening the same file again reads none of it. A file rewritten while it is
served, in place or replaced, is a new version and is read again.

## Next

- {doc}`06_hooks_selection_and_sessions`: highlight cells from R, react to a selection, save the session.
- {doc}`05_serve_from_hpc_and_ssh`: a viewer for an object on a cluster.
- {doc}`07_multimodal_assays`: RNA and protein (or chromatin) side by side.
