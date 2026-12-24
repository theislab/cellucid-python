# File format expectations

**Audience:** everyone (beginners get “what should I have?”, experts get exact file/key expectations)  
**Time:** 10–15 minutes  
**What you’ll learn:** which files Cellucid opens and how it reads each, what
it expects of an `.h5ad` or an AnnData Zarr store, what a file says about
itself in `uns['cellucid']`, and the exact `datasets.json` contract of a
dataset catalog
**Prerequisites:** none (helpful: you know which loading option you plan to use)

---

## What Cellucid reads

Every path (the file buttons, a dropped file, a link, the sample list, a
server, a notebook) points the viewer at one of these inputs. Each is read as
AnnData: whatever the file, data mapping, analysis, sessions, figure export
and annotation work the same. *Read in place* means only the parts a view
needs are read, from disk or with range requests from a link. The tag says
which ecosystem's tools write the format.

| Input | Tag | Versions | How it is read |
|---|---|---|---|
| AnnData `.h5ad` | Python | anndata 0.6 and later | in place |
| AnnData Zarr: a `.zarr` folder, or `.zarr.zip` / `.zip` holding one | Python, R | Zarr v2 and v3, anndata 0.7 and later | in place |
| Loom `.loom` | any | Loom 2.0.1 and 3.0.0 (loompy, velocyto, SCENIC, LoomExperiment, loomR) | in place ({doc}`18_open_loom_and_10x`) |
| 10x Cell Ranger `.h5` | any | Cell Ranger 1.2 and later | in place; alone it has no embedding, and opens to the empty view, where Compute makes one; its `outs/` folder adds Cell Ranger's projections ({doc}`18_open_loom_and_10x`) |
| Cell Ranger `outs/` folder | any | Cell Ranger 1.2 and later | its `.h5` in place, with `analysis/` projections and clusterings, and the slide of a Space Ranger one ({doc}`18_open_loom_and_10x`) |
| Visium HD `outs/` folder | any | Space Ranger 3 and later | one resolution of the slide, asked: its 2, 8 or 16 µm bins or its segmented cells, on its picture ({ref}`open-a-visium-hd-folder`) |
| Xenium output folder | any | Xenium Onboard Analysis 1.0 and later | its `cell_feature_matrix.h5` in place, with the cells where they are in the tissue; not its photograph, outlines or molecules ({ref}`open-a-xenium-folder`) |
| MuData `.h5mu` | Python | mudata 0.2 and later | in place, with its modalities ({doc}`19_multimodal_mudata`) |
| MuData Zarr (a folder or `.zarr.zip`) | Python, R | mudata 0.2 and later, Zarr v2 and v3 | in place, with its modalities ({doc}`19_multimodal_mudata`) |
| SpatialData Zarr (a folder or `.zarr.zip`) | Python | spatialdata, Zarr v2 and v3 | one of its tables in place, its cells where their shapes are, on the image of their region ({doc}`22_open_spatialdata`) |
| Seurat or SingleCellExperiment object, or a matrix of genes × cells alone: `.rds`, `.rda`, `.RData`, `.Robj`, and their gzipped copies `.rds.gz`, `.rda.gz`, `.RData.gz` (GEO) | R | SeuratObject 3.0 and later (`Assay`, `Assay5`), SingleCellExperiment, SummarizedExperiment, a sparse or dense matrix; one of them, or several to choose from; R serialization 2 and 3, gzip (once or twice), bzip2, xz or none | cannot be read in parts: read whole once into this browser's storage and kept for next time; an uncompressed file's arrays in place ({doc}`17_open_r_objects`, {ref}`which-formats-are-read-in-parts`) |
| A gzipped copy of a file read in parts: `.h5ad.gz`, `.loom.gz`, `.h5.gz`, `.h5mu.gz` (GEO ships many `.h5ad` files so) | any | as the file it copies | cannot be read in parts (gzip has no index): read whole once, decompressed as it arrives into this browser's storage and kept for next time, then read in parts from there; the uncompressed file is opened instead when the host has both. `cellucid serve` and `cellucid_serve()` refuse it with how to decompress it |
| MatrixMarket folder: a `.mtx[.gz]` file (`matrix.mtx.gz`, a GEO sample's `GSM…_matrix.mtx.gz`, any producer's name) with its features and barcodes (its own prefix's lists) | any | Cell Ranger 2 and later, STARsolo, kb-python, alevin-fry, GEO uploads, sci-RNA-seq3 (`_gene_count.mtx.gz`, or GSE119945's `_gene_count.txt.gz`, with `_cell_annotate.csv.gz` and `_gene_annotate.csv.gz`) | cannot be read in parts: its cells are drawn from its lists and tables first, then the matrix is read once keeping the rows of the cells genes are read for, both kept in this browser's storage for next time, with the folder's cell tables for the embedding ({doc}`17_open_r_objects`) |
| A folder of several samples: Cell Ranger runs, MatrixMarket matrices, or 10x `.h5`, `.h5ad` or `.loom` files side by side | any | as each of its samples | all of them as one dataset, read whole once into this browser's storage and kept for next time, with a table of the samples beside them (`.csv`, `.tsv`, `.txt`) as fields of their cells, or one of them as it would open alone ({ref}`open-several-samples`) |
| A dataset catalog: a folder holding `datasets.json` and the files it lists | any | schema 2 | [below](dataset-catalog-contract) |

The format is decided by the file's content, not only its name: an `.h5`
that is a Loom or an AnnData file opens as what it is, and a file Cellucid
recognizes but cannot show (a Cell Ranger `molecule_info.h5`, a MuData whose
modalities share features rather than cells, a count matrix with no
embedding, an h5Seurat file, a Seurat object whose counts live outside the
`.rds`) is refused with what to do instead
({doc}`08_troubleshooting_data_loading`).

A **Cellucid-ready AnnData** is not a format of its own: it is an ordinary
`.h5ad` or Zarr store that `cellucid.prepare()` (Python) or `cellucid_prepare()`
(R) wrote for fast reading (the expression matrix gene-major, arrays chunked
for range requests) with `uns['cellucid']` filled in. The exact contract is
{doc}`../../python_package/c_data_preparation_api/09_cellucid_ready_anndata_specification`;
how to write one is in {doc}`../../python_package/c_data_preparation_api/index`
(Python) and {doc}`../../r_package/c_data_preparation_api/index` (R). anndata reads it like
any other file, and Cellucid reads any other file like it.

---

(uns-cellucid)=
## What a file says about itself: `uns['cellucid']`

An AnnData file may carry a mapping `uns['cellucid']` that tells Cellucid its
identity and the choices it opens with. Every key is optional, and a file
without the mapping opens exactly as any AnnData file does.

| Key | Value | Used for |
|---|---|---|
| `schema` | the integer `1` | the version of this mapping; a later version is refused, asking for a newer Cellucid |
| `id` | the dataset's stable id: 1–180 ASCII letters, digits, `.`, `_` or `-`, starting with a letter or digit, not ending with `.` | the dataset id catalogs, community annotations and My datasets key on ({doc}`06_dataset_identity_why_it_matters`) |
| `name` | text | the name shown in the dataset list and the **Dataset** box |
| `description` | text (may be empty) | the **Dataset** box's description |
| `citation` | a mapping `{text, url}` (`url` optional) | how to cite the dataset (the **Citation** row of **Details**) |
| `source` | a mapping `{name, url}` (`url` optional) | where the data comes from (the **Source** row of the **Dataset** box's **Details**, linked to `url`) |
| `defaults` | a mapping of launch defaults (below) | the choices the dataset opens with |
| `outlierQuantiles` | a mapping `{latentKey, minPoints, fields}`: the latent space and category size they were computed with, and one float32 array per categorical obs column (NaN where a cell has none), written by `prepare(latent_key=...)` / `cellucid_prepare(latent_key = ...)` | the outlier filter, which reads one column's array on its slider's first move instead of computing it from the latent space ({doc}`../e_filtering/02_outlier_filtering_per_active_field`) |
| `priority` | a mapping `{seed, specVersion, nObs, levels}`: the file stores its cells in priority order, as `prepare()` and `cellucid_prepare()` write them | reading the first cells of a large file first; a record that does not describe the file's cells is not used, never refused ({doc}`../../python_package/c_data_preparation_api/09_cellucid_ready_anndata_specification`) |
| `history_applied` | text: the records `apply_cellucid_session_to_anndata()` (R: `cellucid_apply_session()`; the web app's **Save AnnData with this state…**) appends, one per apply that wrote something (a JSON list) | never read by the web app |
| `gene_sets` | a mapping by gene set name: the gene sets a pull, an applied history or **Save AnnData with this state…** wrote | never read by the web app |
| `pulled` | a mapping by column name: what each column a pull wrote came from | never read by the web app |
| `computed` | text: the computed results **Save AnnData with this state…** or an applied history wrote into the file, each with its recipe and the elements of it the file holds (a JSON list) | read when a copy of the file is saved (a result recorded here is not written again), never at opening; the arrays it names are the file's own |

Rules the reader applies:

- Text is stored as text; a one-element list of text is read as that text.
  It must not start or end with white space or hold a character
  with no glyph (a control or zero-width character).
- An address (`citation.url`, `source.url`) is an absolute `http(s)` URL.
- A key outside this table, or a wrong value, refuses the file with a message
  naming it, so a misspelt default never passes unnoticed.
- `history_applied`, `gene_sets` and `pulled` are the records the Python and
  R packages keep on the object a person works with, and that the web app
  writes into a copy saved with the **History** header's **⋯ › Save AnnData with this
  state…** ({ref}`history-save-anndata`), so that object or file opens again
  in the viewer after a pull or an apply.

`defaults` holds the launch defaults, each optional: `embedding1d`,
`embedding2d`, `embedding3d` (an `obsm` key, or `{key, columns}` with 0-based
columns), `knn` (an `obsp` key), `modality` (for a file of several
modalities, the one genes are read from), `expression` (`X`, `raw/X` or
`layers/<name>`, of that modality), `geneIdColumn` (a var column), `latentKey` (an `obsm` key),
`vectorFieldDefault` (a vector field id), `obsKeys` (a list of obs columns),
`normalizeEmbeddings` (true or false), `centroidMinPoints` (a positive
integer: the fewest cells a category needs to get outlier quantiles). These
are the launch choices `cellucid serve`, `serve_anndata()` and `show_anndata()`
take ({doc}`04_server_tutorial`).

A default can go stale: a column renamed, an embedding or a graph removed in
Scanpy after the file was prepared. The file opens all the same, the automatic
choice stands in for that default (for `obsKeys`, every column is listed), and
the Dataset box says "1 default not used", with which one behind its (i). A
launch choice you name yourself is never replaced: one the file cannot honour
refuses the opening and says what the file has.

How the file's own values combine with the route that opens it:

- **Id**: the file's id is the dataset id. A catalog lists the file under an
  id, which must equal the file's (else the file is refused); a server that
  names an id serves the file under it.
- **Name**: for a file you open yourself (from disk, a link or a catalog), the
  file's `name` is shown, else its `uns['title']` (as CELLxGENE writes it),
  else the file name. A server that names the dataset shows its name.
- **Description, citation, source**: the file's, whatever route opens it.
- **Launch defaults**: the file's, with every choice a server names on its
  command line taking precedence.

Beside `uns['cellucid']` and `uns['title']`, the one other part of `uns`
Cellucid reads is the colors Scanpy keeps for a categorical obs column,
`uns['<column>_colors']`: the column opens in them
({doc}`../d_fields_coloring_legends/03_color_by_behavior`). They are read with
the column's categories when the column is first shown: opening a file reads
no category list, only how many categories each column has, so a column of
one category per cell (barcodes stored as a categorical) costs nothing until
it is shown. A column with more categories than there are open cells, and
more than one request of the connection reads, is read codes first, then the names and colors of the categories those codes name
alone: a share of the cells reads a share of its categories (1% of a
1.2M-category column, about 12,000 names, not 35 MB).

---

(dataset-catalog-contract)=
## A dataset catalog: `datasets.json`

A dataset catalog is a folder holding `datasets.json` and the files it lists. The **Sample dataset** list reads one (www.cellucid.com reads
`https://theislab.github.io/cellucid-datasets/anndata/`), and so does a link to
a folder ({doc}`14_open_from_link`).

```json
{
  "schema": 2,
  "default": "my-atlas",
  "datasets": [
    {
      "id": "my-atlas",
      "name": "My atlas",
      "path": "my-atlas.zarr/",
      "version": "2026-11-03",
      "cells": 26136,
      "dimensions": [2, 3],
      "session": {
        "path": "my-atlas.cellucid-session",
        "bytes": 3422,
        "sha256": "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef"
      }
    },
    { "id": "my-pilot", "path": "my-pilot.h5ad" }
  ]
}
```

- `schema` is the integer `2`. A catalog without it is refused, naming the
  keys a catalog must hold.
- `default` (optional) is the id of the dataset the catalog opens on. A
  catalog that names none opens its dataset when it holds one, and waits for
  your choice when it holds several.
- `datasets` lists one dataset or more. Ids are distinct, and so are paths.
  No other key is read; an unknown key is refused.
- `id`: the dataset's stable id, with the same rule as `uns['cellucid']['id']`.
  When the file states an id, it must be this one.
- `path`: where the dataset is, relative to the folder: a **store folder**
  (ending in `/`: an AnnData or MuData Zarr store), or a **file** whose name a
  format in [the table above](#what-cellucid-reads) names (an `.h5ad`, a
  `.zarr.zip`, an `.h5mu`, a Seurat `.rds`, …). Each part is written in canonical URL encoding (as
  `encodeURIComponent` writes it, e.g. `cell%20atlas.h5ad`), without `.`, `..`,
  a query or a fragment, and the path stays below the folder.
- `version` (optional, on a store folder only): what names the store's
  **content**, a trimmed nonempty text that two different contents never
  share (Cellucid's own catalog writes each store's digest, made by the build
  that wrote the store). A folder on a web host has no version of its own: its
  host's validators say when one file was written, not what the folder holds.
  So only under the version its catalog names is what is read and computed of
  the store kept in this browser for a later visit (a reference mapping's
  principal components made on it, the parts read of it), and what is kept of
  another version is removed when this one opens. Without it the store is read
  anew at each opening. A file names no version here: its host or its provider
  names its version.
- `session` (optional): the dataset's **default view**, a published
  `.cellucid-session` file — a session file of the view passed through the
  publish step, which keeps one history of one root (no step, no cells to
  open, no layout) and binds it to the catalog's dataset id (see {doc}`../l_sessions_sharing/04_official_sample_states`) —
  with its exact byte length
  (`bytes`) and lowercase SHA-256 (`sha256`). It is applied when the dataset
  is opened from the catalog ({doc}`../l_sessions_sharing/04_official_sample_states`).
  The length and digest pin it to the catalog: a session file that differs is
  refused rather than applied.
- `cells` and `dimensions` (optional, always both): what the list says of the
  dataset beside its name. `cells` is how many cells the file holds;
  `dimensions` the dimensions of the embeddings it can be shown on, rising and
  each once (`[2]`, `[2, 3]`), or `[]` where it holds none (the list says
  *No map yet*). A dataset whose
  entry states them is listed without reading its file.
- `name` (optional): the dataset's name as a person reads it, shown in the
  list before the file is read, and its name once opened when the file states
  none (a raw `.h5` has no `uns['cellucid']`); a file's own name wins.
- `citation` (optional, `{"text": …, "url": …}`, `url` an absolute `http(s)`
  address and optional) and `license` (optional, the licence's name or SPDX
  id, `"CC-BY-4.0"`): how to cite a file that states no citation of its own,
  shown wherever the dataset is (the **Dataset** box, the cite dialog, a
  figure's provenance), the licence after it, as a licence such as CC BY
  asks. Cellucid's own catalog cites its 10x PBMC sample this way.

The dataset list shows each dataset's name, cells and dimensions: `Study A
(26.1K cells · 2D + 3D)`. They come from its entry; a linked folder's entry
that states no `cells` is listed from its file's metadata and `uns` (no
matrix, column or index is read), with its cells alone. The
dataset's own file is opened when it is chosen. A Zarr store folder on a web
host needs consolidated metadata (`.zmetadata` for Zarr v2, the root
`zarr.json` of v3), which `prepare()` writes.

To compute `bytes` and `sha256` of a session file:

```python
import hashlib
from pathlib import Path

data = Path("my-atlas.cellucid-session").read_bytes()
print(len(data), hashlib.sha256(data).hexdigest())
```

The worked public example is {doc}`11_custom_dataset_repository`; the shorter
publishing workflow is {doc}`02_local_demo_tutorial`.

---

## AnnData H5AD and Zarr (what Cellucid reads)

The browser reads one H5AD file, one ZIP containing a complete Zarr store
(Zarr v2 or v3, sharded or not), a Zarr store folder from your disk (the
**Open… › Folder…**, or a dropped folder), or a Zarr store folder on a web
host (through its consolidated metadata). Server mode and Jupyter accept H5AD paths, Zarr
store folders (v2 or v3), zipped Zarr stores, an in-memory AnnData object, and
every other input of [the table above](#what-cellucid-reads). The server serves
a file `prepare()` wrote as it is on disk, and the browser reads it with the
same reader; an in-memory AnnData, and an AnnData, MuData, Loom or 10x Cell
Ranger file (or `outs/` folder) not in priority order, are served as a Zarr
store in priority order made as the browser reads it, holding what the
browser presents from the file itself (a MuData object too). R objects and MatrixMarket folders given by path are served as they
are and read once by the browser.

### Compression the browser reads

- **H5AD:** uncompressed, gzip (with or without shuffle), LZF (h5py's own
  filter), Fletcher-32 checksums, and hdf5plugin's Blosc, Zstandard, LZ4 and
  bitshuffle (uncompressed, LZ4 or zstd blocks) filters
  (`write_h5ad(compression=hdf5plugin.Blosc(...))` and the like). A
  dataset compressed with a filter outside these (bzip2, SZIP,
  N-bit, scale-offset, Blosc2) is refused when it is read, naming the filter;
  the rest of the file still opens.
- **A matrix in one piece:** a compressed chunk is decoded whole. R's
  HDF5 writers (DropletUtils' `write10xCounts()`) store each array as one
  chunk of up to 4 GB, so no part of it can be read alone. Where the chunks
  of the values and the indices are together more than the browser keeps
  unpacked, the matrix is read once and kept in this browser's storage, as an
  R object is ({ref}`which-formats-are-read-in-parts`), and the rest of the
  file is read in parts. It needs room there for the matrix unpacked (12 bytes
  a stored value for doubles, as R writes them: 9.2 GB for 764 million), and
  the opening says how much. A file written again with `cellucid.prepare()` is
  read in parts.
- **Zarr:** uncompressed, gzip, zlib, Blosc (blosclz, LZ4, LZ4HC, zlib,
  Zstandard; byte and bit shuffle, and the delta flag of a Blosc frame), LZ4,
  Zstandard (Zarr v3's default), bz2, LZMA (numcodecs' default xz container),
  CRC-32C, variable-length strings, and Zarr v3 sharding. An array using
  another codec (Snappy, ZFP, numcodecs' Delta filter, fixed-scale-offset, …),
  or Blosc's Snappy or a Blosc2 chunk (format version 3 and later), is refused
  when it is read, naming the codec.
- **A Zarr folder on Amazon S3 or Google Cloud Storage:** a bucket that does
  not let its readers list it answers "403 Forbidden" for an object that does
  not exist, and zarr-python leaves out every chunk that holds only the fill
  value (an all-False `mask`, an all-zero block). Once the bucket has served
  the store's metadata, such a 403 is read as the absent chunk it is (its fill
  value); a bucket that refuses the metadata itself is private, and the store
  is refused saying so.
- **A Zarr folder whose host stops serving it** (its sign-in ran out, the
  folder moved): a chunk the host does not hold is read as its fill value only
  while the host still serves the store's metadata. When it does not, the read
  fails and says so, and nothing is shown or kept as empty.
- **A Zarr store that lost a piece** (an upload or a copy cut short, a file over
  the host's size limit): every array that Cellucid's writers make says that all
  its chunks are stored ({ref}`how <every-chunk-stored>`), so a missing one is
  never read as zeros. The read fails and names the file; put it there and try
  again. In a store another program wrote, a missing chunk reads as the fill
  value, as Zarr's own rule says.

  (missing-parts-of-a-matrix)=
- **A sparse matrix of another program's store that lacks values:** a chunk of a
  sparse matrix's values (`data`) holds what is not zero, so one that is not
  there is hardly a run of zeros. Its values are taken as zero, and the page says
  so when it first meets one. The **Dataset** box says how many are missing so far
  (*3 parts missing*), with the matrix behind its (i). A gene index built meanwhile
  is not kept in this browser. A computed result or an analysis made meanwhile says
  in its (i) that parts were missing, and a computed one is held for this visit
  only. Cellucid asks for the missing parts again each time it reads the matrix: once
  they are there, the genes shown are read again, a category cut from one and a
  highlight of its range follow (what you changed by hand stays), and what was
  computed without them is marked **Out of date**. A writer may leave such a chunk out on purpose, and a file cut
  short looks the same: compare the folder with the original.
- **Served from Python:** `cellucid serve`, `serve_anndata()` and
  `show_anndata()` check every array's filters and codecs before they start.
  A store holding an array the browser cannot decode is decoded on the
  kernel, chunk by chunk as the browser asks (h5py or zarr, with their codec
  plugins); the terminal names the arrays.

### Minimum requirements (every loading route)

You must have at least one `obsm` array Cellucid can draw: dense, numeric, one
row per cell, at least one column (a one-dimensional array is one column, and
one of n × 2 × 1 is two), with
finite values that fit in 32-bit floats and not the same coordinates for every
cell.

Which array each dimension shows by default:
- `obsm["X_umap_1d"]`, `obsm["X_umap_2d"]` and `obsm["X_umap_3d"]` fill their
  own dimensions; a suffixed key and its column count must agree exactly.
- When a file declares none of the three and carries the plain `X_umap` that
  `sc.tl.umap()` writes, that array fills the dimension of its width (1, 2 or 3
  columns), so an ordinary Scanpy object loads as written.
- Every dimension the UMAP leaves empty, and every dimension of a file with no
  UMAP at all, gets a deterministic **best guess**: its best-ranked array of
  exactly that width (UMAP-like names, then t-SNE, force layouts, spatial, …),
  so `X_umap` beside `X_umap_3d` names both 2D and 3D; with nothing 1 to 3
  columns wide, the first two columns of a wide array such as `X_pca`. See
  {doc}`13_data_mapping`.

This holds for every loading route: the browser file picker, `cellucid serve`,
and the notebook viewers. In the browser any other array can then be turned
on under **Session › Data mapping** and shown in any view; `cellucid serve` takes
`--embedding-1d/--embedding-2d/--embedding-3d KEY[:c0,c1]`.

### Files from older AnnData releases

Files written before anndata 0.8 (2022) open as written, from the file pickers,
a dropped file, a link and `cellucid serve` alike:

- **anndata 0.7**, and every file SeuratDisk's `Convert()` writes: dataframes
  whose categorical columns keep their categories under `__categories`, arrays
  without encoding attributes, and (Zarr) a store without a root `.zattrs`;
- **anndata 0.6 and earlier**: `obs` and `var` as one record per cell
  (compound datasets) with categories in `uns`, a compound `obsm`, `raw` stored
  as `raw.X` / `raw.var`, and sparse matrices named by `h5sparse_format`.

Every column a file stores is shown, including those a SeuratDisk file leaves
out of its `column-order` (anndata itself drops those). Ordered categories and
missing values keep their meaning. Nothing needs converting first.

### A column the browser cannot read

One `obs` or `var` column the browser does not understand never refuses the
file: a column of a compound, complex or opaque type, an encoding a later
anndata introduced, the wrong length, or a `column-order` entry the frame does
not hold is left out, and the rest of the dataset opens. The **Dataset** box
says *1 column not read*, and the (i) beside it which and why ("obs column 'qc' uses
an unsupported element type; the column was not read."). The same holds for
`raw.var` and each MuData modality's `var`. Opening looks at each column
itself, not at the parts a categorical or nullable column is stored in (its
codes and categories, its values and mask: read when the column is), so a
categorical with malformed codes is listed and refused when it is chosen, with
the same reason, while the rest of the dataset reads. Categorical codes may be
unsigned integers, as some writers store them (anndata writes signed ones,
with -1 for a missing value). What a file needs is its index, its shape and
`X`; a defect there still refuses it.

### Integers stay exact

An integer column wider than 16 bits (`int32`, `int64`, `uint32`, `uint64`, a
nullable `Int64`) is held as float64: every integer up to 2^53 stays exact,
so cell or donor ids and deep cells' counts above 16,777,216 are never merged
by rounding, in colors, filters, highlights, analyses and exports. Narrower
integers and every float column are held as float32, as before.
`prepare()` and `show_anndata(adata)` take an AnnData you have already read, so
they hold the columns anndata read; pass the file's path to `cellucid serve`,
`serve_anndata` or `show_anndata` to keep the unlisted ones.

### Optional (but commonly expected)

- **Obs fields** (metadata for coloring/filtering): `adata.obs[...]`
- **Gene metadata** (for gene search / naming): `adata.var[...]` and/or `adata.var.index`
- **Gene expression**: `adata.X` (dense or sparse)
- **Connectivity**: `adata.obsp["connectivities"]` (KNN graph)

### Vector fields (optional overlays)

Vector fields are optional per-cell displacement vectors (e.g. RNA velocity, drift) that Cellucid can render as an animated overlay.

If you expect vector fields, the key requirements are:
- **Correct width**: exactly as many columns as the embedding the vectors are drawn over.
- **Correct row order**: vectors must match the same cell order as points/embeddings.
- **Discoverable naming / metadata**: so the viewer can find the fields.

See the overlay UI docs:
- {doc}`../i_vector_field_velocity/index`

#### AnnData naming convention (`obsm`)

Cellucid discovers vector fields from `adata.obsm` keys using scVelo's
convention:

- `<field>_<basis>`: the field `<field>` drawn over the embedding `X_<basis>`

Examples:
- `velocity_umap` over `X_umap`, `velocity_umap_3d` over `X_umap_3d`
- `T_fwd_umap`, `T_bwd_umap` over `X_umap`
- `velocity_pca` over `X_pca`, `velocity_branches` over `X_branches`

Notes:
- A key that starts with `X_` (`X_umap`, `X_umap_3d`) is an embedding, never a
  vector field.
- The key is split at one `_` into a field and a basis whose `X_<basis>` the
  file holds; when several splits match, the longest basis wins. A key with no
  match is an ordinary `obsm` array, so `velocity_umap_2d` beside a bare
  `X_umap` (no `X_umap_2d`) is not a vector field: name it `velocity_umap`.
- A field is bound to every enabled view of `X_<basis>` when both arrays have
  the same number of columns. The keys of one field on every embedding are one
  field: `velocity_umap` and `velocity_umap_3d` are both `velocity`.
- The overlay dropdown shows the fields bound to the embedding the view
  **shows**; a view showing another embedding (for example a t-SNE) has none.

#### How to confirm vector fields exist (quick checks)

- Print `adata.obsm.keys()` and look for keys like `velocity_umap` beside `X_umap`.

Naming and schema details:
- {doc}`../i_vector_field_velocity/01_what_vector_fields_are_user_facing`

---

## Common “format mismatch” problems (and what they mean)

### “No map yet”: the view is empty

Meaning:
- No `obsm` array can be drawn: `obsm` is empty, holds only tables and sparse
  arrays, or every dense array has another row count, places no cell, or
  holds a value that cannot be drawn. The file opens with every cell, field
  and gene, and the view says what `obsm` holds and why none of it was used
  ({ref}`no-cell-embedding`).

Fix:
- When the line offers coordinates the file stores (**Show coords**: a table of
  x and y, which no view turns on by itself), press it.
- Compute one: **Make a UMAP** in the view computes a UMAP
  ({doc}`../h_analysis/14_compute_methods`). Or add an embedding to the file
  (for example `sc.tl.umap(adata)`), or fix the array the line names. A file
  without a UMAP but with any drawable array opens on a best guess
  ({doc}`13_data_mapping`).


### “Fields list is empty”

Meaning:
- `obs` is empty, or `uns['cellucid']['defaults']['obsKeys']` names only some columns (the columns Cellucid wrote are listed beside them).

Fix:
- Ensure `adata.obs` actually contains columns and is not all missing.

### “Gene search returns nothing”

Meaning:
- There is no gene expression (`X`), or the genes were named from a `var` column whose vocabulary nobody is searching in.

Fix:
- Provide `adata.X` and name the genes from the `var` column your readers will type.
- In Jupyter/server mode, pass `var_gene_id_column=...` if needed.

---

## Edge cases and limits (read if you’re debugging weirdness)

- **NaN/Inf in embeddings**: a cell whose row holds NaN or an infinity has
  no position in that embedding (one computed on some of the cells, a MuData
  modality that did not measure it). The embedding opens; the cell is not
  drawn, picked or selected in its views, a short notice counts such cells and
  names the first, and every other view, filter and analysis keeps them. In a
  latent space such a cell gets no outlier quantile; in a vector field it has
  no arrow. Only an embedding with no finite row, or a value past float32, is
  refused, naming the cell.
- **Duplicate gene names**: made unique as AnnData's `var_names_make_unique()`
  does (`MATR3`, `MATR3-1`), and reported.
- **Huge categorical fields**: any number of categories loads and the legend scrolls, but palettes cannot keep 50k–100k colors distinct; consider aggregating.
- **Browser memory**: there is no fixed size ceiling for an `.h5ad` or Zarr
  file. Each array read is held to the size its metadata declares, and one the
  browser cannot allocate is refused as too large, naming the bytes. A server
  hands the file to the browser, which reads only what it asks for.
- **Byte order**: never a compatibility problem. H5AD is byte-order-agnostic,
  because HDF5 converts to host order while reading; Zarr records its own byte
  order per array and the reader swaps when it has to.

---

## Next steps

- Pick a workflow: {doc}`01_loading_options_overview`
- Load locally without Python: {doc}`03_browser_file_picker_tutorial`
- Serve an `.h5ad` or Zarr store from Python: {doc}`04_server_tutorial`
- Publish a public dataset catalog: {doc}`11_custom_dataset_repository`
- Debug loading failures: {doc}`08_troubleshooting_data_loading`
