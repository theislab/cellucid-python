# Troubleshooting (data loading)

**Audience:** everyone (quick checks for beginners; deeper diagnostics for computational users)  
**Time:** 5–20 minutes (depending on the symptom)  
**What you’ll learn:** how to quickly localize whether a failure is (a) browser/UI, (b) network/CORS, or (c) your data format  
**Prerequisites:** none

---

## First: identify your loading path (so you debug the right thing)

Before deep-diving, answer:

1) Are you loading:
   - a browser-selected **`.h5ad`**, `.zarr.zip`, Zarr folder or another file
     or folder Cellucid reads (**Open…**),
   - a Python- or R-served viewer in a browser tab (the exact printed
     **Viewer URL**, `/?viewer=true&viewerId=…&viewerToken=…&anndata=true`, from `cellucid serve`,
     `serve_anndata()`, `AnnDataViewer` or `cellucid_view()`),
   - a notebook widget (`show_anndata()`, or `cellucid_view()` in Jupyter),
   - a **remote server** (`?remote=...`, only when the viewer origin can fetch that scheme),
   - a **GitHub dataset catalog** (`?data=gh:...`),
   - or another **data link** (`?data=...`: a catalog folder on a static host
     or CDN, CELLxGENE, GEO, or an `.h5ad` / Zarr address)?
2) Is it **browser-only** (no Python running) or **server-backed** (Python process running)?

If you’re unsure, start with {doc}`01_loading_options_overview`.

---

## 2-minute triage checklist (do this before anything else)

### Step 1 — Confirm the web app itself works

- Load a built-in demo dataset (if available).
- If demos fail too, this is likely an environment/browser issue:
  - see system requirements: {doc}`../a_orientation/02_system_requirements`

### Step 2 — Confirm you’re not fighting the wrong workflow

Common mismatch:
- Trying to open a file from your computer that lives on a remote machine.

A large `.h5ad` or Zarr store opens in the browser at any size: it is read in
place, as each view needs it. If the file is on a remote machine, serve it from
there instead of copying it: {doc}`04_server_tutorial`. `cellucid serve` hands
the file to the same reader in the browser.

### Step 3 — Capture the “shape” of the failure

- “Nothing happens when I click” → file picker permissions / browser issues
- “It connects but then fails to fetch something” → network/CORS/URL issue
- “It loads but is blank / missing fields” → data missing embeddings/fields

---

## Read the message before anything else

Cellucid's loading failures are written to be diagnostic, and the wording tells
you which of the three layers failed. Connection failures for the remote-server
and GitHub paths take the shape:

> *`<subject>` `<what happened>`: `<cause>` `<what to do>`*

and the middle clause is the one that identifies the layer:

When the host answered with a status (a 404, a 403, a 5xx, a 429), the
cause clause is the host's answer said by whose problem it is, the same
sentence every source uses ([When a data host is down](#troubleshooting-host-failing)):
"… was not found at `<host>` (HTTP 404, not found)", "`<host>` refused …
(HTTP 403, forbidden): … the link's permissions", "`<host>` is not answering
(HTTP 503, service unavailable) …: a problem on `<host>`'s side",
"`<host>` is limiting requests from this network (HTTP 429) …". Without
a host's status, the clause is one of these:

| The message says | It means | Look at |
|---|---|---|
| nothing is published at that address (the server answered "not found") | The address resolved, but there is nothing there | Your path, folder, or branch |
| the server refused access | Reached, but not public | Repository visibility |
| the server rejected the request | Reached, but the request was malformed | Your address |
| the host is not answering: a problem on its side, not with the address or with Cellucid | Reached; the far side failed | Wait, then retry |
| what is published there is larger than Cellucid opens in a browser | Reached, readable, valid — and more than this browser could allocate | The file size and the machine's memory. Serve it instead ({doc}`04_server_tutorial`), open it on a machine with more memory, or publish a smaller file. The ceilings are tabulated in {doc}`../q_troubleshooting_index/index` |
| what is published there is not in a format Cellucid can read | Reached and readable, but not an AnnData file Cellucid reads | Write it again with anndata (or `cellucid.prepare()`) |
| nothing readable came back — the connection may have failed, or that address may not hold Cellucid data | Ambiguous: no usable response arrived | Your network *and* your address |

An address the **Link or server** bar cannot use never reaches this table. A
GitHub path that is not `owner/repo/folder`, `owner/repo@branch/folder`, a
file path or a GitHub URL, and a port that is not a number from 1 to 65535
(`localhost:99999`), are refused before any request is made, with one message
about the address itself (for example `Invalid GitHub path. Use format:
owner/repo/folder (or owner/repo@branch/folder) for a folder holding
datasets.json, owner/repo/path/file.h5ad, or paste a GitHub URL.`). An empty
bar asks for an address the same way. A `?remote=` address in the page URL
is read as the address bar reads a server (a trailing slash or an upper-case
scheme is the same server); one that is no `http(s)://` address, or carries a
query or a fragment, is refused as the link's, naming the parameter.

:::{warning}
Read the size row and the format row as opposites. *Larger than Cellucid opens
in a browser* means the file is perfectly valid and merely too big, so
writing it again produces the same bytes and meets the same wall. That row's fix
is a different loading path, not a different file.
:::

There is one message that does **not** carry a cause clause, and its punctuation
is the tell — a full stop where the others have a colon:

> *`<subject>` `<what happened>`. Try again; if it keeps failing, check the
> address and your connection.*

That is what Cellucid says when it could not classify the failure at all, and
naming a cause anyway would be a guess. It is rare, because the ordinary
outcomes above are all classified — a connection you cancel yourself, and one
that runs past its timeout, both read as *nothing readable came back*. What is
left is a transfer the browser abandoned from underneath the request, or a
defect inside Cellucid.

A job that failed (an opening, a computation, a save) says so on its card in
as many words as fit. Data that did not open says why in a few words (*Failed:
No cell list beside the matrix*, *Failed: The host blocks websites*); a failure
nobody has words for reads *Failed after 9 ms*. The card's
**(i)** has the whole reason and what to do next, and after *Details:* the raw error text where it
says more. Other notifications fold that text under **Details**. Both are in
the browser console too. The notification stays
until you close it or the next dataset begins to open: a failure about what
was open (a file refused, a sample view not applied, a field that could not be
read) does not stay beside a dataset it is not about. A dataset you
chose from the list that does not open is said once: with its host's
answer when there is one (*"`<name>`" could not be opened: `<file>` was
not found at `<host>` (HTTP 404, not found) …*), else as *Could not open
"`<name>`".*; the explanation and **Try again** stay next to the selector. Quote
the *Details* if you report the problem.

Local file failures use neither shape. They quote the specific defect instead,
with what to do — for example:

- `The selected file is not a valid HDF5 file, so it cannot be an AnnData (.h5ad) file…`
  (the bytes are not the format the name promises);
- `This .h5ad file is incomplete (… is truncated …)…` (its end is missing, as
  after a download or a copy that stopped early; the same for a ZIP archive):
  download or copy it again;
- `cells.zarr is not whole: 'obs/score/0' is not in it…` (a file of the Zarr
  store was lost: an upload or a copy that stopped early, a file over the host's
  size limit): upload or copy that file, or the whole store, again. A store in
  which another program changed values with zarr-python can say this too
  ({ref}`why, and what to do <every-chunk-stored>`);
- `This .h5ad file could not be read (…). It may be corrupted or truncated…`
  (the container is damaged; the same for Zarr, ZIP and R files, compressed or not);
- `cells.zip is a ZIP archive that holds cells.h5ad. Unpack it, then open that file.`
  (of ZIP archives only a Zarr store is read as it is; an archive of another
  kind, a table and a matrix without its lists say the step before opening
  too);
- `cells.h5ad is a Git LFS pointer…` (a repository cloned without its data);
- `This .h5ad file breaks the AnnData format: obs index child '_index' was not found…`
  (the container reads, but an element in it is not what anndata writes: a
  writer's error, a hand-built file or damage; the rule it breaks is named, at
  opening or when that field or gene is read; a Loom file or a 10x matrix
  says `… is not laid out as its format requires: …`);
- `cells.h5ad is a web page saved under a data file's name, not the data…`
  (a page saved from a browser; for a link: `… answered with a web page
  instead of the file (a sign-in, preview or error page). Open the file's
  direct download link instead.`; for a Zarr folder's link: `… no Zarr store
  is at this address: … answered with a web page instead of the store's
  files …`, the folder's address being a page's, not the store's; for a
  catalog's link: `… answered with a web page instead of datasets.json …`,
  where your network or the site may ask you to sign in first);
- `atlas.zarr: … now answers with a web page instead of the store's files …`
  or `… no longer serves this store …` (a Zarr folder that was open: your
  sign-in at its host ran out, or the folder was moved or taken down. Open the
  host in another tab to see which, then read again. What was read stays, and
  nothing is shown as empty);
- `"atlas.h5ad" could not be read (it was changed, moved or deleted since it was opened). Open it again.`
  (the browser reads a file as it was when you opened it: another program has
  written, moved or removed it since);
- `Reading "atlas.h5ad" needs … bytes, more memory than the browser could allocate.`
  (the file is as it was; what the page holds left no room for this read. Close
  other tabs of it, or open fewer cells: {doc}`21_subsampled_loading`).

A file that stores no embedding is not a failure: it opens, to an empty view
({ref}`no-cell-embedding`).

---

## Symptom → diagnosis → fix (common issues)

### Symptom: “I chose Open… › File… or Folder…, but nothing happens”

**Likely causes (ordered)**
1) **You canceled the file chooser.** This is by far the most common cause and
   it is deliberately silent: Cellucid shows no error, starts no spinner, and
   leaves the current dataset in place.
2) You denied the file or directory permission prompt.
3) The app is embedded in a context that blocks file access.
4) A managed-browser policy disabled local file access.
5) The selected object does not match the menu item: a folder (a `.zarr`
   store, a Cell Ranger `outs/`, a Xenium output folder, a SpatialData store, a MatrixMarket
   folder) for **Open… › Folder…**, and one file (`.h5ad`, `.zarr.zip`/`.zip`, `.rds`, `.loom`,
   `.h5`, `.h5mu`) for **Open… › File…**.

**How to confirm**
- Click the same button again and confirm the dialog. Silence after a *confirmed*
  selection is a real problem; silence after a dismissed one is expected.
- Open the standalone Cellucid page in a supported current desktop browser.
- Use a small known-current fixture with the matching control.

**Fix**
- Allow the picker permission and use the standalone page.
- If organizational policy forbids local selection, choose server mode
  explicitly: {doc}`04_server_tutorial`.

**Prevention**
- For workshops, validate **File…** and **Folder…** with a small fixture on
  the managed browser image before distributing data.

---

### Symptom: “It loads forever / spinner never ends”

:::{note}
A direct `.h5ad` has no size limit and is read from disk as each view needs it,
so a large file opens in seconds. What can take longer is the first gene of a
cell-major (CSR) matrix while it is reorganized by gene in the background; a
progress notice shows how far that is.
:::

No request waits for ever: a request the host answers as busy or failing
(HTTP 429, 503, ...), whose connection fails, or that stops receiving bytes is
asked again, with waits that double from the link's own timeout, each repeat
logged in the console as a `[cellucid:transfer]` warning naming its URL, and
then reported. A host that answers with errors before it has delivered
anything (a sample catalog, a provider's details, the first reads of a file
or folder) is asked again three times, a few seconds in all, and then the
error is shown with **Try again**; a read the host has already delivered to
is asked again for at least 100 seconds before it is reported.

A wait the host names is not a failure. A host that says how many requests
it answers (Zenodo: 133 a minute; GitHub's API: 60 an hour) is asked no
faster than that, and when its budget is spent the opening says **Waiting
for the host** and when the next requests go. A server preparing what was
asked for (`cellucid serve` counting a large cell-major matrix of a file,
the first part of laying it out for the viewer; once counted, a gene is
answered at once) answers "not yet, ask again in N s" with how far it is;
the gene's notification says it waits, and its (i) that line ("X is being laid
out gene-major for the viewer (37% done, about 12 s left)."), and the gene
appears once it is ready. Neither is retried as an error or taken for a
stall; **Cancel** stops either. When a
dataset opens at startup and nothing at all arrives for 60 s, Cellucid stops
waiting and starts without it: the panel over the empty viewer says the data
could not be opened, and its **Details** read `Startup stalled while opening
the dataset ...`, naming the reads that were open and the last request that
failed.

Any opening, at startup or later (a file, a folder, a link, a sample), that
has made no progress for 60 s says what it waits on, without stopping: its
notification reads `Stalled`, its (i) `Nothing has changed for 1 min 0 s;
waiting for` the reads still open, with what has arrived of each (or `while`
the step it is in, when that is not a read), and the console logs `[cellucid:opening] Opening <name>
stalled while <step>: ...`. Cancel still stops it, and it goes on if what it
waits for answers. Include that console line when you report a hang.

**Likely causes (ordered)**
1) A very large cell-major (CSR) `.h5ad` opened directly in the browser while
   its matrix is still being reorganized by gene (watch the progress notice).
2) The data host is down, or a content blocker blocks some of its requests
   (the console's `[cellucid:transfer]` warnings name them).
3) Remote server URL is wrong or unreachable.
4) GitHub raw fetch blocked (corporate firewall/content blocker).

**How to confirm**
- Try loading a demo dataset.
- If using server mode, open the health endpoint:

  ```text
  http://127.0.0.1:8765/_cellucid/health
  ```

- If using GitHub, open the raw catalog URL in a new tab after substituting
  your exact owner, repository, branch, and path:

  ```text
  https://raw.githubusercontent.com/<owner>/<repo>/<branch>/<path>/datasets.json
  ```

**Fix**
- Large cell-major `.h5ad` → wait for the reorganization notice to finish,
  or save the matrix column-major (CSC), which needs none. This is the same
  whether the file is opened in the browser or served
  ({doc}`04_server_tutorial`).
- Server mode → ensure URL/port matches the terminal output.
- GitHub → try a different network, disable blockers, or switch to server mode.

---

(no-cell-embedding)=
### Symptom: “No map yet”: the view is empty

The file opened with every cell, field and gene, but stores no embedding the
views can draw, so the view says **No map yet · Make a UMAP**. That is
how these open:

- a 10x Cell Ranger `.h5` opened alone, a MatrixMarket folder with no table of
  coordinates, a Loom file without embedding attributes (a velocyto output),
  an `.rds` object without a reduction or `reducedDim`;
- an AnnData or MuData file (`.h5ad`, Zarr, `.h5mu`) whose `obsm` is empty,
  holds only tables and sparse arrays, or holds dense arrays none of which can
  be drawn: another row count than the cells, no cell placed (every row NaN or
  infinite), a value too large for 32-bit floats, or every cell at the same
  coordinates.

Where the file stores coordinates that no view turns on by itself, the line
offers them: **No map on · Show coords · Make a UMAP**. Such are a table
of coordinates (a data frame, as mudata writes one), an array whose columns the
file names, and the embedding of a file whose data mapping you emptied. A table
is offered when it has 2 or 3 columns, or when its name says what it is
(`X_pca`); a table of proteins or scores is not.

Under the line the view says what `obsm` holds and why none of it was used
(`obsm holds: X_df (table), spatial (10,000 × 2, not representable as float32
at cell 17).`), and, for a kind of file that keeps its embedding elsewhere,
where: a Cell Ranger `.h5` is answered with "Cell Ranger writes UMAP and t-SNE
projections beside it: open the whole outs/ folder (Open… › Folder…), which
holds this file and analysis/." (opened from a link: the `outs/` folder "a link
to one file cannot bring along: download the whole outs/ folder and open it
from this computer"), a Loom file with where a Loom file keeps an embedding,
and a MatrixMarket folder Cell Ranger wrote with the `outs/` folder it came
from.

Coloring, filtering, highlighting and the analyses work as on any view. What
needs positions (keeping a view, figure export, Select mode, the camera path,
the dimension keys, the edges toggle, the spatial subsample) is off, and says
why.

**How to confirm**
- AnnData (Python):

  ```python
  print(adata.obsm.keys())
  ```

**Fix**
- Press **Show …**, when the line offers it: the coordinates are drawn, as if
  turned on in **Session › Data mapping › Embeddings**, which lists every array
  that can be drawn ({doc}`13_data_mapping`). It is a step: Undo turns them off.
- Press **Make a UMAP**: Compute makes a UMAP, with the gene selection, PCA
  and neighbors it needs first, and the first embedding computed becomes the
  view ({doc}`../h_analysis/14_compute_methods`,
  {doc}`../h_analysis/16_tutorial_counts_to_clusters`).
- Cell Ranger: open the `outs/` folder with **Open… › Folder…** (or drop it),
  so its `analysis/` projections are read with the matrix
  ({doc}`18_open_loom_and_10x`).
- A MatrixMarket folder: put a table of the cells with embedding columns
  (`UMAP_1`, `UMAP_2`) beside the matrix, or Cell Ranger's `analysis/`
  folder ({doc}`17_open_r_objects`).
- A Seurat object or SingleCellExperiment (`.rds`): run `RunPCA()` and
  `RunUMAP()` (or `scater::runUMAP()`), then `saveRDS()` again.
- An array the line names: fix it, or compute an embedding
  (`sc.tl.umap(adata)`) and open the file again.
- If the file opens but shows the wrong embedding, turn the one you want on
  (and make it the default) under **Session › Data mapping**
  ({doc}`13_data_mapping`), or show it in a view with **Map**, at the top of
  **Coloring & filtering**.

---

(recognized-but-refused)=
### Symptom: “… is a Cell Ranger molecule table” or “… a MuData store whose modalities share features”

Cellucid recognized the file but does not show it:

- **`molecule_info.h5`** is a table of molecules, not a count matrix. Open
  `filtered_feature_bc_matrix.h5` from the same `outs/` folder, or the folder.
- **A MuData whose modalities share features, not cells** (`axis` 1 or −1):
  Cellucid shows cells. Open one modality as AnnData
  (`mdata.mod["rna"].write_h5ad(path)`).
- **A 10x matrix whose features of one type are stored in more than one
  place**: read it with `sc.read_10x_h5(path, gex_only=False)`, write it as
  `.h5ad` and open that.
- **A Cell Ranger 2 file whose genomes have different cells**: read one genome
  (`sc.read_10x_h5(path, genome="…")`), write it as `.h5ad` and open that.
- **A Loom file whose attributes do not match its matrix**: write it again with
  loompy.

(r-object-refused)=
### Symptom: an `.rds`, `.rda` or MatrixMarket folder is refused

The message names the object or file and the R line that fixes it
({doc}`17_open_r_objects` lists every one):

- **"… keeps the RNA assay's counts outside the file"**: a BPCells or
  HDF5Array matrix. In R, `seu[["RNA"]]$counts <- as(seu[["RNA"]]$counts,
  "dgCMatrix")` (and the same for `data`; for a SingleCellExperiment,
  `assay(sce, "counts") <- as(assay(sce, "counts"), "dgCMatrix")`), then
  `saveRDS()`.
- **"… has no layers in the file (SaveSeuratRds() moved them …)"**: load it
  with `LoadSeuratRds()` and save the object with its layers in it.
- **"… holds an R list with a class (a data frame, for one)"**: a data frame of
  counts. In R, `saveRDS(Matrix::Matrix(as.matrix(counts), sparse = TRUE),
  "counts.rds")`, which opens as a matrix ({ref}`a-matrix-alone`).
- **"This matrix has no row names"**: `rownames(x) <- genes`, then `saveRDS()`.
- **"This is a Seurat v2 object"**: `UpdateSeuratObject()`, then `saveRDS()`.
- **"This is an h5Seurat file"**: `SeuratDisk::LoadH5Seurat()`, then `saveRDS()`.
- **"… holds 2 single-cell objects"**, or 2 matrices (opened where no one can be asked, such
  as a server's dataset list): open the file in the viewer and choose one, or
  save the object to open on its own with `saveRDS()`.
- **"saved as text"**, **"in R's native binary
  form"**: save it again with `saveRDS(obj, file)` and its defaults.
- **"This browser's storage for this site is full …"**: a compressed file is read into
  the browser's storage first, and the files kept from earlier openings that
  no tab has open were already removed to make room (least recently opened
  first). In a private window the storage is small: open it in a normal
  window. Chromium's private windows keep only part of what a page writes
  once their share is spent, while they still report gigabytes free: every
  write is checked against what the file holds, so a large object (a
  10-million-cell Seurat object) is refused here with this message instead of
  being read back short. Otherwise close other tabs that have a file read whole open, free
  space on the disk, or write the object once as a Cellucid-ready AnnData with
  `cellucid_prepare()` (R) or `cellucid.prepare()` (Python), which is read in
  place.
- **"This MatrixMarket matrix is symmetric"** (or holds complex numbers, or
  is a dense array): it is not a sparse count matrix.
- **"… has no `…_barcodes.tsv.gz` beside it"** (or no features or genes
  list): the matrix's lists are missing or named with another prefix. Put
  the sample's three files side by side with one shared prefix
  (`GSM123_matrix.mtx.gz`, `GSM123_features.tsv.gz`,
  `GSM123_barcodes.tsv.gz`) and open the folder again.
- **"… has both `…features.tsv.gz` and `…genes.tsv.gz` beside it"**: keep
  only the list that names the matrix's rows in the folder.
- **"… are two matrices of one sample"** (`.mtx` and `.mtx.gz` with one
  prefix): keep one of them.

---

### Symptom: “Dataset loads, but I see no points (blank canvas)”

**Likely causes (ordered)**
1) WebGL/GPU issue (context lost, unsupported browser/GPU).
2) Every row of the embedding holds NaN/Inf (no cell has a position), or it holds extreme values. (A
   file with no embedding at all says **No map yet** instead: {ref}`no-cell-embedding`.)
3) All points are filtered/hidden (rare on first load, but possible with a saved session).

**How to confirm**
- Try a demo dataset.
- Open browser console and look for WebGL/context errors.
- For data sanity, count the cells the embedding places (Python):

  ```python
  import numpy as np
  X = adata.obsm["X_umap_2d"]
  placed = np.isfinite(X).all(axis=1)
  print(placed.sum(), "of", len(X), "cells placed;", X[placed].min(), X[placed].max())
  ```

  A cell whose row holds NaN is not drawn in that embedding (a notice counts
  such cells when it opens); every other view keeps it.

**Fix**
- WebGL issues → see {doc}`../a_orientation/02_system_requirements`
- No placed cell → recompute the embedding over the cells and write the file again.

---

### Symptom: “Fields list is empty / missing expected metadata”

**Likely causes**
- `obs` is empty, or the file's launch defaults name only some columns
  (`uns['cellucid']['defaults']['obsKeys']`).
- Field names changed (session/expectations mismatch).

**How to confirm**
- AnnData: `print(adata.obs.head())`

**Fix**
- Ensure `obs` is populated before writing the file.

:::{note}
An `obs` column or gene name that contains a tab, another control character or a
zero-width one (`U+200B`, `U+2060`, `U+FEFF`) is not a name Cellucid can show
exactly. In an `.h5ad` or Zarr opened directly, such a column is left out, and
*1 column not read* in the **Dataset** box, and its (i), say which and why; a
gene name leaves the dataset open without its gene names. Rename it and open the
file again.

A name that starts or ends with a space (`"Cell type "`, as a table typed by
hand often has it) is read and shown as it is, and a saved session finds the
column by that name. `prepare()` and `cellucid_prepare()` refuse it, so that a
file they write holds none: `adata.obs.columns = adata.obs.columns.str.strip()`.
:::

---

### Symptom: “Gene search returns nothing / genes are missing”

**Likely causes (ordered)**
1) No gene expression provided (no `X`, layer or `raw.X`), so there is nothing to query.
2) The genes were named from the wrong `var` column, so the names you search for are not the ones published.
3) The matrix in use has another gene list than the one you expect (`raw.X` often holds more genes than `X`).
4) Data is extremely large and gene fetch is slow (looks like “nothing”).

**How to confirm**
- AnnData: `print(adata.X is None)`, `print(adata.n_vars)`, `print(adata.var.head())`

**Fix**
- When the search says **Found in** a column, press **Name genes by it**.
- Choose the matrix and the gene names under **Session › Data mapping › Genes** (see [Genes and expression](13_data_mapping.md#genes-and-expression)).
- Provide a valid gene expression matrix, and name the genes from the `var` column your readers will search — `var_gene_id_column=...` (`prepare()`, server and Jupyter mode alike).
- For a large row-major (CSR) matrix, the first gene waits while the browser
  builds a gene index, once; later genes read only their own entries. A
  column-major (CSC) matrix needs no index.

---

### Symptom: “Vector field overlay toggle is disabled / no fields appear”

**Likely causes (ordered)**
1) The dataset truly has no vector fields (common).
2) The field was refused when the overlay first showed it (a value that cannot
   be drawn); it is then listed disabled under **Session › Data mapping ›
   Vector fields** with the reason.
3) Naming mismatch: vectors are present but not discoverable (not `<field>_<basis>` after an `X_<basis>` embedding in the file with the same number of columns; e.g. `velocity_umap_2d` beside a bare `X_umap` with no `X_umap_2d`, which must be named `velocity_umap`).
4) Dimension mismatch: you only have 2D vectors but you’re looking at 3D (or vice versa).

**How to confirm**
- Open **Session ›
  Data mapping › Vector fields**, which lists every `obsm` array that fits an
  embedding and what is bound; in a notebook, `viewer.data_mapping["vectorFields"]`
  lists the bindings. See {doc}`13_data_mapping` and {doc}`05_jupyter_tutorial`.
- In Python, print `adata.obsm.keys()` and look for `<field>_<basis>` entries such as `velocity_umap` beside `X_umap`.

**Fix**
- Bind the array to its embedding under **Session › Data mapping › Vector fields**.
- Name the vector arrays by the supported convention and open the dataset again.
- Switch to the dimension that actually has vectors (2D vs 3D).

For overlay behavior and deeper diagnostics, see:
- {doc}`../i_vector_field_velocity/index`
- {doc}`../i_vector_field_velocity/07_troubleshooting_velocity_overlay`

---

### Symptom: “A link says the folder holds no `datasets.json`”

**Likely causes (ordered)**
1) Wrong repository path (pointing at another folder than the catalog folder).
2) Missing `datasets.json` (you didn’t write/commit it).
3) The files are not on the repository's default branch, but the shorthand omitted `@branch`.
4) Corporate network blocks `raw.githubusercontent.com`.

**How to confirm**
- The notification's **(i)** names the exact folder Cellucid read:

  ```text
  https://raw.githubusercontent.com/<owner>/<repo>/<branch>/<path>/ holds no datasets.json, so it is not a dataset catalog. …
  ```

- Open that folder's `datasets.json` in a browser tab. If it 404s there, the path or branch is wrong.

```{figure} ../../../_static/screenshots/data_loading/fail-github-catalog-not-found.png
:alt: The failed job Opening theislab/cellucid-annotation with its (i) open: the linked data could not be opened because the GitHub folder holds no datasets.json, after a repository path rather than its catalog folder was opened.
:width: 664px

One wrong path: one failed job, whose **(i)** says *The linked data could not be
opened: … holds no datasets.json, so it is not a dataset catalog. …*, with the
raw error after *Details:*. The folder it names is the exact request that failed.
```

**Fix**
- Write and commit `datasets.json` in the catalog folder
  ({doc}`07_file_format_expectations`).
- Or link to one file or Zarr store folder directly; it needs no catalog.
- Shorthand without `@branch` reads the repository's default branch; use
  `owner/repo@branch/path` for another branch.
- If blocked, use server mode or a different network.

Compare your repository with the known-good reference repository in
{doc}`11_custom_dataset_repository`, then see {doc}`02_local_demo_tutorial`.

---

(troubleshooting-host-failing)=
### When a data host is down

A link's data lives on someone else's host (CELLxGENE's Census bucket, NCBI
GEO, Zenodo, Figshare, Hugging Face, GitHub, Dropbox, Google Drive,
OneDrive, any web address), the sample catalog on GitHub Pages, and a
served dataset on `cellucid serve` or a notebook's server. When the host
does not give what was asked for, Cellucid says **whose** problem it is,
names the provider and its host, and gives the status, in the same words
wherever you meet it (the panel over the empty viewer, a notification, the
sample list's notice). Over the empty viewer it offers **Try again**
first where asking again may help; when another dataset stays on screen,
the notification says the same and **Open** in the **Link or server** bar
asks again. The requests it made, each asked again before it gave up, are
under **Details**, or behind the **(i)** of a job's card.

| The message starts | Whose problem | What to do |
|---|---|---|
| `<provider>` (`<host>`) is not answering (HTTP 500, 502, 503, 504 or 408) … a problem on `<provider>`'s side | The host fails on its own side: an outage | Nothing on your side changes it: **Try again** later |
| … is limiting requests from this network (HTTP 429) … Try again in 30 s, as `<provider>` asks | The host's own rate limit for your network (on a shared network, others' requests count too) | Wait the time it names (or a few minutes), then **Try again** |
| … is refusing requests from this network for now (HTTP 403) …, which it gives everyone | A host that serves everyone (GEO, the CELLxGENE Census), or one that answered you before, now refuses: an outage, or a block after many requests | **Try again** later; from another network it may open at once |
| `<host>` refused … (HTTP 401 or 403): it is private or deleted, or the link has expired | The link's permissions, not a fault | Ask its owner for a public link (or sign in, for Google Drive and OneDrive) |
| … was not found at `<host>` (HTTP 404 or 410) | The link or record does not exist, or it moved | Check the link, or ask its owner |
| This computer is offline … the connection on this side | Your connection | Connect, then **Try again** |
| This browser holds only part of … (or no copy of …), and this computer is offline (or its host does not answer) | The dataset is read from this browser's copy, which does not hold what you asked for ({ref}`open-link-with-no-network`) | Connect, then choose it again |
| `<host>` gave no answer …, and neither did the other hosts asked in the last minute: most likely this computer's connection | Hosts of unrelated sites that answered before all went silent at once, and none answered since | Check the connection (or the network in between: a VPN, a proxy), then **Try again** |
| `<provider>` (`<host>`) is not answering this site: no answer arrived | No answer a web page may read: the host's outage, a block of your network, or your connection | **Try again** later, or from another network |

Any other message is Cellucid's own refusal of what it read (a format it
does not read, a store that breaks its format) and says what to do; quote
its *Details* if you report it.

**How to check a host yourself.** Open the address the message names (or
the provider's status page) in a tab: the same error there is the host's.

**GEO/NCBI outages.** NCBI's file service behind GEO
(`ftp.ncbi.nlm.nih.gov/geo/`) fails now and then for minutes to hours. On
2026-10-31 it answered HTTP 500 for every file under `/geo/` from 16:47 CET,
then came and went for hours, while its folder listings still answered,
with no files or only some. Cellucid asks NCBI before it says a GEO file is
missing (the series' `filelist.txt`, or one byte of `geo/README.txt`), so
an outage is said as NCBI's:

```text
NCBI GEO (ftp.ncbi.nlm.nih.gov) is not answering (HTTP 500, a server error) for
GSE350831_Flex_pilot_paper_annotated_bbknn.h5ad: a problem on NCBI GEO's side, not with
the link or with Cellucid. It usually passes; try again later.
```

To confirm, open `https://ftp.ncbi.nlm.nih.gov/geo/README.txt`: a page
reading "Server error!" (HTTP 500), or any 5xx or 403, means NCBI's file
service is down; the README's text means NCBI answers again.

---

### Symptom: “Google or Microsoft sign-in does not open, or does not finish”

The sign-in step sits under the **Link or server** bar and in a notification
({doc}`16_private_drive_onedrive`).

- **"The browser blocked … sign-in window."** Allow pop-ups for the site
  (the address bar's pop-up icon; in Safari also **Settings → Websites →
  Pop-up Windows**), then click the button again.
- **The line keeps saying "Finish in the window that opened."** The sign-in
  window was closed, or is behind other windows. Cellucid is not told when a
  window it opened closes, so the step keeps its button, on the line and in
  the notifications: click it again and the window opens again. A sign-in
  you finish in the first window still counts.
- **Google's window shows "Continue to Google".** Google's sign-in and file
  picker run in a window of Cellucid's own, and Google opens its sign-in from
  there in a window of Google's; a browser allows that only inside a click
  on that window, so click **Continue to Google**
  ([the Google sign-in window](16_private_drive_onedrive.md#the-google-sign-in-window)).
- **"Google's sign-in window was closed before it finished."** Google's own
  window, the one **Continue to Google** opens, was closed before Google
  answered. Click the button again. If Google said "Access blocked", see
  the Workspace item below.
- **"Google's sign-in window did not answer."** Cellucid's window opened and
  did not load: close it and click the button again.
- **"No sign-in window opened for Cellucid inside this page"** or **"Google's
  sign-in window did not reach Cellucid inside this page."** Cellucid runs
  inside another page (a notebook, a viewer pane) that blocks pop-ups or
  keeps the windows it opens to itself, as a cross-origin isolated page
  does. Allow pop-ups, or open Cellucid in its own tab, such as
  app.cellucid.com.
- **The sign-in window says "This window cannot reach the Cellucid page that
  opened it."** The page that opened it was closed or reloaded, or is
  embedded in a page that keeps its windows from it. Close the window and
  open the file in Cellucid in its own tab.
- **"Google Drive works on a local Cellucid server only on its default port,
  8765."** Google answers only the addresses Cellucid registered, port
  included, for public and private files. Start `cellucid serve` without
  `--port`, or open the file on app.cellucid.com.
- **"Google Drive works in a notebook viewer only on port 8765."** A
  browser-tab viewer from Python (`AnnDataViewer`) serves on 8765 unless
  another server holds it, and then on the next free port (it prints a note). Stop the server holding 8765 (an earlier
  viewer: `viewer.stop()`; `cellucid serve`) and show the data again, or open
  the file on app.cellucid.com.
- **"Google Drive works on app.cellucid.com, not on …"** The page is on
  another computer's address or another site. Open the file on
  app.cellucid.com.
- **"Microsoft sign-in needs https:// or this computer's own address."** The
  page is plain `http://` on another computer's address, which Microsoft and
  the browser refuse for a sign-in. Open app.cellucid.com.
- **"Microsoft sign-in cannot reach Cellucid inside another site's page."**
  The browser keeps a page embedded in another site (a notebook at
  `localhost` showing a viewer at `127.0.0.1`) apart from Microsoft's sign-in
  window. Open Cellucid in its own tab, such as app.cellucid.com.
- **"Google Drive is not configured on this site yet"** or **"Signing in to
  Google / Microsoft is not configured on this site yet."** The site you use
  has no Google or Microsoft registration: a copy of the app hosted elsewhere
  never has one ({doc}`16_private_drive_onedrive`). Open the link on
  app.cellucid.com, or download the file and open it with **Open…**.
- **"Your organization (…) lets only an administrator approve Cellucid"**
  (Microsoft said "Need admin approval", `AADSTS90094`, `AADSTS90095`,
  `AADSTS65001`). Your work or school account's organization approves apps
  itself. Ask your IT administrator, with the steps in
  [Work and school accounts](16_private_drive_onedrive.md#work-and-school-accounts-administrator-approval)
  (the line under the bar links them), or click **Use another account** and
  sign in with a personal Microsoft account.
- **"Microsoft sign-in ended without Cellucid's permission"** (`AADSTS65004`).
  You declined Cellucid's request, or left Microsoft's "Need admin approval"
  page with "Return to the application without granting consent", which
  Microsoft reports the same way. Click **Sign in again** and accept, or see
  the previous item.
- **"Your organization lets only the people it assigned use Cellucid"**
  (`AADSTS50105`), or **"Your organization's sign-in policy does not let this
  browser or device sign in to Cellucid"** (Conditional Access, `AADSTS53003`).
  Ask your IT administrator, or use **Use another account**.
- **"Microsoft does not accept this site's sign-in (AADSTS…)"** or **"Google
  does not accept this site's sign-in (…)"**. The site's registration does not
  match the page (a redirect address, the client): open Cellucid at
  app.cellucid.com.
- **"Your Google Workspace administrator does not allow Cellucid for this
  account"**, or Google's window said **"Access blocked"**. Your organization
  restricts third-party apps. Click **Use another account** (a personal Google
  account works), or ask your administrator, with the steps in
  [Google Workspace accounts](16_private_drive_onedrive.md#google-workspace-accounts-administrator-approval).
- **"You declined Cellucid's request to read the Google Drive files you choose
  for it."** Click **Sign in again** and allow it.
- **"Google sign-in expired" or "Microsoft sign-in expired".** Click **Sign in
  again**; the reads that waited go on.
- **"Google Drive sends this file only with a Google sign-in for now"**, or a
  read failing with **"Google Drive is not sending this file to this browser
  without a Google sign-in for now"**. The file is public, but Google is
  holding back downloads without a sign-in from your network, after many of
  them (it answers them with an "unusual traffic" page that the browser does
  not let Cellucid read), for up to about an hour. Signing in avoids it:
  click **Sign in to Google**, **Continue to Google** in the window that
  opens, and **Select** the file in Google's picker, and it is read with
  your sign-in (signed in already, opening the file again asks for the
  picker alone). Or wait and open it again
  ({doc}`16_private_drive_onedrive`). On a shared lab or university network,
  other people's downloads count too, and an address released from a hold is
  held again sooner (after some 30 MB). To publish a dataset for everyone,
  use Zenodo, Figshare, Hugging Face or GitHub, which need no sign-in.

---

### Symptom: “Remote server connect fails / CORS blocked / mixed content”

```{figure} ../../../_static/screenshots/data_loading/fail-remote-server-unreachable.png
:alt: The failed job of opening a server address with its (i) open: the Cellucid server could not be reached because nothing readable came back, the connection may have failed or the address may not hold Cellucid data, and what to check.
:width: 652px

Connecting to a port with nothing listening on it. Cellucid deliberately names
*both* possibilities, because a failed connection and a wrong address are
indistinguishable from the browser's side.
```

**Likely causes**
- Wrong URL (host/port mismatch) — this and a dead server produce the same
  message.
- You pasted the **Viewer URL** into the **Link or server** bar. Its `?…`
  query makes the bar open it as a link to data, not as a server; type the
  **Local URL** the banner prints (`http://127.0.0.1:8765`), `127.0.0.1:8765`
  or just the port.
- Server is bound to `127.0.0.1` on a remote machine, but you’re trying to access it directly.
- The Cellucid page is HTTPS and the address is `http://`, which Cellucid
  refuses before the browser does:
  `An HTTPS Cellucid page requires an explicit HTTPS remote server URL`.

**How to confirm**
- Check server banner output and copy the exact viewer URL printed by the server.
- Visit the health endpoint — it separates the two causes the message cannot:

  ```text
  http://127.0.0.1:8765/_cellucid/health
  ```

  JSON back means the address was wrong; nothing back means the server is not
  running or not reachable.

**Fix**
- For remote machines: use an SSH tunnel (recommended): {doc}`04_server_tutorial`
- Keep the server bound to `127.0.0.1` and access via `http://localhost:<port>` through the tunnel.

**Reassurance**

A failed connection does not throw away what you already had. The dataset that
was open stays open, and the control returns to its unconnected state:

```{figure} ../../../_static/screenshots/data_loading/keep-dataset-after-failed-connect.png
:alt: The whole Cellucid window after a server address with nothing behind it was opened: the Pancreas sample is still drawn and still named in the Dataset box, and one error notification sits in the lower right.
:width: 1440px

After a refused connection the previous dataset is untouched — same points, same
summary, same fields. Only the notifications changed. You can correct the
address and try again without reloading the page.
```

---

## When to stop debugging and switch workflows (high leverage)

If you hit one of these, switching workflows saves time:

- **Large `.h5ad` on a remote machine** → serve it from there over an SSH tunnel.
- **GitHub too large / blocked** → write the dataset as a Zarr store folder, switch to server mode, or host the files on an accessible HTTP server.
- **File picker blocked** → switch to server mode.

---

## What to include when asking for help (so others can debug quickly)

Copy/paste:
- your loading path (H5AD / Zarr ZIP / Zarr folder / link / server / GitHub)
- approximate dataset size: `n_cells`, `n_genes`
- browser + OS
- any console error text
- for server mode: the exact `cellucid serve ...` command and the printed URL

---

## Related pages

- Loading options map: {doc}`01_loading_options_overview`
- Local file picker: {doc}`03_browser_file_picker_tutorial`
- Server mode: {doc}`04_server_tutorial`
- Publishing a dataset catalog: {doc}`02_local_demo_tutorial`
- Complete custom repository reference: {doc}`11_custom_dataset_repository`
- Dataset identity: {doc}`06_dataset_identity_why_it_matters`
- Vector fields overlay: {doc}`../i_vector_field_velocity/index`
