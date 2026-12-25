# CLI (`cellucid`)

The `cellucid` command-line interface is a **single entry point** for common workflows.

Its commands:
- `serve`, which serves any file or folder Cellucid reads
- `replay`, which applies a saved history again on another file and writes the
  results into a folder
- `mcp`, a local MCP server that lets an AI app on this computer (Claude
  Code, Claude Desktop, Codex and others) work in a viewer ({doc}`mcp`)

If you prefer Python APIs, see {doc}`server` and {doc}`jupyter`.

---

## Fast path (beginner-friendly)

```bash
# Serve an AnnData file or store (format detected)
cellucid serve /path/to/data.h5ad --dataset-name "My dataset" --dataset-id my-dataset
cellucid serve /path/to/data.zarr --dataset-name "My dataset" --dataset-id my-dataset
cellucid serve /path/to/data.zarr.zip --dataset-name "My dataset" --dataset-id my-dataset
```

---

## Command reference

### `cellucid --version`

```bash
cellucid --version
```

### `cellucid serve`

```bash
cellucid serve <data_path> [--port 8765] [--host 127.0.0.1] [--no-browser] [--quiet] [--verbose] [dataset and launch options]
```

`<data_path>` can be:
- `.h5ad` file
- Zarr store folder (Zarr v2 with `.zgroup`, or v3 with `zarr.json`), AnnData,
  MuData or SpatialData
- zipped Zarr store (`.zip`, for example `data.zarr.zip`)
- `.h5mu` file
- `.loom` file
- 10x Cell Ranger `.h5` file, or a Cell Ranger `outs/` folder
- Xenium output folder (`experiment.xenium` with `cell_feature_matrix.h5` and
  `cells.csv.gz`)
- MatrixMarket folder (a `.mtx[.gz]` file, whatever its name: `matrix.mtx.gz`,
  GEO's `GSM4567_matrix.mtx.gz` or `GSE158055_covid19_counts.mtx.gz`, with its
  `barcodes` and `features` or `genes` lists)
- R object: `.rds`, `.rda`, `.RData`, `.Robj`, gzipped or not (`.rds.gz`)

Cellucid's own files are not datasets, and are refused before anything is
served with the sentence the web app says for them (the registry's
`cellucidFiles`): a `.cellucid-session` file is the history of one dataset
(open it in the web app, where its dataset opens with it, or read it with
`cellucid.read_session()`), and a `.cellucid-library` file holds datasets of
the web app's My datasets (import it there).

An h5Seurat file is not opened, so it is refused before anything is served,
with the route that converts it: in R, read it with
`SeuratDisk::LoadH5Seurat()` and save it with `saveRDS()`, then serve the
`.rds` (or show the object with `cellucid::cellucid_view()`). A gzip-compressed
copy of a file read in parts (`.h5ad.gz`, `.loom.gz`, `.h5.gz`, `.h5mu.gz`, as
GEO ships many) is refused too, with how to decompress it (`gunzip`): a served
file is read in parts, which a gzip stream has none of. The web app itself
opens such a copy from a link or from this computer, reading it whole once.

A file written by `cellucid.prepare()` declares its own name and id, so
`cellucid serve pbmc_cellucid.h5ad` needs no `--dataset-name`/`--dataset-id`;
any other dataset is named after its file (its id the file's name without the
extension) unless they name it. A file
`prepare()` wrote is served as it is on disk, and the viewer reads it itself
with HTTP range requests; any other AnnData, MuData, Loom or 10x file (or
`outs/` folder) is served as a Zarr store in priority order, made from the file
as the viewer reads it and holding what the viewer presents from the file
itself; an R object or a MatrixMarket folder is served as it is and read
once from the start.

#### Options

| Option | Meaning | Notes |
|---|---|---|
| `--port, -p` | Port to bind | Use a different port if 8765 is busy; `--port 0` takes any free port |
| `--host, -H` | Host to bind to | Default `127.0.0.1`, which no other machine can reach. `0.0.0.0` accepts connections on every interface, which is what a compute node needs when a tunnel terminates on a different machine such as a cluster login node. A non-loopback bind has no authentication: every user who can reach the port reads the dataset |
| `--allowed-host HOST` | Extra exact `Host` name this server answers to, and accepts notebook viewer pages from; repeat per name | Needed only behind a reverse proxy; one bare DNS name or IP address, no port, scheme, or wildcard |
| `--cache-bytes BYTES` | Bytes a store served in priority order keeps of what it makes (renumbered genes), least recently used first out | Default a 64th of the memory this process may use; `0` keeps nothing; `serve_anndata(cache_bytes=)` and `cellucid-r`'s `cache_bytes` alike |
| `--no-browser` | Don’t auto-open a browser tab | Helpful on remote servers |
| `--quiet, -q` | Minimal output | Mutually exclusive with `--verbose` |
| `--verbose, -v` | Debug logging | Useful for troubleshooting; also prints the traceback for any failure |
| `--no-web-ui` | Serve the data endpoints without the web app | For machines with no outbound network access |
| `--web-source-url URL` | Where the web app is downloaded from | without it `https://app.cellucid.com` |
| `--web-cache-dir PATH` | The folder the web app is kept in | without it this user's cache folder |
| `--latent-key KEY` | The `obsm` latent space (scVI, PCA) the outlier filter measures in | never a 2D/3D layout; without it the file's own `latentKey`, else none (the filter waits for one in Data mapping) |
| `--centroid-min-points N` | The fewest cells a category needs for the outlier filter to measure it | without it the file's own `centroidMinPoints`, else 10; stored quantiles written for another number are computed again in the browser |
| `--dataset-name NAME` | Set the display name | Defaults to the store's `uns['cellucid']['name']`, else the file's name |
| `--dataset-id ID` | Set the stable dataset identifier | Defaults to the store's `uns['cellucid']['id']`, else the file's name without its extension |
| `--obs-key KEY` | Show this `obs` column; repeat per column, in order (the columns Cellucid writes into the data later follow them) | every column is shown when omitted |
| `--vector-field-default FIELD_ID` | The vector field the overlay opens on: `<field>` of an `obsm['<field>_<basis>']` array drawn over `X_<basis>` (`velocity` for `velocity_umap`) | |
| `--modality NAME` | The modality a multimodal dataset (a MuData) opens on | without it the file's own `modality`, else the first gene-expression modality; refused for an AnnData, which has one feature space |
| `--embedding-1d`, `--embedding-2d`, `--embedding-3d KEY[:COLUMNS]` | The `obsm` array (and 0-based columns) of a dimension slot | |
| `--normalize-embeddings`, `--no-normalize-embeddings` | Scale every embedding into the viewer's coordinate range, or show the coordinates the store holds | without either, the file's own `normalizeEmbeddings`, else scaled |
| `--knn KEY` | The `obsp` matrix drawn as the neighbor graph, usually `connectivities` | read only when a view draws it |
| `--var-gene-id-column COLUMN` | The `var` column (`raw.var` with `--expression raw`) whose values name the genes | the var index when omitted |
| `--expression X\|raw\|layer:NAME` | Where gene expression is read | |

Every AnnData launch option is checked against the store's metadata before the
server binds — a named `obsm`, `obsp`, layer, or column must exist — and handed
to the viewer as a launch default. An option left out is taken from the store's
own `uns['cellucid']['defaults']`, else the viewer applies its default rule
({doc}`../../../web_app/b_data_loading/13_data_mapping`). For a format only the
browser reads (an R object, Loom, a 10x file or folder, a MatrixMarket folder),
the server checks each option's form only (an embedding's columns against its
dimension), and the viewer checks it against the data when it opens it.

A flag overrides the store's own `uns['cellucid']['defaults']` for this server
only; the file is not changed.

---

### `cellucid replay`

```bash
cellucid replay <session> <data_path> [--out FOLDER] [--history NAME] [--branch NAME] [--mapping FILE] [--folder PATH] [--web-source-url URL] [--web-cache-dir PATH] [--quiet] [--verbose]
```

Applies the steps of a `.cellucid-session` file again, by name, on another file
or folder, without a window, and writes the new session, its methods text, every
analysis's table and plot, the figure and `replay report.csv` into `FOLDER`
(`cellucid-results`): {ref}`what a replay does and writes <history-replay-code>`.
It needs a Chrome, Edge or Chromium on this computer (`CELLUCID_BROWSER` names one),
and is {func}`~cellucid.replay` in Python.

- `--history`, `--branch`: which history of the file and which of its branches,
  by name or id (the history it shows, its main branch);
- `--mapping FILE`: a JSON file of the names this dataset has in place of recorded ones;
- `--folder PATH`: where a file is that a step names by its path, such as the
  reference cells were mapped onto (repeat it for more). The dataset's own folder is
  looked in first, and no other file is read.

The summary goes to stdout. The exit status is 0 when every step matched, 3 when
the results were written but a step did not match, and 1 when nothing could be
replayed. So over many samples:

```bash
for sample in donors/*.h5ad; do
  cellucid replay workflow.cellucid-session "$sample" --out "results/$(basename "$sample" .h5ad)" || echo "$sample: look at its replay report"
done
```

---

### `cellucid mcp`

```bash
cellucid mcp [--open PATH | --viewer NAME] [--headless] [--summaries-only] [--folder PATH ...] [--tools all|short] [--port N] [--no-browser] [--web-source-url URL] [--web-cache-dir PATH] [--verbose]
```

A local MCP server over stdio for an AI app on this computer (Claude
Code, Claude Desktop, Codex and others); the app starts it ({doc}`mcp`,
{doc}`../../d_viewing_apis/18_local_agents_mcp`). Its start turns agent
access on: it makes the agents folder in your user cache, into which viewers
then publish themselves; before it has run, no viewer writes anything for
agents.

- no option: drive the newest viewer open on this computer (`cellucid serve`,
  a notebook's `show_anndata`, a script's `AnnDataViewer`, R's
  `cellucid_view()` or `cellucid_serve()`), found again whenever the one it
  drives stops or its page closes while another viewer's is open;
- `--viewer NAME`: drive the viewer with this dataset id, dataset name or
  viewer id;
- `--open PATH`: serve this file or folder in a viewer of its own and open
  it in the browser (`--no-browser`: print its address on stderr; `--port`:
  its port, and for a file opened beside it the next free one); the viewer
  stops with the server;
- `--headless`: open no window: show the viewer's page in an unseen
  Chrome, Edge or Chromium of this computer, which needs no screen or GPU and
  ends with the server ({ref}`without-a-window`). `CELLUCID_BROWSER` names the
  browser to use; a computer with a screen and none of them shows the page in
  your browser;
- `--folder PATH ...`: the folders the agent may open datasets from, by path or
  by name alone, and write results into, the results into `cellucid-results` in the first
  ({ref}`folders-an-agent-may-use`); without it, the folder the AI app works in,
  and a file you name is looked for in your downloads, documents and desktop too;
- `--summaries-only`: agents see names and summaries only of every dataset they
  work on, from the first call, until you turn it off for one in its window. A file
  written for you still holds every value ({doc}`../../d_viewing_apis/18_local_agents_mcp`);
- `--tools all` or `--tools short`: the tools the app is told of. Without it, all
  for an app that says it searches its tools (Claude Code), and for any other a
  short list with two tools that find and call the rest.

The agent opens any other file itself, by the path you name (`cellucid_open`), and
so a sample by its name, a link or an accession.

stdout is the MCP channel; everything the command says goes to stderr.

## Startup output

Startup runs **four numbered steps**: `[1/4] Detecting format`,
`[2/4] Reading metadata`, `[3/4] Checking launch choices`, `[4/4] Starting
server`. The transcript is in {doc}`../../../web_app/b_data_loading/04_server_tutorial`.

Steps 1 to 3 read metadata only, never an array, so they take about the same
time on an atlas as on a small file. Step 2 prints the cell and gene counts and
the `obsm`, `obs`, `obsp`, and `layers` entries of an AnnData or MuData (for a
format only the browser reads it prints `Contents: read by the browser when it
opens the data`); step 3 prints each launch choice it accepted.

### `Embeddings`: which `obsm` key each dimension came from

`--embedding-1d`, `--embedding-2d`, and `--embedding-3d` name the array of a slot,
optionally with 0-based columns (`--embedding-2d X_pca:0,1`). Every other slot
follows the default rule: `X_umap_1d`, `X_umap_2d`, and `X_umap_3d` each fill
their own slot, and when an object declares none of them, the first 1- to
3-column UMAP under a conventional name — `X_umap` (what `sc.tl.umap()` writes),
`X_UMAP` (the same name in capitals), `X_wnn.umap` or `X_ref.umap` (a Seurat
object's) — fills the slot of its own column count. When neither
fills any slot, the viewer makes a deterministic best guess from the other
`obsm` arrays and reports it as guessed. Nothing is renamed and the object is
not modified. When nothing can be plotted (a count matrix, an empty `obsm`),
the viewer opens the dataset with nothing drawn, to an empty view that lists
every `obsm` entry and why it was not used, and computes an embedding on
request.

## `--knn KEY`

Names the `obsp` matrix the viewer draws as the neighbor graph. Without it the
viewer draws `obsp['connectivities']` when the store has one. Either way the
graph is read the first time a view draws edges, never at startup.

Naming a matrix the store does not carry is an error before the bind, not
silence — compute it with `sc.pp.neighbors(adata)` first, or drop the flag. A
matrix that is not symmetric, such as `obsp['distances']`, is refused by the
viewer with that reason, never symmetrized.

The Python equivalent is the keyword-only `knn_key="connectivities"` on
{func}`~cellucid.serve_anndata`, {func}`~cellucid.show_anndata`,
{class}`~cellucid.AnnDataViewer`, and {class}`~cellucid.AnnDataServer`; see
{doc}`server`. {func}`~cellucid.prepare` stores one graph,
`obsp['connectivities']`, from its own `connectivities=` argument; the viewer's
default rule finds it without `--knn`.

---

## Practical workflows

### Remote server (HPC) via SSH tunnel

On the remote machine:

```bash
cellucid serve /path/to/data.h5ad --dataset-name "My dataset" --dataset-id my-dataset --no-browser --host 127.0.0.1 --port 8765
```

On your laptop:

```bash
ssh -L 8765:127.0.0.1:8765 user@remote
```

Then open the Viewer URL the banner printed:
- `http://127.0.0.1:8765/?viewer=true&viewerId=…&viewerToken=…&anndata=true`

Always copy the exact Viewer URL from the server banner: its `viewerId` and
`viewerToken` open the page's viewer channel, which `cellucid mcp` drives
({doc}`mcp`). `http://127.0.0.1:8765/?anndata=true` opens the same dataset
without it.

### Serving from an HPC compute node

A tunnel to a cluster terminates on the login node, and the login node opens the
second connection to the compute node. The server therefore has to accept a
connection that does not come from its own machine:

```bash
# on the compute node
cellucid serve /path/to/data.h5ad --dataset-name "My dataset" --dataset-id my-dataset \
    --host 0.0.0.0 --no-browser
```

```bash
# on your laptop
ssh -N -L 8765:<compute-node>:8765 <username>@<login-node>
```

Open the **loopback** Viewer URL the banner printed. Full treatment — Slurm
batch jobs, `tmux`, port choice, large objects on shared storage, and the tunnel
failure table: {doc}`../../d_viewing_apis/17_hpc_slurm_and_compute_node_serving`.
Tunnels in general, including firewalls, JupyterHub, and cloud VMs:
{doc}`../../d_viewing_apis/12_remote_servers_ssh_tunneling_and_cloud`.

### What the banner prints for a wildcard bind

`0.0.0.0`, `::`, and an empty host name every interface rather than one address,
and no browser can open any of them, so none is ever printed as a URL. The
banner reports the loopback origin as **Local URL** and **Viewer URL**, and adds
a second block when the machine has a hostname that means something outside it:

A wildcard bind prints the loopback origin plus the machine's own name; see {doc}`../../d_viewing_apis/12_remote_servers_ssh_tunneling_and_cloud`.

An IPv6 literal is bracketed as a URL requires, so a `--host ::` bind prints
`http://[::1]:8765`. Through a tunnel, the loopback URL is the one to open: the
tunnel's near end is on your own laptop. The `Machine URL` block is for clients
already on the same network, and it is absent when the machine's hostname
resolves only to loopback.

---

## Exit codes

- `0`: success (or help text)
- `1`: error (e.g., path not found, format not detected)
- `130`: interrupted by user (Ctrl+C)

## What a failure prints

The last line always begins `Error:` and carries the whole message — what
failed and what to change. Conditions you can correct (a missing flag, a taken
port, an unbindable host, an input that is not a dataset, an optional package
that is not installed) print that line and nothing else.

A Python traceback above the `Error:` line means Cellucid itself failed; that
line then names the issue tracker and asks you to include the traceback. Add
`--verbose` to see the traceback for any failure.

### A missing import names the condition it actually is

An import that fails is not one condition, and the advice differs:

| Condition | What the `Error:` line says |
| --- | --- |
| The distribution is not installed in this environment | `pip install <distribution>`, using the name that installs it rather than the name it imports as |
| The module imported, but a name Cellucid needs is not in it | `pip install --upgrade <distribution>` — installing the same version again would repeat the failure |
| A standard-library module this interpreter cannot provide | The running Python version, the interpreter's own path, and the Python range this Cellucid declares. No `pip` command, because no package installs a standard-library module |

---

## Troubleshooting

### Symptom: “… is not a file Cellucid opens” or “… is not a folder Cellucid reads”
Fix:
- Provide a path that is:
  - a file whose name a format names (`.h5ad`, `.zip`, `.h5mu`, `.loom`, `.h5`,
    `.rds[.gz]`, `.rda[.gz]`, `.RData[.gz]`), or
  - a Zarr store folder (with `.zgroup` or `zarr.json` at its root), or
  - a Cell Ranger `outs/`, Xenium or MatrixMarket folder.

### Symptom: “This is an h5Seurat file (SeuratDisk), which Cellucid does not open”
Fix:
- In R: `seu <- SeuratDisk::LoadH5Seurat(path)`, then
  `saveRDS(seu, "object.rds")`, and serve the `.rds`.

### Symptom: “Permission denied” / “Address already in use”
Fix:
- Choose a different port: `--port 9000`.

---

### Symptom: “`zsh: command not found: cellucid`”
Fix:
- Ensure the package is installed in the current environment: `pip install cellucid`
- If you’re inside a virtualenv/conda env, activate it before running `cellucid`.
- `python -m cellucid` is the same command (`python -m cellucid serve data.h5ad`), for an environment whose commands are not on the path.

---

### Symptom: “The server is reachable but the browser didn’t open”
Fix:
- Remove `--no-browser`.
- Or open the printed URL manually.

---

### Symptom: “I need to share this with someone else on my network”
Fix (with caution):
- Bind to `--host 0.0.0.0` and ensure firewall rules are appropriate.
- A non-loopback bind has no authentication: everyone who can reach the port
  reads the dataset.
- Prefer SSH tunneling if you only need access from your own machine.

---

### Symptom: “The browser cannot open `http://0.0.0.0:8765`”
Fix:
- `0.0.0.0` is a bind address, not a destination. Open the Viewer URL the banner
  printed — loopback for a tunnel, the `Machine URL` block from another machine
  on the same network.

---

### Symptom: “The graph is not drawn”
Fix:
- Read the `obsp:` line of step 2. A graph stored under a key other than
  `connectivities` is drawn when you name it with `--knn KEY`.
- No `obsp` entry at all means the object has no graph: compute one with
  `sc.pp.neighbors(adata)` before serving.

---

## See also

- {doc}`server` for the Python server APIs (`serve_anndata`, `AnnDataServer`)
