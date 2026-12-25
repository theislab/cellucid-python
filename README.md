![Cellucid](https://raw.githubusercontent.com/theislab/cellucid-python/main/cellucid-logo.svg)

[![PyPI version](https://img.shields.io/pypi/v/cellucid.svg)](https://pypi.org/project/cellucid/)
[![Python versions](https://img.shields.io/badge/python-3.11%20%7C%203.12%20%7C%203.13%20%7C%203.14-blue.svg)](https://docs.cellucid.com/en/latest/user_guide/python_package/installation.html)
[![Documentation Status](https://readthedocs.org/projects/cellucid/badge/?version=latest)](https://docs.cellucid.com/en/latest/)
[![License: BSD-3-Clause](https://img.shields.io/badge/license-BSD--3--Clause-blue.svg)](https://opensource.org/licenses/BSD-3-Clause)

# Cellucid

**Explore and analyze single-cell data in your browser.**

Cellucid is a free, open-source web app for single-cell data. Open a count matrix or an annotated file, find cell types, compare conditions and samples, and make figures. Your files are read in the browser and are not uploaded. This package prepares AnnData for it, opens it from a notebook, a script or a server, and brings what you made there back into Python.

Never used Cellucid? [Start here](https://docs.cellucid.com/en/latest/user_guide/web_app/h_analysis/11_screenshots.html): one analysis on a built-in sample, from a
click to a table.

## Highlights

- **AnnData-first workflow** for the Scanpy ecosystem (`.h5ad` and Zarr), plus MuData (`.h5mu`, MuData Zarr), Loom, 10x Cell Ranger `.h5` and `outs/`, Xenium output folders, SpatialData Zarr stores, MatrixMarket folders and R objects (`.rds`, `.rda`), read by the browser itself
- **Cellucid-ready AnnData** (`prepare()`): one standard `.h5ad`, `.zarr` or `.zarr.zip`, laid out for fast browser reads, that you can host locally, on GitHub, on any web host, or behind a server
- **Genes + metadata overlays** optimized for interactive querying, and Density ink, a look in which overlapping cells add up instead of covering one another
- **Connectivity + dynamics**: KNN edges and animated vector fields (RNA velocity / drift)
- **Maps**: UMAPs and other maps in 2D and 3D, and tissue sections, side by side, drawn on the
  GPU; a built-in synthetic benchmark measures what your own sustains
- **Collaboration**: community annotation voting with optional GitHub sync
- **Publication export**: SVG and PDF (vector) and high-DPI PNG figures
- **Works everywhere**: web app, local/remote server, and Jupyter notebooks
- **Subsampled reading**: the viewer can open a seeded share of the cells
  (uniform, storage-aligned blocks, stratified, spatial), reading only the
  parts of the data that hold them; `cellucid.subsample_cells()` gives exactly
  the same cells in Python (and `cellucid_subsample_cells()` in R)
- **Round trip**: `viewer.pull(adata)` writes every highlight, label, score and
  gene set made in the viewer onto `obs` in one call;
  `viewer.push(adata.obs["leiden"], key="leiden_notebook")` and
  `viewer.gene_set_save(...)` send yours to the viewer; without a notebook,
  `cellucid.pull(adata, "exports/")` reads the web app's CSV, GMT, `.h5ad` and
  session exports
- **Every action is a method**: everything a person can do in the viewer --
  color, filter, highlight, rename, move the camera, run an analysis, read
  the history -- is one method of the viewer (`viewer.color_by(...)`,
  `viewer.highlight_cells(...)`, `viewer.history_get()`), generated from the
  web app's action catalog and recorded as a step of the viewer's history
- **Compute, from a notebook**: one `viewer.compute_<method>()` for each of
  Compute's methods (`viewer.compute_pca()`, `viewer.compute_umap()`, ...,
  generated from the web app's action catalog) has the viewer compute in the
  browser, from the families Prepare, Integration (batch correction), Neighbors
  and embeddings, Tissue, Clustering, Trajectory, Scores, Quality, Conditions,
  Perturbation, Cell types and Ligand-receptor, with scanpy's and Palantir's parameter names and keys
  (nothing is computed in Python); the methods, their options and keys are listed in [the methods guide](https://docs.cellucid.com/en/latest/user_guide/web_app/h_analysis/14_compute_methods.html);
  `viewer.push_embedding(...)` and `viewer.push_graph(...)` send an embedding
  or a neighbor graph of yours to the viewer, where it is shown, mapped and
  saved like one it computed
- **Sessions**: `viewer.request_session()` brings the viewer's whole history
  (session format 5) into Python as a `cellucid.CellucidSession`, and
  `cellucid.read_session(path)` reads any session file the web app saves
  (histories, branches, steps, notes, methods and pseudocode);
  `cellucid.apply_cellucid_session_to_anndata(adata, session, step=...)` plans
  the labels, highlights, fields and gene sets of any step, what Compute made
  there (QC metrics and flags, a gene selection, PCA, clusters, a UMAP, the
  neighbor graph, a trajectory, under scanpy's and Palantir's keys), its Marker genes results (as
  scanpy's `rank_genes_groups`) and its Enrichment results (as
  `uns['enrichment']`), and writes them onto an AnnData or MuData on
  `plan.apply()`, recorded in
  `uns['cellucid']['history_applied']`. What is written is tested by writing it
  to a file, reading it back and running scanpy's own calls on it
- **The same steps on the next sample**: `cellucid replay analysis.cellucid-session
  new_donor.h5ad`, or `cellucid.replay()`, applies a saved history to another file
  without a window and writes its figures, tables, session, methods text and a
  report of every step into a folder
  ([Replaying](https://docs.cellucid.com/en/latest/user_guide/web_app/m_state_history/06_sharing_and_replay.html#history-replay-code))
- **Local agents**: `cellucid mcp` lets Claude
  Code, Claude Desktop, Codex and others work on a file you name, or in a viewer open on
  your computer (a notebook's, a script's, R's), with the web
  app's tools and no API key. With `--headless` no window opens: figures, tables,
  the session and a methods text land in a folder of yours. You set the
  permissions, and every change is a
  step of your history you can stop or undo, and a dataset's "Agents see
  names and summaries only" switch applies to it too
  ([Local agents](https://docs.cellucid.com/en/latest/user_guide/python_package/d_viewing_apis/18_local_agents_mcp.html)).
  Claude, ChatGPT, Codex and others get it by
  [one button or one sentence](https://docs.cellucid.com/en/latest/user_guide/web_app/g_agents/02_use_cellucid_in_your_ai_app.html)

## Install

Cellucid requires Python 3.11, 3.12, 3.13, or 3.14. Use the dedicated
[Installation guide](https://docs.cellucid.com/en/latest/user_guide/python_package/installation.html)
to choose PyPI or GitHub based on current registry availability. To install the
active source directly from the official GitHub repository:

```bash
pip install "cellucid @ git+https://github.com/theislab/cellucid-python"
```

From PyPI:

```bash
pip install cellucid
```

The [PyPI package page](https://pypi.org/project/cellucid/) is authoritative for
which versions it holds; this README and the documentation describe the one
installed from GitHub.

## Quickstart

Try the web app (no setup):

1. Open [cellucid.com](https://app.cellucid.com)
2. Open a dataset file or folder: an `.h5ad`, a Zarr store (folder or
   `.zarr.zip`), an `.h5mu`, a `.loom`, a 10x `.h5` or `outs/` folder, a Xenium output folder, a
   SpatialData store, a MatrixMarket folder, or an `.rds`/`.rda`

Or visualize an AnnData from Python/Jupyter:

```python
from cellucid import show_anndata

show_anndata(adata)
```

An `adata` straight out of Scanpy works as written, and so does a `MuData`;
pass `dataset_name=` and `dataset_id=` to name it (otherwise it is named
`AnnData (<n> cells)`, its ID printed in one line).
The viewer reads the data itself, as each view needs it: `cellucid serve`
hands it any file or folder in place (`.h5ad`, a Zarr store, `.h5mu`, `.loom`,
a 10x `.h5` or `outs/` folder, a Xenium output folder, a SpatialData store, a MatrixMarket folder,
an `.rds`/`.rda`). An in-memory `AnnData` or `MuData`, and an AnnData, MuData, Loom or 10x file
`prepare()` did not write, are served with their cells in priority order, each
chunk made from the source as the viewer asks for it, so a subsample opened in
the viewer transfers only its cells, whatever the source's layout; expression
matrices are laid out gene-major in the background, so the viewer opens at
once, and a gene asked before the layout ends is made from what it has
laid out so far and the source for the rest.
In a notebook the viewer is a widget (`cellucid.Widget`, an anywidget) that
reaches the kernel through the notebook's own connection, so hooks, commands
and the data need no port or proxy: JupyterLab (tested end to end), Notebook
7, VS Code, Google Colab, marimo and Databricks, local or remote. The browser
loads the app from app.cellucid.com. `AnnDataViewer` is the same API in a
browser tab of its own (a script, an SSH tunnel).

Then work in the viewer and, in the next cell, bring it all back:
`viewer.pull(adata)`. Seven runnable notebooks, each with an R twin and an
"Open in Colab" badge, walk through the round trip — one line in any notebook,
pulling highlights, labels and scores back, pushing clusters and gene sets
in, the web app's exports, re-analyzing a selection, subsampled views:
[Cellucid in your pipeline](https://docs.cellucid.com/en/latest/user_guide/python_package/f_notebooks_tutorials/06_cellucid_in_your_pipeline_python_and_r.html).

To share or host a dataset, write a Cellucid-ready AnnData once. It is still a
standard AnnData, with the expression matrix gene-major, the cells in priority
order (so a subsample is the first rows of every array; `restore_original_order()`
puts a file read with anndata back in the order given), the neighbor graph in
`obsp['connectivities']` with scanpy's record of it in `uns['neighbors']` when
the source has one, and the dataset's name,
citation and launch defaults in `uns['cellucid']`, so the browser reads one
gene with one round trip and the file names itself (on a 562k-cell dataset
over a simulated 80 ms link: opened in 0.25 s, the first gene in 0.09 s; see
the specification's measured choices):

```python
from cellucid import prepare

prepare(
    "my_dataset_cellucid.h5ad",
    format="h5ad",
    data=adata,
    dataset_id="my-dataset",
    dataset_name="My dataset",
)
```

`data=` takes an AnnData or a MuData whole (a MuData is written as `.h5mu`
with `format="h5mu"`, or as MuData Zarr with `"zarr"`/`"zarr.zip"`; `pip
install "cellucid[mudata]"`); any
component passed explicitly (`embeddings=`, `obs=`, `gene_expression=`, …)
replaces that one component. A count matrix with its cells and genes is
enough: a file with no embedding opens with nothing drawn, and Cellucid
computes one.

`format` is required: `"zarr"` (a folder of small files) for GitHub, which
refuses files over 100 MB and serves many small files at once over HTTP/2;
`"h5ad"` (or `"zarr.zip"`, the Zarr store in one file) for everything else —
single-file hosts such as Zenodo, Figshare, Hugging Face, S3 or a lab server,
local files, `cellucid serve` and Jupyter. The documentation's "Which format?"
guide has the measurements.

Write it beside the source, never over it: the copy holds one expression
matrix, gene-major, with the layers you name (`layers=["spliced", "unspliced"]`), and leaves out `raw` and the other graphs. Then
`cellucid serve my_dataset_cellucid.h5ad`,
`show_anndata("my_dataset_cellucid.h5ad")`, or open the file in the web app.

## Documentation and ecosystem

- [Python package guide](https://docs.cellucid.com/en/latest/user_guide/python_package/index.html)
  and [notebook tutorials](https://docs.cellucid.com/en/latest/user_guide/python_package/f_notebooks_tutorials/index.html)
- [Complete Cellucid documentation](https://docs.cellucid.com/en/latest/)
- [Live web application](https://app.cellucid.com) and
  [web viewer source](https://github.com/theislab/cellucid)
- [R package](https://github.com/theislab/cellucid-r)
- [Official public demo datasets](https://github.com/theislab/cellucid-datasets)
- [Gene sets, networks, cell type models and gene names](https://github.com/theislab/cellucid-library)
- [Custom dataset repository examples](https://github.com/theislab/cellucid-demo-custom-datasets)
- [Community annotation repository](https://github.com/theislab/cellucid-annotation)
  and [annotation guide](https://docs.cellucid.com/en/latest/user_guide/web_app/j_community_annotation/index.html)
- [Python package issues](https://github.com/theislab/cellucid-python/issues)

## Citation

<!-- BEGIN cellucid-citation (generated from CITATION.cff in theislab/cellucid; do not edit) source-sha256=4b12f9517a20c0e915bcfc2de6ea086f219d50316be1689c96bc0b8fffecf3ca body-sha256=e721926c2b021b04737611b6e36022204b765785262b709625d933ffaeb8d42c -->
If you use Cellucid, please cite it with the version you used:

Inecik, K. *Cellucid*, version x.y.z. https://www.cellucid.com

**Cite** at the foot of the web app and `citation("cellucid")` in R give it with your version. BibTeX and other formats: [Citing Cellucid](https://docs.cellucid.com/en/latest/citing.html).
<!-- END cellucid-citation -->

## Community

- [Contributing](https://github.com/theislab/cellucid-python/blob/main/CONTRIBUTING.md)
- [Code of Conduct](https://github.com/theislab/cellucid-python/blob/main/CODE_OF_CONDUCT.md)
- [Security](https://github.com/theislab/cellucid-python/blob/main/SECURITY.md)
- [Support](https://github.com/theislab/cellucid-python/blob/main/SUPPORT.md)
- [Citation](https://github.com/theislab/cellucid-python/blob/main/CITATION.cff)

## License

BSD-3-Clause
