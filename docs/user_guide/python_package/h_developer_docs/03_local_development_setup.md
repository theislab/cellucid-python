# Local development setup

This page walks you through **setting up a development environment** for `cellucid-python` (Python package + CLI + docs).

It is intentionally detailed so that:
- first-time contributors don’t get stuck on environment issues,
- computational users can reproduce bugs reliably,
- and maintainers have a repeatable workflow.

---

## Prerequisites

Required:
- Python 3.11 through 3.14
- Git

Recommended:
- a fresh virtual environment (`venv`, `conda`, `uv`, etc.)

Optional (only if you work on notebook embedding):
- JupyterLab (the environment the project tests; Notebook 7, VS Code, Colab,
  marimo and Databricks are expected to work, see
  {doc}`../e_jupyter_hooks/03_supported_environments_matrix`)

---

## Step 0 — Choose which repo(s) you’re working on

Cellucid is split across repositories:

- **Python package** (this page): `cellucid-python/`
- **Web app** (UI/rendering): `cellucid/` (see {doc}`../../web_app/p_developer_docs/index`)

If you are changing the Cellucid-ready AnnData contract or the hooks protocol, you will likely touch both repos.

---

## Step 1 — Create an isolated environment

Using `venv`:

```bash
python -m venv .venv
source .venv/bin/activate  # Windows: .venv\\Scripts\\activate
python -m pip install --upgrade pip
```

If you use conda, choose Python 3.11 through 3.14 in a clean environment; the
rest is the same.

---

## Step 2 — Install in editable mode (dev + docs extras)

From the `cellucid-python/` folder:

```bash
python -m pip install -e ".[dev,docs]"
```

What this does:
- installs runtime dependencies,
- installs developer tooling (`pytest`, `pytest-cov`, `ruff`, `mypy`, `pre-commit`),
- installs documentation tooling (Sphinx + MyST),
- installs `mudata` through the `dev` extra, which brings the `mudata` extra
  with it: the MuData tests need it (CI installs `.[dev]`),
- installs scanpy (with its `paga` extra, for igraph): the round-trip tests run
  scanpy's own calls on what the package writes.

---

## Step 3 — Quick sanity checks

### 3.1 Import + version

```bash
python -c "import cellucid; print(cellucid.__version__)"
```

### 3.2 CLI help

```bash
cellucid --help
cellucid serve --help
```

If the CLI is slow or crashes, jump to: {doc}`05_cli_architecture_and_commands`.

### 3.3 Run tests and checks

These are the commands CI runs (`.github/workflows/test.yml`):

```bash
python -m pytest
python -m ruff check src tests
python -m mypy src/cellucid
```

If tests are missing for what you changed, see: {doc}`13_testing_and_ci`.

---

## Step 4 — Build the docs locally

From the `cellucid-python/` folder:

```bash
make -C docs html
```

CI builds with warnings as errors, which `make -C docs html` does not; run the
exact CI command before you push:

```bash
sphinx-build -W --keep-going -b html docs docs/_build/html
```

Then open:
- `cellucid-python/docs/_build/html/index.html`

Common variants:

```bash
make -C docs clean
make -C docs linkcheck
```

Doc-writing conventions live here:
{doc}`15_docs_development_and_style_guide`

---

## Step 5 — Run a viewer locally (for manual testing)

You can test with either:

### Option A: a Cellucid-ready AnnData (fastest + most representative)

1) Prepare your dataset:

```python
from cellucid import prepare
# ... call prepare("my_dataset.h5ad", format="h5ad", ...) to write a Cellucid-ready AnnData ...
```

2) Serve it:

```bash
# A file written by cellucid.prepare() names itself: no identity flags.
cellucid serve ./my_dataset.h5ad
```

### Option B: AnnData server (convenient during iteration)

```bash
cellucid serve ./data.h5ad \
  --dataset-name "Development dataset" \
  --dataset-id development-dataset
```

Both modes should open the viewer in a browser automatically (unless `--no-browser`).

---

## Step 6 — Notebook embedding (optional, but common)

Notebook embedding is a widget (`cellucid.Widget`, `jupyter/_widget.py` and
`jupyter/static/widget.js`): it needs `anywidget` where the notebook server
runs, and its messages reach the kernel between cells.

Minimal test:

```python
from cellucid import show_anndata
viewer = show_anndata(
    "path/to/data.h5ad",
    dataset_name="Development dataset",
    dataset_id="development-dataset",
)
```

If the output is empty or hooks don’t work:
1) run `viewer.debug_connection()`,
2) follow {doc}`12_debugging_playbook`,
3) see notebook architecture details in {doc}`10_jupyter_embedding_architecture`.

---

## Offline / airgapped development notes

A notebook widget needs no web generation: the browser loads the app from
`web_source_url`. The Python servers (browser-tab viewers, `cellucid serve`)
establish the configured exact web generation before binding:

- they fetch and parse `cellucid-web-assets.json`,
- download every declared object to a staging directory,
- byte-verify and atomically publish the complete generation, and
- serve it from the same origin as the dataset API.

Each startup requires source access. Select the destination explicitly with
`--web-cache-dir` or `web_cache_dir=` (see
{doc}`06_configuration_env_vars_and_logging`).

---

## Troubleshooting

### Symptom: “`pip install -e ".[dev,docs]"` fails”

Likely causes:
- conflicting packages already installed in the environment,
- old pip/setuptools,
- corporate proxy restrictions.

Fix checklist:
1) ensure you activated the correct environment,
2) upgrade pip: `python -m pip install --upgrade pip`,
3) try a fresh environment.

### Symptom: “Docs build fails with missing dependencies”

Confirm you installed the docs extras:

```bash
python -m pip show sphinx myst-nb
```

Then rebuild:

```bash
make -C docs clean html
```

### Symptom: server startup reports a web-generation failure

This means the source generation could not be fetched, verified, or published.

Fix:
- ensure access to the configured source,
- correct the exact inventory/object error reported by startup, and
- pass a writable `web_cache_dir`.
