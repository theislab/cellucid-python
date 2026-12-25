# Build, install, and packaging

This page documents how `cellucid-python` is packaged and shipped: how dependencies are defined, how versioning works, and how to build/install distributions.

If you are cutting a release, also read: {doc}`14_release_process`.

---

## Packaging model (what’s in `pyproject.toml`)

`cellucid-python` uses:
- **setuptools 83.0.0** as the exact build backend
  (`setuptools.build_meta`)
- a `src/` layout (`src/cellucid/`)
- extras for developer tooling and docs

Key sections:

- `[project]`
  - `name = "cellucid"`
  - `version = "0.9.10"` (beta) <!-- CELLUCID_VERSION -->
  - `requires-python = ">=3.11,<3.15"`
  - runtime dependencies (`numpy`, `pandas`, `scipy`, `tqdm`, `anndata`, `zarr`, `numcodecs`, `ipython`, `anywidget`)
- `[project.optional-dependencies]`
  - `mudata`: `mudata`, for building or reading a MuData (`prepare(data=mdata)`, `.h5mu` and MuData Zarr)
  - `dev`: the `mudata` extra, the oldest `pandas` and `mudata` the tests can compare with, `pytest`, `pytest-xdist`, `pytest-cov`, `ruff`, `mypy`, `pre-commit` (ruff and mypy pinned exactly)
  - `docs`: `sphinx`, `myst-nb`, theme, etc.
- `[project.scripts]`
  - `cellucid = "cellucid.cli:main"`

---

## Versioning and `cellucid.__version__`

The version is written in `pyproject.toml` and in `src/cellucid/__init__.py`
(`cellucid.__version__`), both with the `CELLUCID_VERSION` marker, so
`scripts/sweep_versions.py` and a test hold them equal. The package says its
version without reading its installed metadata: that reader takes a tenth of a
second, which every start of the command and every import would wait for.

If you are debugging a version mismatch, confirm:

```bash
python -c "import cellucid; print(cellucid.__version__); import importlib.metadata as m; print(m.version('cellucid'))"
python -m pip show cellucid
```

---

## Installing (recommended patterns)

### Editable install for development

```bash
python -m pip install -e ".[dev,docs]"
```

### “User-like” install for testing packaging

In a clean environment:

```bash
python -m pip install .
```

---

## Building distributions (wheel + sdist)

The CI release workflow uses `python -m build`.

Locally:

```bash
python -m pip install "build==1.5.0" "twine==6.2.0"
SOURCE_DATE_EPOCH=315532800 python -m build
python scripts/normalize_sdist.py dist
python scripts/validate_release.py --sdist dist
python -m twine check --strict dist/*
```

Outputs appear under:
- `cellucid-python/dist/`

The normalized source distribution has canonical archive metadata and a
one-mebibyte hard size limit. Its digest must match the downstream recipe
before the workflow uploads it. The fixed `SOURCE_DATE_EPOCH` is the earliest
ZIP timestamp (1980-01-01T00:00:00Z) and makes repeated wheel builds
byte-identical; it is archive metadata, not a claimed release date.

In Windows PowerShell, set the same process environment before building:

```powershell
$env:SOURCE_DATE_EPOCH = "315532800"
python -m build
```

To test the wheel:

```bash
python -m pip install dist/*.whl
python -c "import cellucid; print(cellucid.__version__)"
cellucid --help
```

---

## Dependency philosophy (why “extras” exist)

Cellucid has a split personality:

- As a library/CLI, it should be lightweight to install and import.
- As a docs site, it needs Sphinx + MyST + theme + notebook tooling.

So:
- runtime dependencies live in `[project.dependencies]`,
- MuData support lives in `[project.optional-dependencies].mudata`,
- docs tooling lives in `[project.optional-dependencies].docs`,
- dev tooling lives in `[project.optional-dependencies].dev`.

This keeps `pip install cellucid` usable for typical users while allowing maintainers to build docs and run QA.

---

## Troubleshooting

### Symptom: “`import cellucid` raises `PackageNotFoundError`”

Likely cause:
- the source tree is on `sys.path` without an install (no package metadata), or a broken install.

Fix:
1) reinstall: `python -m pip install -e .`
2) confirm only one `cellucid` is on `sys.path` (`python -c "import cellucid; print(cellucid.__file__)"`)

### Symptom: “`cellucid` command runs the wrong code”

Likely cause:
- multiple environments/installs on the machine,
- old `cellucid` in PATH.

Confirm:

```bash
which cellucid
python -c "import cellucid; print(cellucid.__file__)"
```

## Decisions and why

| Date | Decision | Why | Rules out |
|---|---|---|---|
| by 2026-07-31 | The public exports are imported again under `if TYPE_CHECKING:` in `cellucid/__init__.py` (`tests/test_public_api_typing_contract.py`) | The lazy module `__getattr__` erased every export to `Any` for a consumer's type checker, so `prepare(nonexistent_argument=123)` type-checked clean | Lazy exports a type checker cannot see |
