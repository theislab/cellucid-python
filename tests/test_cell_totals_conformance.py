"""
What a matrix's first cells add up to is said of every expression matrix
stored by gene, whoever writes it (``cellucid.prepare_data._cell_totals``).

- Every matrix of the shared conformance fixture gives the numbers it lists,
  from each form it comes in, by ``prepare()`` and by the served store. The
  fixture is a byte-identical copy of the web app's
  ``tests/fixtures/cell-totals-conformance.json``, which the web app's own
  writers and cellucid-r's are held to as well.
- They are of the cells as they were given, whatever rows they are stored in,
  and of the genes stored.
- What a file says of its own matrix is said of it as served.
"""

from __future__ import annotations

import contextlib
import json
from pathlib import Path
from typing import Any

import anndata as ad
import h5py
import mudata
import numpy as np
import pandas as pd
import pytest
import zarr
from _web_root import assert_shared_file
from scipy import sparse

from cellucid import prepare
from cellucid._anndata_files import classify_anndata_path
from cellucid._served_store import PriorityStore
from cellucid.prepare_data import _gene_major
from cellucid.prepare_data._cell_totals import CELL_TOTALS_ATTRIBUTE

pytestmark = pytest.mark.core

FIXTURE = Path(__file__).parent / "fixtures" / "cell_totals_conformance.json"
MATRICES = json.loads(FIXTURE.read_text("utf-8"))["matrices"]
FORMS = {"csr": sparse.csr_matrix, "csc": sparse.csc_matrix, "dense": np.asarray}


def _values(case: dict[str, Any]) -> np.ndarray:
    return np.asarray([[np.nan if value is None else value for value in row] for row in case["rows"]], dtype=np.float32)


def _adata(values: np.ndarray, form: str) -> ad.AnnData:
    names = [f"c{i}" for i in range(len(values))]
    return ad.AnnData(
        X=FORMS[form](values),
        obs=pd.DataFrame(index=names),
        var=pd.DataFrame(index=[f"g{i}" for i in range(values.shape[1])]),
        obsm={"X_umap": np.zeros((len(values), 2), dtype=np.float32) + np.arange(len(values))[:, None]},
    )


def _assert_said(said: object, totals: list[list[float]] | None, label: str) -> None:
    if totals is None:
        assert said is None, label
        return
    assert said is not None, label
    np.testing.assert_allclose(np.asarray(said, dtype=np.float64), np.asarray(totals), rtol=1e-12, atol=0, err_msg=label)


def _served(store: PriorityStore, path: str = "X") -> object:
    with contextlib.closing(store):
        metadata = json.loads(store.get(".zmetadata") or b"")["metadata"]
        return metadata[f"{path}/.zattrs"].get(CELL_TOTALS_ATTRIBUTE)


def test_the_fixture_is_the_web_apps() -> None:
    assert_shared_file("tests/fixtures/cell_totals_conformance.json", "tests/fixtures/cell-totals-conformance.json")


@pytest.mark.parametrize("form", FORMS)
@pytest.mark.parametrize("case", MATRICES, ids=lambda case: case["name"])
def test_prepare_and_the_server_say_what_the_first_cells_add_up_to(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, case: dict[str, Any], form: str
) -> None:
    # A few values a step, so the first cells lie across steps of the layout.
    monkeypatch.setattr(_gene_major, "PASS_ENTRIES", 5)
    adata, totals = _adata(_values(case), form), case["totals"]
    given = {"embeddings": {"X_umap": adata.obsm["X_umap"]}, "var": adata.var, "gene_expression": adata.X, "dataset_id": "totals", "dataset_name": "Totals"}
    with h5py.File(prepare(tmp_path / "prepared.h5ad", format="h5ad", **given), "r") as file:
        _assert_said(file["X"].attrs.get(CELL_TOTALS_ATTRIBUTE), totals, "prepare(), h5ad")
    _assert_said(zarr.open_group(prepare(tmp_path / "prepared.zarr", format="zarr", **given), mode="r")["X"].attrs.get(CELL_TOTALS_ATTRIBUTE), totals, "prepare(), zarr")
    _assert_said(_served(PriorityStore.of_anndata(adata.copy())), totals, "an object served")
    adata.layers["same"] = adata.X
    path = tmp_path / "picked.h5ad"
    adata.write_h5ad(path)
    # A file stored by gene shows no whole cell without a pass over it, served or picked.
    for matrix in ("X", "layers/same"):
        _assert_said(_served(PriorityStore.of_file(classify_anndata_path(path)), matrix), None if form == "csc" else totals, f"a file served, {matrix}")


@pytest.mark.parametrize("form", FORMS)
def test_the_genes_stored_are_the_ones_added_up(tmp_path: Path, form: str) -> None:
    values = _values(MATRICES[0])
    kept = [6, 1, 3]
    adata = _adata(values, form)
    given = {"embeddings": {"X_umap": adata.obsm["X_umap"]}, "var": adata.var, "dataset_id": "totals", "dataset_name": "Totals"}
    said = []
    for name, matrix in (("cut", {"gene_expression": adata.X, "gene_identifiers": [f"g{i}" for i in kept]}), ("own", {"gene_expression": FORMS[form](values[:, kept]), "var": adata.var.iloc[kept]})):
        with h5py.File(prepare(tmp_path / f"{name}.h5ad", format="h5ad", **{**given, **matrix}), "r") as file:
            said.append(file["X"].attrs[CELL_TOTALS_ATTRIBUTE])
    np.testing.assert_allclose(said[0], said[1], rtol=1e-12)


def test_each_modality_and_raw_say_their_own(tmp_path: Path) -> None:
    logged, scaled = MATRICES[0], MATRICES[2]
    modalities = {"rna": _adata(_values(logged), "csr"), "adt": _adata(_values(scaled), "dense")}
    modalities["adt"].var_names = [f"p{i}" for i in range(modalities["adt"].n_vars)]
    mdata = mudata.MuData(modalities)
    mdata.obsm["X_umap"] = modalities["rna"].obsm["X_umap"]
    with h5py.File(prepare(tmp_path / "data.h5mu", format="h5mu", data=mdata, dataset_id="totals", dataset_name="Totals"), "r") as file:
        for name, case in (("rna", logged), ("adt", scaled)):
            _assert_said(file[f"mod/{name}/X"].attrs.get(CELL_TOTALS_ATTRIBUTE), case["totals"], name)
    for name, case in (("rna", logged), ("adt", scaled)):
        _assert_said(_served(PriorityStore.of_mudata(mdata.copy()), f"mod/{name}/X"), case["totals"], f"{name}, served")
    adata = _adata(_values(logged), "csr")
    adata.raw = _adata(_values(scaled), "csr")
    _assert_said(_served(PriorityStore.of_anndata(adata), "raw/X"), scaled["totals"], "raw/X")


@pytest.mark.parametrize("form", ["csc", "dense"])
def test_what_a_file_says_of_its_matrix_is_said_of_it_as_served(tmp_path: Path, form: str) -> None:
    case = MATRICES[0]
    path = tmp_path / "said.h5ad"
    _adata(_values(case), form).write_h5ad(path)
    with h5py.File(path, "a") as file:
        file["X"].attrs[CELL_TOTALS_ATTRIBUTE] = np.asarray(case["totals"])
    _assert_said(_served(PriorityStore.of_file(classify_anndata_path(path))), case["totals"], form)
