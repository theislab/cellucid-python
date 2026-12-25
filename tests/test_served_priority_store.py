"""The store a server presents for data the kernel holds, in priority order.

An AnnData object, and an AnnData file not in priority order, are served as
a Zarr store whose cells are in priority order (``cellucid._served_store``):
the layout ``prepare()`` writes, made chunk by chunk from the source. These
tests read every key of such a store and check, against direct computations:

- the rows are the source's in priority order (``obs['cellucid_original_position']``
  ranks ascending under the served seed), every element bit for bit the
  source's at those rows, read back by anndata;
- a gene-major ``X`` holds each gene's rows ascending, and
  ``varm['cellucid_prefix_counts']`` its values below every level;
- a ``k``-cell prefix of every per-cell array lies in its first chunks, so the
  bytes a subsample reads grow with ``k``, not with the dataset;
- the arrays equal those ``prepare()`` writes for the same object;
- a file in priority order is served as it is; the server publishes the store
  as a Zarr folder and answers its keys, the widget path alike.
"""

from __future__ import annotations

import contextlib
import errno
import gc
import http.client
import json
import os
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import warnings
from collections.abc import Callable
from concurrent.futures import Future
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pytest
import zarr
from _mapped_files import mapped_files
from _refusals import refused
from scipy import sparse
from zarr.core.buffer import default_buffer_prototype
from zarr.core.sync import sync

from cellucid import _scratch, _served_store
from cellucid._anndata_files import AnnDataStore, classify_anndata_path, read_into_memory
from cellucid._file_versions import path_version
from cellucid._scratch import Scratch
from cellucid._served_store import (
    SERVED_ENTRY_CHUNK_ELEMENTS,
    SERVED_PRIORITY_SEED,
    PriorityStore,
    file_order,
)
from cellucid._source_arrays import sparse_source
from cellucid.anndata_server import AnnDataServer
from cellucid.prepare_data._priority import (
    ORIGINAL_POSITION_COLUMN,
    PREFIX_COUNTS_KEY,
    CellPriority,
    prefix_levels,
)
from cellucid.prepare_data._store import EVERY_CHUNK_STORED, SLICED_CHUNK_ELEMENTS
from cellucid.subsample import _ranks


def _adata(n: int = 600, m: int = 9, *, form: str = "csr", seed: int = 3) -> ad.AnnData:
    rng = np.random.default_rng(seed)
    x = sparse.random(n, m, density=0.3, format="csr", dtype=np.float32, random_state=seed)
    # One gene stored at every cell, and one at none.
    x = sparse.lil_matrix(x)
    x[:, 0] = rng.random((n, 1)).astype(np.float32) + 1
    x[:, m - 1] = 0
    x = sparse.csr_matrix(x)
    x.eliminate_zeros()
    adata = ad.AnnData(
        X=x if form == "csr" else (sparse.csc_matrix(x) if form == "csc" else x.toarray()),
        obs=pd.DataFrame(
            {
                "cell_type": pd.Categorical(rng.choice(["a", "b", "c"], n)),
                "score": rng.random(n).astype(np.float32),
                "name": [f"n{i}" for i in range(n)],
                "flag": pd.array(rng.choice([True, False, None], n), dtype="boolean"),
            },
            index=pd.Index([f"cell-{i}" for i in range(n)], dtype=object),
        ),
        var=pd.DataFrame(
            {"symbol": [f"S{j}" for j in range(m)]}, index=pd.Index([f"g{j}" for j in range(m)], dtype=object)
        ),
    )
    adata.layers["counts"] = sparse.csc_matrix(x) * 2
    adata.layers["dense"] = x.toarray()
    adata.obsm["X_umap"] = rng.random((n, 2)).astype(np.float32)
    adata.obsm["X_pca"] = rng.random((n, 5))
    adata.obsm["sparse_feature"] = sparse.random(n, 4, density=0.2, format="csr", random_state=seed + 1)
    adata.obsm["table"] = pd.DataFrame({"u": rng.random(n)}, index=adata.obs_names)
    graph = sparse.random(n, n, density=0.01, format="csr", dtype=np.float32, random_state=seed + 2).tolil()
    graph.setdiag(0)
    graph = sparse.csr_matrix(graph)
    # Symmetric with no self-loops, as prepare() requires of a neighbor graph.
    adata.obsp["connectivities"] = sparse.csr_matrix(graph + graph.T)
    adata.uns["cellucid"] = {"id": "served", "name": "Served"}
    adata.uns["note"] = "kept"
    adata.raw = adata.copy()
    return adata


def _read(store: PriorityStore) -> tuple[ad.AnnData, dict[str, bytes]]:
    """Every key of a served store, once its matrices are laid out, and the AnnData anndata reads from them."""
    store.laid_out()
    keys = {key: store.get(key) for key in store.stored_keys()}
    assert all(value is not None for value in keys.values())
    memory = {key: default_buffer_prototype().buffer.from_bytes(value) for key, value in keys.items()}
    group = zarr.open_group(zarr.storage.MemoryStore(store_dict=memory), mode="r", zarr_format=2)
    return ad.io.read_elem(group), keys  # type: ignore[return-value]


def _same(a: object, b: object) -> None:
    if sparse.issparse(a) or sparse.issparse(b):
        assert sparse.issparse(a) and sparse.issparse(b)
        assert a.shape == b.shape and (a != b).nnz == 0
    else:
        np.testing.assert_array_equal(np.asarray(a), np.asarray(b))


def _check(served: ad.AnnData, source: ad.AnnData) -> np.ndarray:
    """``served`` is ``source`` in priority order; returns the order."""
    n = source.n_obs
    positions = served.obs[ORIGINAL_POSITION_COLUMN].to_numpy()
    assert positions.dtype == np.uint32
    order = positions.astype(np.int64)
    assert np.array_equal(np.sort(order), np.arange(n))
    ranks = _ranks(order, SERVED_PRIORITY_SEED).astype(np.int64)
    assert (np.diff(ranks) > 0).all(), "rows ascend by rank"
    want = source[order].copy()
    assert list(served.obs_names) == list(want.obs_names)
    pd.testing.assert_frame_equal(served.obs.drop(columns=ORIGINAL_POSITION_COLUMN), want.obs, check_categorical=True)
    pd.testing.assert_frame_equal(served.var, want.var)
    _same(served.X, want.X)
    for key in want.layers:
        _same(served.layers[key], want.layers[key])
    for key in ("X_umap", "X_pca", "sparse_feature"):
        _same(served.obsm[key], want.obsm[key])
    pd.testing.assert_frame_equal(served.obsm["table"], want.obsm["table"])
    _same(served.obsp["connectivities"], source.obsp["connectivities"][order][:, order])
    _same(served.raw.X, want.raw.X)
    pd.testing.assert_frame_equal(served.raw.var, want.raw.var)
    priority = served.uns["cellucid"]["priority"]
    assert (int(priority["seed"]), int(priority["specVersion"])) == (SERVED_PRIORITY_SEED, 1)
    np.testing.assert_array_equal(priority["levels"], prefix_levels(n))
    assert (served.uns["cellucid"]["id"], served.uns["note"]) == ("served", "kept")
    return order


def _check_prefix_counts(served: ad.AnnData) -> None:
    x = served.X
    assert sparse.issparse(x) and x.format == "csc"
    levels = np.asarray(served.uns["cellucid"]["priority"]["levels"])
    counts = served.varm[PREFIX_COUNTS_KEY]
    assert counts.dtype == np.uint32 and counts.shape == (x.shape[1], len(levels))
    dense = x.toarray() != 0
    for gene in range(x.shape[1]):
        rows = x.indices[x.indptr[gene] : x.indptr[gene + 1]]
        assert (np.diff(rows) > 0).all(), f"gene {gene}: rows ascending"
        for j, level in enumerate(levels):
            assert counts[gene, j] == dense[:level, gene].sum(), (gene, level)


# =============================================================================
# Objects
# =============================================================================


@pytest.mark.parametrize("form", ["csr", "csc", "dense"])
def test_an_object_is_served_in_priority_order_bit_for_bit(form: str) -> None:
    source = _adata(form=form)
    store = PriorityStore.of_anndata(source)
    try:
        served, keys = _read(store)
        _check(served, source)
        if form == "dense":
            assert isinstance(served.X, np.ndarray)
            assert PREFIX_COUNTS_KEY not in served.varm
        else:
            # In memory, a cell-major matrix is served gene-major (a gene is one range).
            _check_prefix_counts(served)
        # The CSR layer in obsm and the graph stay cell-major; the other layers keep their form.
        assert served.layers["counts"].format == "csc"
        assert served.obsp["connectivities"].format == "csr"
        # Uncompressed, unfiltered numbers: the browser reads them as they are.
        for key, value in keys.items():
            if key.endswith(".zarray"):
                document = json.loads(value)
                assert document["compressor"] is None, key
                assert document["filters"] in (None, [{"id": "vlen-utf8"}]), key
    finally:
        store.close()
    assert source.X.format == "csr" if form == "csr" else True


def test_a_lazily_read_sparse_x_is_served_as_the_same_matrix_in_memory() -> None:
    """A dask array of sparse blocks as X (and a layer) is decoded block by
    block into the store's scratch folder, never computed whole: every key
    of the store holds the bytes the same matrices in memory give."""
    da = pytest.importorskip("dask.array")
    source = _adata()
    lazy = source.copy()
    lazy.X = da.from_array(source.X, chunks=(97, source.n_vars), asarray=False)
    lazy.layers["counts"] = da.from_array(source.layers["counts"].tocsr(), chunks=(150, source.n_vars), asarray=False)
    source.layers["counts"] = source.layers["counts"].tocsr()
    expected = PriorityStore.of_anndata(source)
    actual = PriorityStore.of_anndata(lazy)
    try:
        _, expected_keys = _read(expected)
        _, actual_keys = _read(actual)
    finally:
        expected.close()
        actual.close()
    assert sorted(actual_keys) == sorted(expected_keys)
    assert [key for key in expected_keys if actual_keys[key] != expected_keys[key]] == []


def test_a_text_column_is_served_as_prepare_stores_it() -> None:
    """An object-dtype text column (as obs holds one before Scanpy first plots
    it) is served as ``prepare()`` stores it: a categorical in code-point
    order when a value repeats or is missing, else a string array -- never
    left to anndata's string array, which the browser would code itself."""
    source = _adata()
    rng = np.random.default_rng(5)
    source.obs["donor"] = np.asarray(rng.choice(["d10", "d2", "\U0001f600", "Ä"], source.n_obs), dtype=object)
    source.obs["sample"] = pd.array([None if i % 7 == 0 else f"s{i % 3}" for i in range(source.n_obs)], dtype="string")
    store = PriorityStore.of_anndata(source)
    try:
        served, _ = _read(store)
    finally:
        store.close()
    donor = served.obs["donor"]
    assert isinstance(donor.dtype, pd.CategoricalDtype)
    assert list(donor.cat.categories) == ["d10", "d2", "Ä", "\U0001f600"]
    order = served.obs[ORIGINAL_POSITION_COLUMN].to_numpy().astype(np.int64)
    assert list(donor.astype(object)) == list(source.obs["donor"].to_numpy()[order])
    sample = served.obs["sample"]
    assert isinstance(sample.dtype, pd.CategoricalDtype) and sample.isna().sum() == source.obs["sample"].isna().sum()
    # Unique names stay text.
    assert not isinstance(served.obs["name"].dtype, pd.CategoricalDtype)
    # The object served is not changed.
    assert source.obs["donor"].dtype == object


def _noted(caplog: pytest.LogCaptureFixture) -> list[tuple[str, str, tuple[str, ...], str]]:
    """The notes said since the last call: each one's component, reason, elements and sentence."""
    said = [
        (record.component, record.reason, record.elements, record.text)  # type: ignore[attr-defined]
        for record in caplog.records if record.name == "cellucid.prepare"
    ]
    caplog.clear()
    return said


#: Columns of no AnnData encoding, by what they hold: each makes anndata, numpy or Zarr fail in its own words.
_NO_ENCODING: dict[str, Callable[[int], Any]] = {
    "a-date": lambda n: pd.date_range("2020-01-01", periods=n),
    "a-date-of-a-zone": lambda n: pd.date_range("2020-01-01", periods=n, tz="UTC"),
    "a-time-span": lambda n: pd.to_timedelta(np.arange(n), "h"),
    "a-period": lambda n: pd.period_range("2020-01-01", periods=n, freq="D"),
    "text-and-numbers": lambda n: np.asarray([["a", 1][i % 2] for i in range(n)], dtype=object),
    "numbers-as-objects": lambda n: np.asarray(list(range(n)), dtype=object),
    "intervals": lambda n: pd.cut(np.arange(n), 3),
    "sparse": lambda n: pd.arrays.SparseArray(np.zeros(n)),
}


@pytest.mark.parametrize("holds", list(_NO_ENCODING))
def test_a_column_prepare_leaves_out_is_left_out_of_an_object_shown_in_the_same_words(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, holds: str
) -> None:
    """An object with a date column, or any other column of no AnnData
    encoding, is shown without it, and the note is ``prepare()``'s, word for
    word: the two leave out the same columns by one rule."""
    from cellucid import prepare

    source = _adata(n=60, m=5)
    del source.raw
    source.obs["left"] = _NO_ENCODING[holds](source.n_obs)
    source.var["left"] = _NO_ENCODING[holds](source.n_vars)
    prepare(tmp_path / "prepared.zarr", format="zarr", data=source)
    prepared = [note for note in _noted(caplog) if note[1] == "no-encoding"]
    assert [(note[0], note[2]) for note in prepared] == [("obs", ("obs['left']",)), ("var", ("var['left']",))]
    server = AnnDataServer(source, port=0)
    try:
        assert _noted(caplog) == prepared
        served, _ = _read(server._served.priority)
        assert "left" not in served.obs and "left" not in served.var
        _check(_with_raw(served), _with_raw(source[:, :].copy(), without="left"))
    finally:
        server.stop()
    assert "left" in source.obs and "left" in source.var


def _with_raw(adata: ad.AnnData, *, without: str | None = None) -> ad.AnnData:
    """``adata`` with ``raw`` of itself (which :func:`_check` compares), less the column ``without`` of obs and var."""
    if without is not None:
        adata.obs, adata.var = adata.obs.drop(columns=without), adata.var.drop(columns=without)
    adata.raw = adata.copy()
    return adata


def test_each_slot_of_an_object_shown_leaves_out_what_no_store_holds(caplog: pytest.LogCaptureFixture) -> None:
    """Every slot of an AnnData held in memory -- obs, var, raw, the tables of
    obsm and varm, uns at any depth, the layers -- keeps what a store holds and
    names what it leaves out; nothing of it stops the rest from being shown."""
    source = _adata(n=60, m=5)
    n, m = source.shape
    genes = pd.DataFrame({"symbol": [f"S{j}" for j in range(m)], "day": pd.date_range("2020", periods=m)}, index=source.var_names)
    raw = ad.AnnData(source.X.copy(), obs=source.obs[[]], var=genes)
    raw.varm["day"] = genes[["day"]]
    source.raw = raw
    source.obs[7] = 1.0
    source.obs["a/b"] = 1.0
    source.obsm["fates"] = pd.DataFrame({"alpha": np.arange(n), "day": pd.date_range("2020", periods=n)}, index=source.obs_names)
    source.obsm["numbered"] = pd.DataFrame(np.ones((n, 2)), index=source.obs_names)
    source.obsm["cube"] = np.arange(n * 6.0).reshape(n, 2, 3)
    source.varm["loadings"] = pd.DataFrame({"day": pd.date_range("2020", periods=m), "pc": np.arange(m)}, index=source.var_names)
    source.layers["fit"] = np.where(np.arange(m) == 1, np.inf, np.ones((n, m)))
    source.uns["run"] = {"when": pd.Timestamp("2020-01-01"), "kinds": {"a", "b"}, "shape": (2, 3), 5: "five", "deep": {"on": True, "by": object()}}
    source.uns["run"]["deep"]["run"] = source.uns["run"]
    source.uns["calls"] = pd.DataFrame(
        {"score": [1.0, 2.0], "day": pd.date_range("2020", periods=2)}, index=pd.date_range("2020", periods=2)
    )
    source.uns["log1p"] = {"base": None}
    store = PriorityStore.of_anndata(source)
    try:
        served, _ = _read(store)
        contents = store.contents()
    finally:
        store.close()
    left = {element: note.reason for note in store.notes for element in note.elements}
    assert left.pop("layers['fit']") == "values-not-stored"
    assert left == {
        "obs[7]": "not-a-store-key", "obs['a/b']": "not-a-store-key",
        "raw.var['day']": "no-encoding", "raw.varm['day']['day']": "no-encoding",
        "obsm['fates']['day']": "no-encoding", "varm['loadings']['day']": "no-encoding", "uns['calls']['day']": "no-encoding",
        "uns['run']['when']": "no-stored-value", "uns['run']['kinds']": "no-stored-value", "uns['run']['deep']['by']": "no-stored-value",
        "uns['run']['deep']['run']": "no-stored-value",
    }
    assert _noted(caplog) == []  # the store keeps them; the server that shows it says them
    order = served.obs[ORIGINAL_POSITION_COLUMN].to_numpy().astype(np.int64)
    assert served.obsm["fates"].columns.tolist() == ["alpha"]
    np.testing.assert_array_equal(served.obsm["fates"]["alpha"], order)
    assert served.obsm["numbered"].columns.tolist() == ["0", "1"]
    np.testing.assert_array_equal(served.obsm["cube"], source.obsm["cube"][order])
    assert served.varm["loadings"].columns.tolist() == ["pc"]
    assert (served.raw.var.columns.tolist(), contents.raw_var_columns) == (["symbol"], frozenset({"symbol"}))
    assert sorted(served.layers) == sorted(contents.layers) == ["counts", "dense"]
    run = served.uns["run"]
    assert sorted(run) == ["5", "deep", "shape"] and run["5"] == "five" and run["shape"].tolist() == [2, 3] and dict(run["deep"]) == {"on": True}
    assert served.uns["calls"]["score"].to_dict() == {"2020-01-01 00:00:00": 1.0, "2020-01-02 00:00:00": 2.0}
    assert served.uns["log1p"] == {"base": None}


def test_cells_named_by_dates_are_refused_in_prepare_s_words(tmp_path: Path) -> None:
    """A cell's name is text: an index of dates is refused by a server as
    ``prepare()`` refuses it, saying how to convert it."""
    from cellucid import prepare

    source = ad.AnnData(np.ones((30, 3), dtype=np.float32), obsm={"X_umap": np.ones((30, 2), dtype=np.float32)})
    source.obs.index = pd.date_range("2020", periods=source.n_obs)
    with refused("argument-row-names") as prepared:
        prepare(tmp_path / "dated.zarr", format="zarr", data=source, dataset_id="d", dataset_name="D")
    with refused("argument-row-names") as served:
        PriorityStore.of_anndata(source)
    assert str(served.value) == str(prepared.value)


def test_a_column_is_stored_as_prepare_stores_it_whatever_its_type(tmp_path: Path) -> None:
    """A type anndata has no encoding for and ``prepare()`` stores as another
    (nullable numbers, pandas' text, categories of it) is served as it stores
    it, in obs and var, and so is a table whose index is named as one of its
    columns, or by a number (a table read from a file without a header)."""
    from cellucid import prepare

    source = _adata(n=60, m=6)
    for frame in (source.obs, source.var):
        n = len(frame)
        frame["nullable"] = pd.array([None, *np.linspace(0, 1, n - 1)], dtype="Float64")
        frame["whole"] = pd.array(range(n), dtype="Int64")
        frame["text"] = pd.array([None, *(f"t{i % 2}" for i in range(n - 1))], dtype="string")
        frame["named"] = pd.Series(pd.array([f"c{i % 2}" for i in range(n)], dtype="string"), index=frame.index).astype("category")
        frame["missing"] = np.asarray([None] * n, dtype=object)
    source.obs.index.name = "whole"
    source.var.index.name = 0
    prepared = ad.read_zarr(prepare(tmp_path / "prepared.zarr", format="zarr", data=source, gene_expression=source.X, var=source.var))
    store = PriorityStore.of_anndata(source)
    try:
        served, _ = _read(store)
    finally:
        store.close()
    assert store.notes == []
    for mine, theirs in ((served.obs, prepared.obs), (served.var, prepared.var)):
        pd.testing.assert_frame_equal(mine, theirs, check_names=False)


def test_a_mudata_shown_leaves_out_what_no_store_holds_of_its_root_and_of_each_modality(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """The same of a MuData held in memory, root and modalities, each part
    named as ``prepare()`` names it, and the columns left out in its words."""
    import mudata

    from cellucid import prepare

    rna, adt = _adata(n=40, m=5), _adata(n=40, m=4, seed=4)
    adt.var_names = [f"p{j}" for j in range(4)]
    for modality in (rna, adt):
        del modality.raw
        modality.uns.clear()
    mdata = mudata.MuData({"rna": rna, "adt": adt})
    days = pd.date_range("2020", periods=40)
    mdata.obs["day"] = days
    mdata.mod["rna"].obs["day"] = days
    mdata.mod["adt"].var["day"] = days[:4]
    mdata.uns["when"] = days[0]
    mdata.mod["rna"].uns["when"] = days[0]
    mdata.obsm["fates"] = pd.DataFrame({"alpha": np.arange(40), "day": days}, index=mdata.obs_names)
    mdata.mod["adt"].layers["fit"] = np.full((40, 4), np.inf)
    names = {"dataset_id": "m", "dataset_name": "M"}
    prepare(tmp_path / "prepared.zarr", format="zarr", data=mdata, **names)
    prepared = [note for note in _noted(caplog) if note[1] == "no-encoding"]
    server = AnnDataServer(mdata, port=0, **names)
    try:
        said = _noted(caplog)
        store = server._served.priority
        assert store is not None
        store.laid_out()
        columns = store.contents().obs_columns
    finally:
        server.stop()
    assert [note[2] for note in prepared] == [("mdata.obs['day']",), ("mdata.mod['rna'].obs['day']",), ("mdata.mod['adt'].var['day']",)]
    assert [note for note in said if note[0] in ("obs", "var")] == prepared
    assert sorted(element for note in said if note[0] not in ("obs", "var") for element in note[2]) == [
        "mdata.mod['adt'].layers['fit']", "mdata.mod['rna'].uns['when']", "mdata.obsm['fates']['day']", "mdata.uns['when']",
    ]
    assert "day" not in columns and "rna:day" not in columns and "rna:cell_type" in columns
    # The columns asked for are the only ones a note names.
    server = AnnDataServer(mdata, port=0, obs_keys=["rna:cell_type"], **names)
    server.stop()
    assert [note for note in _noted(caplog) if note[0] == "obs"] == []
    with refused("argument-obs-key-unknown"):
        AnnDataServer(mdata, port=0, obs_keys=["rna:day"], **names)
    assert [note[2] for note in _noted(caplog) if note[0] == "obs"] == [("mdata.mod['rna'].obs['day']",)]


@pytest.mark.parametrize("held", ["in-memory", "backed"])
def test_obs_keys_looks_only_at_the_columns_it_names(tmp_path: Path, caplog: pytest.LogCaptureFixture, held: str) -> None:
    """Naming the columns to show says nothing of a column it does not name
    that no store holds, and refuses one it names, after the note saying why;
    an object opened from a file (``backed="r"``) and the notebook's viewer alike."""
    from cellucid.jupyter import Widget

    source = _adata(n=60, m=5)
    if held == "backed":
        source.write_h5ad(tmp_path / "source.h5ad")
        source = ad.read_h5ad(tmp_path / "source.h5ad", backed="r")
    source.obs["day"] = pd.date_range("2020", periods=source.n_obs)
    source.obs[3] = 1
    server = AnnDataServer(source, port=0, obs_keys=["cell_type"])
    try:
        assert server.defaults["obsKeys"] == ["cell_type"]
        assert "score" in server.contents.obs_columns and "day" not in server.contents.obs_columns
    finally:
        server.stop()
    assert _noted(caplog) == []
    with refused("argument-obs-key-unknown"):
        AnnDataServer(source, port=0, obs_keys=["cell_type", "day"])
    assert [(note[0], note[2]) for note in _noted(caplog)] == [("obs", ("obs['day']",))]
    viewer = Widget(source, dataset_name="Demo", dataset_id="demo")
    try:
        assert [(note[0], note[2]) for note in _noted(caplog)] == [("obs", ("obs[3]",)), ("obs", ("obs['day']",))]
    finally:
        viewer.stop()
    if held == "backed":
        source.file.close()


def test_the_matrix_the_viewer_opens_is_refused_where_prepare_refuses_it(tmp_path: Path) -> None:
    """Of the matrices of an object, the one the viewer opens it with is
    refused when Cellucid does not store its values, as ``prepare()`` refuses
    it; any other is left out with a note, as ``prepare()`` does not read it."""
    from cellucid import prepare

    source = _adata(n=60, m=5)
    broken = source.X.toarray()
    broken[0, 0] = np.inf
    source.X = broken
    with refused("argument-not-finite"):
        prepare(tmp_path / "x.zarr", format="zarr", data=source)
    with refused("argument-not-finite"):
        PriorityStore.of_anndata(source)
    # Scaled values beside raw: raw is opened, and X is not read.
    broken[0, 1] = -1
    source.X = broken
    prepare(tmp_path / "raw.zarr", format="zarr", data=source)
    store = PriorityStore.of_anndata(source)
    try:
        contents = store.contents()
    finally:
        store.close()
    assert not contents.has_x and contents.raw_var_columns is not None
    assert [(note.reason, note.elements) for note in store.notes] == [("values-not-stored", ("X",))]


def test_a_record_array_in_uns_is_served_as_anndata_wrote_it() -> None:
    """A structured (record) array in ``uns`` -- every Scanpy object after
    ``sc.tl.rank_genes_groups`` holds several -- is served field for field: its
    Zarr v2 dtype is a list of ``[name, type]`` fields, not a type string."""
    source = _adata()
    # Eight groups of 100 genes, wide names (as Scanpy writes them): zarr stores
    # the table in more than one chunk, so it is laid out again when served.
    groups = [str(group) for group in range(8)]
    names = np.rec.fromarrays([np.array([f"g{group}-{j}" for j in range(100)], dtype="<U200") for group in groups], names=groups)
    scores = np.rec.fromarrays([np.linspace(int(group), int(group) + 1, 100, dtype=np.float32) for group in groups], names=groups)
    source.uns["rank_genes_groups"] = {"names": names, "scores": scores, "params": {"groupby": "cell_type"}}
    store = PriorityStore.of_anndata(source)
    try:
        served, _ = _read(store)
    finally:
        store.close()
    ranked = served.uns["rank_genes_groups"]
    for key, want in (("names", names), ("scores", scores)):
        assert ranked[key].dtype.names == tuple(groups)
        for group in groups:
            np.testing.assert_array_equal(ranked[key][group], want[group])


def test_the_object_is_not_changed_and_its_own_order_names_the_cells() -> None:
    source = _adata()
    before = source.copy()
    store = PriorityStore.of_anndata(source)
    try:
        served, _ = _read(store)
    finally:
        store.close()
    order = served.obs[ORIGINAL_POSITION_COLUMN].to_numpy().astype(np.int64)
    expected = CellPriority.of(source.n_obs, SERVED_PRIORITY_SEED)
    assert expected is not None
    np.testing.assert_array_equal(order, expected.order)
    assert int(served.uns["cellucid"]["priority"]["seed"]) == SERVED_PRIORITY_SEED
    _same(source.X, before.X)
    assert list(source.obs_names) == list(before.obs_names)


@pytest.mark.parametrize("case", ["verified", "verified file", "column only", "column only file", "subset", "not the seed's order"])
def test_a_cell_keeps_the_original_position_prepare_gives_it_on_every_path(tmp_path: Path, case: str) -> None:
    """A cell's original position is the one prepare() gives it, by the one
    rule for a stored order (`stored_order`): an object in a verified stored
    order (read back from a file prepare() wrote, its record kept) is put
    back first and every cell keeps its position -- served as an object, the
    file served as it is, prepared again; a position column with no record,
    a record that no longer describes the cells (a subset, a column not the
    seed's order) name nothing, the cells taken as they are, with the
    warnings prepare() gives. A session saved on one path applies to the same
    cells on another."""
    import cellucid

    source = _adata(n=200, m=6)
    source.obs_names = pd.Index([f"c{i}" for i in range(source.n_obs)], dtype=object)
    path = tmp_path / "ready.h5ad"
    cellucid.prepare(path, format="h5ad", data=source, dataset_id="t", dataset_name="T")
    stored = ad.read_h5ad(path)
    truth = dict(zip(stored.obs_names, stored.obs[ORIGINAL_POSITION_COLUMN].astype(int), strict=True))
    # The file names each cell by its row in the source.
    assert truth == {f"c{i}": i for i in range(source.n_obs)}
    data = stored
    said: tuple[str, ...] = ()
    if case.startswith("column only"):
        del data.uns["cellucid"]["priority"]
        said = ("has no uns['cellucid']['priority']", "is not written")
    elif case == "subset":
        data = stored[:50].copy()
        said = ("written for 200 cells, and there are 50", "is not written")
    elif case == "not the seed's order":
        column = data.obs[ORIGINAL_POSITION_COLUMN].to_numpy().copy()
        column[[0, 1]] = column[[1, 0]]
        data.obs[ORIGINAL_POSITION_COLUMN] = column
        said = ("is not its seed's order", "is not written")
    # Each row its own position, unless the stored order verifies.
    want = truth if case.startswith("verified") else {name: row for row, name in enumerate(data.obs_names)}

    def warned(make: Callable[[], Any]) -> tuple[Any, list[str]]:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            value = make()
        return value, [str(item.message) for item in caught if issubclass(item.category, UserWarning)]

    if case.endswith("file"):
        other = tmp_path / "given.h5ad"
        data.write_h5ad(other)
        source_store = classify_anndata_path(other)
        assert file_order(source_store) == ("priority" if case == "verified file" else "as-given")
        if case == "verified file":
            # Served as it is: the browser reads its record by the same rule.
            return
        store, served_said = warned(lambda: PriorityStore.of_file(source_store))
    else:
        store, served_said = warned(lambda: PriorityStore.of_anndata(data))
    try:
        served, _ = _read(store)
    finally:
        store.close()
    positions = dict(zip(served.obs_names, served.obs[ORIGINAL_POSITION_COLUMN].astype(int), strict=True))
    assert positions == want
    again = tmp_path / "again.h5ad"
    _, prepared_said = warned(lambda: cellucid.prepare(
        again, format="h5ad", data=data, dataset_id="t", dataset_name="T", priority_seed=SERVED_PRIORITY_SEED
    ))
    reprepared = ad.read_h5ad(again)
    assert dict(zip(reprepared.obs_names, reprepared.obs[ORIGINAL_POSITION_COLUMN].astype(int), strict=True)) == want
    assert list(reprepared.obs_names) == list(served.obs_names)
    for part in said:
        assert any(part in text for text in served_said), (part, served_said)
        assert any(part in text for text in prepared_said), (part, prepared_said)
    if not said:
        assert served_said == [] and prepared_said == []
    if case == "verified":
        # Put back in order, row p is the cell the viewer names p.
        restored = cellucid.restore_original_order(ad.read_h5ad(path))
        assert [positions[name] for name in restored.obs_names] == list(range(source.n_obs))


@pytest.mark.parametrize("source", ["object", "file", "MuData object", "MuData file"])
def test_a_cell_uns_names_by_its_row_is_served_at_that_cell_s_row(tmp_path: Path, source: str) -> None:
    """A row names a cell only in the order it was written in: scanpy's ``iroot`` and a cell the record of computed
    results names are served at the rows the same cells take in priority order, in the root and in each modality;
    anything else in ``uns`` as it was."""
    import mudata as md

    adata = _adata(n=60, m=4)
    root_cells = {"iroot": 7, "iroot_2": 41}
    for key, row in root_cells.items():
        adata.uns[key] = np.int64(row)
    adata.uns["n_things"] = np.int64(7)
    mudata = source.startswith("MuData")
    if mudata:
        # A modality of every other cell, its own rows named by its own iroot.
        modality = ad.AnnData(X=adata.X[::2], obs=pd.DataFrame(index=adata.obs_names[::2]), var=adata.var)
        modality.uns["iroot"] = np.int64(5)
        data: Any = md.MuData({"all": ad.AnnData(X=adata.X, obs=pd.DataFrame(index=adata.obs_names), var=adata.var.set_axis([f"a{j}" for j in range(adata.n_vars)])), "rna": modality})
        data.obs = data.obs.join(adata.obs[["cell_type"]])
        data.uns.update({key: value for key, value in adata.uns.items() if key != "cellucid"})
        record = [{"id": "0" * 64, "code": "", "method": "dpt", "recipe": {}, "keys": ["uns/iroot_2", "rna:uns/iroot"], "tables": [], "follows": []}]
        data.uns["cellucid"] = {"id": "served", "name": "Served", "computed": json.dumps(record)}
    else:
        data = adata
        record = [{"id": "0" * 64, "code": "", "method": "dpt", "recipe": {}, "keys": ["uns/iroot_2"], "tables": [], "follows": []}]
        data.uns["cellucid"] = {**data.uns["cellucid"], "computed": json.dumps(record)}
    if source.endswith("file"):
        path = tmp_path / ("given.h5mu" if mudata else "given.h5ad")
        if mudata:
            data.write(path)
        else:
            data.write_h5ad(path)
        store = (PriorityStore.of_mudata_file if mudata else PriorityStore.of_file)(classify_anndata_path(path))
    else:
        store = PriorityStore.of_mudata(data) if mudata else PriorityStore.of_anndata(data)
    try:
        store.laid_out()
        memory = {key: default_buffer_prototype().buffer.from_bytes(store.get(key)) for key in store.stored_keys()}
        group = zarr.open_group(zarr.storage.MemoryStore(store_dict=memory), mode="r", zarr_format=2)
        served = {prefix: (ad.io.read_elem(group[f"{prefix}obs"]).index, ad.io.read_elem(group[f"{prefix}uns"])) for prefix in ["", *(["mod/rna/"] if mudata else [])]}
    finally:
        store.close()
    names, uns = served[""]
    assert {key: names[int(uns[key])] for key in root_cells} == {key: data.obs_names[row] for key, row in root_cells.items()}
    assert int(uns["n_things"]) == 7
    if mudata:
        names, uns = served["mod/rna/"]
        assert names[int(uns["iroot"])] == data.mod["rna"].obs_names[5]


def test_long_genes_span_chunks_and_are_sorted_once(monkeypatch: pytest.MonkeyPatch) -> None:
    """A gene with more values than a chunk holds is read across chunks, the
    same entries as one sort of the whole gene."""
    # Chunks of prepare()'s length, so a gene of 70,000 values spans several.
    monkeypatch.setattr(_served_store, "SERVED_ENTRY_CHUNK_ELEMENTS", 2**14)
    n = 70_000
    rng = np.random.default_rng(1)
    column = sparse.csc_matrix(rng.random((n, 2)).astype(np.float32))
    source = ad.AnnData(X=column, obs=pd.DataFrame(index=[f"c{i}" for i in range(n)]))
    store = PriorityStore.of_anndata(source)
    try:
        served, keys = _read(store)
        assert "X/indices/2" in keys
        order = served.obs[ORIGINAL_POSITION_COLUMN].to_numpy().astype(np.int64)
        _same(served.X, source.X[order])
        _check_prefix_counts(served)
    finally:
        store.close()



@pytest.mark.parametrize("source", ["object", "file"])
def test_the_proteins_a_file_keeps_in_uns_are_served_and_prepared_with_their_cells(tmp_path: Path, source: str) -> None:
    """A curated CITE-seq file's matrices in ``uns`` hold a row a cell: they are served in the cells' order, and
    ``prepare()`` writes the counts as the ``obsm`` table the viewer reads the same proteins from."""
    adata = _adata(n=60, m=4)
    counts = np.arange(60 * 3, dtype=np.float32).reshape(60, 3)
    adata.uns.update({
        "antibody_features": pd.DataFrame(index=pd.Index(["CD3", "CD4", "CD19"])),
        "antibody_raw.X": sparse.csr_matrix(counts), "antibody_X": sparse.csc_matrix(counts / 4),
    })
    if source == "file":
        adata.write_h5ad(tmp_path / "given.h5ad")
        store = PriorityStore.of_file(classify_anndata_path(tmp_path / "given.h5ad"))
    else:
        store = PriorityStore.of_anndata(adata)
    try:
        store.laid_out()
        memory = {key: default_buffer_prototype().buffer.from_bytes(store.get(key)) for key in store.stored_keys()}
        group = zarr.open_group(zarr.storage.MemoryStore(store_dict=memory), mode="r", zarr_format=2)
        names, uns = ad.io.read_elem(group["obs"]).index, ad.io.read_elem(group["uns"])
    finally:
        store.close()
    rows = adata.obs_names.get_indexer(names)
    assert rows.tolist() != list(range(60))
    assert uns["antibody_raw.X"].toarray().tolist() == counts[rows].tolist()
    assert uns["antibody_X"].toarray().tolist() == (counts / 4)[rows].tolist()
    from cellucid.prepare_data import prepare

    prepare(tmp_path / "ready.h5ad", format="h5ad", data=adata, dataset_id="t", dataset_name="T")
    ready = ad.read_h5ad(tmp_path / "ready.h5ad")
    table = ready.obsm["protein_expression"]
    assert table.columns.tolist() == ["CD3", "CD4", "CD19"]
    assert table.to_numpy().tolist() == counts[adata.obs_names.get_indexer(ready.obs_names)].tolist()

# =============================================================================
# Files
# =============================================================================


@pytest.mark.parametrize("layout", ["h5ad-csr", "h5ad-csc", "zarr", "zarr-zip"])
def test_a_file_is_served_in_priority_order_from_the_file(tmp_path: Path, layout: str) -> None:
    source = _adata(form="csc" if layout == "h5ad-csc" else "csr")
    if layout.startswith("h5ad"):
        path = tmp_path / "source.h5ad"
        source.write_h5ad(path, compression="gzip")
    else:
        path = tmp_path / "source.zarr"
        source.write_zarr(path)
        if layout == "zarr-zip":
            shutil.make_archive(str(tmp_path / "source.zarr"), "zip", root_dir=tmp_path, base_dir="source.zarr")
            path = tmp_path / "source.zarr.zip"
    classified = classify_anndata_path(path)
    assert file_order(classified) == "as-given"
    store = PriorityStore.of_file(classified)
    try:
        served, _ = _read(store)
        _check(served, ad.read_h5ad(path) if layout.startswith("h5ad") else source)
        # Every expression matrix is served gene-major, so the browser reads a
        # gene as one range: a cell-major one laid out by the worker (its values
        # as stored), a gene-major one renumbered as it is read.
        assert served.X.format == "csc"
        _check_prefix_counts(served)
        # Arrays stored in chunks are decoded once each, as they are first read,
        # into the scratch folder (rows in priority order are one fancy index
        # of the decoded copy); the layouts are written beside them.
        folder = store._folder.folder
        if folder is not None:
            assert {path.name.split("-")[0] for path in folder.iterdir()} <= {"source", "X", "layers", "raw"}
    finally:
        store.close()
    assert folder is None or not folder.exists()


@pytest.mark.parametrize("zarr_format", [2, 3])
@pytest.mark.parametrize("layout", ["folder", "zip"])
def test_a_store_that_lost_a_chunk_its_writer_stored_is_refused_never_served_as_zeros(
    tmp_path: Path, layout: str, zarr_format: int
) -> None:
    """zarr-python reads a chunk that is not there as the fill value. Where the
    server lays a store out anew it would hand those zeros to every viewer, so
    an array that says its writer stored every chunk is looked at first. An
    array that says nothing keeps Zarr's own rule."""
    from cellucid.prepare_data import prepare

    whole = tmp_path / "whole.zarr"
    prepare(whole, format="zarr", zarr_format=zarr_format, data=_adata(), dataset_id="served", dataset_name="Served")
    lost = "obs/score/0" if zarr_format == 2 else "obs/score/c/0"

    def opened(name: str, *, without: str | None, marked: bool) -> AnnDataStore:
        folder = tmp_path / name / "cells.zarr"
        shutil.copytree(whole, folder)
        # In no priority order: laid out anew by the server.
        shutil.rmtree(folder / "uns/cellucid/priority")
        root = zarr.open_group(str(folder), mode="r+", use_consolidated=False)
        if not marked:
            del root["obs/score"].attrs[EVERY_CHUNK_STORED]
        zarr.consolidate_metadata(str(folder))
        if without is not None:
            (folder / without).unlink()
        if layout == "folder":
            return classify_anndata_path(folder)
        shutil.make_archive(str(folder), "zip", root_dir=folder.parent, base_dir=folder.name)
        return classify_anndata_path(folder.with_suffix(".zarr.zip"))

    store = PriorityStore.of_file(opened("kept", without=None, marked=True))
    store.close()
    damaged = opened("lost", without=lost, marked=True)
    for read in (PriorityStore.of_file, read_into_memory):
        with refused("file-store-incomplete") as refusal:
            read(damaged)
        assert lost in str(refusal.value)
    store = PriorityStore.of_file(opened("silent", without=lost, marked=False))
    try:
        assert not _read(store)[0].obs["score"].any()
    finally:
        store.close()


def test_a_file_in_priority_order_is_served_as_it_is(tmp_path: Path) -> None:
    from cellucid.prepare_data import prepare

    path = tmp_path / "prepared.zarr"
    prepare(path, format="zarr", data=_adata(), dataset_id="prepared", dataset_name="Prepared")
    assert file_order(classify_anndata_path(path)) == "priority"
    server = AnnDataServer(path, port=0, quiet=True, serve_web_ui=False)
    try:
        assert server._served.priority is None and server._served.store is not None
        assert server._served.store.path == path.resolve()
    finally:
        server.stop()


# =============================================================================
# Bytes a subsample reads
# =============================================================================


def _chunks_of(document: dict, rows: int) -> set[int]:
    """The chunk numbers along the first axis that rows ``[0, rows)`` lie in."""
    size = document["chunks"][0]
    return set(range(-(-rows // size))) if rows else set()


def test_a_prefix_of_every_per_cell_array_lies_in_its_first_chunks() -> None:
    """A subsample of ``k`` cells under the served seed reads, of every per-cell
    array, only the chunks of rows ``[0, k)`` (and of a CSR matrix the
    entries before row ``k``; of a gene, the entries its prefix count names)."""
    n = 3_000
    source = _adata(n=n, m=40)
    store = PriorityStore.of_anndata(source)
    try:
        served, keys = _read(store)
        metadata = json.loads(keys[".zmetadata"])["metadata"]
        levels = np.asarray(served.uns["cellucid"]["priority"]["levels"])
        counts = served.varm[PREFIX_COUNTS_KEY]
        x = served.X
        for k in (30, 300, 3_000):
            level = int(np.searchsorted(levels, k)) if k < n else None
            budget = 0
            for array in ("obs/score", f"obs/{ORIGINAL_POSITION_COLUMN}", "obsm/X_umap"):
                document = metadata[f"{array}/.zarray"]
                row_bytes = np.dtype(document["dtype"]).itemsize * int(np.prod(document["chunks"][1:]))
                budget += len(_chunks_of(document, k)) * document["chunks"][0] * row_bytes
            gene_bytes = 0
            for gene in range(x.shape[1]):
                stored = int(x.indptr[gene + 1] - x.indptr[gene])
                count = stored if level is None or level >= len(levels) else int(counts[gene, level])
                gene_bytes += count * 8
            # Every gene read up to its level: its prefix's values and rows.
            if k == 30:
                small = budget, gene_bytes
            elif k == n:
                whole = budget, gene_bytes
        # The values a 1% subsample reads of the genes are about 1% of every gene's.
        assert small[1] <= 0.02 * whole[1]
    finally:
        store.close()


def test_served_bytes_of_a_prefix_grow_with_k(tmp_path: Path) -> None:
    """Over HTTP: reading the first ``k`` rows of an embedding, and the first
    entries of every gene of a cell-major X laid out gene-major (as the
    viewer's prefix path does: a ``Range`` of each chunk, the store's chunks
    being uncompressed), transfers the prefix's bytes alone, where the same
    subsample of the file in its own order touches every chunk ``prepare()``
    would cut. A key of X asked for before its layout is done is answered 503
    with Retry-After, and the store's other keys at once."""
    # Genes of several of prepare()'s chunks each, as an atlas's are.
    n, m = 400_000, 4
    rng = np.random.default_rng(0)
    x = sparse.random(n, m, density=0.5, format="csr", dtype=np.float32, random_state=0)
    source = ad.AnnData(
        X=x,
        obs=pd.DataFrame(index=[f"c{i}" for i in range(n)]),
        obsm={"X_umap": rng.random((n, 2)).astype(np.float32)},
    )
    path = tmp_path / "cells.h5ad"
    source.write_h5ad(path)
    server = AnnDataServer(path, host="127.0.0.1", port=0, quiet=True, serve_web_ui=False,
                           dataset_id="bytes", dataset_name="Bytes")
    server.start_background()
    waited: list[str] = []
    try:
        assert server._server is not None
        host, port = server._server.server_address[:2]
        base = "/_cellucid/anndata/bytes.zarr"

        def get(key: str, span: tuple[int, int] | None = None) -> bytes:
            while True:
                connection = http.client.HTTPConnection(host, port, timeout=60)
                try:
                    headers = {} if span is None else {"Range": f"bytes={span[0]}-{span[1] - 1}"}
                    connection.request("GET", f"{base}/{key}", headers=headers)
                    response = connection.getresponse()
                    body = response.read()
                    if response.status == 503:
                        assert "X is being reordered by gene" in body.decode()
                        assert response.headers["Retry-After"] == "1"
                        waited.append(key)
                        threading.Event().wait(min(0.05, float(response.headers.get("Retry-After") or 0.05)))
                        continue
                    assert response.status == (200 if span is None else 206), key
                    return body
                finally:
                    connection.close()

        metadata = json.loads(get(".zmetadata"))["metadata"]
        pointers = metadata["X/indptr/.zarray"]
        indptr = np.frombuffer(get("X/indptr/0"), dtype=pointers["dtype"])[: m + 1].astype(np.int64)
        levels = prefix_levels(n)
        level = int(np.searchsorted(levels, n // 100))
        counts = np.frombuffer(get(f"varm/{PREFIX_COUNTS_KEY}/0.{level}"), dtype="<u4")[:m].astype(np.int64)

        def prefix_bytes(k: int, ends: np.ndarray) -> int:
            total = sum(len(get(f"obsm/X_umap/{chunk}.0")) for chunk in _chunks_of(metadata["obsm/X_umap/.zarray"], k))
            for part in ("indices", "data"):
                size = metadata[f"X/{part}/.zarray"]["chunks"][0]
                item = np.dtype(metadata[f"X/{part}/.zarray"]["dtype"]).itemsize
                for g in range(m):
                    # Each chunk a gene's entries reach, read for the entries in it.
                    for chunk in range(int(indptr[g]) // size, -(-int(ends[g]) // size)):
                        first, last = max(int(indptr[g]), chunk * size), min(int(ends[g]), (chunk + 1) * size)
                        if last > first:
                            span = ((first - chunk * size) * item, (last - chunk * size) * item)
                            total += len(get(f"X/{part}/{chunk}", span))
            return total

        k = int(levels[level])
        small, whole = prefix_bytes(k, indptr[:-1] + counts), prefix_bytes(n, indptr[1:])
        one_chunk_each = np.dtype(metadata["obsm/X_umap/.zarray"]["dtype"]).itemsize * int(
            np.prod(metadata["obsm/X_umap/.zarray"]["chunks"])
        )
        prefix_values = k * 2 * 4 + int(counts.sum()) * 8
        assert small <= prefix_values + one_chunk_each
        assert small < whole / 5
        # The same cells of the file in its own order lie in every chunk of
        # its X as prepare() would cut it.
        kept = np.sort(CellPriority.of(n, SERVED_PRIORITY_SEED).order[:k])  # type: ignore[union-attr]
        entries_chunk = SLICED_CHUNK_ELEMENTS
        own = np.unique(np.asarray(x.indptr)[kept] // entries_chunk)
        assert len(own) == -(-x.nnz // entries_chunk)
    finally:
        server.stop()


# =============================================================================
# The same arrays as prepare()
# =============================================================================


@pytest.mark.core
def test_the_served_arrays_are_the_ones_prepare_writes(tmp_path: Path) -> None:
    """The store a server presents holds the arrays ``prepare()`` writes for
    the same object: the same rows, gene-major entries and prefix counts, as
    cellucid-r's served store holds ``cellucid_prepare()``'s."""
    from cellucid.prepare_data import prepare

    source = _adata(n=2_000, m=12)
    del source.raw
    path = tmp_path / "prepared.zarr"
    prepare(path, format="zarr", data=source, dataset_id="served", dataset_name="Served")
    prepared = zarr.open_group(str(path), mode="r")
    store = PriorityStore.of_anndata(source)
    try:
        _, keys = _read(store)
        memory = {key: default_buffer_prototype().buffer.from_bytes(value) for key, value in keys.items()}
        served = zarr.open_group(zarr.storage.MemoryStore(store_dict=memory), mode="r", zarr_format=2)
        for key in ("X/indptr", "X/indices", "X/data", f"obs/{ORIGINAL_POSITION_COLUMN}",
                    f"varm/{PREFIX_COUNTS_KEY}", "obsm/X_umap", "uns/cellucid/priority/levels"):
            ours, theirs = served[key], prepared[key]
            assert ours.dtype == theirs.dtype, key
            assert ours.shape == theirs.shape, key
            # The expression entries in a served chunk's length (SERVED_ENTRY_CHUNK_ELEMENTS).
            entries = key in ("X/indices", "X/data")
            assert ours.chunks == ((min(ours.shape[0], SERVED_ENTRY_CHUNK_ELEMENTS),) if entries else theirs.chunks), key
            np.testing.assert_array_equal(ours[...], theirs[...], err_msg=key)
    finally:
        store.close()


# =============================================================================
# The server
# =============================================================================


def test_a_range_of_a_served_chunk_is_made_alone(monkeypatch: pytest.MonkeyPatch) -> None:
    """A served matrix's entries come in chunks of ``SERVED_ENTRY_CHUNK_ELEMENTS``
    (a request over loopback costs more than a small chunk moves), and a
    ``Range`` of one -- a gene, a subsample's first entries of a gene -- makes
    only the entries it covers, the same bytes as the chunk's, over HTTP and
    through the widget's ``answer_request`` alike; the last chunk's bytes
    past the array are its padding, zeros. A chunk of a matrix not laid out
    yet is answered 503 for a range as for the whole chunk."""
    monkeypatch.setattr(_served_store, "SERVED_ENTRY_CHUNK_ELEMENTS", 4096)
    source = _adata(n=3_000, m=40, seed=11)
    server = AnnDataServer(source, host="127.0.0.1", port=0, quiet=True, serve_web_ui=False)
    server.start_background()
    try:
        store = server._served.priority
        assert store is not None
        store.laid_out()
        metadata = json.loads(store.get(".zmetadata"))["metadata"]
        nnz = metadata["X/data/.zarray"]["shape"][0]
        assert metadata["X/data/.zarray"]["chunks"] == [min(nnz, 4096)]
        last = (nnz - 1) // 4096
        assert last >= 2
        laid = store._planned["X/data"].matrix
        asked: list[tuple[int, int]] = []
        entries = laid.entries
        monkeypatch.setattr(laid, "entries", lambda part, start, end, chunk: (asked.append((start, end)), entries(part, start, end, chunk))[1])
        assert server._server is not None
        host, port = server._server.server_address[:2]
        for part in ("indices", "data"):
            for chunk, (a, b) in [(1, (6, 401)), (0, (0, 4)), (last, (0, 4096 * 4 - 1)), (1, (4093 * 4, 4096 * 4 - 1))]:
                key = f"X/{part}/{chunk}"
                whole = store.get(key)
                assert whole is not None and len(whole) == 4096 * 4
                asked.clear()
                status, headers, body = server.answer_request("GET", f"_cellucid/anndata/served.zarr/{key}", f"bytes={a}-{b}")
                assert (status, body, headers["Content-Range"]) == (206, whole[a : b + 1], f"bytes {a}-{b}/{len(whole)}"), key
                # Only the entries the bytes cover, never past the array.
                base = chunk * 4096
                assert asked == [(base + a // 4, min(nnz, base + -(-(b + 1) // 4)))], (key, asked)
                connection = http.client.HTTPConnection(host, port, timeout=30)
                try:
                    connection.request("GET", f"/_cellucid/anndata/served.zarr/{key}", headers={"Range": f"bytes={a}-{b}"})
                    response = connection.getresponse()
                    assert (response.status, response.read()) == (206, whole[a : b + 1]), key
                finally:
                    connection.close()
        tail = store.get(f"X/data/{last}")
        assert tail is not None and not np.frombuffer(tail, dtype="<f4")[nnz - last * 4096 :].any()
    finally:
        server.stop()
    # Not counted yet (only a file's matrix, counted by the worker: where
    # each gene's values go is not known): a range of a chunk waits as the
    # whole chunk does.
    store = PriorityStore.of_anndata(source)
    try:
        array = store._planned["X/data"]
        array.matrix.layout.ready = lambda end: False  # type: ignore[method-assign]
        array.matrix.job.finished.clear()
        array.matrix.layout.counted.clear()
        body = store.body("X/data/0")
        assert body is not None and body.size == 4096 * 4
        with pytest.raises(_served_store.NotReady):
            body.read(0, 8)
    finally:
        store.close()


def test_what_takes_long_to_make_is_made_once_and_said_meanwhile(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A pass over a matrix, or over an array a file stores in chunks, can take
    minutes. The viewer takes a silent request for lost and sends it again, so
    a request is answered 503 with how far it is meanwhile, and however often a
    chunk is asked for, its pass runs once and what it made is taken."""
    path = tmp_path / "cells.h5ad"
    _adata().write_h5ad(path, compression="gzip")
    keys = ("X/indices/0", "X/data/0", f"varm/{PREFIX_COUNTS_KEY}/0.0", "obsm/X_umap/0.0", "obsp/connectivities/data/0")
    expected = {}
    with contextlib.closing(PriorityStore.of_file(classify_anndata_path(path))) as store:
        store.laid_out()
        expected = {key: store.get(key) for key in keys}
    let_go, passes = threading.Event(), []

    def slow(owner: type, name: str) -> None:
        make = getattr(owner, name)

        def made(self: Any, *args: Any, **kwargs: Any) -> Any:
            if threading.current_thread().name == "cellucid-making":
                passes.append(name)
                assert let_go.wait(60)
            return make(self, *args, **kwargs)

        monkeypatch.setattr(owner, name, made)

    slow(_served_store.GeneMajorLayout, "entries_now")
    slow(_served_store.GeneMajorLayout, "count_prefixes")
    slow(_served_store.Rows, "take")
    # The worker counts the matrix and lays nothing out: every chunk is asked for before its turn.
    stood = threading.Event()
    place = _served_store.GeneMajorLayout.place
    monkeypatch.setattr(_served_store.GeneMajorLayout, "place", lambda self: (stood.wait(60), place(self))[1])
    server = AnnDataServer(path, port=0, quiet=True, serve_web_ui=False, dataset_id="cells")
    try:
        answered_when_counted(server, "_cellucid/anndata/cells.zarr/X/indptr/0")
        monkeypatch.setattr(_served_store, "HELD_SECONDS", 0.01)

        def ask(key: str) -> tuple[int, dict[str, str], bytes]:
            return server.answer_request("GET", f"_cellucid/anndata/cells.zarr/{key}", None)

        for key in keys * 3:
            status, headers, body = ask(key)
            assert (status, headers["Retry-After"]) == (503, "1"), key
            what = "X is being reordered by gene, once" if key[0] in "Xv" else f"{'/'.join(key.split('/')[:2])} is being read from its file, once"
            assert body.decode().startswith(what), (key, body)
        # X's chunk for its indices and its data together, the counts, the embedding, the graph.
        assert sorted(passes) == ["count_prefixes", "entries_now", "take", "take"]
        let_go.set()
        monkeypatch.setattr(_served_store, "HELD_SECONDS", 60)
        for key in keys:
            assert ask(key)[::2] == (200, expected[key]), key
        assert passes.count("entries_now") == passes.count("count_prefixes") == 1
    finally:
        let_go.set()
        stood.set()
        server.stop()


def _laid_out(store: PriorityStore, path: str) -> None:
    """Wait for the layout of ``path``."""
    job = next(job for job in store._jobs if job.label == path)
    assert job.finished.wait(60)
    job.require()


def _few_of(matrix: sparse.csr_matrix, first: int) -> list[list[float]]:
    """Of the ``first`` stored values of ``matrix``, the cells with most distinct ones above 0 until 1,024 of them are
    said, sixteen cells at least: the sixteen smallest of each, and 48 spread over its larger ones."""
    ends = np.minimum(matrix.indptr, first)
    cells = [sorted({float(value) for value in matrix.data[start:end] if value > 0}) for start, end in zip(ends[:-1], ends[1:], strict=True)]
    few: list[list[float]] = []
    for held in sorted((held for held in cells if held), key=len, reverse=True):
        if len(few) >= 16 and sum(map(len, few)) >= 1024:
            break
        few.append(held if len(held) <= 64 else held[:16] + [held[16 + i * (len(held) - 16) // 48] for i in range(48)])
    return few


@pytest.mark.parametrize("form", ["csr", "csr in one piece", "csc", "csc in one piece", "csc by the gene", "dense", "dense in one piece", "dense by the gene", "dense, no gene at first"])
def test_a_store_says_a_few_cells_values_of_each_layout(tmp_path: Path, form: str) -> None:
    """However a matrix is stored, each cell's values are its own: where the
    first chunk holds one gene, the next one's are said with them, a chunk of
    zeros alone is passed over, and one in one piece says more than the few
    genes of its first cell."""
    rng = np.random.default_rng(3)
    counts = rng.poisson(2, (40, 12)) * (rng.random((40, 12)) < 0.7)
    counts[:, 0] = rng.integers(1, 9, 40)
    if form.endswith("no gene at first"):
        counts[:, :4] = 0
    values = np.log1p(counts / np.maximum(counts.sum(1, keepdims=True), 1) * 1e4).astype(np.float32)
    path = tmp_path / "cells.h5ad"
    ad.AnnData(obs=pd.DataFrame(index=[f"c{i}" for i in range(40)]), obsm={"X_umap": rng.random((40, 2))}).write_h5ad(path)
    with h5py.File(path, "a") as file:
        if form.startswith("dense"):
            stored = file.require_group("layers").create_dataset("logged", data=values, chunks={"dense": (40, 12), "dense in one piece": None, "dense by the gene": (40, 1)}.get(form, (40, 4)))
            stored.attrs.update({"encoding-type": "array", "encoding-version": "0.2.0"})
        else:
            matrix = sparse.csc_matrix(values) if form.startswith("csc") else sparse.csr_matrix(values)
            group = file.require_group("layers").create_group("logged")
            group.attrs.update({"encoding-type": f"{matrix.format}_matrix", "encoding-version": "0.1.0", "shape": np.asarray(matrix.shape)})
            for part in ("data", "indices", "indptr"):
                array = getattr(matrix, part)
                group.create_dataset(part, data=array, chunks=None if form.endswith("one piece") else (40 if form.endswith("the gene") and part != "indptr" else len(array),))
    with h5py.File(path, "r") as file:
        node = file["layers/logged"]
        source = None if form.startswith("dense") else sparse_source(node, None)
        said = _served_store._first_values(node if source is None else source.data.array, np.dtype(np.float32), 12, source)
    cells = said[_served_store.FIRST_VALUES_ATTRIBUTE]["cells"]
    whole = {tuple(sorted({float(value) for value in row if value > 0})) for row in values}
    assert len(cells) > 16 and max(map(len, cells)) > 1, "cells of few values: more of them are said"
    assert all(any(set(held) <= set(row) for row in whole) for held in cells)


def test_a_large_file_takes_the_disk_once_and_only_for_the_matrices_looked_at(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A matrix stored by cell takes its size on the disk once it is laid out
    by gene. What the viewer asks of every matrix as it opens (counts? scaled?)
    is said by the store, so a layer nobody looks at takes nothing; and the
    copy a layout decodes its source into goes when the layout is done, or has
    failed, on Windows too, which removes no file that is mapped."""
    adata = _adata()
    adata.layers["norm"] = sparse.csr_matrix(adata.X) / 3
    adata.layers["holed"] = adata.X.copy()
    adata.layers["holed"].data[:] = np.nan
    adata.raw.X.data[0] = -2
    path = tmp_path / "cells.h5ad"
    adata.write_h5ad(path, compression="gzip")

    def files(store: PriorityStore) -> set[str]:
        folder = store._folder.folder
        return set() if folder is None else {file.stem for file in folder.iterdir()}

    with contextlib.closing(PriorityStore.of_file(classify_anndata_path(path))) as store:
        metadata = json.loads(store.get(".zmetadata") or b"")["metadata"]
        first = {name: metadata[f"{name}/.zattrs"].get(_served_store.FIRST_VALUES_ATTRIBUTE) for name in ("X", "layers/norm", "layers/holed", "raw/X")}
        matrices = {"X": adata.X, "layers/norm": adata.layers["norm"], "raw/X": adata.raw.X}
        with h5py.File(path, "r") as file:
            chunk = {name: file[f"{name}/data"].chunks[0] for name in matrices}
        assert first == {
            **{
                name: {"whole": False, "smallest": float(matrix.data[: chunk[name]].min()), "largest": float(matrix.data[: chunk[name]].max())}
                | ({"cells": _few_of(matrix, chunk[name])} if name != "raw/X" else {})  # below 0: no log1p, and nothing more to say
                for name, matrix in matrices.items()
            },
            "layers/holed": None,  # missing values say nothing: the viewer reads on
        }
        _laid_out(store, "X")
        assert files(store) == {"X-indices", "X-data"}
        with contextlib.suppress(_served_store.NotReady):
            store.get("layers/norm/data/0")
        store._worker.wait([job for job in store._jobs if job.label == "layers/norm"], 60)
        assert files(store) == {"X-indices", "X-data", "layers-norm-indices", "layers-norm-data"}
        served, _ = _read(store)
        source = ad.read_h5ad(path)
        assert np.isnan(served.layers["holed"].data).all() and served.layers["holed"].nnz == source.layers["holed"].nnz
        del served.layers["holed"], source.layers["holed"]  # no missing value equals another
        _check(served, source)

    # A request still reading the decoded copy when the layout ends keeps it until it is answered.
    asked, let_go = threading.Event(), threading.Event()
    entries_now = _served_store.GeneMajorLayout.entries_now
    place = _served_store.GeneMajorLayout.place

    def reading(layout: Any, start: int, end: int) -> Any:
        layout.source.data.take(np.arange(3))
        asked.set()
        assert let_go.wait(60)
        return entries_now(layout, start, end)

    monkeypatch.setattr(_served_store.GeneMajorLayout, "entries_now", reading)
    monkeypatch.setattr(_served_store.GeneMajorLayout, "place", lambda layout: (asked.wait(60), place(layout))[1])
    monkeypatch.setattr(_served_store, "HELD_SECONDS", 0.01)
    with contextlib.closing(PriorityStore.of_file(classify_anndata_path(path))) as store:
        x = store._planned["X/data"].matrix  # type: ignore[attr-defined]
        assert x.layout.counted.wait(60)
        with pytest.raises(_served_store.NotReady):
            store.get("X/data/0")
        _laid_out(store, "X")
        assert any(name.startswith("source-") for name in files(store))
        let_go.set()
        for thread in store._makings._threads:
            thread.join(60)
        assert files(store) == {"X-indices", "X-data"}
        with contextlib.suppress(_served_store.NotReady):
            assert store.get("X/data/0") == served.X.data.tobytes()

    # A layout, or the last request after it, that fails with rows of the copy at hand lets them go too.
    def failing(layout: Any, *_range: int) -> Any:
        rows = layout.source.data.span(0, 3)
        raise EOFError(f"{len(rows)} rows, then the end")

    def failing_last(layout: Any, *_range: int) -> Any:
        assert layout.finished.wait(60)
        failing(layout)

    for ends, asks in ((failing, None), (place, failing_last)):
        monkeypatch.setattr(_served_store.GeneMajorLayout, "place", ends)
        monkeypatch.setattr(_served_store.GeneMajorLayout, "entries_now", asks or entries_now)
        with contextlib.closing(PriorityStore.of_file(classify_anndata_path(path))) as store:
            matrix = store._planned["X/data"].matrix  # type: ignore[attr-defined]
            assert matrix.job.finished.wait(60) if asks is None else matrix.layout.counted.wait(60)
            if asks is not None:
                with pytest.raises(EOFError):
                    matrix._entries_now(0, 3)
            assert not any(name.startswith("source-") for name in files(store))


def test_a_store_says_nothing_of_first_values_it_cannot_read() -> None:
    """The viewer then asks for the values themselves, and is told what is wrong with them."""

    class Damaged:
        shape, dtype, chunks = (8,), np.dtype(np.float32), (4,)

        def __getitem__(self, rows: object) -> np.ndarray:
            raise OSError("the chunk is damaged")

    class Stored(Damaged):
        def __init__(self, values: list[float]) -> None:
            self.values = np.asarray(values, dtype=np.float32)

        def __getitem__(self, rows: tuple[slice, ...]) -> np.ndarray:
            return self.values[rows]

    said = {_served_store.FIRST_VALUES_ATTRIBUTE: {"whole": True, "smallest": 1.0, "largest": 4.0, "past_one": 4.0}}
    assert _served_store._first_values(Stored([1, np.nan, 4, 2, 0.5]), np.dtype(np.float32), 3) == said
    assert _served_store._first_values(Stored([1, np.inf, 4, 2, 0.5]), np.dtype(np.float32), 3) == {}
    assert _served_store._first_values(Damaged(), np.dtype(np.float32), 3) == {}


def test_closing_a_store_ends_what_it_is_making(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A pass made for a request ends at its next step once the store closes,
    and the files it maps are let go before their folder is removed."""
    path = tmp_path / "cells.h5ad"
    _adata().write_h5ad(path)
    began = threading.Event()
    scanned = _served_store.GeneMajorLayout._scanned

    def scan(self: Any, *args: Any) -> None:
        began.set()
        assert self._stop.wait(60)
        scanned(self, *args)

    monkeypatch.setattr(_served_store.GeneMajorLayout, "_scanned", scan)
    monkeypatch.setattr(_served_store.GeneMajorLayout, "place", lambda self: self._stop.wait(60))
    store = PriorityStore.of_file(classify_anndata_path(path))
    try:
        matrix = store._planned["X/data"].matrix  # type: ignore[attr-defined]
        assert matrix.layout.counted.wait(60)
        monkeypatch.setattr(_served_store, "HELD_SECONDS", 0.01)
        with pytest.raises(_served_store.NotReady):
            store.get("X/data/0")
        assert began.wait(60)
        [making], [thread] = store._makings._open.values(), store._makings._threads
    finally:
        store.close()
    assert not thread.is_alive() and "closed" in str(making.exception())


def test_a_store_of_a_file_names_the_files_version_and_any_other_names_none(tmp_path: Path) -> None:
    path, folder = tmp_path / "cells.h5ad", tmp_path / "cells.zarr"
    _adata().write_h5ad(path)
    _adata().write_zarr(folder)

    def version(source: Any) -> str | None:
        server = AnnDataServer(source, port=0, quiet=True, serve_web_ui=False)
        try:
            named = server._datasets_document()["datasets"][0]["anndata"]["file"].get("version")
            assert named == server._served.priority.version
            return named
        finally:
            server.stop()

    first = version(path)
    assert first is not None
    assert version(path) == first, "a later server of the same file names the same version"
    path.touch()
    assert version(path) not in (None, first), "a file written again is another version"
    # Nothing tells one of these from a later one.
    assert version(_adata()) is None
    assert version(folder) is None


def test_the_server_publishes_the_store_and_the_widget_reads_the_same_keys(tmp_path: Path) -> None:
    source = _adata()
    server = AnnDataServer(source, port=0, quiet=True, serve_web_ui=False)
    try:
        document = server._datasets_document()["datasets"][0]
        assert (document["id"], document["anndata"]["file"]) == (
            "served",
            {"url": "_cellucid/anndata/served.zarr/", "kind": "zarr", "layout": "folder"},
        )
        assert (server.server_info["format"], server.server_info["n_cells"]) == ("zarr", source.n_obs)
        store = server._served.priority
        assert store is not None
        for key in (".zmetadata", "X/indptr/0", f"obs/{ORIGINAL_POSITION_COLUMN}/0", f"varm/{PREFIX_COUNTS_KEY}/0.0"):
            status, headers, body = server.answer_request("GET", f"_cellucid/anndata/served.zarr/{key}", None)
            assert (status, body) == (200, store.get(key)), key
            assert headers["ETag"] == store.etag
        status, headers, body = server.answer_request("GET", "_cellucid/anndata/served.zarr/X/indptr/0", "bytes=0-3")
        assert (status, body) == (206, store.get("X/indptr/0")[:4])
        for absent in ("X/indptr/99", "X/nothing/0", "X/indptr/x", "../x", "obs"):
            assert server.answer_request("GET", f"_cellucid/anndata/served.zarr/{absent}", None)[0] == 404, absent
    finally:
        server.stop()
    assert not store._finalizer.alive


def test_the_served_chunks_are_the_ones_prepare_writes(tmp_path: Path) -> None:
    """Every array the served store and ``prepare()`` both hold is chunked alike,
    by the one set of constants (:mod:`cellucid.prepare_data._store`): per-cell
    arrays by ``CELL_CHUNK_ELEMENTS``, anything read whole by
    ``WHOLE_CHUNK_ELEMENTS`` -- on a dataset whose per-cell arrays span several
    chunks -- except the expression entries, which a server serves in chunks
    of ``SERVED_ENTRY_CHUNK_ELEMENTS`` (a request over loopback costs more than
    a file's chunk moves)."""
    from cellucid.prepare_data import prepare
    from cellucid.prepare_data._store import CELL_CHUNK_ELEMENTS

    n = CELL_CHUNK_ELEMENTS + 4_000
    rng = np.random.default_rng(5)
    x = sparse.random(n, 6, density=0.2, format="csr", dtype=np.float32, random_state=5)
    source = ad.AnnData(
        X=x,
        obs=pd.DataFrame(
            {
                "cell_type": pd.Categorical(rng.choice(["a", "b", "c"], n)),
                "score": rng.random(n).astype(np.float32),
                "name": [f"n{i % 11}" for i in range(n)],
            },
            index=pd.Index([f"cell-{i}" for i in range(n)], dtype=object),
        ),
        var=pd.DataFrame(index=pd.Index([f"g{j}" for j in range(6)], dtype=object)),
    )
    source.obsm["X_umap"] = rng.random((n, 2)).astype(np.float32)
    path = tmp_path / "prepared.zarr"
    prepare(path, format="zarr", zarr_format=2, data=source, dataset_id="served", dataset_name="Served")
    prepared = zarr.open_group(str(path), mode="r")
    store = PriorityStore.of_anndata(source)
    try:
        _, keys = _read(store)
        memory = {key: default_buffer_prototype().buffer.from_bytes(value) for key, value in keys.items()}
        served = zarr.open_group(zarr.storage.MemoryStore(store_dict=memory), mode="r", zarr_format=2)
        compared = []
        for area in ("obs", "obsm", "X", "var", "varm"):

            def arrays(group: zarr.Group, prefix: str) -> dict[str, zarr.Array]:
                found = {}
                for name, node in group.members():
                    if isinstance(node, zarr.Array):
                        found[f"{prefix}/{name}"] = node
                    else:
                        found.update(arrays(node, f"{prefix}/{name}"))
                return found

            ours, theirs = arrays(served[area], area), arrays(prepared[area], area)
            for key in sorted(set(ours) & set(theirs)):
                if key in ("X/data", "X/indices"):
                    assert ours[key].chunks == (min(ours[key].shape[0], SERVED_ENTRY_CHUNK_ELEMENTS),), key
                else:
                    assert ours[key].chunks == theirs[key].chunks, key
                compared.append(key)
                assert dict(ours[key].attrs) == dict(theirs[key].attrs), key
        silent = [
            path for path, node in served.members(max_depth=None)
            if isinstance(node, zarr.Array) and node.attrs.get(EVERY_CHUNK_STORED) is not True
        ]
        assert silent == [], "every array says all its chunks are stored"
        for key in (f"obs/{ORIGINAL_POSITION_COLUMN}", "obs/score", "obs/cell_type/codes", "obsm/X_umap", "X/data", "X/indices"):
            assert key in compared, key
        assert served[f"obs/{ORIGINAL_POSITION_COLUMN}"].chunks == (CELL_CHUNK_ELEMENTS,)
    finally:
        store.close()


@pytest.mark.parametrize("form", ["csr", "csc", "dense"])
def test_an_object_is_served_from_a_snapshot_edits_after_never_mix_in(form: str) -> None:
    """The store holds the object as it was when it was made: an array changed
    in place afterwards (``np.log1p(adata.X.data, out=adata.X.data)``) is not
    seen, in any chunk, so the bytes under the store's one ETag never mix two
    versions."""
    source = _adata(n=900, m=7, form=form, seed=8)
    before = source.copy()
    store = PriorityStore.of_anndata(source)
    try:
        store.laid_out()
        values = source.X.data if sparse.issparse(source.X) else source.X
        np.log1p(values, out=values)
        source.layers["dense"] += 100
        source.obsm["X_umap"][:] = -1
        served, _ = _read(store)
    finally:
        store.close()
    order = served.obs[ORIGINAL_POSITION_COLUMN].to_numpy().astype(np.int64)
    _same(sparse.csr_matrix(served.X), sparse.csr_matrix(before.X)[order])
    _same(served.layers["dense"], before.layers["dense"][order])
    _same(served.obsm["X_umap"], before.obsm["X_umap"][order])


@pytest.mark.parametrize("form", ["csr", "csc", "dense"])
def test_an_object_s_matrices_are_read_only_while_the_worker_lays_them_out(form: str, monkeypatch: pytest.MonkeyPatch) -> None:
    """The store is made at once, its matrices laid out by the worker after:
    while the worker reads an array of the object it is read-only, so an
    in-place change is refused by numpy rather than mixed into what is
    served; a key of a matrix not laid out yet -- its entries, its prefix
    counts, a dense strip -- is made at once from that snapshot, the bytes the
    layout then holds, and every other key answered at once; once laid out,
    the arrays are writeable again and the snapshot is the object as it was
    shown. An ``obsm`` array is copied (its snapshot) by the same worker,
    under the same rule."""
    from cellucid import _served_store
    from cellucid.prepare_data._gene_major import GeneMajorLayout

    gate = threading.Event()
    real_place, real_dense = GeneMajorLayout.place, _served_store._DenseGeneMajor.lay_out
    real_copy = _served_store._DenseSnapshot.copy

    def held_copy(snapshot: Any) -> None:
        gate.wait(30)
        real_copy(snapshot)

    def held_place(layout: GeneMajorLayout) -> Any:
        # The worker's layout is held. A key asked for meanwhile places a
        # part of the matrix on the asking thread, which nothing holds.
        if threading.current_thread() is not threading.main_thread():
            gate.wait(30)
        return real_place(layout)

    def held_dense(laid: Any) -> None:
        gate.wait(30)
        real_dense(laid)

    monkeypatch.setattr(GeneMajorLayout, "place", held_place)
    monkeypatch.setattr(_served_store._DenseGeneMajor, "lay_out", held_dense)
    monkeypatch.setattr(_served_store._DenseSnapshot, "copy", held_copy)
    source = _adata(n=900, m=7, form=form, seed=8)
    before = source.copy()
    store = PriorityStore.of_anndata(source)
    try:
        values = source.X.data if sparse.issparse(source.X) else source.X
        assert not values.flags.writeable
        umap = source.obsm["X_umap"]
        assert not umap.flags.writeable
        # A key of a matrix not laid out yet is made at once from the
        # snapshot, the bytes the layout will hold (and a range of it, only
        # its bytes); an obsm array not copied yet likewise; the first
        # view's keys wait for nothing either.
        keys = ["X/data/0", "X/indices/0", f"varm/{PREFIX_COUNTS_KEY}/0.0"] if form != "dense" else ["X/0.0"]
        keys.append("obsm/X_umap/0.0")
        during = {key: store.get(key) for key in keys}
        assert all(value is not None for value in during.values())
        ranged = store.body(keys[0])
        assert ranged is not None and ranged.read(4, 12) == during[keys[0]][4:12]
        for key in (".zmetadata", "obs/_index/0"):
            assert store.get(key) is not None
        gate.set()
        store.laid_out()
        assert {key: store.get(key) for key in keys} == during
        assert values.flags.writeable and umap.flags.writeable
        np.log1p(values, out=values)
        umap[:] = -1
        served, _ = _read(store)
    finally:
        gate.set()
        store.close()
    order = served.obs[ORIGINAL_POSITION_COLUMN].to_numpy().astype(np.int64)
    _same(sparse.csr_matrix(served.X), sparse.csr_matrix(before.X)[order])
    _same(served.obsm["X_umap"], before.obsm["X_umap"][order])


def test_an_object_s_matrix_is_stored_as_prepare_stores_it() -> None:
    """float64 values float32 holds are served as float32, stored zeros
    dropped, duplicate coordinates summed (``prepare()``'s functions); integer
    counts above 2^24 stay float64; a non-finite value is refused as by
    ``prepare()``."""
    n, m = 300, 5
    rows = np.array([0, 0, 3, 3, 7, 9, 299], dtype=np.int32)
    cols = np.array([1, 1, 2, 4, 0, 3, 4], dtype=np.int32)
    vals = np.array([0.5, 0.25, 0.0, 2.0, 1.5, 0.0, 3.0], dtype=np.float64)
    x = sparse.coo_matrix((vals, (rows, cols)), shape=(n, m)).tocsr()
    # tocsr() sums duplicates; put the duplicate and the stored zeros back as a file or scipy op leaves them.
    x = sparse.csr_matrix((vals[np.argsort(rows, kind="stable")], cols[np.argsort(rows, kind="stable")],
                           np.concatenate([[0], np.cumsum(np.bincount(rows, minlength=n))])), shape=(n, m))
    assert not x.has_canonical_format
    adata = ad.AnnData(X=x, obs=pd.DataFrame(index=[f"c{i}" for i in range(n)]))
    store = PriorityStore.of_anndata(adata)
    try:
        served, _ = _read(store)
    finally:
        store.close()
    assert served.X.dtype == np.float32
    order = served.obs[ORIGINAL_POSITION_COLUMN].to_numpy().astype(np.int64)
    expected = sparse.csr_matrix(x)
    expected.sum_duplicates()
    expected.eliminate_zeros()
    _same(served.X, expected.astype(np.float32)[order])
    assert served.X.nnz == expected.nnz == 4
    big = ad.AnnData(X=sparse.csr_matrix(np.array([[2.0**25, 1.0]] * 3)), obs=pd.DataFrame(index=["a", "b", "c"]))
    store = PriorityStore.of_anndata(big)
    try:
        assert _read(store)[0].X.dtype == np.float64
    finally:
        store.close()
    broken = ad.AnnData(X=sparse.csr_matrix(np.array([[np.inf, 1.0], [0.0, 2.0]])), obs=pd.DataFrame(index=["a", "b"]))
    with refused("argument-not-finite"):
        PriorityStore.of_anndata(broken)
    # NaN is a missing value, stored as an entry.
    store = PriorityStore.of_anndata(ad.AnnData(X=sparse.csr_matrix(np.array([[np.nan, 1.0], [0.0, 2.0]])), obs=pd.DataFrame(index=["a", "b"])))
    try:
        served, _ = _read(store)
    finally:
        store.close()
    assert served.X.nnz == 3 and np.isnan(served.X.toarray()[served.obs[ORIGINAL_POSITION_COLUMN].to_numpy() == 0, 0]).all()


def test_a_scratch_folder_goes_once_the_processes_that_are_ending_let_it_go(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """What holds a file of it is a file that is open on Windows, and a folder nobody may change elsewhere."""
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    scratch = Scratch()
    folder = scratch.path()
    profile = folder / "profile"
    profile.mkdir()
    with (profile / "data").open("w") as held:
        profile.chmod(0o500)

        def let_go(_seconds: float) -> None:
            held.close()
            profile.chmod(0o700)

        monkeypatch.setattr(_scratch, "time", SimpleNamespace(monotonic=lambda: 0.0, sleep=let_go))
        scratch.close(wait=30)
    assert not folder.exists()


def test_a_scratch_array_takes_its_space_when_it_is_made_or_is_refused(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A write through a memory map that finds no block left ends the process
    (SIGBUS): an array laid out for the viewer has them all from the start,
    and an object there is no room for is refused by the call that shows it,
    in words that say what to do."""
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    scratch = Scratch(threading.Event())
    try:
        made = scratch.array("a", np.dtype(np.float32), (1000, 700))
        assert made.shape == (1000, 700) and not made.any()
        [file] = scratch.path().iterdir()
        if hasattr(os, "posix_fallocate"):
            assert file.stat().st_blocks * 512 >= made.nbytes

        def full(*_: object) -> None:
            raise OSError(errno.ENOSPC, "No space left on device")

        with monkeypatch.context() as patch:
            patch.setattr(os, "posix_fallocate", full, raising=False)
            with pytest.raises(OSError) as refused_there:
                scratch.array("b", np.dtype(np.float32), (1000, 700))
        assert refused_there.value.errno == errno.ENOSPC
        assert str(tmp_path) in str(refused_there.value)
        assert list(scratch.path().iterdir()) == [file]
        del made
    finally:
        scratch.close()
    free = shutil.disk_usage(tmp_path)
    monkeypatch.setattr(shutil, "disk_usage", lambda folder: free._replace(free=1000))
    for matrix in (sparse.random(300, 40, density=0.5, format="csr", dtype=np.float32, random_state=0), np.ones((300, 40), dtype=np.float32)):
        adata = ad.AnnData(matrix)
        with pytest.raises(OSError) as refused:
            PriorityStore.of_anndata(adata)
        assert refused.value.errno == errno.ENOSPC
        values = adata.X.data if sparse.issparse(adata.X) else adata.X
        assert values.flags.writeable
    assert list(tmp_path.iterdir()) == []


def test_what_a_served_file_s_store_cannot_give_is_refused_in_the_server_s_words(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The page says what the server knows: a matrix there is no room to lay
    out is refused by the code of the rule and in words that say what to do,
    over HTTP and to a widget alike. The words of an error the server did not
    foresee may name files of the computer: the answer says where it is shown."""
    path = tmp_path / "cells.h5ad"
    _adata().write_h5ad(path)
    temporary = tmp_path / "temporary"
    temporary.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(temporary))
    free = shutil.disk_usage(tmp_path)
    monkeypatch.setattr(shutil, "disk_usage", lambda folder: free._replace(free=1000))

    def full(*_: object) -> None:
        raise OSError(errno.ENOSPC, "No space left on device")

    monkeypatch.setattr(os, "posix_fallocate", full, raising=False)
    server = AnnDataServer(path, port=0, quiet=True, serve_web_ui=False, dataset_id="cells")
    server.start_background()
    assert server._server is not None
    host, port = server._server.server_address[:2]
    route = "_cellucid/anndata/cells.zarr/X/data/0"

    def refusal() -> tuple[int, str | None, str]:
        while True:
            connection = http.client.HTTPConnection(host, port, timeout=60)
            try:
                connection.request("GET", f"/{route}", headers={"Origin": "https://app.cellucid.com"})
                response = connection.getresponse()
                answer = (response.status, response.headers.get("Cellucid-Refusal"), response.read().decode())
                exposed = response.headers["Access-Control-Expose-Headers"]
            finally:
                connection.close()
            if answer[0] != 503:
                break
            threading.Event().wait(0.05)
        assert "Cellucid-Refusal" in exposed.split(", ")
        status, headers, body = server.answer_request("GET", route, None)
        assert (status, headers.get("Cellucid-Refusal"), body.decode()) == answer
        return answer

    try:
        status, code, said = refusal()
        assert (status, code) == (500, "viewer-layout-failed")
        assert str(temporary) in said and "TMPDIR" in said and str(path) not in said

        def broken(_store: PriorityStore, key: str) -> None:
            raise KeyError(f"{path}: {key}")

        monkeypatch.setattr(PriorityStore, "body", broken)
        status, code, said = refusal()
        assert (status, code) == (500, "viewer-fault")
        assert said and str(path) not in said
    finally:
        server.stop()


def test_a_killed_process_s_scratch_folder_is_removed_by_the_next_store(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """The next store removes the folder of a process of this computer and
    process-id namespace that has ended, and no other: not a running one's, nor
    one of another computer or container that shares the temporary folder (a
    cluster's nodes, containers of one host), whose process ids say nothing
    here, nor one that names no owner."""
    import os
    import socket

    from cellucid import _scratch

    monkeypatch.setattr(_scratch.tempfile, "tempdir", str(tmp_path))
    from cellucid._owners import _namespace

    host = socket.gethostname()
    here = f"{host}.{_namespace()}"
    folders = {
        name: tmp_path / f"cellucid-scratch-{owner}x1"
        for name, owner in {
            "dead": f"{here}.999999999.",
            "alive": f"{here}.{os.getppid()}.",
            "elsewhere": f"another-{here}.999999999.",
            # Namespace "1" stands in for a container's: the kernel numbers none so.
            "another-container": f"{host}.1.999999999.",
            "a-bare-id": "999999999.",
            "unnamed": "",
        }.items()
    }
    for folder in folders.values():
        folder.mkdir()
        (folder / "X-data.npy").write_bytes(b"x" * 100)
    store = PriorityStore.of_anndata(_adata(n=50, m=4))
    try:
        # The store makes its folder (removing the ended ones first) when its
        # worker writes the first layout, which may not have run yet.
        store.laid_out()
        assert [name for name, folder in folders.items() if not folder.exists()] == ["dead"]
        mine = store._folder.folder
        assert mine is not None and mine.name.startswith(f"cellucid-scratch-{here}.{os.getpid()}.")
        # Nor does another computer, where this process's id names none that runs, remove this store's.
        from cellucid import _owners

        with monkeypatch.context() as other:
            other.setattr(_owners, "this_host", lambda: "another-host")
            other.setattr(_owners, "process_alive", lambda pid: False)
            assert _scratch.remove_stale_scratch() == []
        # Nor does a container of this computer, which numbers its processes on its own.
        with monkeypatch.context() as other:
            other.setattr(_owners, "_namespace", lambda: "1")
            other.setattr(_owners, "process_alive", lambda pid: False)
            assert mine not in _scratch.remove_stale_scratch()
        assert mine.exists()
    finally:
        store.close()
    assert not mine.exists()


def test_every_file_a_store_maps_is_let_go_however_it_ends(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A store maps files: an object's snapshots and gene-major layouts in its
    scratch folder, a file's arrays decoded there, a file's uncompressed arrays
    where they lie. Closed, dropped without a close, or failing while it is
    made, it lets every mapping go before its folder is removed (Windows
    removes no mapped file, and lets no program replace one), and the source
    file it read can be replaced."""
    from cellucid import _scratch
    from cellucid.prepare_data._gene_major import GeneMajorLayout

    monkeypatch.setattr(_scratch.tempfile, "tempdir", str(tmp_path))
    adata = _adata(n=50, m=4)

    def scratch_folders() -> list[Path]:
        return sorted(tmp_path.glob("cellucid-scratch-*"))

    # Closed.
    store = PriorityStore.of_anndata(adata)
    _read(store)
    folder = store._folder.folder
    assert folder is not None and mapped_files(folder) != []
    store.close()
    assert mapped_files(tmp_path) == [] and not folder.exists()
    with refused("viewer-store-closed"):
        store.get("X/data/0")

    # Dropped: the store lets go as it is collected, with no close.
    store = PriorityStore.of_anndata(adata)
    _read(store)
    folder = store._folder.folder
    assert folder is not None and mapped_files(folder) != []
    del store
    assert mapped_files(tmp_path) == [] and not folder.exists()

    # A chunk asked for as the layout ends (placed between the read's check
    # and its making) is made from the layout's files: what the store keeps
    # of it is let go with the rest, and so is what the thread that made it
    # holds, which a busy machine puts aside once its chunk is taken.
    store = PriorityStore.of_anndata(adata)
    store.laid_out()
    laid = store._planned["X/data"].matrix
    monkeypatch.setattr(laid.layout, "ready", lambda end: False)
    hand_over = Future.set_result

    def put_aside(making: Future[Any], made: object) -> None:
        hand_over(making, made)
        time.sleep(0.3)

    with monkeypatch.context() as busy:
        busy.setattr(Future, "set_result", put_aside)
        assert store.get("X/data/0") is not None
        folder = store._folder.folder
        assert folder is not None
        store.close()
        assert mapped_files(tmp_path) == [] and not folder.exists()

    # A file: its arrays in one piece mapped where they lie, chunked ones decoded.
    source = tmp_path / "source.h5ad"
    adata.write_h5ad(source)
    store = PriorityStore.of_file(classify_anndata_path(source))
    _read(store)
    assert mapped_files(source) != []
    store.close()
    assert mapped_files(tmp_path) == [] and scratch_folders() == []
    replacement = tmp_path / "replacement.h5ad"
    shutil.copy2(source, replacement)
    replacement.replace(source)

    # Failing while it is made (the counting pass of an object's matrix runs
    # as the store is made), its source arrays writeable again.
    real_count = GeneMajorLayout.count

    failure = RuntimeError("layout failed")

    def fail(*_args: object) -> None:
        raise failure

    monkeypatch.setattr(GeneMajorLayout, "count", fail)
    with pytest.raises(RuntimeError) as raised:
        PriorityStore.of_anndata(adata)
    assert raised.value is failure
    # The error is alive (as it is while the store is closed): it holds no mapping.
    assert raised.value.__traceback__ is not None
    assert mapped_files(tmp_path) == [] and scratch_folders() == []
    assert adata.X.data.flags.writeable
    monkeypatch.setattr(GeneMajorLayout, "count", real_count)

    # Failing in the worker, its output files mapped in the frames the error passed through.
    real_place = GeneMajorLayout.place

    def fail_placing(layout: GeneMajorLayout) -> None:
        layout._outputs(int(layout.indptr[-1]))  # type: ignore[index]
        raise RuntimeError("placing failed")

    monkeypatch.setattr(GeneMajorLayout, "place", fail_placing)
    store = PriorityStore.of_anndata(adata)
    with pytest.raises(RuntimeError):
        store.laid_out()
    with refused("viewer-layout-failed") as told:
        store.get("X/data/0")
    assert isinstance(told.value.__cause__, RuntimeError) and str(told.value.__cause__) in str(told.value)
    assert adata.X.data.flags.writeable
    store.close()
    assert mapped_files(tmp_path) == [] and scratch_folders() == []
    monkeypatch.setattr(GeneMajorLayout, "place", real_place)

    # Dropped in a reference cycle while its matrix is laid out: it goes when
    # Python next collects, in whichever thread that is. In the layout's own,
    # the pass under way maps the folder's files; Zarr's is the one the layout
    # reads through. The layout ends before the folder goes, and no thread
    # waits for one that waits for it.
    stored = tmp_path / "source.zarr"
    adata.write_zarr(stored)
    real_block = GeneMajorLayout._place_block

    async def collected_by_zarr() -> None:
        gc.collect()

    for collect in (gc.collect, lambda: sync(collected_by_zarr())):
        dropped = threading.Event()

        def collecting(layout: GeneMajorLayout, *args: Any, dropped: threading.Event = dropped, collect: Callable[[], object] = collect) -> np.ndarray:
            assert dropped.wait(30)
            collect()
            return real_block(layout, *args)

        monkeypatch.setattr(GeneMajorLayout, "_place_block", collecting)
        store = PriorityStore.of_file(classify_anndata_path(stored))
        store.itself = store  # type: ignore[attr-defined]
        laying_out = store._worker._thread
        assert laying_out is not None
        del store
        dropped.set()
        laying_out.join(30)
        assert not laying_out.is_alive()
        for thread in threading.enumerate():
            if thread.name == "cellucid-release":
                thread.join(30)
        assert mapped_files(tmp_path) == [] and scratch_folders() == []


def test_a_dense_file_matrix_in_whole_row_chunks_is_laid_out_once(tmp_path: Path) -> None:
    """A dense X stored in chunks of whole rows is read once, by blocks of rows,
    into a gene-major layout, and every gene after is a slice of it: the file's
    chunks are decoded once, not once a gene."""
    import h5py

    # A strip of 87 genes (2^18 values over 3,000 rows) is narrower than a chunk of 200.
    n, m = 3_000, 200
    rng = np.random.default_rng(4)
    x = rng.random((n, m)).astype(np.float32)
    adata = ad.AnnData(X=x, obs=pd.DataFrame(index=[f"c{i}" for i in range(n)]))
    path = tmp_path / "dense.h5ad"
    adata.write_h5ad(path)
    with h5py.File(path, "r+") as file:
        del file["X"]
        file.create_dataset("X", data=x, chunks=(100, m), compression="gzip")
        file["X"].attrs["encoding-type"] = "array"
        file["X"].attrs["encoding-version"] = "0.2.0"
    store = PriorityStore.of_file(classify_anndata_path(path))
    try:
        reads = []
        source = store._planned["X"].array  # type: ignore[attr-defined]
        original = type(source).__getitem__

        class Counting(type(source)):  # type: ignore[misc]
            def __getitem__(self, key):  # type: ignore[no-untyped-def]
                reads.append(key)
                return original(self, key)

        source.__class__ = Counting
        served, _ = _read(store)
        once = len(reads)
        np.testing.assert_array_equal(served.X, x[served.obs[ORIGINAL_POSITION_COLUMN].to_numpy().astype(np.int64)])
        _read(store)
        assert len(reads) == once, "laid out once"
    finally:
        store.close()


@pytest.mark.parametrize("stored", ["chunked gzip", "contiguous", "zarr"])
def test_rows_in_any_order_are_one_take_from_the_decoded_or_mapped_source(
    tmp_path: Path, stored: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A source array is read by rows in any order (repeats included, and a
    column window of a 2-D one) exactly as numpy indexes it: an uncompressed
    HDF5 array in one piece mapped in place (no copy), any other decoded once
    into the scratch folder, each source chunk when a read first needs it.
    Every mapping -- the source's, the decoded copies' -- is let go on close,
    so the files can be removed and replaced on every system."""
    import h5py

    from cellucid._source_arrays import Rows, Vector

    # h5py names the default driver "windows" on Windows (HDF5's Windows
    # driver is the sec2 driver there): an array is mapped by what its file's
    # driver is, not by that name.
    monkeypatch.setattr(h5py.File, "driver", property(lambda _file: "windows"))
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    rng = np.random.default_rng(3)
    matrix = rng.random((5003, 7)).astype(np.float32)
    vector = rng.integers(0, 1000, 20011).astype(np.int32)
    if stored == "zarr":
        group = zarr.open_group(str(tmp_path / "s.zarr"), mode="w", zarr_format=2)
        group.create_array("m", data=matrix, chunks=(512, 3))
        group.create_array("v", data=vector, chunks=(1000,))
        arrays = (group["m"], group["v"])
    else:
        file = h5py.File(tmp_path / "s.h5", "w")
        options = {"chunks": True, "compression": "gzip"} if stored == "chunked gzip" else {}
        file.create_dataset("m", data=matrix, **options)
        file.create_dataset("v", data=vector, **options)
        arrays = (file["m"], file["v"])
    scratch = Scratch(threading.Event())
    rows_of_matrix = Rows(arrays[0], scratch)
    rows_of_vector = Vector(arrays[1], scratch)
    picks = rng.integers(0, 5003, 3000)
    picks[:10] = picks[0]
    np.testing.assert_array_equal(rows_of_matrix.take(picks), matrix[picks])
    np.testing.assert_array_equal(rows_of_matrix.take(picks, slice(2, 5)), matrix[picks, 2:5])
    np.testing.assert_array_equal(rows_of_matrix.take(np.zeros(0, dtype=np.int64)), matrix[:0])
    starts = rng.integers(0, 20000, 500)
    ends = starts + rng.integers(0, 11, 500)
    want = np.concatenate([vector[a:b] for a, b in zip(starts, ends, strict=True)])
    np.testing.assert_array_equal(rows_of_vector.ranges(starts, ends), want)
    copied = scratch.folder is not None and any(path.name.startswith("source-") for path in scratch.folder.iterdir())
    assert copied == (stored != "contiguous")
    assert mapped_files(tmp_path) != []
    folder = scratch.folder
    scratch.close()
    assert mapped_files(tmp_path) == []
    assert folder is None or not folder.exists()
    with refused("viewer-store-closed"):
        rows_of_matrix.take(picks)


def test_obs_of_every_encoding_is_cut_straight_in_served_order() -> None:
    """``obs`` is written without a copy in served order: anndata writes the
    frame's empty head (encodings, column order, categories) and each per-cell
    array -- the index under its own name, a numeric or boolean column, a
    categorical's codes (8- and 16-bit), a nullable column's values and mask, a
    string array -- is cut straight from the column in priority order, in
    ``CELL_CHUNK_ELEMENTS`` chunks, the position column last. anndata reads it
    back as the frame in served order, value for value."""
    from cellucid.prepare_data._data import held_frame
    from cellucid.prepare_data._store import CELL_CHUNK_ELEMENTS

    n = CELL_CHUNK_ELEMENTS + 777
    rng = np.random.default_rng(13)
    missing = rng.random(n) < 0.1
    obs = pd.DataFrame(
        {
            "small": pd.Categorical(rng.choice(["a", "b", "c"], n), categories=["c", "b", "a"], ordered=True),
            "wide": pd.Categorical.from_codes(rng.integers(0, 300, n), [f"t{i:03d}" for i in range(300)]),
            "score": rng.normal(size=n),
            "count": rng.integers(0, 1000, n).astype(np.int32),
            "keep": rng.random(n) < 0.5,
            "maybe": pd.array(np.where(missing, None, rng.integers(0, 9, n)), dtype="Int64"),
            "flag": pd.array(np.where(missing, None, rng.random(n) < 0.5), dtype="boolean"),
            "unique": np.array([f"u{i}" for i in range(n)], dtype=object),
            "repeated": pd.array(np.where(missing, None, rng.choice(["x", "y"], n)), dtype="string"),
        },
        index=pd.Index([f"cell-{i}" for i in range(n)], dtype=object, name="barcode"),
    )
    source = ad.AnnData(X=sparse.random(n, 3, density=0.2, format="csr", dtype=np.float32, random_state=1), obs=obs)
    store = PriorityStore.of_anndata(source)
    try:
        served, keys = _read(store)
        documents = {key[: -len("/.zarray")]: json.loads(value) for key, value in keys.items() if key.startswith("obs/") and key.endswith("/.zarray")}
    finally:
        store.close()
    order = served.obs[ORIGINAL_POSITION_COLUMN].to_numpy().astype(np.int64)
    expected = held_frame(obs, "obs", "obs")[0].iloc[order]
    assert list(served.obs.columns) == [*obs.columns, ORIGINAL_POSITION_COLUMN]
    assert served.obs.index.name == "barcode"
    assert served.obs.index.tolist() == expected.index.tolist()
    pd.testing.assert_frame_equal(served.obs.drop(columns=[ORIGINAL_POSITION_COLUMN]), expected, check_index_type=False)
    assert sorted(order.tolist()) == list(range(n)) and order.tolist() != list(range(n))
    per_cell = {path: document for path, document in documents.items() if document["shape"] == [n]}
    # The index, each column (a categorical's codes; a nullable one's values and mask) and the positions.
    assert len(per_cell) == 1 + 9 + 2 + 1
    assert all(document["chunks"] == [CELL_CHUNK_ELEMENTS] for document in per_cell.values())
    assert documents["obs/wide/codes"]["dtype"] == "<i2" and documents["obs/small/codes"]["dtype"] == "|i1"


def answered_when_counted(server: AnnDataServer, path: str) -> tuple[int, dict[str, str], bytes]:
    """The answer to ``path`` once the store has counted the file's matrix: a
    key of X asked for before then is ``503`` with ``Retry-After`` (the
    store's worker counts it in the background after the server starts), and
    is asked again after that wait, as the viewer does."""
    while True:
        status, headers, body = server.answer_request("GET", path, None)
        if status != 503:
            return status, headers, body
        threading.Event().wait(min(0.05, float(headers.get("Retry-After") or 0.05)))


def test_a_file_replaced_or_rewritten_while_it_is_served_is_refused_with_why_not_failed(tmp_path: Path) -> None:
    """A file written again while a server serves it (from a notebook beside
    ``cellucid serve``) would have every chunk answered 500 with an HDF5
    error ("wrong B-tree signature"), which the viewer says as the server
    failing. Every key of the store made of the old version is refused with
    409 and why, through the widget's
    ``answer_request`` and over HTTP: a file replaced (a new one moved over
    it, as a safe write does) and one written in place alike."""
    path = tmp_path / "served.h5ad"
    source = _adata(n=300)
    source.write_h5ad(path)
    why = (
        "served.h5ad changed on disk since the server opened it: serve it again "
        "(restart the Cellucid server, or show the viewer again) to read it as it is now."
    )
    for change in ("replaced", "rewritten"):
        source.write_h5ad(path)
        server = AnnDataServer(path, host="127.0.0.1", port=0, quiet=True, serve_web_ui=False, dataset_id="served")
        server.start(blocking=False)
        try:
            status, _, _ = server.answer_request("GET", "_cellucid/anndata/served.zarr/.zmetadata", None)
            assert status == 200
            if change == "replaced":
                other = tmp_path / "other.h5ad"
                source[:120].copy().write_h5ad(other)
                if sys.platform == "win32":
                    # Windows refuses to move a file over one a process holds
                    # open (the server's HDF5 handle has no delete sharing):
                    # the replacement never happens, so the served file is
                    # still the one the server opened and is answered as such.
                    with pytest.raises(PermissionError):
                        other.replace(path)
                    for key in (".zmetadata", "obs/_index/0", "X/indptr/0"):
                        status, _, _ = answered_when_counted(server, f"_cellucid/anndata/served.zarr/{key}")
                        assert status == 200, (change, key)
                    continue
                other.replace(path)
            else:
                # Another process writing over its bytes (HDF5 itself refuses to
                # truncate a file another process holds; any writer can where
                # the system lets it). The write is unbuffered, so a system
                # that refuses it says so at once: Windows does, since the
                # HDF5 handle holds a byte-range lock that every process's
                # writes obey (a buffered write there failed unseen as the
                # interpreter exited, with exit code 0, and left the file as
                # it was).
                before = path_version(path)
                written = subprocess.run(
                    [
                        sys.executable,
                        "-c",
                        "import sys\n"
                        "with open(sys.argv[1], 'r+b', buffering=0) as file:\n"
                        "    file.write(b'not hdf5 any more')\n",
                        str(path),
                    ],
                    capture_output=True,
                    text=True,
                )
                if sys.platform != "win32":
                    assert written.returncode == 0, written.stderr
                if written.returncode != 0:
                    # The system kept the file as the server opened it: it is
                    # answered as such, never refused for a change that did
                    # not happen.
                    assert "PermissionError" in written.stderr, written.stderr
                    assert path_version(path) == before
                    for key in (".zmetadata", "obs/_index/0", "X/indptr/0"):
                        status, _, _ = answered_when_counted(server, f"_cellucid/anndata/served.zarr/{key}")
                        assert status == 200, (change, key)
                    continue
                assert path_version(path) != before, (before, path_version(path))
            for key in (".zmetadata", "obs/_index/0", "X/indptr/0"):
                status, _, body = server.answer_request("GET", f"_cellucid/anndata/served.zarr/{key}", None)
                assert (status, body.decode()) == (409, why), (change, key)
            connection = http.client.HTTPConnection("127.0.0.1", server.port, timeout=10)
            connection.request("GET", "/_cellucid/anndata/served.zarr/obs/_index/0")
            response = connection.getresponse()
            assert (response.status, response.read().decode()) == (409, why), change
            connection.close()
        finally:
            server.stop()
