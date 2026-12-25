"""The Cellucid-ready AnnData ``prepare()`` writes, read back exactly.

``prepare()`` writes a standard AnnData that anndata reads without a warning,
laid out for the web app's range reads: X gene-major, chunked arrays, codecs
browsers decode natively, and ``uns['cellucid']``. The written contract is
``docs/user_guide/python_package/c_data_preparation_api/09_cellucid_ready_anndata_specification.md``;
these tests pin each of its rules on all four outputs (``.h5ad``, Zarr v2 and
v3 folders, ``.zarr.zip``).
"""

from __future__ import annotations

import concurrent.futures
import errno
import inspect
import io
import json
import os
import re
import socket
import subprocess
import sys
import threading
import time
import warnings
import zipfile
from pathlib import Path
from typing import Any

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pytest
import zarr
from _prepare_notes import noted, notes_logged
from _r_package import evaluated_by_r
from _refusals import refused
from scipy import sparse

from cellucid import _scratch, prepare, restore_original_order
from cellucid._anndata_files import (
    browser_undecodable,
    classify_anndata_path,
    read_cellucid_identity,
)
from cellucid._scratch import usable_cpu_count
from cellucid.anndata_server import AnnDataServer
from cellucid.data_mapping import parse_vector_field_key
from cellucid.prepare_data import _store
from cellucid.prepare_data._inputs import positional_column_names
from cellucid.prepare_data._outliers import latent_outlier_quantiles
from cellucid.prepare_data._store import EVERY_CHUNK_STORED

N_CELLS = 40
N_GENES = 12

OUTPUTS = [
    pytest.param("data.h5ad", "h5ad", None, id="h5ad"),
    pytest.param("data.zarr", "zarr", 2, id="zarr-v2"),
    pytest.param("data.zarr", "zarr", 3, id="zarr-v3"),
    pytest.param("data.zarr.zip", "zarr.zip", None, id="zarr-zip"),
]


def _inputs() -> dict[str, Any]:
    rng = np.random.default_rng(7)
    counts = sparse.random(
        N_CELLS, N_GENES, density=0.3, format="csr", random_state=3, dtype=np.float64
    )
    counts.data = np.floor(counts.data * 1000) + 1
    graph = sparse.random(N_CELLS, N_CELLS, density=0.1, format="csr", random_state=5)
    graph = graph + graph.T
    graph.setdiag(0)
    graph.eliminate_zeros()
    obs = pd.DataFrame(
        {
            "cell_type": rng.choice(["T", "B", "NK"], N_CELLS),
            "barcode": [f"AAAC{i:04d}" for i in range(N_CELLS)],
            "donor": pd.Categorical(rng.choice(["d2", "d1"], N_CELLS), categories=["d2", "d1"]),
            "score": rng.normal(size=N_CELLS),
            "n_genes": rng.integers(0, 500, N_CELLS),
            "is_doublet": rng.random(N_CELLS) > 0.8,
            "batch": pd.array([1, None] * (N_CELLS // 2), dtype="Int64"),
        },
        index=[f"cell{i}" for i in range(N_CELLS)],
    )
    obs.loc["cell3", "score"] = np.nan
    var = pd.DataFrame(
        {"symbol": [f"GENE{i}" for i in range(N_GENES)], "highly_variable": [True, False] * 6},
        index=[f"ENSG{i:05d}" for i in range(N_GENES)],
    )
    return {
        "embeddings": {
            "X_umap": rng.normal(size=(N_CELLS, 2)),
            "X_umap_3d": rng.normal(size=(N_CELLS, 3)),
            "X_pca": rng.normal(size=(N_CELLS, 6)),
        },
        "dataset_id": "toy-v1",
        "dataset_name": "Toy blood",
        "obs": obs,
        "var": var,
        "gene_expression": counts,
        "connectivities": graph,
        "vector_fields": {
            "velocity": {
                "X_umap": rng.normal(size=(N_CELLS, 2)),
                "X_umap_3d": rng.normal(size=(N_CELLS, 3)),
                "X_pca": rng.normal(size=(N_CELLS, 6)),
            }
        },
    }


def _write(
    tmp_path: Path, name: str, output_format: str, zarr_format: int | None, **overrides: Any
) -> Path:
    arguments = {**_inputs(), **overrides}
    if zarr_format is not None:
        arguments["zarr_format"] = zarr_format
    return prepare(tmp_path / name, format=output_format, **arguments)


def _read(path: Path) -> ad.AnnData:
    """The written AnnData in the order its cells were given (``restore_original_order``)."""
    return restore_original_order(_stored(path))


def _stored(path: Path) -> ad.AnnData:
    """The written AnnData as stored: its cells in priority order."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        if path.suffix == ".h5ad":
            return ad.read_h5ad(path)
        if path.name.endswith(".zip"):
            store = zarr.storage.ZipStore(path, mode="r")
            try:
                return ad.read_zarr(store)
            finally:
                store.close()
        return ad.read_zarr(path)


# =============================================================================
# Round trip
# =============================================================================


@pytest.mark.core
@pytest.mark.parametrize(("name", "output_format", "zarr_format"), OUTPUTS)
def test_anndata_reads_back_every_value_exactly(
    tmp_path: Path, name: str, output_format: str, zarr_format: int | None
) -> None:
    given = _inputs()
    adata = _read(_write(tmp_path, name, output_format, zarr_format))

    assert adata.shape == (N_CELLS, N_GENES)
    assert list(adata.obs_names) == list(given["obs"].index)
    assert list(adata.var_names) == list(given["var"].index)

    # X: CSC, float32, and every integer count exactly as given.
    assert sparse.issparse(adata.X) and adata.X.format == "csc"
    assert adata.X.dtype == np.float32
    assert (given["gene_expression"] != adata.X).nnz == 0

    # obs: repeated text is a categorical in code-point order, unique text a
    # string column, the rest as given.
    obs = adata.obs
    assert isinstance(obs["cell_type"].dtype, pd.CategoricalDtype)
    assert list(obs["cell_type"].cat.categories) == ["B", "NK", "T"]
    assert list(obs["cell_type"]) == list(given["obs"]["cell_type"])
    assert obs["barcode"].dtype == object and list(obs["barcode"]) == list(given["obs"]["barcode"])
    assert list(obs["donor"].cat.categories) == ["d2", "d1"]
    np.testing.assert_array_equal(obs["score"].to_numpy(), given["obs"]["score"].to_numpy())
    np.testing.assert_array_equal(obs["n_genes"].to_numpy(), given["obs"]["n_genes"].to_numpy())
    assert obs["is_doublet"].dtype == bool
    assert obs["batch"].dtype == "Int64" and obs["batch"].isna().sum() == N_CELLS // 2
    assert list(adata.var["symbol"]) == list(given["var"]["symbol"])

    # obsm: float32, every column, at the caller's own coordinates.
    for key, values in given["embeddings"].items():
        assert adata.obsm[key].dtype == np.float32
        np.testing.assert_array_equal(adata.obsm[key], values.astype(np.float32))
    # Each vector field is stored under scVelo's name for it, `<field>_<basis>`
    # for the embedding `X_<basis>`, as wide as that embedding.
    for embedding, values in given["vector_fields"]["velocity"].items():
        key = "velocity_" + embedding.removeprefix("X_")
        assert adata.obsm[key].dtype == np.float32
        np.testing.assert_array_equal(adata.obsm[key], values.astype(np.float32))
        parsed = parse_vector_field_key(key, set(adata.obsm.keys()))
        assert parsed is not None and (parsed.field, parsed.embedding_key) == ("velocity", embedding)
    assert sorted(adata.obsm.keys()) == [
        "X_pca", "X_umap", "X_umap_3d", "velocity_pca", "velocity_umap", "velocity_umap_3d",
    ]

    # obsp: symmetric CSR float32.
    graph = adata.obsp["connectivities"]
    assert graph.format == "csr" and graph.dtype == np.float32
    assert (graph != graph.T).nnz == 0
    np.testing.assert_array_equal(graph.toarray(), given["connectivities"].toarray().astype(np.float32))

    assert adata.uns["title"] == "Toy blood"
    # The toy X holds counts: each cell's total over the stored genes (§ totalCounts).
    assert adata.uns["cellucid"] == {
        "schema": 1, "id": "toy-v1", "name": "Toy blood",
        "totalCounts": {"field": "total_counts", "over": "stored genes"},
    }


def test_a_dense_expression_matrix_stays_dense_and_gene_major(tmp_path: Path) -> None:
    dense = _inputs()["gene_expression"].toarray()
    path = _write(tmp_path, "data.h5ad", "h5ad", None, gene_expression=dense)
    adata = _read(path)
    assert isinstance(adata.X, np.ndarray) and adata.X.dtype == np.float32
    np.testing.assert_array_equal(adata.X, dense.astype(np.float32))
    with h5py.File(path) as file:
        # A tall strip of genes: one gene is one column of whole chunks.
        assert file["X"].chunks == (N_CELLS, N_GENES)
        # Expression values are not shuffled.
        assert not file["X"].shuffle


def test_counts_float32_cannot_hold_exactly_are_stored_as_float64(tmp_path: Path) -> None:
    counts = _inputs()["gene_expression"].copy()
    counts.data[0] = 2**24 + 1
    adata = _read(_write(tmp_path, "data.h5ad", "h5ad", None, gene_expression=counts))
    assert adata.X.dtype == np.float64
    assert (counts != adata.X).nnz == 0


def test_the_type_of_x_is_decided_on_the_genes_kept(tmp_path: Path) -> None:
    counts = _inputs()["gene_expression"].copy().tocsc()
    counts.data[counts.indptr[0]] = 2**24 + 1  # a count of the first gene alone
    kept = [f"ENSG{i:05d}" for i in range(1, N_GENES)]
    adata = _read(_write(tmp_path, "a.h5ad", "h5ad", None, gene_expression=counts, gene_identifiers=kept))
    assert adata.X.dtype == np.float32
    assert (counts[:, 1:] != adata.X).nnz == 0
    adata = _read(_write(tmp_path, "b.h5ad", "h5ad", None, gene_expression=counts.toarray(), gene_identifiers=kept))
    assert adata.X.dtype == np.float32
    np.testing.assert_array_equal(adata.X, counts[:, 1:].toarray())
    adata = _read(_write(tmp_path, "c.h5ad", "h5ad", None, gene_expression=counts, gene_identifiers=kept[::-1] + ["ENSG00000"]))
    assert adata.X.dtype == np.float64


def test_counts_float32_holds_exactly_stay_float32_and_fractions_are_rounded_once(
    tmp_path: Path,
) -> None:
    counts = _inputs()["gene_expression"].copy().astype(np.int64)
    counts.data[0] = 2**24
    adata = _read(_write(tmp_path, "a.h5ad", "h5ad", None, gene_expression=counts))
    assert adata.X.dtype == np.float32 and (counts != adata.X).nnz == 0

    normalized = _inputs()["gene_expression"].copy()
    normalized.data = np.log1p(normalized.data) / 3.0
    adata = _read(_write(tmp_path, "b.h5ad", "h5ad", None, gene_expression=normalized))
    assert adata.X.dtype == np.float32
    np.testing.assert_array_equal(adata.X.toarray(), normalized.toarray().astype(np.float32))


def test_stored_zeros_are_dropped_and_values_kept(tmp_path: Path) -> None:
    counts = _inputs()["gene_expression"].copy()
    counts.data[:3] = 0
    adata = _read(_write(tmp_path, "data.h5ad", "h5ad", None, gene_expression=counts))
    assert adata.X.nnz == counts.nnz - 3
    np.testing.assert_array_equal(adata.X.toarray(), counts.toarray())


@pytest.mark.parametrize("matrix", ["csr", "csc", "dense", "backed"])
def test_a_missing_value_of_expression_is_stored(tmp_path: Path, matrix: str) -> None:
    """NaN is a gene a cell was not measured for (an outer join): an entry of
    ``X`` like any other, and no reason to widen counts or to refuse them."""
    values = _inputs()["gene_expression"].toarray()
    values[[1, 5, 5], [0, 2, 3]] = np.nan
    given: Any = values
    if matrix == "backed":
        source = tmp_path / "source.h5ad"
        ad.AnnData(X=sparse.csr_matrix(values)).write_h5ad(source)
        given = ad.read_h5ad(source, backed="r").X
    elif matrix != "dense":
        given = sparse.csr_matrix(values).asformat(matrix)
    X = _read(_write(tmp_path, "data.h5ad", "h5ad", None, gene_expression=given)).X
    assert X.dtype == np.float32
    np.testing.assert_array_equal(X if matrix == "dense" else X.toarray(), values)


@pytest.mark.parametrize("layout", ["csr", "csc"])
def test_a_backed_anndata_is_prepared_from_disk(tmp_path: Path, layout: str, monkeypatch: pytest.MonkeyPatch) -> None:
    """``adata.X`` of a backed AnnData is anndata's on-disk matrix, laid out by blocks
    (:mod:`cellucid.prepare_data._gene_major`), never read whole."""
    from cellucid.prepare_data import _gene_major

    monkeypatch.setattr(_gene_major, "PASS_ENTRIES", 50)  # several blocks over 40 cells
    inputs = _inputs()
    counts = inputs["gene_expression"].asformat(layout)
    source = tmp_path / "source.h5ad"
    ad.AnnData(X=counts, obs=pd.DataFrame(index=[f"c{i}" for i in range(N_CELLS)]),
               var=pd.DataFrame(index=[f"g{i}" for i in range(N_GENES)]),
               obsm={"X_umap": inputs["embeddings"]["X_umap"]}).write_h5ad(source)
    backed = ad.read_h5ad(source, backed="r")
    path = prepare(tmp_path / "out.h5ad", format="h5ad", data=backed, dataset_id="b", dataset_name="B")
    backed.file.close()
    written = _read(path)
    np.testing.assert_array_equal(written.X.toarray(), counts.toarray())


def test_a_lazily_read_sparse_x_is_prepared_block_by_block(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A dask array of sparse blocks (anndata's lazily read X) is never computed
    whole: it is decoded block of rows by block of rows into the layout's
    scratch folder, and written byte for byte as the same matrix in memory."""
    da = pytest.importorskip("dask.array")
    inputs = _inputs()
    counts = inputs["gene_expression"].tocsr()
    lazy = da.from_array(counts, chunks=(7, N_GENES), asarray=False)
    computed: list[tuple[int, ...]] = []
    real_compute = type(lazy).compute

    def compute(self: Any, **kwargs: Any) -> Any:
        computed.append(tuple(int(extent) for extent in self.shape))
        return real_compute(self, **kwargs)

    monkeypatch.setattr(type(lazy), "compute", compute)
    expected = _write(tmp_path / "memory", "data.zarr", "zarr", 2, gene_expression=counts)
    actual = _write(tmp_path / "lazy", "data.zarr", "zarr", 2, gene_expression=lazy)
    assert computed and all(shape[0] <= 7 for shape in computed)
    files = sorted(str(path.relative_to(expected)) for path in expected.rglob("*") if path.is_file())
    assert files == sorted(str(path.relative_to(actual)) for path in actual.rglob("*") if path.is_file())
    assert [name for name in files if (expected / name).read_bytes() != (actual / name).read_bytes()] == []


@pytest.mark.parametrize("kind", ["csc_matrix", "csc_array"])
def test_a_callers_non_canonical_csc_matrix_is_never_changed(tmp_path: Path, kind: str) -> None:
    """Stored zeros, duplicates and unsorted indices are canonicalised on a copy.

    ``csc_matrix()`` of a CSC input shares its arrays, and scipy canonicalises
    in place: the caller's ``indptr``/``indices``/``data`` were rewritten.
    """
    dense = _inputs()["gene_expression"].toarray()
    csc = sparse.csc_matrix(dense)
    # Column 0: indices reversed, its first value split into a duplicate pair,
    # and a stored zero on a row the column has no value in.
    start, stop = csc.indptr[0], csc.indptr[1]
    present = csc.indices[start:stop]
    absent = int(np.flatnonzero(dense[:, 0] == 0)[0])
    rows = np.concatenate([present[::-1], [present[0], absent]])
    values = np.concatenate([csc.data[start:stop][::-1], [0.0, 0.0]])
    values[stop - start - 1] /= 2  # present[0], now last of the reversed run
    values[stop - start] = values[stop - start - 1]
    indices = np.concatenate([rows, csc.indices[stop:]]).astype(np.int32)
    data = np.concatenate([values, csc.data[stop:]])
    indptr = csc.indptr.copy()
    indptr[1:] += len(rows) - (stop - start)
    constructor = getattr(sparse, kind)
    given = constructor((data, indices, indptr), shape=csc.shape)
    snapshot = (given.data.copy(), given.indices.copy(), given.indptr.copy())
    expected = given.toarray()
    written = _read(_write(tmp_path, "data.h5ad", "h5ad", None, gene_expression=given))
    np.testing.assert_array_equal(written.X.toarray(), expected)
    for before, after in zip(snapshot, (given.data, given.indices, given.indptr), strict=True):
        np.testing.assert_array_equal(after, before)


# =============================================================================
# Layout: chunks, codecs, consolidated metadata
# =============================================================================


def test_h5ad_chunks_and_filters(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    # Small chunk targets so the toy arrays span several chunks.
    monkeypatch.setattr(_store, "SLICED_CHUNK_ELEMENTS", 16)
    monkeypatch.setattr(_store, "WHOLE_CHUNK_ELEMENTS", 32)
    monkeypatch.setattr(_store, "CELL_CHUNK_ELEMENTS", 24)
    path = _write(tmp_path, "data.h5ad", "h5ad", None)
    with h5py.File(path) as file:
        assert dict(file.attrs) == {"encoding-type": "anndata", "encoding-version": "0.1.0"}
        assert file["X"].attrs["encoding-type"] == "csc_matrix"
        for key in ("X/data", "X/indices"):
            assert file[key].chunks == (16,)
            assert file[key].compression == "gzip"
            assert file[key].compression_opts == _store.DEFLATE_LEVEL
        # Every array wider than a byte is shuffled, the expression values not.
        assert not file["X/data"].shuffle
        assert file["X/indices"].shuffle and file["X/indptr"].shuffle
        assert file["obsm/X_umap"].shuffle and file["obsp/connectivities/data"].shuffle
        assert not file["obs/is_doublet"].shuffle
        assert file["X/indptr"].chunks == (N_GENES + 1,)
        assert file["X/indices"].dtype == np.int32
        # Every array with one row per cell in chunks of CELL_CHUNK_ELEMENTS
        # values; an embedding chunk holds every column of a block of rows.
        assert file["obs/score"].chunks == (24,)
        assert file["obs/_index"].chunks == (24,)
        assert file["obs/cellucid_original_position"].chunks == (24,)
        assert file["obsm/X_pca"].chunks == (24 // 6, 6)
        assert file["obsm/X_umap"].chunks == (12, 2)
        # The rest (var, the graph) in chunks of WHOLE_CHUNK_ELEMENTS.
        assert file["obsp/connectivities/data"].chunks == (32,)
        # File format 1.10 (superblock 3), and every object's header, group
        # and chunk index at the start of the file, before any array's values.
        assert file.id.get_create_plist().get_version()[0] == 3
        described: list[int] = []
        values: list[tuple[int, int]] = []

        def see(name: str, item: Any) -> None:
            described.append(h5py.h5o.get_info(item.id).addr)
            if isinstance(item, h5py.Dataset) and item.chunks is not None:
                chunks = [item.id.get_chunk_info(at) for at in range(item.id.get_num_chunks())]
                values.extend((chunk.byte_offset, chunk.size) for chunk in chunks)

        file.visititems(see)
    stored = path.read_bytes()
    for signature in (b"OCHK", b"FRHP", b"FHDB", b"FHIB", b"BTHD", b"BTLF", b"FAHD", b"FADB"):
        described.extend(at for at in range(len(stored)) if stored.startswith(signature, at))
    # A chunk of a few bytes may fill a gap between two of them.
    assert sum(size for offset, size in values if offset < max(described)) < 100


def _cgroup_tree(root: Path, files: dict[str, str]) -> None:
    """Lay out a cgroup tree under ``root``: each path relative to it, the file's text."""
    for name, text in files.items():
        (root / name).parent.mkdir(parents=True, exist_ok=True)
        (root / name).write_text(text + "\n")


def test_h5ad_chunks_are_compressed_on_the_cpus_this_process_may_use(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # No cgroup CPU quota: the count is the affinity's.
    monkeypatch.setattr(_scratch, "_process_cgroups", lambda: "")
    # A Slurm job's cpuset of 3 of the host's 96 cores: read from the affinity
    # where Python has no os.process_cpu_count (before 3.13), else its count.
    monkeypatch.delattr(os, "process_cpu_count", raising=False)
    monkeypatch.setattr(os, "sched_getaffinity", lambda pid: {2, 7, 11}, raising=False)
    monkeypatch.setattr(os, "cpu_count", lambda: 96)
    assert usable_cpu_count() == 3
    monkeypatch.setattr(os, "process_cpu_count", lambda: 5, raising=False)
    assert usable_cpu_count() == 5
    monkeypatch.setattr(os, "process_cpu_count", lambda: None, raising=False)
    assert usable_cpu_count() == 1
    # No affinity (macOS, Windows): every core.
    monkeypatch.delattr(os, "process_cpu_count", raising=False)
    monkeypatch.delattr(os, "sched_getaffinity", raising=False)
    assert usable_cpu_count() == 96

    # A cgroup CPU quota (a container's --cpus): quota over period, rounded up,
    # the smallest on the process's cgroup and those above it.
    assert _scratch._cgroup_cpu_limit("max", "100000") is None
    assert _scratch._cgroup_cpu_limit("-1", "100000") is None
    assert _scratch._cgroup_cpu_limit("50000", "100000") == 1
    assert _scratch._cgroup_cpu_limit("250000", "100000") == 3
    trees = tmp_path / "cgroup"
    _cgroup_tree(trees, {
        "job/cpu.max": "250000 100000",
        "job/step/cpu.max": "max 100000",
        "job/step/task/cpu.max": "max 100000",
        "cpu,cpuacct/docker/c1/cpu.cfs_quota_us": "-1",
        "cpu,cpuacct/docker/c1/cpu.cfs_period_us": "100000",
        "cpu,cpuacct/docker/cpu.cfs_quota_us": "150000",
        "cpu,cpuacct/docker/cpu.cfs_period_us": "100000",
    })
    assert _scratch._cgroup_cpus("0::/job/step/task\n", trees) == 3
    assert _scratch._cgroup_cpus("4:cpu,cpuacct:/docker/c1\n", trees) == 2
    assert _scratch._cgroup_cpus("0::/job/step/task\n4:cpu,cpuacct:/docker/c1\n", trees) == 2
    assert _scratch._cgroup_cpus("0::/elsewhere\n", trees) is None
    assert _scratch._cgroup_cpus("", trees) is None

    # The writer's pool has a thread for each CPU the job may use: 3 cores,
    # held to 2 by a quota.
    monkeypatch.setattr(os, "sched_getaffinity", lambda pid: {2, 7, 11}, raising=False)
    monkeypatch.setattr(_scratch, "_process_cgroups", lambda: "4:cpu,cpuacct:/docker/c1\n")
    monkeypatch.setattr(_scratch, "_CGROUP_ROOT", trees)
    assert usable_cpu_count() == 2
    monkeypatch.setattr(_store, "SLICED_CHUNK_ELEMENTS", 16)
    pools: list[int | None] = []

    class RecordedPool(concurrent.futures.ThreadPoolExecutor):
        def __init__(self, max_workers: int | None = None, **kwargs: Any) -> None:
            pools.append(max_workers)
            super().__init__(max_workers, **kwargs)

    monkeypatch.setattr(concurrent.futures, "ThreadPoolExecutor", RecordedPool)
    path = _write(tmp_path, "data.h5ad", "h5ad", None)
    assert pools and set(pools) == {2}
    with h5py.File(path) as file:
        assert file["X/data"].compression == "gzip"


class _RecordedFile(io.RawIOBase):
    """A file that records where every read the HDF5 library makes ends."""

    def __init__(self, path: Path) -> None:
        self._file = path.open("rb")
        self.ends: list[int] = []

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def seek(self, offset: int, whence: int = 0) -> int:
        return self._file.seek(offset, whence)

    def tell(self) -> int:
        return self._file.tell()

    def readinto(self, buffer: Any) -> int:
        start = self._file.tell()
        count = self._file.readinto(buffer)
        self.ends.append(start + count)
        return count

    def close(self) -> None:
        self._file.close()
        super().close()


def test_h5ad_opening_reads_lie_before_every_other_value(tmp_path: Path) -> None:
    """What opening reads -- the tree, every attribute's string, ``uns`` but
    its outlier quantiles, the gene names, ``X``'s pointers and every
    categorical obs column's labels -- comes first, so the web app reads it
    with its first request of the file."""
    path = _write(tmp_path, "data.h5ad", "h5ad", None, latent_key="X_pca")
    recorded = _RecordedFile(path)
    try:
        with h5py.File(recorded, "r") as file:
            file.visititems(lambda name, item: [item.attrs[key] for key in item.attrs])
            dict(file.attrs)
            file["var/_index"][...]
            file["X/indptr"][...]
            # Every value of uns but the outlier quantiles: its scalars, and
            # the priority's levels.
            file["uns"].visititems(
                lambda name, item: item[()]
                if isinstance(item, h5py.Dataset) and "outlierQuantiles" not in name
                else None
            )
            labels = [
                f"obs/{key}/categories" for key in file["obs"] if file["obs"][key].attrs["encoding-type"] == "categorical"
            ]
            assert labels, "the toy obs has categorical columns"
            for path in labels:
                file[path][...]
            opening_end = max(recorded.ends)
            bulk: list[tuple[int, int]] = []

            def first_chunk(name: str, item: Any) -> None:
                opened = (
                    name in ("var/_index", "X/indptr")
                    or name.endswith("/categories")
                    or (name.startswith("uns/") and "outlierQuantiles" not in name)
                )
                if isinstance(item, h5py.Dataset) and item.chunks is not None and item.id.get_num_chunks() and not opened:
                    first = item.id.get_chunk_info(0)
                    bulk.append((first.byte_offset, first.size))

            file.visititems(first_chunk)
            assert "outlierQuantiles" in file["uns/cellucid"]
    finally:
        recorded.close()
    # A chunk of a few bytes may fill a gap between two others: it puts off nothing opening reads.
    assert sum(size for offset, size in bulk if offset < opening_end) < 100


def test_zarr_v2_codec_and_consolidated_metadata(tmp_path: Path) -> None:
    path = _write(tmp_path, "data.zarr", "zarr", 2)
    metadata = json.loads((path / ".zmetadata").read_text(encoding="utf-8"))["metadata"]
    data = metadata["X/data/.zarray"]
    assert data["compressor"] == {"id": "zlib", "level": _store.DEFLATE_LEVEL}
    # Multi-byte values are byte-shuffled before they are deflated; the
    # expression values, strings and one-byte values are not.
    assert data["filters"] is None
    assert metadata["X/indices/.zarray"]["filters"] == [{"id": "shuffle", "elementsize": 4}]
    assert metadata["X/indptr/.zarray"]["filters"] == [{"id": "shuffle", "elementsize": 4}]
    assert metadata["obsp/connectivities/data/.zarray"]["filters"] == [{"id": "shuffle", "elementsize": 4}]
    assert metadata["obs/score/.zarray"]["filters"] == [{"id": "shuffle", "elementsize": 8}]
    assert metadata["obs/batch/values/.zarray"]["filters"] == [{"id": "shuffle", "elementsize": 8}]
    assert metadata["obs/batch/mask/.zarray"]["filters"] is None
    assert metadata["obs/is_doublet/.zarray"]["filters"] is None
    assert metadata["obs/_index/.zarray"]["filters"] == [{"id": "vlen-utf8"}]
    assert data["chunks"] == [min(_store.SLICED_CHUNK_ELEMENTS, data["shape"][0])]
    assert data["dtype"] == "<f4"
    assert metadata["obsm/X_pca/.zarray"]["chunks"] == [N_CELLS, 6]
    assert metadata["X/.zattrs"]["encoding-type"] == "csc_matrix"
    assert metadata["uns/cellucid/.zattrs"]["encoding-type"] == "dict"


def _embedding_defaults_and_metadata() -> dict[str, Any]:
    """Arguments that put a text, a number, a flag and a list in ``uns``."""
    return {
        "citation_text": "Doe et al.",
        "embedding_defaults": {"3d": ("X_pca", [2, 0, 1])},
        "obs_keys": ["cell_type", "score"],
        "normalize_embeddings": False,
        "centroid_min_points": 3,
    }


def test_every_zarr_v2_array_carries_the_store_codec(tmp_path: Path) -> None:
    # uns scalars and an empty array (the var index of a dataset without
    # genes) included: anndata would give those zarr's default codec.
    full = _write(tmp_path, "full.zarr", "zarr", 2, **_embedding_defaults_and_metadata())
    bare = prepare(
        tmp_path / "bare.zarr",
        format="zarr",
        embeddings={"X_umap": np.zeros((3, 2))},
        dataset_id="bare",
        dataset_name="Bare",
    )
    for path in (full, bare):
        metadata = json.loads((path / ".zmetadata").read_text(encoding="utf-8"))["metadata"]
        arrays = {key: value for key, value in metadata.items() if key.endswith(".zarray")}
        assert "var/_index/.zarray" in arrays
        for key, array in arrays.items():
            assert array["compressor"] == {"id": "zlib", "level": _store.DEFLATE_LEVEL}, key
            assert array["fill_value"] in (0, 0.0, False, ""), key
    metadata = json.loads((full / ".zmetadata").read_text(encoding="utf-8"))["metadata"]
    assert metadata["uns/cellucid/defaults/obsKeys/.zattrs"]["encoding-type"] == "string-array"
    assert metadata["uns/cellucid/schema/.zattrs"]["encoding-type"] == "numeric-scalar"
    assert metadata["uns/cellucid/schema/.zarray"]["dtype"] == "<i8"


#: The codecs the Zarr v3 specification defines, and ``vlen-utf8``, the
#: codec registered for its variable-length strings
#: (github.com/zarr-developers/zarr-extensions). ``numcodecs.*`` codecs are
#: outside both: another Zarr implementation need not read them.
ZARR_V3_SPECIFICATION_CODECS = frozenset(
    {"bytes", "transpose", "gzip", "blosc", "crc32c", "sharding_indexed", "vlen-utf8"}
)


def _blosc(itemsize: int) -> dict[str, Any]:
    configuration = {"typesize": itemsize, "cname": "zlib", "clevel": _store.DEFLATE_LEVEL}
    return {"name": "blosc", "configuration": {**configuration, "shuffle": "shuffle", "blocksize": 0}}


def test_zarr_v3_codec_and_consolidated_metadata(tmp_path: Path) -> None:
    path = _write(tmp_path, "data.zarr", "zarr", 3, **_embedding_defaults_and_metadata())
    root = json.loads((path / "zarr.json").read_text(encoding="utf-8"))
    nodes = root["consolidated_metadata"]["metadata"]
    gzip = {"name": "gzip", "configuration": {"level": _store.DEFLATE_LEVEL}}
    # The expression values, strings and one-byte values: gzip alone.
    assert nodes["X/data"]["data_type"] == "float32"
    assert nodes["X/data"]["codecs"][1:] == [gzip]
    assert nodes["obs/_index"]["codecs"][1:] == [gzip]
    # Every other multi-byte array: Blosc's byte shuffle and zlib.
    assert nodes["X/indices"]["codecs"][1:] == [_blosc(4)]
    assert nodes["uns/cellucid/schema"]["codecs"][1:] == [_blosc(8)]
    for key, node in nodes.items():
        if node["node_type"] == "array":
            assert node["codecs"][1:] in ([gzip], [_blosc(np.dtype(_V3_DTYPES[node["data_type"]]).itemsize)]), key


#: The NumPy dtype of each Zarr v3 data type the writers use.
_V3_DTYPES = {
    "bool": "|b1",
    "int8": "|i1",
    "int16": "<i2",
    "int32": "<i4",
    "int64": "<i8",
    "uint32": "<u4",
    "float32": "<f4",
    "float64": "<f8",
    "string": "|O",
}


@pytest.mark.parametrize("output_format", ["zarr", "zarr.zip"])
def test_zarr_v3_uses_only_codecs_of_the_specification(tmp_path: Path, output_format: str) -> None:
    """Checked on the written metadata, whatever the installed zarr-python
    warns about: a codec outside the specification is an interoperability
    defect even where no warning is raised (zarr-python 3.2 and later raise
    none for ``numcodecs.*``)."""
    name = "data.zarr" if output_format == "zarr" else "data.zarr.zip"
    full = _write(tmp_path, name, output_format, 3, **_embedding_defaults_and_metadata())
    bare = prepare(
        tmp_path / ("bare." + name.split(".", 1)[1]),
        format=output_format,
        zarr_format=3,
        embeddings={"X_umap": np.zeros((3, 2))},
        dataset_id="bare",
        dataset_name="Bare",
    )
    for path in (full, bare):
        if output_format == "zarr":
            documents = [json.loads(entry.read_text(encoding="utf-8")) for entry in path.rglob("zarr.json")]
        else:
            with zipfile.ZipFile(path) as archive:
                documents = [
                    json.loads(archive.read(entry)) for entry in archive.namelist() if entry.endswith("zarr.json")
                ]
        root = next(document for document in documents if "consolidated_metadata" in document)
        documents += list(root["consolidated_metadata"]["metadata"].values())
        arrays = [document for document in documents if document["node_type"] == "array"]
        assert arrays
        for array in arrays:
            names = {codec["name"] for codec in array["codecs"]}
            assert names <= ZARR_V3_SPECIFICATION_CODECS, names


def _assert_blosc_frame(frame: bytes, raw: bytes, typesize: int) -> None:
    """``frame`` is the Blosc 1 frame of ``raw`` that c-blosc writes for the
    writers' ``blosc`` codec (cname zlib, clevel 6, byte shuffle, automatic
    block size) compressing in one thread, and that cellucid-r's
    ``.blosc_frame()`` writes: every header field, block, stream and the
    choice between a zlib stream and a stored one. The zlib streams are
    checked by what they inflate to, not byte for byte, since deflate's output
    differs between zlib builds (a CPython links its own or the system's;
    numcodecs bundles one)."""
    import struct
    import zlib

    def splits(block: int) -> bool:
        return typesize <= 16 and block // typesize >= 128

    nbytes = len(raw)
    block = nbytes
    if nbytes >= 32 * 1024:
        block = 32 * 1024 * 2 * 8  # c-blosc's L1, doubled for zlib, x8 at clevel 6
    if splits(block):
        block = min(max(min(block, 1 << 18) * typesize, 1 << 16), 1 << 20)
    block = min(block, nbytes)
    if block > typesize:
        block = block // typesize * typesize
    split = splits(block)
    flags = 0x01 | (0 if split else 0x10) | (3 << 5)  # byte shuffle, zlib
    version, codec_version, stored_flags, stored_typesize, stored_nbytes, stored_block, total = struct.unpack(
        "<BBBBIII", frame[:16]
    )
    assert (version, codec_version, stored_typesize, stored_nbytes, stored_block, total) == (
        2, 1, typesize, nbytes, block, len(frame)
    )
    if nbytes < 128 or stored_flags == flags | 0x02:
        # Copied whole: too small to compress, or nothing gained.
        assert stored_flags == flags | 0x02 and frame[16:] == raw
        return
    assert stored_flags == flags
    n_blocks = -(-nbytes // block)
    starts = struct.unpack(f"<{n_blocks}I", frame[16 : 16 + 4 * n_blocks])
    at = 16 + 4 * n_blocks
    for index in range(n_blocks):
        assert starts[index] == at
        values = raw[index * block : (index + 1) * block]
        shuffled = np.frombuffer(values, np.uint8).reshape(-1, typesize).T.tobytes()
        streams = typesize if split and len(values) == block else 1
        each = len(values) // streams
        for stream in range(streams):
            (length,) = struct.unpack("<i", frame[at : at + 4])
            data = frame[at + 4 : at + 4 + length]
            at += 4 + length
            plane = shuffled[stream * each : (stream + 1) * each]
            assert data == plane if length == each else zlib.decompress(data) == plane
            assert 0 < length <= each
    assert at == len(frame)


@pytest.mark.parametrize("dtype", ["<i2", "<i4", "<f4", "<i8", "<f8"])
@pytest.mark.parametrize("values", ["ramp", "noise", "sparse"])
@pytest.mark.parametrize("length", [5, 31, 100, 4_000, 20_000, 300_000])
def test_a_blosc_chunk_is_the_documented_frame(tmp_path: Path, dtype: str, values: str, length: int) -> None:
    """Every case of the frame: a whole copy (under 128 bytes, or nothing
    gained), one stream (under 128 values), one plane per byte, planes stored
    as they are, and a float64 chunk of 2^18 values, two blocks of 1 MiB."""
    rng = np.random.default_rng(length)
    if values == "ramp":
        array = (np.arange(length) % 1009).astype(dtype)
    elif values == "noise":
        array = rng.integers(-(2**14), 2**14, length).astype(dtype) if dtype[1] == "i" else rng.standard_normal(length).astype(dtype)
    else:
        array = np.where(rng.random(length) < 0.05, rng.integers(1, 100, length), 0).astype(dtype)
    chunk = min(length, _store.WHOLE_CHUNK_ELEMENTS)
    stored = zarr.create_array(
        str(tmp_path / "a.zarr"),
        shape=array.shape,
        chunks=(chunk,),
        dtype=dtype,
        filters=None,
        compressors=_store._blosc_codec(array.dtype.itemsize),
        zarr_format=3,
    )
    stored[...] = array
    padded = np.zeros(-(-length // chunk) * chunk, dtype=dtype)
    padded[:length] = array
    for index in range(len(padded) // chunk):
        raw = padded[index * chunk : (index + 1) * chunk]
        path = tmp_path / "a.zarr" / "c" / str(index)
        if not raw.any():
            # zarr writes no chunk that holds only the fill value.
            assert not path.exists()
            continue
        _assert_blosc_frame(path.read_bytes(), raw.tobytes(), array.dtype.itemsize)


def test_a_zipped_store_is_the_store_folder_at_the_archive_root_entries_stored(
    tmp_path: Path,
) -> None:
    path = _write(tmp_path, "data.zarr.zip", "zarr.zip", None)
    with zipfile.ZipFile(path) as archive:
        entries = archive.infolist()
    names = [entry.filename for entry in entries]
    assert ".zgroup" in names and ".zmetadata" in names and "X/data/0" in names
    assert all(entry.compress_type == zipfile.ZIP_STORED for entry in entries)
    assert classify_anndata_path(path).zip_root == ""
    # Every chunk first, then the metadata documents, the consolidated
    # metadata last: the end of the archive, read when it opens, describes
    # the store.
    documents = [name.rsplit("/", 1)[-1] in _store.ZARR_METADATA_NAMES for name in names]
    assert documents == sorted(documents)
    assert names[-1] == ".zmetadata"


def test_a_zipped_store_holds_each_arrays_chunks_in_grid_order(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(_store, "SLICED_CHUNK_ELEMENTS", 2)
    for zarr_format, prefix in ((2, "X/data/"), (3, "X/data/c/")):
        path = _write(tmp_path, f"v{zarr_format}.zarr.zip", "zarr.zip", zarr_format)
        with zipfile.ZipFile(path) as archive:
            chunks = [
                name[len(prefix) :]
                for name in archive.namelist()
                if name.startswith(prefix) and name[len(prefix) :].isdigit()
            ]
        assert len(chunks) > 10
        assert chunks == [str(position) for position in range(len(chunks))]


#: Functions of ``os`` that Python has on Linux and not on Windows; macOS
#: lacks some of them too.
POSIX_ONLY = (
    "fchmod", "fdatasync", "fork", "geteuid", "getuid", "posix_fadvise", "posix_fallocate", "pread", "preadv",
    "pwrite", "pwritev", "readv", "sched_getaffinity", "sysconf", "writev",
)


@pytest.mark.parametrize(("name", "output_format", "zarr_format"), OUTPUTS)
def test_every_format_is_written_with_the_calls_every_platform_has(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, name: str, output_format: str, zarr_format: int | None
) -> None:
    """The same file on Windows as on Linux, byte for byte."""
    here = _write(tmp_path / "here", name, output_format, zarr_format)
    for function in POSIX_ONLY:
        monkeypatch.delattr(os, function, raising=False)
    # Python's own count of a process's CPUs (3.13 on) asks sched_getaffinity where there is one, and is cpu_count elsewhere.
    monkeypatch.setattr(os, "process_cpu_count", os.cpu_count, raising=False)
    elsewhere = _write(tmp_path / "elsewhere", name, output_format, zarr_format)
    monkeypatch.undo()

    def contents(path: Path) -> dict[str, bytes]:
        files = [path] if path.is_file() else [item for item in path.rglob("*") if item.is_file()]
        return {item.relative_to(path).as_posix(): item.read_bytes() for item in files}

    assert contents(elsewhere) == contents(here)


@pytest.mark.parametrize("zarr_format", [2, 3])
def test_a_zipped_store_is_the_zarr_store_written_as_one_file_without_a_folder_beside_it(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, zarr_format: int
) -> None:
    """The archive holds, entry for entry, the store ``format="zarr"`` writes;
    and it is written without a folder of its chunks beside it: on a network
    filesystem every file costs a round trip to its metadata server, so a
    store of thousands of chunks took as long as the folder itself."""
    folder = _write(tmp_path / "folder", "data.zarr", "zarr", zarr_format)
    files_when_packed: list[int] = []
    real_zip_file = _store.zipfile.ZipFile

    def counting_zip_file(archive: Any, mode: str = "r", *args: Any, **kwargs: Any) -> Any:
        if mode == "w":
            files_when_packed.append(sum(1 for item in (tmp_path / "zip").rglob("*") if item.is_file()))
        return real_zip_file(archive, mode, *args, **kwargs)

    monkeypatch.setattr(_store.zipfile, "ZipFile", counting_zip_file)
    archive = _write(tmp_path / "zip", "data.zarr.zip", "zarr.zip", zarr_format)
    monkeypatch.undo()

    stored = {item.relative_to(folder).as_posix(): item.read_bytes() for item in folder.rglob("*") if item.is_file()}
    with zipfile.ZipFile(archive) as file:
        assert {name: file.read(name) for name in file.namelist()} == stored
    assert len(stored) > 30
    # One spool of the chunks, beside the target while the archive is packed.
    assert files_when_packed == [1]


@pytest.mark.parametrize("zarr_format", [2, 3])
def test_a_zipped_store_depends_on_its_entries_alone(tmp_path: Path, zarr_format: int) -> None:
    """No entry carries the time or permissions the store was written with,
    so the same input always gives the same bytes (as cellucid-r writes it)."""
    first = _write(tmp_path / "first", "data.zarr.zip", "zarr.zip", zarr_format)
    with zipfile.ZipFile(first) as archive:
        entries = archive.infolist()
    assert {entry.date_time for entry in entries} == {(1980, 1, 1, 0, 0, 0)}
    assert {entry.external_attr >> 16 for entry in entries} == {0o100644}
    second = _write(tmp_path / "second", "data.zarr.zip", "zarr.zip", zarr_format)
    assert first.read_bytes() == second.read_bytes()


@pytest.mark.parametrize("zarr_format", [2, 3])
def test_a_zarr_folder_stores_every_chunk_of_every_array(tmp_path: Path, zarr_format: int) -> None:
    """A chunk holding only the fill value is stored too (as cellucid-r and the
    served store write it): zarr-python leaves it out by default, and a web
    host answers a chunk left out with 404, which the browser reports as an
    error -- the priority seed of 0 on every opening, an all-zero column
    whenever it is read. Leaving it out saves no request: the reader asks
    for it either way. Every array says so, whatever it holds: a chunk it lacks
    later was lost, and a reader refuses it where Zarr's rule would read the
    fill value."""
    obs = _inputs()["obs"].assign(all_zero=np.zeros(N_CELLS))
    path = _write(tmp_path, "data.zarr", "zarr", zarr_format, obs=obs, obs_keys=["cell_type", "all_zero"])
    root = zarr.open_group(path, mode="r")
    missing = []
    silent = []

    def visit(group: Any, prefix: str) -> None:
        for name, array in group.arrays():
            key = f"{prefix}{name}"
            if array.attrs.get(EVERY_CHUNK_STORED) is not True:
                silent.append(key)
            grid = [-(-extent // size) for extent, size in zip(array.shape, array.chunks, strict=True)]
            if 0 in grid:
                continue
            for coords in np.ndindex(*grid) if grid else [()]:
                if zarr_format == 2:
                    chunk = path / key / (".".join(map(str, coords)) if coords else "0")
                else:
                    chunk = path.joinpath(key, "c", *map(str, coords))
                if not chunk.is_file():
                    missing.append(chunk.relative_to(path).as_posix())
        for name, child in group.groups():
            visit(child, f"{prefix}{name}/")

    visit(root, "")
    assert missing == []
    assert silent == []
    assert (path / "uns/cellucid/priority/seed").is_dir()


def test_a_zarr_v3_chunk_is_the_same_bytes_on_every_run_and_platform(tmp_path: Path) -> None:
    """gzip's header has a time field, which numcodecs fills with the time of
    writing, and an operating system field, which zlib's own gzip framing
    fills with the platform zlib was built for: either would make a chunk's
    bytes depend on when or where it was written. Every gzip chunk, strings
    included, starts with the one header cellucid-r writes too (time 0,
    operating system 255, unknown); every other chunk is the Blosc frame of
    its values (which carries neither)."""
    path = _write(tmp_path, "data.zarr", "zarr", 3)
    root = zarr.open_group(path, mode="r")
    chunks = [entry for entry in path.rglob("*") if entry.is_file() and "/c/" in entry.as_posix()]
    assert chunks
    framed = gzipped = 0
    for chunk in chunks:
        data = chunk.read_bytes()
        key = chunk.relative_to(path).as_posix().split("/c/")[0]
        if json.loads((path / key / "zarr.json").read_text(encoding="utf-8"))["codecs"][-1]["name"] == "blosc":
            array = root[key]
            coords = [int(part) for part in chunk.relative_to(path / key / "c").parts]
            raw = np.zeros(array.chunks, dtype=array.dtype)
            box = tuple(slice(at * size, (at + 1) * size) for at, size in zip(coords, array.chunks, strict=True))
            values = np.asarray(array[box])
            raw[tuple(slice(0, extent) for extent in values.shape)] = values
            _assert_blosc_frame(data, raw.tobytes(), array.dtype.itemsize)
            framed += 1
            continue
        assert data[:10] == b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\xff", chunk
        gzipped += 1
    assert framed
    assert gzipped


@pytest.mark.parametrize(("name", "output_format", "zarr_format"), OUTPUTS)
def test_the_browser_decodes_every_array_and_the_server_names_the_dataset(
    tmp_path: Path, name: str, output_format: str, zarr_format: int | None
) -> None:
    path = _write(
        tmp_path,
        name,
        output_format,
        zarr_format,
        embedding_defaults={"2d": "X_umap"},
        obs_keys=["cell_type", "score"],
    )
    store = classify_anndata_path(path)
    assert browser_undecodable(store) == []
    assert read_cellucid_identity(store) == ("toy-v1", "Toy blood")

    # Served as it is: no name or id given, no launch choice repeated (the
    # viewer reads uns['cellucid']['defaults'] from the store itself).
    server = AnnDataServer(path, quiet=True, serve_web_ui=False)
    assert (server.dataset_id, server.dataset_name) == ("toy-v1", "Toy blood")
    assert server.defaults == {}
    entry = server._datasets_document()["datasets"][0]
    assert entry["id"] == "toy-v1" and entry["anndata"]["defaults"] == {}
    if store.layout == "folder":
        # Consolidated metadata is in the store, so nothing is built in memory.
        assert server._served.generated_metadata is None


# =============================================================================
# uns['cellucid']
# =============================================================================


@pytest.mark.core
def test_uns_cellucid_holds_exactly_what_was_given(tmp_path: Path) -> None:
    adata = _read(
        _write(
            tmp_path,
            "data.h5ad",
            "h5ad",
            None,
            dataset_description="",
            citation_text="Doe et al. 2026",
            citation_url="https://doi.org/10.0000/x",
            source_name="CELLxGENE",
            embedding_defaults={"2d": "X_umap", "3d": ("X_pca", [2, 0, 1])},
            latent_key="X_pca",
            obs_keys=["cell_type", "score"],
            var_gene_id_column="symbol",
            vector_field_default="velocity",
            normalize_embeddings=False,
            centroid_min_points=5,
        )
    )
    cellucid = adata.uns["cellucid"]
    defaults = cellucid.pop("defaults")
    outliers = cellucid.pop("outlierQuantiles")
    assert outliers["latentKey"] == "X_pca"
    assert outliers["minPoints"] == 5
    assert cellucid == {
        "schema": 1,
        "id": "toy-v1",
        "name": "Toy blood",
        "description": "",
        "citation": {"text": "Doe et al. 2026", "url": "https://doi.org/10.0000/x"},
        "source": {"name": "CELLxGENE"},
        "totalCounts": {"field": "total_counts", "over": "stored genes"},
    }
    assert defaults["embedding2d"] == "X_umap"
    assert defaults["embedding3d"]["key"] == "X_pca"
    assert list(defaults["embedding3d"]["columns"]) == [2, 0, 1]
    assert defaults["latentKey"] == "X_pca"
    assert list(defaults["obsKeys"]) == ["cell_type", "score"]
    assert defaults["geneIdColumn"] == "symbol"
    assert defaults["vectorFieldDefault"] == "velocity"
    assert isinstance(defaults["normalizeEmbeddings"], bool | np.bool_)
    assert not defaults["normalizeEmbeddings"]
    assert defaults["centroidMinPoints"] == 5
    # Every key is one the web app's launch-default validator accepts.
    assert set(defaults) <= {
        "embedding1d", "embedding2d", "embedding3d", "knn", "expression", "geneIdColumn",
        "latentKey", "vectorFieldDefault", "obsKeys", "normalizeEmbeddings",
        "centroidMinPoints",
    }


# =============================================================================
# Genes
# =============================================================================


def test_gene_identifiers_keep_those_genes_in_that_order(tmp_path: Path) -> None:
    given = _inputs()
    adata = _read(
        _write(
            tmp_path,
            "data.h5ad",
            "h5ad",
            None,
            gene_identifiers=["GENE5", "GENE0", "GENE9"],
            var_gene_id_column="symbol",
        )
    )
    assert list(adata.var["symbol"]) == ["GENE5", "GENE0", "GENE9"]
    assert list(adata.var_names) == ["ENSG00005", "ENSG00000", "ENSG00009"]
    np.testing.assert_array_equal(
        adata.X.toarray(), given["gene_expression"].toarray()[:, [5, 0, 9]]
    )


def test_genes_are_named_by_the_id_column_when_var_has_no_index(tmp_path: Path) -> None:
    var = _inputs()["var"].reset_index(drop=True)
    adata = _read(_write(tmp_path, "data.h5ad", "h5ad", None, var=var, var_gene_id_column="symbol"))
    assert list(adata.var_names) == list(var["symbol"])


def test_repeated_names_are_made_unique_and_reported(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    given = _inputs()
    obs = given["obs"].copy()
    obs.index = ["a", "a", *obs.index[2:]]
    var = given["var"].copy()
    var.index = ["MATR3", "MATR3", *var.index[2:]]
    # The gene-name column is stored as it is; the viewer makes its repeated names unique when it reads them.
    var["symbol"] = ["CD3E", "CD3E", *var["symbol"][2:]]
    path = _write(tmp_path, "data.h5ad", "h5ad", None, obs=obs, var=var, var_gene_id_column="symbol")
    adata = _read(path)
    assert list(adata.obs_names[:2]) == ["a", "a-1"]
    assert list(adata.var_names[:2]) == ["MATR3", "MATR3-1"]
    assert list(adata.var["symbol"][:2]) == ["CD3E", "CD3E"]
    assert [(note.component, note.reason, note.elements) for note in notes_logged(caplog)] == [
        ("obs", "names-made-unique", ("a",)),
        ("var", "names-made-unique", ("MATR3",)),
        ("var_gene_id_column", "names-changed-when-read", ("var['symbol']",)),
    ]
    # What each gene was called stays beside the index, and only where that is not its name.
    assert list(adata.var["cellucid_original_name"]) == list(var.index)
    assert "cellucid_original_name" not in _read(_write(tmp_path, "distinct.h5ad", "h5ad", None)).var

    # An object prepare() wrote, some of its genes taken: the index stands, and each gene is still called what it was.
    second = adata[:, 1:].copy()
    again = _read(_write(tmp_path, "again.h5ad", "h5ad", None, var=second.var, gene_expression=second.X))
    assert list(again.var_names[:1]) == ["MATR3-1"]
    assert list(again.var["cellucid_original_name"]) == list(var.index[1:])
    # Its genes named anew, the column says nothing of them.
    named = second.var.set_axis([f"ENSG{gene}" for gene in range(second.n_vars)], axis=0)
    with pytest.warns(UserWarning, match=re.escape("var['cellucid_original_name'] is not written")):
        anew = _read(_write(tmp_path, "anew.h5ad", "h5ad", None, var=named, gene_expression=second.X))
    assert list(anew.var_names) == list(named.index)
    assert "cellucid_original_name" not in anew.var


def test_without_obs_cells_are_named_by_position(tmp_path: Path) -> None:
    adata = _read(_write(tmp_path, "data.h5ad", "h5ad", None, obs=None))
    assert list(adata.obs_names[:3]) == ["0", "1", "2"]
    # The toy X holds counts, so its cells' totals are the one column.
    assert list(adata.obs.columns) == ["total_counts"]


@pytest.mark.parametrize(("name", "output_format", "zarr_format"), OUTPUTS)
def test_only_embeddings_is_a_complete_dataset(
    tmp_path: Path, name: str, output_format: str, zarr_format: int | None
) -> None:
    path = prepare(
        tmp_path / name,
        format=output_format,
        embeddings={"X_umap": np.zeros((5, 2))},
        dataset_id="tiny",
        dataset_name="Tiny",
        **({} if zarr_format is None else {"zarr_format": zarr_format}),
    )
    adata = _read(path)
    assert adata.shape == (5, 0) and adata.X is None
    assert list(adata.obsm) == ["X_umap"]


# =============================================================================
# Refusals: before anything is written
# =============================================================================


REFUSALS = [
    pytest.param({"dataset_id": "has space"}, "argument-identifier", id="bad-id"),
    pytest.param({"dataset_name": " \u00a0 "}, "argument-text", id="blank-name"),
    pytest.param({"citation_url": "https://x.org"}, "argument-url-text", id="url-without-text"),
    pytest.param({"source_name": "S", "source_url": "ftp://x.org"}, "argument-url", id="non-http-url"),
    pytest.param({"embeddings": {}, "vector_fields": None, "latent_key": "X_pca"}, "argument-embedding-none", id="latent-without-embedding"),
    pytest.param({"embeddings": {}, "vector_fields": None, "embedding_defaults": {"2d": "X_umap"}}, "argument-embedding-none", id="default-without-embedding"),
    pytest.param({"embeddings": {"X/umap": np.zeros((N_CELLS, 2))}}, "argument-key-path", id="slash-key"),
    pytest.param({"obs": pd.DataFrame({" score": range(N_CELLS)})}, "argument-text-character", id="name-after-a-space"),
    pytest.param({"obs": pd.DataFrame({"a\u200bb": range(N_CELLS)})}, "argument-text-character", id="name-with-a-zero-width-space"),
    pytest.param({"embeddings": {"X_umap": np.zeros((N_CELLS, 2)), "x_UMAP": np.zeros((N_CELLS, 2))}}, "argument-key-case", id="case-collision"),
    pytest.param({"embeddings": {"X_caf\u00e9": np.zeros((N_CELLS, 2)), "X_cafe\u0301": np.zeros((N_CELLS, 2))}}, "argument-key-case", id="unicode-form-collision"),
    pytest.param({"obs": pd.DataFrame({"\u7ec6\u80de" * 43: range(N_CELLS)})}, "argument-key-path", id="name-longer-than-a-file-name"),
    pytest.param({"embeddings": {"X_umap": np.full((N_CELLS, 2), np.nan)}}, "argument-no-cell-placed", id="no-cell-placed"),
    pytest.param({"embeddings": {"X_umap": np.where(np.arange(N_CELLS)[:, None] == 3, [np.nan, 0.0], [1e39, 1.0])}}, "argument-not-finite", id="placed-cell-beyond-float32"),
    pytest.param({"embeddings": {"X_umap": np.zeros((N_CELLS + 1, 2))}, "vector_fields": None}, "argument-cells-count", id="row-mismatch"),
    pytest.param({"embeddings": {}, "vector_fields": None, "gene_expression": sparse.csr_matrix((N_CELLS + 1, N_GENES))}, "argument-cells-count", id="expression-rows-against-obs"),
    pytest.param({"embeddings": {}, "vector_fields": None, "obs": pd.DataFrame(index=pd.Index([], dtype=object)), "gene_expression": None, "var": None, "connectivities": None}, "argument-cells-none", id="no-cells"),
    pytest.param({"obs": pd.DataFrame({"_index": range(N_CELLS)})}, "argument-frame-index-column", id="index-column"),
    pytest.param({"obs": pd.DataFrame({"x": [np.inf] * N_CELLS})}, "argument-column-infinite", id="infinite-obs"),
    pytest.param({"obs": pd.DataFrame({"t": pd.to_datetime(["2026-01-01"] * N_CELLS)})}, "argument-column-type", id="datetime-obs"),
    pytest.param({"obs": pd.DataFrame({"m": ["a", 1] * (N_CELLS // 2)})}, "argument-column-mixed", id="mixed-obs"),
    pytest.param({"gene_expression": sparse.csr_matrix(np.full((N_CELLS, N_GENES), np.inf))}, "argument-not-finite", id="infinite-expression"),
    pytest.param({"gene_expression": np.where(np.arange(N_GENES) == 2, -np.inf, np.ones((N_CELLS, N_GENES)))}, "argument-not-finite", id="infinite-dense-expression"),
    pytest.param({"gene_expression": sparse.csr_matrix(np.full((N_CELLS, N_GENES), 1e39))}, "argument-not-finite", id="expression-beyond-float32"),
    pytest.param({"gene_expression": np.zeros((N_GENES, N_CELLS))}, "argument-cells-count", id="transposed-expression"),
    pytest.param({"gene_expression": None}, "argument-genes-without-expression", id="var-without-expression"),
    pytest.param({"var": None}, "argument-gene-names-missing", id="unnamed-genes"),
    pytest.param({"gene_identifiers": ["NOPE"]}, "argument-gene-identifiers-unknown", id="unknown-gene"),
    pytest.param({"connectivities": sparse.csr_matrix(np.triu(np.ones((N_CELLS, N_CELLS)), 1))}, "argument-connectivities-symmetric", id="asymmetric-graph"),
    pytest.param({"connectivities": sparse.csr_matrix(np.full((N_CELLS, N_CELLS), np.nan))}, "argument-not-finite", id="graph-with-a-missing-weight"),
    pytest.param({"connectivities": -sparse.csr_matrix(np.ones((N_CELLS, N_CELLS)) - np.eye(N_CELLS))}, "argument-connectivities-negative", id="negative-graph"),
    pytest.param({"vector_fields": {"velocity": {"X_pca": np.zeros((N_CELLS, 2))}}}, "argument-vector-field-width", id="vectors-narrower-than-embedding"),
    pytest.param({"vector_fields": {"velocity": {"X_tsne": np.zeros((N_CELLS, 2))}}}, "argument-embedding-unknown", id="vectors-on-unknown-embedding"),
    pytest.param({"embeddings": {"umap": np.zeros((N_CELLS, 2))}, "vector_fields": {"velocity": {"umap": np.zeros((N_CELLS, 2))}}}, "argument-vector-field-basis", id="vectors-on-unprefixed-embedding"),
    pytest.param({"vector_fields": {"X_velocity": {"X_umap": np.zeros((N_CELLS, 2))}}}, "argument-vector-field-key-read", id="vector-field-named-like-an-embedding"),
    pytest.param({"embeddings": {"X_umap": np.zeros((N_CELLS, 2)), "X_fwd_umap": np.zeros((N_CELLS, 2))}, "vector_fields": {"T_fwd": {"X_umap": np.zeros((N_CELLS, 2))}}}, "argument-vector-field-key-read", id="vector-key-shadowed-by-a-longer-basis"),
    pytest.param({"vector_fields": {"a_b": {"X_umap": np.zeros((N_CELLS, 2))}, "a": {"X_b_umap": np.zeros((N_CELLS, 2))}}, "embeddings": {"X_umap": np.zeros((N_CELLS, 2)), "X_b_umap": np.zeros((N_CELLS, 2))}}, "argument-vector-field-key-twice", id="two-fields-one-key"),
    pytest.param({"vector_field_default": "drift"}, "argument-vector-field-default", id="unknown-vector-default"),
    pytest.param({"latent_key": "velocity_umap"}, "argument-latent-key", id="latent-not-embedding"),
    pytest.param({"embedding_defaults": {"2d": "X_tsne"}}, "argument-embedding-unknown", id="unknown-embedding-default"),
    pytest.param({"embedding_defaults": {"3d": ("X_pca", [0, 0, 1])}}, "argument-embedding-defaults-columns", id="repeated-column"),
    pytest.param({"obs_keys": ["nope"]}, "argument-obs-key-unknown", id="unknown-obs-key"),
    pytest.param({"var_gene_id_column": "nope"}, "argument-gene-column", id="unknown-gene-column"),
    pytest.param({"var_gene_id_column": "highly_variable"}, "argument-gene-column-unusable", id="gene-column-of-true-and-false"),
    pytest.param({"force": 1}, "argument-flag", id="non-bool-force"),
]


def test_one_refusal_names_every_column_the_store_cannot_name_with_the_line_that_renames_them(tmp_path: Path) -> None:
    obs = pd.DataFrame({name: np.arange(N_CELLS) for name in ("Unnamed: 0", "Cluster", "T/NK", "cluster", " score", "\ufeffbatch")})
    with refused("argument-key-path") as raised:
        _write(tmp_path, "data.h5ad", "h5ad", None, obs=obs)
    said = str(raised.value)
    line = said[said.index("obs.rename("):].removesuffix(".")
    eval(line, {"obs": obs})
    assert list(obs.columns) == ["Unnamed_ 0", "Cluster", "T_NK", "cluster_2", "score", "batch"]
    _write(tmp_path, "data.h5ad", "h5ad", None, obs=obs)


def test_a_cell_an_embedding_does_not_place_is_written_as_given_and_gets_no_outlier_quantile(tmp_path: Path) -> None:
    """A row holding NaN is a cell the array has no value for (an embedding
    computed on some of the cells): written as given, not drawn by the viewer
    in that embedding, and, in the latent space, given no outlier quantile;
    the other cells are measured without it."""
    rng = np.random.default_rng(3)
    umap = rng.normal(size=(N_CELLS, 2))
    umap[[2, 7]] = np.nan
    latent = rng.normal(size=(N_CELLS, 4))
    latent[5, 1] = np.nan
    obs = pd.DataFrame({"group": pd.Categorical(["a", "b"] * (N_CELLS // 2))})
    adata = _read(
        _write(
            tmp_path, "data.h5ad", "h5ad", None,
            embeddings={"X_umap": umap, "X_latent": latent}, vector_fields=None, obs=obs,
            latent_key="X_latent", centroid_min_points=2,
        )
    )
    written = np.asarray(adata.obsm["X_umap"])
    assert np.isnan(written[[2, 7]]).all()
    assert np.array_equal(written[~np.isnan(umap).any(axis=1)], umap[~np.isnan(umap).any(axis=1)].astype(np.float32))
    quantiles = np.asarray(adata.uns["cellucid"]["outlierQuantiles"]["fields"]["group"])
    expected = latent_outlier_quantiles(latent.astype(np.float32), obs["group"].cat.codes.to_numpy(), 2, 2)
    assert np.isnan(quantiles[5]) and np.array_equal(quantiles, expected, equal_nan=True)


def test_a_self_loop_is_no_edge_seurat_snn_is_written_without_its_diagonal(tmp_path: Path) -> None:
    """Seurat's ``FindNeighbors`` counts each cell among its own neighbors: its
    ``<assay>_snn`` graph has 1 on the diagonal. A self-loop is no edge anyone can
    draw, so the diagonal is left out (as the web app and cellucid-r leave it
    out), never the graph refused."""
    ring = sparse.diags([np.ones(N_CELLS - 1), np.ones(N_CELLS - 1)], [-1, 1], format="csr") * 0.5
    snn = (ring + sparse.identity(N_CELLS, format="csr")).tocsr()
    written = _read(_write(tmp_path, "data.h5ad", "h5ad", None, connectivities=snn)).obsp["connectivities"]
    assert written.diagonal().sum() == 0
    assert (written != ring.astype(np.float32)).nnz == 0


@pytest.mark.core
@pytest.mark.parametrize(
    "without",
    [
        pytest.param({}, id="cells-from-obs"),
        pytest.param({"obs": None}, id="cells-from-gene-expression"),
        pytest.param({"obs": None, "gene_expression": None, "var": None, "connectivities": None}, id="nothing-names-the-cells"),
    ],
)
def test_a_dataset_with_no_embedding_is_written_and_names_its_cells(tmp_path: Path, without: dict[str, Any]) -> None:
    """``embeddings`` is optional: the cells come from obs, else gene_expression;
    the viewer opens the file with nothing drawn and computes one on request."""
    given = {**_inputs(), "embeddings": {}, "vector_fields": None, **without}
    if all(given.get(key) is None for key in ("obs", "gene_expression")):
        with refused("argument-cells-missing") as raised:
            prepare(tmp_path / "data.zarr", format="zarr", **given)
        assert str(raised.value) == "prepare() needs the cells: data=, obs=, gene_expression= or embeddings=."
        assert list(tmp_path.iterdir()) == []
        return
    adata = _read(prepare(tmp_path / "data.zarr", format="zarr", **given))
    assert dict(adata.obsm) == {}
    assert adata.n_obs == N_CELLS
    expected_names = list(given["obs"].index) if given["obs"] is not None else [str(i) for i in range(N_CELLS)]
    assert list(adata.obs_names) == expected_names
    np.testing.assert_array_equal(adata.X.toarray(), given["gene_expression"].toarray().astype(np.float32))
    assert "defaults" not in adata.uns["cellucid"]
    assert "outlierQuantiles" not in adata.uns["cellucid"]


@pytest.mark.core
@pytest.mark.parametrize(("overrides", "code"), REFUSALS)
def test_a_defect_is_refused_before_anything_is_written(
    tmp_path: Path, overrides: dict[str, Any], code: str
) -> None:
    with refused(code):
        _write(tmp_path, "data.h5ad", "h5ad", None, **overrides)
    assert list(tmp_path.iterdir()) == []


def test_inputs_that_name_the_cells_or_genes_name_them_alike_in_one_order(tmp_path: Path) -> None:
    """A data frame in another order would give each cell another's values: it
    is refused, whichever input it is and whatever object it goes with."""
    given = _inputs()
    cells, genes, turned = given["obs"].index, given["var"].index, slice(None, None, -1)
    umap = pd.DataFrame(given["embeddings"]["X_umap"], index=cells)
    counts = pd.DataFrame(given["gene_expression"].toarray(), index=cells, columns=genes)
    adata = ad.AnnData(X=given["gene_expression"], obs=given["obs"].copy(), var=given["var"].copy())
    given["vector_fields"], given["vector_field_default"] = None, None
    named = {"dataset_id": "o", "dataset_name": "O"}

    def written(**arguments: Any) -> ad.AnnData:
        return _read(prepare(tmp_path / "data.h5ad", format="h5ad", force=True, **{**given, **arguments}))

    ring = pd.DataFrame(np.ones((len(cells), len(cells))), index=cells, columns=cells)
    for wrong in (
        {"embeddings": {"X_umap": umap.iloc[turned]}},
        {"gene_expression": counts.iloc[turned]},
        {"connectivities": ring.iloc[turned]},
        {"connectivities": ring.iloc[:, turned]},
        {"vector_fields": {"velocity": {"X_umap": umap.iloc[turned]}}},
        {"obs": given["obs"].iloc[turned], "gene_expression": counts},
        {"obs": None, "embeddings": {"X_umap": umap}, "gene_expression": counts.iloc[turned]},
    ):
        with refused("argument-cell-names-disagree"):
            written(**wrong)
    with refused("argument-gene-names-disagree"):
        written(gene_expression=counts.iloc[:, turned])
    for wrong, code in (({"obs": adata.obs.iloc[turned]}, "cell"), ({"embeddings": {"X_umap": umap.iloc[turned]}}, "cell"), ({"var": adata.var.iloc[turned]}, "gene")):
        with refused(f"argument-{code}-names-disagree"):
            prepare(tmp_path / "o.h5ad", format="h5ad", data=adata, **named, **wrong)
    assert list(tmp_path.iterdir()) == []

    # The same names in one order, and names where obs and var have none.
    whole = written(embeddings={"X_umap": umap}, gene_expression=counts)
    unnamed = written(
        embeddings={"X_umap": umap}, gene_expression=counts,
        obs=given["obs"].reset_index(drop=True), var=given["var"].reset_index(drop=True),
    )
    for read in (whole, unnamed):
        assert list(read.obs_names) == list(cells) and list(read.var_names) == list(genes)
        np.testing.assert_array_equal(read.X.toarray() if sparse.issparse(read.X) else read.X, counts.to_numpy())
        np.testing.assert_array_equal(read.obsm["X_umap"], umap.to_numpy(np.float32))
    # An AnnData of arrays names its cells and genes 0 to n - 1: obs and var name them.
    bare = ad.AnnData(X=given["gene_expression"])
    path = prepare(tmp_path / "bare.h5ad", format="h5ad", data=bare, obs=given["obs"], var=given["var"], **named)
    assert list(_read(path).obs_names) == list(cells) and list(_read(path).var_names) == list(genes)


#: The four choices and what each is for, as every refusal of ``format`` lists them.
FORMAT_CHOICES = (
    'format must be "h5ad", "zarr", "zarr.zip" or "h5mu":\n'
    '  "h5ad"      one .h5ad file: for single-file hosts (Zenodo, Figshare, Hugging Face, '
    "S3, a lab server), local files, \"cellucid serve\" and Jupyter.\n"
    '  "zarr"      a .zarr folder of small files: for GitHub (no file over 100 MB, no LFS).\n'
    '  "zarr.zip"  the Zarr store in one .zarr.zip file: wherever an .h5ad goes.\n'
    '  "h5mu"      one .h5mu file, for a MuData (data=mdata): wherever an .h5ad goes.'
)


def test_format_is_required_and_its_absence_names_the_choices(tmp_path: Path) -> None:
    signature = inspect.signature(prepare)
    assert signature.parameters["format"].default is inspect.Parameter.empty
    assert list(signature.parameters)[:2] == ["out_path", "format"]
    with refused("argument-format") as raised:
        prepare(tmp_path / "data.h5ad", **_inputs())
    assert str(raised.value) == (
        f"prepare() needs format=, the kind of output to write. {FORMAT_CHOICES}"
    )
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize("output_format", ["H5AD", "zarr.ZIP", "zip", ".h5ad", None, 2])
def test_a_format_outside_the_four_is_refused_with_the_choices(
    tmp_path: Path, output_format: object
) -> None:
    with refused("argument-format") as raised:
        prepare(tmp_path / "data.h5ad", format=output_format, **_inputs())  # type: ignore[arg-type]
    assert str(raised.value) == f"{FORMAT_CHOICES}\nGot {output_format!r}."
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize(
    ("name", "output_format", "message", "instead"),
    [
        pytest.param("data.zarr", "h5ad", 'format="h5ad" writes an .h5ad file, and out_path {path!r} ends in .zarr, which format="zarr" writes: write {instead!r} instead.', "data.h5ad", id="h5ad-to-zarr"),
        pytest.param("data.zarr.zip", "h5ad", 'format="h5ad" writes an .h5ad file, and out_path {path!r} ends in .zarr.zip, which format="zarr.zip" writes: write {instead!r} instead.', "data.h5ad", id="h5ad-to-zip"),
        pytest.param("data.h5ad", "zarr", 'format="zarr" writes a .zarr folder, and out_path {path!r} ends in .h5ad, which format="h5ad" writes: write {instead!r} instead.', "data.zarr", id="zarr-to-h5ad"),
        pytest.param("data.zarr.zip", "zarr", 'format="zarr" writes a .zarr folder, and out_path {path!r} ends in .zarr.zip, which format="zarr.zip" writes: write {instead!r} instead.', "data.zarr", id="zarr-to-zip"),
        pytest.param("data.zarr", "zarr.zip", 'format="zarr.zip" writes a .zarr.zip file, and out_path {path!r} ends in .zarr, which format="zarr" writes: write {instead!r} instead.', "data.zarr.zip", id="zip-to-zarr"),
        pytest.param("data.h5ad", "zarr.zip", 'format="zarr.zip" writes a .zarr.zip file, and out_path {path!r} ends in .h5ad, which format="h5ad" writes: write {instead!r} instead.', "data.zarr.zip", id="zip-to-h5ad"),
        pytest.param("data.loom", "h5ad", 'format="h5ad" writes an .h5ad file, and out_path {path!r} does not end in .h5ad: write {instead!r} instead.', "data.loom.h5ad", id="unknown-suffix"),
        pytest.param(".zarr", "zarr", 'format="zarr" writes a .zarr folder, and out_path {path!r} is only the suffix: write {instead!r} instead.', "data.zarr", id="bare-suffix"),
    ],
)
def test_an_out_path_that_disagrees_with_format_is_refused_with_the_path_to_write(
    tmp_path: Path, name: str, output_format: str, message: str, instead: str
) -> None:
    path = str(tmp_path / name)
    with refused("argument-out-path-suffix") as raised:
        prepare(path, format=output_format, **_inputs())  # type: ignore[arg-type]
    assert str(raised.value) == message.format(path=path, instead=str(tmp_path / instead))
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize(
    ("name", "output_format", "suffix"),
    [
        pytest.param("Data.H5AD", "h5ad", "Data.H5AD", id="h5ad"),
        pytest.param("Data.ZARR", "zarr", "Data.ZARR", id="zarr"),
        pytest.param("Data.Zarr.Zip", "zarr.zip", "Data.Zarr.Zip", id="zarr-zip"),
    ],
)
def test_the_suffix_matches_format_in_any_letter_case(
    tmp_path: Path, name: str, output_format: str, suffix: str
) -> None:
    assert _write(tmp_path, name, output_format, None).name == suffix


@pytest.mark.parametrize(
    ("name", "output_format", "zarr_format", "code"),
    [
        pytest.param("data.h5ad", "h5ad", 2, "argument-zarr-format-unused", id="zarr-format-for-h5ad"),
        pytest.param("data.zarr", "zarr", 4, "argument-zarr-format", id="unknown-zarr-format"),
        pytest.param("data.zarr.zip", "zarr.zip", True, "argument-zarr-format", id="bool-zarr-format"),
    ],
)
def test_zarr_format_is_2_or_3_and_only_for_a_zarr_output(
    tmp_path: Path, name: str, output_format: str, zarr_format: Any, code: str
) -> None:
    with refused(code):
        _write(tmp_path, name, output_format, zarr_format)
    assert list(tmp_path.iterdir()) == []


def test_an_existing_output_is_replaced_only_with_force(tmp_path: Path) -> None:
    path = _write(tmp_path, "data.zarr", "zarr", 2)
    with pytest.raises(FileExistsError):
        _write(tmp_path, "data.zarr", "zarr", 2)
    assert (path / ".zgroup").is_file()
    _write(tmp_path, "data.zarr", "zarr", 3, force=True)
    assert (path / "zarr.json").is_file() and not (path / ".zgroup").exists()
    assert sorted(item.name for item in tmp_path.iterdir()) == ["data.zarr"]


def test_force_never_replaces_what_the_data_is_read_from(tmp_path: Path) -> None:
    source = tmp_path / "source.h5ad"
    ad.AnnData(sparse.random(6, 4, density=0.5, format="csr", dtype=np.float32)).write_h5ad(source)
    before = source.read_bytes()
    backed = ad.read_h5ad(source, backed="r")
    (tmp_path / "link.h5ad").symlink_to(source)
    names = {"dataset_id": "source", "dataset_name": "Source"}
    for data in (backed, backed[:3]):
        for name in ("source.h5ad", "link.h5ad"):
            with refused("argument-out-path-source"):
                prepare(tmp_path / name, format="h5ad", data=data, force=True, **names)
    with refused("argument-out-path-source"):
        prepare(source, format="h5ad", gene_expression=backed.X, force=True, **names)
    backed.file.close()
    assert source.read_bytes() == before

    store = tmp_path / "source.zarr"
    ad.read_h5ad(source).write_zarr(store)
    lazy = ad.AnnData(ad.io.sparse_dataset(zarr.open(store, mode="r")["X"]))
    with refused("argument-out-path-source"):
        prepare(store, format="zarr", data=lazy, force=True, **names)

    # Read into memory, the data no longer needs its file.
    prepare(source, format="h5ad", data=ad.read_h5ad(source), force=True, **names)
    assert "cellucid" in ad.read_h5ad(source).uns


def test_a_folder_that_may_not_be_written_is_refused_by_name_before_anything_is_read(tmp_path: Path) -> None:
    folder = tmp_path / "shared"
    folder.mkdir()
    folder.chmod(0o555)
    if os.access(folder, os.W_OK):
        pytest.skip("this account writes in a folder nobody may write in")
    for name in ("shared/data.h5ad", "shared/new/data.h5ad"):
        with refused("argument-out-path-unwritable") as raised:
            _write(tmp_path, name, "h5ad", None)
        assert str(folder) in str(raised.value) and ".partial" not in str(raised.value)


def test_force_never_replaces_a_folder_that_is_not_a_zarr_store(tmp_path: Path) -> None:
    folder = tmp_path / "results.zarr"
    folder.mkdir()
    (folder / "notes.txt").write_text("keep", encoding="utf-8")
    with refused("argument-out-path-not-store"):
        _write(tmp_path, "results.zarr", "zarr", 2, force=True)
    assert (folder / "notes.txt").read_text(encoding="utf-8") == "keep"
    file_folder = tmp_path / "data.h5ad"
    file_folder.mkdir()
    with refused("argument-out-path-folder"):
        _write(tmp_path, "data.h5ad", "h5ad", None, force=True)


@pytest.mark.parametrize("target", ["a store", "nothing"])
def test_force_never_replaces_a_symbolic_link(tmp_path: Path, target: str) -> None:
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    if target == "a store":
        _write(elsewhere, "data.zarr", "zarr", 2)
    link = tmp_path / "data.zarr"
    try:
        link.symlink_to(elsewhere / "data.zarr", target_is_directory=True)
    except OSError as error:
        pytest.skip(f"No symbolic links on this platform: {error}")
    with pytest.raises(FileExistsError):
        _write(tmp_path, "data.zarr", "zarr", 2)
    with refused("argument-out-path-link"):
        _write(tmp_path, "data.zarr", "zarr", 3, force=True)
    assert link.is_symlink()
    assert (elsewhere / "data.zarr" / ".zgroup").is_file() is (target == "a store")
    assert sorted(item.name for item in tmp_path.iterdir()) == ["data.zarr", "elsewhere"]


@pytest.mark.parametrize("name, format, zarr_format, cells", [
    ("data.h5ad", "h5ad", None, N_CELLS), ("data.h5ad", "h5ad", None, 3000), ("data.zarr", "zarr", 2, N_CELLS),
    ("data.zarr", "zarr", 3, N_CELLS), ("data.zarr.zip", "zarr.zip", 2, N_CELLS),
])
def test_a_write_the_disk_has_no_room_for_leaves_the_previous_output_and_no_partial_file(
    tmp_path: Path, name: str, format: str, zarr_format: Any, cells: int
) -> None:
    """The system refuses the bytes itself here (a file larger than a process
    may write is refused as a full disk is), so each library fails in its own way:
    HDF5, given more than its cache holds (3000 cells), on reading back what was not written."""
    resource = pytest.importorskip("resource", reason="Windows limits no file's size")

    def held(path: Path) -> dict[str, bytes]:
        return {file.relative_to(tmp_path).as_posix(): file.read_bytes() for file in [path, *path.rglob("*")] if file.is_file()}

    path = _write(tmp_path, name, format, zarr_format)
    before = held(path)
    larger = {} if cells == N_CELLS else {
        "obs": pd.DataFrame(
            {f"field_{i}": pd.Categorical([str(i * j % 9) for j in range(cells)]) if i % 2 else np.arange(cells) / (i + 1) for i in range(60)},
            index=[f"cell{i}" for i in range(cells)],
        ),
        "var": pd.DataFrame(index=[f"gene{i}" for i in range(2000)]),
        "gene_expression": sparse.random(cells, 2000, density=0.05, format="csr", random_state=0),
        "embeddings": {"X_umap": np.random.default_rng(0).random((cells, 2))}, "connectivities": None, "vector_fields": None,
    }
    soft, hard = resource.getrlimit(resource.RLIMIT_FSIZE)
    for room in (200, 2000, 8000, 20000) if larger else (200,):
        resource.setrlimit(resource.RLIMIT_FSIZE, (room, hard))
        try:
            with refused("write-cut") as cut:
                _write(tmp_path, name, format, zarr_format, dataset_name="Other", force=True, **larger)
        finally:
            resource.setrlimit(resource.RLIMIT_FSIZE, (soft, hard))
        assert isinstance(cut.value, OSError) and cut.value.errno == errno.EFBIG
        assert str(path) in str(cut.value) and ".partial" not in str(cut.value)
        assert held(path) == before
        assert [item.name for item in tmp_path.iterdir()] == [name]


@pytest.mark.parametrize("zarr_format", [2, 3])
def test_a_zarr_write_that_fails_ends_once_the_files_under_way_are_written(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, zarr_format: int
) -> None:
    """zarr writes files side by side and raises at the first refused: one
    still being written would put its file into the folder being removed."""
    put, together, under_way = zarr.storage._local._put, threading.Condition(), 0
    refusal, slow = threading.Event(), threading.Event()

    def written(path: Path, *what: Any, **how: Any) -> Any:
        nonlocal under_way
        with together:
            under_way += 1
            together.notify_all()
            paired = not refusal.is_set() and together.wait_for(lambda: under_way > 1 or refusal.is_set(), 0.02)
            first = paired and not refusal.is_set()
            if first:
                refusal.set()
        try:
            if first:
                raise OSError(errno.ENOSPC, "No space left on device")
            if paired:
                time.sleep(0.2)
            return put(path, *what, **how)
        finally:
            with together:
                under_way -= 1
            if paired and not first:
                slow.set()

    monkeypatch.setattr(zarr.storage._local, "_put", written)
    with refused("write-cut"):
        _write(tmp_path, "data.zarr", "zarr", zarr_format)
    assert slow.is_set()
    assert list(tmp_path.iterdir()) == []


def test_what_a_write_leaves_that_cannot_be_removed_never_stands_for_its_outcome(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The reason a store could not be written is the one told, and a store
    that is written is a success, whatever becomes of the staging."""
    path = _write(tmp_path, "data.zarr", "zarr", 2)
    full = OSError(errno.ENOSPC, "No space left on device")

    def cannot(entry: Path, **_: Any) -> None:
        raise OSError(errno.ENOTEMPTY, "Directory not empty", str(entry))

    with monkeypatch.context() as patch:
        def fail(self: Any, elements: Any) -> None:
            patch.setattr(_store.shutil, "rmtree", lambda entry, ignore_errors=False: None if ignore_errors else cannot(entry))
            raise full

        patch.setattr(_store._Writer, "write", fail)
        with refused("write-cut") as raised:
            _write(tmp_path, "data.zarr", "zarr", 2, force=True)
        assert raised.value.__cause__ is full
    with monkeypatch.context() as patch:
        remove = _store.shutil.rmtree
        patch.setattr(_store.shutil, "rmtree", lambda entry, **how: (cannot if entry.name.endswith(".replaced") else remove)(entry, **how))
        with pytest.warns(UserWarning) as said:
            _write(tmp_path, "data.zarr", "zarr", 3, force=True)
    [left] = [item for item in tmp_path.iterdir() if item != path]
    assert [warning for warning in said if str(path) in str(warning.message) and str(left) in str(warning.message)]
    assert (path / "zarr.json").is_file()
    _write(tmp_path, "data.zarr", "zarr", 3, force=True)
    assert sorted(item.name for item in tmp_path.iterdir()) == ["data.zarr"]


def test_sparse_positions_are_sized_by_their_axis_and_pointers_by_the_values() -> None:
    """Billions of stored values over millions of cells keep 4-byte row positions."""
    from types import SimpleNamespace

    many = SimpleNamespace(format="csc", shape=(2_000_000, 30_000), nnz=4_000_000_000)
    assert _store._index_dtype(many) is np.int64
    assert _store._position_dtype(many) is np.int32
    wide = SimpleNamespace(format="csr", shape=(10, 2**31), nnz=5)
    assert _store._index_dtype(wide) is np.int32
    assert _store._position_dtype(wide) is np.int64


def _spliced(kind: str = "csr") -> dict[str, Any]:
    """Two layers of ``_inputs()``'s matrix, unlike it: its counts split in two."""
    counts = _inputs()["gene_expression"]
    unspliced = counts.copy()
    unspliced.data = np.floor(unspliced.data / 3)
    layers = {"spliced": sparse.csr_matrix(counts - unspliced), "unspliced": unspliced}
    return {name: layer.toarray() if kind == "dense" else layer.asformat(kind) for name, layer in layers.items()}


@pytest.mark.parametrize(("name", "output_format", "zarr_format"), OUTPUTS)
def test_layers_are_written_beside_x_as_x_is_stored(tmp_path: Path, name: str, output_format: str, zarr_format: int | None) -> None:
    """Each of ``layers=`` (a matrix a name): on X's cells and genes, in X's
    order of them, gene-major and chunked as X; anndata reads every value."""
    layers = {**_spliced(), "as_x": _inputs()["gene_expression"]}
    kept = [f"ENSG{i:05d}" for i in (5, 2, 9)]
    path = _write(tmp_path, name, output_format, zarr_format, layers=layers, gene_identifiers=kept)
    stored = _stored(path)
    assert set(stored.layers) == set(layers) and stored.layers["spliced"].format == "csc"
    for part in ("data", "indices", "indptr"):
        np.testing.assert_array_equal(getattr(stored.layers["as_x"], part), getattr(stored.X, part))
    written = _read(path)
    for key, layer in layers.items():
        np.testing.assert_array_equal(written.layers[key].toarray(), layer.toarray()[:, [5, 2, 9]])
    if output_format == "zarr":
        group = zarr.open_group(path, mode="r")
        assert group["layers/as_x/data"].chunks == group["X/data"].chunks and group["layers/as_x/indices"].dtype == group["X/indices"].dtype


def test_the_layers_of_an_object_are_asked_for_by_name(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    """Dense or by genes as the object holds them; a note names those left
    out, and one matrix given in place of X keeps them."""
    inputs = _inputs()
    adata = ad.AnnData(
        X=inputs["gene_expression"], obs=inputs["obs"], var=inputs["var"], obsm={"X_umap": inputs["embeddings"]["X_umap"]},
        layers={**_spliced("csc"), "ambiguous": inputs["gene_expression"], "smoothed": _spliced("dense")["spliced"] / 7},
    )
    named = {"format": "zarr", "data": adata, "dataset_id": "s", "dataset_name": "S"}
    asked = ["spliced", "unspliced", "smoothed"]
    for given in ({}, {"gene_expression": adata.layers["ambiguous"]}):
        caplog.clear()
        written = _read(prepare(tmp_path / f"s{len(given)}.zarr", layers=asked, **given, **named))
        assert set(written.layers) == set(asked)
        for key in asked:
            held = adata.layers[key]
            values = written.layers[key]
            np.testing.assert_allclose(
                values.toarray() if sparse.issparse(values) else values, held.toarray() if sparse.issparse(held) else held, rtol=1e-6
            )
        assert (("one-matrix", ("layers['ambiguous']",)) in noted(caplog)) is (given == {})


@pytest.mark.parametrize(("code", "layers"), [
    ("argument-layers", "spliced"),
    ("argument-layers", 3),
    ("argument-layers-each-once", ["spliced", "spliced"]),
    ("argument-layer-unknown", ["spliced", "matrix"]),
    ("argument-layer-shape", {"spliced": np.ones((N_CELLS, N_GENES - 1))}),
    ("argument-expression-shape", {"spliced": np.ones(N_CELLS)}),
    ("argument-key-path", {"splicing/spliced": np.ones((N_CELLS, N_GENES))}),
])
def test_layers_that_cannot_stand_beside_x_are_refused(tmp_path: Path, code: str, layers: Any) -> None:
    inputs = _inputs()
    adata = ad.AnnData(X=inputs["gene_expression"], obs=inputs["obs"], var=inputs["var"], layers=_spliced())
    with refused(code):
        prepare(tmp_path / "x.h5ad", format="h5ad", data=adata, layers=layers, dataset_id="x", dataset_name="X")
    assert not list(tmp_path.iterdir())


def test_layers_need_a_matrix_of_their_genes(tmp_path: Path) -> None:
    """Names with no data, layers with no X, and an object's layers where
    ``raw``'s genes are written: refused, and the way each says goes on."""
    named = {"format": "zarr", "dataset_id": "s", "dataset_name": "S"}
    with refused("argument-layers-without-data"):
        prepare(tmp_path / "a.zarr", **{**_inputs(), "layers": ["spliced"], "format": "zarr"})
    without = {key: value for key, value in _inputs().items() if key not in ("gene_expression", "var")}
    with refused("argument-genes-without-expression"):
        prepare(tmp_path / "b.zarr", format="zarr", layers=_spliced(), **without)
    adata = _scanpy_processed()
    with refused("argument-layers-genes"):
        prepare(tmp_path / "c.zarr", data=adata, layers=["counts"], **named)
    path = prepare(tmp_path / "c.zarr", data=adata, layers=["counts"], gene_expression=adata.X, var=adata.var, **named)
    np.testing.assert_array_equal(restore_original_order(ad.read_zarr(path)).layers["counts"], adata.layers["counts"])


def test_what_an_object_holds_and_prepare_does_not_write_is_named(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    """``data=``: a column with no AnnData encoding Cellucid writes (a date)
    is left out with a note, as cellucid-r leaves it out, and so are layers,
    ``raw``, other graphs and obsm tables, each named; the same column given
    as ``obs=`` is refused with the conversion that keeps it."""
    inputs = _inputs()
    # Pseudotimes of subsamples: each column leaves some cells out, and every cell is left out by one.
    without_a_whole_row = np.where(np.arange(N_CELLS)[:, None] % 2 == np.arange(2), np.nan, 0.5)
    adata = ad.AnnData(
        X=inputs["gene_expression"],
        obs=pd.DataFrame(
            {"when": pd.to_datetime(["2026-01-01"] * N_CELLS), "kept": np.arange(N_CELLS)},
            index=[f"c{i}" for i in range(N_CELLS)],
        ),
        var=pd.DataFrame(index=[f"g{i}" for i in range(N_GENES)]),
        obsm={
            "X_umap": inputs["embeddings"]["X_umap"],
            # Coordinates stacked from column vectors: an axis of one entry after the two columns.
            "X_tsne": np.asarray(inputs["embeddings"]["X_umap"])[:, :, None],
            "table": pd.DataFrame({"a": ["x"] * N_CELLS}, index=[f"c{i}" for i in range(N_CELLS)]),
            "subsamples": without_a_whole_row,
            "subsamples_table": pd.DataFrame(without_a_whole_row, index=[f"c{i}" for i in range(N_CELLS)], columns=["s1", "s2"]),
        },
        layers={"counts": inputs["gene_expression"]},
        obsp={"distances": sparse.csr_matrix((N_CELLS, N_CELLS))},
    )
    adata.raw = adata.copy()
    path = prepare(tmp_path / "o.zarr", format="zarr", data=adata, dataset_id="o", dataset_name="O")
    assert noted(caplog) == {
        ("no-encoding", ("obs['when']",)),
        ("not-coordinates", ("obsm['table']",)),
        ("not-coordinates", ("obsm['subsamples']",)),
        ("not-coordinates", ("obsm['subsamples_table']",)),
        ("one-matrix", ("layers['counts']",)),
        ("one-matrix", ("raw",)),
        ("one-graph", ("obsp['distances']",)),
    }
    for key in ("subsamples", "subsamples_table"):
        assert f"obsm['{key}'] has no cell with a value in every column" in caplog.text
    written = ad.read_zarr(path)
    assert "when" not in written.obs and "kept" in written.obs
    np.testing.assert_array_equal(written.obsm["X_tsne"], written.obsm["X_umap"])
    # An explicit obs= replaces data's: nothing is said of data's columns, and its date is refused.
    caplog.clear()
    with refused("argument-column-type"):
        prepare(tmp_path / "e.zarr", format="zarr", data=adata, obs=adata.obs, dataset_id="o", dataset_name="O")
    assert not [note for note in notes_logged(caplog) if note.component == "obs"]


def test_the_positional_rule_holds_the_shared_cases() -> None:
    """A frame's column names say only each column's place, or are a table's:
    the cases the web app's R-object reader and cellucid-r run."""
    cases = json.loads((Path(__file__).parent / "fixtures" / "reduced_dim_names.json").read_text(encoding="utf-8"))["positional"]
    assert cases
    for case in cases:
        assert positional_column_names(case["columns"]) is case["positional"], case["columns"]


@pytest.mark.core
@pytest.mark.parametrize(("name", "output_format", "zarr_format"), OUTPUTS)
def test_an_embedding_with_a_tables_column_names_is_written_as_a_table(
    tmp_path: Path, name: str, output_format: str, zarr_format: int | None
) -> None:
    """Palantir's fate table, given as a data frame of numbers whose columns
    are named (not only by their place), is written as anndata keeps a data
    frame in obsm: its columns float32 by name, indexed by the cells, each a
    field of the cells. A frame whose names say only each column's place
    (``DC0, DC1``) is an embedding like an array."""
    index = _inputs()["obs"].index
    fates = pd.DataFrame({"Alpha": np.linspace(0, 1, N_CELLS), "Beta cells": np.linspace(1, 0, N_CELLS)}, index=index)
    components = pd.DataFrame({"DC0": np.ones(N_CELLS), "DC1": np.arange(N_CELLS, dtype=np.float64)}, index=index)
    embeddings = {**_inputs()["embeddings"], "palantir_fate_probabilities": fates, "X_diffmap": components}
    path = _write(tmp_path, name, output_format, zarr_format, embeddings=embeddings)
    read = _read(path)
    table = read.obsm["palantir_fate_probabilities"]
    assert isinstance(table, pd.DataFrame) and table.index.equals(read.obs_names)
    assert table.columns.tolist() == ["Alpha", "Beta cells"] and table.dtypes.tolist() == [np.float32, np.float32]
    assert table.to_numpy().tolist() == fates.to_numpy(dtype=np.float32).tolist()
    assert isinstance(read.obsm["X_diffmap"], np.ndarray) and read.obsm["X_diffmap"].shape == (N_CELLS, 2)
    # As stored, the table's rows are the store's: indexed by its cells in priority order.
    stored = _stored(path)
    assert stored.obsm["palantir_fate_probabilities"].index.equals(stored.obs_names)
    # It is never what the file opens on nor its latent space.
    with refused("argument-latent-key"):
        _write(tmp_path, f"latent-{name}", output_format, zarr_format, embeddings=embeddings, latent_key="palantir_fate_probabilities")
    with refused("argument-matrix-shape"):
        _write(tmp_path, f"default-{name}", output_format, zarr_format, embeddings=embeddings,
               embedding_defaults={"2d": "palantir_fate_probabilities"})
    # A table's column names are elements of the store: one it cannot hold is refused.
    with refused("argument-key-case"):
        _write(tmp_path, f"case-{name}", output_format, zarr_format,
               embeddings={"fates": pd.DataFrame({"Beta": np.zeros(N_CELLS), "beta": np.zeros(N_CELLS)}, index=index)})


def test_an_objects_table_of_numbers_is_written_and_its_vector_fields_are_arrays(tmp_path: Path) -> None:
    """``data=``: an obsm data frame of numbers (a fate table an apply wrote)
    is written as a table, so the viewer names its columns; a table of text
    is not, and says so."""
    inputs = _inputs()
    index = inputs["obs"].index
    adata = ad.AnnData(X=inputs["gene_expression"], obs=pd.DataFrame(index=index), var=pd.DataFrame(index=[f"g{i}" for i in range(N_GENES)]))
    adata.obsm["X_umap"] = inputs["embeddings"]["X_umap"]
    adata.obsm["palantir_fate_probabilities"] = pd.DataFrame({"Alpha": np.linspace(0, 1, N_CELLS), "Beta": np.linspace(1, 0, N_CELLS)}, index=index)
    path = prepare(tmp_path / "o.zarr", format="zarr", data=adata, dataset_id="o", dataset_name="O")
    written = _read(path)
    assert written.obsm["palantir_fate_probabilities"].columns.tolist() == ["Alpha", "Beta"]
    assert written.obsm["palantir_fate_probabilities"]["Beta"].tolist() == np.linspace(1, 0, N_CELLS).astype(np.float32).tolist()


def test_a_computed_table_of_numbered_columns_keeps_their_names(tmp_path: Path) -> None:
    """The fates of clusters 1 and 2, which the object's record of computed
    results says are a table: written as the table it is. As an array its
    columns are counted from 0, so the field ``[1]`` of the fate of cluster 1
    would be that of cluster 2. A frame no record speaks of is judged by its
    names alone."""
    inputs = _inputs()
    index = inputs["obs"].index
    adata = ad.AnnData(X=inputs["gene_expression"], obs=pd.DataFrame(index=index), var=pd.DataFrame(index=[f"g{i}" for i in range(N_GENES)]))
    adata.obsm["X_umap"] = inputs["embeddings"]["X_umap"]
    numbered = pd.DataFrame({"1": np.full(N_CELLS, 0.25), "2": np.full(N_CELLS, 0.75)}, index=index)
    adata.obsm["palantir_fate_probabilities"] = numbered
    adata.obsm["X_other"] = numbered
    fates = ["obsm/palantir_fate_probabilities"]
    result = {"id": "a" * 64, "code": "palantir:0123456789abcdef", "method": "palantir", "recipe": {}, "keys": fates, "tables": fates, "follows": []}
    adata.uns["cellucid"] = {"computed": json.dumps([result])}
    obsm = _read(prepare(tmp_path / "o.zarr", format="zarr", data=adata, dataset_id="o", dataset_name="O")).obsm
    table = obsm["palantir_fate_probabilities"]
    assert isinstance(table, pd.DataFrame) and table.columns.tolist() == ["1", "2"]
    assert isinstance(obsm["X_other"], np.ndarray)


def test_the_names_uns_keeps_for_an_arrays_columns_are_written_with_the_array(tmp_path: Path) -> None:
    """totalVI's proteins: a plain array, its columns' names in
    ``uns['protein_names']``. Both are written, so the viewer names the columns;
    a list that no longer fits the array (one given in its place) is not."""
    inputs = _inputs()
    adata = ad.AnnData(X=inputs["gene_expression"], obs=pd.DataFrame(index=inputs["obs"].index), var=pd.DataFrame(index=[f"g{i}" for i in range(N_GENES)]))
    adata.obsm["X_umap"] = inputs["embeddings"]["X_umap"]
    adata.obsm["protein_expression"] = np.arange(N_CELLS * 3, dtype=np.int64).reshape(N_CELLS, 3)
    adata.uns["protein_names"] = ["CD3", "CD4", "CD19"]
    adata.uns["X_umap_columns"] = ["only one"]
    written = _read(prepare(tmp_path / "o.zarr", format="zarr", data=adata, dataset_id="o", dataset_name="O"))
    assert written.uns["protein_names"].tolist() == ["CD3", "CD4", "CD19"]
    assert written.obsm["protein_expression"].shape == (N_CELLS, 3)
    assert "X_umap_columns" not in written.uns
    replaced = {"X_umap": adata.obsm["X_umap"], "protein_expression": adata.obsm["protein_expression"][:, :2]}
    other = _read(prepare(tmp_path / "r.zarr", format="zarr", data=adata, embeddings=replaced, dataset_id="r", dataset_name="R"))
    assert "protein_names" not in other.uns


@pytest.mark.parametrize("format", ["zarr", "zarr.zip"])
def test_what_a_killed_writer_left_is_removed_by_the_next_one(tmp_path: Path, format: str) -> None:
    """A ``prepare()`` killed before it finished, or a ``cellucid_prepare()``
    (the names are the same), leaves its staging beside the target
    (``.<name>.<computer>.<namespace>.<pid>.partial``); the next one removes
    it, and the store a killed writer had moved aside (``.replaced``) when the
    target is there again -- never what a running writer keeps, nor one of
    another computer (a cluster's nodes write to one folder) or of another
    process-id namespace of this one (a container), whose process ids say
    nothing here."""
    from cellucid._owners import _namespace

    host = socket.gethostname()
    here = f"{host}.{_namespace()}"
    target = tmp_path / f"out.{format}"
    dead = f"{here}.999999999"
    # Namespace "1" stands in for a container's: the kernel numbers none so.
    owners = (f"{here}.{os.getppid()}", f"another-{host}.{_namespace()}.999999999", f"{host}.1.999999999", f"{host}.999999999")
    kept = [f".{target.name}.{owner}.partial" for owner in owners]
    for name in (f".{target.name}.{dead}.partial", *kept, f".{target.name}.notes"):
        (tmp_path / name).mkdir()
    prepare(target, format=format, **_inputs())
    assert {path.name for path in tmp_path.iterdir()} == {target.name, f".{target.name}.notes", *kept}
    (tmp_path / f".{target.name}.{dead}.replaced").mkdir()
    prepare(target, format=format, force=True, **_inputs())
    assert not (tmp_path / f".{target.name}.{dead}.replaced").exists()


@pytest.mark.parametrize("format", ["h5ad", "zarr", "zarr.zip"])
def test_a_writer_killed_as_it_replaces_a_store_loses_none(tmp_path: Path, format: str) -> None:
    """Killed before each move of the replacement in turn: the old store is at
    the target, or (a folder, which is moved aside before the new one can take
    its place) put back there by the next writer before it starts, so that a
    writer that fails leaves it too."""
    target = tmp_path / f"out.{format}"
    prepare(target, format=format, **_inputs())
    content = {path.name: path.read_bytes() for path in [target, *target.rglob("*")] if path.is_file()}

    def held() -> dict[str, bytes]:
        return {path.name: path.read_bytes() for path in [target, *target.rglob("*")] if path.is_file()}

    moves = 2 if format == "zarr" else 1
    for move in range(1, moves + 1):
        killed = subprocess.run(
            [sys.executable, "-c", (
                "import os, sys\n"
                "import numpy as np, pandas as pd\n"
                "from cellucid import prepare\n"
                "replace, moves = os.replace, []\n"
                "def end_at_move(source, destination):\n"
                "    if os.path.dirname(destination) == os.path.dirname(sys.argv[1]):\n"
                "        moves.append(destination)\n"
                "        if len(moves) == int(sys.argv[3]): os._exit(9)\n"
                "    replace(source, destination)\n"
                "os.replace = end_at_move\n"
                "x = np.ones((6, 2), dtype=np.float32)\n"
                "prepare(sys.argv[1], format=sys.argv[2], dataset_id='d', dataset_name='D', gene_expression=x,\n"
                "        var=pd.DataFrame(index=['a', 'b']), embeddings={'X_umap': x}, force=True)\n"
            ), str(target), format, str(move)],
            capture_output=True, text=True, check=False,
        )
        assert killed.returncode == 9, killed.stderr
        assert held() == (content if move == 1 else {})
        with pytest.raises(OSError) as failed, pytest.MonkeyPatch.context() as patch:
            patch.setattr(_store._Writer, "write", lambda self, elements: (_ for _ in ()).throw(OSError(errno.ENOSPC, "full")))
            prepare(target, format=format, force=True, **_inputs())
        assert failed.value.errno == errno.ENOSPC
        assert held() == content
        assert [path.name for path in tmp_path.iterdir()] == [target.name]


@pytest.mark.parametrize(
    ("format", "namespace"), [("h5ad", None), ("zarr", None), ("zarr.zip", None), ("zarr", "1"), ("zarr.zip", "1")]
)
def test_nothing_of_a_writer_killed_as_it_finishes_stays_after_the_next_one(
    tmp_path: Path, format: str, namespace: str | None
) -> None:
    """The writer's process ends once everything it keeps beside the target is
    written (a ``.zarr.zip`` and the store it is packed from), before any of it
    is removed or moved into place: the next ``prepare()`` leaves the target
    alone in the folder. A writer of another process-id namespace of this
    computer (a container, ``namespace`` standing in for its number) numbers
    its processes on its own: what it left is not judged here, and stays."""
    from cellucid._owners import _namespace

    target = tmp_path / f"out.{format}"
    killed = subprocess.run(
        [sys.executable, "-c", (
            "import os, sys\n"
            "import numpy as np, pandas as pd\n"
            "from cellucid import _owners, prepare\n"
            "if sys.argv[3]: _owners._namespace = lambda: sys.argv[3]\n"
            "from cellucid.prepare_data import _store\n"
            "remove, replace = _store._remove, os.replace\n"
            "def end_at_removal(path):\n"
            "    if path.exists(): os._exit(9)\n"
            "    remove(path)\n"
            "def end_at_move(source, destination):\n"
            "    if str(destination) == sys.argv[1]: os._exit(9)\n"
            "    replace(source, destination)\n"
            "_store._remove, os.replace = end_at_removal, end_at_move\n"
            "x = np.ones((6, 2), dtype=np.float32)\n"
            "prepare(sys.argv[1], format=sys.argv[2], dataset_id='d', dataset_name='D', gene_expression=x,\n"
            "        var=pd.DataFrame(index=['a', 'b']), embeddings={'X_umap': x})\n"
        ), str(target), format, namespace or ""],
        capture_output=True, text=True, check=False,
    )
    assert killed.returncode == 9, killed.stderr
    left = [path.name for path in tmp_path.iterdir()]
    prepare(target, format=format, **_inputs())
    assert sorted(path.name for path in tmp_path.iterdir()) == sorted([target.name, *(left if namespace else [])])
    # It was one staging folder, named as cellucid-r names its own.
    machine = re.escape(f"{socket.gethostname()}.{namespace or _namespace()}")
    assert len(left) == 1 and re.fullmatch(rf"\.{re.escape(target.name)}\.{machine}\.[0-9]+\.partial", left[0])


def test_cellucid_r_names_the_staging_of_a_store_as_prepare_does() -> None:
    """Each package removes what a killed writer of the other left, which takes one name for both."""
    from cellucid._owners import owner_tag
    from cellucid.prepare_data._store import _beside

    [prefix] = evaluated_by_r("cellucid:::.staging_prefix(list(path = file.path(tempdir(), 's.zarr')))")
    assert _beside(Path("s.zarr"), owner_tag(), "partial").name.startswith(prefix)


def _scanpy_processed(n_cells: int = 30, n_genes: int = 12, kept: int = 8, *, scaled: bool = True) -> ad.AnnData:
    """An AnnData as Scanpy leaves it: ``adata.raw = adata`` after log1p over
    every gene, then ``X`` cut to the highly variable genes and scaled."""
    rng = np.random.default_rng(7)
    counts = rng.poisson(2.0, size=(n_cells, n_genes)).astype(np.float32)
    logged = np.log1p(counts)
    adata = ad.AnnData(
        X=logged,
        obs=pd.DataFrame(index=[f"c{i}" for i in range(n_cells)]),
        var=pd.DataFrame({"symbol": [f"S{i}" for i in range(n_genes)]}, index=[f"g{i}" for i in range(n_genes)]),
    )
    adata.layers["counts"] = counts
    adata.raw = adata
    adata = adata[:, :kept].copy()
    adata.var["highly_variable"] = True
    if scaled:
        x = adata.X
        adata.X = ((x - x.mean(axis=0)) / (x.std(axis=0) + 1e-6)).astype(np.float32)
    adata.obsm["X_umap"] = rng.normal(size=(n_cells, 2)).astype(np.float32)
    return adata


def _written_genes(path: Path) -> tuple[list[str], np.ndarray]:
    written = restore_original_order(ad.read_zarr(path))
    x = written.X.toarray() if sparse.issparse(written.X) else np.asarray(written.X)
    return list(written.var_names), x


def test_data_writes_the_matrix_the_viewer_opens_a_scanpy_object_with(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    """A Scanpy object's genes are read from ``raw`` when it holds more genes
    than ``X`` or ``X`` is scaled (``default_expression``, the web app's
    ``defaultExpression``): ``prepare(data=)`` writes that matrix, so the file
    opens on the values and genes the object itself opens on."""
    adata = _scanpy_processed()
    path = prepare(tmp_path / "s.zarr", format="zarr", data=adata, dataset_id="s", dataset_name="S")
    assert ("matrix-chosen", ("raw",)) in noted(caplog)
    names, x = _written_genes(path)
    assert names == list(adata.raw.var_names)
    np.testing.assert_allclose(x, adata.raw.X, rtol=1e-6)
    assert "symbol" in ad.read_zarr(path).var and "highly_variable" not in ad.read_zarr(path).var
    # The advice the note gives writes X instead.
    path = prepare(tmp_path / "x.zarr", format="zarr", data=adata, dataset_id="s", dataset_name="S",
                   gene_expression=adata.X, var=adata.var)
    names, x = _written_genes(path)
    assert names == list(adata.var_names) and float(x.min()) < 0
    # An explicit matrix of X's genes (a layer) goes with X's var, never raw's.
    adata.layers["log1p"] = np.log1p(np.abs(adata.X))
    path = prepare(tmp_path / "l.zarr", format="zarr", data=adata, dataset_id="s", dataset_name="S",
                   gene_expression=adata.layers["log1p"])
    assert _written_genes(path)[0] == list(adata.var_names)


def test_data_reads_raw_over_a_scaled_x_of_the_same_genes(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    adata = _scanpy_processed(kept=12)
    path = prepare(tmp_path / "s.zarr", format="zarr", data=adata, dataset_id="s", dataset_name="S")
    assert ("matrix-chosen", ("raw",)) in noted(caplog)
    np.testing.assert_allclose(_written_genes(path)[1], adata.raw.X, rtol=1e-6)
    # Neither more genes nor scaled: X, and the note's advice for raw works.
    adata = _scanpy_processed(kept=12, scaled=False)
    caplog.clear()
    path = prepare(tmp_path / "x.zarr", format="zarr", data=adata, dataset_id="s", dataset_name="S")
    assert ("one-matrix", ("raw",)) in noted(caplog)
    np.testing.assert_allclose(_written_genes(path)[1], adata.X, rtol=1e-6)
    path = prepare(tmp_path / "r.zarr", format="zarr", data=adata, dataset_id="s", dataset_name="S",
                   gene_expression=adata.raw.X, var=adata.raw.var)
    np.testing.assert_allclose(_written_genes(path)[1], adata.raw.X, rtol=1e-6)


def test_data_without_x_writes_raw_else_the_layer_the_viewer_opens(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    adata = _scanpy_processed(kept=12, scaled=False)
    adata.X = None
    path = prepare(tmp_path / "r.zarr", format="zarr", data=adata, dataset_id="s", dataset_name="S")
    assert ("matrix-chosen", ("raw",)) in noted(caplog)
    np.testing.assert_allclose(_written_genes(path)[1], adata.raw.X, rtol=1e-6)
    del adata.raw
    adata.layers["lognorm"] = np.log1p(adata.layers["counts"])
    caplog.clear()
    path = prepare(tmp_path / "l.zarr", format="zarr", data=adata, dataset_id="s", dataset_name="S")
    assert {("matrix-chosen", ("layers['lognorm']",)), ("one-matrix", ("layers['counts']",))} <= noted(caplog)
    np.testing.assert_allclose(_written_genes(path)[1], adata.layers["lognorm"], rtol=1e-6)


def test_descriptive_text_is_written_trimmed_and_identifiers_stay_strict(tmp_path: Path) -> None:
    """A space typed at either end of a name, description, citation
    text or source name is removed (the web app reads such text trimmed,
    cellucid-r writes it so); an id with one is still refused."""
    path = prepare(
        tmp_path / "t.zarr", format="zarr", **{**_inputs(), "dataset_name": " PBMC 3k\u00a0",
        "dataset_description": "One paragraph. \n", "citation_text": "\ufeffSmith J. A study. 2024. ",
        "citation_url": "https://doi.org/10.1/x", "source_name": "GEO\t", "source_url": "https://example.org/"},
    )
    record = _read(path).uns["cellucid"]
    assert (record["name"], record["description"]) == ("PBMC 3k", "One paragraph.")
    assert record["citation"]["text"] == "Smith J. A study. 2024." and record["source"]["name"] == "GEO"
    with refused("argument-identifier"):
        prepare(tmp_path / "u.zarr", format="zarr", **{**_inputs(), "dataset_id": "pbmc "})
