"""What an AnnData server publishes: the store's bytes, and how to read them.

The viewer reads the store itself (``cellucid/assets/js/data/served-anndata.js``
over ``formats/io/byte-source.js`` and ``formats/zarr/stores/http.js``), so the
server's whole data contract is:

- ``/_cellucid/datasets``: the dataset's id and name, its store's route, kind,
  layout and size, and the launch defaults;
- the store's bytes: one exact ``Range`` per request answered ``206`` with
  ``Content-Range``, ``HEAD`` with the length, an ``ETag``, no transfer
  encoding; a Zarr folder key by key, with 404 for an absent key and
  consolidated metadata built when the store has none;
- HTTP/1.1 keep-alive, answered by a thread per connection.

A file in priority order (``prepare()``'s layout) is served as it is, so the
files here are put in priority order first (:func:`_in_priority_order`); an
object, and a file in any other order, are served as a store in priority
order (``test_served_priority_store.py``).
"""

from __future__ import annotations

import errno
import http.client
import json
import os
import shutil
import threading
import zipfile
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pytest
from _refusals import refused
from _web_root import assert_shared_file
from scipy import sparse

from cellucid._anndata_files import (
    AnnDataStore,
    browser_undecodable,
    classify_anndata_path,
    open_hdf5,
    read_anndata_contents,
    read_into_memory,
)
from cellucid._file_versions import open_shared, path_version
from cellucid._served_store import PriorityStore
from cellucid.anndata_server import NO_DATASET, AnnDataServer
from cellucid.prepare_data._priority import ORIGINAL_POSITION_COLUMN, CellPriority, prefix_levels

#: Files in the layouts older anndata releases, h5sparse and SeuratDisk wrote,
#: and their twins in the current layout: byte for byte the web app's
#: ``tests/browser/fixtures/legacy-*`` (their home), which its readers open.
FIXTURES = Path(__file__).parent / "fixtures" / "older_anndata"


def _adata() -> ad.AnnData:
    rng = np.random.default_rng(7)
    adata = ad.AnnData(
        X=sparse.random(12, 5, density=0.4, format="csr", dtype=np.float32, random_state=7),
        obs=pd.DataFrame(
            {
                "cell_type": pd.Categorical(["a", "b", "c"] * 4),
                "score": rng.random(12).astype(np.float32),
            },
            index=pd.Index([f"cell-{i}" for i in range(12)], dtype=object),
        ),
        var=pd.DataFrame(
            {"symbol": [f"S{i}" for i in range(5)]},
            index=pd.Index([f"g{i}" for i in range(5)], dtype=object),
        ),
    )
    adata.obsm["X_umap"] = rng.random((12, 2)).astype(np.float32)
    adata.obsm["X_pca"] = rng.random((12, 6)).astype(np.float32)
    adata.obsm["velocity_umap"] = rng.random((12, 2)).astype(np.float32)
    # Named for X_pca, but narrower than it: no field.
    adata.obsm["drift_pca"] = rng.random((12, 2)).astype(np.float32)
    adata.obsp["connectivities"] = sparse.csr_matrix(np.eye(12, dtype=np.float32))
    adata.layers["counts"] = adata.X.copy()
    adata.raw = adata.copy()
    return adata


def _in_priority_order(adata: ad.AnnData) -> ad.AnnData:
    """``adata`` with its cells in priority order and the records saying so (served as it is)."""
    priority = CellPriority.of(adata.n_obs, 0)
    assert priority is not None
    placed = adata[priority.order].copy()
    placed.obs[ORIGINAL_POSITION_COLUMN] = priority.original.astype(np.uint32)
    placed.uns["cellucid"] = {"priority": priority.record(prefix_levels(adata.n_obs))}
    return placed


@contextmanager
def _serving(data: object, **choices: object) -> Iterator[tuple[AnnDataServer, str, int]]:
    server = AnnDataServer(
        data,
        host="127.0.0.1",
        port=0,
        quiet=True,
        serve_web_ui=False,
        **{"dataset_name": "Store contract", "dataset_id": "store-contract", **choices},
    )
    server.start_background()
    assert server._server is not None
    host, port = server._server.server_address[:2]
    try:
        yield server, host, port
    finally:
        server.stop()


def _request(
    host: str,
    port: int,
    method: str,
    path: str,
    headers: dict[str, str] | None = None,
) -> tuple[int, dict[str, str], bytes]:
    connection = http.client.HTTPConnection(host, port, timeout=10)
    try:
        connection.request(method, path, headers=headers or {})
        response = connection.getresponse()
        return response.status, dict(response.getheaders()), response.read()
    finally:
        connection.close()


def _json(host: str, port: int, path: str) -> dict:
    status, headers, body = _request(host, port, "GET", path)
    assert status == 200
    assert headers["Content-Type"] == "application/json"
    return json.loads(body)


# =============================================================================
# The datasets document
# =============================================================================


@pytest.mark.core
def test_a_server_of_the_page_alone_names_no_dataset_and_none_given_by_mistake_is_refused() -> None:
    with _serving(NO_DATASET, dataset_id=None, dataset_name=None) as (server, host, port):
        assert _json(host, port, "/_cellucid/datasets") == {"datasets": []}
        health, info = _json(host, port, "/_cellucid/health"), _json(host, port, "/_cellucid/info")
        assert [document[key] for document in (health, info) for key in ("format", "n_cells", "n_genes")] == [None] * 6
        assert _request(host, port, "GET", "/_cellucid/anndata/")[0] == 404
        assert server.obs_names is None
    with refused("argument-data-type", ValueError):
        AnnDataServer(None, quiet=True)  # type: ignore[arg-type]


@pytest.mark.core
def test_the_catalog_names_the_dataset_its_store_and_nothing_private(tmp_path: Path) -> None:
    private = tmp_path / "private-name-of-a-local-file.h5ad"
    _adata().write_h5ad(private)
    with _serving(private) as (server, host, port):
        catalog = _json(host, port, "/_cellucid/datasets")
        health = _json(host, port, "/_cellucid/health")
        info = _json(host, port, "/_cellucid/info")
    assert catalog == {
        "datasets": [
            {
                "id": "store-contract",
                "name": "Store contract",
                "anndata": {
                    # Not in priority order: served as a store in priority order.
                    "file": {
                        "url": "_cellucid/anndata/store-contract.zarr/",
                        "kind": "zarr",
                        "layout": "folder",
                        "version": server._served.priority.version,
                    },
                    # Nothing was chosen at launch: the viewer takes the
                    # store's own uns['cellucid'] defaults, else its rules.
                    "defaults": {},
                },
            }
        ]
    }
    assert "private-name" not in json.dumps([catalog, health, info])
    assert str(tmp_path) not in json.dumps([catalog, health, info])
    assert set(health) == {"status", "type", "version", "format", "n_cells", "n_genes"}
    assert (health["type"], health["format"], health["n_cells"], health["n_genes"]) == (
        "anndata",
        "zarr",
        12,
        5,
    )
    assert set(info) == {"version", "type", "format", "host", "port", "n_cells", "n_genes", "runtime"}
    # The program serving the viewer, by a name the shared protocol declares.
    protocol = json.loads(
        (Path(__file__).parent / "fixtures" / "viewer_protocol.json").read_text(encoding="utf-8")
    )
    assert info["runtime"] == "python"
    assert info["runtime"] in protocol["runtimes"]


def test_every_launch_choice_is_checked_and_published_in_the_viewer_vocabulary() -> None:
    with _serving(
        _adata(),
        embedding_defaults={"2d": ("X_pca", [3, 1]), "3d": "X_pca"},
        knn_key="connectivities",
        expression_source="layer:counts",
        var_gene_id_column="symbol",
        latent_key="X_pca",
        vector_field_default="velocity",
        obs_keys=["score", "cell_type"],
        normalize_embeddings=False,
        centroid_min_points=3,
    ) as (_server, host, port):
        defaults = _json(host, port, "/_cellucid/datasets")["datasets"][0]["anndata"]["defaults"]
    assert defaults == {
        "embedding2d": {"key": "X_pca", "columns": [3, 1]},
        "embedding3d": {"key": "X_pca", "columns": [0, 1, 2]},
        "knn": "connectivities",
        "expression": "layers/counts",
        "geneIdColumn": "symbol",
        "latentKey": "X_pca",
        "vectorFieldDefault": "velocity",
        "obsKeys": ["score", "cell_type"],
        "normalizeEmbeddings": False,
        "centroidMinPoints": 3,
    }


@pytest.mark.parametrize(
    ("expression", "published"),
    [("X", "X"), ("raw", "raw/X"), ("layer:counts", "layers/counts")],
)
def test_each_expression_source_has_one_viewer_spelling(expression: str, published: str) -> None:
    with _serving(_adata(), expression_source=expression) as (_server, host, port):
        defaults = _json(host, port, "/_cellucid/datasets")["datasets"][0]["anndata"]["defaults"]
    assert defaults["expression"] == published


@pytest.mark.parametrize(
    ("choices", "code"),
    [
        ({"knn_key": "distances"}, "argument-graph-unknown"),
        ({"embedding_defaults": {"2d": "X_tsne"}}, "argument-embedding-unknown"),
        ({"embedding_defaults": {"3d": "X_umap"}}, "argument-embedding-defaults-columns"),
        ({"embedding_defaults": {"2d": ("X_pca", [0, 0])}}, "argument-embedding-defaults-columns"),
        ({"embedding_defaults": {"2d": ("X_pca", [0, 9])}}, "argument-embedding-defaults-columns"),
        ({"embedding_defaults": {"4d": "X_pca"}}, "argument-embedding-defaults"),
        ({"expression_source": "layer:log1p"}, "argument-expression-unknown"),
        ({"expression_source": "raw.X"}, "argument-expression-source"),
        # The web app's layers/<name> names one group: a "/" in it is refused here,
        # as cellucid-r's .served_expression() and the browser refuse it.
        ({"expression_source": "layer:a/b"}, "argument-expression-source"),
        ({"expression_source": "layer:"}, "argument-expression-source"),
        ({"var_gene_id_column": "gene_symbols"}, "argument-gene-column"),
        ({"latent_key": "X_scVI"}, "argument-embedding-unknown"),
        ({"vector_field_default": "velocity_umap"}, "argument-vector-field-default"),
        ({"vector_field_default": "drift"}, "argument-vector-field-default"),
        ({"obs_keys": ["missing"]}, "argument-obs-key-unknown"),
        ({"obs_keys": ["score", "score"]}, "argument-obs-key-twice"),
        ({"obs_keys": []}, "argument-obs-keys-none"),
        ({"obs_keys": "score"}, "argument-obs-keys"),
        ({"centroid_min_points": 0}, "argument-positive-integer"),
        ({"normalize_embeddings": 1}, "argument-flag"),
    ],
)
def test_a_launch_choice_the_store_cannot_honour_is_refused_before_binding(
    choices: dict[str, object],
    code: str,
) -> None:
    with refused(code):
        AnnDataServer(
            _adata(),
            port=0,
            quiet=True,
            serve_web_ui=False,
            dataset_name="Refused",
            dataset_id="refused",
            **choices,
        )


def test_a_default_vector_field_must_be_drawn_on_an_embedding_shown_at_open() -> None:
    """The web app selects only a field bound to an embedding it shows when the
    store opens: a named slot, the default rule's, or a 1-3 column array that
    is not the latent space. A wide basis, or the latent space, is not shown."""
    adata = _adata()
    rng = np.random.default_rng(11)
    adata.obsm["drift_pca"] = rng.random((12, 6)).astype(np.float32)
    adata.obsm["X_tsne"] = rng.random((12, 2)).astype(np.float32)
    adata.obsm["drift_tsne"] = rng.random((12, 2)).astype(np.float32)

    def defaults(**choices: object) -> dict[str, object]:
        with _serving(adata, **choices) as (_server, host, port):
            catalog = _json(host, port, "/_cellucid/datasets")
        return catalog["datasets"][0]["anndata"]["defaults"]

    # drift is drawn on X_tsne, a narrow array shown beside the default UMAP.
    assert defaults(vector_field_default="drift")["vectorFieldDefault"] == "drift"
    # With X_tsne as the latent space, drift's only shown basis is gone.
    with refused("argument-vector-field-default-undrawn"):
        AnnDataServer(
            adata,
            port=0,
            quiet=True,
            serve_web_ui=False,
            dataset_name="Refused",
            dataset_id="refused",
            latent_key="X_tsne",
            vector_field_default="drift",
        )
    # Showing the wide X_pca draws drift there again.
    shown = defaults(
        latent_key="X_tsne",
        embedding_defaults={"2d": ("X_pca", [0, 1])},
        vector_field_default="drift",
    )
    assert shown["vectorFieldDefault"] == "drift"


@pytest.mark.parametrize("where", ["object", "h5ad", "zarr"])
def test_a_data_frame_of_numbers_named_as_an_embedding_is_a_launch_choice_like_an_array(tmp_path: Path, where: str) -> None:
    """An R data frame of coordinates is stored as a table, and the web app opens on it as on an array
    (``obsmEntries``): what a launch names is held to the same rule."""
    adata = _adata()
    for key in ("X_umap", "velocity_umap"):
        adata.obsm[key] = pd.DataFrame(adata.obsm[key], index=adata.obs_names, columns=[f"{key}_1", f"{key}_2"])
    # Named quantities, and a table that is not all numbers: neither is opened on.
    adata.obsm["fates"] = adata.obsm["X_umap"].copy()
    adata.obsm["X_tsne"] = adata.obsm["X_umap"].assign(cluster=pd.Categorical(["a", "b"] * 6))
    data: object = adata
    if where != "object":
        data = tmp_path / f"frames.{where}"
        (adata.write_h5ad if where == "h5ad" else adata.write_zarr)(data)

    with _serving(
        data, embedding_defaults={"2d": "X_umap"}, vector_field_default="velocity"
    ) as (_server, host, port):
        defaults = _json(host, port, "/_cellucid/datasets")["datasets"][0]["anndata"]["defaults"]
    assert defaults == {"embedding2d": {"key": "X_umap", "columns": [0, 1]}, "vectorFieldDefault": "velocity"}
    for table in ("fates", "X_tsne"):
        with refused("argument-matrix-shape"), _serving(data, embedding_defaults={"2d": table}):
            pass


def test_a_gene_id_column_is_looked_up_on_the_axis_of_the_chosen_matrix() -> None:
    adata = _adata()
    adata.raw = ad.AnnData(
        X=adata.X.copy(),
        var=pd.DataFrame({"raw_symbol": list("abcde"), "score": np.linspace(0, 1, 5)}, index=adata.var_names),
    )
    with refused("argument-gene-column-unusable"):
        AnnDataServer(adata, port=0, quiet=True, serve_web_ui=False, dataset_name="x",
                      dataset_id="x", expression_source="raw", var_gene_id_column="score")
    with refused("argument-gene-column"):
        AnnDataServer(adata, port=0, quiet=True, serve_web_ui=False, dataset_name="x",
                      dataset_id="x", expression_source="raw", var_gene_id_column="symbol")
    with _serving(adata, expression_source="raw", var_gene_id_column="raw_symbol") as (_s, host, port):
        defaults = _json(host, port, "/_cellucid/datasets")["datasets"][0]["anndata"]["defaults"]
    assert defaults["geneIdColumn"] == "raw_symbol"

    # A MuData's is a column of the modality it opens on.
    import mudata

    proteins, genes = _adata(), _adata()
    proteins.var_names = [f"p{i}" for i in range(5)]
    genes.var["score"] = np.linspace(0, 1, 5)
    with refused("argument-gene-column-unusable"):
        AnnDataServer(mudata.MuData({"prot": proteins, "rna": genes}), port=0, quiet=True, serve_web_ui=False,
                      dataset_name="x", dataset_id="x", var_gene_id_column="score")


def _described(adata: ad.AnnData) -> ad.AnnData:
    adata.uns["cellucid"] = {
        "schema": 1,
        "id": "declared-id",
        "name": "Declared name",
        "defaults": {"knn": "connectivities"},
    }
    return adata


@pytest.mark.parametrize("where", ["file", "object"])
def test_a_store_that_names_itself_needs_no_identity_at_launch(tmp_path: Path, where: str) -> None:
    adata = _described(_adata())
    data: object = adata
    if where == "file":
        data = tmp_path / "described.h5ad"
        adata.write_h5ad(data)
    server = AnnDataServer(data, port=0, quiet=True, serve_web_ui=False)
    try:
        assert (server.dataset_id, server.dataset_name) == ("declared-id", "Declared name")
        # Served in priority order: a Zarr store named by the declared id.
        assert server.file_route == "_cellucid/anndata/declared-id.zarr/"
        # What the store declares is read by the viewer; launch options override it.
        assert server.defaults == {}
    finally:
        server.stop()
    named = AnnDataServer(data, port=0, quiet=True, serve_web_ui=False,
                          dataset_id="given-id", dataset_name="Given name", knn_key="connectivities")
    try:
        assert (named.dataset_id, named.dataset_name) == ("given-id", "Given name")
        assert named.defaults == {"knn": "connectivities"}
    finally:
        named.stop()


def test_a_store_without_identity_is_named_as_cellucid_r_names_it(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    source = tmp_path / "anonymous.h5ad"
    _adata().write_h5ad(source)
    # A file: its name, and its name without the extension as its id.
    server = AnnDataServer(source, port=0, serve_web_ui=False)
    try:
        assert (server.dataset_id, server.dataset_name) == ("anonymous", "anonymous.h5ad")
        # The id it was given is said, with how to set it: community annotations go by it.
        assert "anonymous (community annotations go by it; name it with dataset_id=" in capsys.readouterr().out
    finally:
        server.stop()
    # An object: what it is and how many cells, and an id from that.
    adata = _adata()
    server = AnnDataServer(adata, port=0, quiet=True, serve_web_ui=False, dataset_name="Only a name")
    try:
        assert (server.dataset_id, server.dataset_name) == (f"AnnData-{adata.n_obs}-cells", "Only a name")
    finally:
        server.stop()
    adata = _adata()
    adata.uns["cellucid"] = {"schema": 1, "id": "bad/id", "name": "Name"}
    with refused("argument-identifier"):
        AnnDataServer(adata, port=0, quiet=True, serve_web_ui=False)


# =============================================================================
# The bytes of a file
# =============================================================================


@pytest.mark.core
def test_a_file_is_read_with_exact_ranges(tmp_path: Path) -> None:
    source = tmp_path / "x.h5ad"
    _in_priority_order(_adata()).write_h5ad(source)
    data = source.read_bytes()
    size = len(data)
    route = "/_cellucid/anndata/store-contract.h5ad"
    with _serving(source) as (_server, host, port):
        status, headers, body = _request(host, port, "GET", route, {"Range": "bytes=8-23"})
        assert status == 206
        assert body == data[8:24]
        assert headers["Content-Range"] == f"bytes 8-23/{size}"
        assert headers["Content-Length"] == "16"
        assert headers["Accept-Ranges"] == "bytes"
        assert headers["Content-Type"] == "application/octet-stream"
        etag = headers["ETag"]
        assert etag.startswith('"') and etag.endswith('"')
        expose = {name.strip() for name in headers["Access-Control-Expose-Headers"].split(",")}
        assert {"Accept-Ranges", "Content-Length", "Content-Range", "ETag"} <= expose

        # The probe the viewer makes: HEAD for the size, then one byte.
        status, headers, body = _request(host, port, "HEAD", route)
        assert (status, body, headers["Content-Length"], headers["ETag"]) == (200, b"", str(size), etag)
        status, headers, body = _request(host, port, "GET", route, {"Range": "bytes=0-0"})
        assert (status, body, headers["Content-Range"]) == (206, data[:1], f"bytes 0-0/{size}")

        # An open end and a suffix; a range past the end is clipped.
        assert _request(host, port, "GET", route, {"Range": f"bytes={size - 4}-"})[2] == data[-4:]
        assert _request(host, port, "GET", route, {"Range": "bytes=-5"})[2] == data[-5:]
        assert _request(host, port, "GET", route, {"Range": f"bytes=0-{size + 99}"})[2] == data

        # No transfer encoding, even when asked: a range is of the stored bytes.
        status, headers, body = _request(host, port, "GET", route, {"Accept-Encoding": "gzip"})
        assert (status, body) == (200, data)
        assert "Content-Encoding" not in headers

        for refused in (f"bytes={size}-", "bytes=0-1,4-5", "bytes=5-2", "items=0-1", "bytes=-0"):
            status, headers, _ = _request(host, port, "GET", route, {"Range": refused})
            assert status == 416, refused
            assert headers["Content-Range"] == f"bytes */{size}"

        for absent in ("/_cellucid/anndata/x.h5ad", "/_cellucid/anndata/store-contract.h5ad/x",
                       "/store-contract.h5ad", "/_cellucid/anndata/"):
            assert _request(host, port, "GET", absent)[0] == 404, absent


def test_a_served_file_is_held_only_while_its_bytes_are_sent(tmp_path: Path) -> None:
    """A person saves a new version over a served file -- written to another
    file and moved over it, as ``write_h5ad`` to a temporary name does -- or
    removes it. On Windows no file held open can have another moved over it,
    so the server holds a served file only while it sends its bytes: right
    after any answer without a body (``HEAD``, the dataset list) the file is
    replaced, every time (a handle still held then would fail the save).
    While bytes are sent it is opened sharing deletion (``open_shared``): it
    can be removed meanwhile, and the open file keeps reading the version
    it opened."""
    source = tmp_path / "x.h5ad"
    _in_priority_order(_adata()).write_h5ad(source)
    route = "/_cellucid/anndata/store-contract.h5ad"
    with _serving(source) as (_server, host, port):
        for attempt in range(40):
            if attempt % 2:
                _request(host, port, "HEAD", route)
            else:
                _json(host, port, "/_cellucid/datasets")
            replacement = tmp_path / f"saved-{attempt}.h5ad"
            replacement.write_bytes(source.read_bytes())
            os.replace(replacement, source)

    removed = tmp_path / "removed.bin"
    removed.write_bytes(b"its version")
    with open_shared(removed) as held:
        removed.unlink()
        assert held.read() == b"its version"
    assert not removed.exists()
    with pytest.raises(FileNotFoundError):
        open_shared(removed)


def test_a_file_that_changes_on_disk_names_its_new_version(tmp_path: Path) -> None:
    """The dataset list states the validator the file's bytes are answered
    with -- the version the viewer files what it keeps of the file under
    (its byte cache, a kept gene index, a converted store) -- read from the
    file when the list is asked for: grown, rewritten in place with its size
    and modification time kept, or replaced by a copy moved over it, the file
    is a new version."""
    source = tmp_path / "x.h5ad"
    _in_priority_order(_adata()).write_h5ad(source)
    route = "/_cellucid/anndata/store-contract.h5ad"

    def listed() -> dict:
        return _json(host, port, "/_cellucid/datasets")["datasets"][0]["anndata"]["file"]

    with _serving(source) as (_server, host, port):
        first = listed()
        before = _request(host, port, "HEAD", route)[1]["ETag"]
        assert first["etag"] == before == path_version(source)[1]
        assert first["size"] == source.stat().st_size
        assert listed() == first
        with source.open("ab") as file:
            file.write(b"\0")
        after = _request(host, port, "HEAD", route)[1]
        assert after["ETag"] != before
        assert after["Content-Length"] == str(source.stat().st_size)
        assert listed() == {**first, "size": source.stat().st_size, "etag": after["ETag"]}

        # In place, the same size, the modification time put back.
        grown = listed()["etag"]
        status = source.stat()
        with source.open("r+b") as file:
            head = file.read(8)
            file.seek(0)
            file.write(head[::-1])
        os.utime(source, ns=(status.st_atime_ns, status.st_mtime_ns))
        assert source.stat().st_size == status.st_size and source.stat().st_mtime_ns == status.st_mtime_ns
        rewritten = listed()["etag"]
        assert rewritten != grown
        assert _request(host, port, "HEAD", route)[1]["ETag"] == rewritten

        # Replaced by a copy moved over it, its times copied with it.
        copy = tmp_path / "copy.h5ad"
        shutil.copy2(source, copy)
        os.replace(copy, source)
        assert listed()["etag"] not in (grown, rewritten)

        # Gone: not listed as if it were there.
        source.unlink()
        status, _, body = _request(host, port, "GET", "/_cellucid/datasets")
        assert (status, body) == (404, b"x.h5ad is no longer readable")


def test_the_listed_version_is_read_from_the_open_file_as_its_bytes_are(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The validator the dataset list states and the one the file's bytes are
    answered with are read the same way, from the file opened: on Windows a
    path's ``os.stat`` reports the creation time as ``st_ctime`` and an open
    file's ``os.fstat`` the change time (Python 3.12 on), so a tag read from
    the path would name another version than the bytes' tag, and the viewer
    would refuse the file. Here a path's status reports another status-change
    time, as Windows' does."""
    source = tmp_path / "x.h5ad"
    _in_priority_order(_adata()).write_h5ad(source)
    path_status = Path.stat

    def as_windows(self: Path, *args: object, **kwargs: object) -> os.stat_result:
        status = path_status(self, *args, **kwargs)  # type: ignore[arg-type]
        if self.name != source.name:
            return status
        fields = list(status)
        return os.stat_result(fields, {"st_ctime_ns": status.st_ctime_ns - 1, "st_mtime_ns": status.st_mtime_ns,
                                       "st_atime_ns": status.st_atime_ns})

    with _serving(source) as (_server, host, port):
        monkeypatch.setattr(Path, "stat", as_windows)
        assert source.stat().st_ctime_ns != os.stat(source).st_ctime_ns
        listed = _json(host, port, "/_cellucid/datasets")["datasets"][0]["anndata"]["file"]
        route = "/_cellucid/anndata/store-contract.h5ad"
        assert listed["etag"] == _request(host, port, "HEAD", route)[1]["ETag"]
        assert listed["etag"] == _request(host, port, "GET", route, {"Range": "bytes=0-7"})[1]["ETag"]
        assert listed["etag"] == path_version(source)[1]


def test_a_browser_reuses_the_bytes_it_kept_of_an_unchanged_file(tmp_path: Path) -> None:
    """Store bytes are cacheable by validation: a reload revalidates (304) and
    transfers nothing it has; a changed file is never mixed with kept bytes."""
    source = tmp_path / "x.h5ad"
    _in_priority_order(_adata()).write_h5ad(source)
    data = source.read_bytes()
    route = "/_cellucid/anndata/store-contract.h5ad"
    with _serving(source) as (_server, host, port):
        status, headers, _ = _request(host, port, "GET", route, {"Range": "bytes=0-15"})
        etag = headers["ETag"]
        assert headers["Cache-Control"] == "no-cache"
        # Revalidation of kept bytes: nothing is sent again.
        for method in ("GET", "HEAD"):
            status, headers, body = _request(
                host, port, method, route, {"Range": "bytes=0-15", "If-None-Match": etag}
            )
            assert (status, body, headers["ETag"]) == (304, b"", etag)
        assert _request(host, port, "GET", route, {"If-None-Match": '"other", ' + etag})[0] == 304
        # Completing kept bytes of the same version: the range.
        status, _, body = _request(host, port, "GET", route, {"Range": "bytes=16-31", "If-Range": etag})
        assert (status, body) == (206, data[16:32])
        with source.open("ab") as file:
            file.write(b"\0")
        changed = source.read_bytes()
        # The kept version is no longer current: the whole new file, never a range of it.
        status, headers, body = _request(host, port, "GET", route, {"Range": "bytes=16-31", "If-Range": etag})
        assert (status, body) == (200, changed)
        assert headers["ETag"] != etag
        assert _request(host, port, "GET", route, {"If-None-Match": etag})[0] == 200


def test_file_bytes_are_sent_by_the_kernel_without_delaying_small_answers() -> None:
    from cellucid.anndata_server import AnnDataRequestHandler

    assert AnnDataRequestHandler.disable_nagle_algorithm is True
    assert AnnDataRequestHandler.protocol_version == "HTTP/1.1"


def test_connections_are_kept_alive_and_answered_concurrently(tmp_path: Path) -> None:
    source = tmp_path / "x.h5ad"
    _in_priority_order(_adata()).write_h5ad(source)
    data = source.read_bytes()
    route = "/_cellucid/anndata/store-contract.h5ad"
    with _serving(source) as (_server, host, port):
        idle = http.client.HTTPConnection(host, port, timeout=10)
        idle.request("GET", route, headers={"Range": "bytes=0-3"})
        first = idle.getresponse()
        assert first.version == 11
        assert first.read() == data[:4]
        # The same connection serves the next request.
        idle.request("GET", route, headers={"Range": "bytes=4-7"})
        assert idle.getresponse().read() == data[4:8]
        # A kept-alive connection holds nothing up: others are answered at once.
        results: list[bytes] = []
        threads = [
            threading.Thread(
                target=lambda i=i: results.append(
                    _request(host, port, "GET", route, {"Range": f"bytes={i}-{i}"})[2]
                )
            )
            for i in range(8)
        ]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join(timeout=10)
        idle.close()
    assert sorted(results) == sorted(data[i : i + 1] for i in range(8))


# =============================================================================
# Zarr stores
# =============================================================================


def _zarr_folder(tmp_path: Path, *, consolidated: bool) -> Path:
    folder = tmp_path / "local.zarr"
    _in_priority_order(_adata()).write_zarr(folder)
    if not consolidated:
        (folder / ".zmetadata").unlink()
    return folder


@pytest.mark.core
def test_a_zarr_folder_is_read_key_by_key_with_404_for_an_absent_key(tmp_path: Path) -> None:
    folder = _zarr_folder(tmp_path, consolidated=True)
    outside = tmp_path / "secret.txt"
    outside.write_text("not part of the store", encoding="utf-8")
    (folder / "obs" / "escape").symlink_to(outside)
    route = "/_cellucid/anndata/store-contract.zarr"
    with _serving(folder) as (server, host, port):
        catalog = _json(host, port, "/_cellucid/datasets")["datasets"][0]["anndata"]["file"]
        assert catalog == {"url": "_cellucid/anndata/store-contract.zarr/", "kind": "zarr", "layout": "folder"}
        assert server._served.generated_metadata is None
        status, _, body = _request(host, port, "GET", f"{route}/.zmetadata")
        assert (status, body) == (200, (folder / ".zmetadata").read_bytes())
        chunk = next(path for path in (folder / "X" / "data").iterdir() if not path.name.startswith("."))
        key = chunk.relative_to(folder).as_posix()
        status, headers, body = _request(host, port, "GET", f"{route}/{key}", {"Range": "bytes=0-1"})
        assert (status, body, headers["Content-Range"]) == (206, chunk.read_bytes()[:2],
                                                            f"bytes 0-1/{chunk.stat().st_size}")
        for absent in ("X/data/99", "obs/escape", "../secret.txt", "obs/../../secret.txt", "", "obs",
                       "obs//cell_type"):
            assert _request(host, port, "GET", f"{route}/{absent}")[0] == 404, absent
        assert _request(host, port, "GET", route)[0] == 404


@pytest.mark.parametrize("consolidated", [True, False], ids=["its-own-metadata", "metadata-built-in-memory"])
def test_only_a_chunk_of_a_folder_that_is_there_is_answered_absent(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, consolidated: bool
) -> None:
    """A Zarr reader takes a ``404`` as an unwritten chunk, its fill value: a
    chunk the system does not let be read, and any key of a folder that was
    moved, are refused with their reason instead, over HTTP and to a widget."""
    folder = _zarr_folder(tmp_path, consolidated=consolidated)
    route = "_cellucid/anndata/store-contract.zarr"
    key = next(
        path.relative_to(folder).as_posix() for path in (folder / "X" / "data").iterdir() if not path.name.startswith(".")
    )
    with _serving(folder) as (server, host, port):

        def answers(name: str) -> tuple[int, str | None, bytes]:
            status, headers, body = _request(host, port, "GET", f"/{route}/{name}")
            refusal = headers.get("Cellucid-Refusal")
            to_a_widget = server.answer_request("GET", f"{route}/{name}", None)
            assert (to_a_widget[0], to_a_widget[1].get("Cellucid-Refusal"), to_a_widget[2]) == (status, refusal, body)
            head = _request(host, port, "HEAD", f"/{route}/{name}")
            assert (head[0], head[1].get("Cellucid-Refusal")) == (status, refusal)
            return status, refusal, body

        assert answers(key) == (200, None, (folder / key).read_bytes())
        # Absent is no refusal: a reader takes it as the fill value.
        assert answers("X/data/99")[:2] == (404, None)
        assert answers("X/data/" + "9" * 5000)[:2] == (404, None)

        def unreadable(path: object) -> object:
            raise OSError(errno.EIO, "Input/output error", str(path))

        with monkeypatch.context() as patched:
            patched.setattr("cellucid.anndata_server.open_shared", unreadable)
            assert answers(key) == (500, "viewer-file-unreadable", b"0 could not be read: Input/output error")
        with monkeypatch.context() as patched:
            patched.setattr(Path, "resolve", lambda self, strict=False: unreadable(self))
            assert answers(key) == (500, "viewer-file-unreadable", b"0 could not be read: Input/output error")

        folder.rename(tmp_path / "moved.zarr")
        for name in (key, "X/data/99"):
            status, refusal, body = answers(name)
            assert (status, refusal) == (409, "viewer-file-changed"), name
            assert body.startswith(b"local.zarr is gone from disk"), body


def test_a_zarr_v2_folder_without_consolidated_metadata_gets_it_built(tmp_path: Path) -> None:
    folder = _zarr_folder(tmp_path, consolidated=False)
    with _serving(folder) as (_server, host, port):
        status, headers, body = _request(host, port, "GET", "/_cellucid/anndata/store-contract.zarr/.zmetadata")
        assert status == 200
        assert headers["Content-Length"] == str(len(body))
        assert "ETag" in headers
    document = json.loads(body)
    assert document["zarr_consolidated_format"] == 1
    on_disk = {
        path.relative_to(folder).as_posix(): json.loads(path.read_text(encoding="utf-8"))
        for path in folder.rglob("*")
        if path.name in {".zgroup", ".zattrs", ".zarray"}
    }
    assert document["metadata"] == on_disk


def test_a_zarr_v3_folder_without_consolidated_metadata_gets_it_inline(tmp_path: Path) -> None:
    folder = tmp_path / "v3.zarr"
    with ad.settings.override(zarr_write_format=3):
        _in_priority_order(_adata()).write_zarr(folder)
    root = json.loads((folder / "zarr.json").read_text(encoding="utf-8"))
    root.pop("consolidated_metadata", None)
    (folder / "zarr.json").write_text(json.dumps(root), encoding="utf-8")
    with _serving(folder) as (_server, host, port):
        served = json.loads(_request(host, port, "GET", "/_cellucid/anndata/store-contract.zarr/zarr.json")[2])
    nodes = served["consolidated_metadata"]["metadata"]
    assert served["consolidated_metadata"]["kind"] == "inline"
    assert {key: value for key, value in served.items() if key != "consolidated_metadata"} == root
    assert "X/data" in nodes and "obs" in nodes and "" not in nodes
    assert nodes["X/data"] == json.loads((folder / "X" / "data" / "zarr.json").read_text(encoding="utf-8"))


def test_a_zipped_zarr_store_is_one_file(tmp_path: Path) -> None:
    _zarr_folder(tmp_path, consolidated=True)
    archive = tmp_path / "local.zarr.zip"
    shutil.make_archive(str(archive.with_suffix("")), "zip", root_dir=tmp_path, base_dir="local.zarr")
    store = classify_anndata_path(archive)
    assert (store.kind, store.layout, store.zip_root) == ("zarr", "zip", "local.zarr")
    with _serving(archive) as (_server, host, port):
        file = _json(host, port, "/_cellucid/datasets")["datasets"][0]["anndata"]["file"]
        assert file == {"url": "_cellucid/anndata/store-contract.zarr.zip", "kind": "zarr",
                        "layout": "zip", "size": archive.stat().st_size, "etag": path_version(archive)[1]}
        status, _, body = _request(host, port, "GET", "/_cellucid/anndata/store-contract.zarr.zip",
                                   {"Range": "bytes=0-3"})
    assert (status, body) == (206, b"PK\x03\x04")
    assert read_anndata_contents(store).n_obs == 12


def test_a_zip_that_holds_no_zarr_store_is_refused(tmp_path: Path) -> None:
    archive = tmp_path / "notes.zip"
    with zipfile.ZipFile(archive, "w") as file:
        file.writestr("notes.json", "{}")
    with refused("argument-file-archive-store"):
        classify_anndata_path(archive)


def test_a_compressed_copy_is_refused_with_how_to_serve_it(tmp_path: Path) -> None:
    # GEO ships many .h5ad files gzipped: the web app reads such a copy whole,
    # but a served file is read in parts, which a gzip stream has none of.
    import gzip

    copy = tmp_path / "GSE1_cite.h5ad.gz"
    copy.write_bytes(gzip.compress(b"\x89HDF\r\n\x1a\n" + bytes(64)))
    with refused("argument-file-compressed"):
        classify_anndata_path(copy)
    # A format read as one stream names its compressed endings itself.
    rds = tmp_path / "object.rds.gz"
    rds.write_bytes(gzip.compress(gzip.compress(b"X\n")))
    assert classify_anndata_path(rds).kind == "rds"


# =============================================================================
# Objects, and stores the browser cannot decode
# =============================================================================


def test_an_hdf5_filter_the_browser_cannot_undo_is_decoded_on_the_kernel(tmp_path: Path) -> None:
    """A file in priority order with an array the browser cannot decode is
    served through the store in priority order, in the file's own order."""
    source = tmp_path / "scaleoffset.h5ad"
    placed = _in_priority_order(_adata())
    placed.write_h5ad(source)
    with h5py.File(source, "r+") as file:
        values = file["obsm/X_pca"][...]
        attrs = dict(file["obsm/X_pca"].attrs)
        del file["obsm/X_pca"]
        dataset = file["obsm"].create_dataset("X_pca", data=values, scaleoffset=6, chunks=(4, 6))
        dataset.attrs.update(attrs)
    with h5py.File(source, "r") as file:
        values = file["obsm/X_pca"][...]
    store = classify_anndata_path(source)
    assert browser_undecodable(store) == ["obsm/X_pca (scaleoffset)"]
    with _serving(source) as (server, host, port):
        assert server._served.priority is not None
        assert _json(host, port, "/_cellucid/datasets")["datasets"][0]["anndata"]["file"] == {
            "url": "_cellucid/anndata/store-contract.zarr/", "kind": "zarr", "layout": "folder", "version": server._served.priority.version,
        }
        metadata = json.loads(_request(host, port, "GET", "/_cellucid/anndata/store-contract.zarr/obsm/X_pca/.zarray")[2])
        assert (metadata["compressor"], metadata["filters"]) == (None, None)
        chunk = _request(host, port, "GET", "/_cellucid/anndata/store-contract.zarr/obsm/X_pca/0.0")[2]
        rows = metadata["chunks"][0]
        decoded = np.frombuffer(chunk, dtype=metadata["dtype"]).reshape(metadata["chunks"])[: placed.n_obs]
        np.testing.assert_array_equal(decoded, values[:rows])
        # The file's own order and records, as stored.
        positions = _request(host, port, "GET", f"/_cellucid/anndata/store-contract.zarr/obs/{ORIGINAL_POSITION_COLUMN}/0")[2]
        np.testing.assert_array_equal(
            np.frombuffer(positions, dtype=np.uint32)[: placed.n_obs], placed.obs[ORIGINAL_POSITION_COLUMN]
        )
    assert source.exists()


def test_zarr_codecs_the_browser_cannot_decode_are_named(tmp_path: Path) -> None:
    folder = _zarr_folder(tmp_path, consolidated=True)
    zarray = folder / "obsm" / "X_pca" / ".zarray"
    meta = json.loads(zarray.read_text(encoding="utf-8"))
    meta["compressor"] = {"id": "snappy"}
    meta["filters"] = [{"id": "delta", "dtype": "<f4"}]
    zarray.write_text(json.dumps(meta), encoding="utf-8")
    assert browser_undecodable(classify_anndata_path(folder)) == ["obsm/X_pca (snappy, delta)"]
    # bz2 and lzma the browser decodes (formats/zarr/codecs/pipeline.js): no copy for them.
    meta["compressor"] = {"id": "bz2", "level": 1}
    meta["filters"] = None
    zarray.write_text(json.dumps(meta), encoding="utf-8")
    assert browser_undecodable(classify_anndata_path(folder)) == []


def test_a_browser_decodable_store_needs_no_copy(tmp_path: Path) -> None:
    source = tmp_path / "plain.h5ad"
    adata = _adata()
    adata.write_h5ad(source, compression="gzip")
    assert browser_undecodable(classify_anndata_path(source)) == []
    lzf = tmp_path / "lzf.h5ad"
    adata.write_h5ad(lzf, compression="lzf")
    assert browser_undecodable(classify_anndata_path(lzf)) == []
    folder = _zarr_folder(tmp_path, consolidated=True)
    assert browser_undecodable(classify_anndata_path(folder)) == []


@pytest.mark.parametrize("ending", [".h5ad", ".loom"])
@pytest.mark.parametrize("points", ["external link", "external storage", "virtual dataset", "link to a link"])
def test_an_hdf5_file_that_keeps_data_in_another_file_is_refused_before_any_of_it_is_read(points: str, ending: str, tmp_path: Path) -> None:
    """HDF5 follows each by itself, so a downloaded file could bring any file of this computer into the viewer."""
    secret = tmp_path / "secret.txt"
    secret.write_bytes(b"made-up-tok3")
    private = tmp_path / "private.h5"
    with h5py.File(private, "w") as file:
        file["weights"] = np.arange(12.0)
    path = tmp_path / f"downloaded{ending}"
    _adata().write_h5ad(path)
    # The file as it was opens, however its parts are linked within it.
    with h5py.File(path, "r+") as file:
        file["uns/again"] = h5py.SoftLink("/obs/score")
        file["uns/hard"] = file["obs/score"]
        within = h5py.VirtualLayout(shape=(12,), dtype="f4")
        within[:] = h5py.VirtualSource(".", "obs/score", shape=(12,))
        file.create_virtual_dataset("uns/within", within)
    with open_hdf5(path) as file:
        assert file["uns/within"][3] == file["obs/score"][3]
    with h5py.File(path, "r+") as file:
        if points == "external link":
            file["obs/weight"] = h5py.ExternalLink(str(private), "/weights")
        elif points == "external storage":
            file.create_dataset("obs/weight", shape=(12,), dtype="u1", external=[(str(secret), 0, 12)])
        elif points == "virtual dataset":
            layout = h5py.VirtualLayout(shape=(12,), dtype="f8")
            layout[:] = h5py.VirtualSource(str(private), "weights", shape=(12,))
            file.create_virtual_dataset("obs/weight", layout)
        else:
            file["uns/elsewhere"] = h5py.ExternalLink(str(private), "/")
            file["obs/weight"] = h5py.SoftLink("/uns/elsewhere/weights")
    store = AnnDataStore(path=path, kind="h5ad", layout="file")
    for read in (
        lambda: classify_anndata_path(path),
        lambda: AnnDataServer(path, port=0, quiet=True, serve_web_ui=False),
        lambda: read_anndata_contents(store),
        lambda: browser_undecodable(store),
        lambda: read_into_memory(store),
        lambda: PriorityStore.of_file(store),
    ):
        with refused("file-hdf5-outside"):
            read()


def test_hdf5plugin_filters_the_browser_decodes_need_no_copy(tmp_path: Path) -> None:
    """hdf5plugin's Blosc, LZ4, Zstandard and bitshuffle are undone in the
    browser (formats/hdf5/filters.js, the WebAssembly decoders)."""
    hdf5plugin = pytest.importorskip("hdf5plugin")
    # Blosc learns the element size only from its set_local callback. HDF5
    # before 2.1 skips that callback for variable-length data yet still runs
    # the filter, so writing the strings would divide by a zero element size
    # and kill the process on x86-64. Creating a dataset writes no chunk.
    with h5py.File(tmp_path / "set-local.h5", "w") as file:
        strings = file.create_dataset(
            "strings", shape=(1,), dtype=h5py.string_dtype(), chunks=(1,), **hdf5plugin.Blosc()
        )
        element_size = strings.id.get_create_plist().get_filter(0)[2][2]
    assert element_size, (
        f"HDF5 {h5py.version.hdf5_version} skips set_local for strings: "
        "use an h5py linked to HDF5 2.1 or later"
    )
    adata = _adata()
    for name, compression in {
        "blosc": hdf5plugin.Blosc(cname="lz4"),
        "lz4": hdf5plugin.LZ4(),
        "zstd": hdf5plugin.Zstd(),
        "bitshuffle-lz4": hdf5plugin.Bitshuffle(cname="lz4"),
        "bitshuffle-zstd": hdf5plugin.Bitshuffle(cname="zstd"),
        "bitshuffle": hdf5plugin.Bitshuffle(cname="none"),
    }.items():
        source = tmp_path / f"{name}.h5ad"
        adata.write_h5ad(source, compression=compression)
        assert browser_undecodable(classify_anndata_path(source)) == [], name


# =============================================================================
# What a store holds, from metadata alone
# =============================================================================


@pytest.mark.parametrize("name", sorted(path.name for path in FIXTURES.glob("legacy-*")))
def test_the_older_layout_files_are_the_web_apps_byte_for_byte(name: str) -> None:
    assert_shared_file(f"tests/fixtures/older_anndata/{name}", f"tests/browser/fixtures/{name}")


@pytest.mark.parametrize(
    "name",
    ["legacy-0.6.h5ad", "legacy-0.6-compound-obsm.h5ad", "legacy-0.7-csr.h5ad",
     "legacy-0.7-dense.h5ad", "legacy-h5sparse.h5ad", "legacy-0.7.zarr.zip"],
)
def test_older_layouts_are_described_like_their_current_twin(name: str) -> None:
    contents = read_anndata_contents(classify_anndata_path(FIXTURES / name))
    twin = read_anndata_contents(classify_anndata_path(FIXTURES / "legacy-twin-current.h5ad"))
    assert (contents.n_obs, contents.n_vars) == (twin.n_obs, twin.n_vars)
    assert contents.obs_columns == twin.obs_columns
    assert contents.obsm == twin.obsm
    assert contents.has_x
    assert contents.raw_var_columns == twin.raw_var_columns


def test_columns_seuratdisk_leaves_out_of_column_order_are_still_named() -> None:
    contents = read_anndata_contents(classify_anndata_path(FIXTURES / "legacy-seuratdisk.h5ad"))
    with h5py.File(FIXTURES / "legacy-seuratdisk.h5ad", "r") as file:
        listed = set(file["obs"].attrs["column-order"])
    assert listed < contents.obs_columns
    assert "batch" in contents.obs_columns


# =============================================================================
# Diagnostics read the same catalog
# =============================================================================


@pytest.mark.parametrize("layout", ["file", "folder"])
def test_debug_connection_accepts_the_catalog_and_probes_the_store(tmp_path: Path, layout: str) -> None:
    from cellucid.jupyter._viewer import _probe_served_store
    from cellucid.jupyter._wire import _require_debug_dataset_list

    data: object = _adata() if layout == "file" else _zarr_folder(tmp_path, consolidated=True)
    with _serving(data) as (server, host, port):
        catalog = _json(host, port, "/_cellucid/datasets")
        assert _require_debug_dataset_list(catalog) == catalog["datasets"]
        probe = _probe_served_store(f"http://{host}:{port}/{server.file_route}")
    assert "error" not in probe, probe
    assert probe["head"]["accept_ranges"] == "bytes"
    assert probe["range"]["status"] == 206
    assert probe["range"]["content_range"].startswith("bytes 0-0/")
