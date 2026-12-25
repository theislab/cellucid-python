"""The AnnData server's public signatures and its single-use lifecycle.

A server owns two resources: its socket, and -- for an in-memory AnnData
object -- the store in priority order it serves, with the files that store
lays a cell-major expression matrix out in when the viewer first reads it.
Every way a server ends (a stop, a failed start, a failed serve loop, a
constructor that fails, or Python dropping the object) releases both, and a
stopped server cannot be restarted.
"""

from __future__ import annotations

import gc
import inspect
import socket
from pathlib import Path
from typing import Any
from unittest import mock

import numpy as np
import pandas as pd
import pytest
from _mapped_files import mapped_files
from _refusals import refused
from anndata import AnnData
from scipy import sparse

from cellucid._server_base import public_viewer_url
from cellucid.anndata_server import (
    AnnDataServer,
    CellucidThreadingHTTPServer,
    ServerBindError,
    serve_anndata,
)
from cellucid.jupyter import AnnDataViewer, Widget, show_anndata


def _adata() -> AnnData:
    return AnnData(
        X=sparse.csr_matrix(np.array([[1.0], [2.0]], dtype=np.float32)),
        obs=pd.DataFrame(index=pd.Index(["cell-1", "cell-2"], dtype=object)),
        var=pd.DataFrame(index=pd.Index(["gene-1"], dtype=object)),
        obsm={"X_umap_2d": np.array([[0.0, 0.0], [1.0, 1.0]], dtype=np.float32)},
    )


def _server(data: object = None, **options: object) -> AnnDataServer:
    return AnnDataServer(
        _adata() if data is None else data,
        host="127.0.0.1",
        port=options.pop("port", 0),
        quiet=True,
        serve_web_ui=options.pop("serve_web_ui", False),
        dataset_name="Lifecycle fixture",
        dataset_id=options.pop("dataset_id", "lifecycle-fixture"),
        **options,
    )


@pytest.fixture(autouse=True)
def bound(monkeypatch: pytest.MonkeyPatch) -> list[CellucidThreadingHTTPServer]:
    """Every HTTP server an AnnData server binds during the test."""
    servers: list[CellucidThreadingHTTPServer] = []
    bind = AnnDataServer._bind

    def kept(server: AnnDataServer) -> CellucidThreadingHTTPServer:
        servers.append(bind(server))
        return servers[-1]

    monkeypatch.setattr(AnnDataServer, "_bind", kept)
    return servers


def _assert_socket_released(bound: list[CellucidThreadingHTTPServer]) -> None:
    # The server's own socket is closed. Its port says nothing of that: once
    # let go, the system gives it to any program that asks for one.
    assert [server.socket.fileno() for server in bound] == [-1]


def _held(server: AnnDataServer) -> Path:
    """The folder the served store laid the object's cell-major ``X`` out in, made by reading it.

    A read of the pointers answers from the layout's counts, which it makes
    first; the worker places the entries in the folder's files beside it, so
    the folder is waited for, not assumed made by the time the read answers."""
    store = server._served.priority
    assert store is not None
    assert store.get("X/indptr/0") is not None
    store.laid_out()
    folder = store._folder.folder
    assert folder is not None and folder.is_dir()
    return folder


def _assert_released(server: AnnDataServer, temporary: Path) -> None:
    # Every mapping let go first: Windows removes no mapped file.
    assert mapped_files(temporary) == []
    assert not temporary.exists()
    assert server._server is None
    assert server.is_running() is False
    with refused("viewer-single-use"):
        server.start_background()


LAUNCH_CHOICES = [
    "latent_key",
    "var_gene_id_column",
    "normalize_embeddings",
    "centroid_min_points",
    "dataset_name",
    "dataset_id",
    "obs_keys",
    "embedding_defaults",
    "knn_key",
    "expression_source",
    "vector_field_default",
    "modality",
]


def test_public_anndata_entry_points_have_complete_closed_signatures() -> None:
    server_parameters = [
        "data",
        "port",
        "host",
        "open_browser",
        "quiet",
        *LAUNCH_CHOICES,
        "serve_web_ui",
        "web_source_url",
        "web_cache_dir",
        "allowed_hosts",
        "cache_bytes",
    ]
    assert list(inspect.signature(AnnDataServer).parameters) == server_parameters
    assert list(inspect.signature(serve_anndata).parameters) == server_parameters
    notebook_tail = ["client_server_url", "web_source_url", "web_cache_dir", "allowed_hosts", "cache_bytes"]
    assert list(inspect.signature(AnnDataViewer).parameters) == [
        "data",
        "port",
        "auto_open",
        *LAUNCH_CHOICES,
        *notebook_tail,
    ]
    # The notebook widget runs no server: the browser loads the app from web_source_url.
    widget_parameters = ["data", "height", *LAUNCH_CHOICES, "web_source_url", "cache_bytes"]
    assert list(inspect.signature(show_anndata).parameters) == widget_parameters
    assert list(inspect.signature(Widget).parameters) == widget_parameters


def test_cache_bytes_bounds_what_a_served_store_keeps_as_cellucid_r_does() -> None:
    from cellucid._served_store import default_cache_bytes, require_cache_bytes

    # None keeps a 64th of the memory this process may use (cellucid-r's
    # .default_cache_bytes() follows the same rule); 0 keeps nothing.
    assert require_cache_bytes(None) == default_cache_bytes()
    assert require_cache_bytes(0) == 0
    assert require_cache_bytes(np.int64(4096)) == 4096
    for budget in (-1, 1.5, True, "1"):
        with refused("argument-cache-bytes"):
            require_cache_bytes(budget)
    for budget in (None, 0, 12_345):
        server = _server(cache_bytes=budget)
        try:
            expected = default_cache_bytes() if budget is None else budget
            assert server.cache_bytes == expected
            store = server._served.priority
            assert store is not None and store._lines._budget == expected
        finally:
            server.stop()
    # A refused budget is refused before anything is served.
    with refused("argument-cache-bytes"):
        _server(cache_bytes=-1)


def test_show_anndata_rejects_identity_before_viewer_setup() -> None:
    with (
        mock.patch(
            "cellucid.jupyter.AnnDataViewer._init_viewer_state",
            side_effect=AssertionError("Notebook viewer setup was entered"),
        ) as viewer_setup,
        refused("argument-identifier"),
    ):
        show_anndata(object(), dataset_name="Declared name", dataset_id="data/set")

    viewer_setup.assert_not_called()


def test_a_file_on_disk_is_read_where_it_is_and_its_decoded_arrays_go_with_the_server(tmp_path: Path) -> None:
    source = tmp_path / "fixture.h5ad"
    _adata().write_h5ad(source)
    server = _server(source)
    store = server._served.priority
    assert store is not None
    # A cell-major X on disk is laid out gene-major by the store's worker, read
    # from the file: an array stored in chunks (anndata's sparse arrays) is
    # decoded once into the scratch folder as its rows are read, an array in
    # one piece read where it lies; the layout is written beside them, and the
    # folder goes with the server.
    store.laid_out()
    assert store.get("X/indptr/0") is not None and store.get("X/data/0") is not None
    folder = store._folder.folder
    assert folder is not None
    assert {path.name.split("-")[0] for path in folder.iterdir()} <= {"source", "X", "layers", "raw"}
    server.stop()
    assert mapped_files(folder) == [] and mapped_files(source) == []
    assert not folder.exists()
    assert source.exists()


def test_an_object_is_served_from_a_store_released_on_stop(bound: list[CellucidThreadingHTTPServer]) -> None:
    server = _server()
    temporary = _held(server)
    server.start_background()
    server.stop()

    _assert_released(server, temporary)
    _assert_socket_released(bound)
    with refused("viewer-not-running"):
        _ = server.url
    with refused("viewer-not-running"):
        _ = server.viewer_url


def test_stop_before_start_consumes_the_server_and_its_file() -> None:
    server = _server()
    temporary = _held(server)
    server.stop()
    _assert_released(server, temporary)


def test_a_server_python_drops_without_a_stop_removes_its_file() -> None:
    server = _server()
    temporary = _held(server)
    del server
    gc.collect()
    assert mapped_files(temporary) == []
    assert not temporary.exists()


def test_a_constructor_that_fails_releases_the_store_it_made() -> None:
    from cellucid._served_store import PriorityStore

    made: list[PriorityStore] = []
    folders: list[Path] = []
    real_of_anndata = PriorityStore.of_anndata

    def tracking(adata: AnnData, **options: Any) -> PriorityStore:
        store = real_of_anndata(adata, **options)
        made.append(store)
        store.laid_out()
        assert store.get("X/indptr/0") is not None
        assert store._folder.folder is not None
        folders.append(store._folder.folder)
        return store

    with (
        mock.patch.object(PriorityStore, "of_anndata", tracking),
        refused("argument-graph-unknown"),
    ):
        _server(knn_key="connectivities")
    assert len(made) == 1
    assert mapped_files(folders[0]) == []
    assert not folders[0].exists()
    assert not made[0]._finalizer.alive


def test_bind_failure_releases_the_file_and_consumes_the_server() -> None:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as occupied:
        occupied.bind(("127.0.0.1", 0))
        occupied.listen(1)
        server = _server(port=occupied.getsockname()[1])
        temporary = _held(server)
        with pytest.raises(OSError):
            server.start_background()
    _assert_released(server, temporary)


def test_web_cache_failure_preserves_its_error_and_releases_the_file(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    server = _server(serve_web_ui=True)
    temporary = _held(server)
    original = RuntimeError("exact cache failure")

    def fail_cache(**kwargs: object) -> None:
        raise original

    monkeypatch.setattr("cellucid.web_cache.ensure_web_ui_cached", fail_cache)
    with pytest.raises(RuntimeError) as raised:
        server.start_background()

    assert raised.value is original
    _assert_released(server, temporary)


def test_thread_start_failure_rolls_back_the_socket_and_the_file(
    monkeypatch: pytest.MonkeyPatch,
    bound: list[CellucidThreadingHTTPServer],
) -> None:
    server = _server()
    temporary = _held(server)
    original = RuntimeError("exact thread start failure")

    def fail_start(_thread: object) -> None:
        raise original

    monkeypatch.setattr("cellucid.anndata_server.threading.Thread.start", fail_start)
    with pytest.raises(RuntimeError) as raised:
        server.start_background()

    assert raised.value is original
    _assert_released(server, temporary)
    _assert_socket_released(bound)


@pytest.mark.parametrize("browser", ["false", "raises"])
def test_a_browser_that_does_not_open_is_a_transactional_start_failure(
    browser: str,
    monkeypatch: pytest.MonkeyPatch,
    bound: list[CellucidThreadingHTTPServer],
) -> None:
    server = _server(open_browser=True)
    # As serve_anndata() and cellucid serve: the address carries a token.
    server.viewer_channel = True
    temporary = _held(server)
    original = RuntimeError("exact browser failure")
    opened: list[str] = []

    def open_browser(url: str) -> bool:
        opened.append(url)
        if browser == "raises":
            raise original
        return False

    monkeypatch.setattr("cellucid.anndata_server.webbrowser.open", open_browser)
    with pytest.raises(RuntimeError) as raised:
        server.start_background()
    # The error is logged and pasted: it names the address without the
    # token the browser was handed.
    assert "&viewerToken=" in opened[0]
    assert "viewerToken" not in str(raised.value)
    if browser == "raises":
        assert raised.value is original
    else:
        assert getattr(raised.value, "code", None) == "viewer-browser"
        assert str(raised.value) == (
            f"Could not open the browser for {public_viewer_url(opened[0])}. Serve with "
            "--no-browser (open_browser=False) and open the Viewer URL it prints."
        )

    _assert_released(server, temporary)
    _assert_socket_released(bound)


def test_background_serve_failure_is_retained_for_wait_and_releases_resources(
    monkeypatch: pytest.MonkeyPatch,
    bound: list[CellucidThreadingHTTPServer],
) -> None:
    server = _server()
    temporary = _held(server)
    original = RuntimeError("exact serve failure")

    def fail_serve(_server: object) -> None:
        raise original

    monkeypatch.setattr(
        "cellucid.anndata_server.CellucidThreadingHTTPServer.serve_forever",
        fail_serve,
    )
    server.start_background()
    with pytest.raises(RuntimeError) as raised:
        server.wait()

    assert raised.value is original
    assert mapped_files(temporary) == []
    assert not temporary.exists()
    assert server._server is None
    assert server.is_running() is False
    _assert_socket_released(bound)


def test_stopping_closes_every_kept_alive_connection() -> None:
    """A browser's kept connection must not outlive the server that answered it.

    Closing only the listening socket would leave each kept connection
    answered by its handler thread: a server started next on the same port
    would have the page read the stopped server's dataset documents over
    those connections.
    """
    import http.client
    import json

    first = _server(dataset_id="first-dataset")
    first.start_background()
    port = first.port
    kept = http.client.HTTPConnection("127.0.0.1", port, timeout=10)
    kept.request("GET", "/_cellucid/datasets")
    assert json.loads(kept.getresponse().read())["datasets"][0]["id"] == "first-dataset"
    first.stop()

    second = _server(port=port, dataset_id="second-dataset")
    second.start_background()
    try:
        try:
            kept.request("GET", "/_cellucid/datasets")
            answered = json.loads(kept.getresponse().read())["datasets"][0]["id"]
        except (ConnectionError, http.client.HTTPException):
            answered = None
        assert answered != "first-dataset"
    finally:
        kept.close()
        second.stop()


def test_a_notebook_viewer_takes_the_next_free_port_when_its_own_is_taken(monkeypatch: pytest.MonkeyPatch) -> None:
    """As cellucid-r's cellucid_view(): 8765 (Google sign-in's port), else the next free one that browsers open."""
    from cellucid import anndata_server

    holder = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    holder.bind(("127.0.0.1", 0))
    holder.listen(1)
    taken = holder.getsockname()[1]
    try:
        refused = _server(port=taken)
        with pytest.raises(OSError):
            refused.start_background()
        walking = _server(port=taken)
        walking.next_free_port = True
        monkeypatch.setattr(anndata_server, "browsers_refuse", {taken + 1, taken + 2}.__contains__)
        walking.start_background()
        try:
            assert walking.port > taken + 2
        finally:
            walking.stop()
    finally:
        holder.close()
    viewer_port = inspect.signature(AnnDataViewer.__init__).parameters["port"].default
    assert viewer_port is None  # None is 8765 with the walk, a given port is used or refused


@pytest.mark.parametrize("host", ["no-such-host.invalid", "192.0.2.1"])
def test_a_host_that_is_no_address_of_this_machine_is_refused_saying_so(host: str) -> None:
    """An unresolvable name, or an address of another machine (TEST-NET-1),
    is said as such -- not as the resolver's ``gaierror`` or "Can't assign
    requested address" -- in cellucid-r's words."""
    server = AnnDataServer(_adata(), host=host, port=0, quiet=True, serve_web_ui=False,
                           dataset_name="Host fixture", dataset_id="host-fixture")
    with refused("viewer-host", ServerBindError):
        server.start(blocking=False)


def test_an_explicit_port_already_in_use_is_said_as_the_command_line_says_it() -> None:
    """One sentence for the API and ``cellucid serve`` (``bind_refusal``), each
    spelling the setting as its caller gives it."""
    from cellucid.anndata_server import bind_refusal
    from cellucid.cli import _operating_system_message

    holder = socket.socket()
    holder.bind(("127.0.0.1", 0))
    holder.listen()
    port = holder.getsockname()[1]
    try:
        server = AnnDataServer(_adata(), host="127.0.0.1", port=port, quiet=True, serve_web_ui=False,
                               dataset_name="Port fixture", dataset_id="port-fixture")
        with refused("viewer-port-taken", ServerBindError) as caught:
            server.start(blocking=False)
    finally:
        holder.close()
    said = str(caught.value)
    assert said == (
        f"Port {port} is already in use on 127.0.0.1, so Cellucid could not start its server there. Another "
        "program is listening on that port, often an earlier Cellucid that was never stopped. Serve on a "
        "different port with port=9000, or let the operating system pick a free one with port=0 and use the "
        "Viewer URL it prints."
    )
    args = type("Args", (), {"host": "127.0.0.1", "port": port})()
    assert _operating_system_message(caught.value, args) == said.replace("port=", "--port ")
    assert bind_refusal(OSError(5, "other"), "127.0.0.1", port, spelled=lambda name, value: name) is None
