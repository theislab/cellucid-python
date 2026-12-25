from __future__ import annotations

import socket
import tomllib
from http.server import BaseHTTPRequestHandler
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd
import pytest
from _no_names import NameAsked
from _refusals import refused
from _stand_in_server import StandInServer
from _web_root import assert_shared_file
from anndata import AnnData


def _anndata() -> AnnData:
    return AnnData(
        X=np.array([[1.0], [2.0]], dtype=np.float32),
        obs=pd.DataFrame(
            {"label": pd.Categorical(["A", "B"])},
            index=["cell-1", "cell-2"],
        ),
        var=pd.DataFrame(index=["gene-1"]),
        obsm={
            "X_umap_2d": np.array(
                [[0.0, 0.0], [1.0, 1.0]],
                dtype=np.float32,
            )
        },
    )


def test_http_server_uses_the_platforms_nonsharing_port_policy() -> None:
    from cellucid._server_base import CellucidHTTPServer

    exclusive_address_use = getattr(socket, "SO_EXCLUSIVEADDRUSE", None)
    server = CellucidHTTPServer(
        ("127.0.0.1", 0),
        BaseHTTPRequestHandler,
    )
    try:
        if exclusive_address_use is None:
            assert CellucidHTTPServer.allow_reuse_address is True
            assert server.socket.getsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR) != 0
        else:
            assert CellucidHTTPServer.allow_reuse_address is False
            assert (
                server.socket.getsockopt(socket.SOL_SOCKET, exclusive_address_use) == 1
            )
            assert server.socket.getsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR) == 0
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as contender:
            contender.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
            with pytest.raises(OSError):
                contender.bind(server.server_address)
    finally:
        server.server_close()


@pytest.mark.parametrize("host", ["127.0.0.1", "0.0.0.0"])
def test_a_server_starts_without_asking_for_the_name_of_its_address(host: str) -> None:
    """Where nobody tells it, as on a Mac on a VPN or without a network, the
    question takes half a minute. No server of the suite is told one
    (``_no_names.py``): not this one, nor one of a viewer, of an unseen page or
    of ``cellucid mcp``."""
    from cellucid._server_base import CellucidHTTPServer

    with pytest.raises(NameAsked):
        socket.getfqdn(host)
    server = CellucidHTTPServer((host, 0), BaseHTTPRequestHandler)
    try:
        assert (server.server_name, server.server_port) == server.server_address == (host, server.socket.getsockname()[1])
    finally:
        server.server_close()


def test_a_port_of_the_systems_choice_is_one_that_browsers_open(monkeypatch: pytest.MonkeyPatch) -> None:
    """Windows may be set to give any port from 1025 on, and browsers refuse
    some of those whoever listens there: the page's address would not open."""
    from cellucid import _server_base
    from cellucid._addresses import DEFAULT_PORT

    # The web app's list, which a wheel holds.
    assert_shared_file("src/cellucid/browser_refused_ports.json", "tests/fixtures/browser-refused-ports.json")
    pyproject = tomllib.loads((Path(__file__).parents[1] / "pyproject.toml").read_text(encoding="utf-8"))
    assert "browser_refused_ports.json" in pyproject["tool"]["setuptools"]["package-data"]["cellucid"]
    assert [port for port in (1723, 6000, 10080, DEFAULT_PORT) if _server_base.browsers_refuse(port)] == [1723, 6000, 10080]
    given: list[int] = []

    def the_first_two(port: int) -> bool:
        given.append(port)
        return len(given) <= 2

    monkeypatch.setattr(_server_base, "browsers_refuse", the_first_two)
    server = _server_base.CellucidHTTPServer(("127.0.0.1", 0), BaseHTTPRequestHandler)
    try:
        # Each refused one is held until the end, so none is given twice.
        assert len(set(given)) == len(given) == 3
        assert given[-1] == server.server_port == server.server_address[1] == server.socket.getsockname()[1]
        for port in given[:2]:
            with socket.socket() as again:
                again.bind(("127.0.0.1", port))
    finally:
        server.server_close()


def test_a_refused_port_that_was_asked_for_is_served_and_said_even_when_quiet(capsys: pytest.CaptureFixture[str]) -> None:
    from cellucid._server_base import browsers_refuse, refused_port_notice
    from cellucid.anndata_server import AnnDataServer, ServerBindError

    # Another program of this machine may hold one of them.
    for port in filter(browsers_refuse, range(1024, 65536)):
        server = AnnDataServer(_anndata(), port=port, quiet=True, serve_web_ui=False, dataset_name="Port", dataset_id="port")
        try:
            server.start(blocking=False)
        except ServerBindError:
            continue
        break
    try:
        assert server.port == port
        said = capsys.readouterr().out.strip()
        assert said == refused_port_notice(port)
        assert f"port {port}:" in said
    finally:
        server.stop()


def test_anndata_server_publishes_the_exact_os_assigned_port() -> None:
    from cellucid.anndata_server import AnnDataServer

    server = AnnDataServer(
        _anndata(),
        dataset_name="Bind contract",
        dataset_id="bind-contract",
        host="127.0.0.1",
        port=0,
        quiet=True,
        serve_web_ui=False,
    )
    server.start_background()
    try:
        assert server._server is not None
        assert server.port == server._server.server_address[1]
        assert server.port > 0
        assert server.url == f"http://127.0.0.1:{server.port}"
        assert server.server_info["port"] == server.port
    finally:
        server.stop()


def test_anndata_server_rejects_identity_before_source_classification() -> None:
    from cellucid.anndata_server import AnnDataServer

    with (
        mock.patch(
            "cellucid.anndata_server.classify_anndata_path",
            side_effect=AssertionError("AnnData source was classified"),
        ) as classify,
        refused("argument-identifier"),
    ):
        AnnDataServer(
            "must-not-be-inspected.h5ad",
            dataset_name="Declared name",
            dataset_id="data/set",
            host="127.0.0.1",
            port=0,
            quiet=True,
            serve_web_ui=False,
        )

    classify.assert_not_called()


def test_anndata_explicit_occupied_port_is_rejected_without_port_scanning() -> None:
    from cellucid.anndata_server import AnnDataServer

    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as occupied:
        occupied.bind(("127.0.0.1", 0))
        occupied.listen(1)
        port = occupied.getsockname()[1]
        server = AnnDataServer(
            _anndata(),
            dataset_name="Bind contract",
            dataset_id="bind-contract",
            host="127.0.0.1",
            port=port,
            quiet=True,
            serve_web_ui=False,
        )
        with pytest.raises(OSError):
            server.start_background()
        assert server._server is None
        assert server.port == port
        assert server.is_running() is False


@pytest.mark.parametrize("port", [True, -1, 65536, 8765.0, "8765"])
def test_server_port_rejects_coercion(port: object) -> None:
    from cellucid.anndata_server import AnnDataServer

    with refused("argument-port"):
        AnnDataServer(
            _anndata(),
            dataset_name="Bind contract",
            dataset_id="bind-contract",
            port=port,  # type: ignore[arg-type]
            quiet=True,
            serve_web_ui=False,
        )


def test_jupyter_none_port_requests_8765_and_the_next_free_port(monkeypatch) -> None:
    """8765 is the one local port Google sign-in accepts; a taken one is passed over (as in R)."""
    import cellucid.anndata_server as anndata_server
    import cellucid.jupyter as jupyter

    seen_ports: list[int] = []
    servers: list[object] = []

    class DummyServer(StandInServer):
        def __init__(self, **kwargs):
            seen_ports.append(kwargs["port"])
            servers.append(self)
            super().__init__(**{**kwargs, "port": 43123})

    # ``AnnDataViewer._start_server`` imports ``AnnDataServer`` from its module
    # when it runs, so the patch names that module.
    monkeypatch.setattr(anndata_server, "AnnDataServer", DummyServer)
    viewer = jupyter.AnnDataViewer(
        "data.h5ad",
        port=None,
        auto_open=False,
    )
    try:
        assert seen_ports == [8765]
        assert servers[0].next_free_port is True
        assert viewer.port == 43123
    finally:
        viewer.stop()
