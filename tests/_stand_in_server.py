"""One stand-in for cellucid's AnnData server, for tests that open a viewer
without serving anything.

It is the real :class:`cellucid.anndata_server.AnnDataServer`, made over a
three-cell AnnData, that never binds a socket: every attribute the viewers
read from their server is the real server's, by construction, and only what
serving does is replaced (``start``, ``start_background``, ``is_running``,
``stop`` and ``url``). A test subclasses it for what it records.
"""

from __future__ import annotations

from typing import Any

from cellucid.anndata_server import AnnDataServer


class StandInServer(AnnDataServer):
    """Made as the viewer makes its server, over a three-cell AnnData named
    ``demo``; serves nothing. ``port_offset`` moves the port it reports bound
    from the one asked (a server bound elsewhere)."""

    port_offset = 0

    def __init__(self, **kwargs: Any) -> None:
        import anndata
        import numpy as np

        super().__init__(
            anndata.AnnData(np.zeros((3, 1), dtype=np.float32)),
            port=int(kwargs.get("port") or 8765) + self.port_offset,
            host=kwargs.get("host") or "127.0.0.1",
            quiet=True,
            serve_web_ui=False,
            dataset_id="demo",
            dataset_name="Demo",
        )
        self.stop_calls = 0

    @property
    def url(self) -> str:
        return f"http://{self.host}:{self.port}"

    def start(self, blocking: bool = True) -> None:
        return None

    def start_background(self) -> None:
        return None

    def is_running(self) -> bool:
        return True

    def stop(self) -> None:
        self.stop_calls += 1
        super().stop()
