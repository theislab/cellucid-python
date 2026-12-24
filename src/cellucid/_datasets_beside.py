"""
The datasets of this computer that a viewer reads beside the one it shows, by
their path: a reference that cells are mapped onto, wherever a dataset is named
in the page.

A page reads no path itself. It asks its own server (``/_cellucid/dataset``,
:attr:`cellucid.anndata_server.AnnDataServer.dataset_at`), with its viewer's
token, so that no other page and no other user of the computer can. The answer
is the address of a server of that file alone (:class:`AnnDataServer`, as
``cellucid serve`` serves one), which the page reads as it reads any Cellucid
server, or one sentence that says why there is none. Which files may be read
is the person's word, as for the dataset shown (:mod:`cellucid._agent_files`).
A viewer that reads them is made by :func:`viewer_beside`: that of ``cellucid
mcp`` and that of a replay.
"""

from __future__ import annotations

import contextlib
import threading
from collections.abc import Callable
from pathlib import Path
from typing import TYPE_CHECKING

from ._agent_files import AgentFiles, AgentFilesError

if TYPE_CHECKING:
    from .anndata_server import AnnDataServer
    from .jupyter import AnnDataViewer

__all__ = ["DatasetsBeside", "viewer_beside"]

#: What the page is answered of a file that is there and cannot be read as a dataset.
NOT_READ = "Cellucid could not read {name}: {reason}"


class DatasetsBeside:
    """What one viewer reads beside its dataset, served from the first time it is named until the viewer ends."""

    def __init__(self, files: AgentFiles) -> None:
        self._files = files
        #: Each server by the file and the version of it that it serves.
        self._servers: dict[tuple[Path, object], AnnDataServer] = {}
        self._closed = False
        self._lock = threading.Lock()

    def at(self, name: str) -> dict[str, str]:
        """The dataset ``name`` is the path of: ``{"name", "url"}``, the name a
        step may keep; or ``{"refused"}``, one sentence."""
        try:
            path = self._files.kept(name)
            outside = self._files.outside(path)
            if outside:
                return {"refused": self._files.not_allowed(outside)}
            path = self._files.existing(str(path))
        except AgentFilesError as error:
            return {"refused": str(error)}
        except (OSError, ValueError) as error:
            return {"refused": NOT_READ.format(name=name, reason=error)}
        try:
            return {"name": self._files.name_of(path), "url": self._serve(path)}
        except Exception as error:  # whatever a reader says of a file it cannot read
            return {"refused": NOT_READ.format(name=self._files.name_of(path), reason=error)}

    def _serve(self, path: Path) -> str:
        """The address ``path`` is served at, as it is now."""
        # Read with the first dataset served: a server answers its list of tools without either.
        from ._file_versions import path_version
        from .anndata_server import AnnDataServer

        held = (path, path_version(path) if path.is_file() else path.stat().st_mtime_ns)
        with self._lock:
            if self._closed:
                raise RuntimeError("its viewer has ended")
            server = self._servers.get(held)
            if server is None:
                server = AnnDataServer(path, port=0, quiet=True, serve_web_ui=False)
                server.start_background()
                self._servers[held] = server
            return server.url

    def close(self) -> None:
        """End every server."""
        with self._lock:
            self._closed = True
            servers, self._servers = [*self._servers.values()], {}
        for server in servers:
            with contextlib.suppress(Exception):
                server.stop()


def viewer_beside(files: AgentFiles, runtime: str, *, another: bool = False) -> type[AnnDataViewer]:
    """The class of a viewer whose page may read the datasets ``files`` allows
    beside the one shown. ``runtime`` is what opened it, as its
    ``/_cellucid/info`` names it; ``another``: one opened before it keeps its
    port until this one is shown."""
    from .jupyter import AnnDataViewer

    beside = DatasetsBeside(files)

    class _ViewerBeside(AnnDataViewer):
        _runtime = runtime
        _beside_another = another

        def _reads_beside(self) -> Callable[[str], dict[str, str]] | None:
            return beside.at

        def stop(self) -> None:
            try:
                super().stop()
            finally:
                beside.close()

    return _ViewerBeside
