"""
AnnData Server for Cellucid

Serves one dataset to the Cellucid viewer, which reads it itself.

The web app reads every format of the input format registry in the browser
(``input_formats.json``): AnnData (``.h5ad``, Zarr), MuData (``.h5mu``, MuData
Zarr), Loom, 10x Cell Ranger ``.h5`` files and ``outs/`` folders, Xenium output folders,
SpatialData Zarr stores, MatrixMarket folders, and R objects (``.rds``, ``.rda``/``.RData``,
gzipped or not). The formats that allow it are read with HTTP range requests -- only the bytes a
view needs are transferred -- and the single-stream ones (R objects,
MatrixMarket text) are read once from the start. This server therefore
computes nothing per request. It serves:

- the data's bytes under ``/_cellucid/anndata/<name>``: a file with exact
  ``Range``/``206``/``Content-Range``/``HEAD``/``ETag`` answers, sent by the
  kernel (``sendfile``); a Zarr store folder key by key (404 for an absent
  key, consolidated metadata built in memory when the store has none); a
  folder of files (MatrixMarket, ``outs/``) file by file, listed in
  ``/_cellucid/datasets`` because a browser cannot list a folder;
- ``/_cellucid/datasets``, which names the dataset (``dataset_id``,
  ``dataset_name``), where its store is, and the launch choices (embeddings,
  graph, expression, gene names, latent space, vector field, obs columns,
  normalization, centroid rule) the viewer applies when it opens the store;
- the viewer channel (``/_cellucid/ws``, a WebSocket: commands from a
  notebook to its viewer, events back; :mod:`cellucid._viewer_channel`) and
  the viewer's web build.

An AnnData object, and an AnnData file (``.h5ad``, Zarr) whose cells are not
in priority order, are served as a Zarr store in **priority order**
(:mod:`cellucid._served_store`): the layout ``prepare()`` writes, made chunk
by chunk from the source as the browser reads it. So are a MuData file
(``.h5mu``, MuData Zarr: a MuData Zarr store, each modality's rows following
its cells), a Loom file and a 10x Cell Ranger matrix or ``outs/`` folder,
presented as the browser presents the file itself
(:mod:`cellucid._served_formats`). A subsample the viewer opens is then the
first rows of every array, so the bytes sent are in proportion to the cells
opened, whatever the source's layout. A file in priority order already
(``prepare()``'s AnnData or MuData) is served as it is, unless it holds an
array stored with a codec the browser does not decode (an HDF5 filter such as
Blosc or Zstandard, a Zarr codec such as bz2): then it is served through the
same store, which decodes it on the kernel. R objects and MatrixMarket
folders, which the browser reads once from the start, are served as they are.
An AnnData or MuData object is served from a snapshot, the same store made
from it; its expression matrices are laid out gene-major in the store's
background worker, so the viewer opens at once, and a gene asked for before
its matrix is laid out is made from the object at once.

Usage:
    from cellucid.anndata_server import serve_anndata

    serve_anndata("/path/to/data.h5ad", dataset_name="Example", dataset_id="example")
    serve_anndata("/path/to/data.zarr", dataset_name="Example", dataset_id="example")
    serve_anndata(adata, dataset_name="Example", dataset_id="example")
"""

from __future__ import annotations

import contextlib
import errno
import hashlib
import json
import logging
import re
import secrets
import threading
import webbrowser
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, replace
from functools import partial
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler
from pathlib import Path, PurePosixPath
from typing import TYPE_CHECKING, Any
from urllib.parse import parse_qs, unquote, urlparse

from ._addresses import CELLUCID_WEB_URL, DEFAULT_HOST, DEFAULT_PORT
from ._anndata_files import (
    ANNDATA_KINDS,
    MUDATA_KINDS,
    AnnDataContents,
    AnnDataStore,
    browser_undecodable,
    classify_anndata_path,
    consolidated_zarr_metadata,
    is_mudata,
    read_anndata_contents,
    read_cellucid_identity,
    read_into_memory,
)
from ._console import console_print
from ._contracts import (
    ArgumentError,
    ViewerError,
    WebCacheError,
    _require_dataset_id,
    _require_dataset_name,
)
from ._file_versions import file_version, open_shared, path_version
from ._launch_defaults import launch_defaults, named_genes
from ._plural import plural
from ._refusal import CodedOSError
from ._served_store import NotReady, SourceChanged, StoreBody, require_cache_bytes
from ._server_base import (
    REFUSAL_HEADER,
    CellucidThreadingHTTPServer,
    CORSMixin,
    _web_cache_dir,
    bind_host_is_wildcard,
    browsers_refuse,
    format_http_origin,
    loopback_origin_for_bind,
    machine_origin,
    parse_byte_range,
    print_detail,
    print_server_banner,
    print_step,
    print_success,
    public_viewer_url,
    refused_port_notice,
    require_allowed_hosts,
    require_server_port,
    web_asset_path,
)
from ._viewer_channel import CHANNEL_ROUTE, accept_viewer_channel
from .data_mapping import EmbeddingKeySpec, default_modality
from .prepare_data._data import say_note

if TYPE_CHECKING:
    import anndata
    import mudata
    import pandas as pd

    from ._served_store import PriorityStore
    from .web_cache import WebBuild

logger = logging.getLogger("cellucid.anndata_server")

#: An ``Accept-Encoding`` that takes gzip: names it, and not at quality 0.
_TAKES_GZIP = re.compile(r"(?:^|[\s,])gzip(?!\s*;\s*q=0(?:\.0*)?\s*(?:,|$))", re.IGNORECASE)

#: The one query a direct-AnnData viewer URL carries, in every place such a
#: URL is built, so the loopback form and the network form cannot drift.
VIEWER_QUERY = "/?anndata=true"

#: The route prefix every byte of the served store is read under.
ANNDATA_ROUTE_PREFIX = "_cellucid/anndata/"

#: How long a kept-alive connection may sit idle before its thread closes it.
_IDLE_CONNECTION_SECONDS = 120


def _protocol_capability_document() -> dict[str, Any]:
    """Return the viewer wire capabilities this installation declares.

    The answer is read from :mod:`cellucid.jupyter._wire`, which is the module
    the validator itself reads, so the route cannot publish a capability the
    notebook would then reject. The import is deferred because reaching ``_wire``
    initializes the whole ``cellucid.jupyter`` package; this package keeps
    such imports lazy so the CLI starts fast, and one viewer asks this route
    once.
    """
    from .jupyter import _wire

    return _wire._protocol_capability_document()


# =============================================================================
# HTTP
# =============================================================================


def _route_name(store: AnnDataStore, dataset_id: str) -> str:
    """The last route segment: the dataset id with the ending the format is named by.

    Named by the dataset id, so the local file name is never published; the
    ending is the file's own (``.rds.gz``, ``.loom``), a Zarr store folder's
    ``.zarr``, and none for a folder of files.
    """
    if store.layout == "folder":
        return f"{dataset_id}.zarr" if store.files is None else dataset_id
    return f"{dataset_id}{store.ending}"


@dataclass(frozen=True)
class _ServedStore:
    """What the handler serves: a store on disk as it is, or a store in
    priority order (:mod:`cellucid._served_store`), and its route name."""

    #: The last route segment (:func:`_route_name`; ``<id>.zarr`` for a store in priority order).
    route_name: str
    #: The format id the viewer reads the store as (``input_formats.json``).
    kind: str
    #: ``"file"``, ``"zip"`` or ``"folder"`` (a store in priority order is a Zarr folder).
    layout: str
    #: The store on disk served as it is; None for a store in priority order.
    store: AnnDataStore | None = None
    #: The store in priority order; None for a store on disk served as it is.
    priority: PriorityStore | None = None
    #: (store key, bytes) answered in place of a missing consolidated document.
    generated_metadata: tuple[str, bytes] | None = None
    #: The generated document's validator: a hash of its bytes, computed once.
    generated_etag: str = ""


#: Given in place of data: the server serves the viewer's page with no dataset,
#: and the page opens what is asked for in it (a sample, a link), as
#: app.cellucid.com does. For ``cellucid mcp`` (:mod:`cellucid._agent_viewer`);
#: None is refused as data, since a person passes that by mistake.
NO_DATASET: Any = object()

#: The formats a server serves by path in priority order besides AnnData,
#: read on the kernel (:mod:`cellucid._served_store`, :mod:`cellucid._served_formats`):
#: MuData, Loom, 10x Cell Ranger files and ``outs/`` folders.
PRIORITY_SOURCE_KINDS = MUDATA_KINDS | frozenset({"loom", "tenx-h5", "tenx-outs", "xenium-outs"})


#: What the system says of a name no file has: gone, or a name it cannot hold.
_NO_SUCH_FILE = frozenset({errno.ENOENT, errno.ENOTDIR, errno.ENAMETOOLONG, errno.EINVAL})


def _unreadable(error: OSError) -> str:
    """What a dataset list says of a file served as it is that is gone."""
    name = Path(error.filename).name if error.filename else "The served file"
    return f"{name} is no longer readable"


class _UnreadableKey(Exception):
    """A key of a served Zarr folder whose file the system does not let be reached."""

    def __init__(self, name: str, error: OSError) -> None:
        super().__init__(name)
        self.answer = _unreadable_answer(name, error)


def _unreadable_answer(name: str, error: OSError) -> tuple[int, dict[str, str], bytes]:
    """The answer for a file that could not be opened: ``404`` where there is
    none, else ``500`` with the system's reason (never its path). A Zarr reader
    takes a ``404`` as "absent", and a chunk that is there but cannot be read
    (no permission, too many open files, a network drive's fault) is not its
    fill value."""
    absent = error.errno in _NO_SUCH_FILE
    reason = error.strerror or "the system gave no reason"
    message = f"{name} is no longer readable" if absent else f"{name} could not be read: {reason}"
    return _refusal_answer(404 if absent else 500, "viewer-file-unreadable", message)


def _refusal_answer(status: int, code: str, message: str) -> tuple[int, dict[str, str], bytes]:
    """The answer that refuses a request by a rule of this server: the
    sentence a person reads in the page, and the code of the rule
    (:data:`~cellucid._server_base.REFUSAL_HEADER`), by which the page tells
    it from an error of a host that is not Cellucid's
    (``formats/io/byte-source.js``, ``ownFaultOf``)."""
    body = message.encode("utf-8")
    return status, {"Content-Type": "text/plain", "Content-Length": str(len(body)), REFUSAL_HEADER: code}, body


def _failure_answer(error: Exception, path: str) -> tuple[int, dict[str, str], bytes]:
    """The answer to a request for ``path`` that ended with ``error``, over
    HTTP and to a widget alike.

    A :class:`ViewerError` is written for the person, and is the answer. The
    words of any other error may name files of this computer: they go to the
    log, and the answer says where that is."""
    if isinstance(error, NotReady):
        return _not_ready_answer(error)
    if isinstance(error, SourceChanged):
        return _source_changed_answer(error)
    if isinstance(error, _UnreadableKey):
        return error.answer
    if isinstance(error, ViewerError):
        logger.debug("Refused %s: %s", path, error)
        return _refusal_answer(500, error.code, str(error))
    logger.error("Error handling %s", path, exc_info=error)
    return _refusal_answer(
        500,
        "viewer-fault",
        "Cellucid's server in Python failed on this request for a reason it did not foresee. "
        "The terminal or the notebook it runs in shows the error.",
    )


def _canonical_store_key(text: str) -> str | None:
    """One Zarr store key, or None when it is not a plain relative key."""
    if not text or text.startswith("/") or "\\" in text or "\x00" in text:
        return None
    parts = text.split("/")
    if any(part in ("", ".", "..") for part in parts):
        return None
    return text


def _resolve_store_route(served: _ServedStore, route: str) -> Path | tuple[StoreBody, str] | None:
    """What one route under :data:`ANNDATA_ROUTE_PREFIX` names: the file to
    answer from, a body and its validator (generated metadata, a key of a
    store in priority order, whose bytes are made as a range of them is
    asked for: :meth:`~cellucid._served_store.PriorityStore.body`), or None
    for a route the store does not have.

    A Zarr store folder is answered key by key; an absent key is None, which
    a Zarr reader reads as "absent" (an unwritten chunk is its fill value). A
    key may not leave the store. So a key is absent only in a store that is
    there: a folder gone from its place raises :class:`SourceChanged`, and a
    file the system does not let be reached :class:`_UnreadableKey`.
    """
    if served.store is None and served.priority is None:
        return None
    if served.layout != "folder":
        assert served.store is not None
        return served.store.path if route == served.route_name else None
    prefix = f"{served.route_name}/"
    key = _canonical_store_key(route[len(prefix) :]) if route.startswith(prefix) else None
    if key is None:
        return None
    if served.priority is not None:
        served.priority.require_unchanged()
        body = served.priority.body(key)
        return None if body is None else (body, served.priority.etag)
    generated = served.generated_metadata
    if generated is not None and key == generated[0]:
        return StoreBody.of(generated[1]), served.generated_etag
    assert served.store is not None
    path = served.store.path.joinpath(*PurePosixPath(key).parts)
    try:
        resolved = path.resolve(strict=True)
    except OSError as error:
        if error.errno not in _NO_SUCH_FILE:
            raise _UnreadableKey(path.name, error) from error
        if not served.store.path.is_dir():
            raise SourceChanged(
                f"{served.store.path.name} is gone from disk since the server opened it (moved, renamed "
                "or removed): serve it again from where it is now."
            ) from error
        return None
    if not resolved.is_file() or not resolved.is_relative_to(served.store.path):
        return None
    return resolved


def _source_changed_answer(changed: SourceChanged) -> tuple[int, dict[str, str], bytes]:
    """The answer to a key of a store in priority order whose file changed on
    disk since it was opened, or of a Zarr folder that is gone
    (:class:`~cellucid._served_store.SourceChanged`):
    ``409``, as a file served as it is answers one that changed while it was
    read, with the message. The viewer refuses the store's reads from then on
    and says it changed on disk (``formats/zarr/stores/http.js``)."""
    return _refusal_answer(409, "viewer-file-changed", str(changed))


def _not_ready_answer(waiting: NotReady) -> tuple[int, dict[str, str], bytes]:
    """The answer to a key whose bytes the store is still making
    (:class:`~cellucid._served_store.NotReady`): ``503``, ``Retry-After`` one
    second, and the message saying how far it is. The viewer shows the message
    and asks again then; a wait the server names is never counted as a
    failure there (``formats/io/byte-source.js``, ``withRetries``), so what
    takes any time to make is waited for."""
    body = str(waiting).encode("utf-8")
    return 503, {"Content-Type": "text/plain", "Content-Length": str(len(body)), "Retry-After": "1"}, body


class AnnDataRequestHandler(CORSMixin, BaseHTTPRequestHandler):
    """
    HTTP handler of an :class:`AnnDataServer`.

    Routes:
        /_cellucid/anndata/<name>[/<key>] - The store's bytes (GET, HEAD, Range)
        /_cellucid/datasets - The dataset, its store, and its launch choices
        /_cellucid/dataset?name=<path> - The address of another dataset of this
            computer, by its path; only of a server that reads them
            (:attr:`AnnDataServer.dataset_at`), and only for its viewer's page
        /_cellucid/health - Health check
        /_cellucid/info - Server info
        /_cellucid/protocol - The viewer channel, and the commands and events it carries
        /_cellucid/ws - The viewer channel (a WebSocket)
    """

    # Kept-alive connections: a browser reads a file with many range requests.
    protocol_version = "HTTP/1.1"
    timeout = _IDLE_CONNECTION_SECONDS
    # Store bytes are kept by the browser and revalidated (ETag, 304) before
    # reuse: a reload of an unchanged file transfers nothing it has.
    allow_caching = False
    # Headers and body are separate writes; without TCP_NODELAY the body's
    # last segment would wait for the client's delayed ACK of the headers.
    disable_nagle_algorithm = True

    def __init__(
        self,
        *args,
        served: _ServedStore,
        server_info: dict,
        health: dict,
        datasets: Callable[[], dict[str, Any]],
        web: WebBuild | None,
        allowed_hosts: frozenset[str],
        dataset_at: tuple[str, Callable[[str], dict[str, str]]] | None = None,
        **kwargs,
    ):
        self.served = served
        self.dataset_at = dataset_at
        self.server_info = server_info
        self.health = health
        #: The dataset list, made at each request: a file served as it is is
        #: described as it is then (its size and validator).
        self.datasets = datasets
        #: The build of the web app this server serves, None when it serves none.
        self.web = web
        # Read by CORSMixin.parse_request, which runs inside super().__init__().
        self.allowed_hosts = allowed_hosts
        super().__init__(*args, **kwargs)

    def end_headers(self):
        """Add the CORS headers to every response, and the isolation headers
        to every answer of the web app's own paths
        (:meth:`~cellucid._server_base.CORSMixin.isolation_headers`)."""
        self.add_cors_headers()
        self.add_isolation_headers()
        super().end_headers()

    def do_HEAD(self):
        """Answer GET's headers without its body."""
        self._handle_read(head_only=True)

    def do_GET(self):
        """Answer one route."""
        self._handle_read(head_only=False)

    def _handle_read(self, *, head_only: bool) -> None:
        raw_path = self._request_path()
        assert raw_path is not None
        try:
            if self.web is not None:
                if self._answer_web_file(self.web, web_asset_path(raw_path), head_only=head_only):
                    return
                if raw_path == "/assets" or raw_path.startswith("/assets/"):
                    self.send_error_response(404, "The web app has no such file")
                    return
            path = raw_path.lstrip("/")
            if path in ("", "index.html"):
                self.send_error_response(503, "Cellucid viewer UI unavailable")
            elif path == "_cellucid/health":
                self.send_json(self.health, head_only)
            elif path == "_cellucid/info":
                self.send_json(self.server_info, head_only)
            elif path == "_cellucid/datasets":
                try:
                    datasets = self.datasets()
                except OSError as error:
                    # The file served as it is is gone (or unreadable).
                    self.send_error_response(404, _unreadable(error), refusal="viewer-file-unreadable")
                    return
                self.send_json(datasets, head_only)
            elif path == "_cellucid/dataset" and self.dataset_at is not None:
                self._handle_dataset_at(*self.dataset_at, head_only=head_only)
            elif path == "_cellucid/protocol":
                self.send_json(_protocol_capability_document(), head_only)
            elif path == CHANNEL_ROUTE:
                accept_viewer_channel(self)
            elif path.startswith(ANNDATA_ROUTE_PREFIX):
                self._handle_store(path[len(ANNDATA_ROUTE_PREFIX) :], head_only=head_only)
            else:
                self.send_error_response(404, f"Not found: {path}")
        except ConnectionError:
            # The client went away mid-response: a closed tab, a reload, or a
            # canceled read. There is no socket left to answer on.
            self.close_connection = True
            logger.debug("Client disconnected while receiving %s", raw_path)
        except Exception as error:
            # A store's bytes are made before any header is sent; an error
            # not foreseen may come after some were, so the connection ends.
            if not isinstance(error, (NotReady, SourceChanged, _UnreadableKey, ViewerError)):
                self.close_connection = True
            self._send_answer(_failure_answer(error, raw_path))

    def _handle_store(self, route: str, *, head_only: bool) -> None:
        resolved = _resolve_store_route(self.served, route)
        if resolved is None:
            self.send_error_response(404, f"Not found: {ANNDATA_ROUTE_PREFIX}{route}")
        elif isinstance(resolved, Path):
            self._send_file(resolved, head_only=head_only)
        else:
            self._send_bytes(resolved[0], resolved[1], head_only=head_only)

    def _handle_dataset_at(self, token: str, at: Callable[[str], dict[str, str]], *, head_only: bool) -> None:
        """Another dataset of this computer by its path, for the viewer's page alone."""
        given = (self.headers.get("Authorization") or "").removeprefix("Bearer ")
        if not secrets.compare_digest(given.encode("utf-8", "replace"), token.encode()):
            self.send_error_response(403, "Only the viewer's page may ask for a dataset by its path")
            return
        name = parse_qs(urlparse(self.path).query).get("name", [""])[0]
        self.send_json(at(name), head_only)

    def _send_answer(self, answer: tuple[int, dict[str, str], bytes]) -> None:
        """Send a whole answer: its status, headers and body (no body to a ``HEAD``)."""
        status, headers, body = answer
        self.send_response(status)
        for name, value in headers.items():
            self.send_header(name, value)
        self.end_headers()
        if self.command != "HEAD":
            self._response_writer().write(body)

    def _range_interval(self, size: int, etag: str) -> tuple[int, int] | None | bool:
        """The requested interval, None for the whole resource, False when refused.

        A ``Range`` sent with an ``If-Range`` naming another version (a browser
        cache completing bytes it kept of an older file) is answered with the
        whole current resource, as HTTP requires, never with a range of a
        different version.
        """
        headers = self._request_headers()
        values = headers.get_all("Range", [])
        if len(values) > 1:
            return False
        condition = headers.get("If-Range")
        if values and condition is not None and condition.strip() != etag:
            return None
        try:
            return parse_byte_range(values[0] if values else None, size)
        except ValueError:
            return False

    def _holds_version(self, etag: str) -> bool:
        """Whether the browser already holds this version (``If-None-Match``)."""
        condition = self._request_headers().get("If-None-Match")
        if condition is None:
            return False
        tags = {tag.strip().removeprefix("W/") for tag in condition.split(",")}
        return etag in tags or "*" in tags

    def _answer_web_file(self, web: WebBuild, path: str, *, head_only: bool) -> bool:
        """Answer the web app's file at ``path``; False when the build has none there.

        A file is sent compressed as its source sent it, to a browser that
        takes gzip, so a page opened through an SSH tunnel costs a third of
        the bytes and this process compresses nothing. Its tag is the digest
        of its content: a page loaded again is sent nothing it holds.
        """
        try:
            file = web.file(path)
        except WebCacheError as error:
            self.send_error_response(HTTPStatus.SERVICE_UNAVAILABLE, str(error))
            return True
        if file is None:
            return False
        gzipped = file.gzipped and _TAKES_GZIP.search(self._request_headers().get("Accept-Encoding", "")) is not None
        etag = f'"{file.asset.sha256}{"-gzip" if gzipped else ""}"'
        if self._not_modified(etag, Vary="Accept-Encoding"):
            return True
        body = file.data if gzipped else file.plain()
        self.send_response(HTTPStatus.OK)
        self.send_header("Content-Type", file.asset.content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("ETag", etag)
        self.send_header("Vary", "Accept-Encoding")
        if gzipped:
            self.send_header("Content-Encoding", "gzip")
        self.end_headers()
        if not head_only:
            self._response_writer().write(body)
        return True

    def _not_modified(self, etag: str, **headers: str) -> bool:
        """Answer 304 when the browser already holds this version (``If-None-Match``)."""
        if not self._holds_version(etag):
            return False
        self.send_response(HTTPStatus.NOT_MODIFIED)
        self.send_header("ETag", etag)
        for name, value in headers.items():
            self.send_header(name, value)
        self.end_headers()
        return True

    def _send_head(
        self,
        *,
        size: int,
        interval: tuple[int, int] | None,
        etag: str,
    ) -> int:
        start, end = interval if interval is not None else (0, size - 1)
        length = 0 if size == 0 else end - start + 1
        self.send_response(HTTPStatus.PARTIAL_CONTENT if interval is not None else HTTPStatus.OK)
        self.send_header("Content-Type", "application/octet-stream")
        self.send_header("Content-Length", str(length))
        self.send_header("Accept-Ranges", "bytes")
        self.send_header("ETag", etag)
        if interval is not None:
            self.send_header("Content-Range", f"bytes {start}-{end}/{size}")
        self.end_headers()
        return length

    def _send_file(self, path: Path, *, head_only: bool) -> None:
        """Answer one file (or one range of it) with the kernel copying its bytes.

        The body goes from the page cache to the socket with ``sendfile``
        (``socket.sendfile``; a plain copy loop where the platform has none):
        no read into Python, no copy per request, nothing held in memory.

        The file is held open (``open_shared``) only while its body is sent:
        an answer without one (``HEAD``, 304, 416, an empty file) is sent
        after the file is closed. On Windows a file held open cannot have
        another moved over it (a person's ``write_h5ad`` to a temporary name
        and a rename; ``open_shared`` lets it be removed, not replaced), so a
        handle held after the answer would fail that save.
        """
        try:
            file = open_shared(path)
        except OSError as error:
            self._send_answer(_unreadable_answer(path.name, error))
            return
        try:
            size, etag = file_version(file.fileno())
            interval = None if self._holds_version(etag) else self._range_interval(size, etag)
            assert interval is not True
            sends_body = (
                not head_only
                and size > 0
                and interval is not False
                and not self._holds_version(etag)
            )
            if not sends_body:
                file.close()
                if self._not_modified(etag):
                    return
                if interval is False:
                    self.send_range_not_satisfiable(size)
                    return
                self._send_head(size=size, interval=interval, etag=etag)
                return
            assert interval is not False
            length = self._send_head(size=size, interval=interval, etag=etag)
            sent = self.connection.sendfile(file, 0 if interval is None else interval[0], length)
            if sent != length:
                # The file shrank after its size was sent: the response
                # cannot be completed, so the connection is closed.
                self.close_connection = True
        finally:
            file.close()

    def _send_bytes(self, body: StoreBody, etag: str, *, head_only: bool) -> None:
        """Answer bytes made on request: only the interval asked for is made,
        before the headers (making a chunk of a file's matrix not counted yet
        raises :class:`NotReady`, answered ``503``)."""
        if self._not_modified(etag):
            return
        interval = self._range_interval(body.size, etag)
        if interval is False:
            self.send_range_not_satisfiable(body.size)
            return
        assert interval is not True
        start, end = interval if interval is not None else (0, body.size - 1)
        data = b"" if head_only or body.size == 0 else body.read(start, end + 1)
        # Bytes made while the file was written again are not sent.
        if self.served.priority is not None:
            self.served.priority.require_unchanged()
        length = self._send_head(size=body.size, interval=interval, etag=etag)
        if not head_only and length:
            self._response_writer().write(data)

    def log_message(self, format: str, *args):
        """Override to use Python logging (formatted only when it is shown),
        the viewer page's request line without its viewer token."""
        if logger.isEnabledFor(logging.DEBUG):
            logger.debug("%s - %s", self.address_string(), public_viewer_url(format % args))


# =============================================================================
# Server
# =============================================================================


def _names_version(store: AnnDataStore) -> Any:
    """What names the version of a served file or store folder: the file's
    own validator, or a Zarr folder's consolidated metadata (written again
    with every store ``prepare()`` writes)."""
    if store.layout != "folder" or store.files is not None:
        return path_version(store.path)
    for name in (".zmetadata", "zarr.json"):
        if (store.path / name).is_file():
            return path_version(store.path / name)
    return path_version(store.path)


def _require_own_files(store: AnnDataStore) -> None:
    """Refuse a folder of files one of which is a link to a file elsewhere.

    Only what the folder holds is served (``_store_body``): such a file would
    be listed and then not found.
    """
    linked = [name for name in store.files or () if not (store.path / name).resolve().is_relative_to(store.path)]
    if linked:
        more = f" (and {len(linked) - 1} more)" if len(linked) > 1 else ""
        raise ArgumentError(
            "argument-folder-link",
            f"{linked[0]}{more} in {store.path} is a link to {(store.path / linked[0]).resolve()}, which is outside "
            "the folder and is not served. Give the folder the files themselves are in, or put a copy of each in this one."
        )


def _describe_layout(store: AnnDataStore) -> str:
    label = str(input_formats_label(store.kind))
    if store.layout == "zip":
        return f"{label}, zipped"
    if store.layout == "folder" and store.zarr_format is not None:
        return f"{label}, Zarr v{store.zarr_format} folder"
    if store.files is not None:
        return f"{label}, a folder of {len(store.files)} {plural(len(store.files), 'file')}"
    return label


def _label_id(label: str) -> str:
    """The dataset id a label gives, by cellucid-r's rule (``.label_id``).

    Every run of characters an id may not hold becomes ``-``, leading
    characters that are not a letter or digit and trailing ``.`` or ``-``
    go, and it is cut to 180 characters; a label that leaves nothing a
    portable id may be is ``python-object``.
    """
    ident = re.sub(r"[^A-Za-z0-9._-]+", "-", label)
    ident = re.sub(r"^[^A-Za-z0-9]+|[.-]+$", "", ident)[:180]
    ident = re.sub(r"[.-]+$", "", ident)
    try:
        return _require_dataset_id(ident)
    except (TypeError, ValueError):
        return "python-object"


def _file_label(path: Path) -> str:
    """A file or folder's name without its extension (``atlas.zarr.zip`` -> ``atlas``)."""
    return re.sub(r"(\.zarr\.zip|\.[A-Za-z0-9]+)$", "", path.name)


def input_formats_label(kind: str) -> str:
    """The registry's label of one format id (``"Loom (.loom)"``)."""
    from ._anndata_files import input_formats

    for entry in input_formats()["formats"]:
        if entry["id"] == kind:
            return str(entry["label"])
    raise ValueError(f"Unknown input format {kind!r}.")


class _HostViewer:
    """The viewer channel of a page ``serve_anndata`` / ``cellucid serve``
    opens: one registration on the server's ``/_cellucid/ws``, whose events
    reach no notebook (none is there) but whose agent commands and events
    carry an agent app's calls (``cellucid mcp``): the viewer is published to
    agents on this computer like a notebook's."""

    def __init__(self, server: AnnDataServer) -> None:
        import secrets

        from ._agent_endpoint import publish_viewer
        from ._agent_link import ViewerAgentPort
        from ._viewer_channel import (
            register_event_callback,
            send_viewer_command,
            viewer_is_connected,
        )
        from .jupyter._wire import _require_frontend_message

        self.viewer_id = secrets.token_hex(8)
        self.viewer_token = secrets.token_hex(16)
        self._send_viewer_command = send_viewer_command
        self._frame = _require_frontend_message

        def send(message: dict[str, Any]) -> object:
            return send_viewer_command(self.viewer_id, self.viewer_token, _require_frontend_message(message))

        self.port = ViewerAgentPort(
            send=send,
            connected=lambda: viewer_is_connected(self.viewer_id, self.viewer_token),
            describe=lambda: {
                "viewer": self.viewer_id,
                "runtime": server.runtime,
                "dataset": {"id": server.dataset_id, "name": server.dataset_name},
                "url": server.url if server.is_running() else None,
            },
        )
        register_event_callback(
            self.viewer_id,
            self.viewer_token,
            self._deliver,
            on_page_gone=self.port.page_gone,
            # The cells this process serves (None when only the browser reads the data).
            cell_count=lambda: count if isinstance(count := server.server_info.get("n_cells"), int) else None,
        )
        publish_viewer(self.viewer_id, self.port, runtime=server.runtime)

    def _deliver(self, message: dict[str, Any]) -> None:
        from .jupyter._wire import _AGENT_EVENT_TYPES, _require_inbound_jupyter_event

        # An event that breaks a rule raises ViewerProtocolError: the channel closes.
        event, data = _require_inbound_jupyter_event(message)
        if event in _AGENT_EVENT_TYPES:
            self.port.deliver(event, data)
        elif event == "command_error" and data["command"].startswith("agent_"):
            self.port.command_failed(data)
        elif event == "session_bundle":
            # Nobody asks for one here; a file the channel wrote is let go.
            Path(data["path"]).unlink(missing_ok=True)

    def close(self) -> None:
        """The server stops: agents hear it, the page keeps its last view."""
        from ._agent_endpoint import withdraw_viewer
        from ._viewer_channel import unregister_event_callback

        self.port.stopped("the viewer was stopped")
        withdraw_viewer(self.viewer_id)
        with contextlib.suppress(Exception):
            self._send_viewer_command(self.viewer_id, self.viewer_token, self._frame({"type": "freeze"}), queue=False)
        unregister_event_callback(self.viewer_id, self.viewer_token)


class ServerBindError(CodedOSError):
    """The server could not bind its address: an ``OSError`` of the
    operating system's ``errno``, said in one sentence (``bind_refusal``).
    ``code`` names what failed, as cellucid-r's ``cellucid_viewer_error``
    names it: ``"viewer-host"``, ``"viewer-port-taken"`` or
    ``"viewer-port-refused"``."""


def _argument_spelling(name: str, value: object) -> str:
    """An argument of ``serve_anndata()`` / ``show_anndata()`` as a message names it."""
    return f"{name}={value!r}"


def bind_refusal(error: OSError, host: str, port: int, *, spelled: Callable[[str, object], str]) -> tuple[str, str] | None:
    """Why the server could not bind ``host:port``, as the code of the reason
    (:class:`ServerBindError`) and the sentence with the setting that
    resolves it, or None for another failure. One sentence for the API and
    ``cellucid serve``; ``spelled(name, value)`` writes a setting as the
    caller gives it (``port=9000``, ``--port 9000``). cellucid-r's
    ``cellucid_view()`` says the same with R's spelling (``port = 9000``)."""
    import errno
    import socket

    if isinstance(error, socket.gaierror) or error.errno == errno.EADDRNOTAVAIL:
        return "viewer-host", (
            f"Host {host!r} is not an address this machine can serve from. Use {spelled('host', '127.0.0.1')} to "
            f"serve only this computer, which is the default, or {spelled('host', '0.0.0.0')} to accept "
            "connections from other machines."
        )
    if error.errno == errno.EADDRINUSE:
        return "viewer-port-taken", (
            f"Port {port} is already in use on {host}, so Cellucid could not start its server there. Another "
            "program is listening on that port, often an earlier Cellucid that was never stopped. Serve on a "
            f"different port with {spelled('port', 9000)}, or let the operating system pick a free one with "
            f"{spelled('port', 0)} and use the Viewer URL it prints."
        )
    if error.errno in {errno.EACCES, errno.EPERM} and error.filename is None:
        return "viewer-port-refused", (
            f"The operating system refused to let Cellucid bind {host}:{port}. Ports below 1024 need "
            f"administrator rights on most systems, so choose a higher port such as {spelled('port', 8765)}, "
            f"or {spelled('port', 0)} for any free port."
        )
    return None


class AnnDataServer:
    """
    Server that hands one dataset (a file or folder Cellucid reads, or an
    AnnData or MuData object) to the Cellucid viewer.

    The viewer reads the data itself, with range requests where the format
    allows them; this server names
    the dataset, serves the store's bytes, carries the launch choices, and
    hosts the notebook channel.

    Examples
    --------
    Start a blocking server::

        AnnDataServer(
            "/path/to/data.h5ad",
            dataset_name="Example",
            dataset_id="example",
        ).start()

    Start and stop a background server::

        server = AnnDataServer(
            adata,
            dataset_name="Example",
            dataset_id="example",
        )
        server.start_background()
        server.stop()
    """

    def __init__(
        self,
        data: str | Path | anndata.AnnData | mudata.MuData,
        port: int = DEFAULT_PORT,
        host: str = DEFAULT_HOST,
        open_browser: bool = False,
        quiet: bool = False,
        *,
        latent_key: str | None = None,
        var_gene_id_column: str | None = None,
        normalize_embeddings: bool | None = None,
        centroid_min_points: int | None = None,
        dataset_name: str | None = None,
        dataset_id: str | None = None,
        obs_keys: Sequence[str] | None = None,
        embedding_defaults: Mapping[str, EmbeddingKeySpec] | None = None,
        knn_key: str | None = None,
        expression_source: str | None = None,
        vector_field_default: str | None = None,
        modality: str | None = None,
        serve_web_ui: bool = True,
        web_source_url: str = CELLUCID_WEB_URL,
        web_cache_dir: str | Path | None = None,
        allowed_hosts: Sequence[str] | None = None,
        cache_bytes: int | None = None,
    ) -> None:
        """
        Check the store and the launch choices; the server binds on ``start``.

        Parameters
        ----------
        data : str, Path, AnnData or MuData
            A file or folder in any format Cellucid reads (``.h5ad``, a zipped
            Zarr store, a Zarr store folder, ``.h5mu`` or MuData Zarr,
            ``.loom``, a 10x ``.h5`` file or ``outs/`` folder, a Xenium output folder, a
            SpatialData store, a MatrixMarket folder, ``.rds``/``.rda``/``.RData``, gzipped or
            not), or an AnnData or MuData object. A leading ``~`` in a path is expanded to
            the user's home directory. An AnnData object, and an AnnData,
            MuData, Loom or 10x file whose cells are not in priority order,
            are served as a Zarr store in priority order made from them as
            the viewer reads it (:mod:`cellucid._served_store`); a file
            ``prepare()`` wrote, an R object and a MatrixMarket folder are
            served as they are on disk. An object is served from a snapshot
            taken as the server is made (MuData as AnnData), its expression
            matrices laid out gene-major in the background.
        port : int
            Port to serve on.
        host : str
            Host to bind to.
        open_browser : bool
            Whether to open browser on start.
        quiet : bool
            Suppress info messages.
        latent_key : str, optional
            ``obsm`` array (a latent space such as scVI or PCA) the viewer's
            outlier filter measures in, instead of the store's own
            ``uns['cellucid']['defaults']['latentKey']``. The viewer reads the
            outlier quantiles the store holds for it, or computes them on first
            use.
        var_gene_id_column : str, optional
            Exact column in ``var`` (``raw.var`` with ``expression_source="raw"``)
            whose values name the genes. If None, genes are named by the index.
        normalize_embeddings : bool, optional
            Whether the viewer scales embeddings into its coordinate range.
        centroid_min_points : int, optional
            The fewest cells a category needs to get outlier quantiles (10 when
            None).
        dataset_name : str, optional
            Exact non-empty human-readable name without surrounding whitespace
            or control characters. Unicode is preserved. Defaults to
            ``uns['cellucid']['name']``, else the file's name, or
            ``AnnData (<n> cells)`` for an object.
        dataset_id : str, optional
            Portable 1-180 byte ASCII identifier beginning with a letter or
            digit and otherwise using only letters, digits, ``.``, ``_``, or
            ``-``; it cannot end in ``.`` or use a Windows device name.
            Community annotations are keyed by it. Defaults to
            ``uns['cellucid']['id']``, else made from the file's name without
            its extension, or from the object's label (``AnnData (N cells)``) (said in one line).
        obs_keys : sequence of str, optional
            Exact ``obs`` columns the viewer shows, in this order; after them
            it shows the ``obs`` columns Cellucid writes into the data later (a
            copy, an apply, a save into the folder, a pull). If None, every
            column is shown.
        embedding_defaults : mapping, optional
            The embedding of a dimension slot, overriding the default for that
            slot: ``{"2d": "X_tsne"}`` reads the first two columns of
            ``obsm['X_tsne']``, and ``{"2d": ("X_pca", [2, 0])}`` reads the 0-based
            columns named. Slots not named follow the default rule
            (``X_umap_1d``/``X_umap_2d``/``X_umap_3d``, else the first 1- to
            3-column of ``X_umap``, ``X_UMAP``, ``X_wnn.umap`` and
            ``X_ref.umap``); every slot still empty gets a deterministic best
            guess, the best-ranked other ``obsm`` array of exactly its width,
            marked guessed (:func:`cellucid.data_mapping.resolve_embedding_slots`).
        knn_key : str, optional
            The ``obsp`` matrix the viewer draws as the neighbor graph, usually
            ``"connectivities"``. None follows the viewer's default rule. The
            graph is read only when a view draws it.
        expression_source : str, optional
            Where gene expression is read: ``"X"``, ``"raw"`` (``raw.X``, with
            genes named from ``raw.var``), or ``"layer:<name>"``; None follows
            the viewer's default rule (``raw`` when the file has it and it
            holds more genes than ``X`` or ``X`` holds scaled values, as Scanpy
            reads genes; else ``X``; without ``X``, ``raw`` or a layer,
            reported as guessed).
        vector_field_default : str, optional
            The vector field the overlay opens on: ``<field>`` of an obsm
            array ``<field>_<basis>`` drawn over ``X_<basis>`` (``velocity``
            for ``velocity_umap``). One of its embeddings must be shown when
            the store opens (a chosen or default embedding, or a 1-3 column
            array that is not the latent space).
        modality : str, optional
            The modality a multimodal dataset (a MuData, a Seurat object with
            several assays) opens on, one of its modality names; None opens
            the default one (the first named as gene expression -- ``rna``,
            ``gex``, ``gene expression``, ``gene_expression``, ``sct`` -- else
            the first). Set only
            for multimodal data.
        serve_web_ui : bool
            Serve the web app, the build its address publishes now, its files
            with the cross-origin isolation headers a host of the app sends
            (:meth:`cellucid._server_base.CORSMixin.isolation_headers`); the
            data routes carry none.
        web_source_url : str
            Origin publishing the web asset inventory.
        web_cache_dir : str or Path, optional
            The folder that keeps the web app on this computer
            (:func:`~cellucid.get_web_cache_dir` when None).
        allowed_hosts : sequence of str, optional
            Extra ``Host`` names this server answers to, needed only behind a
            reverse proxy such as ``jupyter-server-proxy``. Each entry is one
            bare DNS name or IP literal — no port, no scheme, no wildcard — and
            is matched on any port. Declaring names also applies the ``Host``
            check to a non-loopback bind.
        cache_bytes : int, optional
            What a store served in priority order (an object, or a file not in
            priority order) keeps of what it makes, in bytes, least recently used
            first out: the genes it renumbered and sorted for the chunks it
            answers. None keeps a 64th of the memory this process may use (256 MiB on a 16 GB
            machine), at most the share the web app gives its decoded chunks, and
            cellucid-r's ``cache_bytes`` keeps; 0 keeps nothing (each gene is made
            again when it is read again).
        """
        self.dataset_name: str = ""
        self.dataset_id: str = ""
        given_name = (
            None if dataset_name is None else _require_dataset_name(dataset_name, label="dataset_name")
        )
        given_id = None if dataset_id is None else _require_dataset_id(dataset_id, label="dataset_id")
        self.port = require_server_port(port)
        self.host = host
        self.allowed_hosts = require_allowed_hosts(allowed_hosts)
        #: What a store served in priority order keeps of what it makes (bytes).
        self.cache_bytes = require_cache_bytes(cache_bytes)
        if type(open_browser) is not bool:
            raise ArgumentError("argument-flag", "open_browser must be a boolean")
        if type(quiet) is not bool:
            raise ArgumentError("argument-flag", "quiet must be a boolean")
        self.open_browser = open_browser
        self.quiet = quiet
        if type(serve_web_ui) is not bool:
            raise ArgumentError("argument-flag", "serve_web_ui must be a boolean")
        self.serve_web_ui = serve_web_ui
        self.web_source_url = web_source_url
        self.web_cache_dir = (
            Path(web_cache_dir).expanduser().resolve()
            if web_cache_dir is not None
            else _web_cache_dir()
        )
        #: The build of the web app served, from the start to the end of this server.
        self.web: WebBuild | None = None
        self._server: CellucidThreadingHTTPServer | None = None
        self._thread: threading.Thread | None = None
        self._running = False
        self._started = False
        self._closed = False
        self._serving = False
        self._background_error: BaseException | None = None
        #: Releases what serving holds (a store's open file and its files, its
        #: scratch folder, :mod:`cellucid._scratch`); idempotent.
        self._release: Callable[[], Any] | None = None
        #: The obs names of a file served as it is, and the version they were read at (:attr:`obs_names`).
        self._names: tuple[Any, pd.Index | None] | None = None
        self._names_lock = threading.Lock()
        #: Whether a taken ``port`` is passed over for the next free one
        #: (:class:`AnnDataViewer` sets it when no port was given).
        self.next_free_port = False
        #: What opened the viewer, as ``/_cellucid/info`` names it and every
        #: sentence of the viewer names it (the shared protocol's
        #: ``runtimes``): "python" (a script or session), "jupyter" (a notebook
        #: kernel), "cellucid-serve" (``cellucid serve``), "cellucid-replay"
        #: (:func:`cellucid.replay`), "cellucid-mcp" (``cellucid mcp --open``); set by what opens it
        #: (:func:`serve_anndata`, :class:`AnnDataViewer`, the CLI).
        self.runtime = "python"
        #: Whether the page this server opens holds a viewer channel of its
        #: own (``serve_anndata`` and ``cellucid serve`` set it): its address
        #: carries the viewer's id and token, and the viewer is published to
        #: agent apps on this computer (``cellucid mcp``). A notebook viewer's
        #: server leaves it off: :class:`AnnDataViewer` holds the channel.
        self.viewer_channel = False
        #: The token of the viewer's page and what answers it of a path of this
        #: computer (:meth:`cellucid._datasets_beside.DatasetsBeside.at`), where
        #: the page may read other datasets than its own; None: it reads none.
        self.dataset_at: tuple[str, Callable[[str], dict[str, str]]] | None = None
        self._host_viewer: _HostViewer | None = None

        try:
            self._prepare(
                data,
                given_id,
                given_name,
                latent_key=latent_key,
                var_gene_id_column=var_gene_id_column,
                normalize_embeddings=normalize_embeddings,
                centroid_min_points=centroid_min_points,
                obs_keys=obs_keys,
                embedding_defaults=embedding_defaults,
                knn_key=knn_key,
                expression_source=expression_source,
                vector_field_default=vector_field_default,
                modality=modality,
            )
        except BaseException:
            self._closed = True
            self._release_store()
            raise

    def _resolve_identity(
        self,
        given_id: str | None,
        given_name: str | None,
        declared: tuple[object, object],
        *,
        name: str,
        id_label: str,
    ) -> None:
        """Name the dataset: as given, else as ``uns['cellucid']`` declares it,
        else as cellucid-r does (``.serve_object``, ``.serve_path``).

        ``name``: what the dataset is called when nothing names it (a file's
        name, or ``AnnData (2,638 cells)`` for an object); ``id_label``: what
        its id is made from (:func:`_label_id`; a file's name without its
        extension). An id made so is said in one line, with how to set it:
        community annotations go by it.
        """
        declared_id, declared_name = declared
        if given_id is None and declared_id is not None:
            given_id = _require_dataset_id(declared_id, label="uns['cellucid']['id']")
        if given_name is None and declared_name is not None:
            given_name = _require_dataset_name(declared_name, label="uns['cellucid']['name']")
        if given_name is None:
            given_name = _require_dataset_name(name, label="dataset_name")
        if given_id is None:
            given_id = _label_id(id_label)
            if not self.quiet:
                print_detail(
                    "Dataset id",
                    f"{given_id} (community annotations go by it; name it with dataset_id=, "
                    "--dataset-id on the command line, or uns['cellucid']['id'])",
                )
        self.dataset_id = given_id
        self.dataset_name = given_name

    def _prepare(
        self,
        data: str | Path | anndata.AnnData | mudata.MuData,
        given_id: str | None,
        given_name: str | None,
        **choices: Any,
    ) -> None:
        quiet = self.quiet
        if data is NO_DATASET:
            self._served = _ServedStore("", "", "file")
            self.contents: AnnDataContents | None = None
            self.defaults: dict[str, Any] = {}
            self.server_info = self._information(None, None)
            return
        if not quiet:
            print_step(1, 4, "Detecting format")
        if isinstance(data, str | Path):
            store = classify_anndata_path(data)
            if not quiet:
                print_detail("Path", str(store.path))
                print_detail("Format", _describe_layout(store))
            self._resolve_identity(
                given_id,
                given_name,
                # A field the caller names is not needed from the store: one
                # that cannot be read there is left out (cellucid-r alike).
                read_cellucid_identity(
                    store,
                    named=[
                        field
                        for field, given in (("id", given_id), ("name", given_name))
                        if given is not None
                    ],
                ),
                name=store.path.name,
                id_label=_file_label(store.path),
            )
            # Every HDF5 and Zarr format is served through the store in
            # priority order when the browser cannot decode one of its
            # codecs: the kernel decodes each chunk it is asked for.
            undecodable = browser_undecodable(store)
            if undecodable and not quiet:
                shown = ", ".join(undecodable[:3])
                more = f" and {len(undecodable) - 3} more" if len(undecodable) > 3 else ""
                print_detail("Browser cannot decode", f"{shown}{more}")
            if store.kind in ANNDATA_KINDS:
                self._serve_anndata_file(store, undecodable=bool(undecodable))
            elif store.kind in PRIORITY_SOURCE_KINDS:
                self._serve_foreign_file(store, undecodable=bool(undecodable))
            else:
                # Read once from the start by the browser (an R object, a
                # MatrixMarket folder), or in place (a SpatialData store, one
                # of whose tables is asked for there): served as it is.
                _require_own_files(store)
                self._served = _ServedStore(_route_name(store, self.dataset_id), store.kind, store.layout, store=store)
        else:
            import anndata as ad

            mudata = is_mudata(data)
            if not mudata and not isinstance(data, ad.AnnData):
                raise ArgumentError(
                    "argument-data-type",
                    "data must be a path to a file or folder Cellucid reads, or an AnnData "
                    f"or MuData object; got {type(data).__name__}."
                )
            if not quiet:
                print_detail("Source", f"in-memory {'MuData' if mudata else 'AnnData'}")
                print_detail(
                    "Format",
                    f"a {'MuData ' if mudata else ''}Zarr store in priority order, made as the browser reads it",
                )
            uns = data.uns  # type: ignore[union-attr]
            declared = uns.get("cellucid") if hasattr(uns, "get") else None
            noun = "MuData" if mudata else "AnnData"
            label = f"{noun} ({data.n_obs:,} {plural(data.n_obs, 'cell')})"  # type: ignore[union-attr]
            self._resolve_identity(
                given_id,
                given_name,
                (declared.get("id"), declared.get("name")) if isinstance(declared, Mapping) else (None, None),
                name=label,
                id_label=label,
            )
            from ._served_store import PriorityStore

            # A malformed obs_keys is refused with the launch choices (below).
            named = choices["obs_keys"]
            obs_keys = named if isinstance(named, Sequence) and not isinstance(named, str | bytes) else None
            of_object = PriorityStore.of_mudata if mudata else PriorityStore.of_anndata
            self._serve_priority(of_object(data, cache_bytes=self.cache_bytes, obs_keys=obs_keys))  # type: ignore[arg-type]
        if not quiet:
            print_success("Format detected")
        served = self._served
        self.data_format = served.kind

        if not quiet:
            print_step(2, 4, "Reading metadata")
        # None for a format only the browser reads (an R object, a
        # MatrixMarket folder): what it holds is learned when the browser
        # opens it, and the launch choices are checked then.
        if served.priority is not None:
            contents: AnnDataContents | None = served.priority.contents()
        else:
            assert served.store is not None
            contents = read_anndata_contents(served.store)
        if contents is not None and contents.n_obs <= 0:
            noun = "MuData" if served.kind in MUDATA_KINDS else "AnnData"
            raise ArgumentError("argument-cells-none", f"{noun} datasets must contain at least one observation")
        self.contents = contents
        if not quiet:
            self._print_contents()
            print_success("Metadata read")

        if not quiet:
            print_step(3, 4, "Checking launch choices")
        self.defaults = launch_defaults(contents, **choices)
        if "geneIdColumn" in self.defaults and not isinstance(data, str | Path):
            # An object's column is read here; a file's when the browser opens it.
            opened: Any = data
            if is_mudata(data):
                opened = opened.mod[self.defaults.get("modality") or default_modality(list(opened.mod))]
            named_genes((opened.raw if self.defaults.get("expression") == "raw/X" else opened).var, self.defaults["geneIdColumn"])
        generated = (
            consolidated_zarr_metadata(served.store)
            if served.store is not None and served.layout == "folder" and served.store.files is None
            else None
        )
        if not quiet:
            for name, value in self.defaults.items():
                print_detail(name, str(value))
            if generated is not None:
                print_detail("Consolidated metadata", f"built in memory ({generated[0]})")
            print_success("Launch choices checked")
        if generated is not None:
            self._served = replace(
                served,
                generated_metadata=generated,
                generated_etag=f'"{hashlib.sha256(generated[1]).hexdigest()[:32]}"',
            )

        self.server_info = self._information(served.kind, contents)

    def _information(self, kind: str | None, contents: AnnDataContents | None) -> dict[str, Any]:
        """``/_cellucid/info``: the server and what it serves; ``format`` is null where it serves no dataset."""
        from . import __version__

        return {
            "version": __version__,
            "type": "anndata",
            "format": kind,
            "host": self.host,
            "port": self.port,
            # Null when only the browser can read the data (see above).
            "n_cells": None if contents is None else contents.n_obs,
            "n_genes": None if contents is None else contents.n_vars,
            # The program serving the viewer, which the viewer names: set
            # from ``runtime`` when the server starts.
            "runtime": self.runtime,
        }

    def _serve_anndata_file(self, store: AnnDataStore, *, undecodable: bool) -> None:
        """Serve an AnnData file: as it is when it is in priority order, else in priority order.

        A file in priority order whose codecs the browser cannot decode is
        served through the store in priority order too (in its own order),
        which decodes it on the kernel. A layout before anndata 0.8 is
        served as it is (the browser reads it), or, with such a codec, read
        by anndata into memory first.
        """
        from ._served_store import PriorityStore, file_order

        order = file_order(store)
        if order == "priority" and not undecodable or order == "older" and not undecodable:
            self._served = _ServedStore(_route_name(store, self.dataset_id), store.kind, store.layout, store=store)
            if not self.quiet:
                print_detail(
                    "Serving",
                    "as it is (cells in priority order)" if order == "priority" else "as it is",
                )
            return
        if order == "older":
            priority = PriorityStore.of_anndata(read_into_memory(store), cache_bytes=self.cache_bytes)
        else:
            priority = PriorityStore.of_file(store, cache_bytes=self.cache_bytes)
        if not self.quiet:
            print_detail(
                "Serving",
                "a Zarr store "
                + ("decoded on the kernel" if order == "priority" else "in priority order")
                + ", made as the browser reads it",
            )
        self._serve_priority(priority)

    def _serve_foreign_file(self, store: AnnDataStore, *, undecodable: bool) -> None:
        """Serve a MuData, Loom or Cell Ranger file in priority order (as the browser presents it).

        A MuData file in priority order already (``prepare()``'s) is served
        as it is, unless the browser cannot decode one of its codecs.
        """
        from ._served_store import PriorityStore, file_order

        if store.kind in MUDATA_KINDS:
            if file_order(store) == "priority" and not undecodable:
                self._served = _ServedStore(_route_name(store, self.dataset_id), store.kind, store.layout, store=store)
                if not self.quiet:
                    print_detail("Serving", "as it is (cells in priority order)")
                return
            priority = PriorityStore.of_mudata_file(store, cache_bytes=self.cache_bytes)
        elif store.kind == "loom":
            priority = PriorityStore.of_loom(store, cache_bytes=self.cache_bytes)
        else:
            priority = PriorityStore.of_cell_ranger(store, cache_bytes=self.cache_bytes)
        if not self.quiet:
            what = "a MuData Zarr store" if priority.layout == "mudata" else "a Zarr store"
            print_detail("Serving", f"{what} in priority order, made as the browser reads it")
        self._serve_priority(priority)

    def _serve_priority(self, priority: PriorityStore) -> None:
        """Serve a store in priority order, saying what it leaves out; it is closed when the server stops or Python exits."""
        kind = "mudata-zarr" if priority.layout == "mudata" else "zarr"
        self._served = _ServedStore(f"{self.dataset_id}.zarr", kind, "folder", priority=priority)
        self._release = priority.close
        for note in priority.notes:
            say_note(note)

    def _print_contents(self) -> None:
        contents = self.contents
        if contents is None:
            print_detail("Contents", "read by the browser when it opens the data")
            return
        print_detail("Cells", f"{contents.n_obs:,}")
        print_detail("Genes", f"{contents.n_vars:,}")
        print_detail("obsm", ", ".join(sorted(contents.obsm)) or "none")
        print_detail("obs fields", f"{len(contents.obs_columns)}")
        print_detail("obsp", ", ".join(sorted(contents.obsp)) or "none")
        print_detail("layers", ", ".join(sorted(contents.layers)) or "none")

    def answer_request(
        self, method: str, path: str, range_header: str | None
    ) -> tuple[int, dict[str, str], bytes]:
        """Answer one request for the dataset as the HTTP handler does, without a socket.

        This is how a notebook widget's viewer reads the dataset
        (:mod:`cellucid.jupyter._widget`): the routes of
        :class:`AnnDataRequestHandler` but the viewer channel and the web
        build -- the documents (``_cellucid/health``, ``info``, ``datasets``,
        ``protocol``) and the store's bytes, one ``Range`` interval at a time
        (``206`` with ``Content-Range``, ``416`` for an interval the resource
        does not have). ``path`` is relative to the base address; ``method``
        is ``GET`` or ``HEAD``. Returns the status, the headers and the body
        (empty for ``HEAD``).
        """
        if method not in ("GET", "HEAD"):
            return 405, {"Content-Type": "text/plain"}, b"Only GET and HEAD are answered"
        try:
            return self._answer_read(unquote(urlparse(path).path).lstrip("/"), range_header, head_only=method == "HEAD")
        except Exception as error:
            return _failure_answer(error, path)

    def _answer_read(self, route: str, range_header: str | None, *, head_only: bool) -> tuple[int, dict[str, str], bytes]:
        """:meth:`answer_request`'s answer for one route; what it raises is answered there."""
        documents = {
            "_cellucid/health": self._health_document,
            "_cellucid/info": lambda: self.server_info,
            "_cellucid/datasets": self._datasets_document,
            "_cellucid/protocol": _protocol_capability_document,
        }
        if route in documents:
            try:
                document = documents[route]()
            except OSError as error:
                return _refusal_answer(404, "viewer-file-unreadable", _unreadable(error))
            body = json.dumps(document).encode("utf-8")
            headers = {"Content-Type": "application/json", "Content-Length": str(len(body))}
            return 200, headers, b"" if head_only else body
        resolved = (
            _resolve_store_route(self._served, route[len(ANNDATA_ROUTE_PREFIX) :])
            if route.startswith(ANNDATA_ROUTE_PREFIX)
            else None
        )
        if resolved is None:
            body = f"Not found: {route}".encode()
            return 404, {"Content-Type": "text/plain", "Content-Length": str(len(body))}, body
        try:
            file = None if not isinstance(resolved, Path) else open_shared(resolved)
        except OSError as error:
            return _unreadable_answer(PurePosixPath(route).name, error)
        try:
            if file is not None:
                size, etag = file_version(file.fileno())
            else:
                assert not isinstance(resolved, Path)
                size, etag = resolved[0].size, resolved[1]
            try:
                interval = parse_byte_range(range_header, size)
            except ValueError:
                body = b"Requested byte range is not satisfiable"
                return 416, {
                    "Content-Type": "text/plain",
                    "Content-Length": str(len(body)),
                    "Content-Range": f"bytes */{size}",
                    "Accept-Ranges": "bytes",
                }, body
            start, end = interval if interval is not None else (0, size - 1)
            length = 0 if size == 0 else end - start + 1
            headers = {
                "Content-Type": "application/octet-stream",
                "Content-Length": str(length),
                "Accept-Ranges": "bytes",
                "ETag": etag,
            }
            if interval is not None:
                headers["Content-Range"] = f"bytes {start}-{end}/{size}"
            status_code = 206 if interval is not None else 200
            if head_only or length == 0:
                return status_code, headers, b""
            if file is None:
                assert not isinstance(resolved, Path)
                # Only the bytes asked for are made (still being made: 503).
                data = resolved[0].read(start, start + length)
                # Bytes made while the file was written again are not answered.
                if self._served.priority is not None:
                    self._served.priority.require_unchanged()
                return status_code, headers, data
            file.seek(start)
            body = file.read(length)
            if len(body) != length:
                # The file shrank after its size was read.
                raise SourceChanged(f"{route} changed while it was read")
            return status_code, headers, body
        finally:
            if file is not None:
                file.close()

    @property
    def file_route(self) -> str:
        """The store's route, relative to the server's base URL."""
        suffix = "/" if self._served.layout == "folder" else ""
        return f"{ANNDATA_ROUTE_PREFIX}{self._served.route_name}{suffix}"

    def _datasets_document(self) -> dict[str, Any]:
        served = self._served
        if served.store is None and served.priority is None:
            return {"datasets": []}
        file: dict[str, Any] = {
            "url": self.file_route,
            "kind": served.kind,
            "layout": served.layout,
        }
        store = served.store
        if served.priority is not None and served.priority.version is not None:
            # What the browser computes on the store is found again by it.
            file["version"] = served.priority.version
        if store is not None and served.layout != "folder":
            # The file as it is now: its size, and the validator its bytes are
            # answered with, which names this version of it to the viewer
            # (what it keeps of the file is filed under it).
            file["size"], file["etag"] = path_version(store.path)
        elif store is not None and store.files is not None:
            # A browser cannot list a folder: its files, their exact sizes and validators.
            file["files"] = [
                {"path": name, "size": size, "etag": etag}
                for name, (size, etag) in ((name, path_version(store.path / name)) for name in store.files)
            ]
        return {
            "datasets": [
                {
                    "id": self.dataset_id,
                    "name": self.dataset_name,
                    "anndata": {"file": file, "defaults": dict(self.defaults)},
                }
            ]
        }

    def _health_document(self) -> dict[str, Any]:
        info = self.server_info
        return {
            "status": "ok",
            "type": "anndata",
            "version": info["version"],
            "format": info["format"],
            "n_cells": info["n_cells"],
            "n_genes": info["n_genes"],
        }

    def _release_store(self) -> None:
        release = self._release
        self._release = None
        if release is not None:
            release()

    @property
    def obs_names(self) -> pd.Index | None:
        """The served cells' obs names in their original order -- the order the
        viewer names cells in -- or None when this process cannot read them (a
        format only the browser reads).

        One source with what is served: a store made for an object or a file
        holds the names it took with the cells (an object's at show time,
        whatever is done to it after); a file served as it is gives the names
        it holds at the version it is served as, read again when it changes
        (a file prepared again to the same path)."""
        served = self._served
        if served.priority is not None:
            return served.priority.obs_names
        store = served.store
        if store is None or store.kind not in ANNDATA_KINDS | MUDATA_KINDS:
            return None
        version = _names_version(store)
        with self._names_lock:
            cached = self._names
            if cached is None or cached[0] != version:
                from .anndata_session._results import read_obs_names

                cached = (version, read_obs_names(store.path))
                self._names = cached
            return cached[1]

    @property
    def url(self) -> str:
        """Get the URL of the currently running server.

        A bind to every interface reports the loopback origin, because the
        wildcard is not an address anything can open. The addresses other
        machines use are reported separately by ``network_urls``.
        """
        if not self._running or self._server is None:
            raise ViewerError("viewer-not-running", "AnnDataServer URL is unavailable because the server is not running")
        if bind_host_is_wildcard(self.host):
            return loopback_origin_for_bind(self.host, self.port)
        return format_http_origin(self.host, self.port)

    def _viewer_query(self) -> str:
        host_viewer = self._host_viewer
        if host_viewer is None:
            return VIEWER_QUERY
        from urllib.parse import urlencode

        return "/?" + urlencode(
            {"viewer": "true", "viewerId": host_viewer.viewer_id, "viewerToken": host_viewer.viewer_token, "anndata": "true"}
        )

    def _browser_not_opened(self) -> str:
        """What a failed browser open says (the server then stops): the
        address without its token, since an error is logged and pasted."""
        return (
            f"Could not open the browser for {public_viewer_url(self.viewer_url)}. Serve "
            "with --no-browser (open_browser=False) and open the Viewer URL it prints."
        )

    @property
    def viewer_url(self) -> str:
        """Get the full URL to open the viewer: with its viewer channel's id
        and token when the server holds one (:attr:`viewer_channel`)."""
        return f"{self.url}{self._viewer_query()}"

    @property
    def network_urls(self) -> list[tuple[str, str]]:
        """Return the origins another machine can open, when any exist."""
        if not self._running or self._server is None:
            return []
        if not bind_host_is_wildcard(self.host):
            return []
        origin = machine_origin(self.port)
        if origin is None:
            return []
        return [("Machine URL:  ", origin), ("Viewer URL:   ", f"{origin}{self._viewer_query()}")]

    def start(self, blocking: bool = True):
        """Start this single-use server."""
        if type(blocking) is not bool:
            raise ArgumentError("argument-flag", "blocking must be a boolean")
        if self._running:
            raise ViewerError("viewer-running", "Server is already running.")
        if self._started or self._closed:
            raise ViewerError(
                "viewer-single-use",
                "AnnDataServer is single-use and has been closed. Create a new server instance."
            )
        self._started = True

        try:
            if not self.quiet:
                print_step(4, 4, "Starting server")

            if self.serve_web_ui:
                from .web_cache import (
                    WEB_APP_KEPT_NOTICE,
                    WEB_APP_UNKEPT_NOTICE,
                    ensure_web_ui_cached,
                )

                if not self.quiet:
                    print_detail(
                        "Web app",
                        f"checking the copy of {self.web_source_url}",
                    )
                self.web = ensure_web_ui_cached(
                    cache_dir=self.web_cache_dir,
                    source_url=self.web_source_url,
                    force=True,
                    show_progress=not self.quiet,
                )
                if self.web.unreachable is not None:
                    # Said even when quiet, as the R package says it: the app is
                    # the kept build, not what the source publishes now.
                    console_print(
                        "      "
                        + WEB_APP_KEPT_NOTICE.format(
                            source=self.web.source_url, reason=self.web.unreachable, build_id=self.web.build_id
                        )
                    )
                elif not self.quiet:
                    print_success("Web app ready")
                if self.web.unkept is not None:
                    console_print("      " + WEB_APP_UNKEPT_NOTICE.format(cache_dir=self.web.cache_dir, reason=self.web.unkept))

            self._server = self._bind()
            self.port = require_server_port(self._server.server_address[1])
            if browsers_refuse(self.port):
                # Said even when quiet: the address given is one that browsers refuse.
                console_print("      " + refused_port_notice(self.port))
            self.server_info["port"] = self.port
            self.server_info["runtime"] = self.runtime
            # The documents name the bound port, so they are built after binding.
            self._server.RequestHandlerClass = self._handler()
            self._running = True
            if self.viewer_channel:
                self._host_viewer = _HostViewer(self)

            if not self.quiet:
                print_success("Server ready")
                print_server_banner(
                    self.url,
                    self.viewer_url,
                    network_urls=self.network_urls,
                )

            if blocking:
                if self.open_browser and webbrowser.open(self.viewer_url) is not True:
                    raise ViewerError("viewer-browser", self._browser_not_opened())
                self._serving = True
                try:
                    self._server.serve_forever()
                finally:
                    self._serving = False
                self._finish_serving()
            else:
                self._serve_entered = threading.Event()
                self._thread = threading.Thread(
                    target=self._serve_in_background,
                    daemon=True,
                )
                self._thread.start()
                self._serve_entered.wait()
                if self.open_browser and webbrowser.open(self.viewer_url) is not True:
                    raise ViewerError("viewer-browser", self._browser_not_opened())
        except BaseException:
            self._rollback_failed_start(shutdown=self._thread is not None)
            raise

    def _bind(self) -> CellucidThreadingHTTPServer:
        """Bind ``port``; with ``next_free_port``, the next free port when it is taken.

        A notebook viewer asks for the default port, the only local origin
        Google sign-in accepts, and takes the next free one when another
        viewer holds it (as cellucid-r's ``cellucid_view()`` does), saying so.
        One that browsers refuse is passed over.
        """
        import errno

        port = self.port
        while True:
            try:
                return CellucidThreadingHTTPServer((self.host, port), self._handler())
            except OSError as error:
                taken = error.errno in (errno.EADDRINUSE, errno.EACCES) or getattr(error, "winerror", None) == 10013
                if self.next_free_port and taken and 0 < port < 65535:
                    port += 1
                    while browsers_refuse(port):
                        port += 1
                    continue
                refusal = bind_refusal(error, self.host, port, spelled=_argument_spelling)
                if refusal is None:
                    raise
                code, said = refusal
                raise ServerBindError(code, error.errno, said) from error

    def _handler(self) -> Any:
        return partial(
            AnnDataRequestHandler,
            served=self._served,
            server_info=dict(self.server_info),
            health=self._health_document(),
            datasets=self._datasets_document,
            web=self.web,
            allowed_hosts=self.allowed_hosts,
            dataset_at=self.dataset_at,
        )

    def _serve_in_background(self) -> None:
        """Run the bound server and retain an exact asynchronous failure."""
        self._serving = True
        self._serve_entered.set()
        serving_error: BaseException | None = None
        try:
            server = self._server
            if server is None:
                raise ViewerError("viewer-not-running", "AnnDataServer lost its bound HTTP server before serving")
            server.serve_forever()
        except BaseException as error:
            serving_error = error
        finally:
            self._serving = False
            try:
                self._finish_serving()
            except BaseException as cleanup_error:
                if serving_error is None:
                    serving_error = cleanup_error
                else:
                    logger.exception(
                        "AnnData server cleanup also failed after its serving loop failed"
                    )
        self._background_error = serving_error
        if serving_error is not None:
            logger.error(
                "AnnData background server failed",
                exc_info=(
                    type(serving_error),
                    serving_error,
                    serving_error.__traceback__,
                ),
            )

    def _close_host_viewer(self) -> None:
        host_viewer, self._host_viewer = self._host_viewer, None
        if host_viewer is not None:
            host_viewer.close()

    def _finish_serving(self) -> None:
        """Close the socket and release what serving held (a served store's scratch folder) after serving ended."""
        self._close_host_viewer()
        self._running = False
        server = self._server
        self._server = None
        self._closed = True
        try:
            if server is not None:
                server.server_close()
        finally:
            self._release_store()

    def _rollback_failed_start(self, *, shutdown: bool) -> None:
        """Rollback acquired resources without replacing the startup exception."""
        self._close_host_viewer()
        self._running = False
        server = self._server
        if server is not None and shutdown and self._serving:
            try:
                server.shutdown()
            except BaseException:
                logger.exception("Failed to shut down the AnnData server after startup failed")
        if server is not None:
            try:
                server.server_close()
            except BaseException:
                logger.exception("Failed to close the AnnData socket after startup failed")
        thread = self._thread
        if thread is not None and thread is not threading.current_thread() and thread.is_alive():
            thread.join()
        self._server = None
        self._thread = None
        self._serving = False
        self._release_store()
        self._closed = True

    def start_background(self):
        """Start the server in a background thread."""
        self.start(blocking=False)

    def stop(self):
        """Stop the server and release what it held (a served store's scratch folder)."""
        self._close_host_viewer()
        self._running = False
        failures: list[BaseException] = []
        server = self._server
        thread = self._thread

        if server is not None and self._serving:
            try:
                server.shutdown()
            except BaseException as error:
                failures.append(error)
        if server is not None:
            try:
                server.server_close()
            except BaseException as error:
                failures.append(error)
        self._server = None

        if thread is not None and thread is not threading.current_thread() and thread.is_alive():
            thread.join()
        self._thread = None
        self._serving = False
        self._release_store()
        self._closed = True

        if not self.quiet:
            console_print("AnnData server stopped")
        if failures:
            details = "; ".join(f"{type(error).__name__}: {error}" for error in failures)
            raise ViewerError("viewer-shutdown", f"AnnData server shutdown failed: {details}") from failures[0]

    def is_running(self) -> bool:
        """Check if the server is running."""
        return self._running

    def wait(self):
        """Wait for the server to stop."""
        thread = self._thread
        if thread is not None:
            try:
                thread.join()
            except BaseException:
                self.stop()
                raise
        if self._background_error is not None:
            raise self._background_error


def serve_anndata(
    data: str | Path | anndata.AnnData | mudata.MuData,
    port: int = DEFAULT_PORT,
    host: str = DEFAULT_HOST,
    open_browser: bool = True,
    quiet: bool = False,
    *,
    latent_key: str | None = None,
    var_gene_id_column: str | None = None,
    normalize_embeddings: bool | None = None,
    centroid_min_points: int | None = None,
    dataset_name: str | None = None,
    dataset_id: str | None = None,
    obs_keys: Sequence[str] | None = None,
    embedding_defaults: Mapping[str, EmbeddingKeySpec] | None = None,
    knn_key: str | None = None,
    expression_source: str | None = None,
    vector_field_default: str | None = None,
    modality: str | None = None,
    serve_web_ui: bool = True,
    web_source_url: str = CELLUCID_WEB_URL,
    web_cache_dir: str | Path | None = None,
    allowed_hosts: Sequence[str] | None = None,
    cache_bytes: int | None = None,
) -> AnnDataServer:
    """
    Serve a dataset (a file, a folder, an AnnData or MuData object) to the viewer, which reads it itself.

    The viewer reads the data in place with range requests where the format
    allows it (only what a view needs is transferred), and once from the
    start for an R object or a MatrixMarket folder; nothing is converted
    first.

    The page it opens (the printed Viewer URL, which carries the viewer's id
    and token) holds a viewer channel, so an agent app on this computer can
    work in it through ``cellucid mcp``: once agent access is on (``cellucid
    mcp`` has run on this computer), the viewer is published to agents here;
    until then nothing is written for them. The bare
    ``/?anndata=true`` address opens the same dataset without a channel.

    Parameters
    ----------
    data : str, Path, AnnData or MuData
        A file or folder in any format Cellucid reads (``.h5ad``, AnnData
        Zarr folder or ``.zip``, ``.h5mu``, MuData Zarr, ``.loom``, a 10x
        ``.h5`` file or ``outs/`` folder, a Xenium output folder, a SpatialData store, a
        MatrixMarket folder, ``.rds``/``.rda``/``.RData``, gzipped or not), or an AnnData or MuData
        object. A leading ``~`` in a path is expanded to the user's home
        directory. An AnnData or MuData object, and an AnnData, MuData, Loom
        or 10x file not in priority order, are served as a Zarr store in
        priority order, made as the viewer reads it from a snapshot taken
        when the server starts; no copy of an object is written as a file.
    port : int
        Port to serve on (default: 8765).
    host : str
        Host to bind to (default: 127.0.0.1).
    open_browser : bool
        Whether to open browser (default: True).
    quiet : bool
        Suppress info messages.
    latent_key : str, optional
        ``obsm`` array (a latent space such as scVI or PCA) the viewer's outlier
        filter measures in, instead of the store's own
        ``uns['cellucid']['defaults']['latentKey']``. The viewer reads the
        outlier quantiles the store holds for it, or computes them on first use.
    var_gene_id_column : str, optional
        Exact column in ``var`` (``raw.var`` with ``expression_source="raw"``)
        whose values name the genes. If None, genes are named by the index.
    normalize_embeddings : bool, optional
        Whether the viewer scales embeddings into its coordinate range.
    centroid_min_points : int, optional
        The fewest cells a category needs to get outlier quantiles (10 when
        None).
    dataset_name : str, optional
        Exact non-empty human-readable name without surrounding whitespace or
        control characters. Unicode is preserved. Defaults to
        ``uns['cellucid']['name']``, else the file's name, or
        ``AnnData (<n> cells)`` for an object.
    dataset_id : str, optional
        Portable 1-180 byte ASCII identifier beginning with a letter or digit
        and otherwise using only letters, digits, ``.``, ``_``, or ``-``; it
        cannot end in ``.`` or use a Windows device name. Defaults to
        ``uns['cellucid']['id']``, else made from the file's name without its
        extension, or from the object's label (``AnnData (N cells)``) (said in one line).
    obs_keys : sequence of str, optional
        Exact ``obs`` columns the viewer shows, in this order; after them it
        shows the ``obs`` columns Cellucid writes into the data later (a copy,
        an apply, a save into the folder, a pull). If None, every column is
        shown.
    embedding_defaults : mapping, optional
        The embedding of a dimension slot, overriding the default for that
        slot: ``{"2d": "X_tsne"}`` reads the first two columns of
        ``obsm['X_tsne']``, and ``{"2d": ("X_pca", [2, 0])}`` reads the 0-based
        columns named.
    knn_key : str, optional
        The ``obsp`` matrix the viewer draws as the neighbor graph, usually
        ``"connectivities"``; read only when a view draws it.
    expression_source : str, optional
        Where gene expression is read: ``"X"``, ``"raw"`` or
        ``"layer:<name>"``; None follows the viewer's default rule.
    vector_field_default : str, optional
        The vector field the overlay opens on: ``<field>`` of an obsm array
        ``<field>_<basis>`` drawn over ``X_<basis>``, one of whose embeddings
        is shown when the store opens (as for ``AnnDataServer``).
    modality : str, optional
        The modality a multimodal dataset opens on (as for ``AnnDataServer``).
    serve_web_ui : bool
        Serve the web app, the build its address publishes now, its files with
        the cross-origin isolation headers a host of the app sends (a viewer
        in a browser tab at a loopback address is cross-origin isolated); the
        data routes carry none.
    web_source_url : str
        Origin publishing the web asset inventory.
    web_cache_dir : str or Path, optional
        The folder that keeps the web app on this computer.
    allowed_hosts : sequence of str, optional
        Extra ``Host`` names this server answers to, needed only behind a
        reverse proxy such as ``jupyter-server-proxy``. Each entry is one bare
        DNS name or IP literal — no port, no scheme, no wildcard — and is
        matched on any port.
    cache_bytes : int, optional
        What a store served in priority order (an object, or a file not in
        priority order) keeps of what it makes, in bytes, least recently used
        first out: the genes it renumbered and sorted for the chunks it
        answers. None keeps a 64th of the memory this process may use (256 MiB on a 16 GB
        machine), at most the share the web app gives its decoded chunks, and
        cellucid-r's ``cache_bytes`` keeps; 0 keeps nothing (each gene is made
        again when it is read again).

    Returns
    -------
    AnnDataServer
        The server, after it stops (``start`` blocks until then).

    Example
    -------
    >>> from cellucid import serve_anndata
    >>> serve_anndata(
    ...     "/path/to/data.h5ad",
    ...     dataset_name="Example",
    ...     dataset_id="example",
    ... )

    >>> # Or an in-memory AnnData
    >>> import anndata as ad
    >>> adata = ad.read_h5ad("data.h5ad")
    >>> serve_anndata(
    ...     adata,
    ...     dataset_name="Example",
    ...     dataset_id="example",
    ... )
    """
    return _serve_viewer(
        python_host_runtime(),
        data=data,
        port=port,
        host=host,
        open_browser=open_browser,
        quiet=quiet,
        latent_key=latent_key,
        var_gene_id_column=var_gene_id_column,
        normalize_embeddings=normalize_embeddings,
        centroid_min_points=centroid_min_points,
        dataset_name=dataset_name,
        dataset_id=dataset_id,
        obs_keys=obs_keys,
        embedding_defaults=embedding_defaults,
        knn_key=knn_key,
        expression_source=expression_source,
        vector_field_default=vector_field_default,
        modality=modality,
        serve_web_ui=serve_web_ui,
        web_source_url=web_source_url,
        web_cache_dir=web_cache_dir,
        allowed_hosts=allowed_hosts,
        cache_bytes=cache_bytes,
    )


def python_host_runtime() -> str:
    """What a viewer this Python process opens names itself by
    (``/_cellucid/info``'s ``runtime``): "jupyter" in a notebook kernel,
    "python" in any other Python."""
    from .jupyter._viewer import _detect_jupyter_context

    return "jupyter" if _detect_jupyter_context()["in_jupyter"] else "python"


def _serve_viewer(runtime: str, **options: Any) -> AnnDataServer:
    """Serve a dataset whose page holds a viewer channel of its own, named
    ``runtime`` -- :func:`serve_anndata` (its caller's Python) and ``cellucid
    serve`` ("cellucid-serve") -- and block until it stops."""
    server = AnnDataServer(**options)
    # Its page holds a viewer channel: agent apps on this computer can drive it.
    server.viewer_channel = True
    server.runtime = runtime
    server.start()
    return server
