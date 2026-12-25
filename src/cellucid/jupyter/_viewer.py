"""
The viewer's Python side: :class:`AnnDataViewer` and :func:`show_anndata`.

:class:`AnnDataViewer` is the viewer API -- hooks, the event log that
``wait_for_event`` reads, ``viewer.state``, session capture, the actions (one
method per action of the catalog, ``_actions_generated.py``, and
:meth:`~AnnDataViewer.act`), shutdown -- and, on its own, a viewer in a browser tab: it
starts a :class:`cellucid.anndata_server.AnnDataServer` that hands the
AnnData store to the page (read in place with range requests; an in-memory
AnnData, or an AnnData, MuData, Loom or 10x file not in priority order, as a
store in priority order made as the page reads it) and serves the page and its
WebSocket channel. In a notebook, :func:`show_anndata` returns a
:class:`cellucid.jupyter.Widget` instead: the same API, shown in the cell's
output and reached through the notebook's own connection
(:mod:`cellucid.jupyter._widget`).

The module also owns the bridge to the viewer channel in
:mod:`cellucid._viewer_channel` (:func:`_register_viewer_for_messages`) and
the session's running viewers: :func:`viewers` lists them, and
:func:`stop_all` stops them, at interpreter exit too.
"""

from __future__ import annotations

import atexit
import base64
import contextlib
import copy
import hashlib
import html
import json
import logging
import os
import secrets
import threading
import time
import warnings
import weakref
from collections import deque
from collections.abc import Callable, Iterator, Mapping, Sequence
from functools import partial
from pathlib import Path
from typing import TYPE_CHECKING, Any, ClassVar

import numpy as np
import pandas as pd

from .._addresses import CELLUCID_WEB_URL, DEFAULT_PORT
from .._agent_endpoint import publish_viewer, withdraw_viewer
from .._agent_link import ViewerAgentPort
from .._cell_names import unique_cell_names
from .._console import console_print
from .._contracts import ArgumentError, ViewerError, _require_dataset_id, _require_dataset_name
from .._plural import plural
from .._saved_file import SavedFile
from .._server_base import (
    _web_cache_dir,
    public_viewer_url,
    require_allowed_hosts,
    require_server_port,
)
from .._uns_copies import copied_rows
from .._viewer_channel import (
    cancel_session_bundle_request,
    register_event_callback,
    register_session_bundle_request,
    send_viewer_command,
    unregister_event_callback,
    viewer_is_connected,
)
from ..anndata_session._primitives import RoundTripError
from ..anndata_session._results import (
    PullSummary,
    Selection,
    ViewerResult,
    _gene_sets_of,
    apply_results,
    embedding_push_params,
    field_push_params,
    graph_push_params,
    push_matched_by,
    read_obs_names,
)
from ..data_mapping import EmbeddingKeySpec
from ._actions import (
    action_params,
    cell_positions,
    file_to_save,
    is_picture,
    require_action,
    tool_name,
)
from ._actions_generated import ViewerActions
from ._history import LiveHistory, LoadSessionRequest
from ._hooks import HOOK_EVENTS, HookCallback, HookRegistry, ViewerState
from ._notices import ANSWER_NOT_SENT, Notice, say
from ._wire import (
    _ACTION_UNRECORDED,
    _AGENT_EVENT_TYPES,
    _require_client_server_url,
    _require_debug_dataset_list,
    _require_frontend_message,
    _require_inbound_jupyter_event,
)

if TYPE_CHECKING:
    import anndata
    import mudata

    from ..anndata_server import AnnDataServer
    from ..session import CellucidSession
    from ._widget import Widget

logger = logging.getLogger("cellucid.jupyter")

# The public method that sends each command, used to report a `command_error`
# in the notebook's own vocabulary: a viewer failure is far easier to act on
# when it names the call that caused it rather than the wire type. Every
# command of `_wire._COMMAND_TYPES` must appear here, and every value must name a
# real `AnnDataViewer` method; both are asserted by the contract tests. A
# failed `action` is named by its own method (`viewer.color_by(...)`).
_COMMAND_PYTHON_CALLERS: dict[str, str] = {
    "ping": "viewer.debug_connection()",
    "debug_snapshot": "viewer.debug_connection()",
    "requestSessionBundle": "viewer.request_session()",
    "take_files": "viewer.act(..., save_to=...)",
    "freeze": "viewer.stop()",
    "action": "viewer.act(...)",
    "load_session": "viewer.load_session(...)",
    # An agent app's commands (`cellucid mcp`): their failures reach the
    # agent that sent them (`ViewerAgentPort.command_failed`), never a notice.
    "agent_list": "cellucid mcp",
    "agent_call": "cellucid mcp",
    "agent_cancel": "cellucid mcp",
    "agent_answer": "cellucid mcp",
}

# How many recent `command_error` payloads `debug_connection()` reports. The
# event log itself is already bounded; this keeps one diagnostic key readable.
_DEBUG_COMMAND_ERROR_LIMIT = 10


#: The running viewers by viewer id, the first started first (:func:`viewers`).
#: It holds them until they stop: a viewer whose variable is gone still serves
#: its data, on its port, so it stays one that can be listed and stopped.
_running_viewers: dict[str, AnnDataViewer] = {}


def _detect_jupyter_context() -> dict:
    """Detect the Jupyter environment context."""
    context = {
        "in_jupyter": False,
        "notebook_type": None,  # 'jupyter', 'jupyterlab', 'colab', 'vscode'
        "kernel_id": None,
        "can_iframe": True,
        "preferred_display": "iframe",
    }

    try:
        from IPython import get_ipython

        ipython = get_ipython()
        if ipython is None:
            return context

        # Check if we're in a notebook environment
        if hasattr(ipython, "kernel"):
            context["in_jupyter"] = True

            # Try to detect specific environment
            if "google.colab" in str(type(ipython)):
                context["notebook_type"] = "colab"
            elif "VSCODE_PID" in os.environ:
                context["notebook_type"] = "vscode"
            elif "JPY_PARENT_PID" in os.environ:
                context["notebook_type"] = "jupyterlab"
            else:
                context["notebook_type"] = "jupyter"

            # Get kernel ID if available
            if hasattr(ipython.kernel, "session"):
                context["kernel_id"] = ipython.kernel.session.session

    except ImportError:
        pass

    return context


def _execution_count() -> int | None:
    """The running notebook cell's execution count; None outside IPython."""
    try:
        from IPython import get_ipython
    except ImportError:
        return None
    shell = get_ipython()
    return None if shell is None else getattr(shell, "execution_count", None)


#: The viewers each notebook cell showed in its last run: by the cell's id
#: (the front end's ``cellId``), that run's execution count and the viewers.
_shown_by_cell: dict[str, tuple[int | None, list[weakref.ref[AnnDataViewer]]]] = {}
_shown_lock = threading.Lock()


def _cell_id() -> str | None:
    """The id of the notebook cell running now (JupyterLab, Notebook 7 and VS
    Code send it with each run), or None where the front end sends none."""
    try:
        from IPython import get_ipython
    except ImportError:
        return None
    shell = get_ipython()
    get_parent = getattr(shell, "get_parent", None)
    parent = get_parent() if callable(get_parent) else getattr(shell, "parent_header", None)
    metadata = parent.get("metadata") if isinstance(parent, dict) else None
    cell = metadata.get("cellId") if isinstance(metadata, dict) else None
    return cell if isinstance(cell, str) and cell else None


def claim_cell(viewer: AnnDataViewer) -> None:
    """``viewer`` is shown now, in a cell's output or as the address of its
    browser tab: a viewer shown before that it stands in place of is stopped,
    its served store released. A notebook would otherwise keep every re-run's
    data until the kernel ends, and an open tab would go on showing the data
    of an earlier run. cellucid-r's ``cellucid_view()`` keeps the same rule.

    A cell run again replaces its output: every viewer it showed in an earlier
    run, and no other cell shows, is stopped. Where no cell is known (a
    console, a script, a front end that sends no cell id), the viewers shown
    before of the same dataset id are, and a line says so. A viewer never
    shown (``auto_open=False``) stays."""
    cell = _cell_id()
    if cell is None:
        for old in viewers():
            if old is viewer or not old._displayed or old._served_dataset_id != viewer._served_dataset_id:
                continue
            old.stop()
            console_print(
                f"Stopped the earlier viewer of {viewer._served_dataset_id!r}: it was shown again. "
                "Viewers of different dataset_id stay side by side."
            )
        return
    count = _execution_count()
    with _shown_lock:
        previous = _shown_by_cell.get(cell)
        if previous is not None and previous[0] == count:
            previous[1].append(weakref.ref(viewer))
            replaced: list[AnnDataViewer] = []
        else:
            replaced = [old for old in (ref() for ref in (previous[1] if previous else [])) if old is not None and old is not viewer]
            _shown_by_cell[cell] = (count, [weakref.ref(viewer)])
        shown_elsewhere = {
            id(other) for key, (_, refs) in _shown_by_cell.items() if key != cell for other in (ref() for ref in refs) if other is not None
        }
    for old in replaced:
        if id(old) not in shown_elsewhere:
            old.stop()


class _EventWaiter:
    """One ``wait_for_event`` call: what it matches, and the event it was handed."""

    __slots__ = ("cell", "collected", "event", "matches", "payload")

    def __init__(self, matches: Callable[[str, dict[str, Any]], bool]) -> None:
        self.matches = matches
        self.event: str | None = None
        self.payload: dict[str, Any] | None = None
        # The notebook cell that asked (its execution count; None outside
        # IPython): an answer collected in a later cell is one that has not
        # come yet, not one that cannot come while the asking cell runs.
        self.cell: int | None = _execution_count()
        #: Whether a call took the event, or waits for it now: a refusal it
        #: takes is raised there, and said nowhere else (:mod:`._notices`).
        self.collected = False


class ActionError(RuntimeError):
    """The viewer did not apply an action: :attr:`reason` says why, in the
    viewer's words (a name that does not resolve names what does);
    :attr:`code` names the rule it broke (``"no-such-field"``, or a protocol
    rule such as ``"protocol-action-type"``) and :attr:`kind` the kind of
    refusal (``"no-target"``, ``"bad-params"``, ...), each None when the
    viewer named none. Tell refusals apart by ``code``, never by the words.

    One code is no refusal: ``"viewer-answer-not-sent"``, an action the viewer
    applied but, by a fault of its own, could not answer."""

    def __init__(
        self,
        action: str,
        request_id: str,
        reason: str,
        *,
        code: str | None = None,
        kind: str | None = None,
    ) -> None:
        super().__init__(
            f"The viewer applied {action}, but its answer could not be sent: {reason}"
            if code == ANSWER_NOT_SENT
            else f"The viewer did not apply {action}: {reason}"
        )
        self.action = action
        self.request_id = request_id
        self.reason = reason
        self.code = code
        self.kind = kind

    def __reduce__(self) -> tuple[Any, ...]:
        """How the error is copied and pickled (:class:`cellucid._refusal.CodedError`)."""
        made = partial(type(self), code=self.code, kind=self.kind)
        return made, (self.action, self.request_id, self.reason), self.__dict__


class ActionNotRecordedWarning(UserWarning):
    """A change the viewer answered without a step of its history, warned
    when its outcome is collected (:meth:`ActionRequest.result`):
    :attr:`unrecorded` says why (``"unchanged"``: it was so already;
    ``"retracted"``: it put back the step just before it, which was taken
    out; ``"off"``: the History settings leave this kind of change out;
    ``"paused"``: recording is paused; ``"elsewhere"``: another history was
    shown meanwhile; ``"no-history"``: the dataset's history has not
    started), and the message says it as a sentence. A read records no step
    by nature and never warns. Silence it with
    ``warnings.filterwarnings("ignore", category=ActionNotRecordedWarning)``.
    """

    def __init__(self, action: str, request_id: str, unrecorded: str) -> None:
        super().__init__(f"viewer.{tool_name(action)}(...): {_ACTION_UNRECORDED[unrecorded]}")
        self.action = action
        self.request_id = request_id
        self.unrecorded = unrecorded

    def __reduce__(self) -> tuple[Any, ...]:
        """How the warning is copied and pickled (:class:`cellucid._refusal.CodedError`)."""
        return type(self), (self.action, self.request_id, self.unrecorded), self.__dict__


class ActionNamesWarning(UserWarning):
    """What the viewer understood by a gene an action named otherwise than the
    data do, warned when its outcome is collected
    (:meth:`ActionRequest.result`): ``"PD-1" is "PDCD1" in this dataset.``, or
    that a name in a list is one of several genes and was not used.
    :attr:`said` holds the sentences. Silence it with
    ``warnings.filterwarnings("ignore", category=ActionNamesWarning)``.
    """

    def __init__(self, action: str, request_id: str, said: tuple[str, ...]) -> None:
        super().__init__(f"viewer.{tool_name(action)}(...): {' '.join(said)}")
        self.action = action
        self.request_id = request_id
        self.said = said

    def __reduce__(self) -> tuple[Any, ...]:
        """How the warning is copied and pickled (:class:`cellucid._refusal.CodedError`)."""
        return type(self), (self.action, self.request_id, self.said), self.__dict__


class ActionRequest:
    """One action sent to the viewer (:meth:`AnnDataViewer.act`, or the
    action's own method).

    The viewer answers it once: with its outcome -- a read's result -- and the
    history step it made (or why a change made none: :attr:`unrecorded`), or
    with why it did not apply it. ``done`` says whether the answer arrived;
    :meth:`result` returns it. Nothing has to collect a request: an action
    applies whether or not anyone waits for it.
    """

    def __init__(
        self, viewer: AnnDataViewer, request_id: str, action: str, waiter: _EventWaiter, file: SavedFile | None = None
    ) -> None:
        self._viewer = viewer
        self.request_id = request_id
        #: The action's dotted type (``color.by``).
        self.action = action
        self._waiter: _EventWaiter | None = waiter
        #: How a push was matched to the viewer's cells (:meth:`result` adds it to its outcome); None for any other action.
        self._matched: str | None = None
        self._file = file

    @property
    def done(self) -> bool:
        """Whether the viewer answered (with the outcome, or with why not)."""
        return self._waiter is not None and self._waiter.payload is not None

    @property
    def step(self) -> dict[str, Any] | None:
        """The history step the action made, ``{"id", "label"}``, once it was
        answered; None before, for a read, and for a change that changed
        nothing."""
        waiter = self._waiter
        if waiter is None or waiter.payload is None or waiter.event != "action_result":
            return None
        step = waiter.payload["step"]
        return None if step is None else dict(step)

    @property
    def unrecorded(self) -> str | None:
        """Why the action, a change, made no history step, once it was
        answered: ``"unchanged"`` (it was so already), ``"retracted"`` (it put
        back what the step just before it changed, and that step was taken
        out), ``"off"`` (the History settings do not record this kind of
        change), ``"paused"`` (recording is paused), ``"elsewhere"`` (another
        history was shown meanwhile) or ``"no-history"`` (the
        dataset's history has not started yet). None before the answer, when
        it made a step, and for an action that is no change (a read, a move
        of the history). :meth:`result` warns it
        (:class:`ActionNotRecordedWarning`)."""
        waiter = self._waiter
        if waiter is None or waiter.payload is None or waiter.event != "action_result":
            return None
        unrecorded: str | None = waiter.payload["unrecorded"]
        return unrecorded

    @property
    def said(self) -> tuple[str, ...]:
        """What the viewer understood by the names the action was given, a
        sentence each, once it was answered: a gene by another name of it
        (``"PD-1" is "PDCD1" in this dataset.``). Empty before the answer and
        for names the data have. :meth:`result` warns it
        (:class:`ActionNamesWarning`)."""
        waiter = self._waiter
        if waiter is None or waiter.payload is None or waiter.event != "action_result":
            return ()
        return tuple(waiter.payload["said"])

    def result(self, timeout: float | None = 60.0) -> Any:
        """
        The action's outcome, waiting up to ``timeout`` seconds for it (None:
        forever): a read's result (JSON: dicts, lists, text and numbers), a
        change's outcome (counts and names), or None. Asked with ``save_to``,
        it says where the file is: ``saved``, its path, in place of a
        picture's ``png``.

        Raises :class:`ActionError` with the viewer's reason when it did not
        apply the action, :class:`~cellucid.WriteError` when its file could
        not be written where ``save_to`` says, ``TimeoutError`` when no answer arrived in time,
        and :class:`~cellucid.ViewerError` when the viewer stopped or the request was
        canceled -- or, in a notebook widget, when the answer has not arrived
        yet: the viewer answers between cells, so collect it in a later cell.
        Warns :class:`ActionNotRecordedWarning` when the action, a change,
        made no history step (:attr:`unrecorded` says why: it was so already,
        recording is paused, ...), and :class:`ActionNamesWarning` when a gene
        was named otherwise than the data do (:attr:`said`); the outcome is
        returned all the same.
        """
        waiter = self._waiter
        if waiter is None:
            raise ViewerError("viewer-request-canceled", f"This {self.action} request was canceled.")
        self._viewer._await(waiter, timeout, f"Timed out waiting for the viewer's answer to {self.action}")
        assert waiter.payload is not None
        if waiter.event == "command_error":
            payload = waiter.payload
            if self._file is not None and self._file.failure is not None:
                raise self._file.failure
            raise ActionError(
                self.action, self.request_id, payload["reason"], code=payload["code"], kind=payload["kind"]
            )
        unrecorded = waiter.payload["unrecorded"]
        if unrecorded is not None:
            warnings.warn(ActionNotRecordedWarning(self.action, self.request_id, unrecorded), stacklevel=2)
        if self.said:
            warnings.warn(ActionNamesWarning(self.action, self.request_id, self.said), stacklevel=2)
        outcome = copy.deepcopy(waiter.payload["outcome"])
        return outcome if self._matched is None else {**outcome, "matched": self._matched}

    def cancel(self) -> None:
        """Stop waiting for the answer (the action itself is not withdrawn: the
        viewer may have applied it already); an answer that still arrives is
        dropped."""
        if self._waiter is None or self._waiter.payload is not None:
            return
        self._forget()
        self._waiter = None

    def _forget(self) -> None:
        viewer = self._viewer
        with viewer._event_cv:
            viewer._action_waiters.pop(self.request_id, None)
            viewer._action_types.pop(self.request_id, None)
            viewer._action_files.pop(self.request_id, None)

    def __repr__(self) -> str:
        state = "canceled" if self._waiter is None else "answered" if self.done else "waiting"
        return f"ActionRequest({self.action!r}, {state})"


class SessionRequest:
    """A session the viewer was asked for (:meth:`AnnDataViewer.request_session`).

    ``done`` says whether the viewer answered; :meth:`result` returns the
    session -- every history of its dataset, as a ``.cellucid-session`` file
    of format 5. A request that is never collected is withdrawn by
    :meth:`cancel`, or when the viewer stops.
    """

    def __init__(self, viewer: AnnDataViewer, request_id: str, waiter: _EventWaiter) -> None:
        self._viewer = viewer
        self.request_id = request_id
        self._waiter: _EventWaiter | None = waiter
        self._session: CellucidSession | None = None

    @property
    def done(self) -> bool:
        """Whether the viewer answered (with the session, or with why it could not)."""
        return self._session is not None or (self._waiter is not None and self._waiter.payload is not None)

    def result(self, timeout: float | None = 60.0) -> CellucidSession:
        """
        The session, waiting up to ``timeout`` seconds for it (None: forever).

        Returns the :class:`~cellucid.CellucidSession` (the same one on every
        call), read and checked whole. Raises ``TimeoutError`` when it did not
        arrive in time, and :class:`~cellucid.ViewerError` when the viewer could not capture
        it, with the ``code`` and ``kind`` the viewer named (``"viewer-session-refused"``
        where it named none) -- or, in a notebook widget, when it has not arrived yet:
        the viewer answers between cells, so collect it in a later cell.
        """
        from ..session import CellucidSession

        if self._session is not None:
            return self._session
        waiter = self._waiter
        if waiter is None:
            raise ViewerError("viewer-request-canceled", "This session request was canceled.")
        viewer = self._viewer
        viewer._await(waiter, timeout, "Timed out waiting for the session")
        self._finish()
        assert waiter.payload is not None
        if waiter.event == "command_error":
            refusal = waiter.payload
            raise ViewerError(
                refusal["code"] or "viewer-session-refused",
                "The viewer did not "
                + ("send the session it captured: " if refusal["code"] == ANSWER_NOT_SENT else "capture the session: ")
                + refusal["reason"],
                kind=refusal["kind"],
            )
        path = waiter.payload.get("path")
        if not path:
            raise ViewerError("viewer-session-not-kept", "The session arrived, but no file was kept for it")
        self._session = CellucidSession(Path(path))
        return self._session

    def cancel(self) -> None:
        """Withdraw the request; an answer that still arrives is dropped."""
        if self._waiter is None or self._session is not None:
            return
        self._finish()

    def _finish(self) -> None:
        waiter = self._waiter
        viewer = self._viewer
        with viewer._event_cv:
            if waiter in viewer._waiters:
                viewer._waiters.remove(waiter)
        if waiter is not None and waiter.payload is None:
            self._waiter = None
        if viewer._message_routing_registered:
            cancel_session_bundle_request(viewer._viewer_id, viewer._viewer_token, self.request_id)

    def __repr__(self) -> str:
        return f"SessionRequest(done={self.done})"


def _probe_served_store(url: str) -> dict[str, Any]:
    """What a served AnnData store answers the probe the viewer opens it with.

    ``HEAD`` for its size and identity, then one byte with ``Range``: a store
    the viewer can read answers ``206`` with ``Content-Range``. A Zarr folder
    is probed at its root metadata.
    """
    import urllib.error
    import urllib.request

    target = url
    if url.endswith("/"):
        # Zarr v2 consolidated metadata, else a v3 root.
        target = f"{url}.zmetadata"
        try:
            with urllib.request.urlopen(urllib.request.Request(target, method="HEAD"), timeout=2):
                pass
        except urllib.error.HTTPError as error:
            if error.code == 404:
                target = f"{url}zarr.json"
        except Exception:
            pass
    probe: dict[str, Any] = {"url": url, "probed": target}
    try:
        head = urllib.request.Request(target, method="HEAD")
        with urllib.request.urlopen(head, timeout=2) as response:
            probe["head"] = {
                "status": response.status,
                "content_length": response.headers.get("Content-Length"),
                "accept_ranges": response.headers.get("Accept-Ranges"),
                "etag": response.headers.get("ETag"),
            }
        ranged = urllib.request.Request(target, headers={"Range": "bytes=0-0"})
        with urllib.request.urlopen(ranged, timeout=2) as response:
            response.read()
            probe["range"] = {
                "status": response.status,
                "content_range": response.headers.get("Content-Range"),
            }
    except Exception as error:
        probe["error"] = str(error)
    return probe


class AnnDataViewer(ViewerActions):
    """
    Interactive viewer for AnnData objects, in a browser tab of its own.

    This machine serves the Cellucid page and the data, and the page talks
    back over a WebSocket; open :attr:`viewer_url` in a browser (in a
    notebook, :meth:`display` shows a link to it). The viewer reads the
    AnnData store itself, in place, with range requests: only what a view
    needs is read, and nothing is converted first. Supports bidirectional
    communication via hooks.

    To show the viewer inside a notebook cell, use :func:`show_anndata` or
    :class:`cellucid.jupyter.Widget`: the same API, reached through the
    notebook's own connection.

    Supports every file and folder Cellucid reads (``.h5ad`` and AnnData
    Zarr, ``.h5mu`` and MuData Zarr, ``.loom``, 10x ``.h5`` and ``outs/``, Xenium output folders,
    SpatialData Zarr stores, MatrixMarket folders, ``.rds``/``.rda``/``.RData``, gzipped or not),
    served as it is on disk -- an AnnData, MuData, Loom or 10x file not in
    priority order, and an in-memory AnnData or MuData, as a store in priority
    order made as the page reads it (an object's expression matrices laid out
    gene-major in the background), removed when the viewer stops.

    Example:
        >>> viewer = AnnDataViewer(
        ...     adata,
        ...     dataset_name="Example",
        ...     dataset_id="example",
        ... )
        >>> viewer.display()
        >>>
        >>> @viewer.on_selection
        ... def summarize_selection(event):
        ...     print(adata.obs['cell_type'].iloc[event['cells']].value_counts())
        >>>
        >>> # From an .h5ad file, read in place
        >>> viewer = AnnDataViewer(
        ...     "/path/to/data.h5ad",
        ...     dataset_name="Example",
        ...     dataset_id="example",
        ... )

    Event Hooks:
        Register callbacks to respond to user interactions in the viewer::

            @viewer.on_selection
            def handle(event):
                print(event['cells'])  # list of selected cell indices

            @viewer.on_hover
            def handle(event):
                print(event['cell'])  # hovered cell index

            @viewer.on_click
            def handle(event):
                print(event['cell'])  # clicked cell index

            @viewer.on_ready
            def handle(event):
                print("Viewer loaded!")

            @viewer.on_command_error
            def handle(event):
                print(event['command'], event['reason'])  # a command failed

            @viewer.on_data_mapping
            def handle(event):
                print(event['origin'], event['mapping'])  # what the viewer plots

            @viewer.on_history_change
            def handle(event):
                print(event['kind'], event['head'])  # the history changed

            @viewer.on_message
            def handle(event):
                print(event)  # raw message dict
    """

    def __init__(
        self,
        data: str | Path | anndata.AnnData | mudata.MuData,
        port: int | None = None,
        auto_open: bool = True,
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
        client_server_url: str | None = None,
        web_source_url: str = CELLUCID_WEB_URL,
        web_cache_dir: str | Path | None = None,
        allowed_hosts: Sequence[str] | None = None,
        cache_bytes: int | None = None,
    ) -> None:
        """
        Initialize the AnnData viewer.

        Args:
            data: AnnData or MuData object, or path to a file or folder
                Cellucid reads (see above). A leading ``~`` in a path is
                expanded to the user's home directory.
            port: Port for the data server. None takes 8765 -- the one local
                port Cellucid registers with Google, so Google Drive files
                open (community annotation's GitHub sign-in works only on
                app.cellucid.com) -- or, when another
                viewer holds it, the next free port, said in a printed note
                (cellucid-r's ``cellucid_view()`` does the same). A port given
                is used or refused.
            auto_open: Show where the viewer is when created: a link in a
                notebook (:meth:`display`), its address on the console.
            latent_key: ``obsm`` array (a latent space such as scVI or PCA)
                the viewer's outlier filter measures in, instead of the data's
                own ``uns['cellucid']['defaults']['latentKey']``. The viewer
                reads the outlier quantiles the data stores for it, or
                computes them on first use.
            var_gene_id_column: Exact column in ``var`` (``raw.var`` with
                ``expression_source="raw"``) whose values name the genes. If
                None, genes are named by the index.
            normalize_embeddings: Whether the viewer scales embeddings into its
                coordinate range.
            centroid_min_points: The fewest cells a category needs to get
                outlier quantiles (10 when None).
            dataset_name: Exact non-empty human-readable name without
                surrounding whitespace or control characters. Defaults to
                ``uns['cellucid']['name']``, else the file's name, or
                ``AnnData (<n> cells)`` for an object.
            dataset_id: Portable 1-180 byte ASCII identifier beginning with a
                letter or digit and otherwise using letters, digits, ``.``,
                ``_``, or ``-``; no trailing ``.`` or Windows device name.
                Defaults to ``uns['cellucid']['id']``, else made from the file's
                name without its extension, or from the object's label (``AnnData (N cells)``) (said in
                one line: community annotations go by it).
            obs_keys: Exact ``obs`` columns the viewer shows, in this order;
                after them it shows the ``obs`` columns Cellucid writes into the
                data later (a copy, an apply, a save into the folder, a pull).
                If None, every column is shown.
            embedding_defaults: The embedding of a dimension slot, such as
                ``{"2d": "X_tsne"}`` or ``{"2d": ("X_pca", [2, 0])}`` with 0-based
                columns. Slots not named follow the default rule, and a
                deterministic best guess fills every slot still empty.
            knn_key: The ``obsp`` matrix the viewer draws as the neighbor
                graph, such as ``"connectivities"``; read only when a view draws
                it. None follows the viewer's default rule.
            expression_source: ``"X"``, ``"raw"``, or ``"layer:<name>"``;
                None follows the viewer's default rule (``raw`` when it holds
                more genes than ``X`` or ``X`` is scaled, as Scanpy reads
                genes; else ``X``).
            vector_field_default: The vector field the overlay opens on:
                ``<field>`` of an obsm array ``<field>_<basis>`` drawn over
                ``X_<basis>`` (``velocity`` for ``velocity_umap``).
            modality: The modality a multimodal dataset (a MuData) opens on;
                None opens the default one. Set only for multimodal data.
            client_server_url: Exact browser-reachable data server base URL.
            web_source_url: Origin publishing the web asset inventory.
            web_cache_dir: The folder that keeps the web app on this computer.
            allowed_hosts: Extra ``Host`` names the data server answers to.
                Required when ``client_server_url`` points at a reverse proxy
                such as ``jupyter-server-proxy``: name that proxy's host here.
            cache_bytes: What the data server keeps of what it makes for a
                store served in priority order, in bytes (least recently used
                first out); None keeps a 64th of the memory this process may use, 0
                nothing (as :func:`cellucid.serve_anndata`'s).
        """
        if dataset_name is not None:
            dataset_name = _require_dataset_name(dataset_name, label="dataset_name")
        if dataset_id is not None:
            dataset_id = _require_dataset_id(dataset_id, label="dataset_id")
        self._init_state(
            port=port,
            client_server_url=client_server_url,
            web_source_url=web_source_url,
            web_cache_dir=web_cache_dir,
            allowed_hosts=allowed_hosts,
        )

        try:
            self.data = data

            self._start_server(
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
                cache_bytes=cache_bytes,
            )
            self._activate()

            if auto_open:
                self.display()
        except BaseException:
            self._rollback_failed_construction()
            raise

    def _init_state(
        self,
        *,
        port: int | None,
        client_server_url: str | None,
        web_source_url: str,
        web_cache_dir: str | Path | None,
        allowed_hosts: Sequence[str] | None,
    ) -> None:
        """Set up everything but the data server: ports, ids, hooks, events."""
        self.port = DEFAULT_PORT if port is None else require_server_port(port)
        self._port_given = port is not None
        self.allowed_hosts = require_allowed_hosts(allowed_hosts)
        self._client_server_url = (
            _require_client_server_url(client_server_url) if client_server_url is not None else None
        )
        self.web_source_url = web_source_url
        self.web_cache_dir = (
            Path(web_cache_dir).expanduser().resolve()
            if web_cache_dir is not None
            else _web_cache_dir()
        )

        self._server: AnnDataServer | None = None
        self._init_viewer_state()

    def _init_viewer_state(self) -> None:
        """Set up what every viewer has, however it is shown: ids, hooks, events."""
        self._viewer_id = secrets.token_hex(8)
        self._viewer_token = secrets.token_hex(16)
        self._context = _detect_jupyter_context()
        self._displayed = False
        self._message_routing_registered = False

        # Initialize hooks system
        self._hooks = HookRegistry()

        # Latest-state snapshot + event waiting primitives.
        self.state = ViewerState()
        self._state_lock = threading.Lock()
        self._event_cv = threading.Condition(self._state_lock)
        self._event_seq = 0
        # The latest events, for the debug report only. Waiters never read it:
        # each registers before it waits and is handed its event as the event
        # is recorded, so a burst of other events cannot push it out.
        self._recent_events: deque[tuple[int, str, dict[str, Any]]] = deque(maxlen=512)
        self._waiters: list[_EventWaiter] = []
        # Set by stop(): every wait still pending ends at once with this reason.
        self._stopped_reason: str | None = None
        # Why the page that asked for this viewer cannot talk to this package
        # (it is of another release): every wait ends with it, until a page
        # that fits connects.
        self._other_release: str | None = None
        # Every result the viewer holds in its current epoch (one page's
        # account of one dataset it opened), by (kind, id) (`results`); the
        # keys of the epoch's complete set, None until its snapshot ended with
        # a `results` inventory; and the host dataset that inventory named
        # (None: the person opened another dataset in the viewer).
        self._results_epoch: str | None = None
        self._results: dict[tuple[str, str], ViewerResult] = {}
        self._results_inventory: set[tuple[str, str]] | None = None
        self._results_dataset: str | None = None
        # The id of the dataset this viewer serves, and its cell count when
        # this process reads it (None: only the browser reads the format),
        # kept past stop().
        self._served_dataset_id: str | None = None
        self._served_cell_count: int | None = None
        # What waits for the viewer, sent once it can be: columns pushed
        # before its cell count was known (`ready`), each with the request
        # already handed out for it.
        self._pending_pushes: list[tuple[str, Callable[[int], tuple[dict[str, Any], str]], ActionRequest, tuple[str, str] | None]] = []
        # The actions sent and not answered yet, by request id: what answers
        # one (`action_result`, or the `command_error` of its id) is handed to
        # its waiter; and each one's type (a pushed session's method), to name it
        # in a failure notice.
        self._action_waiters: dict[str, _EventWaiter] = {}
        self._action_types: dict[str, str] = {}
        # Where the files of those sent with `save_to` go, by request id.
        self._action_files: dict[str, SavedFile] = {}
        # The notebook turn open now (`turn()`): its id and label, carried by
        # every action sent while it is open; None outside one.
        self._turn: tuple[str, str] | None = None
        # This viewer's end of local agent connections (`cellucid mcp`): an
        # agent app's tool calls, carried to the page and answered back.
        self._agent_port = ViewerAgentPort(
            send=lambda message: self.send_message(message),
            connected=lambda: viewer_is_connected(self._viewer_id, self._viewer_token),
            describe=lambda: self._agent_description(),
        )

    def _start_server(
        self,
        *,
        latent_key: str | None,
        var_gene_id_column: str | None,
        normalize_embeddings: bool | None,
        centroid_min_points: int | None,
        dataset_name: str | None,
        dataset_id: str | None,
        obs_keys: Sequence[str] | None,
        embedding_defaults: Mapping[str, EmbeddingKeySpec] | None,
        knn_key: str | None,
        expression_source: str | None,
        vector_field_default: str | None,
        modality: str | None,
        cache_bytes: int | None,
    ) -> None:
        """Start the AnnData server."""
        from ..anndata_server import AnnDataServer

        self._server = AnnDataServer(
            data=self.data,
            port=self.port,
            host="127.0.0.1",
            open_browser=False,
            quiet=True,
            serve_web_ui=True,
            web_source_url=self.web_source_url,
            web_cache_dir=self.web_cache_dir,
            allowed_hosts=sorted(self.allowed_hosts),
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
            cache_bytes=cache_bytes,
        )
        # The viewer names what opened it from /_cellucid/info.
        self._server.runtime = self._host_runtime()
        dataset_at = self._reads_beside()
        self._server.dataset_at = None if dataset_at is None else (self._viewer_token, dataset_at)
        self._server.next_free_port = self._beside_another or not self._port_given
        self._server.start_background()
        if not self._port_given and self._server.port != DEFAULT_PORT:
            console_print(
                f"Port {DEFAULT_PORT} is in use; serving on {self._server.port}. Google Drive "
                f"files open only on port {DEFAULT_PORT}."
            )
        self.port = self._server.port
        self._served_dataset_id = self._server.dataset_id or None
        cell_count = self._server.server_info["n_cells"]
        self._served_cell_count = cell_count if isinstance(cell_count, int) else None
        logger.info(f"Started AnnData server at {self._server.url}")

    def _activate(self) -> None:
        """Publish this fully started viewer to the routing registries, and to
        agent apps on this computer (``cellucid mcp``) once agent access is on.
        One that serves no dataset is the page of the agent that opened it: no other is told of it."""
        _register_viewer_for_messages(self)
        _running_viewers[self._viewer_id] = self
        described = self._agent_description()
        if described["dataset"] is not None:
            publish_viewer(self._viewer_id, self._agent_port, runtime=described["runtime"])

    #: What opened a viewer of this class, as ``/_cellucid/info`` names it (the
    #: shared protocol's ``runtimes``); None: this process's Python,
    #: "jupyter" in a notebook kernel, else "python". ``cellucid mcp
    #: --open``'s viewer is "cellucid-mcp", a replay's "cellucid-replay".
    _runtime: ClassVar[str | None] = None

    #: Whether a ``port`` given is passed over for the next free one while it
    #: is taken: a program that opens one viewer beside another sets it.
    _beside_another: ClassVar[bool] = False

    def _reads_beside(self) -> Callable[[str], dict[str, str]] | None:
        """What answers the page of another dataset of this computer by its path
        (:attr:`AnnDataServer.dataset_at`); None: it reads the one shown alone."""
        return None

    def _host_runtime(self) -> str:
        """What opened this viewer, which the viewer names in what it says."""
        runtime = type(self)._runtime
        if runtime is not None:
            return runtime
        return "jupyter" if self._context["in_jupyter"] else "python"

    def _agent_description(self) -> dict[str, Any]:
        """The viewer as an agent connection names it (``cellucid_status``):
        its id, the program serving it, its dataset, and the address it is
        served at (None for a notebook widget, shown in a cell)."""
        server = self._server
        # Where it is served, never its page address: that carries the
        # viewer's token, which an agent is not given.
        try:
            url: str | None = self._get_client_server_url()
        except (AttributeError, RuntimeError):
            url = None
        if type(self).viewer_url is not AnnDataViewer.viewer_url:
            url = None  # a notebook widget: shown in its cell, at no address
        return {
            "viewer": self._viewer_id,
            "runtime": self._host_runtime(),
            "dataset": None
            if server is None or not server.dataset_id
            else {"id": server.dataset_id, "name": getattr(server, "dataset_name", None) or server.dataset_id},
            "url": url,
        }

    def _rollback_failed_construction(self) -> None:
        """Undo every resource acquired during an unsuccessful constructor."""
        failures: list[BaseException] = []
        server = self._server
        if server is not None:
            try:
                server.stop()
            except BaseException as error:
                failures.append(error)
            else:
                self._server = None
        try:
            _unregister_viewer_for_messages(self)
        except BaseException as error:
            failures.append(error)
        withdraw_viewer(self._viewer_id)
        _running_viewers.pop(self._viewer_id, None)
        self._hooks.clear()
        if failures:
            details = "; ".join(f"{type(error).__name__}: {error}" for error in failures)
            raise ViewerError(
                "viewer-shutdown",
                f"Failed viewer construction could not be rolled back: {details}"
            ) from failures[0]

    # =========================================================================
    # HOOK DECORATORS
    # =========================================================================

    @property
    def on_selection(self) -> Callable[[HookCallback], HookCallback]:
        """
        Decorator to register a selection handler.

        Called when user selects cells (lasso, shift-click, etc.)

        Event data:
            - cells: list[int] - indices of selected cells, unique and ascending
            - source: str - selection method ('lasso', 'box', 'knn', 'proximity', 'annotation', ...)

        Example::

            @viewer.on_selection
            def handle(event):
                selected = adata[event['cells']]
                sc.pl.violin(selected, 'gene1')
        """
        return self._hooks.on("selection")

    @property
    def on_hover(self) -> Callable[[HookCallback], HookCallback]:
        """
        Decorator to register a hover handler.

        Called when user hovers over a cell.

        Event data:
            - cell: int | None - cell index (None if not hovering over cell)
            - position: dict - {x, y, z} world coordinates

        Example::

            @viewer.on_hover
            def handle(event):
                if event['cell'] is not None:
                    print(f"Cell {event['cell']}: {adata.obs.iloc[event['cell']]}")
        """
        return self._hooks.on("hover")

    @property
    def on_click(self) -> Callable[[HookCallback], HookCallback]:
        """
        Decorator to register a click handler.

        Called when user clicks on a cell.

        Event data:
            - cell: int - clicked cell index
            - button: int - mouse button (0=left, 1=middle, 2=right)
            - shift: bool - shift key held
            - ctrl: bool - ctrl/cmd key held

        Example::

            @viewer.on_click
            def handle(event):
                print(f"Clicked cell {event['cell']}")
        """
        return self._hooks.on("click")

    @property
    def on_ready(self) -> Callable[[HookCallback], HookCallback]:
        """
        Decorator to register a ready handler.

        Called when viewer finishes loading and is ready for interaction.
        Registered after that -- in a notebook the viewer loads once the cell
        that showed it ends, so a later cell registers after it is ready --
        the handler is called at once, in your cell, with the ``ready`` event
        the viewer sent (``viewer.state.ready``); an exception it raises
        reaches the cell. It runs again if the viewer loads again.

        Event data:
            - n_cells: int - number of cells open
            - n_obs: int - number of cells in the dataset
            - dimensions: int | None - dimensionality of the embedding shown
              (1, 2, or 3); None when the viewer opened with no embedding
              shown (a dataset that stores none)

        Example::

            @viewer.on_ready
            def handle(event):
                print(f"Loaded {event['n_cells']} cells")
        """
        return self._hooks.on("ready")

    @property
    def on_command_error(self) -> Callable[[HookCallback], HookCallback]:
        """
        Decorator to register a handler for a failed Python → viewer command.

        Called when a command this viewer sent -- an action
        (``viewer.color_by(...)``, ``viewer.act(...)``), a session request --
        was refused by the viewer instead of carried out, or was carried out
        without its answer reaching Python (``code``
        ``"viewer-answer-not-sent"``). An action returns its request at once,
        so its method has returned by the time the failure arrives: this hook
        (or the request's ``result()``, which raises the same reason) is how a
        notebook learns of it.

        Registering a handler also silences the notice Cellucid otherwise
        prints to ``sys.stderr`` when no call collects the refusal (in IPython,
        at the end of the next cell run), so reporting happens once, where you
        chose.

        Event data:
            - command: str - the command type that failed: ``"action"``,
              ``"requestSessionBundle"``, ...
            - requestId: str or None - the request it fails (an action's
              ``request.request_id``); None for a command that names none
            - reason: str - what the viewer reported, in one line
            - code: str or None - the rule the command broke (an action's
              ``"no-such-field"``, the protocol's ``"protocol-action-type"``);
              None when the viewer named none. Tell refusals apart by it,
              never by ``reason``'s words
            - kind: str or None - the kind of refusal (an action's
              ``"no-target"``, ``"bad-params"``, ``"unavailable"``, ...)

        Like every hook, this runs on the viewer channel's thread, not in your
        cell: an exception raised here is logged (logger
        ``cellucid.viewer_channel``), shown under a notebook's viewer, and
        never raised in a cell. Record the failure and raise from your own
        code.
        An action that did apply is answered too: its request's ``result()``
        returns its outcome.

        Example::

            rejected = []

            @viewer.on_command_error
            def handle(event):
                rejected.append(event)

            viewer.color_by(field={"source": "obs", "key": "cell_type"})
            ...
            if rejected:
                raise RuntimeError(rejected[-1]["reason"])
        """
        return self._hooks.on("command_error")

    @property
    def on_data_mapping(self) -> Callable[[HookCallback], HookCallback]:
        """
        Decorator to register a handler for the viewer's data mapping.

        Called when the viewer reports which stored arrays it plots and reads:
        once after the dataset loads, and again whenever the mapping changes --
        from the viewer's controls, a session, or this notebook's
        :meth:`mapping_set`. The viewer sends it because this package
        lists ``data_mapping`` among the events of ``GET /_cellucid/protocol``.

        Event data:
            - origin: str - why the mapping is what it is: ``"default"``,
              ``"best_guess"``, ``"session"``, ``"user"``, or
              ``"notebook"`` (this notebook's :meth:`mapping_set`)
            - mapping: dict - the complete data mapping, in canonical form

        Example::

            @viewer.on_data_mapping
            def handle(event):
                print(event["mapping"]["embeddings"])
        """
        return self._hooks.on("data_mapping")

    @property
    def on_history_change(self) -> Callable[[HookCallback], HookCallback]:
        """
        Decorator to register a handler for every change of the viewer's history.

        Called when a step is recorded (by the person, an agent, or this
        notebook), the step shown moves (undo, redo, a jump, another branch),
        the history's structure is edited (a rename, a note, a bookmark, a
        delete, a restore), a history is started, used, renamed or removed, or
        a session is loaded. ``viewer.history`` keeps the latest.

        Event data:
            - kind: str - ``"step"``, ``"moved"``, ``"edited"``, ``"history"`` or ``"loaded"``
            - history: str - the id of the history in use
            - head: str - the step shown
            - step: str or None - the step recorded (``"step"``), else None
            - branch: str or None - the id of the active branch

        Example::

            @viewer.on_history_change
            def handle(event):
                if event["kind"] == "step":
                    print("recorded", event["step"])
        """
        return self._hooks.on("history_changed")

    @property
    def history(self) -> LiveHistory:
        """The viewer's history, live (:class:`~cellucid.jupyter.LiveHistory`):
        the latest change it told, a hook on each change, and its history read
        as a session. The history is changed through the generated
        ``history_*`` methods (``history_undo()``, ``history_jump(step=...)``,
        ``history_note_add(...)``, ...)."""
        return LiveHistory(self)

    @contextlib.contextmanager
    def turn(self, label: str) -> Iterator[str]:
        """
        Make every action sent inside the ``with`` block one turn of the viewer's history.

        The State panel shows the turn's steps as one group, labeled
        ``label`` and by this notebook, and undoes them together (Undo turn),
        as it does an agent's turn. Yields the turn's id. Turns do not nest.

        Example::

            with viewer.turn("Normalize and cluster"):
                viewer.color_by(field={"source": "obs", "key": "leiden"})
                viewer.highlight_cells(cells=adata.obs["leiden"] == "3", label="Leiden 3")
        """
        if not isinstance(label, str) or not label.strip():
            raise ArgumentError("argument-turn-label", "A turn needs a label: what it does, in a few words.")
        turn_id = f"python-{secrets.token_hex(6)}"
        with self._state_lock:
            if self._turn is not None:
                raise ViewerError("viewer-turn-open", f'A turn ("{self._turn[1]}") is open already; turns do not nest.')
            self._turn = (turn_id, " ".join(label.split()))
        try:
            yield turn_id
        finally:
            with self._state_lock:
                self._turn = None

    def load_session(self, session: str | Path | CellucidSession) -> LoadSessionRequest:
        """
        Load a session file into the viewer: its histories are added beside the
        person's own (nothing of theirs is replaced), and the file's history
        shown is shown.

        The session must be of the dataset this viewer shows; one saved with a
        share of the cells open opens those cells first. Returns the
        :class:`~cellucid.jupyter.LoadSessionRequest`; its result is
        ``{"history": {"id", "name"}, "head"}`` (in a notebook, collect it in
        a later cell).

        ``session`` may be a file's web address (``https://…``): it is
        downloaded here, so its host need not let web pages read it. Give
        the address of the file itself, not of a page that shows it or of a
        link from Share, which opens in the browser with the session's own
        dataset.

        Example::

            viewer.load_session("analysis.cellucid-session")
        """
        return self._push_session(session, None)

    def replay_session(
        self, session: str | Path | CellucidSession, *, history: str | None = None, branch: str | None = None, mapping: dict[str, Any] | None = None,
    ) -> LoadSessionRequest:
        """
        Apply the steps of a session file again on the dataset this viewer
        shows, which need not be the one they were recorded on: each step by
        name, in a new history linked to the file (the State panel's *Replay
        a session file here*).

        Returns the :class:`~cellucid.jupyter.LoadSessionRequest`; its result
        is ``{"history": {"id", "name"}, "head", "report"}`` (in a notebook,
        collect it in a later cell). ``report`` says of every step what became
        of it: ``outcome`` (``applied``, ``unchanged``, ``unmatched``,
        ``skipped``, ``stopped``), and of one that did not match why
        (``reason``) and the name nothing here answers to (``missing``).

        Args:
            session: The ``.cellucid-session`` file, its web address, or one
                read with :func:`~cellucid.read_session`
            history: Its history, by name or id (default: the one it shows)
            branch: The history's branch, by name or id (default: its main branch)
            mapping: Names to use in place of recorded ones, as
                ``history_replay()`` takes them:
                ``{"fields": [{"from": "cell_type", "to": "celltype"}]}``, and
                ``"categories"`` (each with its ``"field"``) and ``"genes"``

        Example::

            replaying = viewer.replay_session("pbmc.cellucid-session")
            replaying.result(timeout=None)["report"]
        """
        return self._push_session(session, {"history": history, "branch": branch, "mapping": mapping})

    def _push_session(self, session: str | Path | CellucidSession, replay: dict[str, Any] | None) -> LoadSessionRequest:
        """Send one session file, to load or to replay."""
        from ..session import WEB_ADDRESS, CellucidSession, downloaded_session

        if isinstance(session, str) and WEB_ADDRESS.match(session):
            name, data = downloaded_session(session)
        else:
            path = session.path if isinstance(session, CellucidSession) else Path(session).expanduser().resolve()
            if not path.is_file():
                raise FileNotFoundError(str(path))
            name, data = path.name, path.read_bytes()
        request_id = secrets.token_hex(16)
        waiter = _EventWaiter(lambda _event, _payload: False)
        with self._event_cv:
            self._action_waiters[request_id] = waiter
            self._action_types[request_id] = "load_session" if replay is None else "replay_session"
        request = LoadSessionRequest(self, request_id, name, waiter, replays=replay is not None)
        try:
            self.send_message({"type": "load_session", "requestId": request_id, "name": name, "replay": replay, "file": data})
        except BaseException:
            request.cancel()
            raise
        return request

    @property
    def on_message(self) -> Callable[[HookCallback], HookCallback]:
        """
        Decorator to register a raw message handler.

        Called for every validated current-schema message from the viewer.
        Use it to observe the complete event stream while debugging.

        Event data:
            - event: str - the event type
            - ... other fields depend on event type

        Example::

            @viewer.on_message
            def handle(event):
                print(f"Got message: {event}")
        """
        return self._hooks.on("message")

    # =========================================================================
    # HOOK MANAGEMENT METHODS
    # =========================================================================

    def register_hook(self, event: str, callback: HookCallback) -> HookCallback:
        """
        Register a callback for an event (non-decorator style).

        Args:
            event: Event name: one of the viewer's events ('selection',
                'hover', 'click', 'ready', 'command_error', 'data_mapping',
                'history_changed', 'session_loaded', ...; the full list is
                ``cellucid.jupyter.HOOK_EVENTS``) or 'message', which catches
                them all. Any other name raises :class:`~cellucid.ArgumentError`.
            callback: Function to call when event fires; for 'ready' once
                the viewer is ready, called at once (:attr:`on_ready`)

        Returns:
            The callback function

        Example::

            def my_handler(event):
                print(event['cells'])

            viewer.register_hook('selection', my_handler)
        """
        return self._hooks.register(event, callback)

    def unregister_hook(self, event: str, callback: HookCallback) -> bool:
        """
        Remove a callback from an event.

        Args:
            event: Event name
            callback: The callback to remove

        Returns:
            True if found and removed, False otherwise
        """
        return self._hooks.unregister(event, callback)

    def clear_hooks(self, event: str | None = None):
        """
        Clear all callbacks for an event, or all events.

        Args:
            event: Event name to clear, or None to clear all
        """
        self._hooks.clear(event)

    def _handle_frontend_message(self, message: dict[str, Any]) -> None:
        """
        Handle a message received from the frontend.

        This is called by the message routing system when the frontend
        sends data back to Python.

        Args:
            message: Message dict from frontend
        """
        # An event that breaks a rule raises ViewerProtocolError: the channel closes.
        event, data = _require_inbound_jupyter_event(message)
        # An agent app's answers (`cellucid mcp`) are its own: they reach the
        # agent port, never the notebook's hooks or state.
        if event in _AGENT_EVENT_TYPES:
            self._agent_port.deliver(event, data)
            return
        if event == "action_result":
            event, data = self._with_its_file(data)
        if event == "command_error" and data["command"].startswith("agent_"):
            self._agent_port.command_failed(data)
            return
        # The event is recorded before any hook runs: a hook that raises is the
        # notebook's error (the channel logs it), and must not cost
        # viewer.state, wait_for_event or a session request the event.
        answered = self._record_event(event, data)
        try:
            self._hooks.trigger(event, data)
        finally:
            if event == "command_error" and not self._hooks.has_callbacks("command_error"):
                self._report_unhandled_command_error(data, answered)
            if event in {"action_result", "command_error", "session_loaded"} and data["requestId"] is not None:
                with self._state_lock:
                    self._action_types.pop(data["requestId"], None)
        # What waited for this event goes now.
        if event == "ready":
            self._send_pending_pushes()

    def _take_file(self, request_id: str, name: str, parts: Iterator[memoryview]) -> None:
        """A file an action wrote, as it arrives (before the action's answer):
        written where its ``save_to`` says, or left when nobody waits for it."""
        with self._event_cv:
            file = self._action_files.get(request_id)
        if file is None:
            logger.warning("Dropped a file nobody is waiting for (request %s)", request_id)
            return
        try:
            file.write(name, parts)
        except (OSError, ArgumentError) as error:
            self._file_failed(request_id, file, error)

    def _file_failed(self, request_id: str, file: SavedFile, error: Exception) -> None:
        """The request's failure, told now: what its action answers is no use
        without the file."""
        file.failure = error
        with self._event_cv:
            self._action_files.pop(request_id, None)
        self._report_local_command_error(request_id, error)

    def _with_its_file(self, data: dict[str, Any]) -> tuple[str, dict[str, Any]]:
        """An action's answer as its request is given it: with where its file
        is (``saved``), a picture written there now; or, when there is no
        file, as the failure it is."""
        with self._event_cv:
            file = self._action_files.pop(data["requestId"], None)
        if file is None:
            return "action_result", data
        outcome = dict(data["outcome"] or {})
        try:
            png = outcome.pop("png", None)
            if png is not None:
                file.write("picture.png", [base64.b64decode(png)])
            if file.saved is None:
                asked = f"viewer.{tool_name(self._action_types[data['requestId']])}(...)"
                raise ViewerError("viewer-no-file", f"{asked} wrote no file as it was asked, so save_to has nothing to place.")
        except (OSError, ArgumentError, ViewerError) as error:
            file.failure = error
            return "command_error", self._local_command_error(data["requestId"], error)
        return "action_result", {**data, "outcome": {**outcome, "saved": str(file.saved)}}

    def _report_local_command_error(self, request_id: str, error: Exception) -> None:
        """An action that waited for the viewer and could not be built once it
        could: reported as the viewer reports a refused action (a
        ``command_error`` of its request: its request fails, and
        ``state.command_error``, the hooks, or printed)."""
        self._handle_frontend_message({"type": "command_error", **self._local_command_error(request_id, error)})

    @staticmethod
    def _local_command_error(request_id: str, error: Exception) -> dict[str, Any]:
        """A ``command_error`` of an action's request, said by this package."""
        reason = str(error).strip() or type(error).__name__
        code = getattr(error, "code", None)
        return {
            "command": "action", "requestId": request_id, "reason": reason[:4000],
            "code": code if type(code) is str else None, "kind": None,
        }

    def _report_unhandled_command_error(self, data: dict[str, Any], answered: Sequence[_EventWaiter]) -> None:
        """
        Say one failed command on ``sys.stderr`` when no hook is listening and
        no call collects it (:mod:`._notices` says when). ``answered`` are the
        requests and waiting calls the refusal went to: collecting any of them
        takes it.

        This runs after the event has been recorded, so a failure to write does
        not cost the notebook the event.
        """
        command = data["command"]
        with self._state_lock:
            action = None if data["requestId"] is None else self._action_types.get(data["requestId"])
        caller = (
            f"viewer.{tool_name(action)}(...)" if command in {"action", "load_session"} and action is not None
            else _COMMAND_PYTHON_CALLERS[command]
        )
        said, state = (
            ("took effect in the viewer, but its answer could not be sent", "")
            if data["code"] == ANSWER_NOT_SENT
            else ("did not take effect in the viewer", "The viewer is unchanged. ")
        )
        text = (
            f"[Cellucid] {caller} {said}: {data['reason']}\n"
            f"[Cellucid] {state}Handle this in code with @viewer.on_command_error."
        )
        say(Notice(text, taken=lambda: any(waiter.collected for waiter in answered)))

    def _record_event(self, event: str, data: dict[str, Any]) -> list[_EventWaiter]:
        """Update `viewer.state`, notify any `wait_for_event(...)` callers, and
        return the requests and waiting calls the event went to."""
        now = time.monotonic()
        handed: list[_EventWaiter] = []
        with self._event_cv:
            self._event_seq += 1
            seq = self._event_seq
            self._recent_events.append((seq, event, data))
            for waiter in self._waiters:
                if waiter.payload is None and waiter.matches(event, data):
                    waiter.event = event
                    waiter.payload = data
                    handed.append(waiter)
            if event in {"action_result", "command_error", "session_loaded"} and data["requestId"] is not None:
                answered = self._action_waiters.pop(data["requestId"], None)
                self._action_files.pop(data["requestId"], None)
                if answered is not None:
                    answered.event = event
                    answered.payload = data
                    handed.append(answered)

            # Update "latest" snapshot.
            self.state.last_event_type = event
            self.state.last_event = data
            self.state.last_updated_at = now
            if event == "ready":
                self.state.ready = data
            elif event == "selection":
                self.state.selection = data
            elif event == "hover":
                self.state.hover = data
            elif event == "click":
                self.state.click = data
            elif event == "command_error":
                self.state.command_error = data
            elif event == "data_mapping":
                self.state.data_mapping = data
            elif event == "history_changed":
                self.state.history = data
            elif event in {"result", "result_removed", "results"}:
                self._record_result_event(event, data)

            self._event_cv.notify_all()
        return handed

    def wait_for_event(
        self,
        event: str,
        timeout: float | None = 30.0,
        *,
        predicate: Callable[[dict[str, Any]], bool] | None = None,
    ) -> dict[str, Any]:
        """
        Block until the next event of the given type arrives.

        Parameters
        ----------
        event
            Event type (e.g. "ready", "selection", "session_bundle"): one of
            ``cellucid.jupyter.HOOK_EVENTS`` other than "message"; any other
            name raises :class:`~cellucid.ArgumentError` (it would never
            arrive).
        timeout
            Seconds to wait. None means wait forever.
        predicate
            Optional filter on the event payload.

        Returns
        -------
        dict
            The payload of the first matching event that arrives after the
            call (an event recorded before it is not returned).

        Raises
        ------
        TimeoutError
            No matching event arrived within ``timeout``.
        ViewerError
            The viewer was stopped (``"viewer-stopped"``), or its page and
            this package are of different releases
            (``"host-other-release"``: the message says which to update).
        """
        if event == "message" or event not in HOOK_EVENTS:
            raise ArgumentError(
                "argument-event",
                f"event must be one of {', '.join(repr(name) for name in HOOK_EVENTS if name != 'message')}; got {event!r}."
            )
        self._require_answerable(f"wait_for_event({event!r})")
        waiter = _EventWaiter(
            lambda ev_type, payload: ev_type == event
            and (predicate is None or predicate(payload))
        )
        with self._event_cv:
            self._waiters.append(waiter)
        try:
            self._await(waiter, timeout, f"Timed out waiting for event '{event}'")
        finally:
            with self._event_cv:
                self._waiters.remove(waiter)
        assert waiter.payload is not None
        return waiter.payload

    def _require_answerable(self, what: str) -> None:
        """Refuse, before anything is sent, a call this thread cannot wait for.

        A browser-tab viewer answers on its server's threads, so every thread
        can wait; a notebook widget overrides this (its answers arrive only
        between cells).
        """

    def _refuse_other_release(self) -> None:
        """Refuse a wait for a viewer whose page is of another release: it
        never opened, and says so itself."""
        if self._other_release is not None:
            raise ViewerError("host-other-release", self._other_release)

    def _hear_other_release(self, refusal: str | None) -> None:
        with self._event_cv:
            self._other_release = refusal
            self._event_cv.notify_all()

    def _await(self, waiter: _EventWaiter, timeout: float | None, message: str) -> None:
        """Block until ``waiter`` is handed its event, which the caller then
        takes; raise TimeoutError at the deadline, or ViewerError at once when
        the viewer is stopped or its page is of another release."""
        deadline = None if timeout is None else (time.monotonic() + float(timeout))
        with self._event_cv:
            waiter.collected = True
            try:
                while waiter.payload is None:
                    if self._stopped_reason is not None:
                        what = message.removeprefix("Timed out waiting for ")
                        raise ViewerError("viewer-stopped", f"Stopped waiting for {what}: {self._stopped_reason}")
                    self._refuse_other_release()
                    if deadline is not None and time.monotonic() >= deadline:
                        raise TimeoutError(message)
                    remaining = None if deadline is None else max(0.0, deadline - time.monotonic())
                    self._event_cv.wait(timeout=remaining)
            except BaseException:
                # Nothing was taken: a refusal that still arrives is said.
                waiter.collected = False
                raise

    def wait_for_ready(self, timeout: float | None = 30.0) -> dict[str, Any]:
        """Return the viewer's ``ready`` payload, waiting for it if it has not arrived.

        Raises ``TimeoutError`` when it does not arrive within ``timeout``
        seconds (None waits forever).
        """
        if self.state.ready is not None:
            return self.state.ready
        return self.wait_for_event("ready", timeout=timeout)

    def request_session(self) -> SessionRequest:
        """
        Ask the viewer for its session -- its whole history -- without waiting.

        The request is sent at once (or as soon as the viewer connects) and
        the viewer answers in the background with a ``.cellucid-session``
        file of format 5: every history of the dataset, each step,
        and the values each step shows (conversations of the chat bar are
        left out). Collect it with the returned request's ``result()`` (a
        :class:`~cellucid.CellucidSession`). In a notebook widget the answer
        arrives once the cell that asked has finished, so collect it in a
        later cell::

            request = viewer.request_session()
            # next cell
            session = request.result()
            plan = session.apply(adata)  # what would change, one row each
            plan.apply()

        Returns
        -------
        SessionRequest
            The request; ``request.done`` says whether the answer arrived.
        """
        request_id = secrets.token_hex(16)
        register_session_bundle_request(
            self._viewer_id,
            self._viewer_token,
            request_id,
            ttl_seconds=None,
        )
        # The viewer answers with the bundle, or with a command_error naming
        # the request when it could not make one (or the channel refused
        # what it sent): either completes the request.
        waiter = _EventWaiter(
            lambda ev_type, payload: (
                ev_type == "session_bundle" and payload["requestId"] == request_id
            )
            or (ev_type == "command_error" and payload["requestId"] == request_id)
        )
        with self._event_cv:
            self._waiters.append(waiter)
        try:
            self.send_message(
                {
                    "type": "requestSessionBundle",
                    "requestId": request_id,
                }
            )
        except BaseException:
            with self._event_cv:
                self._waiters.remove(waiter)
            cancel_session_bundle_request(self._viewer_id, self._viewer_token, request_id)
            raise
        return SessionRequest(self, request_id, waiter)

    @property
    def data_mapping(self) -> dict[str, Any] | None:
        """The data mapping the viewer last reported, or None before it reported one.

        This is a copy of the ``mapping`` of the latest ``data_mapping`` event:
        which embedding fills each dimension slot, the bound vector fields,
        and -- for an AnnData source -- the neighbor graph, the gene names,
        the expression matrix and the latent space. Editing the copy changes
        nothing; use :meth:`mapping_set` (the ``mapping.set`` action).
        """
        with self._state_lock:
            event = self.state.data_mapping
            return None if event is None else copy.deepcopy(event["mapping"])

    @property
    def data_mapping_origin(self) -> str | None:
        """Why the viewer's data mapping is what it is, or None before it reported one."""
        with self._state_lock:
            event = self.state.data_mapping
            return None if event is None else str(event["origin"])

    # =========================================================================
    # ACTIONS: everything that changes or reads the viewer's state
    # =========================================================================

    def act(self, action: str, /, *, save_to: str | os.PathLike[str] | None = None, **params: Any) -> ActionRequest:
        """
        Apply (or read) one action of the viewer, by its dotted type.

        Every action has a method of its own as well (``viewer.color_by(...)``
        is ``viewer.act("color.by", ...)``); ``act`` is the same for an action
        named in data, and every action is listed by
        :func:`cellucid.jupyter.action_catalog`. Parameters are checked by the
        catalog and converted the same way for every action: cells
        (``x-cells``) as rows, a boolean mask or obs names; one number per cell
        (``x-values``) as an array; everything else as JSON (NumPy values and
        pandas indexes as lists). A parameter written ``in`` in the catalog
        is ``in_`` as a method's keyword.

        The action is sent at once (or as soon as the viewer connects) and
        the viewer applies it as a person's control would: one step of its
        history, labeled as this notebook's, undone like any other. Nothing
        waits: the returned request's :meth:`~ActionRequest.result` waits for
        the outcome -- a read's result -- and raises :class:`ActionError` with
        the viewer's reason when it did not apply the action. In a notebook
        widget the answer arrives once the cell has finished, so collect it
        in a later cell::

            request = viewer.fields_list()
            # next cell
            fields = request.result()

        ``save_to`` places the file of an action that writes one (a figure, a
        table, a report, a copy of the data) or draws a picture on this
        computer, where the browser would download it: a file's path (a file
        there is replaced, its folders are made, and its ending chooses the
        ``format`` where the action takes one), or a folder, for the file
        under its own name, numbered where that is taken. The outcome's
        ``saved`` is the file's path. It is written when the answer arrives,
        whether or not anyone collects it.

        Example::

            viewer.act("color.by", field={"source": "obs", "key": "cell_type"})
            viewer.highlight_cells(cells=adata.obs["leiden"] == "3", label="Leiden 3")
            viewer.figure_export(save_to="figures/umap.svg")
        """
        file = None
        if save_to is not None:
            file, params = file_to_save(action, save_to, params)
        exact = action_params(action, params, cells=self._action_cells)
        if file is not None:
            file.make_its_folder()
        request = self._expect_action(action, file)
        self._dispatch_action(request, exact)
        return request

    def _action_cells(self, value: Any, label: str) -> np.ndarray:
        """Cells an action names, as original positions (``uint32``)."""
        return cell_positions(
            value, label=label, n_obs=self._dataset_cell_count(), obs_names=lambda: self.obs_names
        )

    def _expect_action(self, action: str, file: SavedFile | None = None) -> ActionRequest:
        """A request for ``action``, its answer (and its ``file``) awaited from now on."""
        request_id = secrets.token_hex(16)
        waiter = _EventWaiter(lambda _event, _payload: False)
        with self._event_cv:
            self._action_waiters[request_id] = waiter
            self._action_types[request_id] = action
            if file is not None:
                self._action_files[request_id] = file
        return ActionRequest(self, request_id, action, waiter, file)

    def _dispatch_action(self, request: ActionRequest, params: dict[str, Any]) -> None:
        """Send ``request``'s action with ``params``; a send that fails withdraws it."""
        with self._state_lock:
            turn = self._turn
        try:
            if request.request_id in self._action_files and not is_picture(require_action(request.action)):
                self.send_message({"type": "take_files", "requestId": request.request_id})
            self.send_message({
                "type": "action", "requestId": request.request_id, "action": request.action, "params": params,
                "turn": None if turn is None else turn[0], "turnLabel": None if turn is None else turn[1],
            })
        except BaseException:
            request._forget()
            raise

    # =========================================================================
    # ROUND TRIP: results back from the viewer, columns and gene sets pushed    # =========================================================================
    # ROUND TRIP: results back from the viewer, columns and gene sets pushed
    # =========================================================================
    #
    # Everything here answers from what the viewer already sent, never by
    # asking it: once its dataset opens (and whenever its channel opens
    # again) the viewer sends every result and the `results` inventory, then
    # each change as it happens. A notebook widget hears the viewer only
    # between cells, so a lasso drawn and `viewer.pull(adata)` run in the next
    # cell reads the lasso; a browser-tab viewer is read the same way.

    def _record_result_event(self, event: str, data: dict[str, Any]) -> None:
        """Keep the viewer's results current (called holding the event lock).

        An event of another epoch -- a reloaded page, the viewer shown again
        in another output, another dataset opened in it -- starts afresh: its
        snapshot follows. Within an epoch a ``result`` replaces an older
        revision of the same result, a ``result_removed`` drops it, and a
        ``results`` inventory (a snapshot's end) is the complete set: it
        drops every result it does not list, and names the dataset.
        """
        if data["epoch"] != self._results_epoch:
            self._results_epoch = data["epoch"]
            self._results = {}
            self._results_inventory = None
            self._results_dataset = None
        if event == "result":
            result = ViewerResult.from_event(data)
            key = (result.kind, result.id)
            held = self._results.get(key)
            if held is None or held.revision <= result.revision:
                self._results[key] = result
            if self._results_inventory is not None:
                self._results_inventory.add(key)
        elif event == "result_removed":
            key = (str(data["kind"]), str(data["id"]))
            held = self._results.get(key)
            if held is not None and held.revision < data["revision"]:
                del self._results[key]
                if self._results_inventory is not None:
                    self._results_inventory.discard(key)
        else:
            listed = {(item["kind"], item["id"]) for item in data["items"]}
            for key in [key for key in self._results if key not in listed]:
                del self._results[key]
            self._results_inventory = listed
            self._results_dataset = data["dataset"]

    @property
    def results(self) -> list[ViewerResult]:
        """Every result the viewer holds, as of the last event it sent: highlight
        groups, user-defined fields (labels, clusters), the obs columns computed
        in it, gene sets, the visible and the open cells.

        Raises :class:`~cellucid.RoundTripError` before the viewer has sent
        them all once (``"pull-not-sent-yet"``; it does when its dataset has
        opened): run the cell again then; and while the viewer shows a
        dataset this viewer did not serve (one opened in it instead,
        ``"pull-dataset-not-opened"``), whose cells are not this dataset's.
        """
        with self._state_lock:
            inventory = self._results_inventory
            if inventory is None:
                raise RoundTripError(
                    "pull-not-sent-yet",
                    "The viewer has not sent what it holds yet: it does once its dataset has "
                    "opened. Run this again when the viewer shows the data."
                )
            served = self._served_dataset_id
            if self._results_dataset is None:
                raise RoundTripError(
                    "pull-dataset-not-opened",
                    f"The viewer shows a dataset this notebook did not open: another one was opened in it. "
                    f"Open {served!r} in the viewer again (or show the viewer again) to pull from it."
                )
            if served is not None and self._results_dataset != served:
                raise RoundTripError(
                    "pull-other-dataset",
                    f"The viewer's results describe the dataset {self._results_dataset!r}, and this viewer "
                    f"serves {served!r}: open {served!r} in the viewer again to pull from it."
                )
            missing = sorted(f"{kind} {result_id}" for kind, result_id in inventory if (kind, result_id) not in self._results)
            if missing:
                raise RoundTripError(
                    "pull-incomplete",
                    f"The viewer's results arrived incomplete ({', '.join(missing[:3])} missing); "
                    "reload the viewer's page to have it send them again."
                )
            return list(self._results.values())

    def pull(
        self,
        adata: Any,
        *,
        highlights: bool = True,
        fields: bool = True,
        visibility: bool = False,
        gene_sets: bool = True,
        include_pushed: bool = False,
        highlight_prefix: str = "cellucid_highlight__",
        field_prefix: str = "",
        on_conflict: str = "error",
        prune: bool = True,
        renames: bool = True,
    ) -> PullSummary:
        """Write everything made in this viewer onto ``adata``, in place, in one call.

        Every highlight group, user-defined field (labels, annotations,
        clusters), obs column computed in it (a Gene signature's scores
        among them) and gene set the viewer holds, and the names you gave the
        object's own columns and their categories there (clusters given cell
        types) -- see :func:`cellucid.pull` for the columns, their names and
        dtypes, and every option. ``adata`` is the AnnData or MuData the viewer shows,
        cells in the same order. Nothing is waited for: the viewer sent its
        results as they were made, so in a notebook a lasso drawn and this run
        in the next cell finds the lasso.

        Example::

            summary = viewer.pull(adata)
            summary.columns             # what was written, by obs column
            summary.renamed_categories  # {"leiden": {"0": "T cell"}}
            adata.uns["cellucid"]["gene_sets"]
        """
        self._require_viewer_order(adata)
        return apply_results(
            adata,
            self.results,
            highlights=highlights,
            fields=fields,
            visibility=visibility,
            gene_sets=gene_sets,
            include_pushed=include_pushed,
            highlight_prefix=highlight_prefix,
            field_prefix=field_prefix,
            on_conflict=on_conflict,
            prune=prune,
            renames=renames,
        )

    def _require_viewer_order(self, adata: Any) -> None:
        """Refuse an object whose rows are not the viewer's cells in order.

        The viewer names a cell by its original position (:attr:`obs_names`
        are in that order): an object's own row when it was shown in its
        original order; for an object or a file in a verified priority order,
        the original position its record gives the row. An object holding the
        cells in another order -- read from such a file as stored
        (``anndata.read_zarr`` of ``prepare()``'s output), or sorted since --
        would take each result in the wrong rows, so it is refused: by its
        verified record (the order it is in, whatever its names), and by its
        names, which must be the viewer's in order, a repeated one numbered as
        ``prepare()`` numbers it. An object of another number of cells is not
        the viewer's at all. When this process cannot read the viewer's names
        (a format only the browser reads), the count and the record tell.
        """
        from ..prepare_data._priority import stored_order_of

        # In a verified stored order (`stored_order`) that moves a row: a
        # record that does not describe the cells leaves each row its own
        # original position.
        positions = stored_order_of(adata).positions if hasattr(adata, "uns") and hasattr(adata, "obs") else None
        stored = positions is not None and not np.array_equal(positions, np.arange(len(positions)))
        names = self.obs_names
        given = pd.Index(adata.obs_names)
        shown = self._dataset_cell_count() if names is None else len(names)
        if shown is not None and len(given) != shown:
            raise RoundTripError(
                "pull-other-cell-count",
                f"The viewer shows a dataset of {shown} {plural(shown, 'cell')} and this object has {len(given)}: "
                "pass the object the viewer shows, with its cells in the same order."
            )
        if names is not None:
            given, names = unique_cell_names(given), unique_cell_names(names)
            if given.equals(names) and not stored:
                return
            missing = names.get_indexer(given) < 0
            if missing.any():
                raise RoundTripError(
                    "object-other-cells",
                    f"{int(missing.sum())} of this object's cells are not cells of the viewer's dataset "
                    f"(first: {given[missing][0]!r}): pass the object the viewer shows."
                )
        elif not stored:
            return
        restore = (
            "Put them back first: adata = cellucid.restore_original_order(adata)."
            if stored
            else "Reorder it first: adata = adata[viewer.obs_names].copy()."
        )
        raise RoundTripError(
            "object-stored-order" if stored else "object-cell-order",
            "This object holds the viewer's cells in another order"
            + (" (a Cellucid-ready file's stored order: uns['cellucid']['priority'])" if stored else "")
            + ", and the viewer names cells in their original order. "
            + restore
        )

    @property
    def obs_names(self) -> pd.Index | None:
        """The obs names of the cells this viewer shows, in the order it names
        them (their original order), or None when this process cannot read
        them (a format only the browser reads).

        Taken from what is served (:attr:`AnnDataServer.obs_names
        <cellucid.anndata_server.AnnDataServer.obs_names>`): an object's
        names as they were when it was shown -- its cells put back in their
        original order when it was read from a file in priority order --
        whatever is done to it after; a file's at the version it is served
        as. A viewer that stopped keeps the last ones."""
        server = self._server
        if server is not None:
            names = server.obs_names
            self._obs_names_cache = names
            return names
        cached = getattr(self, "_obs_names_cache", False)
        if cached is False:
            cached = read_obs_names(self.data)
            self._obs_names_cache = cached
        return cached

    @property
    def selection(self) -> Selection | None:
        """The viewer's last selection (lasso, k-NN, proximity, annotation), or
        None before the first: its cells as rows of ``obs`` and, when this
        process has them, their obs names."""
        with self._state_lock:
            event = self.state.selection
        if event is None:
            return None
        cells = np.asarray(event["cells"], dtype=np.int64)
        names = self.obs_names
        return Selection(cells=cells, obs_names=None if names is None else names[cells], source=str(event["source"]))

    def subset(self, adata: Any, which: str | None = None) -> Any:
        """The cells of a highlight group, or of the last selection, as a new AnnData.

        Args:
            adata: The AnnData (or MuData) the viewer shows, cells in its
                order (an object holding them in another order is refused,
                as :meth:`pull` refuses it).
            which: A highlight group, by id (``"highlight_3"``) or by its
                label; ``"visible"`` for the cells the filters leave visible;
                None for the last selection.

        Returns:
            ``adata[cells].copy()`` (``to_memory()`` for a backed AnnData).
        """
        self._require_viewer_order(adata)
        if which is None:
            selection = self.selection
            if selection is None:
                raise RoundTripError("subset-no-selection", "The viewer has sent no selection yet; select cells, or name a highlight group.")
            cells = selection.cells
        else:
            results = self.results
            if which == "visible":
                matches = [result for result in results if result.kind == "visibility"]
            else:
                matches = [
                    result for result in results
                    if result.kind == "highlight" and (result.id == which or result.meta["label"] == which)
                ]
            if len(matches) != 1:
                groups = sorted(
                    f"{result.id} ({result.meta['label']})" for result in results if result.kind == "highlight"
                )
                raise RoundTripError(
                    "subset-group",
                    f"{which!r} names {len(matches)} highlight groups; name one by id. The viewer holds: "
                    + (", ".join(groups) or "no highlight group")
                )
            found = matches[0].cells
            cells = np.arange(int(adata.n_obs)) if found is None else np.asarray(found, dtype=np.int64)
        return copied_rows(adata, cells)

    def gene_sets(self, *, symbols: bool = False) -> dict[str, list[str]]:
        """Every gene set the viewer holds, once each: the notebook's, the shown
        marker genes result's (one per group) and those scored in the viewer
        (Gene signature, Compute's scores), by name (a name used again is
        ``"name (2)"``, as everywhere in Cellucid).

        Each set's genes are identifiers -- the var index, as
        ``adata.var_names`` holds them -- or, with ``symbols=True``, the
        names the viewer shows for them: those of the var column its data
        mapping names the genes by (such as ``feature_name``), else the
        identifiers themselves. :func:`cellucid.write_gmt` writes them as a
        GMT file."""
        if type(symbols) is not bool:
            raise RoundTripError("pull-option-type", "symbols must be exactly True or False")
        return {
            name: list(entry["symbols"] if symbols and "symbols" in entry else entry["genes"])
            for _, name, entry in _gene_sets_of(self.results)
        }

    def push(self, values: Any, key: str | None = None) -> ActionRequest:
        """Show a column in the viewer as a field: labels as a categorical, numbers
        as a continuous field. Pushing the same key again replaces it.

        The ``field.push`` action, made from a Python column (its own method,
        ``viewer.field_push(...)``, takes the codes and values as the viewer
        stores them).

        Args:
            values: A ``pandas.Series`` -- ``adata.obs["leiden"]``, a score --
                aligned to the viewer's cells by its index (obs names), or an
                array or list of one value per cell in ``obs`` order.
                Categorical, string, object and bool values become a
                categorical (missing values have no category; a bool's
                labels are ``"false"`` and ``"true"``); numbers a
                continuous field (missing: no value).
            key: The field's name in the viewer; the Series' name when None.
                A field of that name the notebook did not push is never
                replaced: the viewer refuses it, and says why.

        Returns:
            The :class:`ActionRequest`: its result is ``{"name", "kind",
            "id", "matched"}`` once the viewer added the field
            (:attr:`results` lists it from then on; in a notebook, from the
            next cell). ``matched`` is ``"name"`` for values aligned by their
            index, and ``"position"`` for one value per cell in order: an
            array of another object of as many cells fits, and only you can
            tell that it is of these. The column is
            sent at once, or, for a format only the browser reads, once the
            viewer has said how many cells it has (a cell run before that,
            "Run All", is fine). A column the viewer refuses, or that does not
            fit the dataset once it is known, fails the request with the
            reason (printed unless a ``command_error`` hook handles it).
        """
        name = key if key is not None else getattr(values, "name", None)
        if not isinstance(name, str) or not name.strip():
            raise RoundTripError("push-name-missing", "Name the field: pass key=, or a Series with a name")
        exact = name.strip()

        def build(n_obs: int) -> tuple[dict[str, Any], str]:
            return field_push_params(values, exact, n_obs=n_obs, obs_names=self.obs_names), push_matched_by(values)

        return self._push("field.push", build)

    def push_embedding(self, values: Any, key: str) -> ActionRequest:
        """Show an embedding in the viewer as an embedding of the cells: a
        t-SNE, a UMAP computed with other parameters, a layout of your own.
        Pushing the same key again replaces it.

        The ``embedding.push`` action, made from a Python array (its own
        method, ``viewer.embedding_push(...)``, takes the rows as the viewer
        stores them). The viewer keeps it as it keeps an embedding it
        computed: it is listed in the data mapping, shown in a view, saved
        with the session and written by "Save AnnData with this state…".

        Args:
            values: An array of one row of 2 or 3 coordinates per cell in
                ``obs`` order (``adata.obsm["X_tsne"]``), or a
                ``pandas.DataFrame`` of 2 or 3 columns indexed by obs names
                (every cell, or some: a cell not named has no position). NaN
                is "no position"; an infinite coordinate is refused.
            key: Its ``obsm`` key in the viewer (``"X_tsne"``). A key the
                dataset's file stores is never replaced, nor one the viewer
                computed: the viewer refuses it, and says why.

        Returns:
            The :class:`ActionRequest`: its result is ``{"result", "name",
            "arrays", "cells", "notes", "matched"}`` once the viewer added it
            (``matched``: ``"name"`` or ``"position"``, as :meth:`push`;
            ``notes``:
            why its landing showed less than asked, when it did; ``shown``
            too, whether it was shown, when it was asked to be with
            ``viewer.embedding_push(..., show=True)`` or the view showed no
            embedding and shows it). Sent at once, or,
            for a format only the browser reads, once the viewer has said how
            many cells it has, as :meth:`push` is.
        """
        exact = self._push_key(key, "embedding")

        def build(n_obs: int) -> tuple[dict[str, Any], str]:
            return embedding_push_params(values, exact, n_obs=n_obs, obs_names=self.obs_names), push_matched_by(values)

        return self._push("embedding.push", build)

    def push_graph(self, graph: Any, key: str) -> ActionRequest:
        """Show a neighbor graph in the viewer as a graph of the cells: the
        connectivities of ``sc.pp.neighbors`` run in the notebook, or a graph
        of your own. Pushing the same key again replaces it.

        The ``graph.push`` action, made from a matrix (its own method,
        ``viewer.graph_push(...)``, takes the compressed rows as the viewer
        stores them). The viewer keeps it as it keeps a graph it computed: it
        can be chosen as the neighbor graph of the data mapping, drawn as
        edges, and read by what the viewer computes from a graph.

        Args:
            graph: A SciPy sparse matrix or a square array over every cell in
                ``obs`` order (``adata.obsp["connectivities"]``), or a
                ``pandas.DataFrame`` whose index and columns are obs names, in
                any order. It must be symmetric, with weights that are finite
                and not negative; the viewer checks it and refuses one that is
                not, saying why.
            key: Its ``obsp`` key in the viewer (``"connectivities"``). A key
                the dataset's file stores is never replaced, nor one the
                viewer computed.

        Returns:
            The :class:`ActionRequest`: its result is ``{"result", "name",
            "arrays", "cells", "edges", "notes", "matched"}`` once the viewer
            added it, as :meth:`push_embedding`'s is.
        """
        exact = self._push_key(key, "graph")

        def build(n_obs: int) -> tuple[dict[str, Any], str]:
            return graph_push_params(graph, exact, n_obs=n_obs, obs_names=self.obs_names), push_matched_by(graph, columns=True)

        return self._push("graph.push", build)

    @staticmethod
    def _push_key(key: Any, what: str) -> str:
        if not isinstance(key, str) or not key.strip():
            raise RoundTripError("push-name-missing", f"Name the {what}: pass its key")
        return key.strip()

    def _push(self, action: str, build: Callable[[int], tuple[dict[str, Any], str]]) -> ActionRequest:
        """Dispatch ``action`` with the parameters ``build(n_obs)`` makes,
        beside how they were matched to the cells (``push_matched_by``): at
        once when the dataset's cell count is known, else once the viewer
        says it (its ``ready``)."""
        request = self._expect_action(action)
        n_obs = self._dataset_cell_count()
        if n_obs is None:
            # Only the browser reads this format: what was pushed goes once
            # the viewer says how many cells it has.
            with self._state_lock:
                self._pending_pushes.append((action, build, request, self._turn))
            return request
        try:
            params, request._matched = build(n_obs)
        except BaseException:
            request._forget()
            raise
        self._dispatch_action(request, params)
        return request

    def _send_pending_pushes(self) -> None:
        """Send what was pushed before the viewer's cell count was known (a
        column, an embedding, a graph); one that does not fit the dataset
        fails its request."""
        with self._state_lock:
            pending, self._pending_pushes = self._pending_pushes, []
        n_obs = self._dataset_cell_count()
        if n_obs is None:
            return
        for action, build, request, turn in pending:
            request_id = request.request_id
            with self._state_lock:
                waiter = self._action_waiters.get(request_id)
            if waiter is None:
                continue
            try:
                params, request._matched = build(n_obs)
            except (TypeError, ValueError) as error:
                self._report_local_command_error(request_id, error)
                continue
            self.send_message({
                "type": "action", "requestId": request_id, "action": action, "params": params,
                "turn": None if turn is None else turn[0], "turnLabel": None if turn is None else turn[1],
            })

    def _dataset_cell_count(self) -> int | None:
        """The cells of the dataset this viewer serves: read by this process,
        or reported by the viewer (its ``ready``); None before either."""
        if self._served_cell_count is not None:
            return int(self._served_cell_count)
        ready = self.state.ready
        return None if ready is None else int(ready["n_obs"])

    def apply_session_to_anndata(
        self,
        adata: Any,
        request: SessionRequest,
        *,
        history: str | None = None,
        branch: str | None = None,
        step: str | None = None,
        dry_run: bool = True,
        overwrite: bool = False,
        keep_session: bool = False,
        timeout: float | None = 60.0,
        cleanup_file: bool = True,
    ) -> Any:
        """
        Plan or apply the session a :meth:`request_session` request brought to an AnnData.

        The one way to get the viewer's state into an object, in a notebook
        widget and a browser-tab viewer alike (cellucid-r's
        ``cellucid_apply_session(object, request)``): ask, then apply -- in a
        notebook, in a later cell, since the viewer answers between cells::

            request = viewer.request_session()
            # next cell
            plan = viewer.apply_session_to_anndata(adata, request)   # what would change
            report = plan.apply()

        ``history``, ``branch`` and ``step`` choose the state applied: by
        default the step the viewer shows (the active history's head); any
        step of any history is the state as it was after that step. Every
        other keyword but ``timeout`` (the wait for the session; a notebook
        widget's cell cannot wait, and says so at once when the answer has not
        arrived) and ``cleanup_file`` (delete the session file the viewer
        sent once it is read and planned: the plan, and a record kept with
        ``keep_session``, need it no longer; ``request.result().save(...)``
        first keeps a copy) is :func:`~cellucid.apply_cellucid_session_to_anndata`'s.
        """
        if type(cleanup_file) is not bool:
            raise RoundTripError("apply-option-type", "cleanup_file must be exactly True or False")
        if not isinstance(request, SessionRequest) or request._viewer is not self:
            raise RoundTripError("apply-request-type", "request must be what this viewer's request_session() returned")
        session = request.result(timeout=timeout)
        try:
            return session.apply(
                adata, history=history, branch=branch, step=step, dry_run=dry_run, overwrite=overwrite,
                keep_session=keep_session,
            )
        finally:
            if cleanup_file:
                session.path.unlink(missing_ok=True)

    def debug_connection(self, timeout: float | None = 5.0) -> dict[str, Any]:
        """
        Return a structured connectivity/debug report for this viewer.

        Includes:

        - server health/info probes
        - exact id/path-keyed identity probes for every declared dataset
        - whether the viewer's channel (its WebSocket) is connected
        - Python→viewer ping/pong roundtrip over the channel
        - frontend debug snapshot (URL/origin/userAgent as seen by the iframe)
        - ``recent_events["command_errors"]``: the commands the viewer refused
          instead of applying

        No credential is in it: ``viewer_url`` is the page's address without
        its viewer token (``viewer.viewer_url`` is the address to open), so
        the report can be pasted when asking for help.
        """
        # The report is what a person pastes when asking for help: the page's
        # address without what grants access to it (the viewer token), as the
        # page's own debug snapshot gives it. `viewer.viewer_url` opens it.
        report: dict[str, Any] = {
            "viewer_id": self._viewer_id,
            "viewer_url": public_viewer_url(self.viewer_url),
            "server_url": self.server_url,
            "displayed": self._displayed,
            "notebook_context": dict(self._context),
            "server_running": self._server is not None and self._server.is_running(),
            "channel_connected": (
                self._message_routing_registered
                and viewer_is_connected(self._viewer_id, self._viewer_token)
            ),
            "web_ui": {
                "cache_dir": str(self.web_cache_dir),
                "source": self.web_source_url,
            },
            "state": {
                "ready": self.state.ready,
                "last_event_type": self.state.last_event_type,
                "last_updated_at": self.state.last_updated_at,
            },
        }

        try:
            report["client_server_url"] = self._get_client_server_url()
        except Exception as e:
            report["client_server_url_error"] = str(e)

        # The web app this server serves.
        web = None if self._server is None else self._server.web
        if web is not None:
            report["web_ui"]["build_id"] = web.build_id
            report["web_ui"]["kept_because"] = web.unreachable
            report["web_ui"]["not_kept_because"] = web.unkept

        # ------------------------------------------------------------------
        # Server probes (no browser needed)
        # ------------------------------------------------------------------
        try:
            import urllib.request

            with urllib.request.urlopen(f"{self.server_url}/_cellucid/health", timeout=2) as f:
                report["server_health"] = json.loads(f.read().decode("utf-8"))
        except Exception as e:
            report["server_health_error"] = str(e)

        try:
            import urllib.request

            with urllib.request.urlopen(f"{self.server_url}/_cellucid/info", timeout=2) as f:
                report["server_info"] = json.loads(f.read().decode("utf-8"))
        except Exception as e:
            report["server_info_error"] = str(e)

        datasets: list[dict[str, Any]] | None = None
        try:
            import urllib.request

            with urllib.request.urlopen(f"{self.server_url}/_cellucid/datasets", timeout=2) as f:
                payload = json.loads(f.read().decode("utf-8"))
                datasets = _require_debug_dataset_list(payload)
                report["server_datasets"] = datasets
        except Exception as e:
            report["server_datasets_error"] = str(e)

        # Probe every listed store at its exact route.
        if datasets is not None:
            report["anndata_store_probes"] = {
                dataset["id"]: _probe_served_store(
                    f"{self.server_url.rstrip('/')}/{dataset['anndata']['file']['url']}"
                )
                for dataset in datasets
            }

        # The page as this server sends it.
        try:
            import urllib.request

            req = urllib.request.Request(
                f"{self.server_url}/index.html",
                headers={"User-Agent": "cellucid-python (debug_connection)"},
            )
            with urllib.request.urlopen(req, timeout=2) as f:
                data = f.read()
                report["viewer_index_probe"] = {
                    "bytes": len(data),
                    "content_type": f.headers.get("Content-Type"),
                    "as_published": web is not None
                    and hashlib.sha256(data).hexdigest() == web.inventory.assets["index.html"].sha256,
                }
        except Exception as e:
            report["viewer_index_probe_error"] = str(e)

        # ------------------------------------------------------------------
        # Recent event summary (helps debug “stuck” hooks)
        # ------------------------------------------------------------------
        try:
            with self._event_cv:
                by_type: dict[str, int] = {}
                command_errors: list[dict[str, Any]] = []
                for _seq, ev_type, payload in self._recent_events:
                    by_type[ev_type] = by_type.get(ev_type, 0) + 1
                    if ev_type == "command_error":
                        command_errors.append(payload)
                report["recent_events"] = {
                    "count": len(self._recent_events),
                    "by_type": by_type,
                    # The commands the viewer refused, oldest first. A command
                    # that failed is otherwise indistinguishable from one that
                    # applied and matched nothing.
                    "command_errors": command_errors[-_DEBUG_COMMAND_ERROR_LIMIT:],
                }
        except Exception as e:
            report["recent_events_error"] = str(e)

        # ------------------------------------------------------------------
        # Frontend roundtrip probe (requires the viewer iframe to be alive)
        # ------------------------------------------------------------------
        if not report["channel_connected"]:
            reason = (
                "The viewer's channel is not connected: display it (viewer.display()) "
                "or open viewer.viewer_url, and check that any proxy in between passes "
                "WebSockets"
            )
            report["frontend_roundtrip"] = {"ok": False, "error": reason}
            report["frontend_debug_snapshot"] = {"ok": False, "error": reason}
        else:
            req_id = secrets.token_hex(8)
            try:
                self.send_message({"type": "ping", "requestId": req_id})
                pong = self.wait_for_event(
                    "pong",
                    timeout=timeout,
                    predicate=lambda e: e.get("requestId") == req_id,
                )
                report["frontend_roundtrip"] = {"ok": True, "pong": pong}
            except Exception as e:
                report["frontend_roundtrip"] = {"ok": False, "error": str(e)}

            snap_id = secrets.token_hex(8)
            try:
                self.send_message({"type": "debug_snapshot", "requestId": snap_id})
                snap = self.wait_for_event(
                    "debug_snapshot",
                    timeout=timeout,
                    predicate=lambda e: e.get("requestId") == snap_id,
                )
                report["frontend_debug_snapshot"] = {"ok": True, "snapshot": snap}
            except Exception as e:
                report["frontend_debug_snapshot"] = {"ok": False, "error": str(e)}

        return report

    # =========================================================================
    # WEB UI CACHE UTILITIES
    # =========================================================================

    def clear_web_cache(self) -> Path:
        """Delete the copy of the web app this viewer's folder keeps."""
        from ..web_cache import clear_web_cache

        return clear_web_cache(cache_dir=self.web_cache_dir)

    def ensure_web_ui_cached(self, *, force: bool = True, show_progress: bool = True):
        """Bring this viewer's folder to the web app its address publishes now
        (``force=False``: say what is kept, asking for nothing)."""
        from ..web_cache import ensure_web_ui_cached

        return ensure_web_ui_cached(
            cache_dir=self.web_cache_dir,
            source_url=self.web_source_url,
            force=force,
            show_progress=show_progress,
        )

    # =========================================================================
    # DISPLAY & SERVER
    # =========================================================================

    @property
    def server_url(self) -> str:
        """Get the data server URL."""
        if self._server is not None:
            return self._server.url
        return f"http://127.0.0.1:{self.port}"

    def _get_client_server_url(self) -> str:
        """Return the one browser URL selected for this viewer."""
        if self._client_server_url is not None:
            return self._client_server_url
        if self._server is None:
            raise ViewerError("viewer-not-running", "The Cellucid data server has not started")
        return _require_client_server_url(str(self._server.url))

    @property
    def viewer_url(self) -> str:
        """Get the full viewer URL with anndata flag."""
        from urllib.parse import urlencode

        base = self._get_client_server_url()
        query = urlencode(
            {
                "viewer": "true",
                "viewerId": self._viewer_id,
                "viewerToken": self._viewer_token,
                "anndata": "true",
            }
        )
        return f"{base}/?{query}"

    def display(self):
        """Say where the viewer is: a link to its browser tab in a notebook,
        its address on the console otherwise.

        This viewer runs in a browser tab of its own (the page and its channel
        are served by this machine). To show a viewer inside a notebook cell,
        use :func:`show_anndata` or :class:`cellucid.jupyter.Widget`.
        """
        if not self._context["in_jupyter"]:
            console_print(f"Open the Cellucid viewer: {self.viewer_url}")
            self._displayed = True
            claim_cell(self)
            return

        from IPython.display import HTML, display

        display(HTML(self._repr_html_()))
        self._displayed = True
        claim_cell(self)

    def send_message(self, message: dict) -> bool:
        """
        Send one command to the viewer.

        This is the low-level API for sending commands to the frontend. The
        command travels on the viewer's channel (a WebSocket the viewer opens
        to this server). Before the viewer has connected -- the cell output is
        still loading, or the page is reconnecting -- the command waits and is
        sent, in order, the moment it connects; the viewer carries it out once
        it shows the dataset.

        An ``action`` whose parameters hold NumPy arrays (cells as ``uint32``
        original positions, a column's values) travels as one binary frame,
        the arrays little-endian; every other command as JSON text. Use
        :meth:`act` (or an action's own method) for actions: it checks the
        parameters by the catalog and returns the request its answer
        completes.

        Args:
            message: Dict with the command's exact keys (the shared protocol's
                ``commands``).

        Returns:
            True when the command was sent now, False when it is waiting for
            the viewer to connect.

        Raises:
            ProtocolError: The command breaks a rule of the protocol (a
                ``ValueError``). Its ``code`` names the rule: for a rule the
                viewer holds too, the code the viewer gives it
                (``"protocol-action-type"``); else the packages' own
                (``"protocol-command-credentials"``).

        Example::

            viewer.send_message({"type": "freeze"})
        """
        serialized_message = _require_frontend_message(message)
        if not self._message_routing_registered:
            raise ViewerError("viewer-stopped", "The viewer has stopped; it accepts no more commands.")
        return send_viewer_command(self._viewer_id, self._viewer_token, serialized_message)

    # =========================================================================
    # LIFECYCLE
    # =========================================================================

    def stop(self):
        """
        Stop the data server and cleanup all resources.

        This method:
        1. Stops the underlying data server (which removes its served store's scratch folder)
        2. Takes the viewer off the running ones (:func:`cellucid.viewers`)
        3. Clears all hooks
        4. Logs the cleanup

        Safe to call multiple times after a successful stop. A viewer whose
        server did not stop stays listed, so it can be stopped again.
        """
        failures: list[BaseException] = []
        with self._event_cv:
            self._stopped_reason = "the viewer was stopped"
            self._event_cv.notify_all()
        # Agent apps waiting on this viewer hear it stopped, and it is no
        # longer published to them.
        self._agent_port.stopped("the viewer was stopped")
        withdraw_viewer(self._viewer_id)
        if self._message_routing_registered:
            try:
                # Only an open page is told to freeze; a page that is not
                # connected sees its channel close instead.
                send_viewer_command(
                    self._viewer_id,
                    self._viewer_token,
                    _require_frontend_message({"type": "freeze"}),
                    queue=False,
                )
            except BaseException as error:
                failures.append(error)

        if self._server:
            try:
                self._server.stop()
            except BaseException as error:
                failures.append(error)
            else:
                self._server = None

        # Clear hooks
        self._hooks.clear()

        # Unregister from message routing
        _unregister_viewer_for_messages(self)

        if self._server is None:
            _running_viewers.pop(self._viewer_id, None)

        logger.info(f"{self.__class__.__name__} stopped")
        if failures:
            details = "; ".join(f"{type(error).__name__}: {error}" for error in failures)
            raise ViewerError("viewer-shutdown", f"Cellucid viewer shutdown failed: {details}") from failures[0]

    def __repr__(self) -> str:
        status = "running" if self._server and self._server.is_running() else "stopped"
        return f"AnnDataViewer(port={self.port}, status={status})"

    def _repr_html_(self) -> str:
        """A link that opens the viewer in a browser tab."""
        return (
            f'<a href="{html.escape(self.viewer_url, quote=True)}" target="_blank" '
            'rel="noopener">Open the Cellucid viewer</a>'
        )


def show_anndata(
    data: str | Path | anndata.AnnData | mudata.MuData,
    height: int = 600,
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
    web_source_url: str = CELLUCID_WEB_URL,
    cache_bytes: int | None = None,
) -> Widget:
    """
    Show an AnnData or MuData object, or any file Cellucid reads, in a notebook.

    Returns a :class:`cellucid.jupyter.Widget` and shows it in the cell's
    output: in JupyterLab, Jupyter Notebook 7, VS Code, Google Colab and
    Databricks it is displayed at once; in marimo, make it the cell's output
    (the last expression). The widget reaches this kernel through the
    notebook's own connection, so no port, proxy or server address is
    involved. The viewer reads the data itself, without running prepare
    first: in place with range requests where the format allows it, once
    from the start for an R object or a MatrixMarket folder. An in-memory
    AnnData, and an AnnData, MuData, Loom or 10x file not in priority order,
    are served as a Zarr store with their cells in priority order, made as
    the viewer reads it, so a subsample reads only its cells; so is a MuData
    object. An object's expression matrices are laid out gene-major in the
    background (read-only meanwhile), so the viewer opens at once; a cell of
    the notebook run again stops the widget it showed before.

    To open a viewer in a browser tab of its own instead (a script, an SSH
    tunnel), use :class:`AnnDataViewer`, or ``serve_anndata`` /
    ``cellucid serve``.

    Args:
        data: AnnData or MuData object, or path to a file or folder Cellucid
            reads (see "Supported formats"). A leading ``~`` in a path is
            expanded to the user's home directory.
        height: Height of the viewer in pixels.
        latent_key: ``obsm`` array (a latent space such as scVI or PCA) the
            viewer's outlier filter measures in, instead of the data's own
            ``uns['cellucid']['defaults']['latentKey']``. The viewer reads the
            outlier quantiles the data stores for it, or computes them on first
            use.
        var_gene_id_column: Exact column in ``var`` (``raw.var`` with
            ``expression_source="raw"``) whose values name the genes. If None,
            genes are named by the index.
        normalize_embeddings: Whether the viewer scales embeddings into its
            coordinate range.
        centroid_min_points: The fewest cells a category needs to get outlier
            quantiles (10 when None).
        dataset_name: Exact non-empty human-readable name without surrounding
            whitespace or control characters. Defaults to
            ``uns['cellucid']['name']``, else the file's name, or
            ``AnnData (<n> cells)`` for an object.
        dataset_id: Portable 1-180 byte ASCII identifier beginning with a
            letter or digit and otherwise using letters, digits, ``.``, ``_``,
            or ``-``; no trailing ``.`` or Windows device name. Defaults to
            ``uns['cellucid']['id']``, else made from the file's name without
            its extension, or from the object's label (``AnnData (N cells)``) (said in one line:
            community annotations go by it).
        obs_keys: Exact ``obs`` columns the viewer shows, in this order;
            after them it shows the ``obs`` columns Cellucid writes into the
            data later (a copy, an apply, a save into the folder, a pull). If
            None, every column is shown.
        embedding_defaults: The embedding of a dimension slot, such as
            ``{"2d": "X_tsne"}`` or ``{"2d": ("X_pca", [2, 0])}`` with 0-based
            columns. Slots not named follow the default rule, and a
            deterministic best guess fills every slot still empty.
        knn_key: The ``obsp`` matrix the viewer draws as the neighbor graph,
            such as ``"connectivities"``; read only when a view draws it. None
            follows the viewer's default rule.
        expression_source: ``"X"``, ``"raw"``, or ``"layer:<name>"``; None
            follows the viewer's default rule (``raw`` when it holds more genes
            than ``X`` or ``X`` is scaled, as Scanpy reads genes; else ``X``).
        vector_field_default: The vector field the overlay opens on:
            ``<field>`` of an obsm array ``<field>_<basis>`` drawn over
            ``X_<basis>`` (``velocity`` for ``velocity_umap``).
        modality: The modality a multimodal dataset (a MuData) opens on; None
            opens the default one. Set only for multimodal data.
        web_source_url: Where the browser loads the Cellucid app the widget shows:
            ``https://app.cellucid.com`` (the default), or the address of a
            copy you host. The browser, not the kernel, loads it.
        cache_bytes: What the kernel keeps of what it makes for a store
            served in priority order, in bytes (least recently used first
            out); None keeps a 64th of the memory this process may use, 0 nothing (as
            :func:`cellucid.serve_anndata`'s).

    Returns:
        The :class:`cellucid.jupyter.Widget`, for hooks and commands.

    Supported formats:
        - .h5ad, AnnData Zarr (folder or .zip), .h5mu, MuData Zarr, .loom,
          10x .h5 files and Cell Ranger outs/ folders: a file prepare() wrote
          read in place, any other served in priority order as the viewer
          reads it
        - MatrixMarket folders (a .mtx[.gz] file of any name, such as GEO's
          GSM..._matrix.mtx.gz) and R objects (.rds, .rda, .RData, gzipped or
          not), read once
        - In-memory AnnData and MuData objects, served in priority order as
          the viewer reads them, their expression matrices laid out gene-major
          in the background

    Example:
        >>> from cellucid import show_anndata
        >>> viewer = show_anndata(
        ...     adata,
        ...     dataset_name="Example",
        ...     dataset_id="example",
        ... )
        >>>
        >>> @viewer.on_selection
        ... def handle(event):
        ...     subset = adata[event['cells']]
        ...     sc.pl.violin(subset, 'gene1')

    Note:
        To publish a dataset for others, prepare it (or publish the .h5ad or
        Zarr store itself) and share a link; see the data loading guide.
    """
    from ._widget import Widget, show_widget

    widget = Widget(
        data,
        height=height,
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
        web_source_url=web_source_url,
        cache_bytes=cache_bytes,
    )
    try:
        show_widget(widget)
    except BaseException:
        widget.stop()
        raise
    return widget


# =============================================================================
# THE VIEWER CHANNEL
# =============================================================================
#
# The viewer page opens one WebSocket to the data server (/_cellucid/ws) and
# authenticates with the viewer id and token from its address. Commands from
# Python and events from the viewer both travel on it
# (cellucid._viewer_channel); each event reaches _handle_frontend_message on
# the socket's thread, in order, and hooks fire there. The page reaches the
# server at the same address it was loaded from, so a notebook proxy that
# carries the page carries the channel too.
#
# =============================================================================


def _register_viewer_for_messages(viewer: AnnDataViewer):
    """
    Register a viewer to receive messages from frontend.

    The viewer's channel (its WebSocket) authenticates against this
    registration, and its events are delivered to the viewer through it.
    """
    register_event_callback(
        viewer._viewer_id,
        viewer._viewer_token,
        lambda event: viewer._handle_frontend_message(event),
        # A page went: the agent calls it was running get no answer now.
        on_page_gone=lambda: viewer._agent_port.page_gone(),
        # What bounds the cells and bodies its events name: served here, or said by the viewer.
        cell_count=lambda: viewer._dataset_cell_count(),
        on_other_release=lambda refusal: viewer._hear_other_release(refusal),
        # The files its actions write for this session (`save_to`).
        on_action_file=lambda request_id, name, parts: viewer._take_file(request_id, name, parts),
    )
    viewer._message_routing_registered = True
    logger.debug(f"Registered the viewer channel of viewer {viewer._viewer_id}")


def _unregister_viewer_for_messages(viewer: AnnDataViewer):
    """Unregister a viewer from message routing."""
    if viewer._message_routing_registered:
        unregister_event_callback(viewer._viewer_id, viewer._viewer_token)
    viewer._message_routing_registered = False


def viewers() -> list[AnnDataViewer]:
    """
    The running viewers of this Python session, the first started first.

    Every viewer :func:`cellucid.show_anndata` showed or
    :class:`cellucid.AnnDataViewer` opened and nothing has stopped since: the
    way back to one whose variable was reused or never set.

    Returns:
        The viewers, each with its hooks, actions and :meth:`~AnnDataViewer.stop`.

    Example:
        >>> import cellucid
        >>> viewer = cellucid.viewers()[-1]  # the last one shown
    """
    return list(_running_viewers.values())


def stop_all() -> int:
    """
    Stop every running viewer of this Python session (:func:`viewers`).

    Each is stopped as its :meth:`~AnnDataViewer.stop` stops it: its page keeps
    the last view, its port is free again, and what it served is let go. One
    that fails does not keep the others running. Python does the same as it exits.

    Returns:
        How many viewers were stopped.

    Raises:
        ViewerError: One or more viewers did not stop (``"viewer-shutdown"``),
            after every other one was stopped; they stay listed, so it can be
            tried again.
    """
    running = viewers()
    failures: list[tuple[AnnDataViewer, Exception]] = []
    for viewer in running:
        try:
            viewer.stop()
        except Exception as error:
            failures.append((viewer, error))
    if failures:
        details = "; ".join(f"{viewer!r}: {error}" for viewer, error in failures)
        raise ViewerError(
            "viewer-shutdown", f"{len(failures)} of {len(running)} {plural(len(running), 'viewer')} did not stop: {details}"
        ) from failures[0][1]
    return len(running)


@atexit.register
def _stop_all_at_exit() -> None:
    try:
        stop_all()
    except Exception:
        logger.exception("A viewer did not stop at interpreter exit")
