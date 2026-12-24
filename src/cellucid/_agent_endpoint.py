"""
The loopback endpoint of a process whose viewers are published to agents on
this computer (:mod:`cellucid._agent_link` says when they are, and is the end
that asks): one HTTP server a process, started with its first published viewer
on a port the system picks, and one record a viewer in the agents folder.

The endpoint (``<endpoint>`` is ``http://127.0.0.1:<port>/_cellucid/agent/<viewer id>``):

- ``GET <endpoint>``: the viewer (:meth:`ViewerAgentPort.describe`).
- ``POST <endpoint>/command``: one agent command, exactly as the viewer
  protocol has it; ``202`` once sent, ``409`` with the reason when no page is
  connected to the viewer, ``400`` for a command that is not one.
- ``GET <endpoint>/events?consumer=<connection id>&wait=<seconds>``: the agent
  events for that consumer (the answers to its commands), oldest first, as
  ``{"events": [...]}``; it waits up
  to ``wait`` seconds (at most :data:`EVENT_WAIT_LIMIT_SECONDS`) for one. A
  command the page refused is ``{"type": "agent_failed", "requestId",
  "reason"}``, the viewer stopping ``{"type": "viewer_stopped", "reason"}``.

Every request carries ``Authorization: Bearer <token>``; one from a browser
(any ``Origin`` header), from another host, or naming another ``Host`` is
refused. The token is compared in constant time.
"""

from __future__ import annotations

import contextlib
import hmac
import json
import logging
import os
import secrets
import sys
import tempfile
import threading
import time
import urllib.parse
from collections import deque
from datetime import UTC, datetime
from http.server import BaseHTTPRequestHandler
from pathlib import Path
from typing import Any

from ._agent_link import (
    AGENT_RECORD_SCHEMA,
    AGENT_ROUTE,
    EVENT_WAIT_LIMIT_SECONDS,
    AgentsFolderError,
    ViewerAgentPort,
    ViewerUnavailableError,
    _require_private_folder,
    agents_dir,
    json_bytes,
)
from ._owners import owner_tag
from ._server_base import CellucidThreadingHTTPServer

logger = logging.getLogger("cellucid.agents")

#: How long a consumer that stopped asking for its events keeps them: its
#: ``cellucid mcp`` ended without saying so (killed, the app closed).
CONSUMER_IDLE_SECONDS = 120.0

#: The largest command body the endpoint reads: one tool call written by a
#: model (a model writes at most a few hundred kilobytes in one answer).
COMMAND_BODY_LIMIT_BYTES = 4 * 1024 * 1024

#: How long a connection to the endpoint may sit idle before its thread
#: closes it: longer than a client takes between one request and its next
#: (``cellucid mcp`` asks again at once), as the data server's idle bound.
CONNECTION_IDLE_SECONDS = 120.0


class _Consumer:
    __slots__ = ("events", "requests", "seen")

    def __init__(self) -> None:
        self.events: deque[dict[str, Any]] = deque()
        self.requests: set[str] = set()
        self.seen = time.monotonic()


class _PublishedViewer:
    """One viewer behind the endpoint: its port, its record, and the queue of
    each consumer (one ``cellucid mcp`` connection) of its events."""

    def __init__(self, viewer_id: str, port: ViewerAgentPort, runtime: str) -> None:
        self.viewer_id = viewer_id
        self.port = port
        self.runtime = runtime
        self.token = secrets.token_hex(32)
        self.lock = threading.Condition()
        self.consumers: dict[str, _Consumer] = {}
        self.record_path: Path | None = None
        self.stopped: str | None = None

    def sweep(self, keep: str | None = None) -> None:
        """Drop the consumers silent for :data:`CONSUMER_IDLE_SECONDS` (their
        ``cellucid mcp`` ended without saying so): their calls are stopped in
        the page (a question withdrawn, a change rolled back) and what waited
        for them is let go. The caller holds ``lock``."""
        now = time.monotonic()
        for other, stale in list(self.consumers.items()):
            if now - stale.seen > CONSUMER_IDLE_SECONDS and other != keep:
                for request_id in stale.requests:
                    with contextlib.suppress(Exception):
                        self.port.cancel(request_id)
                del self.consumers[other]

    def consumer(self, name: str) -> _Consumer:
        now = time.monotonic()
        self.sweep(keep=name)
        entry = self.consumers.get(name)
        if entry is None:
            entry = self.consumers[name] = _Consumer()
        entry.seen = now
        return entry

    def push(self, name: str, event: dict[str, Any]) -> None:
        with self.lock:
            entry = self.consumers.get(name)
            if entry is None:
                return
            entry.events.append(event)
            if event["type"] in {"agent_result", "agent_failed"}:
                entry.requests.discard(event["requestId"])
            self.lock.notify_all()

    def stop(self, reason: str) -> None:
        with self.lock:
            self.stopped = reason
            for entry in self.consumers.values():
                entry.events.append({"type": "viewer_stopped", "reason": reason})
            self.lock.notify_all()


class _AgentEndpoint:
    """The process's one loopback endpoint for agents (started with its first published viewer)."""

    def __init__(self) -> None:
        self.viewers: dict[str, _PublishedViewer] = {}
        self.lock = threading.Lock()
        endpoint = self

        class Handler(_EndpointHandler):
            owner = endpoint

        # The package's server: a client that goes mid-request is no error
        # printed in a notebook, and on Windows its port is bound exclusively.
        self.server = CellucidThreadingHTTPServer(("127.0.0.1", 0), Handler)
        self.port = int(self.server.server_address[1])
        self.thread = threading.Thread(target=self.server.serve_forever, name="cellucid-agents", daemon=True)
        self.thread.start()
        # Consumers that went silent are swept on a clock, not only when another one asks.
        self.sweeper = threading.Thread(target=self._sweep_forever, name="cellucid-agents-sweep", daemon=True)
        self.sweeper.start()

    def _sweep_forever(self) -> None:
        while True:
            time.sleep(CONSUMER_IDLE_SECONDS / 4)
            with self.lock:
                viewers = list(self.viewers.values())
            for published in viewers:
                with published.lock:
                    published.sweep()

    def url_of(self, viewer_id: str) -> str:
        return f"http://127.0.0.1:{self.port}/{AGENT_ROUTE}/{viewer_id}"


_endpoint: _AgentEndpoint | None = None
_endpoint_lock = threading.Lock()


def publish_viewer(viewer_id: str, port: ViewerAgentPort, *, runtime: str) -> None:
    """Publish a viewer to agents on this computer when agent access is on:
    its record in the agents folder, its commands and events on this
    process's endpoint. While the folder does not exist (no ``cellucid mcp``
    has run), nothing is published, no endpoint is started and nothing is
    written: a viewer never makes the folder. A folder that cannot be written,
    that is not this user's alone, or that ``CELLUCID_AGENTS_DIR`` names
    relatively leaves the viewer unpublished, said in the log: the viewer
    works on, and ``cellucid mcp --open`` still reaches its own."""
    global _endpoint
    try:
        folder = agents_dir()
        if not folder.exists():
            return
        _require_private_folder(folder)
        with _endpoint_lock:
            if _endpoint is None:
                _endpoint = _AgentEndpoint()
            endpoint = _endpoint
        published = _PublishedViewer(viewer_id, port, runtime)
        with endpoint.lock:
            endpoint.viewers[viewer_id] = published
        description = port.describe()
        published.record_path = _write_record(
            folder,
            {
                "schema": AGENT_RECORD_SCHEMA,
                "viewer": viewer_id,
                "runtime": runtime,
                "owner": owner_tag(),
                "started": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%S.%fZ"),
                "dataset": description.get("dataset"),
                "url": description.get("url"),
                "endpoint": endpoint.url_of(viewer_id),
                "token": published.token,
            }
        )
    except (OSError, ValueError, AgentsFolderError) as error:
        # Not published: nothing of it stays behind the endpoint.
        endpoint_now = _endpoint
        if endpoint_now is not None:
            with endpoint_now.lock:
                endpoint_now.viewers.pop(viewer_id, None)
        logger.warning("This viewer is not published to agents on this computer: %s", error)
    except Exception:
        # Publication is the agents' way in, never the viewer's own work: a
        # defect here is reported in full and the viewer goes on.
        logger.warning("This viewer could not be published to agents on this computer", exc_info=True)


def withdraw_viewer(viewer_id: str, reason: str = "the viewer was stopped") -> None:
    """Withdraw a published viewer: its record goes, its consumers hear it stopped."""
    endpoint = _endpoint
    if endpoint is None:
        return
    with endpoint.lock:
        published = endpoint.viewers.pop(viewer_id, None)
    if published is None:
        return
    published.stop(reason)
    if published.record_path is not None:
        with contextlib.suppress(OSError):
            published.record_path.unlink()


def _write_record(folder: Path, record: dict[str, Any]) -> Path:
    """Write one record atomically into the agents folder, which exists and was checked."""
    target = folder / f"{record['viewer']}.json"
    descriptor, temporary = tempfile.mkstemp(dir=folder, prefix=".", suffix=".tmp")
    try:
        if sys.platform != "win32":
            os.fchmod(descriptor, 0o600)
        with os.fdopen(descriptor, "wb") as handle:
            handle.write(json_bytes(record))
        os.replace(temporary, target)
    except BaseException:
        with contextlib.suppress(OSError):
            os.unlink(temporary)
        raise
    return target


class _EndpointHandler(BaseHTTPRequestHandler):
    owner: _AgentEndpoint
    server_version = "cellucid-agents"
    protocol_version = "HTTP/1.1"
    # A connection that sends nothing (its next request) for this long is
    # closed, so it holds no thread: anyone on this computer can open one
    # without the token. A waiting GET .../events does not read the socket,
    # so the wait is not cut short by this.
    timeout = CONNECTION_IDLE_SECONDS

    def log_message(self, format: str, *args: Any) -> None:  # noqa: A002 - the base class's name
        logger.debug("agents endpoint: " + format, *args)

    def _answer(self, status: int, value: dict[str, Any]) -> None:
        body = json_bytes(value)
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _viewer(self) -> tuple[_PublishedViewer, str, dict[str, list[str]]] | None:
        """The viewer a request names, after its checks; None once answered."""
        if self.headers.get("Origin") is not None:
            self._answer(403, {"error": "Browsers cannot use this endpoint."})
            return None
        host = (self.headers.get("Host") or "").rsplit(":", 1)[0]
        if host not in {"127.0.0.1", "localhost"} or self.client_address[0] != "127.0.0.1":
            self._answer(403, {"error": "Only this computer can use this endpoint."})
            return None
        parts = urllib.parse.urlsplit(self.path)
        segments = parts.path.strip("/").split("/")
        if len(segments) < 3 or "/".join(segments[:2]) != AGENT_ROUTE:
            self._answer(404, {"error": "Not found."})
            return None
        with self.owner.lock:
            published = self.owner.viewers.get(segments[2])
        if published is None:
            self._answer(404, {"error": "This viewer is not published (it stopped)."})
            return None
        given = (self.headers.get("Authorization") or "").removeprefix("Bearer ")
        if not hmac.compare_digest(given.encode("utf-8"), published.token.encode("utf-8")):
            self._answer(401, {"error": "The token does not match this viewer."})
            return None
        return published, "/".join(segments[3:]), urllib.parse.parse_qs(parts.query)

    def do_GET(self) -> None:  # noqa: N802 - the base class's name
        found = self._viewer()
        if found is None:
            return
        published, rest, query = found
        if rest == "":
            self._answer(200, {"schema": AGENT_RECORD_SCHEMA, "viewer": published.port.describe()})
            return
        if rest != "events":
            self._answer(404, {"error": "Not found."})
            return
        consumer = (query.get("consumer") or [""])[0]
        try:
            wait = min(max(float((query.get("wait") or ["0"])[0]), 0.0), EVENT_WAIT_LIMIT_SECONDS)
        except ValueError:
            wait = 0.0
        if not consumer:
            self._answer(400, {"error": "Name the consumer (?consumer=<connection id>)."})
            return
        deadline = time.monotonic() + wait
        with published.lock:
            entry = published.consumer(consumer)
            while not entry.events and published.stopped is None:
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    break
                published.lock.wait(remaining)
            events = list(entry.events)
            entry.events.clear()
            if published.stopped is not None and not any(event["type"] == "viewer_stopped" for event in events):
                events.append({"type": "viewer_stopped", "reason": published.stopped})
        self._answer(200, {"events": events})

    def do_POST(self) -> None:  # noqa: N802 - the base class's name
        found = self._viewer()
        if found is None:
            return
        published, rest, _query = found
        if rest != "command":
            self._answer(404, {"error": "Not found."})
            return
        try:
            length = int(self.headers.get("Content-Length") or "0")
        except ValueError:
            length = 0
        if length <= 0 or length > COMMAND_BODY_LIMIT_BYTES:
            self._answer(400, {"error": "A command is one JSON object."})
            return
        try:
            command = json.loads(self.rfile.read(length).decode("utf-8"))
        except (UnicodeDecodeError, ValueError, RecursionError):
            self._answer(400, {"error": "A command is one JSON object."})
            return
        try:
            self._run(published, command)
        except ViewerUnavailableError as error:
            self._answer(409, {"error": str(error)})
            return
        except (TypeError, ValueError, KeyError) as error:
            self._answer(400, {"error": str(error)})
            return
        except RecursionError:
            self._answer(400, {"error": "The command is nested more deeply than this package reads."})
            return
        self._answer(202, {})

    @staticmethod
    def _run(published: _PublishedViewer, command: Any) -> None:
        if type(command) is not dict or type(command.get("type")) is not str:
            raise TypeError("A command is one JSON object with its type.")
        kind = command["type"]
        request_id = command.get("requestId")
        if type(request_id) is not str:
            raise TypeError("A command names its requestId.")
        port = published.port
        if kind == "agent_list":
            connection = command["connection"]
            name = connection["id"]
            with published.lock:
                published.consumer(name)

            def list_in_background() -> None:
                try:
                    tools = port.list_tools(connection, timeout=60.0)
                except (ViewerUnavailableError, TimeoutError) as error:
                    published.push(name, {"type": "agent_failed", "requestId": request_id, "reason": str(error)})
                    return
                published.push(name, {"type": "agent_tools", "requestId": request_id, "tools": tools})

            threading.Thread(target=list_in_background, name="cellucid-agent-list", daemon=True).start()
            return
        if kind == "agent_call":
            connection = command["connection"]
            name = connection["id"]
            with published.lock:
                published.consumer(name).requests.add(request_id)

            def listener(event: str, data: dict[str, Any]) -> None:
                if event == "result":
                    published.push(name, {"type": "agent_result", "requestId": request_id, "result": data["result"]})
                elif event == "waiting":
                    published.push(name, {"type": "agent_progress", "requestId": request_id, **data})
                elif event == "asking":
                    published.push(name, {"type": "agent_asking", "requestId": request_id, **data})
                elif event == "answered":
                    published.push(name, {"type": "agent_answered", "requestId": request_id, **data})
                elif event == "stopped":
                    published.push(name, {"type": "viewer_stopped", "reason": data["reason"]})
                else:
                    published.push(name, {"type": "agent_failed", "requestId": request_id, "reason": data["reason"]})

            try:
                port.start_call(request_id, command["tool"], command["args"], command["agent"], connection, listener)
            except BaseException:
                with published.lock:
                    published.consumer(name).requests.discard(request_id)
                raise
            return
        if kind == "agent_cancel":
            port.cancel(request_id)
            return
        if kind == "agent_answer":
            port.answer(request_id, command["allowed"] is True)
            return
        raise ValueError(f"{kind!r} is no agent command.")
