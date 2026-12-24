"""
Local agent connections: how ``cellucid mcp`` reaches a Cellucid viewer.

An agent app on this computer (Claude Code, Claude Desktop, Cursor) runs
``cellucid mcp`` (:mod:`cellucid.mcp`), a local MCP server over stdio. Each of
its tool calls is carried to a viewer page over that viewer's channel as an
agent command (``agent_list``, ``agent_call``, ``agent_cancel``,
``agent_answer``; ``viewer_protocol.json``), and the page runs it exactly as
it runs a connector agent's call: as the agent, through a connection of kind
``local``, under the person's permissions, asked in the confirm card, one
turn the person can Stop and undo. The page answers with agent events
(``agent_tools``, ``agent_result``, ``agent_progress``, ``agent_asking``, ``agent_answered``).

Two ways to a viewer, one interface (:class:`ViewerLink`):

- **In the same process** (``cellucid mcp --open <file>`` serves the viewer
  itself): the viewer's :class:`ViewerAgentPort` sends the commands on its
  channel and hands each answer to whoever waits for it.
- **In another process** (a notebook, a script, an R session): once the
  person has turned agent access on, every viewer with a channel is published
  to agents on this computer. Agent access is on while the agents folder
  (:func:`agents_dir`) exists: ``cellucid mcp`` (or cellucid-r's
  ``cellucid_mcp()``) makes it when it starts (:func:`turn_on_agent_access`),
  and a viewer never does, so nothing is written to the person's files until
  they connect an agent app. The viewer's process runs one loopback HTTP
  endpoint (:mod:`cellucid._agent_endpoint`, started with the first published
  viewer, on a port the system picks) and writes one record per viewer into the
  agents folder: where the endpoint is and the secret token it takes,
  readable by this user only. ``cellucid mcp`` reads the
  records (:func:`discover_viewers`) and drives one through
  :class:`RemoteViewerLink`. cellucid-r publishes its viewers the same way,
  so either package's ``cellucid mcp`` drives either package's viewer.
"""

from __future__ import annotations

import contextlib
import json
import logging
import os
import sys
import threading
import time
import urllib.parse
from collections.abc import Callable
from functools import cache
from pathlib import Path
from typing import Any, Protocol

from ._owners import owner_gone, owner_here
from ._refusal import CodedError

logger = logging.getLogger("cellucid.agents")

#: The version of a viewer record and of the endpoint's answers.
AGENT_RECORD_SCHEMA = 3

#: The route every viewer's endpoint is under.
AGENT_ROUTE = "_cellucid/agent"

#: The longest a ``GET .../events`` waits for an event before answering none.
EVENT_WAIT_LIMIT_SECONDS = 25.0

#: What a call's listener hears: ``waiting`` while the call takes long, with
#: what it is doing (``message``), ``asking`` and ``answered`` while the person
#: is asked (each any number of times), then exactly one of ``result``
#: (the MCP tool result), ``failed`` (the page refused the command:
#: ``reason``) or ``stopped`` (the viewer stopped or its page went: ``reason``).
CALL_EVENT_KINDS = ("waiting", "asking", "answered", "result", "failed", "stopped")

CallListener = Callable[[str, dict[str, Any]], None]


def json_bytes(value: Any) -> bytes:
    """JSON as UTF-8, for a pipe, a socket or a file. Text can hold half of a
    surrogate pair (a page that cut a name in the middle of a character
    sends it escaped), which UTF-8 cannot write: such a value is written with
    every character past ASCII escaped, and none is lost."""
    try:
        return json.dumps(value, ensure_ascii=False, separators=(",", ":")).encode()
    except UnicodeEncodeError:
        return json.dumps(value, separators=(",", ":")).encode()


class ViewerUnavailableError(CodedError, RuntimeError):
    """No page shows the viewer now, or the viewer stopped: one sentence
    that says which, and ``code``, which cellucid-r names the same
    (``"agent-viewer-stopped"``)."""


class ViewerLink(Protocol):
    """One viewer an agent connection drives, wherever it runs."""

    def describe(self) -> dict[str, Any]: ...

    def connected(self) -> bool: ...

    def list_tools(self, connection: dict[str, Any], timeout: float) -> list[dict[str, Any]]: ...

    def start_call(
        self,
        request_id: str,
        tool: str,
        args: dict[str, Any],
        agent: str,
        connection: dict[str, Any],
        listener: CallListener,
    ) -> None: ...

    def cancel(self, request_id: str) -> None: ...

    def answer(self, request_id: str, allowed: bool) -> None: ...

    def close(self) -> None: ...


#: A call whose viewer page went (reloaded or closed) before it was answered.
PAGE_GONE = (
    "The Cellucid viewer's page went (it was reloaded or closed) before this call ended, so whether it "
    "was done is not known. Read the history (history_get) before trying again."
)

#: A call the viewer page refused to read (an older page): ``{reason}`` is the page's.
NOT_TAKEN = "The Cellucid viewer page did not take the call: {reason} Ask the person to reload the viewer's page."

#: A call whose viewer stopped before it was answered.
STOPPED = "The Cellucid viewer stopped ({reason}); nothing more was done."

#: The agents folder shared with others: refused, never used.
FOLDER_UNSAFE = (
    "The agents folder {folder} is not this user's alone ({why}), so no viewer is published there or "
    "read from it. Make it yours and not writable by others (chmod 700), or set CELLUCID_AGENTS_DIR."
)

def not_open_sentence(description: dict[str, Any]) -> str:
    """What an agent reads when no page shows a viewer now: open its page
    again (the address its program printed: it carries the viewer's secret,
    which an agent is never given), or show its notebook cell again."""
    name = (description.get("dataset") or {}).get("name") or "the dataset"
    url = description.get("url")
    if url:
        return (
            f"No page shows the Cellucid viewer of {name} (served at {url}) now. Ask the person to open "
            "its page again (the viewer address its program printed, or reload the page), then try again."
        )
    return (
        f"No page shows the Cellucid viewer of {name} now. Ask the person to show it again "
        "(run the notebook cell that shows it), then try again."
    )


# =============================================================================
# One viewer's end, in its own process
# =============================================================================


class ViewerAgentPort:
    """A viewer's end of local agent connections (:class:`ViewerLink`).

    ``send`` sends one command on the viewer's channel (it is checked and
    serialized there); ``connected`` says whether a page holds the channel
    now; ``describe`` names the viewer (:meth:`describe`). The viewer hands
    every agent event to :meth:`deliver`, a ``command_error`` of an agent
    command to :meth:`command_failed`, and calls :meth:`stopped` when it
    stops; each reaches whoever waits for it, on the channel's thread.

    Whoever shows the viewer in a page nobody sees may end that page while
    nothing is asked of it (:meth:`rest`). The viewer takes calls as before:
    the next one, from this process or another, has the page shown again first.
    """

    def __init__(
        self,
        *,
        send: Callable[[dict[str, Any]], object],
        connected: Callable[[], bool],
        describe: Callable[[], dict[str, Any]],
    ) -> None:
        self._send = send
        self._connected = connected
        self._describe = describe
        self._lock = threading.Lock()
        self._calls: dict[str, CallListener] = {}
        self._lists: dict[str, list[Any]] = {}
        self._stopped: str | None = None
        #: When something was asked of the page last, or answered.
        self._used = time.monotonic()
        #: Shows the page again, while it rests; raises :class:`ViewerUnavailableError` where it cannot.
        self._wake: Callable[[], None] | None = None

    # -- the viewer's side -------------------------------------------------

    def deliver(self, event: str, data: dict[str, Any]) -> None:
        """One agent event from the page (``data`` without its ``type``)."""
        request_id = data["requestId"]
        if event == "agent_tools":
            self._settle_list(request_id, ("tools", data["tools"]))
            return
        with self._lock:
            listener = self._calls.get(request_id)
            if event == "agent_result":
                self._ended(request_id)
        if listener is None:
            return
        if event == "agent_result":
            self._hear(listener, "result", {"result": data["result"]})
        elif event == "agent_progress":
            self._hear(listener, "waiting", {"message": data["message"]})
        elif event == "agent_asking":
            self._hear(listener, "asking", {"message": data["message"], "detail": data["detail"]})
        elif event == "agent_answered":
            self._hear(listener, "answered", {"allowed": data["allowed"]})

    def command_failed(self, data: dict[str, Any]) -> None:
        """The page refused an agent command (its ``command_error``): an old
        page, or a command it could not read."""
        request_id = data.get("requestId")
        if request_id is None:
            return
        reason = NOT_TAKEN.format(reason=data["reason"])
        if data["command"] == "agent_list":
            self._settle_list(request_id, ("failed", reason))
            return
        with self._lock:
            listener = self._ended(request_id)
        if listener is not None:
            self._hear(listener, "failed", {"reason": reason})

    def page_gone(self) -> None:
        """The page holding the channel went (closed, reloaded, its link
        dropped): no answer of a call it was running will come, so each
        fails now with the sentence an agent reads (:data:`PAGE_GONE`). One
        made since the page rests was not sent to it: it waits for the next."""
        with self._lock:
            if self._wake is not None:
                return
            calls = list(self._calls.values())
            self._calls.clear()
            lists = list(self._lists)
        for listener in calls:
            self._hear(listener, "failed", {"reason": PAGE_GONE})
        for request_id in lists:
            self._settle_list(request_id, ("failed", PAGE_GONE))

    def stopped(self, reason: str) -> None:
        """The viewer stopped: everything waiting ends with ``reason``."""
        with self._lock:
            self._stopped = reason
            calls = list(self._calls.values())
            self._calls.clear()
            lists = list(self._lists)
        for listener in calls:
            self._hear(listener, "stopped", {"reason": reason})
        for request_id in lists:
            self._settle_list(request_id, ("stopped", reason))

    # -- a page at rest --------------------------------------------------------

    def quiet_for(self) -> float:
        """For how many seconds nothing was asked of the page: 0 while a call is not answered."""
        with self._lock:
            return 0.0 if self._calls or self._lists else time.monotonic() - self._used

    def rest(self, seconds: float, wake: Callable[[], None]) -> bool:
        """Let the page end, where nothing was asked of it for ``seconds``;
        returns whether it may. From here on each call has ``wake`` show it
        again, until :meth:`awake` says it is there: a call made at the same
        moment is either seen here or wakes it, so none meets a page that ends."""
        with self._lock:
            if self._stopped is not None or self._calls or self._lists or time.monotonic() - self._used < seconds:
                return False
            self._wake = wake
            return True

    def awake(self) -> None:
        """The page is shown again."""
        with self._lock:
            self._wake = None

    # -- the agent's side (ViewerLink) ---------------------------------------

    def describe(self) -> dict[str, Any]:
        return {**self._describe(), "connected": self.connected()}

    def connected(self) -> bool:
        if self._stopped is not None:
            return False
        return self._wake is not None or self.page_there()

    def page_there(self) -> bool:
        """Whether a page holds the channel now."""
        try:
            return bool(self._connected())
        except LookupError:
            return False

    def _require_open(self) -> None:
        if self._stopped is not None:
            raise ViewerUnavailableError("agent-viewer-stopped", f"The Cellucid viewer stopped ({self._stopped}).")
        if not self.connected():
            raise ViewerUnavailableError("agent-viewer-not-shown", not_open_sentence(self._describe()))

    def list_tools(self, connection: dict[str, Any], timeout: float) -> list[dict[str, Any]]:
        """The tools as ``connection`` may use them, from the page."""
        self._require_open()
        request_id = f"{connection['id']}-list-{os.urandom(4).hex()}"
        slot: list[Any] = [threading.Event(), None]
        with self._lock:
            self._lists[request_id] = slot
            wake = self._wake
        try:
            if wake is not None:
                wake()
            self._send({"type": "agent_list", "requestId": request_id, "connection": dict(connection)})
            if not slot[0].wait(timeout):
                raise TimeoutError("The Cellucid viewer did not list its tools in time.")
        finally:
            with self._lock:
                self._lists.pop(request_id, None)
                self._used = time.monotonic()
        kind, value = slot[1]
        if kind == "tools":
            return list(value)
        if kind == "failed":
            raise ViewerUnavailableError("agent-tools-not-listed", f"The Cellucid viewer page did not list its tools: {value}")
        raise ViewerUnavailableError("agent-viewer-stopped", f"The Cellucid viewer stopped ({value}).")

    def start_call(
        self,
        request_id: str,
        tool: str,
        args: dict[str, Any],
        agent: str,
        connection: dict[str, Any],
        listener: CallListener,
    ) -> None:
        """Send one call; ``listener`` hears its events (:data:`CALL_EVENT_KINDS`)."""
        self._require_open()
        command = {
            "type": "agent_call",
            "requestId": request_id,
            "tool": tool,
            "args": args,
            "agent": agent,
            "connection": dict(connection),
        }
        with self._lock:
            self._calls[request_id] = listener
            wake = self._wake
        if wake is not None:
            # Whoever sends it does not wait while the page is shown again.
            threading.Thread(target=self._send_awake, args=(wake, command), name="cellucid-agent-wake", daemon=True).start()
            return
        try:
            self._send(command)
        except BaseException:
            with self._lock:
                self._ended(request_id)
            raise

    def _send_awake(self, wake: Callable[[], None], command: dict[str, Any]) -> None:
        """Send a call made while the page rests, once it is there; one given up meanwhile is not sent."""
        try:
            wake()
            with self._lock:
                wanted = command["requestId"] in self._calls
            if wanted:
                self._send(command)
        except Exception as error:  # heard by whoever made the call
            with self._lock:
                listener = self._ended(command["requestId"])
            if listener is not None:
                self._hear(listener, "failed", {"reason": str(error)})

    def cancel(self, request_id: str) -> None:
        with self._lock:
            waiting = self._ended(request_id) is not None
        if waiting and self.connected():
            self._send({"type": "agent_cancel", "requestId": request_id})

    def answer(self, request_id: str, allowed: bool) -> None:
        if self.connected():
            self._send({"type": "agent_answer", "requestId": request_id, "allowed": bool(allowed)})

    def close(self) -> None:
        """Nothing to close: the viewer owns its channel."""

    # -- helpers -------------------------------------------------------------

    def _ended(self, request_id: str) -> CallListener | None:
        """A call ended, whichever way: its listener, or None where it had ended before. The caller holds the lock."""
        self._used = time.monotonic()
        return self._calls.pop(request_id, None)

    def _settle_list(self, request_id: str, outcome: tuple[str, Any]) -> None:
        with self._lock:
            slot = self._lists.get(request_id)
        if slot is not None and slot[1] is None:
            slot[1] = outcome
            slot[0].set()

    @staticmethod
    def _hear(listener: CallListener, kind: str, data: dict[str, Any]) -> None:
        try:
            listener(kind, data)
        except Exception:
            logger.exception("An agent call listener failed")


# =============================================================================
# The agents folder: one record per published viewer
# =============================================================================


def agents_dir() -> Path:
    """The folder of this user's published viewers.

    ``$CELLUCID_AGENTS_DIR`` when set (an absolute path; a relative one is
    refused with :class:`AgentsFolderError`), else
    ``<user cache>/cellucid/agents``: ``%LOCALAPPDATA%`` on Windows,
    ``~/Library/Caches`` on macOS, ``$XDG_CACHE_HOME`` or ``~/.cache``
    elsewhere -- the same folder cellucid-r reads and writes, so either
    package's ``cellucid mcp`` finds either package's viewers.
    """
    override = os.environ.get("CELLUCID_AGENTS_DIR", "")
    if override:
        path = Path(override)
        if not path.is_absolute():
            # Refused as a folder shared with others is: nothing is published
            # or read, and this is the sentence an agent reads (as cellucid-r's).
            raise AgentsFolderError("agent-folder-path", "CELLUCID_AGENTS_DIR must be an absolute path")
        return path
    if sys.platform == "win32":
        local = os.environ.get("LOCALAPPDATA", "")
        base = Path(local) if local and Path(local).is_absolute() else Path.home() / "AppData" / "Local"
    elif sys.platform == "darwin":
        base = Path.home() / "Library" / "Caches"
    else:
        xdg = os.environ.get("XDG_CACHE_HOME", "")
        base = Path(xdg) if xdg and Path(xdg).is_absolute() else Path.home() / ".cache"
    return base / "cellucid" / "agents"


#: The keys of a viewer record, exactly (cellucid-r writes the same).
RECORD_FIELDS = frozenset(
    {"schema", "viewer", "runtime", "owner", "started", "dataset", "url", "endpoint", "token"}
)

#: The hosts an endpoint may name: this computer's loopback, nothing else.
LOOPBACK_HOSTS = frozenset({"127.0.0.1", "localhost", "::1"})


class AgentsFolderError(CodedError, RuntimeError):
    """The agents folder is refused (not this user's alone, or named by a
    relative ``CELLUCID_AGENTS_DIR``): one sentence that says why, and
    ``code`` (``"agent-folder-path"``)."""


def _require_private_folder(folder: Path) -> None:
    """On POSIX, the agents folder must be this user's and writable by no one
    else: a record names an endpoint and its secret, and a folder others can
    write could hand ``cellucid mcp`` a record of theirs. A home folder
    shared between machines is fine (records name their owner's computer)."""
    if sys.platform == "win32":
        return
    status = folder.stat()
    if status.st_uid != os.getuid():
        raise AgentsFolderError("agent-folder-owner", FOLDER_UNSAFE.format(folder=folder, why="another user owns it"))
    if status.st_mode & 0o022:
        raise AgentsFolderError("agent-folder-shared", FOLDER_UNSAFE.format(folder=folder, why="others may write in it"))


def turn_on_agent_access() -> Path:
    """Turn agent access on (``cellucid mcp``, when it starts): the agents
    folder, made (0700) when missing, and checked. Only the local agent
    server makes it; a viewer publishes into it only once it exists
    (:func:`publish_viewer`)."""
    folder = agents_dir()
    if not folder.exists():
        folder.mkdir(parents=True, exist_ok=True)
        if sys.platform != "win32":
            os.chmod(folder, 0o700)
    _require_private_folder(folder)
    return folder


def _is_loopback_endpoint(endpoint: str) -> bool:
    try:
        parts = urllib.parse.urlsplit(endpoint)
    except ValueError:
        return False
    return parts.scheme == "http" and parts.hostname in LOOPBACK_HOSTS and parts.port is not None


def _text(value: object) -> bool:
    return type(value) is str and value != ""


def _read_record(path: Path) -> dict[str, Any] | None:
    """A viewer record, or None for anything that is not exactly one: every
    field of its type, its endpoint on this computer's loopback. A record of
    another shape or schema is not read, and nothing is said of it."""
    try:
        record = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if type(record) is not dict or set(record) != RECORD_FIELDS or record["schema"] != AGENT_RECORD_SCHEMA:
        return None
    dataset = record["dataset"]
    if not (
        all(_text(record[key]) for key in ("viewer", "runtime", "owner", "started", "endpoint", "token"))
        and (record["url"] is None or _text(record["url"]))
        and (dataset is None or (type(dataset) is dict and set(dataset) == {"id", "name"} and all(_text(dataset[key]) for key in ("id", "name"))))
        and _is_loopback_endpoint(record["endpoint"])
    ):
        return None
    return record


def discover_viewers() -> list[dict[str, Any]]:
    """Every published viewer of this user whose process still runs on this
    computer, in this process-id namespace, newest first. Records whose process
    ended are removed; another computer's or container's (a home folder shared
    between machines) are left alone, as ``_owners.py`` judges an owner. A
    folder that is not this user's alone is refused (:class:`AgentsFolderError`)."""
    folder = agents_dir()
    if not folder.exists():
        return []
    _require_private_folder(folder)
    try:
        paths = sorted(folder.glob("*.json"))
    except OSError:
        return []
    records = []
    for path in paths:
        record = _read_record(path)
        if record is None or not owner_here(record["owner"]):
            continue
        if owner_gone(record["owner"]):
            with contextlib.suppress(OSError):
                path.unlink()
            continue
        records.append(record)
    records.sort(key=lambda record: record["started"], reverse=True)
    return records


# =============================================================================
# A viewer in another process
# =============================================================================


@cache
def _no_proxy() -> Any:
    """What opens an endpoint's address, never through a proxy: it is on this
    computer. Made with the first request: a server that starts where no other
    process publishes a viewer needs none."""
    import urllib.request

    return urllib.request.build_opener(urllib.request.ProxyHandler({}))


def _endpoint_request(
    record: dict[str, Any], method: str, path: str, body: dict[str, Any] | None = None, timeout: float = 10.0
) -> tuple[int, dict[str, Any]]:
    """One request to a published viewer's endpoint: its status and JSON answer."""
    import urllib.error
    import urllib.request

    data = None if body is None else json.dumps(body).encode("utf-8")
    request = urllib.request.Request(
        f"{record['endpoint']}{path}",
        data=data,
        method=method,
        headers={
            "Authorization": f"Bearer {record['token']}",
            **({"Content-Type": "application/json"} if data is not None else {}),
        },
    )
    try:
        with _no_proxy().open(request, timeout=timeout) as response:
            payload = json.loads(response.read().decode("utf-8") or "{}")
            return response.status, payload if type(payload) is dict else {}
    except urllib.error.HTTPError as error:
        try:
            payload = json.loads(error.read().decode("utf-8") or "{}")
        except ValueError:
            payload = {}
        return error.code, payload if type(payload) is dict else {}


def describe_record(record: dict[str, Any]) -> dict[str, Any]:
    """A published viewer as its process describes it now; from its record,
    and not connected, when its process does not answer."""
    try:
        status, payload = _endpoint_request(record, "GET", "", timeout=5.0)
    except (OSError, ValueError):
        status, payload = 0, {}
    if status == 200 and type(payload.get("viewer")) is dict:
        return dict(payload["viewer"])
    return {
        "viewer": record["viewer"],
        "runtime": record["runtime"],
        "dataset": record["dataset"],
        "url": record["url"],
        "connected": False,
    }


class RemoteViewerLink:
    """A viewer another process published (:class:`ViewerLink`), driven over
    its endpoint. One thread reads the events of this connection (the
    consumer) and hands each to whoever waits for it."""

    def __init__(self, record: dict[str, Any], consumer: str) -> None:
        self.record = record
        self._consumer = consumer
        self._lock = threading.Lock()
        self._calls: dict[str, CallListener] = {}
        self._lists: dict[str, list[Any]] = {}
        self._stopped: str | None = None
        self._closed = threading.Event()
        self._reader = threading.Thread(target=self._read_events, name="cellucid-agent-events", daemon=True)
        self._reader.start()

    def _request(
        self, method: str, path: str, body: dict[str, Any] | None = None, timeout: float = 10.0
    ) -> tuple[int, dict[str, Any]]:
        return _endpoint_request(self.record, method, path, body, timeout)

    def describe(self) -> dict[str, Any]:
        description = describe_record(self.record)
        if self._stopped is not None:
            description["connected"] = False
        return description

    def connected(self) -> bool:
        return self._stopped is None and bool(self.describe().get("connected"))

    def _command(self, command: dict[str, Any]) -> None:
        if self._stopped is not None:
            raise ViewerUnavailableError("agent-viewer-stopped", f"The Cellucid viewer stopped ({self._stopped}).")
        try:
            status, payload = self._request("POST", "/command", command)
        except (OSError, ValueError) as error:
            raise ViewerUnavailableError("agent-viewer-unreachable", f"The Cellucid viewer's process cannot be reached ({error}).") from error
        if status == 202:
            return
        reason = payload.get("error") or f"its process answered {status}"
        if status == 409:
            raise ViewerUnavailableError("agent-viewer-not-shown", str(reason))
        if status in {401, 404}:
            raise ViewerUnavailableError("agent-viewer-stopped", f"The Cellucid viewer is gone ({reason}).")
        raise ValueError(str(reason))

    def list_tools(self, connection: dict[str, Any], timeout: float) -> list[dict[str, Any]]:
        request_id = f"{connection['id']}-list-{os.urandom(4).hex()}"
        slot: list[Any] = [threading.Event(), None]
        with self._lock:
            self._lists[request_id] = slot
        try:
            self._command({"type": "agent_list", "requestId": request_id, "connection": dict(connection)})
            if not slot[0].wait(timeout):
                raise TimeoutError("The Cellucid viewer did not list its tools in time.")
        finally:
            with self._lock:
                self._lists.pop(request_id, None)
        kind, value = slot[1]
        if kind == "tools":
            return list(value)
        raise ViewerUnavailableError("agent-tools-not-listed", str(value))

    def start_call(
        self,
        request_id: str,
        tool: str,
        args: dict[str, Any],
        agent: str,
        connection: dict[str, Any],
        listener: CallListener,
    ) -> None:
        with self._lock:
            self._calls[request_id] = listener
        try:
            self._command(
                {
                    "type": "agent_call",
                    "requestId": request_id,
                    "tool": tool,
                    "args": args,
                    "agent": agent,
                    "connection": dict(connection),
                }
            )
        except BaseException:
            with self._lock:
                self._calls.pop(request_id, None)
            raise

    def cancel(self, request_id: str) -> None:
        with self._lock:
            waiting = self._calls.pop(request_id, None) is not None
        if waiting:
            with contextlib.suppress(ViewerUnavailableError, ValueError):
                self._command({"type": "agent_cancel", "requestId": request_id})

    def answer(self, request_id: str, allowed: bool) -> None:
        with contextlib.suppress(ViewerUnavailableError, ValueError):
            self._command({"type": "agent_answer", "requestId": request_id, "allowed": bool(allowed)})

    def close(self) -> None:
        """Stop reading this viewer's events. A call still waiting can get no
        answer through this link now: it fails with the page-gone sentence
        (whether it was done is not known)."""
        self._closed.set()
        with self._lock:
            calls = list(self._calls.values())
            self._calls.clear()
        for listener in calls:
            ViewerAgentPort._hear(listener, "failed", {"reason": PAGE_GONE})

    def _read_events(self) -> None:
        query = urllib.parse.urlencode({"consumer": self._consumer, "wait": EVENT_WAIT_LIMIT_SECONDS})
        failures = 0
        while not self._closed.is_set():
            try:
                status, payload = self._request("GET", f"/events?{query}", timeout=EVENT_WAIT_LIMIT_SECONDS + 10)
            except (OSError, ValueError):
                status, payload = 0, {}
            if status == 200 and type(payload.get("events")) is list:
                failures = 0
                for event in payload["events"]:
                    if type(event) is dict:
                        self._route(event)
                continue
            if status in {401, 404}:
                self._end("the viewer was stopped")
                return
            failures += 1
            if owner_gone(self.record["owner"]):
                self._end("its process ended")
                return
            # Its record went: the viewer was stopped (an R viewer's endpoint
            # goes with its server, so nothing answers to say so).
            if not (agents_dir() / f"{self.record['viewer']}.json").exists():
                self._end("the viewer was stopped")
                return
            # Back off while its process is busy or restarting its endpoint.
            self._closed.wait(min(5.0, 0.2 * failures))

    def _route(self, event: dict[str, Any]) -> None:
        kind = event.get("type")
        if kind == "viewer_stopped":
            self._end(str(event.get("reason") or "the viewer was stopped"))
            return
        request_id = event.get("requestId")
        if type(request_id) is not str:
            return
        with self._lock:
            slot = self._lists.get(request_id)
            listener = self._calls.get(request_id)
            if kind in {"agent_result", "agent_failed"}:
                self._calls.pop(request_id, None)
        if slot is not None:
            if kind == "agent_tools":
                slot[1] = ("tools", event.get("tools") or [])
            else:
                slot[1] = ("failed", event.get("reason") or "the viewer did not list its tools")
            slot[0].set()
            return
        if listener is None:
            return
        if kind == "agent_result":
            ViewerAgentPort._hear(listener, "result", {"result": event.get("result")})
        elif kind == "agent_failed":
            ViewerAgentPort._hear(listener, "failed", {"reason": str(event.get("reason"))})
        elif kind == "agent_progress":
            ViewerAgentPort._hear(listener, "waiting", {"message": str(event.get("message"))})
        elif kind == "agent_asking":
            ViewerAgentPort._hear(listener, "asking", {"message": event.get("message"), "detail": event.get("detail")})
        elif kind == "agent_answered":
            ViewerAgentPort._hear(listener, "answered", {"allowed": event.get("allowed") is True})

    def _end(self, reason: str) -> None:
        with self._lock:
            self._stopped = reason
            calls = list(self._calls.values())
            self._calls.clear()
            slots = list(self._lists.values())
        for listener in calls:
            ViewerAgentPort._hear(listener, "stopped", {"reason": reason})
        for slot in slots:
            if slot[1] is None:
                slot[1] = ("failed", f"The Cellucid viewer stopped ({reason}).")
                slot[0].set()
        self._closed.set()

    @property
    def stopped(self) -> str | None:
        return self._stopped
