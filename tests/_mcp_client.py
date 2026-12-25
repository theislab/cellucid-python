"""An agent app as the tests play it: ``cellucid mcp`` started as an app
starts it, and JSON-RPC over its stdin and stdout (:class:`StdioClient`), in
either protocol an app speaks: after the ``initialize`` handshake, or with its
name and capabilities in each request (2026-07-28)."""

from __future__ import annotations

import contextlib
import json
import os
import queue
import subprocess
import sys
import threading
import time
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]

#: How long a test waits, in seconds, for what comes by itself: an answer, a
#: server's end. No machine needs as long for any one of them, so what is not
#: there by then does not come, and the test says what it heard until then.
PATIENCE = 180.0

#: ``python -m cellucid mcp``, which says where each of its threads stands (on
#: stderr) while a test still waits for one that stands still, and which is told
#: no name of an address (``_no_names.py``).
_CELLUCID_MCP = (
    "-c",
    "import faulthandler, runpy\n"
    f"faulthandler.dump_traceback_later({PATIENCE / 2}, repeat=True)\n"
    f"runpy.run_path({str(Path(__file__).with_name('_no_names.py'))!r})\n"
    "runpy.run_module('cellucid', run_name='__main__', alter_sys=True)",
    "mcp",
)

#: The two protocols, for the tests that hold in both.
PROTOCOLS = ("2025-06-18", "2026-07-28")


class NothingCame(AssertionError):
    """What a test waited for did not come; its text is what did."""


def until(found: Callable[[], Any], what: str) -> Any:
    """What ``found()`` returns once that is true; fails, naming ``what`` was
    waited for, where it is not within :data:`PATIENCE`."""
    deadline = time.monotonic() + PATIENCE
    while not (value := found()):
        if time.monotonic() > deadline:
            raise NothingCame(f"{what}: not within {PATIENCE:.0f} s")
        time.sleep(0.02)
    return value


class StdioClient:
    """An MCP client app: JSON-RPC 2.0 over the server's stdin and stdout.

    ``protocol`` "2026-07-28" speaks it per request: :meth:`send` adds each
    request's ``_meta``, :meth:`reply` checks and takes away the fields that
    protocol alone has, and :meth:`question` hides how each asks the person, so
    a test reads the same in both.

    Every wait ends on what it waits for or on the server ending (its stdout
    closing), which fails it at once with the server's stderr. A deadline
    only turns a hang into a failure, which holds everything heard until
    then: that of a start, an end or an opening (``timeout`` None) is
    :data:`PATIENCE`, since they take as long as the computer makes them.
    """

    def __init__(self, env: dict[str, str], *args: str, protocol: str = PROTOCOLS[0], program: Sequence[str] = _CELLUCID_MCP) -> None:
        self.per_request = protocol == "2026-07-28"
        self._meta: dict[str, Any] = {}
        #: Each request sent, and the id it was last sent again with.
        self._requests: dict[Any, dict[str, Any]] = {}
        self._sent_again: dict[Any, Any] = {}
        self.process = subprocess.Popen(
            [sys.executable, *program, *args],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            # stdout is the MCP channel, UTF-8 on every platform; the pipes'
            # default encoding is the Windows code page, which garbles it.
            encoding="utf-8",
            errors="replace",
            env=env,
        )
        #: The server's messages; None once its stdout closed (it ended).
        self.messages: queue.Queue[dict[str, Any] | None] = queue.Queue()
        self.stderr: list[str] = []
        self._stderr_changed = threading.Condition()
        self._stderr_ended = False
        self.garbage: list[str] = []
        threading.Thread(target=self._read, daemon=True).start()
        threading.Thread(target=self._read_stderr, daemon=True).start()
        self._held: list[dict[str, Any]] = []

    def _read(self) -> None:
        assert self.process.stdout is not None
        try:
            for line in self.process.stdout:
                try:
                    self.messages.put(json.loads(line))
                except ValueError:
                    # stdout is the MCP channel: anything else there is a defect.
                    self.garbage.append(line)
        finally:
            self.messages.put(None)

    def _read_stderr(self) -> None:
        assert self.process.stderr is not None
        try:
            for line in self.process.stderr:
                with self._stderr_changed:
                    self.stderr.append(line)
                    self._stderr_changed.notify_all()
        finally:
            with self._stderr_changed:
                self._stderr_ended = True
                self._stderr_changed.notify_all()

    def send(self, message: dict[str, Any]) -> None:
        if "method" in message and "id" in message:
            self._requests[message["id"]] = message
            if self.per_request:
                params = message.get("params", {})
                message = {**message, "params": {**params, "_meta": {**self._meta, **params.get("_meta", {})}}}
        self.send_line(json.dumps({"jsonrpc": "2.0", **message}))

    def send_line(self, line: str) -> None:
        """One line as it is, a message or not."""
        assert self.process.stdin is not None
        self.process.stdin.write(line + "\n")
        self.process.stdin.flush()

    def _heard(self) -> str:
        """What the server sent that nobody took, and its stderr."""
        said = [json.dumps(message, ensure_ascii=False) for message in self._held]
        with self._stderr_changed:
            stderr = "".join(self.stderr)
        return "Heard and not taken:\n" + "\n".join(text[:4000] for text in said or ["nothing"]) + f"\nIts stderr:\n{stderr}"

    def next(self, match: Any, timeout: float | None = 30.0, what: str = "message") -> dict[str, Any]:
        """The next message ``match`` takes, called ``what`` where none comes."""
        for index, message in enumerate(self._held):
            if match(message):
                return self._held.pop(index)
        timeout = PATIENCE if timeout is None else timeout
        deadline = time.monotonic() + timeout
        while True:
            try:
                message = self.messages.get(timeout=max(0.01, deadline - time.monotonic()))
            except queue.Empty:
                raise NothingCame(f"No {what} came within {timeout:.0f} s. {self._heard()}") from None
            if message is None:
                self.messages.put(None)  # every later wait hears it ended too
                with self._stderr_changed:
                    self._stderr_changed.wait_for(lambda: self._stderr_ended)
                    stderr = "".join(self.stderr)
                raise AssertionError(f"The server ended (exit status {self.process.wait()}) before it sent the {what} waited for:\n{stderr}")
            if match(message):
                return message
            self._held.append(message)

    def reply(self, request_id: int, timeout: float | None = 30.0) -> dict[str, Any]:
        """The answer to a request, without what only the per-request protocol adds to it."""
        sent = self._sent_again.get(request_id, request_id)
        message = self.next(lambda message: message.get("id") == sent and "method" not in message, timeout, f"answer to request {request_id}")
        if self.per_request and "result" in message:
            result = message["result"]
            assert result["_meta"].pop("io.modelcontextprotocol/serverInfo")["name"] == "cellucid"
            if not result["_meta"]:
                del result["_meta"]
            if self._requests[request_id]["method"] in {"server/discover", "tools/list"}:
                assert result.pop("ttlMs") >= 0 and result.pop("cacheScope") in {"public", "private"}
            if result["resultType"] == "complete":
                del result["resultType"]
        return message

    def question(self, request_id: int, timeout: float | None = 30.0) -> tuple[str, Callable[..., None]]:
        """The question the person is asked about the call ``request_id``, and
        how their answer is given (``"accept"``, ``"decline"``, ``"cancel"``);
        the call's own :meth:`reply` comes after it. Fails with the answer
        where the call is answered without a question."""
        if self.per_request:
            result = self.reply(request_id, timeout)["result"]
            assert result.get("resultType") == "input_required", f"answered without a question: {result}"
            (name, asked), = result["inputRequests"].items()
        else:
            name, asked = "", self.next(
                lambda message: message.get("method") == "elicitation/create" or (message.get("id") == request_id and "method" not in message),
                timeout,
                f"question about request {request_id}",
            )
        assert asked.get("method") == "elicitation/create", f"answered without a question: {asked}"

        def answer(action: str) -> None:
            given = {"action": action, **({"content": {}} if action == "accept" else {})}
            if not self.per_request:
                self.send({"id": asked["id"], "result": given})
                return
            request = self._requests[request_id]
            self._sent_again[request_id] = again = f"{request_id}-answered"
            self.send({**request, "id": again, "params": {**request["params"], "inputResponses": {name: given}, "requestState": result["requestState"]}})

        return asked["params"]["message"], answer

    def echo(self, request_id: int) -> None:
        """A request answered at once: what was sent before it was read before its answer."""
        self.send({"id": request_id, "method": "server/discover" if self.per_request else "ping"})
        self.reply(request_id)

    def wait_stderr(self, found: Any) -> list[str]:
        """The server's stderr lines once ``found(lines)`` holds; fails when it ends first."""
        with self._stderr_changed:
            self._stderr_changed.wait_for(lambda: found(self.stderr) or self._stderr_ended, PATIENCE)
            assert found(self.stderr), f"{'The server ended first' if self._stderr_ended else 'It did not say so'}:\n" + "".join(self.stderr)
            return list(self.stderr)

    def initialize(self, capabilities: dict[str, Any] | None = None, name: str = "claude-code") -> dict[str, Any]:
        """Meet the server as ``name``: its answer, which says the same in both protocols."""
        if self.per_request:
            prefix = "io.modelcontextprotocol/"
            self._meta = {f"{prefix}protocolVersion": "2026-07-28", f"{prefix}clientInfo": {"name": name, "version": "1"}, f"{prefix}clientCapabilities": capabilities or {}}
            self.send({"id": 1, "method": "server/discover"})
            answer = self.reply(1, timeout=None)
            assert "2026-07-28" in answer["result"]["supportedVersions"]
            return answer
        self.send({"id": 1, "method": "initialize", "params": {"protocolVersion": "2025-06-18", "capabilities": capabilities or {}, "clientInfo": {"name": name, "version": "1"}}})
        # The server's start: until it answers or ends.
        answer = self.reply(1, timeout=None)
        self.send({"method": "notifications/initialized"})
        return answer

    def close(self) -> int:
        """Close the server's stdin: its exit status once it ended (it ends by itself)."""
        with contextlib.suppress(OSError):
            assert self.process.stdin is not None
            self.process.stdin.close()
        try:
            return self.process.wait(PATIENCE)
        except subprocess.TimeoutExpired:
            self.process.kill()
            raise AssertionError(f"The server did not end within {PATIENCE:.0f} s of its app. {self._heard()}") from None


def server_env() -> dict[str, str]:
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join([str(ROOT / "src"), env.get("PYTHONPATH", "")])
    return env
