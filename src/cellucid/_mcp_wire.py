"""
The Model Context Protocol as ``cellucid mcp`` speaks it to an agent app: one
JSON-RPC message a line on this process's standard input and output.

Two kinds of app are served. One meets the server first (``initialize``) and
both keep to the version agreed there; the other says its version, its name
and what it can do in every request (protocol 2026-07-28). What the servers of
this package, of cellucid-r (``R/mcp.R``) and the web relay say alike -- the
versions, the names, the error codes and their sentences -- is written once in
the web app (``mcp-protocol.js``) and read from ``mcp_tools.json``.

The reading never waits: the greeting is answered at once, the two requests
that work (``tools/list``, ``tools/call``) each in a thread of its own, so a
ping, a cancellation, the person's answer and further calls are heard while a
call runs.

Only the standard library is used, and little of it: an app may wait no longer
than a second for the list of tools of a server it has just started.
"""

from __future__ import annotations

import contextlib
import itertools
import json
import logging
import os
import sys
import threading
from collections.abc import Callable, Iterator
from typing import Any, BinaryIO

from ._agent_link import json_bytes

logger = logging.getLogger("cellucid.mcp")

#: What a request is answered with (its ``result``).
Result = dict[str, Any]


class RequestError(Exception):
    """A request that cannot be served, answered as an error of the protocol."""

    def __init__(self, code: int, message: str, data: Any = None) -> None:
        super().__init__(message)
        self.code = code
        self.data = data


class GivenUp(Exception):
    """The app gave up on a request: nothing is answered."""


class Request:
    """One request of the app that is worked on in a thread of its own."""

    #: The thread, once the wire started it.
    thread: threading.Thread

    def __init__(self, wire: Wire, request_id: str | int, method: str, params: dict[str, Any], *, per_request: bool, asks: bool) -> None:
        self.id = request_id
        self.method = method
        self.params = params
        #: The app speaks the per-request protocol, where no question can reach it during a call.
        self.per_request = per_request
        #: The app can ask the person by a form.
        self.asks = asks
        self._wire = wire
        #: Set once the call the app sent before this one is on its way, and once this one is.
        self._before = threading.Event()
        self._gone = threading.Event()
        self._told = 0
        self._lock = threading.Lock()
        self._given_up = False
        self._when_given_up: list[Callable[[], None]] = []

    @property
    def meta(self) -> dict[str, Any]:
        meta = self.params.get("_meta")
        return meta if isinstance(meta, dict) else {}

    @property
    def given_up(self) -> bool:
        return self._given_up

    def when_given_up(self, hear: Callable[[], None]) -> None:
        """Call ``hear`` once the app gives up on this request, at once when it has."""
        with self._lock:
            if not self._given_up:
                self._when_given_up.append(hear)
                return
        hear()

    def give_up(self) -> None:
        with self._lock:
            if self._given_up:
                return
            self._given_up = True
            heard, self._when_given_up = self._when_given_up, []
        for hear in heard:
            hear()

    def in_turn(self) -> None:
        """Wait until the call the app sent before this one is on its way or
        ended: calls sent together are begun in the order they were sent."""
        self._before.wait()
        if self._given_up:
            raise GivenUp

    def on_its_way(self) -> None:
        """This call is with the viewer, or ended: the next one may be begun."""
        self._gone.set()

    def invalid(self, sentence: str) -> RequestError:
        """What to raise for parameters that are not what the method takes, by the name of the protocol's sentence."""
        return self._wire.error("invalidParams", sentence)

    def progress(self, message: str) -> None:
        """Tell an app that asked for progress what the request waits on (each notice counts one more, as progress must grow)."""
        token = self.meta.get("progressToken")
        if token is None or self._given_up:
            return
        self._told += 1
        self._wire.notify("progress", {"progressToken": token, "progress": self._told, "message": message})

    def ask(self, question: str, answered: Callable[[str | None], None]) -> Callable[[], None]:
        """Ask the person in the app while the request waits (an MCP form
        elicitation: the app shows it, its model never answers it).
        ``answered`` hears ``"accept"``, ``"decline"``, or anything else when
        they did not say. Returns what withdraws the question."""
        return self._wire.ask(question, answered)


class Wire:
    """The connection to one agent app. ``protocol`` is ``mcp_tools.json``'s,
    ``adopt`` hears the app's name and title whenever it says them."""

    def __init__(
        self,
        protocol: dict[str, Any],
        *,
        version: str,
        instructions: str,
        adopt: Callable[[str, str | None], None],
        list_tools: Callable[[Request], Result],
        call_tool: Callable[[Request], Result],
    ) -> None:
        self._protocol = protocol
        self._methods: dict[str, str] = protocol["methods"]
        self._errors: dict[str, int] = protocol["errors"]
        self._sentences: dict[str, str] = protocol["sentences"]
        versions = protocol["versions"]
        self._per_request: list[str] = versions["perRequest"]
        self._handshake: list[str] = [*versions["handshake"], *versions["handshakeOverStdio"]]
        self._server = {**protocol["server"], "version": version}
        self._instructions = instructions
        self._adopt = adopt
        self._work = {self._methods["listTools"]: list_tools, self._methods["callTool"]: call_tool}
        #: The version agreed in the handshake, and whether that app can ask the person.
        self._agreed = self._handshake[0]
        self._agreed_asks = False
        self._running: dict[str | int, Request] = {}
        #: Set once the call sent last is on its way.
        self._last_gone = threading.Event()
        self._last_gone.set()
        #: Who hears the answer to each question asked in the app.
        self._asked: dict[str | int, Callable[[str | None], None]] = {}
        self._numbers = itertools.count(1)
        self._lock = threading.Lock()
        self._writing = threading.Lock()
        self._out: BinaryIO | None = None

    # -- the app's messages ----------------------------------------------------

    def serve(self, read: BinaryIO, write: BinaryIO) -> None:
        """Answer the app until it closes its end, or can no longer be answered."""
        self._out = write
        try:
            for line in read:
                if line.strip():
                    self._hear(line)
        finally:
            with self._lock:
                running, self._running = list(self._running.values()), {}
            for request in running:
                request.give_up()
            # The process may end next: not before each call the app left is stopped where it runs.
            for request in running:
                if request.method == self._methods["callTool"]:
                    request.thread.join()
            with self._writing:
                self._out = None

    def _hear(self, line: bytes) -> None:
        request_id: str | int | None = None
        try:
            try:
                message = json.loads(line.decode("utf-8", errors="replace"))
            except (ValueError, RecursionError):
                raise self.error("parse", "parse") from None
            if not isinstance(message, dict):
                raise self.error("invalidRequest", "notOneMessage")
            given, method = message.get("id"), message.get("method")
            if _is_id(given):
                request_id = given
            if message.get("jsonrpc") != "2.0":
                raise self.error("invalidRequest", "notVersion2")
            if not isinstance(method, str):
                if request_id is not None and ("result" in message or "error" in message):
                    return self._hear_answer(request_id, message.get("result"))
                raise self.error("invalidRequest", "noMethod")
            params = message.get("params")
            if "id" not in message:
                return self._hear_notice(method, params if isinstance(params, dict) else {})
            if request_id is None:
                raise self.error("invalidRequest", "badId")
            if params is not None and not isinstance(params, dict):
                raise self.error("invalidParams", "paramsNotObject")
            self._answer(request_id, method, params or {})
        except RequestError as error:
            self._fail(request_id, error)

    def _hear_notice(self, method: str, params: dict[str, Any]) -> None:
        if method == self._methods["cancelled"]:
            with self._lock:
                request = self._running.pop(params["requestId"], None) if _is_id(params.get("requestId")) else None
            if request is not None:
                request.give_up()

    def _hear_answer(self, question_id: str | int, result: Any) -> None:
        with self._lock:
            answered = self._asked.pop(question_id, None)
        if answered is not None:
            action = result.get("action") if isinstance(result, dict) else None
            answered(action if isinstance(action, str) else None)

    # -- the server's answers --------------------------------------------------

    def _answer(self, request_id: str | int, method: str, params: dict[str, Any]) -> None:
        if method == self._methods["initialize"]:
            wanted = params.get("protocolVersion")
            self._agreed = wanted if isinstance(wanted, str) and wanted in self._handshake else self._handshake[0]
            self._agreed_asks = _takes_forms(params.get("capabilities"))
            self._meet(params.get("clientInfo"))
            self._send({"id": request_id, "result": {
                "protocolVersion": self._agreed, "capabilities": {"tools": self._protocol["tools"]}, "serverInfo": self._server, "instructions": self._instructions,
            }})
            return
        asks = self._read_meta(params)
        per_request = asks is not None
        if method == self._methods["ping"]:
            self._result(request_id, {}, per_request)
        elif method == self._methods["discover"] and per_request:
            self._result(request_id, {
                "supportedVersions": [*self._per_request, *self._handshake], "capabilities": {"tools": self._protocol["tools"]}, "instructions": self._instructions,
                "ttlMs": self._protocol["keptMs"], "cacheScope": "public",
            }, per_request)
        elif method in self._work:
            request = Request(self, request_id, method, params, per_request=per_request, asks=self._agreed_asks if asks is None else asks)
            request.thread = threading.Thread(target=self._run, args=(self._work[method], request), name=f"cellucid-mcp-{method}", daemon=True)
            if method == self._methods["callTool"]:
                request._before, self._last_gone = self._last_gone, request._gone
            with self._lock:
                self._running[request_id] = request
            request.thread.start()
        else:
            raise self.error("methodNotFound", "methodNotFound", method=method)

    def _read_meta(self, params: dict[str, Any]) -> bool | None:
        """Whether an app of the per-request protocol can ask the person; None for one that met the server by the handshake."""
        names = self._protocol["meta"]
        meta = params.get("_meta")
        if not isinstance(meta, dict) or names["version"] not in meta:
            return None
        version, capabilities = meta[names["version"]], meta.get(names["capabilities"])
        if not isinstance(version, str):
            raise self.error("invalidParams", "noMeta", name=names["version"])
        if version not in self._per_request:
            raise self.error("unsupportedVersion", "unsupportedVersion", data={"supported": [*self._per_request, *self._handshake], "requested": version})
        if not isinstance(capabilities, dict):
            raise self.error("invalidParams", "noMeta", name=names["capabilities"])
        self._meet(meta.get(names["client"]))
        return _takes_forms(capabilities)

    def _meet(self, client: Any) -> None:
        if isinstance(client, dict) and isinstance(client.get("name"), str):
            title = client.get("title")
            self._adopt(client["name"], title if isinstance(title, str) else None)

    def _run(self, work: Callable[[Request], Result], request: Request) -> None:
        try:
            result: Result | RequestError = work(request)
        except GivenUp:
            return
        except RequestError as error:
            result = error
        except Exception as error:
            logger.exception("request %r failed", request.id)
            result = RequestError(self._errors["internal"], str(error) or type(error).__name__)
        finally:
            request.on_its_way()
        with self._lock:
            # The app gave up on it meanwhile, or used its id again: nothing is answered.
            if self._running.get(request.id) is not request:
                return
            del self._running[request.id]
        if isinstance(result, RequestError):
            self._fail(request.id, result)
        else:
            self._result(request.id, result, request.per_request)

    def _result(self, request_id: str | int, result: Result, per_request: bool) -> None:
        if per_request:
            meta = result.get("_meta")
            result = {"resultType": "complete", **result, "_meta": {**(meta if isinstance(meta, dict) else {}), self._protocol["meta"]["server"]: self._server}}
        self._send({"id": request_id, "result": result})

    def error(self, code: str, sentence: str, *, data: Any = None, **names: str) -> RequestError:
        """An error of the protocol, by the names of its code and its sentence."""
        return RequestError(self._errors[code], self._sentences[sentence].format(**names), data)

    def _fail(self, request_id: str | int | None, error: RequestError) -> None:
        said = {"code": error.code, "message": str(error), **({} if error.data is None else {"data": error.data})}
        self._send({"id": request_id, "error": said})

    def notify(self, method: str, params: dict[str, Any]) -> None:
        self._send({"method": self._methods[method], "params": params})

    def ask(self, question: str, answered: Callable[[str | None], None]) -> Callable[[], None]:
        """A question to the person, see :meth:`Request.ask`."""
        number = next(self._numbers)
        params = {"message": question, "requestedSchema": self._protocol["question"]["schema"]}
        if self._agreed >= self._protocol["versions"]["questionNamesMode"]:
            params = {"mode": "form", **params}
        with self._lock:
            self._asked[number] = answered
        self._send({"id": number, "method": self._methods["ask"], "params": params})

        def withdraw() -> None:
            with self._lock:
                open_still = self._asked.pop(number, None) is not None
            if open_still:
                self.notify("cancelled", {"requestId": number, "reason": self._protocol["question"]["withdrawn"]})

        return withdraw

    def _send(self, message: dict[str, Any]) -> None:
        # One line: JSON escapes every newline in it.
        line = json_bytes({"jsonrpc": "2.0", **message}) + b"\n"
        with self._writing:
            if self._out is None:
                return
            try:
                self._out.write(line)
                self._out.flush()
            except (OSError, ValueError):  # the app closed its end: nobody reads any more
                self._out = None


def _is_id(value: Any) -> bool:
    return isinstance(value, str) or isinstance(value, int) and not isinstance(value, bool)


def _takes_forms(capabilities: Any) -> bool:
    """Whether an app asks the person by a form: it declared ``elicitation``,
    and not for addresses alone (an empty declaration means forms, as before
    there were modes)."""
    asks = capabilities.get("elicitation") if isinstance(capabilities, dict) else None
    return isinstance(asks, dict) and ("form" in asks or "url" not in asks)


@contextlib.contextmanager
def standard_streams() -> Iterator[tuple[BinaryIO, BinaryIO]]:
    """This process's standard input and output as the app's two pipes, in
    bytes, out of the reach of everything else: while they are held, whatever
    this process or one it starts writes to standard output goes to standard
    error, and standard input reads as empty."""
    _flush_stdout()
    pipes: tuple[BinaryIO, BinaryIO] = os.fdopen(os.dup(0), "rb"), os.fdopen(os.dup(1), "wb")
    if sys.platform == "win32":
        import msvcrt

        for pipe in pipes:
            msvcrt.setmode(pipe.fileno(), os.O_BINARY)
    try:
        nothing = os.open(os.devnull, os.O_RDWR)
        _stand_in(nothing, 0)
        try:
            _stand_in(2, 1)
        except OSError:  # no standard error either
            _stand_in(nothing, 1)
        os.close(nothing)
        with contextlib.redirect_stdout(sys.stderr):
            yield pipes
    finally:
        _flush_stdout()
        for number, pipe in enumerate(pipes):
            with contextlib.suppress(OSError):
                _stand_in(pipe.fileno(), number)
            with contextlib.suppress(OSError):  # the app closed its end first
                pipe.close()


def _flush_stdout() -> None:
    """Write out what this process printed and Python still holds, to where standard output is now."""
    if sys.stdout is not None:
        with contextlib.suppress(OSError):
            sys.stdout.flush()


def _stand_in(source: int, number: int) -> None:
    """Standard stream ``number`` is ``source`` from here on, also for the processes this one starts."""
    os.dup2(source, number)
    if sys.platform == "win32":
        import ctypes
        import msvcrt

        # A process started on Windows is given the handles noted here (STD_INPUT_HANDLE -10, STD_OUTPUT_HANDLE -11), not the C library's.
        ctypes.windll.kernel32.SetStdHandle(-10 - number, ctypes.c_void_p(msvcrt.get_osfhandle(number)))
