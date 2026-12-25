"""
A browser nobody sees, held by this process: an installed Chrome, Edge or
Chromium started without a window, on a profile of its own, driven by DevTools
messages over a pipe.

**A pipe, not a port.** A DevTools port listens on loopback, where every user
of a shared computer can reach it and with it whatever the page shows. The
two ends of a pipe belong to this process and the browser alone. The pipe is
also what ends the browser: Chromium closes when its pipe does, so a process
that is killed leaves no browser behind.

**What it may use.** Chromium counts the cores of its affinity mask; a CPU
quota (a container's ``--cpus``) is made one for it (:func:`_on_cpus`). It
draws on the GPU where it finds one and on the CPU elsewhere
(``--enable-unsafe-swiftshader``), so a node without a GPU or a screen serves.

This module knows nothing of Cellucid: which browser there is
(:func:`find_browser`), its process, its messages, one page in it
(:class:`HiddenBrowser`). What the viewer's page needs of it is
:mod:`cellucid._hidden_page`'s.
"""

from __future__ import annotations

import contextlib
import json
import logging
import os
import re
import shutil
import signal
import subprocess
import sys
import threading
import time
from collections.abc import Iterator, Mapping
from concurrent.futures import Future
from pathlib import Path
from typing import Any, BinaryIO

from ._refusal import CodedError
from ._scratch import usable_cpu_count

logger = logging.getLogger("cellucid.hidden_browser")

#: The variable that names the browser to use (its program file).
BROWSER_VARIABLE = "CELLUCID_BROWSER"

#: What a computer without a browser is told.
NO_BROWSER = (
    "Working without a window needs Chrome, Edge or Chromium on this computer, and none was found. "
    f"Install one (where you cannot: python -m pip install playwright, then python -m playwright install chromium), or name one with {BROWSER_VARIABLE}=/path/to/chrome."
)

#: What a browser says that an administrator's policy (``RemoteDebuggingAllowed``)
#: keeps from being driven. It goes on running, and answers nothing.
_FORBIDDEN_WORDS = "remote debugging is disallowed"

#: And what the person is told.
FORBIDDEN = (
    "This computer's administrator does not let another program drive {program} (the policy RemoteDebuggingAllowed), which working without a window needs. "
    f"Name another Chrome, Edge or Chromium with {BROWSER_VARIABLE}=/path/to/chrome, or work in a window."
)

#: Names a Chromium goes by on ``PATH``, a person's own first.
_PROGRAM_NAMES = (
    "google-chrome-stable",
    "google-chrome",
    "chrome",
    "chromium",
    "chromium-browser",
    "microsoft-edge-stable",
    "microsoft-edge",
    "msedge",
    "chrome-headless-shell",
)

_MAC_APPLICATIONS = (
    "Google Chrome.app/Contents/MacOS/Google Chrome",
    "Chromium.app/Contents/MacOS/Chromium",
    "Microsoft Edge.app/Contents/MacOS/Microsoft Edge",
)

_WINDOWS_PROGRAMS = (
    "Google/Chrome/Application/chrome.exe",
    "Chromium/Application/chrome.exe",
    "Microsoft/Edge/Application/msedge.exe",
)

#: Where in one of Playwright's downloads the program is, on each platform.
_PLAYWRIGHT_PROGRAMS = (
    "chromium-*/chrome-linux*/chrome",
    "chromium-*/chrome-mac*/*.app/Contents/MacOS/*",
    "chromium-*/chrome-win*/chrome.exe",
    "chromium_headless_shell-*/*/chrome-headless-shell",
    "chromium_headless_shell-*/*/chrome-headless-shell.exe",
    "chromium_headless_shell-*/*/headless_shell",
)

#: Started without its first-run pages, sync, updates and extensions, and never
#: asking the system's keychain for its (empty) password store; a page that is
#: not in front keeps its timers and its share of the CPU.
_SWITCHES = (
    "--headless=new",
    "--no-first-run",
    "--no-default-browser-check",
    "--disable-extensions",
    "--disable-component-update",
    "--disable-default-apps",
    "--disable-sync",
    "--disable-background-timer-throttling",
    "--disable-backgrounding-occluded-windows",
    "--disable-renderer-backgrounding",
    "--password-store=basic",
    "--use-mock-keychain",
    "--mute-audio",
    "--hide-scrollbars",
    "--enable-unsafe-swiftshader",
    "--window-size=1440,960",
)

#: A container gives ``/dev/shm`` 64 MB unless told otherwise, which a page
#: that hands frames and arrays between processes fills; below this, Chromium
#: is told to use the temporary folder.
_SMALL_SHARED_MEMORY_BYTES = 2**30

#: How long a browser asked to close may take before it is ended.
_CLOSE_SECONDS = 5.0

#: How often what the browser says as it starts is read, in seconds, and after how long without an answer it is written down.
_LOOK_SECONDS = 0.5
_SLOW_SECONDS = 30.0


class HiddenBrowserError(CodedError, RuntimeError):
    """The unseen browser could not be found or started, ended, or refused a
    message: ``code`` says which (``"browser-missing"``, ``"browser-start"``,
    ``"browser-ended"``, ``"browser-page-ended"``, ``"browser-refused"``)."""


# ---------------------------------------------------------------------------
# Which browser
# ---------------------------------------------------------------------------


def _installed_places(environment: Mapping[str, str], platform: str, home: Path) -> Iterator[Path]:
    """Where installers put a browser on ``platform``."""
    if platform == "darwin":
        for root in (Path("/Applications"), home / "Applications"):
            for application in _MAC_APPLICATIONS:
                yield root / application
    elif platform == "win32":
        for variable in ("PROGRAMFILES", "PROGRAMFILES(X86)", "LOCALAPPDATA"):
            if environment.get(variable):
                for program in _WINDOWS_PROGRAMS:
                    yield Path(environment[variable]) / program


def _playwright_places(environment: Mapping[str, str], platform: str, home: Path) -> Iterator[Path]:
    """The Chromium builds in Playwright's download folder, the newest first."""
    if platform == "darwin":
        usual = home / "Library" / "Caches" / "ms-playwright"
    elif platform == "win32":
        usual = Path(environment.get("LOCALAPPDATA") or home / "AppData" / "Local") / "ms-playwright"
    else:
        usual = Path(environment.get("XDG_CACHE_HOME") or home / ".cache") / "ms-playwright"
    named = environment.get("PLAYWRIGHT_BROWSERS_PATH")
    root = Path(named) if named and named != "0" else usual

    def build(path: Path) -> int:
        number = re.search(r"-(\d+)$", path.relative_to(root).parts[0])
        return int(number[1]) if number else 0

    for pattern in _PLAYWRIGHT_PROGRAMS:
        yield from sorted(root.glob(pattern), key=build, reverse=True)


def find_browser(environment: Mapping[str, str] | None = None, *, platform: str = sys.platform, home: Path | None = None) -> Path:
    """The program of a Chrome, Edge or Chromium of this computer: the one
    ``CELLUCID_BROWSER`` names, else one installed where installers put it,
    one on ``PATH``, or one of Playwright's downloads. Raises
    :class:`HiddenBrowserError` (:data:`NO_BROWSER`) where there is none."""
    environment = os.environ if environment is None else environment
    home = Path.home() if home is None else home
    named = environment.get(BROWSER_VARIABLE)
    if named:
        found = shutil.which(named, path=environment.get("PATH"))
        if found is None:
            raise HiddenBrowserError("browser-missing", f"{BROWSER_VARIABLE} names no program on this computer: {named}")
        return Path(found)
    for place in _installed_places(environment, platform, home):
        if place.is_file():
            return place
    for name in _PROGRAM_NAMES:
        found = shutil.which(name, path=environment.get("PATH"))
        if found is not None:
            return Path(found)
    for place in _playwright_places(environment, platform, home):
        if place.is_file() and os.access(place, os.X_OK):
            return place
    raise HiddenBrowserError("browser-missing", NO_BROWSER)


# ---------------------------------------------------------------------------
# The process and its pipe
# ---------------------------------------------------------------------------


@contextlib.contextmanager
def _on_cpus(count: int) -> Iterator[None]:
    """What this thread starts inside runs on ``count`` of its cores (Linux: a
    child has its parent thread's affinity mask, and Chromium counts it)."""
    get, put = getattr(os, "sched_getaffinity", None), getattr(os, "sched_setaffinity", None)
    allowed = sorted(get(0)) if get is not None else []
    if put is None or len(allowed) <= count:
        yield
        return
    put(0, allowed[:count])
    try:
        yield
    finally:
        put(0, allowed)


def _shared_memory_is_small() -> bool:
    if not sys.platform.startswith("linux"):
        return False
    try:
        return shutil.disk_usage("/dev/shm").total < _SMALL_SHARED_MEMORY_BYTES
    except OSError:
        return True


if sys.platform == "win32":  # pragma: no cover - Windows only

    class _BrowserProcess:
        """The browser's process on Windows, which is told the two handles by number."""

        def __init__(self, command: list[str], log: Path) -> None:
            import msvcrt

            their_read, our_write = os.pipe()
            our_read, their_write = os.pipe()
            handles = [msvcrt.get_osfhandle(their_read), msvcrt.get_osfhandle(their_write)]
            for handle in handles:
                os.set_handle_inheritable(handle, True)
            startup = subprocess.STARTUPINFO(lpAttributeList={"handle_list": handles})
            try:
                with log.open("ab") as said:
                    self._process = subprocess.Popen(
                        [command[0], f"--remote-debugging-io-pipes={handles[0]},{handles[1]}", *command[1:]],
                        stdin=subprocess.DEVNULL,
                        stdout=subprocess.DEVNULL,
                        stderr=said,
                        startupinfo=startup,
                        creationflags=subprocess.CREATE_NEW_PROCESS_GROUP | subprocess.CREATE_NO_WINDOW,
                    )
            finally:
                os.close(their_read)
                os.close(their_write)
            self.pid = self._process.pid
            self.writer: BinaryIO = os.fdopen(our_write, "wb", buffering=0)
            self.reader: BinaryIO = os.fdopen(our_read, "rb", buffering=0)

        def wait(self) -> None:
            self._process.wait()

        def kill(self) -> None:
            self._process.kill()

else:

    class _BrowserProcess:
        """The browser's process where file descriptors are inherited by number:
        Chromium reads its messages from descriptor 3 and writes to 4."""

        def __init__(self, command: list[str], log: Path) -> None:
            import fcntl

            ends: list[int] = []
            try:
                # Numbers above 9 on this side, so that making 3 and 4 in the browser closes neither.
                for _ in range(2):
                    for end in os.pipe():
                        ends.append(fcntl.fcntl(end, fcntl.F_DUPFD_CLOEXEC, 10))
                        os.close(end)
                their_read, our_write, our_read, their_write = ends
                # posix_spawn, not a fork that runs Python: this process has threads.
                self.pid = os.posix_spawn(
                    command[0],
                    command,
                    os.environ,
                    file_actions=[
                        (os.POSIX_SPAWN_OPEN, 0, os.devnull, os.O_RDONLY, 0),
                        (os.POSIX_SPAWN_OPEN, 1, os.devnull, os.O_WRONLY, 0),
                        (os.POSIX_SPAWN_OPEN, 2, str(log), os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o600),
                        (os.POSIX_SPAWN_DUP2, their_read, 3),
                        (os.POSIX_SPAWN_DUP2, their_write, 4),
                    ],
                    # A group of its own: an interrupt typed at this process is this process's, and its children end with it.
                    setpgroup=0,
                )
            except BaseException:
                for end in ends:
                    os.close(end)
                raise
            os.close(their_read)
            os.close(their_write)
            self.writer: BinaryIO = os.fdopen(our_write, "wb", buffering=0)
            self.reader: BinaryIO = os.fdopen(our_read, "rb", buffering=0)

        def wait(self) -> None:
            with contextlib.suppress(ChildProcessError):
                os.waitpid(self.pid, 0)

        def kill(self) -> None:
            with contextlib.suppress(ProcessLookupError, PermissionError):
                os.killpg(self.pid, signal.SIGKILL)


# ---------------------------------------------------------------------------
# The browser
# ---------------------------------------------------------------------------


class Arrival:
    """One file the page handed to the browser: ``file`` is where the browser
    wrote it (in its own folder, under a name of its own), ``name`` the page's
    name for it, and ``whole`` whether all of it arrived (None while it is on
    its way)."""

    def __init__(self, page: str, file: Path, name: str) -> None:
        self.page = page
        self.file = file
        self.name = name
        self.whole: bool | None = None


def _text_of(log: Path) -> str:
    """What the browser has said on its error stream."""
    try:
        return log.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return ""


class HiddenBrowser:
    """One unseen browser and the page it shows.

    ``folder`` is a folder of this process, removed by whoever made it: the
    browser's profile is in it, what the browser says on its error stream, and
    the files the pages hand over. A browser writes a file under one name and
    moves it to another, and on Windows the first can stay beside the second.
    So nobody else's folder is named to it: whoever wants a file reads it here
    once it is whole.
    """

    def __init__(self, folder: Path, *, program: Path | None = None) -> None:
        self._program = find_browser() if program is None else program
        self._folder = folder
        self._files = folder / "files"
        self._files.mkdir(exist_ok=True)
        self._lock = threading.Lock()
        self._number = 0
        #: Requests not answered yet: number → (answer, whether the page answers it).
        self._waiting: dict[int, tuple[Future[dict[str, Any]], bool]] = {}
        self._target: str | None = None
        self._session: str | None = None
        #: The files pages handed over, by the browser's id for each, and who waits for one to end.
        self._arrivals: dict[str, Arrival] = {}
        self._arrived = threading.Condition()
        #: Set once the browser ended, whoever ended it.
        self.ended = threading.Event()
        #: Set while the page shown last has ended by itself (its process ran out of memory).
        self.page_ended = threading.Event()
        self._process: _BrowserProcess
        self._start()

    def _start(self) -> None:
        """Start the browser and hear its first answer. Where the system gives
        it no sandbox (a container's root, a computer whose users may make no
        namespaces) it is started without: it shows the viewer's page alone."""
        said = ""
        for sandbox in (True, False):
            log = self._folder / ("browser.log" if sandbox else "browser-unboxed.log")
            command = [
                str(self._program),
                "--remote-debugging-pipe",
                f"--user-data-dir={self._folder / 'profile'}",
                *_SWITCHES,
                *([] if sandbox else ["--no-sandbox"]),
                *(["--disable-dev-shm-usage"] if _shared_memory_is_small() else []),
                "about:blank",
            ]
            self.ended.clear()
            try:
                with _on_cpus(usable_cpu_count()):
                    process = _BrowserProcess(command, log)
            except OSError as error:
                raise HiddenBrowserError("browser-start", f"The browser {self._program} could not be started: {error}") from error
            self._process = process
            threading.Thread(target=self._read, args=(process,), name="cellucid-hidden-browser", daemon=True).start()
            try:
                version = self._first_answer(log)
                logger.debug("%s, process %d", version.get("product"), process.pid)
                return
            except HiddenBrowserError as error:
                if error.code == "browser-forbidden":
                    raise
                said = _text_of(log)
                if "sandbox" not in said.lower():
                    break
                logger.debug("No sandbox for the browser here; starting it without")
        last = next((line for line in reversed(said.splitlines()) if line.strip()), "it said nothing")
        raise HiddenBrowserError("browser-start", f"The browser {self._program} ended as it started: {last.strip()}")

    def _first_answer(self, log: Path) -> dict[str, Any]:
        """The answer to the first message, which comes once the browser has
        started, or with its end. Of one that runs and answers nothing the
        reason is read from what it says (``log``)."""
        answer, sent, told = self._send("Browser.getVersion"), time.monotonic(), False
        while True:
            try:
                return answer.result(_LOOK_SECONDS)
            except TimeoutError:
                said = _text_of(log)
            if _FORBIDDEN_WORDS in said:
                self._process.kill()
                self.ended.wait()
                raise HiddenBrowserError("browser-forbidden", FORBIDDEN.format(program=self._program))
            if not told and time.monotonic() - sent > _SLOW_SECONDS:
                told = True
                logger.warning("The browser %s started and has not answered yet. It said: %s", self._program, said.strip() or "nothing")

    # -- messages ----------------------------------------------------------

    def ask(self, method: str, params: dict[str, Any] | None = None, *, page: bool = False) -> dict[str, Any]:
        """Send one DevTools message (to the page with ``page``) and return its
        answer. Raises when the browser refuses it, or when it or the page
        ends first; it has no time limit, since their end always answers."""
        return self._send(method, params, page=page).result()

    def _send(self, method: str, params: dict[str, Any] | None = None, *, page: bool = False) -> Future[dict[str, Any]]:
        answer: Future[dict[str, Any]] = Future()
        with self._lock:
            if self.ended.is_set():
                raise self._ended_error()
            if page and self.page_ended.is_set():
                raise self._page_ended_error()
            self._number += 1
            message: dict[str, Any] = {"id": self._number, "method": method, "params": params or {}}
            if page:
                message["sessionId"] = self._session
            self._waiting[self._number] = (answer, page)
            try:
                data = memoryview(json.dumps(message).encode() + b"\0")
                while data:
                    data = data[self._process.writer.write(data) or 0 :]
            except (OSError, ValueError):
                self._waiting.pop(message["id"], None)
                raise self._ended_error() from None
        return answer

    @staticmethod
    def _ended_error() -> HiddenBrowserError:
        return HiddenBrowserError("browser-ended", "The unseen browser ended.")

    @staticmethod
    def _page_ended_error() -> HiddenBrowserError:
        return HiddenBrowserError("browser-page-ended", "The unseen page ended, most likely because this computer ran out of memory for it.")

    def _read(self, process: _BrowserProcess) -> None:
        """Every message of the browser until its pipe closes, then its end."""
        held = bytearray()
        with contextlib.suppress(OSError, ValueError):
            while data := process.reader.read(1 << 16):
                held += data
                *messages, rest = held.split(b"\0")
                held = bytearray(rest)
                for message in messages:
                    self._hear(json.loads(message))
        # It closed its pipe because it ends; one that hangs on the way is ended.
        late = threading.Timer(_CLOSE_SECONDS, process.kill)
        late.daemon = True
        late.start()
        process.wait()
        late.cancel()
        with self._lock:
            waiting = list(self._waiting.values())
            self._waiting.clear()
            self.ended.set()
        for answer, _ in waiting:
            answer.set_exception(self._ended_error())
        with self._arrived:
            self._arrived.notify_all()

    def _hear(self, message: dict[str, Any]) -> None:
        """One message of the browser, on the reading thread, which waits for nothing."""
        number = message.get("id")
        if number is not None:
            with self._lock:
                answer, _ = self._waiting.pop(number, (None, False))
            if answer is None:
                return
            error = message.get("error")
            if error is None:
                answer.set_result(message.get("result") or {})
            else:
                answer.set_exception(HiddenBrowserError("browser-refused", f"The unseen browser refused a request: {error.get('message')}"))
            return
        event = message.get("method")
        if event == "Inspector.targetCrashed" and message.get("sessionId") == self._session:
            with self._lock:
                self.page_ended.set()
                gone = [number for number, (_, page) in self._waiting.items() if page]
                answers = [self._waiting.pop(number)[0] for number in gone]
            for answer in answers:
                answer.set_exception(self._page_ended_error())
            with self._arrived:
                self._arrived.notify_all()
        elif event == "Browser.downloadWillBegin":
            # One refused begins too, and ends as canceled.
            said = message["params"]
            with self._arrived:
                self._arrivals[said["guid"]] = Arrival(said["frameId"], self._files / said["guid"], said["suggestedFilename"])
        elif event == "Browser.downloadProgress" and message["params"]["state"] != "inProgress":
            with self._arrived:
                arrival = self._arrivals.get(message["params"]["guid"])
                if arrival is not None:
                    arrival.whole = message["params"]["state"] == "completed"
                    self._arrived.notify_all()
        elif event == "Page.javascriptDialogOpening":
            # Nobody sees it, and the page stands still until it is answered.
            with contextlib.suppress(HiddenBrowserError):
                self._send("Page.handleJavaScriptDialog", {"accept": message.get("params", {}).get("type") == "beforeunload"}, page=True)

    # -- the page ------------------------------------------------------------

    def show(self, address: str, *, before: str = "") -> None:
        """Show ``address`` in a new page and have the one before it closed,
        whose end may come a moment after this returns.
        ``before`` is JavaScript every document of the page runs first. Raises
        ``"browser-refused"`` when the address does not load."""
        last = self._target
        self.page_ended.clear()
        self._target = self.ask("Target.createTarget", {"url": "about:blank"})["targetId"]
        self._session = self.ask("Target.attachToTarget", {"targetId": self._target, "flatten": True})["sessionId"]
        self.ask("Page.enable", page=True)
        self.ask("Inspector.enable", page=True)
        if before:
            self.ask("Page.addScriptToEvaluateOnNewDocument", {"source": before}, page=True)
        failed = self.ask("Page.navigate", {"url": address}, page=True).get("errorText")
        if last is not None:
            with contextlib.suppress(HiddenBrowserError):
                self.ask("Target.closeTarget", {"targetId": last})
        if failed:
            raise HiddenBrowserError("browser-refused", f"The unseen browser could not load the viewer's page: {failed}")

    def take_files(self, taken: bool) -> None:
        """Whether the files the page hands over are taken from now on, or refused."""
        # Named by the browser: two files may have one name.
        how = {"behavior": "allowAndName", "downloadPath": str(self._files)} if taken else {"behavior": "deny"}
        self.ask("Browser.setDownloadBehavior", {**how, "eventsEnabled": True})

    def arrivals(self, count: int | None) -> list[Arrival]:
        """The ``count`` files the page shown handed over, waited for until
        each arrived or could not, or the page or the browser ended; with None,
        those that did by now."""
        with self._arrived:
            while True:
                here = [arrival for arrival in self._arrivals.values() if arrival.page == self._target and arrival.whole is not None]
                if count is None or len(here) >= count or self.ended.is_set() or self.page_ended.is_set():
                    return here
                self._arrived.wait()

    def read(self, expression: str) -> Any:
        """The value of a JavaScript expression in the page."""
        answer = self.ask("Runtime.evaluate", {"expression": expression, "returnByValue": True}, page=True)
        if "exceptionDetails" in answer:
            raise HiddenBrowserError("browser-refused", f"The unseen page could not read {expression}: {answer['exceptionDetails'].get('text')}")
        return answer["result"].get("value")

    def alive(self) -> bool:
        """Whether the browser is there now. It is asked: its end is heard only
        once this process gets to it, and a message to a browser that ended
        fails at once."""
        try:
            self.ask("Browser.getVersion")
        except HiddenBrowserError:
            return False
        return True

    def close(self) -> None:
        """End the browser, as closing its pipe does, and wait until it has."""
        with self._lock, contextlib.suppress(OSError, ValueError):
            self._process.writer.close()
        if not self.ended.wait(_CLOSE_SECONDS):
            self._process.kill()
            self.ended.wait()
