"""
The viewer's page where nobody sees it: what ``cellucid mcp --headless`` (and
every other run without a window) shows a viewer in.

:class:`HiddenPage` shows a viewer's address in an unseen browser
(:mod:`cellucid._hidden_browser`) and waits until the page has opened its
dataset, as the page says on its root element. A page or a browser that ended
is started again when it is needed next, on the profile of the one before: the
page keeps each step in the browser's storage as it is made, so the history is
there to go on with (:meth:`cellucid._agent_viewer.AgentViewer.ready`). So one
nobody asks anything of can be ended to give its memory back
(:meth:`HiddenPage.hide`), where the page says that nothing is lost with it
(:meth:`HiddenPage.may_rest`).

**The person's settings.** The browser's profile is new, so the page would
start from the defaults, which ask in a window nobody sees. What the person
said when they started the server stands in their place
(:data:`UNSEEN_PERMISSIONS`), written where the page keeps the settings a
person makes in it; the page decides every call by them and tells them to the
agent, as it does for any agent.

**The files it writes.** A page hands a file to its browser as a download. Once
they are taken (:meth:`HiddenPage.take_files`) the browser writes them into its
own folder, which goes with the page, and the page says how many it handed
over: whoever waits for a file knows when all of them are whole
(:meth:`HiddenPage.arrivals`) and puts them where the person wants them.

**What it may use.** A page sizes what it holds by the memory its browser
reports, which is the computer's: where this process may use less (a Slurm
job, a container), the page is told that instead (:func:`_told_first`).
"""

from __future__ import annotations

import contextlib
import json
import threading

from ._hidden_browser import _CLOSE_SECONDS, Arrival, HiddenBrowser, HiddenBrowserError
from ._scratch import Scratch, _physical_memory_bytes, usable_memory_bytes

#: Where the page keeps the agent permissions (`presence/permissions.js` ``PERMISSIONS_STORAGE_KEY``).
PERMISSIONS_STORAGE_KEY = "cellucid:agent-permissions"

#: What an agent may do in a page nobody sees, by kind (`presence/permissions.js`
#: ``PERMISSION_KINDS``). Changes and heavy work run: they stay on this
#: computer, can be stopped and undone, and there is no card to press Allow on.
#: A file is written: it goes into the results folder alone, which is the
#: person's choice, and takes no other file's place. Every kind left out keeps
#: the page's own default, which asks.
UNSEEN_PERMISSIONS = {"change": "allow", "heavy": "allow", "writes-file": "allow"}

#: How often the page is asked, while it starts, how far it is.
_LOOK_SECONDS = 0.1

#: What the page says of its start (`app/startup-phase.js`): why it failed,
#: or null; and whether it ended.
_START = "(({startupPhase, startupFailure}) => ({failure: startupFailure ?? null, ended: startupPhase === 'ready'}))(document.documentElement?.dataset ?? {})"


#: Whether the page may be ended now with nothing lost (`app/page-rest.js` ``REST_EVENT``); no, where it does not answer.
_MAY_REST = "(() => { const rest = {may: false}; dispatchEvent(new CustomEvent('cellucid-rest', {detail: rest})); return rest.may; })()"

#: The mark a page leaves in its performance timeline for each file it hands over (`utils/download.js` ``FILE_MARK``).
FILE_MARK = "cellucid-file"

#: How many files the page handed over.
_HANDED_OVER = f"performance.getEntriesByName({json.dumps(FILE_MARK)}).length"


def _told_first(permissions: dict[str, str]) -> str:
    """The JavaScript every document of the page runs before its own: the
    person's permissions, and the memory this process may use where that is less
    than the computer's. The page takes a report of 8 GB or more for one that
    may be capped and reads the heap limit too (`data/memory-budget.js`), so
    both say it."""
    kept = json.dumps(json.dumps({"kinds": permissions}))
    told = [f"try {{ localStorage.setItem({json.dumps(PERMISSIONS_STORAGE_KEY)}, {kept}); }} catch {{}}"]
    usable, physical = usable_memory_bytes(), _physical_memory_bytes()
    if physical is None or usable < physical:
        told.append(
            f"Object.defineProperty(Navigator.prototype, 'deviceMemory', {{configurable: true, get: () => {usable / 2**30:.3f}}});"
            "const heap = Object.getOwnPropertyDescriptor(Performance.prototype, 'memory')?.get;"
            "if (heap) Object.defineProperty(performance, 'memory', {configurable: true, get: () => { const now = heap.call(performance); return "
            f"{{usedJSHeapSize: now.usedJSHeapSize, totalJSHeapSize: now.totalJSHeapSize, jsHeapSizeLimit: Math.min(now.jsHeapSizeLimit, {usable // 4})}}; }}}});"
        )
    # A document without storage of its own (about:blank) is not the viewer's.
    return f"if (location.protocol.startsWith('http')) {{ {' '.join(told)} }}"


class HiddenPage:
    """The unseen page of this process, showing one viewer at a time."""

    def __init__(self, permissions: dict[str, str] | None = None) -> None:
        self._permissions = UNSEEN_PERMISSIONS if permissions is None else permissions
        self._scratch = Scratch()
        self._browser: HiddenBrowser | None = None
        self._files_taken = False
        self._closed = False
        self._lock = threading.Lock()

    def show(self, address: str) -> None:
        """Show the viewer at ``address`` and return once its page has opened
        the dataset. Raises :class:`HiddenBrowserError` with the sentence that
        says why it did not: no browser, a dataset it could not read, a page
        that ended."""
        with self._lock:
            if self._closed:
                raise HiddenBrowserError("browser-ended", "The unseen page was closed.")
            browser = self._browser
            if browser is not None and not browser.alive():
                browser.close()
                browser = self._browser = None
            if browser is None:
                folder = self._scratch.path() / "browser"
                folder.mkdir(mode=0o700, exist_ok=True)
                browser = self._browser = HiddenBrowser(folder)
                browser.take_files(self._files_taken)
            browser.show(address, before=_told_first(self._permissions))
            while not (start := browser.read(_START))["ended"]:
                if start["failure"] is not None:
                    break
                browser.ended.wait(_LOOK_SECONDS)
            if start["failure"] is not None:
                raise HiddenBrowserError("page-start", start["failure"])

    def running(self) -> bool:
        """Whether the page shown last is still there."""
        browser = self._browser
        return browser is not None and browser.alive() and not browser.page_ended.is_set()

    def may_rest(self) -> bool:
        """Whether the page may be ended now and shown again with nothing lost, as the page itself says."""
        browser = self._browser
        try:
            return browser is not None and browser.read(_MAY_REST) is True
        except HiddenBrowserError:
            return False

    def take_files(self) -> None:
        """Take the files the page writes from now on; until then they are refused."""
        self._files_taken = True
        browser = self._browser
        if browser is not None:
            # One that ended is told as it is started again.
            with contextlib.suppress(HiddenBrowserError):
                browser.take_files(True)

    def arrivals(self) -> list[Arrival]:
        """Every file the page has handed over since it was shown, once each arrived or could not."""
        browser = self._browser
        if browser is None:
            return []
        try:
            return browser.arrivals(browser.read(_HANDED_OVER))
        except HiddenBrowserError:
            # The page went: what had arrived by then is all there is.
            return browser.arrivals(None)

    def hide(self) -> None:
        """End the browser; the next :meth:`show` starts another on the same profile."""
        with self._lock:
            browser, self._browser = self._browser, None
            if browser is not None:
                browser.close()

    def close(self) -> None:
        """End the browser and remove what it kept."""
        self._closed = True
        # An opening under way holds the lock until its browser ends.
        browser = self._browser
        if browser is not None:
            browser.close()
        with self._lock:
            if self._browser is not None:
                self._browser.close()
            # The browser has ended; the processes it started end a moment after it, and hold files of its profile until then.
            self._scratch.close(_CLOSE_SECONDS)
