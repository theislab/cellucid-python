"""
The viewer ``cellucid mcp`` opens itself: a dataset it serves, and the page
that shows it, an unseen one (``--headless``) or a window of the person's
browser. Where the first thing asked for is a sample or a link, no file is
there to serve: the page is served with no dataset (:meth:`AgentViewer.start_page`)
and opens it itself, as app.cellucid.com does.

A call an agent makes meanwhile waits here (:meth:`AgentViewer.ready`): for
the dataset to be served, then for the page to hold the viewer's channel. It
ends when the call can be sent or cannot be, with the sentence that says why;
no limit of time ends it, since an opening always ends by itself. A window is
the person's: once its page was open and is not now, a call is answered at
once that the window was closed, and it is opened again, with the history its
browser kept, when they want it (:meth:`AgentViewer.show_in_window`, or the
dataset opened again). An unseen page is shown again by itself.

A page offers to go on with the history kept of its dataset. Nobody can press
that in an unseen page, so it is gone on with by itself, and the next answer
says so (:meth:`AgentViewer.said_next`): when the page ended, and when a file
is opened again after another one. Where a page ended with work and is not gone
on with, one call is refused with the sentence that says why: an agent that went
on would build on steps that are not there. That none was kept is said only
where the page listed what its browser keeps. One whose storage gives no answer
yet is asked again (:data:`KEPT_SECONDS`), and then it is said that the history
could not be read, which is not that it is gone.

An unseen page holds a gigabyte or two, so one nobody asks anything of for
:data:`REST_SECONDS` is ended (:meth:`AgentViewer._rest`), where the page says
that nothing is lost with it: nothing under way, its work in the kept history,
its results on the disk or soon made again. The next call has it shown again
and gone on with, as it was, so nobody is told.

Another dataset takes the place of the one shown (:meth:`AgentViewer.start_opening`)
once it is open: one that cannot be opened leaves the one before it. A dataset
the page opened itself (:meth:`AgentViewer.page_opened`) is not the one served,
so a page shown again opens it again first. The work of an unseen page goes
on in a window with its whole history (:meth:`AgentViewer.show_in_window`).
"""

from __future__ import annotations

import contextlib
import json
import logging
import os
import queue
import sys
import threading
import time
from collections.abc import Callable
from pathlib import Path
from typing import TYPE_CHECKING, Any, NamedTuple

from ._agent_files import AgentFiles
from ._agent_link import ViewerLink, ViewerUnavailableError
from ._console import console_print
from ._datasets_beside import viewer_beside

if TYPE_CHECKING:
    from ._hidden_browser import Arrival
    from ._hidden_page import HiddenPage
    from .jupyter import AnnDataViewer

logger = logging.getLogger("cellucid.mcp")

#: How long a call waits before it says what for, and how often it says it then.
TELL_FIRST_SECONDS = 3.0
TELL_SECONDS = 10.0

#: How long a page opened in the person's browser may take to appear before a
#: call is answered that none shows the viewer: whether a browser that took an
#: address shows it cannot be known from here.
WINDOW_SECONDS = 60.0

#: How long nothing is asked of an unseen page before it is ended.
REST_SECONDS = 15 * 60.0

#: How long the browser's storage is asked again for the history of a page
#: before a call is answered that it could not be read. The page itself waits
#: some seconds for it, less than a busy computer can take after a start.
KEPT_SECONDS = 60.0

#: How often it is asked meanwhile.
_ASK_AGAIN_SECONDS = 0.5

#: How often a page that could not be ended then is asked again.
_REST_LOOK_SECONDS = 60.0

#: How often what is waited for is looked at.
_LOOK_SECONDS = 0.05

#: What is opened where no dataset is named yet, in the sentences below.
PAGE_ALONE = "its page"

#: What a waiting call says it waits for.
OPENING = "Cellucid is opening {name}."
OPENING_AGAIN = "Cellucid is opening {name} again."

#: Why a dataset could not be opened, as an agent reads it.
NOT_OPENED = "Cellucid could not open {target}: {reason}"

#: Why the work cannot go on in a window.
NO_WINDOW = (
    "No window can be opened from here: this computer has no screen for it, or no browser took the address.{unseen} "
    "To let the person see it, write the session (history_share) and tell them to open the dataset and then that file at app.cellucid.com, "
    "or with \"cellucid serve\", on a computer with a screen."
)
WINDOW_NOT_SHOWN = "A window was asked for, but no page showed the viewer within a minute.{unseen}"
GOES_ON_UNSEEN = " The work goes on unseen."

#: What a call is answered with after the person closed the window it would work in.
WINDOW_CLOSED = (
    "The window of the person's browser that showed {name} was closed, or is being loaded again. This call was not run. Nothing is lost: that browser keeps the "
    "history of the work, and cellucid_show opens the window again and goes on with it. Ask the person first, unless they just asked for more."
)

NOTHING_TO_SHOW = "No dataset is open yet, so there is nothing to show. Open one first (cellucid_open)."


#: The refusal of one call after an unseen page ended with work of which no history was kept.
STEPS_GONE = (
    "The unseen page ended (for want of memory, or for another file that did not open) and was opened again, but no history of it was kept: "
    "the steps made in it are gone, and the dataset is shown as its file has it. This call was not run. Tell the person, then do the steps again, or go on from a "
    "session file they have (cellucid_open with session)."
)

#: The refusal of one call after an unseen page ended with work whose history could not be read or opened.
STEPS_UNREAD = (
    "The unseen page ended (for want of memory, or for another file that did not open) and was opened again, but could not go on with the history it had kept: "
    "{reason} This call was not run. The steps are not said to be lost: history_saved_list lists what is kept, and history_saved_open goes on with it. Until then they "
    "are not in the page. If the dataset itself did not open, open it again first (cellucid_open)."
)

#: Why the history could not be gone on with, where the page ended once more meanwhile.
PAGE_WENT = "The page went before it answered."

#: The refusal of a call the app gave up on before it was sent.
GIVEN_UP = "The app gave up on this call before it was sent."


def _as_list(said: dict[str, Any]) -> Any:
    """A list the page wrote as its columns and rows, as the list it was (the
    web app's ``result-tables.js``); any other object as it is. A column whose
    name ends in ``?`` is one only some entries have, None where they have not."""
    if said.keys() != {"columns", "rows"}:
        return said
    return [
        {column.removesuffix("?"): value for column, value in zip(said["columns"], row, strict=True) if value is not None or not column.endswith("?")}
        for row in said["rows"]
    ]


def has_screen() -> bool:
    """Whether a window can be opened here: a display, or a program that shows
    addresses elsewhere (``BROWSER``, as VS Code's terminal on a remote computer
    sets it). Without either, a Linux computer's ``webbrowser`` starts a browser
    for terminals, on this process's own input and output."""
    return not sys.platform.startswith("linux") or any(map(os.environ.get, ("DISPLAY", "WAYLAND_DISPLAY", "BROWSER")))


def answer_of(viewer: AnnDataViewer, request: Any) -> Any:
    """What the page that shows ``viewer`` answers ``request``, for as long as it is there."""
    if request._waiter is not None:
        # Taken here, so a refusal is raised and not printed too.
        request._waiter.collected = True
    while not request.done:
        if not viewer._agent_port.connected():
            raise ViewerUnavailableError("agent-viewer-not-shown", "The viewer's page went before it answered.")
        time.sleep(_LOOK_SECONDS)
    return request.result()


def data_of(text: str) -> dict[str, Any]:
    """The data of a page's answer: it comes first, between its tags; what the
    page says of the person's settings follows."""
    data: dict[str, Any] = json.JSONDecoder(object_hook=_as_list).raw_decode(text, text.index("{"))[0]
    return data


class PageRefusedError(Exception):
    """The page refused a tool this server called itself, with its sentence."""


class Kept(NamedTuple):
    """What became of the history a browser kept of the dataset shown: the one
    gone on with (what ``history_saved_open`` answers), or why it could not be
    gone on with; neither where the browser keeps none."""

    opened: dict[str, Any] | None = None
    unread: str | None = None


class Opening:
    """One opening: of the dataset at ``path``, or of the page with none; whether it ended, and why it failed.
    ``words`` say what a call that waits for it waits for."""

    def __init__(self, path: Path | None, words: str = OPENING) -> None:
        self.path = path
        self.target = PAGE_ALONE if path is None else str(path)
        #: What a call that waits for it says it waits for.
        self.waits = words.format(name=PAGE_ALONE if path is None else path.name)
        self.done = threading.Event()
        self.failure: str | None = None

    @property
    def file(self) -> Path | None:
        """The file it opens, links followed."""
        return None if self.path is None else self.path.expanduser().resolve()


class AgentViewer:
    """The viewer this process serves for its agent, one dataset at a time.

    ``page`` is the unseen page, or None for a window of the person's browser,
    which is opened unless ``open_browser`` is False (its address is then
    printed on stderr alone). ``files`` says which datasets of this computer the
    page may read beside the one shown (:mod:`cellucid._datasets_beside`).
    ``options`` are the viewer's own (``web_source_url``, ``web_cache_dir``).
    """

    def __init__(
        self, *, files: AgentFiles | None = None, page: HiddenPage | None = None, open_browser: bool = True, port: int | None = None, **options: Any
    ) -> None:
        self._files = AgentFiles([]) if files is None else files
        self._page = page
        self._open_browser = open_browser
        self._port = port
        self._options = options
        self._opening: Opening | None = None
        #: The last time the unseen page was shown again.
        self._again: Opening | None = None
        self._viewer: AnnDataViewer | None = None
        #: Until when a window just opened may still be on its way.
        self._window_until = 0.0
        #: Whether a window was opened that no answer has spoken of yet.
        self._window_new = False
        #: The viewer whose page a window showed.
        self._window_of: AnnDataViewer | None = None
        #: Whether the page shown holds work: a session loaded, or a call sent that may have changed something.
        self._holds_work = False
        #: What became of the history of a page that ended with work and was not gone on with, until a call was told.
        self._lost: Kept | None = None
        self._said_next: tuple[str, Kept] | None = None
        #: Whether the page was ended here because nobody asked anything of it, and was not shown again yet.
        self._rests = False
        self._closed = threading.Event()
        if page is not None:
            threading.Thread(target=self._rest_when_quiet, name="cellucid-mcp-rest", daemon=True).start()
        #: What the page has open that is not the dataset served: the arguments it was opened with, and its name.
        self._page_dataset: tuple[dict[str, Any], str] | None = None
        #: The port each file was served on: opened again it is at its address again, where the browser keeps its history.
        self._ports: dict[Path, int] = {}
        self._lock = threading.Lock()

    @property
    def unseen(self) -> bool:
        """Whether nobody sees the page this process opens."""
        return self._page is not None

    @property
    def opening(self) -> str | None:
        """What is being opened now, or None."""
        opening = self._opening
        return None if opening is None or opening.done.is_set() else opening.target

    @property
    def failure(self) -> str | None:
        """Why the dataset asked for last could not be opened, or None."""
        return None if self._opening is None else self._opening.failure

    def link(self) -> ViewerLink | None:
        """The viewer's agent port, or None while none is served."""
        viewer = self._viewer
        return None if viewer is None else viewer._agent_port

    @property
    def empty(self) -> bool:
        """Whether the page is there and nothing was opened in it yet."""
        return self._viewer is not None and self._opening is not None and self._opening.path is None and self._page_dataset is None

    @property
    def page_dataset(self) -> str | None:
        """The name of the dataset the page opened itself, or None while it shows the one served."""
        return None if self._page_dataset is None else self._page_dataset[1]

    # -- opening -------------------------------------------------------------

    def start_opening(self, path: str | Path, session: Path | None = None) -> Opening:
        """Open ``path`` in a thread of its own, and load ``session`` into it;
        calls wait for it (:meth:`ready`). It takes the place of the dataset
        open before, which stays where this one cannot be opened."""
        return self._start(Opening(Path(path)), session)

    def start_page(self) -> Opening:
        """Open the page with no dataset, for a call that opens one in it or needs none."""
        return self._start(Opening(None))

    def _start(self, opening: Opening, session: Path | None = None) -> Opening:
        before, self._opening = self._opening, opening
        threading.Thread(target=self._open, args=(opening, session, before), name="cellucid-mcp-open", daemon=True).start()
        return opening

    def _open(self, opening: Opening, session: Path | None, before: Opening | None) -> None:
        with self._lock:
            earlier, viewer = self._viewer, None
            file = opening.file
            opened_before = file in self._ports
            same = before is not None and file is not None and file == before.file
            left, closed = same and self._holds_work, same and self.window_closed() is not None
            try:
                if closed:  # Its address is what the browser keeps the history by, so the next viewer needs it.
                    self._stop(earlier)
                    earlier = None
                viewer = self._viewer = self._serve(opening.path)
                if file is not None:
                    self._ports[file] = viewer.port
                self._show(viewer)
                self._said_next = None
                if session is not None:
                    self._load(viewer, session)
                elif opened_before and (self._page is not None or closed):
                    # The person sees the offer to go on in a window of theirs; after one they closed the agent says that it was taken.
                    if self._page is None:
                        self._window_shown(viewer._agent_port)
                    kept = self._go_on(viewer)
                    if kept.opened is not None:
                        self._said_next = ("opened again", kept)
                    elif kept.unread is not None:
                        self._said_next = ("opened unread", kept)
                    elif left:
                        self._said_next = ("opened anew", kept)
                self._holds_work = session is not None or (self._said_next is not None and self._said_next[1].opened is not None)
                self._lost, self._page_dataset, self._rests = None, None, False
                self._stop(earlier)
            except Exception as error:  # said to the agent and on stderr; the server stays up
                logger.debug("Opening %s failed", opening.target, exc_info=True)
                opening.failure = NOT_OPENED.format(target=opening.target, reason=error)
                console_print(opening.failure, file=sys.stderr)
                self._stop(viewer)
                self._viewer = earlier
                if earlier is not None:
                    self._opening = before
            finally:
                opening.done.set()

    def _show(self, viewer: AnnDataViewer) -> None:
        if self._page is not None:
            from ._hidden_browser import HiddenBrowserError

            try:
                self._page.show(viewer.viewer_url)
                return
            except HiddenBrowserError as error:
                if error.code != "browser-forbidden" or not (self._open_browser and has_screen()):
                    raise
                # As where there is no such browser at all: the viewer opens in a window.
                console_print(f"{error} The viewer opens in your browser instead.", file=sys.stderr)
                self._page.close()
                self._page = None
        self._open_window(viewer)

    def _load(self, viewer: AnnDataViewer, session: Path) -> None:
        """Load a session file into the page that shows ``viewer``."""
        while not viewer._agent_port.connected():
            if time.monotonic() > self._window_until:
                raise ViewerUnavailableError("agent-viewer-not-shown", f"No page showed the viewer, so {session.name} was not loaded.")
            time.sleep(_LOOK_SECONDS)
        answer_of(viewer, viewer.load_session(session))

    def _serve(self, path: Path | None) -> AnnDataViewer:
        viewer = viewer_beside(self._files, "cellucid-mcp", another=self._viewer is not None)
        if path is None:
            from .anndata_server import NO_DATASET

            return viewer(NO_DATASET, port=self._port, auto_open=False, **self._options)
        port = self._ports.get(path.expanduser().resolve(), self._port)
        return viewer(str(path.expanduser()), port=port, auto_open=False, **self._options)

    def _open_window(self, viewer: AnnDataViewer) -> bool:
        """Open the viewer in the person's browser; returns whether one took its address."""
        import webbrowser

        console_print(f"Cellucid viewer: {viewer.viewer_url}", file=sys.stderr)
        opened = self._open_browser and has_screen() and webbrowser.open(viewer.viewer_url) is True
        if opened:
            self._window_until, self._window_new = time.monotonic() + WINDOW_SECONDS, True
        elif self._open_browser:
            console_print("Open the address above in a browser: no browser could be opened from here.", file=sys.stderr)
        return opened

    def window_opened(self) -> bool:
        """Whether a window was opened since this was last asked, so that one answer says it."""
        said, self._window_new = self._window_new, False
        return said

    def window_closed(self) -> str | None:
        """What a call is answered with where the window that showed the viewer
        is not there any more, or None: it is there, never was, or nobody sees the page."""
        viewer = self._viewer
        if viewer is None or self._page is not None:
            return None
        if viewer._agent_port.connected():
            self._window_of = viewer
            return None
        opening = self._opening
        name = self.page_dataset or (opening.path.name if opening is not None and opening.path is not None else "the dataset")
        return WINDOW_CLOSED.format(name=name) if self._window_of is viewer else None

    def show_in_window(self) -> Kept | None:
        """Go on in a window of the person's browser: with an unseen page, its
        whole history is taken there and the unseen page ends; a window that
        was closed is opened again and goes on with the history its browser
        kept; what became of it is returned (None where there was nothing to go on with).
        Raises :class:`ViewerUnavailableError` where no window comes, and the
        work goes on as before."""
        with self._lock:
            again = self._in_window()
            self._window_new = False  # The answer of the tool that asked for it says so.
            return again

    def _in_window(self) -> Kept | None:
        """:meth:`show_in_window`, with the lock held."""
        viewer = self._viewer
        if viewer is None or self.empty:
            raise ViewerUnavailableError("agent-viewer-none", NOTHING_TO_SHOW)
        port, page = viewer._agent_port, self._page
        if page is None:
            if port.connected():
                return None
            closed = self.window_closed() is not None
            if not self._open_window(viewer):
                raise ViewerUnavailableError("agent-window-none", self._no_window())
            unopened = None
            if closed or self._page_dataset is not None:
                self._window_shown(port)
                unopened = self._open_in_page(viewer)
            if not closed:
                return None
            kept, held = self._go_on(viewer, unopened), self._holds_work
            self._holds_work = kept.opened is not None
            return kept if held or kept != Kept() else None
        if not has_screen():
            raise ViewerUnavailableError("agent-window-none", self._no_window())
        session = answer_of(viewer, viewer.request_session())
        page.hide()
        while port.connected():
            time.sleep(_LOOK_SECONDS)
        try:
            if not self._open_window(viewer):
                raise ViewerUnavailableError("agent-window-none", self._no_window())
            self._window_shown(port)
        except ViewerUnavailableError:
            self._show(viewer)
            self._open_in_page(viewer)
            self._load(viewer, session.path)
            raise
        self._page = None
        page.close()
        self._open_in_page(viewer)
        self._load(viewer, session.path)
        return None

    def _no_window(self, why: str = NO_WINDOW) -> str:
        return why.format(unseen="" if self._page is None else GOES_ON_UNSEEN)

    def _window_shown(self, port: ViewerLink) -> None:
        """Wait until the window just opened shows its page."""
        while not port.connected():
            if time.monotonic() > self._window_until:
                raise ViewerUnavailableError("agent-window-none", self._no_window(WINDOW_NOT_SHOWN))
            time.sleep(_LOOK_SECONDS)
        self._window_of = self._viewer

    # -- files -----------------------------------------------------------------

    def take_files(self) -> None:
        """Take the files the unseen page writes from now on (:meth:`arrivals`)."""
        if self._page is not None:
            self._page.take_files()

    def arrivals(self) -> list[Arrival]:
        """The files the unseen page has written since it was shown; none of a
        window's, which the person's browser keeps."""
        return [] if self._page is None else self._page.arrivals()

    # -- a call ----------------------------------------------------------------

    def worked_in(self) -> None:
        """A call that may change something was sent to the page."""
        self._holds_work = True

    def go_on_from(self, session: Path) -> None:
        """Load a session file into the page, of the dataset it opened itself."""
        with self._lock:
            if self._viewer is None:
                raise ViewerUnavailableError("agent-viewer-none", NOTHING_TO_SHOW)
            self._load(self._viewer, session)
            self._holds_work = True

    def page_opened(self, arguments: dict[str, Any], name: str) -> None:
        """The page opened the dataset ``name`` in place of what it showed, by ``dataset_open`` with ``arguments``."""
        self._page_dataset = (dict(arguments), name)

    def _open_in_page(self, viewer: AnnDataViewer) -> str | None:
        """Open what the page before had open, in one just shown; returns why
        it did not open, or None. The person allowed it there, so what the page
        asks about it is answered."""
        if self._page_dataset is not None:
            try:
                self._asked(viewer, "dataset_open", self._page_dataset[0], allow=True)
            except PageRefusedError as refused:
                console_print(f"cellucid mcp: dataset_open: {refused}", file=sys.stderr)
                return str(refused)
        return None

    def said_next(self) -> tuple[str, Kept] | None:
        """What became of the history, given once, for the next answer to say:
        ``"page ended"``, ``"rested"`` or ``"opened again"`` with the kept one
        gone on with, ``"opened unread"`` with why a file opened again is not
        gone on with, or ``"opened anew"``: a file that was open with steps in
        its history begins without them."""
        said, self._said_next = self._said_next, None
        return said

    def ready(self, tell: Callable[[str], None], given_up: threading.Event) -> ViewerLink | None:
        """The viewer once it takes calls, or None where this process opened
        none. ``tell`` hears what a long wait is for; ``given_up`` ends the
        wait when the app no longer wants the answer."""
        while (opening := self._opening) is not None and not opening.done.is_set():
            self.wait_for(opening, tell, given_up)
        if opening is None:
            return None
        if opening.failure is not None:
            raise ViewerUnavailableError("agent-viewer-not-opened", opening.failure)
        viewer = self._viewer
        if viewer is None:
            return None
        port = viewer._agent_port
        if self._page is not None:
            self._have_page(self._page, viewer, opening, tell, given_up)
        else:
            self._wait(
                lambda: port.connected() or self._window_of is viewer or time.monotonic() > self._window_until, opening.waits, tell, given_up
            )
            closed = self.window_closed()
            if closed is not None:
                raise ViewerUnavailableError("agent-viewer-not-shown", closed)
        return port

    def wait_for(self, opening: Opening, tell: Callable[[str], None], given_up: threading.Event) -> None:
        """Wait until ``opening`` ended, whichever way."""
        self._wait(opening.done.is_set, opening.waits, tell, given_up)

    @staticmethod
    def _wait(over: Callable[[], bool], words: str, tell: Callable[[str], None], given_up: threading.Event) -> None:
        next_word = time.monotonic() + TELL_FIRST_SECONDS
        while not over():
            if given_up.wait(_LOOK_SECONDS):
                raise ViewerUnavailableError("agent-call-given-up", GIVEN_UP)
            if time.monotonic() >= next_word:
                tell(words)
                next_word = time.monotonic() + TELL_SECONDS

    def _have_page(
        self, page: HiddenPage, viewer: AnnDataViewer, opened: Opening, tell: Callable[[str], None], given_up: threading.Event
    ) -> None:
        """Wait until the unseen page is there for a call, or raise with what the one before took with it."""
        self._show_again(page, viewer, opened, tell, given_up)
        lost, self._lost = self._lost, None
        if lost is not None:
            if lost.unread is not None:
                raise ViewerUnavailableError("agent-steps-unread", STEPS_UNREAD.format(reason=lost.unread))
            raise ViewerUnavailableError("agent-steps-gone", STEPS_GONE)

    def _show_again(
        self, page: HiddenPage, viewer: AnnDataViewer, opened: Opening, tell: Callable[[str], None], given_up: threading.Event
    ) -> None:
        """Where the unseen page ended (it rested, it ran out of memory, or it was to show another file that did
        not open), show the viewer again and go on with its work; wait where that is under way."""

        def there() -> bool:
            return not self._rests and page.running() and viewer._agent_port.page_there()

        def show(again: Opening) -> None:
            try:
                with self._lock:
                    # Shown again by another call, or gone on with elsewhere, meanwhile.
                    if viewer is not self._viewer or page is not self._page or there():
                        return
                    self._show(viewer)
                    viewer._agent_port.awake()
                    rested, self._rests = self._rests, False
                    unopened = self._open_in_page(viewer)
                    if self._holds_work and not self.empty:
                        # Until the kept history is open, its steps are not there.
                        self._lost = Kept(unread=PAGE_WENT)
                        kept = self._go_on(viewer, unopened)
                        self._holds_work = kept.opened is not None
                        # A page that rested had kept every step it held: where none is kept, it held none.
                        self._lost = None if kept.opened is not None or (rested and kept == Kept()) else kept
                        # As it was: there is nothing to say of a page that rested.
                        as_it_was = kept.opened is None or (rested and kept.opened["not_restored"] is None)
                        self._said_next = None if as_it_was else ("rested" if rested else "page ended", kept)
            except Exception as error:
                again.failure = NOT_OPENED.format(target=opened.target, reason=error)
            finally:
                again.done.set()

        again = self._again
        if again is None or again.done.is_set():
            if there():
                return
            again = self._again = Opening(opened.path, OPENING_AGAIN)
            threading.Thread(target=show, args=(again,), name="cellucid-mcp-show", daemon=True).start()
        self._wait(again.done.is_set, again.waits, tell, given_up)
        if again.failure is not None:
            raise ViewerUnavailableError("agent-viewer-not-opened", again.failure)

    # -- a page nobody asks anything of ------------------------------------------

    def _rest_when_quiet(self) -> None:
        """End the unseen page each time nothing was asked of it for :data:`REST_SECONDS`, for as long as there is one."""
        wait = REST_SECONDS
        while not self._closed.wait(wait) and self._page is not None:
            viewer = self._viewer
            quiet = 0.0 if viewer is None or self._rests else viewer._agent_port.quiet_for()
            if quiet >= REST_SECONDS and not self._rest():
                # Something is under way, or would be lost.
                wait = _REST_LOOK_SECONDS
            else:
                wait = max(REST_SECONDS - quiet, _LOOK_SECONDS)

    def _rest(self) -> bool:
        """End the unseen page, which gives its memory back, and have the next call show it again; returns
        whether it was: not while the page says that something would be lost, nor where a call came meanwhile."""
        with self._lock:
            viewer, page = self._viewer, self._page
            if self._rests or viewer is None or page is None or not page.running() or not page.may_rest():
                return False
            port = viewer._agent_port
            # Before the port lets go of the page: a call made from then on finds no page there.
            self._rests = True
            if not port.rest(REST_SECONDS, lambda: self._wake(viewer)):
                self._rests = False
                return False
            page.hide()
            while port.page_there():
                time.sleep(_LOOK_SECONDS)
            return True

    def _wake(self, viewer: AnnDataViewer) -> None:
        """Show ``viewer``'s page again, for a call another program sent it."""
        page, opening = self._page, self._opening
        if page is not None and opening is not None:
            self._have_page(page, viewer, opening, lambda words: None, threading.Event())

    def _saved_last(self, viewer: AnnDataViewer) -> str | None:
        """The history the browser keeps of the dataset shown, the most recently
        written; None where it keeps none. A page that cannot read what is kept
        is asked again for :data:`KEPT_SECONDS`, and then what it says is raised."""
        until = time.monotonic() + KEPT_SECONDS
        while True:
            try:
                saved = self._asked(viewer, "history_saved_list", {})["saved"]
                return next((state["id"] for state in saved if state["this_dataset"] and state["kind"] == "autosave" and state["openable"]), None)
            except PageRefusedError:
                if time.monotonic() >= until:
                    raise
            time.sleep(_ASK_AGAIN_SECONDS)

    def _go_on(self, viewer: AnnDataViewer, unopened: str | None = None) -> Kept:
        """Go on with the history the browser keeps of the dataset shown, as
        **Continue** of the page's offer does; ``unopened`` is why that dataset is not open."""
        if unopened is not None:
            return Kept(unread=unopened)
        try:
            saved = self._saved_last(viewer)
            return Kept() if saved is None else Kept(self._asked(viewer, "history_saved_open", {"saved": saved}))
        except PageRefusedError as refused:
            console_print(f"cellucid mcp: The history kept was not gone on with: {refused}", file=sys.stderr)
            return Kept(unread=str(refused))

    @staticmethod
    def _asked(viewer: AnnDataViewer, tool: str, args: dict[str, Any], *, allow: bool = False) -> dict[str, Any]:
        """What the page answers a tool this server calls itself. Raises
        :class:`PageRefusedError` where it refuses, which says nothing of what
        was asked about, and :class:`ViewerUnavailableError` where the page went.
        ``allow`` answers a question about it, which the person answered before.
        The answer stays here, so it is not asked for names and summaries only."""
        port = viewer._agent_port
        heard: queue.SimpleQueue[tuple[str, dict[str, Any]]] = queue.SimpleQueue()
        name = f"local-{os.urandom(6).hex()}"
        connection = {"id": name, "client": None, "summariesOnly": False}
        port.start_call(name, tool, args, "Cellucid", connection, lambda kind, data: heard.put((kind, data)))
        while True:
            kind, data = heard.get()
            if kind == "asking":
                port.answer(name, allow)
            elif kind == "result":
                text = data["result"]["content"][0]["text"]
                if data["result"].get("isError"):
                    raise PageRefusedError(text)
                return data_of(text)
            elif kind in {"failed", "stopped"}:
                raise ViewerUnavailableError("agent-viewer-not-shown", str(data["reason"]))

    # -- the end ---------------------------------------------------------------

    @staticmethod
    def _stop(viewer: AnnDataViewer | None) -> None:
        if viewer is not None:
            with contextlib.suppress(Exception), contextlib.redirect_stdout(sys.stderr):
                viewer.stop()

    def close(self) -> None:
        """Stop the viewer and end the unseen page."""
        self._closed.set()
        viewer, self._viewer = self._viewer, None
        self._stop(viewer)
        if self._page is not None:
            self._page.close()
