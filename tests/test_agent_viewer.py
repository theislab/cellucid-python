"""The viewer ``cellucid mcp`` opens itself (:mod:`cellucid._agent_viewer`):
what a call an agent makes meanwhile waits for, and how each wait ends.

The page is a stand-in here, so each moment is the test's to choose;
``test_hidden_page.py`` walks the same with a real one.
"""

from __future__ import annotations

import errno
import json
import os
import queue
import socket
import tempfile
import threading
from collections.abc import Iterable
from pathlib import Path
from types import SimpleNamespace
from typing import Any, BinaryIO

import pytest
from _mcp_client import until
from _refusals import refused

from cellucid import _agent_viewer, _saved_file
from cellucid._agent_files import AgentFiles
from cellucid._agent_link import ViewerAgentPort, ViewerUnavailableError
from cellucid._agent_viewer import AgentViewer, Kept
from cellucid._hidden_browser import Arrival, HiddenBrowserError
from cellucid._mcp_core import (
    IN_WINDOW,
    NOTHING_OPEN,
    UNSEEN_ENDED,
    LocalAgentSession,
    mcp_tools_document,
)


class Port(ViewerAgentPort):
    """The agent port of a viewer whose page is there when the test says so, and answers at once unless ``answers`` is False."""

    def __init__(self) -> None:
        super().__init__(send=self._take, connected=lambda: self.shown, describe=lambda: {"viewer": "v1", "dataset": {"id": "pbmc", "name": "PBMC"}})
        self.shown = False
        self.answers = True
        #: The histories the browser keeps of the dataset, as ``history_saved_list`` says them.
        self.kept: list[dict[str, Any]] = []
        #: The tools the page refuses, each with how often; without end where None.
        self.refuses: dict[str, int | None] = {}
        #: What the history gone on with could not bring back.
        self.lacks: str | None = None
        self.called: list[tuple[str, dict[str, Any]]] = []

    #: The sentence of whatever it refuses.
    refusal = "It could not be read."

    def _take(self, command: dict[str, Any]) -> None:
        tool = command["tool"]
        self.called.append((tool, command["args"]))
        if not self.answers:
            return
        said = {"saved": _as_written(self.kept)} if tool == "history_saved_list" else {"steps": 3, "not_restored": self.lacks}
        left = self.refuses.get(tool, 0)
        failed = left != 0
        if left:
            self.refuses[tool] = left - 1
        text = f"<cellucid-data>{json.dumps(said)}</cellucid-data>\n[Cellucid: the person's settings for you now. {{…}}]"
        result = {"content": [{"type": "text", "text": self.refusal if failed else text}], "isError": failed}
        self.deliver("agent_result", {"requestId": command["requestId"], "result": result})


def _as_written(entries: list[dict[str, Any]]) -> Any:
    """A list as the page writes it: of three entries and more, its columns and rows."""
    if len(entries) < 3:
        return entries
    return {"columns": list(entries[0]), "rows": [list(entry.values()) for entry in entries]}


def test_a_list_the_page_wrote_as_a_table_is_read_as_the_list_it_was() -> None:
    table = mcp_tools_document()["resultData"]["examples"]["table"]
    assert table["text"] != table["json"]
    assert json.loads(table["text"], object_hook=_agent_viewer._as_list) == json.loads(table["json"])


class Request:
    """A request the page answers at once, or never (``answer`` None)."""

    def __init__(self, answer: Any) -> None:
        self._waiter = None
        self.done = answer is not None
        self.result = lambda: answer


def _kept(name: str, **other: Any) -> dict[str, Any]:
    return {"id": name, "kind": "autosave", "this_dataset": True, "openable": True, **other}


class Viewer:
    viewer_url = "http://127.0.0.1:1/?viewer=true"
    port = 1

    def __init__(self) -> None:
        self._agent_port = Port()
        self.stopped = False
        #: The session files loaded into whichever page shows it.
        self.loaded: list[str] = []
        self.answers = True

    def stop(self) -> None:
        self.stopped = True
        self._agent_port.shown = False

    def request_session(self) -> Request:
        return Request(SimpleNamespace(path=Path("/tmp/taken.cellucid-session")))

    def load_session(self, session: Path) -> Request:
        self.loaded.append(session.name)
        return Request({} if self.answers else None)


class Page:
    """An unseen page that opens its dataset once ``go`` is set, or fails with ``error``."""

    def __init__(self, viewer: Viewer) -> None:
        self.viewer = viewer
        self.go = threading.Event()
        self.error: Exception | None = None
        self.shows = 0
        self.ran = True
        self.closed = False
        #: Whether nothing would be lost with it, as it says itself.
        self.may = True
        self.hides = 0

    def show(self, address: str) -> None:
        self.shows += 1
        assert self.go.wait(30)
        if self.error is not None:
            raise self.error
        self.viewer._agent_port.shown = True

    def running(self) -> bool:
        return self.ran

    def may_rest(self) -> bool:
        return self.may

    def hide(self) -> None:
        self.hides += 1
        self.viewer._agent_port.shown = False
        self.viewer._agent_port.page_gone()

    def arrivals(self) -> list[Any]:
        return []

    def close(self) -> None:
        self.closed = True


@pytest.fixture
def opened(monkeypatch: pytest.MonkeyPatch) -> tuple[AgentViewer, Page, Viewer]:
    viewer = Viewer()
    page = Page(viewer)
    monkeypatch.setattr(AgentViewer, "_serve", lambda self, path: viewer)
    monkeypatch.setattr(_agent_viewer, "TELL_FIRST_SECONDS", 0.0)
    monkeypatch.setattr(_agent_viewer, "TELL_SECONDS", 0.0)
    return AgentViewer(page=page), page, viewer  # type: ignore[arg-type]


def test_a_call_waits_for_the_dataset_says_what_for_and_goes_once_it_is_open(opened: tuple[AgentViewer, Page, Viewer]) -> None:
    own, page, viewer = opened
    assert own.ready(lambda words: None, threading.Event()) is None, "nothing was opened: nothing to wait for"
    own.start_opening("/data/pbmc.h5ad")
    said: list[str] = []

    def tell(words: str) -> None:
        said.append(words)
        page.go.set()

    assert own.ready(tell, threading.Event()) is viewer._agent_port
    assert said[0] == _agent_viewer.OPENING.format(name="pbmc.h5ad")
    assert own.opening is None and own.failure is None
    own.close()
    assert viewer.stopped and page.closed


def test_a_dataset_that_does_not_open_ends_the_wait_with_why_and_so_does_every_later_call(
    opened: tuple[AgentViewer, Page, Viewer], capsys: pytest.CaptureFixture[str]
) -> None:
    own, page, viewer = opened
    page.error = RuntimeError("The file holds no cells.")
    page.go.set()
    dataset = Path("/data/empty.h5ad")
    own.start_opening(dataset)
    sentence = _agent_viewer.NOT_OPENED.format(target=dataset, reason="The file holds no cells.")
    for _ in range(2):
        with refused("agent-viewer-not-opened", ViewerUnavailableError) as caught:
            own.ready(lambda words: None, threading.Event())
        assert str(caught.value) == sentence
    assert sentence in capsys.readouterr().err
    assert viewer.stopped and own.link() is None
    assert LocalAgentSession(own=own, discover=list).status()["advice"] == sentence


def test_a_call_its_app_gave_up_on_stops_waiting(opened: tuple[AgentViewer, Page, Viewer]) -> None:
    own, page, _ = opened
    own.start_opening("/data/pbmc.h5ad")
    given_up = threading.Event()
    with refused("agent-call-given-up", ViewerUnavailableError):
        own.ready(lambda words: given_up.set(), given_up)
    page.go.set()


def test_an_unseen_page_that_ended_is_shown_again_for_the_next_call(opened: tuple[AgentViewer, Page, Viewer]) -> None:
    own, page, viewer = opened
    page.go.set()
    own.start_opening("/data/pbmc.h5ad")
    own.ready(lambda words: None, threading.Event())
    viewer._agent_port.shown = False
    assert LocalAgentSession(own=own, discover=list).status()["advice"] == UNSEEN_ENDED, "nobody is told to open an address"
    assert own.ready(lambda words: None, threading.Event()) is viewer._agent_port
    assert page.shows == 2 and viewer._agent_port.shown
    # Its browser ended, and its closed channel is not noticed yet.
    page.ran = False
    own.ready(lambda words: None, threading.Event())
    assert page.shows == 3
    page.ran = True
    viewer._agent_port.shown = False
    page.error = RuntimeError("No memory.")
    with refused("agent-viewer-not-opened", ViewerUnavailableError):
        own.ready(lambda words: None, threading.Event())
    page.error = None
    assert own.ready(lambda words: None, threading.Event()) is viewer._agent_port, "a failure is not kept: the next call tries again"


def test_a_window_is_waited_for_while_it_may_still_appear_and_not_after_it_was_closed(monkeypatch: pytest.MonkeyPatch) -> None:
    viewer = Viewer()
    monkeypatch.setattr(AgentViewer, "_serve", lambda self, path: viewer)
    monkeypatch.setattr(_agent_viewer, "TELL_FIRST_SECONDS", 0.0)
    monkeypatch.setattr(_agent_viewer, "TELL_SECONDS", 0.0)
    monkeypatch.setattr(_agent_viewer, "has_screen", lambda: True)
    monkeypatch.setattr("webbrowser.open", lambda address: True)
    own = AgentViewer()
    opened = Path("/data/pbmc.h5ad")
    own.start_opening(str(opened))

    def appear(words: str) -> None:
        if own.link() is not None:
            viewer._agent_port.shown = True

    own.ready(appear, threading.Event())
    assert viewer._agent_port.shown
    assert own.window_opened() and not own.window_opened(), "one answer says that it opened"
    # A page that is gone was closed by the person: nothing waits for it, and the agent hears which file it was of.
    viewer._agent_port.shown = False
    with refused("agent-viewer-not-shown", ViewerUnavailableError) as caught:
        own.ready(lambda words: pytest.fail("waited"), threading.Event())
    assert opened.name in str(caught.value)
    assert LocalAgentSession(own=own, discover=lambda: []).status()["advice"] == str(caught.value)
    own.close()


def test_a_browser_an_administrator_keeps_from_working_unseen_leaves_the_viewer_a_window(
    opened: tuple[AgentViewer, Page, Viewer], monkeypatch: pytest.MonkeyPatch
) -> None:
    own, page, viewer = opened
    windows: list[str] = []
    monkeypatch.setattr("webbrowser.open", lambda address: windows.append(address) or setattr(viewer._agent_port, "shown", True) or True)
    page.error = why = HiddenBrowserError("browser-forbidden", "Not here.")
    page.go.set()
    monkeypatch.setattr(_agent_viewer, "has_screen", lambda: False)
    own.start_opening("/data/pbmc.h5ad")
    with refused("agent-viewer-not-opened", ViewerUnavailableError) as caught:
        own.ready(lambda words: None, threading.Event())
    assert str(why) in str(caught.value) and windows == [], "no screen: the reason is all there is"
    monkeypatch.setattr(_agent_viewer, "has_screen", lambda: True)
    own.start_opening("/data/pbmc.h5ad")
    assert own.ready(lambda words: None, threading.Event()) is viewer._agent_port
    assert windows == [viewer.viewer_url] and own.window_opened() and page.closed
    own.close()


def test_a_window_the_person_closed_is_opened_again_with_the_history_its_browser_kept(monkeypatch: pytest.MonkeyPatch) -> None:
    viewers = [Viewer()]
    port = viewers[0]._agent_port
    monkeypatch.setattr(AgentViewer, "_serve", lambda self, path: viewers[-1])
    monkeypatch.setattr(_agent_viewer, "has_screen", lambda: True)
    monkeypatch.setattr("webbrowser.open", lambda address: setattr(viewers[-1]._agent_port, "shown", True) or True)
    own = AgentViewer()
    session = LocalAgentSession(own=own, discover=lambda: [])

    def another(kept: list[dict[str, Any]]) -> Port:
        viewers.append(Viewer())
        viewers[-1]._agent_port.kept = kept
        return viewers[-1]._agent_port

    def show() -> str:
        port.called = []
        return str(session.show_result()["content"][0]["text"])

    own.start_opening("/data/pbmc.h5ad")
    _ready(own)
    assert show() == IN_WINDOW and port.called == [], "it is there"
    # Without work of the agent's, that of the person is gone on with; where there was none, nothing is said of it.
    for kept, said in (([], IN_WINDOW), ([_kept("by hand")], "(steps: 3)")):
        port.shown, port.kept = False, kept
        assert said in show() and port.called[0][0] == "history_saved_list"
    own.worked_in()
    port.shown, port.kept = False, []
    assert "no history was kept" in show()
    # What its browser does not say is not said to be gone.
    monkeypatch.setattr(_agent_viewer, "KEPT_SECONDS", 0.0)
    port.shown, port.refuses = False, {"history_saved_list": None}
    unread = show()
    assert port.refusal in unread and "no history was kept" not in unread
    # Closed, and the file opened again in place of the window: the same.
    own.worked_in()
    port.shown, closed = False, viewers[0]
    port = another([_kept("the work")])
    own.start_opening("/data/pbmc.h5ad")
    assert _ready(own) is port and own.said_next() == ("opened again", Kept({"steps": 3, "not_restored": None})) and closed.stopped
    # While its window is there, going on is the person's to choose: the page offers it.
    port = another([_kept("the work")])
    own.start_opening("/data/pbmc.h5ad")
    assert _ready(own) is port and own.said_next() is None and port.called == []
    # No window comes: what is there is not said to go on unseen.
    port.shown = False
    monkeypatch.setattr("webbrowser.open", lambda address: False)
    with refused("agent-window-none", ViewerUnavailableError) as caught:
        own.show_in_window()
    assert "unseen" not in str(caught.value)
    own.close()


def _ready(own: AgentViewer) -> Any:
    return own.ready(lambda words: None, threading.Event())


def test_another_dataset_takes_the_place_of_the_one_open_and_one_that_does_not_open_leaves_it(
    opened: tuple[AgentViewer, Page, Viewer], monkeypatch: pytest.MonkeyPatch
) -> None:
    own, page, first = opened
    page.go.set()
    own.start_opening("/data/first.h5ad")
    assert _ready(own) is first._agent_port
    bad = page.viewer = Viewer()
    monkeypatch.setattr(AgentViewer, "_serve", lambda self, path: page.viewer)
    page.error = RuntimeError("The file holds no cells.")
    opening = own.start_opening("/data/bad.h5ad")
    own.wait_for(opening, lambda words: None, threading.Event())
    assert opening.failure is not None and bad.stopped and not first.stopped
    assert own.failure is None and _ready(own) is first._agent_port, "the one open before is worked on as before"
    second = page.viewer = Viewer()
    page.error = None
    own.start_opening("/data/second.h5ad", Path("/data/work.cellucid-session"))
    assert _ready(own) is second._agent_port and first.stopped and second.loaded == ["work.cellucid-session"]


def test_a_session_whose_page_goes_is_a_dataset_that_did_not_open(opened: tuple[AgentViewer, Page, Viewer]) -> None:
    own, page, viewer = opened
    page.go.set()
    viewer.answers = False
    opening = own.start_opening("/data/pbmc.h5ad", Path("/data/work.cellucid-session"))
    until(lambda: viewer.loaded, "the session's load")
    viewer._agent_port.shown = False
    own.wait_for(opening, lambda words: None, threading.Event())
    assert opening.failure is not None and "went before it answered" in opening.failure and viewer.stopped


def test_the_work_of_a_page_that_ended_is_gone_on_with_or_said_to_be_gone_once(opened: tuple[AgentViewer, Page, Viewer]) -> None:
    own, page, viewer = opened
    port = viewer._agent_port
    page.go.set()
    own.start_opening("/data/pbmc.h5ad")
    _ready(own)
    # Nothing was changed in it: nothing to go on with, and nothing to say.
    port.shown = False
    port.kept = [_kept("older")]
    assert _ready(own) is port and own.said_next() is None and port.called == []
    # A change was made: its history is opened by itself, the last one written of this dataset, and the next answer says so, once.
    own.worked_in()
    port.shown = False
    port.kept = [_kept("another", this_dataset=False), _kept("a save", kind="named"), _kept("newest"), _kept("older")]
    assert _ready(own) is port
    assert port.called == [("history_saved_list", {}), ("history_saved_open", {"saved": "newest"})]
    assert own.said_next() == ("page ended", Kept({"steps": 3, "not_restored": None})) and own.said_next() is None
    # None was kept: one call is refused, the next runs.
    own.worked_in()
    port.shown, port.kept = False, []
    with refused("agent-steps-gone", ViewerUnavailableError):
        _ready(own)
    assert _ready(own) is port and own.said_next() is None
    # An app that gave up on the first call meanwhile: the next one is told.
    own.worked_in()
    port.shown, port.kept = False, []
    given_up = threading.Event()
    page.go.clear()
    with refused("agent-call-given-up", ViewerUnavailableError):
        own.ready(lambda words: given_up.set(), given_up)
    page.go.set()
    with refused("agent-steps-gone", ViewerUnavailableError):
        _ready(own)


def test_a_history_the_page_cannot_read_or_open_is_not_said_to_be_gone(
    opened: tuple[AgentViewer, Page, Viewer], monkeypatch: pytest.MonkeyPatch
) -> None:
    own, page, viewer = opened
    port = _worked_in(opened)
    monkeypatch.setattr(_agent_viewer, "_ASK_AGAIN_SECONDS", 0.0)
    # The browser's storage gives no answer yet: it is asked again, and the call finds the work.
    port.shown, port.refuses = False, {"history_saved_list": 3}
    assert _ready(own) is port and own.said_next() == ("page ended", Kept({"steps": 3, "not_restored": None}))
    assert port.called == [("history_saved_list", {})] * 4 + [("history_saved_open", {"saved": "newest"})]
    # It gives none for too long, the history does not open, or its dataset does not: one call is refused with what the page says.
    monkeypatch.setattr(_agent_viewer, "KEPT_SECONDS", 0.0)
    own.page_opened({"name": "pancreas"}, "Pancreas")
    for tool in ("history_saved_list", "history_saved_open", "dataset_open"):
        own.worked_in()
        port.shown, port.refuses, port.called = False, {tool: None}, []
        with refused("agent-steps-unread", ViewerUnavailableError) as caught:
            _ready(own)
        assert port.refusal in str(caught.value) and port.called[-1][0] == tool, "nothing is asked of a page after what it needs was refused"
        assert _ready(own) is port and own.said_next() is None
    # Nor where the file is opened again, which the next answer says.
    session = LocalAgentSession(own=own, discover=list)
    monkeypatch.setattr(AgentViewer, "_serve", lambda self, path: page.viewer)
    page.viewer = Viewer()
    page.viewer._agent_port.refuses = {"history_saved_list": None}
    own.worked_in()
    own.start_opening("/data/pbmc.h5ad")
    link = _ready(own)
    answer = session.with_files(link, {"content": [], "isError": False})
    assert any(port.refusal in block["text"] for block in answer["content"]) and own.said_next() is None


def test_a_file_the_page_wrote_is_said_with_where_it_is_and_one_that_is_not_there_with_why(
    opened: tuple[AgentViewer, Page, Viewer], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    own, page, _viewer = opened
    link = _worked_in(opened)
    files, results = AgentFiles([]), tmp_path / "results"
    files.choose_results(results)
    session = LocalAgentSession(own=own, files=files, summaries_only=True, discover=list)
    browsers = tmp_path / "browser"
    browsers.mkdir()

    def hand_over(name: str, whole: bool) -> Arrival:
        arrival = Arrival("page", browsers / name, f"{name}.csv")
        arrival.file.write_text(name)
        arrival.whole = whole
        return arrival

    def said() -> tuple[bool, list[str]]:
        answer = session.with_files(link, {"content": [], "isError": False})
        return answer["isError"], [block["text"] for block in answer["content"]]

    arrivals = [hand_over("one", True), hand_over("cut", False), hand_over("two", True)]
    monkeypatch.setattr(page, "arrivals", lambda: arrivals)
    failed, (cut, written) = said()
    assert failed and "cut.csv" in cut and tempfile.gettempdir() in cut, cut
    assert sorted(path.read_text() for path in results.iterdir()) == ["one", "two"]
    assert all(json.dumps(str(path)) in written for path in files.written) and len(files.written) == 2, written
    assert said() == (False, []), "each once"

    # The disk of the results is full: that is said, and the files after it are written.
    def full(out: BinaryIO, parts: Iterable[bytes]) -> None:
        for part in parts:
            out.write(part)
            if part == b"three":
                raise OSError(errno.ENOSPC, os.strerror(errno.ENOSPC))

    monkeypatch.setattr(_saved_file, "_write", full)
    arrivals += [hand_over("three", True), hand_over("four", True)]
    failed, (cut, written) = said()
    assert failed and "three.csv" in cut and str(results) in cut and os.strerror(errno.ENOSPC) in cut, cut
    assert sorted(path.name for path in results.iterdir()) == ["four.csv", "one.csv", "two.csv"] and "four.csv" in written


def _worked_in(opened: tuple[AgentViewer, Page, Viewer]) -> Port:
    """A page with work in it, whose history the browser keeps."""
    own, page, viewer = opened
    page.go.set()
    own.start_opening("/data/pbmc.h5ad")
    assert _ready(own) is viewer._agent_port
    own.worked_in()
    viewer._agent_port.kept = [_kept("newest")]
    return viewer._agent_port


def test_a_page_nobody_asks_anything_of_is_ended_and_the_next_call_finds_it_as_it_was(
    opened: tuple[AgentViewer, Page, Viewer], monkeypatch: pytest.MonkeyPatch
) -> None:
    own, page, _viewer = opened
    port = _worked_in(opened)
    session = LocalAgentSession(own=own, discover=list)
    assert not own._rest() and page.hides == 0, "something was asked of it just now"
    monkeypatch.setattr(_agent_viewer, "REST_SECONDS", 0.0)
    assert own._rest() and page.hides == 1 and not port.page_there()
    # Nothing of it is said: the viewer takes calls.
    status = session.status()
    assert status["connected"] and status["advice"] is None
    assert not own._rest() and page.hides == 1, "once"
    assert _ready(own) is port and page.shows == 2 and port.page_there()
    assert port.called == [("history_saved_list", {}), ("history_saved_open", {"saved": "newest"})] and own.said_next() is None
    # What did not come back is said, and work that is gone is refused, as of any page that ended.
    port.lacks = "a figure"
    assert own._rest() and _ready(own) is port and own.said_next() == ("rested", Kept({"steps": 3, "not_restored": "a figure"}))
    own.worked_in()
    port.refuses = {"history_saved_open": None}
    assert own._rest()
    with refused("agent-steps-unread", ViewerUnavailableError):
        _ready(own)
    # It had kept every step it held, so where none is kept there was none to lose.
    own.worked_in()
    port.refuses, port.kept = {}, []
    assert own._rest() and _ready(own) is port and own.said_next() is None


def test_a_page_stays_where_something_would_be_lost_or_a_call_works(opened: tuple[AgentViewer, Page, Viewer], monkeypatch: pytest.MonkeyPatch) -> None:
    own, page, _viewer = opened
    port = _worked_in(opened)
    monkeypatch.setattr(_agent_viewer, "REST_SECONDS", 0.0)
    page.may = False
    assert not own._rest() and page.hides == 0
    page.may, port.answers = True, False
    port.start_call("c1", "compute_leiden", {}, "Claude", {"id": "c", "client": None, "summariesOnly": False}, lambda kind, data: None)
    assert port.quiet_for() == 0.0 and not own._rest() and page.hides == 0
    port.deliver("agent_result", {"requestId": "c1", "result": {"content": []}})
    assert own._rest() and page.hides == 1


def test_a_call_another_program_sends_while_the_page_rests_waits_for_it(opened: tuple[AgentViewer, Page, Viewer], monkeypatch: pytest.MonkeyPatch) -> None:
    own, page, _viewer = opened
    port = _worked_in(opened)
    monkeypatch.setattr(_agent_viewer, "REST_SECONDS", 0.0)
    assert own._rest() and port.connected()
    page.go.clear()
    heard: queue.Queue[tuple[str, dict[str, Any]]] = queue.Queue()
    connection = {"id": "other", "client": None, "summariesOnly": False}
    port.start_call("c1", "fields_list", {}, "Claude", connection, lambda kind, data: heard.put((kind, data)))
    # The page it was not sent to going at last is no answer to it.
    port.page_gone()
    assert heard.empty()
    page.go.set()
    assert heard.get(timeout=30)[0] == "result" and port.called[-1] == ("fields_list", {}) and page.shows == 2
    # A page that cannot be shown again is said to it, and is tried again by the next.
    monkeypatch.setattr(_agent_viewer, "REST_SECONDS", 0.0)
    assert own._rest()
    page.error = RuntimeError("no browser")
    port.start_call("c2", "fields_list", {}, "Claude", connection, lambda kind, data: heard.put((kind, data)))
    kind, data = heard.get(timeout=30)
    assert kind == "failed" and "no browser" in data["reason"]
    page.error = None
    assert _ready(own) is port


def test_a_page_is_ended_by_itself_once_nothing_was_asked_of_it_for_long_enough(monkeypatch: pytest.MonkeyPatch) -> None:
    viewer = Viewer()
    page = Page(viewer)
    page.go.set()
    monkeypatch.setattr(AgentViewer, "_serve", lambda self, path: viewer)
    monkeypatch.setattr(_agent_viewer, "REST_SECONDS", 0.05)
    monkeypatch.setattr(_agent_viewer, "_REST_LOOK_SECONDS", 0.01)
    hidden = threading.Event()
    hide = page.hide
    monkeypatch.setattr(page, "hide", lambda: (hide(), hidden.set()))
    own = AgentViewer(page=page)  # type: ignore[arg-type]
    try:
        own.start_opening("/data/pbmc.h5ad")
        assert hidden.wait(30)
    finally:
        own.close()


def test_the_page_is_opened_with_nothing_in_it_and_what_it_opened_itself_comes_back(
    opened: tuple[AgentViewer, Page, Viewer], monkeypatch: pytest.MonkeyPatch
) -> None:
    own, page, viewer = opened
    port = viewer._agent_port
    page.go.set()
    session = LocalAgentSession(own=own, discover=list)
    assert session.start_page("fields_list") is None and own.opening is None, "what needs a dataset opens no page"
    opening = session.start_page("datasets_list")
    assert opening is not None and _ready(own) is port and opening.failure is None
    assert session.start_page("dataset_open") is None, "one page"
    assert own.empty and session.link() is port and session.status()["advice"] == NOTHING_OPEN
    with refused("agent-viewer-none", ViewerUnavailableError):
        own.show_in_window()
    # Nothing is in it, so nothing is lost with it.
    own.worked_in()
    port.shown = False
    assert _ready(own) is port and port.called == [] and own.said_next() is None
    # A dataset it opened: not the one served, so a page shown again opens it again, then goes on with its history.
    sample = {"name": "pancreas"}
    refusal = {"content": [{"type": "text", "text": "There is no such dataset."}], "isError": True}
    session.page_answered(port, "dataset_open", sample, refusal)
    assert own.empty
    said = {"name": "Pancreas (scVelo)", "already_open": False}
    session.page_answered(port, "dataset_open", sample, {"content": [{"type": "text", "text": f"<cellucid-data>{json.dumps(said)}</cellucid-data>"}]})
    assert not own.empty and session.status()["viewer"]["dataset"] == {"name": "Pancreas (scVelo)"} and session.status()["advice"] is None
    own.worked_in()
    port.shown, port.kept = False, [_kept("the work")]
    assert _ready(own) is port
    assert port.called == [("dataset_open", sample), ("history_saved_list", {}), ("history_saved_open", {"saved": "the work"})]
    # A file opened after it is what is served.
    own.start_opening("/data/pbmc.h5ad")
    assert _ready(own) is port and own.page_dataset is None and not own.empty
    # In the person's window too, before the session; and in one opened again after they closed it.
    own.page_opened(sample, "Pancreas (scVelo)")
    monkeypatch.setattr(_agent_viewer, "has_screen", lambda: True)
    monkeypatch.setattr("webbrowser.open", lambda address: setattr(port, "shown", True) or True)
    for _ in range(2):
        port.called = []
        own.show_in_window()
        assert port.shown and port.called[0] == ("dataset_open", sample) and viewer.loaded == ["taken.cellucid-session"]
        port.shown = False


def test_an_agent_opens_its_own_page_and_not_what_the_person_has_open_elsewhere(
    opened: tuple[AgentViewer, Page, Viewer], monkeypatch: pytest.MonkeyPatch
) -> None:
    own, page, viewer = opened
    page.go.set()

    class Elsewhere:
        """The link to a viewer the person opened in a notebook."""

        stopped = None

        def __init__(self, record: dict[str, Any], connection: str) -> None:
            pass

        def connected(self) -> bool:
            return True

    record = {"viewer": "notebook", "dataset": None, "runtime": "jupyter", "url": None}
    monkeypatch.setattr("cellucid._mcp_core.RemoteViewerLink", Elsewhere)
    monkeypatch.setattr("cellucid._mcp_core.describe_record", lambda chosen: {"connected": True})
    session = LocalAgentSession(own=own, discover=lambda: [record])
    assert session.start_page("datasets_list") is None, "the person's viewer lists them"
    elsewhere = session.link()
    assert isinstance(elsewhere, Elsewhere)
    assert session.start_page("dataset_open") is not None and _ready(own) is viewer._agent_port
    assert session.link("dataset_open") is viewer._agent_port
    assert session.link("fields_list") is elsewhere, "until something is open in the agent's page"
    own.page_opened({"name": "pancreas"}, "Pancreas")
    assert session.link("fields_list") is viewer._agent_port
    # In windows, the one the person has open is worked in; and the one named with --viewer always is.
    assert LocalAgentSession(own=AgentViewer(), discover=lambda: [record]).start_page("dataset_open") is None
    chosen = AgentViewer(page=page)  # type: ignore[arg-type]
    session = LocalAgentSession(own=chosen, choice="notebook", discover=lambda: [record])
    assert session.start_page("dataset_open") is None
    # What cellucid_open names is opened here, a sample as a file is.
    assert session.start_page("cellucid_open") is not None and _ready(chosen) is viewer._agent_port


def test_a_file_opened_again_goes_on_with_its_history(opened: tuple[AgentViewer, Page, Viewer], monkeypatch: pytest.MonkeyPatch) -> None:
    own, page, _ = opened
    page.go.set()
    monkeypatch.setattr(AgentViewer, "_serve", lambda self, path: page.viewer)

    def open_(name: str, kept: list[dict[str, Any]], session: Path | None = None) -> Viewer:
        page.viewer = Viewer()
        page.viewer._agent_port.kept = kept
        own.start_opening(name, session)
        _ready(own)
        return page.viewer

    open_("/data/a.h5ad", [_kept("before this server")])
    assert own.said_next() is None, "opened the first time, as its file has it"
    own.worked_in()
    open_("/data/b.h5ad", [])
    assert own.said_next() is None
    again = open_("/data/a.h5ad", [_kept("the work")])
    assert again._agent_port.called[-1] == ("history_saved_open", {"saved": "the work"})
    said = own.said_next()
    assert said is not None and said[0] == "opened again"
    # Open already, so at another address: the browser keeps no history for it there, and the agent is told.
    open_("/data/a.h5ad", [])
    assert own.said_next() == ("opened anew", Kept())
    open_("/data/a.h5ad", [_kept("the work")], Path("/data/work.cellucid-session"))
    assert own.said_next() is None and page.viewer.loaded == ["work.cellucid-session"], "the session named is what it goes on from"


def test_the_port_given_is_for_the_first_file_and_the_next_free_one_beside_it(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    import anndata as ad
    import numpy as np

    # No page is shown here, so none is fetched for it.
    monkeypatch.setattr("cellucid.web_cache.ensure_web_ui_cached", lambda **asked: SimpleNamespace(unreachable=None, unkept=None))

    for name in ("a", "b"):
        ad.AnnData(X=np.ones((4, 2), dtype=np.float32), obsm={"X_umap": np.zeros((4, 2), dtype=np.float32)}).write_h5ad(tmp_path / f"{name}.h5ad")
    with socket.socket() as taken:
        taken.bind(("127.0.0.1", 0))
        port = taken.getsockname()[1]
    own = AgentViewer(open_browser=False, port=port)
    ports = []
    try:
        for name in ("a", "b", "a"):
            opening = own.start_opening(tmp_path / f"{name}.h5ad")
            own.wait_for(opening, lambda words: None, threading.Event())
            assert opening.failure is None, opening.failure
            assert own._viewer is not None
            ports.append(own._viewer.port)
    finally:
        own.close()
    assert ports[0] == port and ports[1] > port and ports[2] == port, "opened again, a file is at its address again"


def test_the_work_goes_on_in_a_window_with_its_history_or_stays_where_it_was(
    opened: tuple[AgentViewer, Page, Viewer], monkeypatch: pytest.MonkeyPatch
) -> None:
    own, page, viewer = opened
    with refused("agent-viewer-none", ViewerUnavailableError):
        own.show_in_window()
    page.go.set()
    own.start_opening("/data/pbmc.h5ad")
    _ready(own)
    screen = False
    monkeypatch.setattr(_agent_viewer, "has_screen", lambda: screen)
    with refused("agent-window-none", ViewerUnavailableError):
        own.show_in_window()
    assert page.shows == 1 and viewer._agent_port.shown and viewer.loaded == [], "nothing was touched"
    # A window that never shows the viewer: the unseen page comes back with the work.
    screen = True
    monkeypatch.setattr(_agent_viewer, "WINDOW_SECONDS", 0.0)
    monkeypatch.setattr("webbrowser.open", lambda address: True)
    with refused("agent-window-none", ViewerUnavailableError):
        own.show_in_window()
    assert page.shows == 2 and viewer._agent_port.shown and viewer.loaded == ["taken.cellucid-session"] and own.unseen

    def window(address: str) -> bool:
        viewer._agent_port.shown = True
        return True

    monkeypatch.setattr("webbrowser.open", window)
    own.show_in_window()
    assert not own.unseen and page.closed and page.shows == 2 and len(viewer.loaded) == 2
    # Closed by the person: opened again when asked for.
    viewer._agent_port.shown = False
    own.show_in_window()
    assert viewer._agent_port.shown and len(viewer.loaded) == 2, "their window has the work already"
