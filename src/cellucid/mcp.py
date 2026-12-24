"""
``cellucid mcp``: a local MCP server that lets an AI app on this computer
-- Claude Code, Claude Desktop, Codex and others -- work in a Cellucid viewer.

It speaks MCP over stdio (:mod:`cellucid._mcp_wire`) and drives a viewer the
cellucid Python or R package serves on this computer, with no relay and no
deployed site in between:

- ``cellucid mcp --open data.h5ad`` serves the file and opens its viewer in
  the browser itself, and stops it when the app ends the server; with
  ``--headless`` no window opens: the server holds the page itself, in an
  unseen browser (:mod:`cellucid._hidden_page`), or, where this computer has
  none that can do that, a window of the person's own (:func:`_page_for`);
- the agent opens a file the person names (``cellucid_open``) and puts figures,
  tables, the session and the methods text into a folder of theirs
  (``cellucid_results``), within the folders they allowed
  (:mod:`cellucid._agent_files`), and goes on in a window when they want to
  see it (``cellucid_show``);
- ``cellucid mcp`` drives a viewer opened elsewhere -- in a notebook
  (``cellucid.show_anndata(adata)``), a script (``cellucid.AnnDataViewer``)
  or R (``cellucid::cellucid_view(obj)``) -- found among those published on
  this computer (:mod:`cellucid._agent_link`); ``--viewer`` names one.

Starting it turns agent access on: it makes the agents folder, the one place
viewers publish to, which no viewer makes.

The tools, their descriptions and the instructions are the web app's (the
web connector's tools, generated into ``mcp_tools.json``); the viewer page
runs each call as the app's agent ("Claude Code (local)") under the
person's permission settings: a change runs or waits for the person's
answer in the viewer's confirm card -- asked in the app too, as an MCP
elicitation, when the app can ask -- or is refused with one sentence. Every
step is in the person's history, and the person can Stop the agent's turn or
undo it whole.
"""

from __future__ import annotations

import logging
import os
import queue
import sys
import threading
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal

from . import __version__
from ._agent_files import AgentFiles, AgentFilesError, folder_worked_in, usual_folders
from ._agent_link import (
    STOPPED,
    AgentsFolderError,
    ViewerLink,
    ViewerUnavailableError,
    turn_on_agent_access,
)
from ._agent_viewer import AgentViewer, Opening, has_screen
from ._console import console_print
from ._contracts import ArgumentError
from ._mcp_core import (
    NOT_ASKED,
    OPENS_DATASET,
    OPENS_FILE,
    QUESTION_GONE,
    LocalAgentSession,
    mcp_tools_document,
)
from ._mcp_wire import GivenUp, Request, Result, Wire, standard_streams

if TYPE_CHECKING:
    from ._hidden_page import HiddenPage

logger = logging.getLogger("cellucid.mcp")


class _ViewerCall:
    """One call sent to the viewer, stopped there whenever the app gives up on
    it -- also while it is still being sent.

    The send runs in a thread of its own: the page may already run the call,
    or ask about it, when the app gives up and before the link that sent it is
    back. Whichever of the two ends second -- the send, or the app giving up --
    sends ``agent_cancel``, so a cancel is never lost to how the two
    interleave (``tests/test_mcp.py`` holds a send until the server has taken
    the cancel).
    """

    def __init__(self, session: LocalAgentSession, request: Request, opening: Opening | None = None) -> None:
        self._session = session
        self._request = request
        #: The dataset the call is about, opened first.
        self._opening = opening
        #: The tool called, and with what.
        self.tool = ""
        self.args: dict[str, Any] = {}
        #: The session file loaded once the dataset it opens is there.
        self.saved: Path | None = None
        self.request_id = session.next_request_id()
        #: What the viewer says of the call, in order, and the app: its answer to the question, or that it gave up.
        self._events: queue.SimpleQueue[tuple[str, dict[str, Any]]] = queue.SimpleQueue()
        self._lock = threading.Lock()
        self._abandoned = threading.Event()
        self._sent = threading.Event()
        self._link: ViewerLink | None = None
        #: The threads that send the call and stop it.
        self._threads: list[threading.Thread] = []
        #: What the person is asked about it, once they are.
        self.question = ""

    def hear(self, kind: str, data: dict[str, Any]) -> None:
        """One event of the call, from any thread."""
        self._events.put((kind, data))

    def next_event(self) -> tuple[str, dict[str, Any]]:
        kind, data = self._events.get()
        logger.debug("call %s: %s", self.request_id, kind)
        return kind, data

    def start(self, tool: str, args: dict[str, Any]) -> None:
        """Send the call; everything it comes to is heard as an event."""
        self.tool, self.args = tool, args
        self._in_thread(self._send)

    @property
    def link(self) -> ViewerLink | None:
        """The viewer the call was sent to, None for one that could not be:
        known once the send is back (the page may ask before)."""
        self._sent.wait()
        return self._link

    def answer(self, action: str | None) -> bool:
        """Give the viewer the person's answer, when it is one: Accept allows, Decline denies."""
        logger.debug("call %s: the app answered %s", self.request_id, action)
        link = self.link
        if action not in {"accept", "decline"} or link is None:
            return False
        link.answer(self.request_id, action == "accept")
        return True

    def abandon(self) -> None:
        """The app gave up on the call: stop it in the viewer once it is sent
        (a change rolled back, a question withdrawn)."""
        with self._lock:
            if self._abandoned.is_set():
                return
            self._abandoned.set()
            sent = self._sent.is_set()
        if sent:
            self._in_thread(self._cancel)

    def finish(self) -> None:
        """Wait until the viewer was told all there is to tell it of the call."""
        for thread in list(self._threads):
            thread.join()

    def _in_thread(self, work: Callable[[], None]) -> None:
        thread = threading.Thread(target=work, name=f"cellucid-mcp-{self.request_id}", daemon=True)
        self._threads.append(thread)
        thread.start()

    def _send(self) -> None:
        """Send the call, once a viewer this server opens can take it; stop it
        at once when the app gave up meanwhile. A call no viewer can take, or
        that is not one a viewer reads (a tool name no list gives), is heard as
        ``"failed"``: one sentence, as a tool error."""
        try:
            if self._opening is not None:
                self._session.wait_opened(self._opening, lambda words: self.hear("waiting", {"message": words}), self._abandoned)
            self._link = self._session.start_call(self.request_id, self.tool, self.args, self.hear, self._abandoned)
        except (ViewerUnavailableError, TypeError, ValueError) as error:
            self.hear("failed", {"reason": str(error)})
        except Exception as error:
            logger.exception("call %s could not be sent", self.request_id)
            self.hear("failed", {"reason": f"Cellucid could not send this call: {error}"})
        with self._lock:
            self._sent.set()
            abandoned = self._abandoned.is_set()
        self._request.on_its_way()
        if abandoned:
            self._cancel()

    def _cancel(self) -> None:
        if self._link is None:
            return
        try:
            self._link.cancel(self.request_id)
        except Exception as error:  # the viewer went meanwhile: nothing runs there to stop
            logger.debug("call %s: not stopped in the viewer: %s", self.request_id, error)


class _Tools:
    """What one agent app is answered: the list of tools, and each call, run in
    the viewer or by this server. ``tools`` is ``run_mcp``'s."""

    def __init__(self, session: LocalAgentSession, tools: str | None = None) -> None:
        self._session = session
        self._tools = tools
        document = mcp_tools_document()
        self._protocol = document["protocol"]
        self._own = {tool["name"] for tool in document["localTools"]}
        self._find, self._call_by_name = (tool["name"] for tool in document["findTools"])
        self._guide, self._status = document["guideTool"]["name"], document["statusTool"]["name"]
        #: What an app of the per-request protocol was handed a question about, each
        #: by the state the app sends back with the person's answer: a call that
        #: waits in the viewer, or a tool and the paths it named.
        self._handed: dict[str, _ViewerCall | tuple[str, list[Path]]] = {}

    def close(self) -> None:
        """The app went: the calls that still wait for its answer are stopped in the viewer."""
        waiting = [about for about in self._handed.values() if isinstance(about, _ViewerCall)]
        for call in waiting:
            call.abandon()
        for call in waiting:
            call.finish()

    def list_tools(self, request: Request) -> Result:
        """The tools, the same as long as the server runs: the person's
        settings are told after tool results, not in the list, for a changed
        list makes the app rewrite its cached prompt."""
        every = self._protocol["meta"]["searchesTools"] in request.meta if self._tools is None else self._tools == "all"
        kept = {"ttlMs": self._protocol["keptMs"], "cacheScope": "private"} if request.per_request else {}
        return {"tools": self._session.tools(every=every), **kept}

    def call_tool(self, request: Request) -> Result:
        name, args = request.params.get("name"), request.params.get("arguments")
        if not isinstance(name, str):
            raise request.invalid("noTool")
        if args is not None and not isinstance(args, dict):
            raise request.invalid("argumentsNotObject")
        state = request.params.get("requestState")
        if state is not None:
            about = self._handed.pop(state, None) if isinstance(state, str) else None
            if about is None:
                return self._session.error_result(QUESTION_GONE)
            answers = request.params.get("inputResponses")
            answer = answers.get(self._protocol["question"]["name"]) if isinstance(answers, dict) else None
            action = answer.get("action") if isinstance(answer, dict) else None
            if isinstance(about, _ViewerCall):
                if not about.answer(action) and not self._session.seen(about.link):
                    return self._unasked(about)
                return self._outcome(request, about)
            if action != "accept":
                return self._session.not_allowed(about[1])
            self._session.allow(*about)
        return self._run(request, name, dict(args or {}))

    def _run(self, request: Request, name: str, args: dict[str, Any]) -> Result:
        session = self._session
        try:
            if name == self._call_by_name:
                name, args = session.called(args)
            if name == self._find:
                return session.find_result(args)
            if name == self._guide:
                return session.guide_result()
            if name == self._status:
                return session.status_result()
            request.in_turn()
            if name in self._own:
                given = session.local_arguments(name, args)
                if name == OPENS_FILE:
                    file, no_file = session.files.file_or_name(given["path"])
                    if file is None:
                        return self._open_by_name(request, given["path"], given.get("session"), no_file)
                    given |= {"path": str(file)}
                return self._answer_here(request, name, given)
        except (ViewerUnavailableError, OSError, RuntimeError, ValueError) as error:
            return session.error_result(str(error))
        try:
            paths = session.datasets_named(name, args)
        except AgentFilesError as error:
            return session.error_result(str(error))
        if paths:
            not_yet = self._allowed(request, name, lambda: [outside for path in paths.values() for outside in session.files.outside(path)])
            if not_yet is not None:
                return not_yet
            if name == OPENS_DATASET:
                # The file is opened as cellucid_open opens it, and then with the cells asked for.
                cells = {key: value for key, value in args.items() if key not in {*paths, "kind"}}
                return self._open_here(request, next(iter(paths.values())), then=("cells_open", {"mode": "subsample", **cells}) if cells else None)
            args |= {argument: session.files.name_of(path) for argument, path in paths.items()}
        call = _ViewerCall(session, request, session.start_page(name))
        call.start(name, args)
        return self._outcome(request, call)

    def _allowed(self, request: Request, tool: str, outside: Callable[[], list[Path]]) -> Result | None:
        """None once the person allows every path ``outside`` finds; else the
        call's answer: that they did not, or the question for the app to ask."""
        # A folder just allowed may hold links that lead out of it, asked next.
        while paths := outside():
            question = self._session.allow_question(tool, paths)
            if not request.asks:
                return self._session.not_allowed(paths)
            if request.per_request:
                return self._hand_over((tool, paths), question)
            heard: queue.SimpleQueue[tuple[bool, str | None]] = queue.SimpleQueue()
            withdraw = request.ask(question, lambda action, heard=heard: heard.put((True, action)))  # type: ignore[misc]
            request.when_given_up(lambda heard=heard: heard.put((False, None)))  # type: ignore[misc]
            answered, action = heard.get()
            if not answered:
                withdraw()
                raise GivenUp
            if action != "accept":
                return self._session.not_allowed(paths)
            self._session.allow(tool, paths)
        return None

    def _open_here(self, request: Request, path: Path, saved: Path | None = None, *, then: tuple[str, dict[str, Any]] | None = None) -> Result:
        """Open a file and answer as the page's own summary of what is open does,
        once every cell asked for is (a large dataset is on screen before,
        with the rest of its cells still being read); or as ``then`` does."""
        call = _ViewerCall(self._session, request, self._session.start_opening(path, saved))
        call.start(*(then or ("dataset_summary", {"when_open": True})))
        return self._outcome(request, call)

    def _open_by_name(self, request: Request, name: str, saved: str | None, no_file: str | None) -> Result:
        """Open a sample or a link, in the page as the page's own tool opens it,
        and go on from a session file in it. ``no_file`` says that no file is
        called so, for an agent that reads the page has none either."""
        session = self._session
        file: Path | None = None
        if saved is not None:
            paths = session.paths_meant(OPENS_FILE, {"session": saved})
            not_yet = self._allowed(request, OPENS_FILE, lambda: session.paths_to_allow(OPENS_FILE, paths))
            if not_yet is not None:
                return not_yet
            file = session.files.existing(str(paths["session"]))
        call = _ViewerCall(session, request, session.start_page(OPENS_FILE))
        call.saved = file
        call.start(OPENS_DATASET, {"name": name})
        answer = self._outcome(request, call)
        if no_file is not None and answer.get("isError"):
            answer["content"] = [*answer["content"], *session.error_result(no_file)["content"]]
        return answer

    def _answer_here(self, request: Request, tool: str, args: dict[str, str]) -> Result:
        """A tool of the server's own, once the person allowed what it names."""
        paths = self._session.paths_meant(tool, args)
        not_yet = self._allowed(request, tool, lambda: self._session.paths_to_allow(tool, paths))
        if not_yet is not None:
            return not_yet
        if tool == "cellucid_results":
            return self._session.results_result(paths.get("folder"))
        if tool == "cellucid_show":
            return self._session.show_result()
        return self._open_here(request, paths["path"], paths.get("session"))

    def _hand_over(self, about: _ViewerCall | tuple[str, list[Path]], question: str) -> Result:
        """The question as the call's answer, for the app to ask and send the call again."""
        state = os.urandom(16).hex()
        self._handed[state] = about
        asked = self._protocol["question"]
        params = {"mode": "form", "message": question, "requestedSchema": asked["schema"]}
        return {
            "resultType": "input_required",
            "inputRequests": {asked["name"]: {"method": self._protocol["methods"]["ask"], "params": params}},
            "requestState": state,
        }

    def _unasked(self, call: _ViewerCall) -> Result:
        """The person must be asked and nobody can be: the call is stopped, and the agent told so."""
        call.abandon()
        return self._session.error_result(NOT_ASKED.format(question=call.question))

    def _outcome(self, request: Request, call: _ViewerCall) -> Result:
        """What the viewer answers the call, the person asked meanwhile when
        they must be: in the app where it can ask, and by the card of a viewer
        they see."""
        session = self._session

        def given_up() -> None:
            call.abandon()
            call.hear("given up", {})

        request.when_given_up(given_up)
        withdraw: Callable[[], None] | None = None
        seen = True
        try:
            while True:
                kind, data = call.next_event()
                if kind in {"waiting", "asking"}:
                    request.progress(data["message"])
                if kind == "asking":
                    call.question = data["message"]
                    seen = session.seen(call.link)
                    # Where a person sees the viewer, its card asks them too.
                    question = self._protocol["question"]["alsoInViewer"].format(question=call.question) if seen else call.question
                    if not request.asks:
                        if not seen:
                            return self._unasked(call)
                    elif request.per_request:
                        return self._hand_over(call, question)
                    elif withdraw is None:
                        withdraw = request.ask(question, lambda action: call.hear("answered in the app", {"action": action}))
                elif kind == "answered in the app":
                    withdraw = None
                    if not call.answer(data["action"]) and not seen:
                        return self._unasked(call)
                elif kind == "answered":
                    if withdraw is not None:
                        withdraw()
                        withdraw = None
                elif kind == "result":
                    session.page_answered(call.link, call.tool, call.args, data["result"])
                    if call.saved is not None and not data["result"].get("isError"):
                        session.go_on_from(call.saved)
                    return session.with_files(call.link, dict(data["result"]))
                elif kind == "failed":
                    # The page refused it, or went before it answered: the sentence says which.
                    return session.error_result(str(data["reason"]))
                elif kind == "stopped":
                    return session.error_result(STOPPED.format(reason=data["reason"]))
                elif kind == "given up":
                    call.finish()
                    raise GivenUp
        finally:
            if withdraw is not None:
                withdraw()


def _page_for(open_browser: bool) -> HiddenPage | None:
    """The unseen page of ``--headless``, or None for a window. A computer with
    a screen and only a browser that cannot work unseen (Safari, Firefox)
    shows the viewer in that one: whoever set Cellucid up in an app installs
    nothing more. Its modules are read here: a server with a window needs none."""
    from ._hidden_browser import HiddenBrowserError, find_browser
    from ._hidden_page import HiddenPage

    try:
        find_browser()
    except HiddenBrowserError as error:
        console_print(f"cellucid mcp: {error}", file=sys.stderr)
        if open_browser and has_screen():
            console_print("cellucid mcp: the viewer opens in your browser instead.", file=sys.stderr)
            return None
    return HiddenPage()


def run_mcp(
    open: str | Path | None = None,  # noqa: A002 - the command's own word
    *,
    viewer: str | None = None,
    port: int | None = None,
    headless: bool = False,
    folders: Sequence[str | Path] | None = None,
    summaries_only: bool = False,
    tools: Literal["all", "short"] | None = None,
    open_browser: bool = True,
    web_source_url: str | None = None,
    web_cache_dir: str | Path | None = None,
) -> None:
    """Run ``cellucid mcp`` on this process's stdin and stdout until the app
    closes them.

    Its start turns agent access on: it makes the agents folder (readable by
    this user only), into which every viewer with a channel publishes itself
    from then on. Before it has run on this computer, no viewer writes
    anything for agents; deleting the folder turns agent access off.

    Args:
        open: A file or folder to serve and open in a viewer of this process
            (any format Cellucid reads); its page opens in the browser, and
            the viewer stops when the server ends. None drives a viewer
            opened elsewhere on this computer.
        viewer: Which published viewer to drive (its viewer id, dataset id or
            dataset name); None takes the most recently opened one whose page
            is open. Ignored with ``open``.
        port: The port of the viewer ``open`` starts (None: 8765, or the next
            free one).
        headless: Open no window: this process shows the viewer's page in an
            unseen Chrome, Edge or Chromium of this computer, which needs no
            screen and no GPU and ends with it. A computer with a screen and
            none of them shows it in the person's browser.
        folders: The folders the agent may open datasets from and put results
            into; the first takes the results, in ``cellucid-results``. None is
            the folder the agent app works in, or none when that is the home
            folder. A file is found in them by its name alone; of several of
            that name the person is asked. Without this argument a name is
            looked for in their downloads, documents and desktop too. What is
            elsewhere than in the folders is asked of the person in the app, or
            refused where it cannot ask.
        summaries_only: Agents see names and summaries only of every dataset
            this server works on, unseen or in a window, opened by it or
            elsewhere on this computer: no values of single cells, and no
            pictures that draw them. The viewer's own switch is turned on
            before the first call on a dataset runs; in a window the person
            can turn it off there. The files a call writes for the person
            (an export of a field, a saved AnnData) still hold every value.
        tools: Which tools the app is told of: ``"all"``, or ``"short"``, the
            everyday ones and two that find and call the rest. None is every
            tool for an app that says it searches them (Claude Code), and the
            short list for any other, whose model would read them all with
            every message.
        open_browser: Whether ``open`` opens the viewer's page in the browser
            (False: its address is printed on stderr). With ``headless``: whether
            a computer without a browser for it shows the page in the person's.
        web_source_url: Where the viewer's page is loaded from (default:
            https://www.cellucid.com).
        web_cache_dir: Where the viewer keeps its copy of the page.
    """
    if tools not in {None, "all", "short"}:
        raise ArgumentError("argument-tools", f"tools is 'all', 'short' or None, not {tools!r}.")
    if open is not None and viewer is not None:
        raise ArgumentError("argument-open-or-viewer", "Give --open or --viewer, not both: --open drives the viewer it opens.")
    # Starting the server is how the person turns agent access on: it makes
    # the agents folder, and viewers publish into it from then on. A folder it
    # cannot make or that is refused is said here, and cellucid_status tells
    # the agent why.
    try:
        turn_on_agent_access()
    except (OSError, AgentsFolderError) as error:
        console_print(f"cellucid mcp: {error}", file=sys.stderr)
    if folders is None:
        here = folder_worked_in()
        files = AgentFiles([] if here is None else [here], usual=usual_folders)
    else:
        files = AgentFiles(folders)
    if open is not None:
        dataset = Path(open).expanduser().resolve()
        results = files.results_beside(dataset)
        files.allow(dataset)
        if results is not None:
            files.allow_results(results)
    own = AgentViewer(
        files=files,
        page=_page_for(open_browser) if headless else None,
        open_browser=open_browser,
        port=port,
        **{} if web_source_url is None else {"web_source_url": web_source_url},
        **{} if web_cache_dir is None else {"web_cache_dir": str(web_cache_dir)},
    )
    session = LocalAgentSession(own=own, choice=viewer, files=files, summaries_only=summaries_only)
    answers = _Tools(session, tools)
    document = mcp_tools_document()
    wire = Wire(
        document["protocol"],
        version=__version__,
        instructions=session.instructions,
        adopt=session.adopt_client,
        list_tools=answers.list_tools,
        call_tool=answers.call_tool,
    )

    def look() -> None:
        """Say in the app's log what is missing, while no viewer is open."""
        advice = None if session.link() is not None else session.status()["advice"]
        if advice is not None:
            console_print(f"cellucid mcp: {advice} The server waits; its tools work once one is open.", file=sys.stderr)

    try:
        # Everything after this that prints does so past the app's pipe, the viewer's start too.
        with standard_streams() as (read, write):
            if open is not None:
                own.start_opening(open)
            else:
                threading.Thread(target=look, name="cellucid-mcp-look", daemon=True).start()
            wire.serve(read, write)
    finally:
        answers.close()
        session.close()
        own.close()
