"""The notebook widget (``cellucid.jupyter._widget``) against a mock comm.

The widget's front end is played by this test: it sends the widget the
messages ``static/widget.js`` relays from the page (``attach``, ``fetch``,
``open``, ``text``, ``binary`` in pieces, ``close``, ``detach``) and reads what
the widget sends back. Everything the kernel does with them is real: the
dataset's documents and bytes come from
:meth:`cellucid.anndata_server.AnnDataServer.answer_request`, and the frames
go through :func:`cellucid._viewer_channel.serve_viewer_channel`, the channel
a browser-tab viewer's WebSocket runs.

Events are built from the shared protocol fixture's examples, so this file
follows the protocol as it is.
"""

from __future__ import annotations

import json
import struct
import sys
import threading
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from _mcp_client import PATIENCE, NothingCame, until
from _refusals import refused
from _web_root import assert_shared_file

from cellucid._contracts import ViewerError
from cellucid._viewer_channel import PROTOCOL_SCHEMA
from cellucid.jupyter import Widget, _notices
from cellucid.jupyter._widget import _ANSWER_MESSAGE_BYTES, show_widget
from cellucid.prepare_data._priority import ORIGINAL_POSITION_COLUMN, CellPriority, prefix_levels

PROTOCOL = json.loads((Path(__file__).parent / "fixtures" / "viewer_protocol.json").read_text(encoding="utf-8"))


def _example_event(kind: str) -> dict[str, Any]:
    return next(event for event in PROTOCOL["examples"]["events"] if event["type"] == kind)


def _binary_frame(header: dict[str, Any], body: bytes) -> bytes:
    encoded = json.dumps(header, separators=(",", ":")).encode()
    return struct.pack("<I", len(encoded)) + encoded + body


def _bundle() -> bytes:
    """A session file of format 5: the shared golden history."""
    return (Path(__file__).parent / "fixtures" / "history_golden" / "history_golden.cellucid-session").read_bytes()


class FrontEnd:
    """The widget's front end: one output (``view``) of the widget."""

    def __init__(self, widget: Widget, view: str = "out-1") -> None:
        self.widget = widget
        self.view = view
        self.sent: list[tuple[dict[str, Any], list[bytes]]] = []
        self._lock = threading.Lock()

    def receive(self, content: dict[str, Any], buffers: list[bytes] | None = None) -> None:
        with self._lock:
            self.sent.append((content, [bytes(buffer) for buffer in buffers or []]))

    def post(self, content: dict[str, Any], buffers: list[bytes] | None = None) -> None:
        self.widget._on_page_message(self.widget, {**content, "v": self.view}, [memoryview(b) for b in buffers or []])

    def messages(self, kind: str | None = None) -> list[tuple[dict[str, Any], list[bytes]]]:
        with self._lock:
            return [
                (content, buffers)
                for content, buffers in self.sent
                if content["v"] == self.view and (kind is None or content["t"] == kind)
            ]

    def wait_for(self, predicate):
        """The first message ``predicate`` takes, once the widget has sent it."""
        def found():
            return next(((content, buffers) for content, buffers in self.messages() if predicate(content)), None)

        try:
            return until(found, "the widget's message")
        except NothingCame as nothing:
            raise AssertionError(f"{nothing}; it sent {[content for content, _ in self.messages()]}") from None

    def fetch(self, *requests: dict[str, Any]) -> list[tuple[dict[str, Any], bytes]]:
        """The answers to ``requests``, in the order asked: each is answered
        on a thread of its own, and sent as it is ready."""
        before = len(self.messages("answers"))
        self.post({"t": "fetch", "requests": list(requests)})
        ids = [request["id"] for request in requests]

        def answered():
            answers = {
                answer["id"]: (answer, buffers[answer["buffer"]] if answer["buffer"] >= 0 else b"")
                for content, buffers in self.messages("answers")[before:]
                for answer in content["answers"]
            }
            return [answers[i] for i in ids] if answers.keys() >= set(ids) else None

        return until(answered, f"the answers to {ids}")

    def connect(self, socket_id: int = 0) -> None:
        widget = self.widget
        self.post({"t": "open", "s": socket_id})
        self.post(
            {
                "t": "text",
                "s": socket_id,
                "text": json.dumps(
                    {"type": "hello", "viewerId": widget._viewer_id, "viewerToken": widget._viewer_token, "schema": PROTOCOL_SCHEMA}
                ),
            }
        )
        self.wait_for(lambda content: content["t"] == "text" and json.loads(content["text"]) == {"type": "welcome"})


@pytest.fixture
def widget(tmp_path: Path):
    adata = ad.AnnData(
        X=np.arange(12, dtype=np.float32).reshape(4, 3),
        obs=pd.DataFrame({"cell_type": pd.Categorical(["a", "b", "a", "b"])}, index=list("wxyz")),
        var=pd.DataFrame(index=["g1", "g2", "g3"]),
        obsm={"X_umap": np.arange(8, dtype=np.float32).reshape(4, 2)},
    )
    # In priority order (prepare()'s layout), so the file is served as it is
    # and its bytes are what the page reads.
    priority = CellPriority.of(adata.n_obs, 0)
    assert priority is not None
    adata = adata[priority.order].copy()
    adata.obs[ORIGINAL_POSITION_COLUMN] = priority.original.astype(np.uint32)
    adata.uns["cellucid"] = {"priority": priority.record(prefix_levels(4))}
    path = tmp_path / "demo.h5ad"
    adata.write_h5ad(path)
    made = Widget(path, dataset_name="Demo", dataset_id="demo", height=480)
    try:
        yield made
    finally:
        made.stop()
        made.close()


@pytest.fixture
def front(widget: Widget):
    front_end = FrontEnd(widget)
    widget.send = front_end.receive  # type: ignore[method-assign]
    return front_end


def test_the_credentials_go_only_to_the_output_that_asked_and_never_into_the_widget_state(widget, front):
    assert widget.height == 480
    assert widget.web_source_url == "https://app.cellucid.com"
    state = json.dumps({key: str(value) for key, value in widget.get_state().items()})
    assert widget._viewer_token not in state
    front.post({"t": "attach"})
    (content, buffers), = front.messages("credentials")
    assert content == {
        "t": "credentials",
        "v": "out-1",
        "viewerId": widget._viewer_id,
        "viewerToken": widget._viewer_token,
    }
    assert buffers == []


def test_the_page_reads_the_documents_and_the_store_by_range(widget, front, tmp_path):
    answers = front.fetch(
        {"id": 1, "method": "GET", "path": "_cellucid/health", "range": None},
        {"id": 2, "method": "GET", "path": "_cellucid/info", "range": None},
        {"id": 3, "method": "GET", "path": "_cellucid/datasets", "range": None},
        {"id": 4, "method": "GET", "path": "_cellucid/protocol", "range": None},
    )
    assert [answer["status"] for answer, _ in answers] == [200, 200, 200, 200]
    health, info, datasets, protocol = (json.loads(body) for _, body in answers)
    assert health["status"] == "ok" and health["n_cells"] == 4 and health["n_genes"] == 3
    assert info["runtime"] == "jupyter" and info["host"] is None and info["port"] is None
    assert protocol == PROTOCOL["protocolDocument"]
    file = datasets["datasets"][0]["anndata"]["file"]
    assert datasets["datasets"][0]["id"] == "demo" and file["kind"] == "h5ad"

    stored = (tmp_path / "demo.h5ad").read_bytes()
    assert file["size"] == len(stored)
    (ranged, body), (whole, whole_body), (head, head_body), (suffix, suffix_body) = front.fetch(
        {"id": 5, "method": "GET", "path": file["url"], "range": "bytes=8-23"},
        {"id": 6, "method": "GET", "path": file["url"], "range": None},
        {"id": 7, "method": "HEAD", "path": file["url"], "range": None},
        {"id": 8, "method": "GET", "path": file["url"], "range": "bytes=-4"},
    )
    assert ranged["status"] == 206 and body == stored[8:24]
    assert ranged["headers"]["Content-Range"] == f"bytes 8-23/{len(stored)}"
    assert ranged["headers"]["ETag"] == whole["headers"]["ETag"]
    # The list states the version the file's bytes are answered with.
    assert file["etag"] == whole["headers"]["ETag"]
    assert whole["status"] == 200 and whole_body == stored
    assert head["status"] == 200 and head_body == b"" and head["headers"]["Content-Length"] == str(len(stored))
    assert suffix["status"] == 206 and suffix_body == stored[-4:]

    (missing, _), (refused, _), (outside, _) = front.fetch(
        {"id": 9, "method": "GET", "path": "_cellucid/anndata/other.h5ad", "range": None},
        {"id": 10, "method": "POST", "path": "_cellucid/health", "range": None},
        {"id": 11, "method": "GET", "path": file["url"], "range": f"bytes={len(stored)}-"},
    )
    assert missing["status"] == 404
    assert refused["status"] == 405
    assert outside["status"] == 416 and outside["headers"]["Content-Range"] == f"bytes */{len(stored)}"


def test_answers_that_arrive_together_share_messages_of_bounded_size(widget, front, monkeypatch):
    import cellucid.jupyter._widget as module

    monkeypatch.setattr(module, "_ANSWER_MESSAGE_BYTES", 64)
    url = "_cellucid/anndata/demo.h5ad"
    before = len(front.messages("answers"))
    front.fetch(*({"id": index, "method": "GET", "path": url, "range": f"bytes=0-{39 + index}"} for index in range(4)))
    messages = front.messages("answers")[before:]
    # 40, 41, 42, 43 bytes with 64 bytes to a message: one body per message
    # (each answered on its own thread, in whatever order they are ready).
    assert [len(content["answers"]) for content, _ in messages] == [1, 1, 1, 1]
    assert sorted(len(buffers[0]) for _, buffers in messages) == [40, 41, 42, 43]
    assert _ANSWER_MESSAGE_BYTES == 8 * 1024 * 1024


def test_a_slow_request_holds_back_no_other_and_frees_the_kernel_at_once(widget, front):
    """A chunk made while its matrix is laid out takes seconds on a large
    dataset (measured: 26_decisions_served_store_and_widgets.md), and a
    kernel answering in turn would make every request after it wait: each is
    answered on a thread of its own, as the HTTP server answers them."""
    release = threading.Event()
    server = widget._server
    answer_request = server.answer_request

    answered_on = []

    def slow_first(method, path, range_header):
        if path == "_cellucid/info":
            answered_on.append(threading.get_ident())
            assert release.wait(PATIENCE)
        return answer_request(method, path, range_header)

    server.answer_request = slow_first
    try:
        front.post({"t": "fetch", "requests": [
            {"id": 1, "method": "GET", "path": "_cellucid/info", "range": None},
            {"id": 2, "method": "GET", "path": "_cellucid/health", "range": None},
        ]})
        content, _ = front.wait_for(lambda c: c["t"] == "answers" and any(a["id"] == 2 for a in c["answers"]))
        assert all(answer["id"] != 1 for answer in content["answers"]), "the slow one is still being made"
        # The kernel's thread, which handed the requests over, makes no answer itself.
        assert answered_on and threading.get_ident() not in answered_on
        release.set()
        front.wait_for(lambda c: c["t"] == "answers" and any(a["id"] == 1 and a["status"] == 200 for a in c["answers"]))
    finally:
        release.set()
        server.answer_request = answer_request


def test_answers_ready_together_share_a_message(widget, front):
    """Answers keep under Jupyter Server's message limit (1,000 a second over
    3 s, which it enforces by dropping messages): those ready together go in
    one message."""
    import cellucid.jupyter._widget as module

    assert module._ANSWER_MESSAGE_INTERVAL == 2 / 1000
    outbox, on_its_way, received = widget._answers._outbox, [], threading.Event()

    def the_first_is_held(content, buffers=None):
        on_its_way.append(content["answers"])
        assert received.wait(PATIENCE)
        front.receive(content, buffers)

    widget.send = the_first_is_held
    front.post({"t": "fetch", "requests": [{"id": index, "method": "GET", "path": "_cellucid/health", "range": None} for index in range(60)]})
    until(lambda: sum(map(len, on_its_way)) + len(outbox) == 60, "the answers, while the first message is on its way")
    received.set()
    until(lambda: not outbox and len(front.messages("answers")) == len(on_its_way), "the last message")
    assert sorted(answer["id"] for message in on_its_way for answer in message) == list(range(60))
    assert {answer["status"] for message in on_its_way for answer in message} == {200}
    # What was ready behind the first message went in one.
    assert len(on_its_way) <= 2


def test_the_channel_runs_over_the_comm_commands_first_then_events_in_order(widget, front):
    request = widget.color_by(field={"source": "obs", "key": "cell_type"})  # before the page connected: it waits
    front.connect()
    front.wait_for(lambda c: c["t"] == "text" and json.loads(c["text"]) == {
        "type": "action", "requestId": request.request_id, "action": "color.by",
        "params": {"field": {"source": "obs", "key": "cell_type"}}, "turn": None, "turnLabel": None,
    })

    ready = _example_event("ready")
    front.post({"t": "text", "s": 0, "text": json.dumps(ready)})
    until(lambda: widget.state.ready is not None, "the viewer's ready event")

    # A selection, sent in pieces as the front end splits a binary frame:
    # the protocol's example header, with cells of the four this widget
    # serves (a cell beyond them closes the channel).
    example = next(e for e in PROTOCOL["examples"]["binaryEvents"] if e["header"]["type"] == "selection")
    header = json.dumps(example["header"], separators=(",", ":")).encode("utf-8")
    cells = [0, 2, 3]
    frame = struct.pack("<I", len(header)) + header + struct.pack("<3I", *cells)
    example = {**example, "cells": cells}
    seen = []
    widget.on_selection(seen.append)
    front.post({"t": "binary", "s": 0, "last": False}, [frame[:3]])
    front.post({"t": "binary", "s": 0, "last": False}, [frame[3:11]])
    front.post({"t": "binary", "s": 0, "last": True}, [frame[11:]])
    until(lambda: seen, "the selection")
    assert [list(event["cells"]) for event in seen] == [example["cells"]]

    # An action whose parameters hold cells is a binary frame, sent whole as one buffer.
    command = PROTOCOL["examples"]["binaryCommands"][0]
    params = dict(command["header"]["params"])
    for entry in command["arrays"]:
        params[entry["path"][-1]] = np.array(entry["elements"], dtype=np.uint32)
    header = command["header"]
    widget.send_message({"type": "action", "requestId": header["requestId"], "action": header["action"], "params": params,
                         "turn": header["turn"], "turnLabel": header["turnLabel"]})
    content, buffers = front.wait_for(lambda c: c["t"] == "binary")
    assert content["s"] == 0 and buffers == [bytes.fromhex(command["hex"])]


def test_a_page_of_another_release_is_said_before_the_wait_between_cells(widget, front):
    front.post({"t": "open", "s": 0})
    front.post({"t": "text", "s": 0, "text": json.dumps(
        {"type": "hello", "viewerId": widget._viewer_id, "viewerToken": widget._viewer_token, "schema": PROTOCOL_SCHEMA + 1}
    )})
    content, _ = front.wait_for(lambda c: c["t"] == "close")
    assert content["code"] == 1008
    with refused("host-other-release", ViewerError):
        widget.wait_for_ready()


def test_a_wrong_token_is_refused_and_a_second_output_replaces_the_first(widget, front):
    front.post({"t": "open", "s": 0})
    front.post({"t": "text", "s": 0, "text": json.dumps({"type": "hello", "viewerId": widget._viewer_id, "viewerToken": "x" * 32, "schema": PROTOCOL_SCHEMA})})
    content, _ = front.wait_for(lambda c: c["t"] == "close")
    assert content["code"] == 4401

    first = FrontEnd(widget, "out-1")
    second = FrontEnd(widget, "out-2")

    def both(content, buffers=None):
        first.receive(content, buffers)
        second.receive(content, buffers)

    widget.send = both  # type: ignore[method-assign]
    first.connect(socket_id=1)
    second.connect(socket_id=0)
    content, _ = first.wait_for(lambda c: c["t"] == "close")
    assert content["code"] == 4409 and content["s"] == 1
    assert not second.messages("close")


def test_a_cell_cannot_wait_for_the_viewer_but_another_thread_can(widget, front):
    front.post({"t": "attach"})  # the kernel hands the widget's messages to this thread
    with refused("viewer-between-cells"):
        widget.wait_for_event("hover", timeout=30)
    with refused("viewer-between-cells"):
        widget.wait_for_ready(timeout=30)
    request = widget.request_session()
    with refused("viewer-between-cells"):
        request.result(timeout=30)
    request.cancel()
    # An action's answer, too, is collected in a later cell.
    action = widget.fields_list()
    with refused("viewer-between-cells"):
        action.result(timeout=30)
    action.cancel()

    front.connect()
    caught: list[Any] = []
    waiting = threading.Thread(target=lambda: caught.append(widget.wait_for_event("hover", timeout=PATIENCE)))
    waiting.start()
    # It takes the next hover, so none is sent before it waits.
    until(lambda: widget._waiters, "the wait for the hover")
    hover = _example_event("hover")
    front.post({"t": "text", "s": 0, "text": json.dumps(hover)})
    waiting.join(PATIENCE)
    assert caught and caught[0]["cell"] == hover["cell"]


def test_a_refusal_between_cells_is_said_in_the_next_cell(widget, front, monkeypatch, capsys):
    """The viewer's events reach a widget between cells, where printed output
    belongs to no cell: a command the viewer refused, with no hook taking it,
    is said in the output of the next cell run, once."""
    import types

    from IPython.core.events import EventManager, available_events

    shell = types.SimpleNamespace()
    shell.events = EventManager(shell, available_events)
    monkeypatch.setattr("IPython.get_ipython", lambda: shell)
    monkeypatch.setattr(_notices, "_held", [])

    front.post({"t": "attach"})
    front.connect()
    refusal = _example_event("command_error")
    front.post({"t": "text", "s": 0, "text": json.dumps(refusal)})
    # The channel handles events in order: once the hover after it is in,
    # the refusal has been handled.
    front.post({"t": "text", "s": 0, "text": json.dumps(_example_event("hover"))})
    until(lambda: widget.state.hover is not None, "the hover after the refusal")
    assert widget.state.command_error is not None
    assert refusal["reason"] not in capsys.readouterr().err
    shell.events.trigger("pre_run_cell", None)
    shell.events.trigger("post_run_cell", None)
    said = capsys.readouterr().err
    assert said.count(refusal["reason"]) == 1
    shell.events.trigger("pre_run_cell", None)
    shell.events.trigger("post_run_cell", None)
    assert capsys.readouterr().err == ""


def test_what_a_hook_prints_and_how_it_failed_is_shown_under_the_viewer(widget, front, capsys):
    """A hook runs between cells, where no cell shows what it prints: its
    lines, and the traceback of its failure, go to the output that shows the
    viewer. What another thread prints meanwhile stays where it goes."""
    hook_runs, cell_printed = threading.Event(), threading.Event()

    @widget.on_hover
    def report(event):
        print("cell", event["cell"], end="")
        print(" of the viewer", file=sys.stderr)
        hook_runs.set()
        assert cell_printed.wait(PATIENCE)
        print("no line break", end="")

    @widget.on_hover
    def fail(event):
        raise ZeroDivisionError("the hook's own mistake")

    streams = sys.stdout, sys.stderr
    front.post({"t": "attach"})
    front.connect()
    hover = _example_event("hover")
    front.post({"t": "text", "s": 0, "text": json.dumps(hover)})
    assert hook_runs.wait(PATIENCE)
    print("a cell's own line")
    cell_printed.set()
    front.wait_for(lambda content: content["t"] == "printed" and "the hook's own mistake" in content["text"])
    shown = "".join(content["text"] for content, _ in front.messages("printed"))
    assert shown.startswith(f"cell {hover['cell']} of the viewer\n")
    assert "no line break" in shown and "in fail" in shown
    assert shown.endswith("ZeroDivisionError: the hook's own mistake\n")
    # Each message is whole lines, so another thread's never splits one.
    assert all(content["text"].endswith("\n") for content, _ in front.messages("printed"))
    said = capsys.readouterr()
    assert said.out == "a cell's own line\n" and said.err == ""
    until(lambda: (sys.stdout, sys.stderr) == streams, "the streams as they were once no hook runs")


def test_a_session_is_asked_in_one_cell_and_collected_in_the_next(widget, front):
    front.post({"t": "attach"})
    front.connect()
    request = widget.request_session()
    content, _ = front.wait_for(lambda c: c["t"] == "text" and json.loads(c["text"])["type"] == "requestSessionBundle")
    request_id = json.loads(content["text"])["requestId"]
    assert request.done is False
    with refused("viewer-between-cells"):
        request.result()

    # Between cells: the page sends the bundle, in pieces.
    frame = _binary_frame({"type": "session_bundle", "requestId": request_id}, _bundle())
    front.post({"t": "binary", "s": 0, "last": False}, [frame[:20]])
    front.post({"t": "binary", "s": 0, "last": True}, [frame[20:]])
    until(lambda: request.done, "the session file")
    session = request.result()
    try:
        assert session.path.read_bytes() == _bundle()
        assert request.result() is session
    finally:
        session.path.unlink()


def test_stopping_freezes_the_page_closes_its_channel_and_answers_no_more_reads(widget, front):
    front.connect()
    widget.stop()
    content, _ = front.wait_for(lambda c: c["t"] == "close")
    assert content["code"] == 1001
    texts = [json.loads(c["text"])["type"] for c, _ in front.messages("text")]
    assert texts[-1] == "freeze"
    (answer, body), = front.fetch({"id": 1, "method": "GET", "path": "_cellucid/health", "range": None})
    assert answer["status"] == 410
    assert repr(widget) == "cellucid.Widget(dataset=None, status=stopped)"


def test_a_removed_output_closes_its_channel(widget, front):
    front.connect()
    registration_socket = widget._sockets[("out-1", 0)]
    front.post({"t": "detach"})
    until(lambda: registration_socket.closed, "the end of its channel")
    assert ("out-1", 0) not in widget._sockets


@pytest.mark.parametrize(
    "web_source_url",
    ["https://", "ftp://x.org", "https://x.org/?a=1", "https://u:p@x.org", " https://x.org", "x"],
)
def test_the_app_address_is_exact(web_source_url, tmp_path):
    adata = ad.AnnData(X=np.zeros((2, 1), np.float32), obsm={"X_umap": np.zeros((2, 2), np.float32)})
    with refused("argument-web-source-url"):
        Widget(adata, dataset_name="Demo", dataset_id="demo", web_source_url=web_source_url)


def test_a_self_hosted_app_address_is_accepted(tmp_path):
    adata = ad.AnnData(X=np.zeros((2, 1), np.float32), obsm={"X_umap": np.zeros((2, 2), np.float32)})
    made = Widget(adata, dataset_name="Demo", dataset_id="demo", web_source_url="https://cellucid.example.org/app/")
    try:
        assert made.web_source_url == "https://cellucid.example.org/app"
        with pytest.raises(AttributeError):
            made.viewer_url  # noqa: B018
    finally:
        made.stop()
        made.close()


def test_the_kernel_keeps_what_cache_bytes_allows_of_what_it_makes(tmp_path):
    adata = ad.AnnData(X=np.zeros((2, 1), np.float32), obsm={"X_umap": np.zeros((2, 2), np.float32)})
    made = Widget(adata, dataset_name="Demo", dataset_id="demo", cache_bytes=4096)
    try:
        assert made._server.cache_bytes == 4096
        assert made._server._served.priority._lines._budget == 4096
    finally:
        made.stop()
        made.close()


def test_outside_a_notebook_there_is_nowhere_to_show_it(widget):
    widget._context["in_jupyter"] = False
    with refused("viewer-not-notebook"):
        show_widget(widget)


def test_the_cell_that_showed_it_does_not_show_it_twice(widget, monkeypatch):
    import cellucid.jupyter._widget as module

    count = {"value": 7}
    monkeypatch.setattr(module, "_execution_count", lambda: count["value"])
    shown = []
    monkeypatch.setattr("IPython.display.display", lambda obj: shown.append(obj))
    widget.display()
    assert shown == [widget]
    # The same cell's last expression: text only, no second view.
    assert widget._repr_mimebundle_() == {"text/plain": repr(widget)}
    assert widget._repr_html_() is None
    # A later cell shows it again, as any widget.
    count["value"] = 8
    bundle = widget._repr_mimebundle_()
    bundle = bundle[0] if isinstance(bundle, tuple) else bundle
    assert "application/vnd.jupyter.widget-view+json" in bundle
    assert "notebook widget" in widget._repr_html_()


def test_a_cell_run_again_stops_the_widget_it_showed_before(monkeypatch, tmp_path):
    """A notebook cell run again replaces its output: the widget it showed
    before is stopped and its served store (the object's snapshot, laid out in
    files of the temporary folder) released -- unless another cell shows it
    too. Several widgets of one run are kept; a widget closed is stopped."""
    import cellucid.jupyter._viewer as module
    from cellucid import _scratch

    monkeypatch.setattr(_scratch.tempfile, "tempdir", str(tmp_path))
    run = {"cell": "cell-a", "count": 1}
    monkeypatch.setattr(module, "_cell_id", lambda: run["cell"])
    monkeypatch.setattr(module, "_execution_count", lambda: run["count"])
    monkeypatch.setattr("IPython.display.display", lambda obj: None)
    adata = ad.AnnData(
        X=np.arange(12, dtype=np.float32).reshape(4, 3),
        obs=pd.DataFrame(index=list("wxyz")),
        obsm={"X_umap": np.arange(8, dtype=np.float32).reshape(4, 2)},
    )

    def shown() -> Widget:
        made = Widget(adata, dataset_name="Demo", dataset_id="demo")
        made.display()
        return made

    first, second = shown(), shown()
    for made in (first, second):
        made._server._served.priority.laid_out()
    assert len(list(tmp_path.glob("cellucid-scratch-*"))) == 2
    run["count"] = 2
    third = shown()
    assert first._server is None and second._server is None
    assert third._server is not None
    third._server._served.priority.laid_out()
    assert len(list(tmp_path.glob("cellucid-scratch-*"))) == 1
    # Shown by another cell as well: kept when its first cell runs again.
    run.update(cell="cell-b", count=3)
    third.display()
    run.update(cell="cell-a", count=4)
    fourth = shown()
    assert third._server is not None
    third.close()
    fourth.close()
    assert third._server is None and fourth._server is None
    assert list(tmp_path.glob("cellucid-scratch-*")) == []


def test_where_no_cell_id_is_sent_showing_a_dataset_again_stops_its_earlier_widget(monkeypatch, tmp_path, capsys):
    """A front end that sends no cell id (classic Notebook): showing the same
    dataset id again stops the widget shown before (its served store
    released) and says so, as cellucid-r's cellucid_view() does where it
    knows no cell; another dataset's widget stays."""
    import cellucid.jupyter._viewer as module
    from cellucid import _scratch

    monkeypatch.setattr(_scratch.tempfile, "tempdir", str(tmp_path))
    monkeypatch.setattr(module, "_cell_id", lambda: None)
    monkeypatch.setattr(module, "_execution_count", lambda: None)
    monkeypatch.setattr("IPython.display.display", lambda obj: None)
    adata = ad.AnnData(
        X=np.arange(12, dtype=np.float32).reshape(4, 3),
        obs=pd.DataFrame(index=list("wxyz")),
        obsm={"X_umap": np.arange(8, dtype=np.float32).reshape(4, 2)},
    )

    def shown(dataset_id: str) -> Widget:
        made = Widget(adata, dataset_name="Demo", dataset_id=dataset_id)
        made.display()
        return made

    first = shown("demo")
    other = shown("other")
    again = shown("demo")
    try:
        assert first._server is None, "the earlier widget of the same dataset is stopped"
        assert other._server is not None and again._server is not None
        assert "Stopped the earlier viewer of 'demo'" in capsys.readouterr().out
    finally:
        for made in (first, other, again):
            made.close()


# The widget's front end: its home is here, and cellucid-r's inst/widget/ is
# the same two files byte for byte (its tests/testthat/test-viewer-widget.R
# compares them from its side).
@pytest.mark.parametrize("name", ["widget.js", "widget.css"])
def test_the_front_end_is_cellucid_rs_byte_for_byte(name):
    assert_shared_file(f"src/cellucid/jupyter/static/{name}", f"inst/widget/{name}", repository="cellucid-r")


def test_the_front_end_module_ships_with_the_package():
    # What it does (the viewer's token posted only to the app's own frame at
    # the app's origin, and kept nowhere else; the page's requests relayed) is
    # run on this file by the web app's tests/notebook-widget-requests-contract.
    from cellucid.jupyter._widget import _STATIC

    assert (_STATIC / "widget.js").is_file() and (_STATIC / "widget.css").is_file()
