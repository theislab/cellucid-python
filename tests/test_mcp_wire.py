"""How ``cellucid mcp`` speaks to an agent app (:mod:`cellucid._mcp_wire`): the
versions and messages it takes, the reading that never waits for a call, the
pipes nothing else writes to, and what a start may load before it answers.

``tests/fixtures/local_agents.json`` holds a conversation both packages'
servers must answer alike (``exchanges``); what the calls do in a viewer is in
``test_mcp.py``.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest
from _mcp_client import PATIENCE, PROTOCOLS, StdioClient, server_env
from test_mcp import FakePage, _fixture, _published_viewer

import cellucid._mcp_core as core


@pytest.fixture
def no_viewers(tmp_path: Path) -> dict[str, str]:
    return {**server_env(), "CELLUCID_AGENTS_DIR": str(tmp_path / "agents")}


def test_every_message_is_answered_as_the_r_package_answers_it(no_viewers: dict[str, str]) -> None:
    client = StdioClient(no_viewers)
    try:
        for number, exchange in enumerate(_fixture()["exchanges"]):
            client.send_line(exchange["line"])
            # Answered after it, whatever became of it: the server read on.
            client.send({"id": f"after {number}", "method": "ping"})
            heard = []
            while (message := client.next(lambda message: True)).get("id") != f"after {number}":
                heard.append(message)
            expected = exchange["answer"]
            if expected is None:
                assert heard == [], exchange["case"]
                continue
            [answer] = heard
            assert (answer["jsonrpc"], answer["id"]) == ("2.0", expected["id"]), exchange["case"]
            assert answer.get("error") == expected.get("error"), exchange["case"]
            for name, value in expected.get("result", {}).items():
                assert answer["result"][name] == value, exchange["case"]
    finally:
        assert client.close() == 0
    assert client.garbage == []


@pytest.mark.parametrize("protocol", PROTOCOLS)
def test_the_app_is_heard_while_calls_run_and_each_is_answered_as_it_ends(protocol: str) -> None:
    with _published_viewer() as (viewer, port):
        page = FakePage(port, viewer)
        page.hold.update({"first", "second"})
        client = StdioClient(server_env(), protocol=protocol)
        try:
            client.initialize()
            names = ["first", "second", "third", "fourth"]
            for number, name in enumerate(names):
                client.send({"id": name, "method": "tools/call", "params": {"name": name, "arguments": {"number": number}}})
            # Begun in the order they were sent, whatever each waits for.
            sent = [page.next_command("agent_call") for _ in names]
            assert [call["tool"] for call in sent] == names
            assert client.reply("fourth")["result"]["content"][0]["text"].startswith("ran fourth")
            assert client.reply("third")["result"]["content"][0]["text"].startswith("ran third")
            client.echo(9)
            for call in reversed(sent[:2]):
                page.result(call["requestId"], {"content": [{"type": "text", "text": f"done {call['tool']}"}], "isError": False})
                assert client.reply(call["tool"])["result"]["content"][0]["text"] == f"done {call['tool']}"
        finally:
            page.close()
            assert client.close() == 0


@pytest.mark.parametrize("protocol", PROTOCOLS)
def test_an_app_that_goes_ends_the_server_and_the_calls_it_left(protocol: str) -> None:
    """It closes its end and says nothing of the calls that run or wait for the person."""
    with _published_viewer() as (viewer, port):
        page = FakePage(port, viewer)
        page.hold.add("slow")
        page.ask.add("save_copy")
        client = StdioClient(server_env(), protocol=protocol)
        try:
            client.initialize(capabilities={"elicitation": {}})
            client.send({"id": 2, "method": "tools/call", "params": {"name": "slow", "arguments": {}}})
            client.send({"id": 3, "method": "tools/call", "params": {"name": "save_copy", "arguments": {}}})
            client.question(3)
            running = {page.next_command("agent_call")["requestId"] for _ in range(2)}
            assert client.close() == 0
            assert {page.next_command("agent_cancel")["requestId"] for _ in range(2)} == running
        finally:
            page.close()
            client.close()


def test_a_message_of_many_megabytes_and_every_character_pass_both_ways() -> None:
    odd = "line\nend\r\n\u2028 é 細胞 \U0001f9ec \x00 \ud83e"
    long = "x" * (12 * 1024 * 1024)
    with _published_viewer() as (viewer, port):
        page = FakePage(port, viewer)
        page.hold.add("echo")
        client = StdioClient(server_env())
        try:
            client.initialize()
            # (A viewer takes commands of up to 4 MB: the long one is refused by it, once read whole.)
            client.send({"id": 2, "method": "tools/call", "params": {"name": "echo", "arguments": {"text": long}}})
            assert client.reply(2)["result"]["isError"] is True
            client.send({"id": 3, "method": "tools/call", "params": {"name": "echo", "arguments": {"text": odd[:-1]}}})
            call = page.next_command("agent_call")
            assert call["args"] == {"text": odd[:-1]}
            result = {"content": [{"type": "text", "text": odd}, {"type": "image", "data": long, "mimeType": "image/png"}], "structuredContent": {"n": 1}, "isError": False}
            page.result(call["requestId"], result)
            assert client.reply(3)["result"] == result
        finally:
            page.close()
            assert client.close() == 0
        assert client.garbage == []


#: A server whose tools write to standard output in every way code can, and read standard input.
_NOISY = """
import os, subprocess, sys
from cellucid._mcp_core import mcp_tools_document
from cellucid._mcp_wire import Wire, standard_streams

print("before")
def noisy(request):
    print("a library prints")
    os.write(1, b"and past Python\\n")
    child = subprocess.run([sys.executable, "-c", "import sys; print('a child prints'); print(repr(sys.stdin.read()), file=sys.stderr)"])
    return {"tools": [{"name": str(child.returncode)}]}

wire = Wire(mcp_tools_document()["protocol"], version="1", instructions="", adopt=lambda name, title: None, list_tools=noisy, call_tool=noisy)
with standard_streams() as (read, write):
    wire.serve(read, write)
print("after")
"""


def test_nothing_but_the_protocol_reaches_the_app_whoever_writes(no_viewers: dict[str, str]) -> None:
    client = StdioClient(no_viewers, program=("-c", _NOISY))
    try:
        client.initialize()
        client.send({"id": 2, "method": "tools/list"})
        client.send({"id": 3, "method": "ping"})
        assert client.reply(2)["result"] == {"tools": [{"name": "0"}]}
        # The child read an empty input, not the app's next message.
        client.reply(3)
    finally:
        assert client.close() == 0
    said = client.wait_stderr(lambda lines: len(lines) >= 4)
    assert {line.strip() for line in said} == {"a library prints", "and past Python", "a child prints", "''"}
    # Before and after the app is served, standard output is the program's own.
    assert [line.strip() for line in client.garbage] == ["before", "after"]


#: The standard modules a start may load before the list of tools is answered.
#: What each brings with it is allowed too, as this Python has it.
_STANDARD = (
    "__future__", "argparse", "bisect", "contextlib", "datetime", "errno", "functools", "io", "itertools", "json", "locale", "logging", "math", "os",
    "pathlib", "platform", "queue", "re", "shutil", "stat", "string", "threading", "time", "traceback", "typing", "unicodedata", "urllib.parse",
)
#: And of this package.
_OWN = {
    "cellucid", "cellucid.cli", "cellucid.mcp",
    *(f"cellucid._{name}" for name in (
        "addresses", "agent_files", "agent_find", "agent_link", "agent_search", "agent_viewer", "console", "contracts", "datasets_beside",
        "mcp_core", "mcp_wire", "owners", "refusal", "whole_file",
    )),
}
#: And besides, where the server holds the page itself: whether a browser is there is said at its start.
_HEADLESS = (("concurrent.futures", "signal", "subprocess", "tempfile"), {"cellucid._hidden_browser", "cellucid._hidden_page", "cellucid._scratch"})
_START = """
import contextlib, importlib, io, json, sys
for name in {standard!r}:
    importlib.import_module(name)
held = set(sys.modules)
lines = [
    {{"id": 1, "method": "initialize", "params": {{"protocolVersion": "2025-06-18", "capabilities": {{}}, "clientInfo": {{"name": "an-app", "version": "1"}}}}}},
    {{"method": "notifications/initialized"}},
    {{"id": 2, "method": "tools/list"}},
]
said = {{}}

class Out:
    def write(self, line):
        message = json.loads(line)
        said[message["id"]] = message
        if message["id"] == 2:
            said["loaded"] = sorted(set(sys.modules) - held)
    def flush(self):
        pass

@contextlib.contextmanager
def streams():
    def read():
        for line in lines:
            yield json.dumps({{"jsonrpc": "2.0", **line}}).encode()
        while "loaded" not in said:
            time.sleep(0.01)
    yield read(), Out()

import time
from cellucid.cli import main
import cellucid.mcp
cellucid.mcp.standard_streams = streams
status = main(["mcp", *sys.argv[1:]])
print(json.dumps({{"status": status, "tools": len(said[2]["result"]["tools"]), "loaded": said["loaded"]}}))
"""


@pytest.mark.parametrize("headless", [False, True])
def test_a_start_loads_only_what_the_list_of_tools_needs(headless: bool, no_viewers: dict[str, str]) -> None:
    """An app may wait a second and no longer for the tools of a server it
    starts with a message (Codex), and every one starts it anew: what a
    viewer, a browser or another process's viewer needs is loaded with the
    first call that needs it. A new name here costs every start."""
    standard, own = _HEADLESS if headless else ((), set())
    program = _START.format(standard=(*_STANDARD, *standard))
    ran = subprocess.run([sys.executable, "-c", program, *(["--headless"] if headless else [])], env=no_viewers, capture_output=True, text=True, check=False, timeout=PATIENCE)
    assert ran.returncode == 0, ran.stderr
    told: dict[str, Any] = json.loads(ran.stdout)
    assert told["status"] == 0 and told["tools"] > 0
    assert sorted(set(told["loaded"]) - _OWN - own) == []


def test_the_versions_and_words_are_the_shared_documents(no_viewers: dict[str, str]) -> None:
    protocol = core.mcp_tools_document()["protocol"]
    versions = protocol["versions"]
    known = [*versions["perRequest"], *versions["handshake"], *versions["handshakeOverStdio"]]
    assert known == sorted(known, reverse=True), "the newest first: the answer to an app that asks for another"
    assert set(PROTOCOLS) <= set(known)
    assert versions["questionNamesMode"] in known
    assert os.path.isabs(no_viewers["CELLUCID_AGENTS_DIR"])
