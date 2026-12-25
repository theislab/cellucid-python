"""The unseen browser and page of ``cellucid mcp --headless`` and ``cellucid
replay`` (:mod:`cellucid._hidden_browser`, :mod:`cellucid._hidden_page`,
:mod:`cellucid._replay`).

Which browser is found is asked of made-up computers. The rest needs a real
Chrome, Edge or Chromium and is skipped where there is none: its start and its
end with its owner, however that ends, and the whole of ``cellucid mcp
--headless`` and of ``cellucid replay`` against the web app's checkout beside
this repository.
"""

from __future__ import annotations

import ast
import contextlib
import functools
import hashlib
import http.server
import io
import itertools
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import threading
from collections.abc import Callable, Iterator
from pathlib import Path
from typing import Any

import pytest
from _mcp_client import PATIENCE, PROTOCOLS, StdioClient, server_env, until
from _refusals import refused
from _web_root import web_file

from cellucid import _agent_viewer, _hidden_browser, _hidden_page
from cellucid._agent_viewer import AgentViewer, data_of
from cellucid._hidden_browser import (
    BROWSER_VARIABLE,
    HiddenBrowser,
    HiddenBrowserError,
    find_browser,
)
from cellucid._hidden_page import HiddenPage
from cellucid._scratch import usable_cpu_count
from cellucid._server_base import CellucidThreadingHTTPServer


def _has_browser() -> bool:
    try:
        find_browser()
    except HiddenBrowserError:
        return False
    return True


needs_browser = pytest.mark.skipif(not _has_browser(), reason="no Chrome, Edge or Chromium on this computer")


# =============================================================================
# Which browser
# =============================================================================


def _program(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("#!/bin/sh\n")
    path.chmod(0o755)
    return path


@pytest.mark.core
def test_the_browser_named_wins_then_an_installed_one_then_playwrights_newest(tmp_path: Path) -> None:
    home, tools = tmp_path / "home", tmp_path / "bin"
    environment = {"PATH": str(tools)}
    find = functools.partial(find_browser, environment, platform="linux", home=home)
    with refused("browser-missing", HiddenBrowserError) as caught:
        find()
    assert str(caught.value) == _hidden_browser.NO_BROWSER
    cache = home / ".cache" / "ms-playwright"
    _program(cache / "chromium-999" / "chrome-linux" / "chrome")
    newest = _program(cache / "chromium-1254" / "chrome-linux64" / "chrome")
    assert find() == newest
    environment["PLAYWRIGHT_BROWSERS_PATH"] = str(tmp_path / "elsewhere")
    shell = _program(tmp_path / "elsewhere" / "chromium_headless_shell-1254" / "chrome-headless-shell-linux64" / "chrome-headless-shell")
    assert find() == shell
    if os.name == "posix":
        chrome = _program(tools / "google-chrome")
        assert find() == chrome
        named = environment[BROWSER_VARIABLE] = str(_program(tmp_path / "my" / "browser"))
        assert find() == Path(named)
    environment[BROWSER_VARIABLE] = str(tmp_path / "gone")
    with refused("browser-missing", HiddenBrowserError) as caught:
        find()
    assert str(tmp_path / "gone") in str(caught.value), "a named browser that is not there is said, never replaced by another"


@pytest.mark.core
def test_a_mac_and_a_windows_computer_are_searched_where_their_installers_put_browsers(tmp_path: Path) -> None:
    mac = _program(tmp_path / "Applications" / "Google Chrome.app" / "Contents" / "MacOS" / "Google Chrome")
    # A Chrome in the test computer's own /Applications comes first there.
    assert find_browser({"PATH": ""}, platform="darwin", home=tmp_path) in {mac, Path("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome")}
    edge = _program(tmp_path / "x86" / "Microsoft" / "Edge" / "Application" / "msedge.exe")
    windows = {"PATH": "", "PROGRAMFILES": str(tmp_path / "files"), "PROGRAMFILES(X86)": str(tmp_path / "x86")}
    assert find_browser(windows, platform="win32", home=tmp_path) == edge


# =============================================================================
# The browser
# =============================================================================


class _Quiet(http.server.SimpleHTTPRequestHandler):
    types: dict[str, str] = {}
    #: What a path is answered with in place of the folder's file of that name.
    made: dict[str, bytes] = {}

    def log_message(self, *args: Any) -> None:
        return None

    def send_head(self) -> Any:
        body = self.made.get(self.path.lstrip("/").partition("?")[0])
        if body is None:
            return super().send_head()
        self.send_response(200)
        self.send_header("Content-Type", self.guess_type(self.translate_path(self.path)))
        self.send_header("Content-Length", str(len(body)))
        # Read by the page of another address of this computer, as the published sites are.
        self.send_header("Access-Control-Allow-Origin", "*")
        self.end_headers()
        return io.BytesIO(body)

    def guess_type(self, path: Any) -> str:
        return self.types.get(Path(path).relative_to(self.directory).as_posix(), "text/html; charset=utf-8")


@contextlib.contextmanager
def _served(folder: Path, types: dict[str, str] | None = None, make: Callable[[str], dict[str, bytes]] = lambda address: {}) -> Iterator[str]:
    """``folder`` served at the address this gives, with what ``make`` says of that address in place of its files."""
    made: dict[str, bytes] = {}
    handler = functools.partial(type("Handler", (_Quiet,), {"types": types or {}, "made": made}), directory=str(folder))
    server = CellucidThreadingHTTPServer(("127.0.0.1", 0), handler)
    address = f"http://127.0.0.1:{server.server_address[1]}"
    made.update(make(address))
    threading.Thread(target=server.serve_forever, daemon=True).start()
    try:
        yield address
    finally:
        server.shutdown()
        server.server_close()


#: A browser that keeps a file's unfinished name beside the whole file it says is there, as Chrome on Windows can.
#: It passes on what is said to the real browser and what that says.
_KEEPS_UNFINISHED = """#!{python}
import json, os, subprocess, sys, threading

asked, said = os.dup(3), os.dup(4)
(theirs, to_browser), (from_browser, ours) = os.pipe(), os.pipe()
os.dup2(theirs, 3), os.dup2(ours, 4)
browser = subprocess.Popen([{browser!r}, *sys.argv[1:]], pass_fds=(3, 4))
for end in (3, 4, theirs, ours):
    os.close(end)
folder = None


def messages(end):
    held = b""
    while data := os.read(end, 1 << 16):
        *whole, held = (held + data).split(b"\\0")
        yield from whole


def pass_on(end, message):
    data = message + b"\\0"
    while data:
        data = data[os.write(end, data):]


def ask():
    global folder
    for message in messages(asked):
        folder = json.loads(message).get("params", {{}}).get("downloadPath", folder)
        pass_on(to_browser, message)
    os.close(to_browser)


threading.Thread(target=ask, daemon=True).start()
for message in messages(from_browser):
    told = json.loads(message)
    if told.get("method") == "Browser.downloadProgress" and told["params"]["state"] == "completed":
        file = os.path.join(folder, told["params"]["guid"])
        os.link(file, file + ".crdownload")
    pass_on(said, message)
browser.wait()
"""


def _keeps_unfinished(path: Path) -> Path:
    """The program of such a browser, at ``path``."""
    path.write_text(_KEEPS_UNFINISHED.format(python=sys.executable, browser=str(find_browser())), encoding="utf-8")
    path.chmod(0o755)
    return path


def _said_of_process(file: Path) -> str:
    """What a file of Linux's ``/proc`` says of a process: nothing of one that ends before or while it is read."""
    try:
        return file.read_text()
    except (FileNotFoundError, ProcessLookupError):
        return ""


def _gone(pid: int) -> bool:
    """Whether the process ended (one its parent has not asked about yet has too)."""
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return True
    return _said_of_process(Path(f"/proc/{pid}/stat")).rpartition(")")[2].split()[:1] == ["Z"]


@needs_browser
def test_the_browser_shows_a_page_runs_on_the_cpus_it_may_use_and_ends(tmp_path: Path) -> None:
    (tmp_path / "site").mkdir()
    (tmp_path / "site" / "a.html").write_text("<title>A</title><script>onbeforeunload = () => 'stay'; alert('hello');</script>")
    (tmp_path / "site" / "b.html").write_text("<title>B</title>")
    folder = tmp_path / "browser"
    folder.mkdir()
    browser = HiddenBrowser(folder)
    try:
        with _served(tmp_path / "site") as site:
            browser.show(f"{site}/a.html", before="window.first = document.title")
            # A dialog nobody sees is answered: the page goes on.
            until(lambda: browser.read("document.title") == "A", "the first page's title")
            assert browser.read("window.first") == ""
            assert browser.read("navigator.hardwareConcurrency") <= usable_cpu_count()
            assert browser.read("document.createElement('canvas').getContext('webgl2') !== null") is True
            browser.show(f"{site}/b.html")
            until(lambda: browser.read("document.title") == "B", "the second page's title")
            # The page before it goes: the browser answers as the closing begins, and the page's end follows.
            until(
                lambda: [target["title"] for target in browser.ask("Target.getTargets")["targetInfos"] if target["type"] == "page" and target["url"].startswith(site)] == ["B"],
                "the end of the first page",
            )
        with refused("browser-refused", HiddenBrowserError):
            browser.show("http://127.0.0.1:9/")
        with refused("browser-refused", HiddenBrowserError):
            browser.read("nothing.here")
        with refused("browser-refused", HiddenBrowserError):
            browser.ask("No.suchMethod")
    finally:
        browser.close()
    assert browser.ended.is_set()
    with refused("browser-ended", HiddenBrowserError):
        browser.ask("Browser.getVersion")


@needs_browser
def test_a_page_that_ends_by_itself_answers_what_waits_on_it_and_the_browser_goes_on(tmp_path: Path) -> None:
    browser = HiddenBrowser(tmp_path)
    try:
        browser.show("about:blank")
        with refused("browser-page-ended", HiddenBrowserError):
            browser.ask("Page.crash", page=True)
        assert browser.page_ended.is_set()
        with refused("browser-page-ended", HiddenBrowserError):
            browser.read("1")
        browser.show("about:blank")
        assert browser.read("1 + 1") == 2
    finally:
        browser.close()


@needs_browser
@pytest.mark.skipif(os.name != "posix", reason="POSIX signals")
def test_the_browser_ends_with_a_process_that_is_killed(tmp_path: Path) -> None:
    program = (
        "import sys, time\nfrom pathlib import Path\nfrom cellucid._hidden_browser import HiddenBrowser\n"
        "browser = HiddenBrowser(Path(sys.argv[1]))\nprint(browser._process.pid, flush=True)\ntime.sleep(600)\n"
    )
    owner = subprocess.Popen([sys.executable, "-c", program, str(tmp_path)], stdout=subprocess.PIPE, text=True, env=server_env())
    assert owner.stdout is not None
    pid = int(owner.stdout.readline())
    assert not _gone(pid)
    owner.send_signal(signal.SIGKILL)
    owner.wait(PATIENCE)
    until(lambda: _gone(pid), "the end of the browser")
    owner.stdout.close()


@needs_browser
def test_a_program_that_is_no_browser_is_said_with_its_own_words(tmp_path: Path) -> None:
    if os.name != "posix":
        pytest.skip("a shell script stands in for the browser")
    broken = _program(tmp_path / "chrome")
    said = "error while loading shared libraries: libnss3.so"
    broken.write_text(f"#!/bin/sh\necho '{said}' >&2\nexit 127\n")
    folder = tmp_path / "browser"
    folder.mkdir()
    with refused("browser-start", HiddenBrowserError) as caught:
        HiddenBrowser(folder, program=broken)
    assert said in str(caught.value)


@needs_browser
def test_a_browser_that_may_not_be_driven_is_said_and_not_waited_for(tmp_path: Path) -> None:
    """One an administrator's policy keeps from it says so, goes on running and never answers."""
    if os.name != "posix":
        pytest.skip("a shell script stands in for the browser")
    kept = _program(tmp_path / "chrome")
    kept.write_text("#!/bin/sh\necho 'DevTools remote debugging is disallowed by the system admin.' >&2\nexec sleep 600\n")
    folder = tmp_path / "browser"
    folder.mkdir()
    with refused("browser-forbidden", HiddenBrowserError) as caught:
        HiddenBrowser(folder, program=kept)
    assert str(kept) in str(caught.value) and BROWSER_VARIABLE in str(caught.value)


# =============================================================================
# The page
# =============================================================================


@needs_browser
def test_the_page_holds_the_persons_settings_and_the_memory_it_may_use(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    (tmp_path / "index.html").write_text("<script>document.documentElement.dataset.startupPhase = 'ready'</script>")
    monkeypatch.setattr(_hidden_page, "usable_memory_bytes", lambda: 3 * 2**30)
    page = HiddenPage({"change": "allow"})
    try:
        with _served(tmp_path) as site:
            page.show(f"{site}/index.html")
            assert page._browser is not None
            read = page._browser.read
            assert json.loads(read(f"localStorage.getItem('{_hidden_page.PERMISSIONS_STORAGE_KEY}')")) == {"kinds": {"change": "allow"}}
            assert read("navigator.deviceMemory") == 3
            assert read("performance.memory.jsHeapSizeLimit") <= 3 * 2**30 // 4
        folder = page._scratch.folder
        assert folder is not None and folder.is_dir()
    finally:
        page.close()
    assert not folder.exists(), f"left there: {sorted(folder.rglob('*'))}"
    with refused("browser-ended", HiddenBrowserError):
        page.show("about:blank")


@needs_browser
def test_a_page_that_says_its_start_failed_is_a_failure_in_its_words(tmp_path: Path) -> None:
    (tmp_path / "index.html").write_text("<script>document.documentElement.dataset.startupFailure = 'The file holds no cells.'</script>")
    page = HiddenPage()
    try:
        with _served(tmp_path) as site, refused("page-start", HiddenBrowserError) as caught:
            page.show(f"{site}/index.html")
        assert str(caught.value) == "The file holds no cells."
    finally:
        page.close()


@needs_browser
def test_every_file_a_page_hands_over_arrives_in_the_pages_own_folder_and_none_is_waited_for_in_vain(tmp_path: Path) -> None:
    # A page that hands its files over as the web app does.
    modules = ("assets/js/app/utils/download.js", "assets/js/utils/abort.js", "assets/js/utils/listener-set.js")
    for module in modules:
        (tmp_path / module).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(web_file(module), tmp_path / module)
    (tmp_path / "index.html").write_text(
        "<body><script type=module>import { downloadBlob } from './assets/js/app/utils/download.js';"
        "window.save = (name, bytes) => downloadBlob(new Blob([new Uint8Array(bytes)]), name);"
        "document.documentElement.dataset.startupPhase = 'ready';</script>"
    )
    page = HiddenPage()
    try:
        with _served(tmp_path, {module: "text/javascript" for module in modules}) as site:
            page.show(f"{site}/index.html")
            assert page.arrivals() == []
            assert page._browser is not None
            # Not taken yet: refused by the browser, and said so.
            page._browser.read("save('early.csv', 3)")
            assert [arrival.whole for arrival in page.arrivals()] in ([], [False])
            page.show(f"{site}/index.html")
            page.take_files()
            # More at once than a browser takes within a second, nobody having clicked, and two of one name.
            page._browser.read("for (let k = 0; k < 12; k++) save(k < 2 ? 'same.csv' : `file ${k}.csv`, k * 1000)")
            arrivals = page.arrivals()
            assert [(arrival.name, arrival.whole, arrival.file.stat().st_size) for arrival in sorted(arrivals, key=lambda arrival: arrival.file.stat().st_size)] == [
                ("same.csv" if k < 2 else f"file {k}.csv", True, k * 1000) for k in range(12)
            ]
            (folder,) = {arrival.file.parent for arrival in arrivals}
            assert page._scratch.folder in folder.parents, "no folder of anybody else's is named to the browser"
            page.show(f"{site}/index.html")
            assert page.arrivals() == [], "another page has handed over nothing"
    finally:
        page.close()


@pytest.mark.core
def test_the_page_reads_the_settings_and_its_start_where_they_are_written() -> None:
    permissions = web_file("assets/js/app/agent/presence/permissions.js").read_text(encoding="utf-8")
    assert f"'{_hidden_page.PERMISSIONS_STORAGE_KEY}'" in permissions
    for kind in _hidden_page.UNSEEN_PERMISSIONS:
        assert kind in permissions
    assert f"'{_hidden_page.FILE_MARK}'" in web_file("assets/js/app/utils/download.js").read_text(encoding="utf-8")


# =============================================================================
# cellucid mcp --headless
# =============================================================================


#: The sites the web app's page reads beside its own, each by the meta element that names it.
_SITES = ("cellucid-sample-catalog", "cellucid-library")
_SAMPLES = {"schema": 2, "datasets": [{"id": "a-sample", "name": "A sample", "path": "a-sample.h5ad", "cells": 20, "dimensions": [2]}]}


def _with_sites_of_its_own(manifest: Path, address: str) -> dict[str, bytes]:
    """The page with ``address`` for its samples and its library, the list of its files that says so, and the samples'
    list: a page opened by a test asks no published site, which another push may be changing meanwhile."""
    page = (manifest.parent / "index.html").read_bytes().decode()
    for site in _SITES:
        page, named = re.subn(rf'(<meta name="{site}" content=")[^"]*(")', rf"\g<1>{address}/{site}/\g<2>", page)
        assert named == 1, f"index.html names {site} {named} times"
    inventory = json.loads(manifest.read_text(encoding="utf-8"))
    listed = next(asset for asset in inventory["assets"] if asset["path"] == "index.html")
    listed.update(sha256=hashlib.sha256(page.encode()).hexdigest(), bytes=len(page.encode()))
    return {
        "index.html": page.encode(),
        manifest.name: json.dumps(inventory).encode(),
        "cellucid-sample-catalog/datasets.json": json.dumps(_SAMPLES).encode(),
    }


@pytest.fixture(scope="module")
def web_app() -> Iterator[str]:
    """The web app's checkout, served as app.cellucid.com serves it."""
    manifest = web_file("cellucid-web-assets.json")
    types = {asset["path"]: asset["content_type"] for asset in json.loads(manifest.read_text(encoding="utf-8"))["assets"]}
    types[manifest.name] = types["cellucid-sample-catalog/datasets.json"] = "application/json; charset=utf-8"
    with _served(manifest.parent, types, functools.partial(_with_sites_of_its_own, manifest)) as address:
        yield address


@pytest.fixture(scope="module")
def web_cache(tmp_path_factory: pytest.TempPathFactory) -> Path:
    return tmp_path_factory.mktemp("web")


def _write_clusters(path: Path, cells: int = 20) -> Path:
    import anndata as ad
    import numpy as np
    import pandas as pd

    half = cells // 2
    ad.AnnData(
        X=np.arange(3 * cells, dtype=np.float32).reshape(cells, 3),
        obs=pd.DataFrame(
            # A donor's cells are of one batch, and of both groups.
            {
                "group": pd.Categorical(["a", "b"] * half),
                "batch": pd.Categorical(["x"] * half + ["y"] * half),
                "donor": pd.Categorical([f"d{4 * i // cells}" for i in range(cells)]),
            },
            index=[f"c{i}" for i in range(cells)],
        ),
        var=pd.DataFrame(index=["g0", "g1", "g2"]),
        obsm={"X_umap": np.random.default_rng(0).normal(size=(cells, 2)).astype(np.float32)},
    ).write_h5ad(path)
    return path


@pytest.fixture
def clusters(tmp_path: Path) -> Path:
    return _write_clusters(tmp_path / "clusters.h5ad")


def _headless(
    tmp_path: Path, web_app: str, web_cache: Path, *arguments: str, protocol: str = PROTOCOLS[0], home: Path | None = None
) -> StdioClient:
    """The server of an app that works in a folder of a project, or in the ``home`` folder."""
    project = tmp_path / "project" if home is None else home
    project.mkdir(exist_ok=True)
    env = {**server_env(), "CELLUCID_AGENTS_DIR": str(tmp_path / "agents"), "CLAUDE_PROJECT_DIR": str(project)}
    if home is not None:
        env.update(HOME=str(home), USERPROFILE=str(home))
    if sys.platform == "win32":
        # A home has the folders the apps (the browser too) keep their own in, and a project is in
        # none of them, where the system's folder for temporary files, and this test's with it, is.
        for name, folder in (("LOCALAPPDATA", "Local"), ("APPDATA", "Roaming")):
            apps = (tmp_path if home is None else home) / "AppData" / folder
            apps.mkdir(parents=True, exist_ok=True)
            env[name] = str(apps)
        # The browser this run has may be one of a person's own apps; a test may name another, or none that is there.
        if BROWSER_VARIABLE not in env:
            env[BROWSER_VARIABLE] = str(find_browser())
    return StdioClient(env, "--headless", "--port", "0", "--web-source-url", web_app, "--web-cache-dir", str(web_cache), *arguments, protocol=protocol)


def _call(client: StdioClient, request_id: int, tool: str, arguments: dict[str, Any] | None = None) -> tuple[bool, str]:
    """A tool's answer: whether it is an error, and its text. As long as it takes."""
    client.send({"id": request_id, "method": "tools/call", "params": {"name": tool, "arguments": arguments or {}}})
    result = client.reply(request_id, timeout=None)["result"]
    return bool(result.get("isError")), "\n".join(block["text"] for block in result["content"] if block["type"] == "text")


def _kept(client: StdioClient, request_id: int) -> None:
    """Wait until the page has kept its history, of the one step made, in its browser.
    While the browser's storage gives no answer yet the page refuses to say what is kept."""
    numbers = itertools.count(request_id)

    def kept() -> bool:
        failed, text = _call(client, next(numbers), "history_saved_list")
        return not failed and any(state["kind"] == "autosave" and state["this_dataset"] and state["steps"] == 1 for state in data_of(text)["saved"])

    until(kept, "the history kept in the browser")


def _browser_of(server: int) -> int:
    """The pid of the browser the server started."""
    children = "".join(map(_said_of_process, Path(f"/proc/{server}/task").glob("*/children"))).split()
    return next(int(pid) for pid in children if "--remote-debugging-pipe" in _said_of_process(Path(f"/proc/{pid}/cmdline")))


@needs_browser
def test_headless_a_file_is_opened_worked_on_and_the_browser_ends_with_the_server(tmp_path: Path, web_app: str, web_cache: Path, clusters: Path) -> None:
    client = _headless(tmp_path, web_app, web_cache, "--open", str(clusters))
    try:
        client.initialize()
        # The first call, sent while the server is still importing: it waits for the dataset.
        failed, text = _call(client, 2, "dataset_summary")
        assert not failed and '"total":20' in text, text
        # A change runs without a question nobody would see, and is a step.
        failed, text = _call(client, 3, "color_by", {"field": {"source": "obs", "key": "batch"}})
        assert not failed and '"step":{' in text, text
        if sys.platform.startswith("linux"):
            _kept(client, 100)
            browser = _browser_of(client.process.pid)
            os.killpg(browser, signal.SIGKILL)
            until(lambda: _gone(browser), "the end of the browser")
            failed, text = _call(client, 4, "history_get")
            assert not failed and "color.by" in text, f"a browser that died is started again by the next call, and goes on with the work: {text}"
            assert "[Cellucid: the unseen page ended" in text and "(steps: 1)" in text
            failed, text = _call(client, 5, "dataset_summary")
            assert not failed and '"total":20' in text and "[Cellucid: the unseen page ended" not in text, f"said once: {text}"
            browser = _browser_of(client.process.pid)
        # An analysis's run answers with the head of its result, and with what the page says to know before it is trusted.
        for request_id, (group_by, warned) in enumerate([("batch", True), ("group", False)], start=10):
            failed, text = _call(client, 2 * request_id, "analysis_markers_set", {"options": {"groupBy": group_by}})
            assert not failed, text
            failed, text = _call(client, 2 * request_id + 1, "analysis_run", {"analysis": "markers"})
            assert not failed and '"total_rows":' in text, text
            assert ("Cells as replicates: " in text) == warned, text
    finally:
        assert client.close() == 0
    assert client.garbage == []
    if sys.platform.startswith("linux"):
        assert _gone(browser)


@needs_browser
def test_headless_a_page_nobody_asks_anything_of_is_ended_and_comes_back_as_it_was(
    tmp_path: Path, web_app: str, web_cache: Path, clusters: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    page = HiddenPage()
    own = AgentViewer(page=page, web_source_url=web_app, web_cache_dir=web_cache)

    def call(tool: str, **arguments: Any) -> dict[str, Any]:
        own.ready(lambda words: None, threading.Event())
        own.worked_in()
        assert own._viewer is not None
        return own._asked(own._viewer, tool, arguments)

    def as_it_is() -> list[Any]:
        return [
            call("compute_list")["results"], call("field_categories", field={"source": "obs", "key": "leiden"}),
            call("history_get")["steps"], call("fields_list"),
        ]

    try:
        opening = own.start_opening(clusters)
        assert opening.done.wait(PATIENCE)
        assert opening.failure is None
        call("compute_neighbors", use_rep="X_umap", n_neighbors=5)
        call("compute_leiden")
        before = as_it_is()
        monkeypatch.setattr(_agent_viewer, "REST_SECONDS", 0.0)
        # Not before the browser has confirmed the write of the last step.
        until(own._rest, "the end of the page nobody asks anything of")
        assert not page.running()
        # The clusters are there again, not computed again: each result says so.
        assert as_it_is() == before and own.said_next() is None
        # Work this browser does not keep: the page stays.
        assert page._browser is not None
        page._browser.read("localStorage.setItem('cellucid:history-settings', JSON.stringify({autosave: false}))")
        call("color_by", field={"source": "obs", "key": "batch"})
        assert not own._rest() and page.running()
    finally:
        own.close()


@needs_browser
@pytest.mark.parametrize("protocol", PROTOCOLS)
def test_headless_what_needs_the_persons_word_is_asked_in_the_app_or_refused_in_a_sentence(
    protocol: str, tmp_path: Path, web_app: str, web_cache: Path, clusters: Path
) -> None:
    from cellucid._mcp_core import NOT_ASKED

    refusal = NOT_ASKED.partition("{question}")[0]
    # What the app answers each question with; one that shows none is sent none.
    for capabilities, actions in (({}, [None]), ({"elicitation": {}}, ["cancel", "accept"])):
        client = _headless(tmp_path, web_app, web_cache, "--open", str(clusters), protocol=protocol)
        try:
            client.initialize(capabilities)
            for request_id, action in enumerate(actions, start=2):
                client.send({"id": request_id, "method": "tools/call", "params": {"name": "history_recording_pause", "arguments": {}}})
                if action is not None:
                    question, answer = client.question(request_id, timeout=None)
                    assert "Cellucid viewer" not in question, "no card is named that nobody sees"
                    answer(action)
                result = client.reply(request_id, timeout=None)["result"]
                text = result["content"][0]["text"]
                if action == "accept":
                    assert not result.get("isError"), text
                else:
                    assert result["isError"] and text.startswith(refusal), text
        finally:
            assert client.close() == 0


@needs_browser
def test_headless_a_file_that_cannot_be_opened_and_a_computer_without_a_browser_are_said(
    tmp_path: Path, web_app: str, web_cache: Path, clusters: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    broken = tmp_path / "broken.h5ad"
    broken.write_bytes(b"no file of any format")
    client = _headless(tmp_path, web_app, web_cache, "--open", str(broken))
    try:
        client.initialize()
        failed, text = _call(client, 2, "dataset_summary")
        assert failed and str(broken) in text, text
    finally:
        assert client.close() == 0
    monkeypatch.setenv(BROWSER_VARIABLE, str(tmp_path / "no-chrome"))
    # Where the computer has a screen (every Mac does), the page would open in the person's own browser instead.
    client = _headless(tmp_path, web_app, web_cache, "--no-browser", "--open", str(clusters))
    try:
        client.initialize()
        failed, text = _call(client, 2, "dataset_summary")
        assert failed and BROWSER_VARIABLE in text, text
        client.wait_stderr(lambda lines: any(BROWSER_VARIABLE in line for line in lines))
    finally:
        assert client.close() == 0


def _written(text: str) -> list[Path]:
    """The files an answer says were written."""
    line = next(line for line in text.splitlines() if line.startswith("[Cellucid: written to "))
    return [Path(json.loads(part.partition("</cellucid-data>")[0])) for part in line.split("<cellucid-data>")[1:]]


@needs_browser
def test_headless_work_from_a_file_named_to_its_figure_tables_session_and_methods(
    tmp_path: Path, web_app: str, web_cache: Path, clusters: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import cellucid

    if os.name == "posix":
        monkeypatch.setenv(BROWSER_VARIABLE, str(_keeps_unfinished(tmp_path / "browser")))
    study = tmp_path / "study"
    study.mkdir()
    source = study / "clusters.h5ad"
    clusters.rename(source)
    before = source.read_bytes()
    client = _headless(tmp_path, web_app, web_cache, "--folder", str(study))
    results = study.resolve() / "cellucid-results"
    try:
        client.initialize()
        failed, text = _call(client, 2, "dataset_summary")
        assert failed and "cellucid_open" in text, f"nothing is open, and how to open it is said: {text}"
        failed, text = _call(client, 3, "cellucid_open", {"path": "clusters.h5ad"})
        assert not failed and '"total":20' in text and "--summaries-only" in text, text
        assert not results.exists(), "made when first needed"
        _call(client, 4, "color_by", {"field": {"source": "obs", "key": "batch"}})
        failed, text = _call(client, 40, "filter_category_visibility", {"field": {"source": "obs", "key": "group"}, "categories": ["b"], "visible": False})
        assert not failed, text
        saved = {}
        for request_id, (tool, arguments) in enumerate(
            [
                ("figure_export", {}), ("figure_export", {}), ("field_export", {"field": {"source": "obs", "key": "group"}}), ("history_share", {}), ("history_report", {}),
                ("history_report", {"as": "methods"}), ("history_anndata_save", {}), ("history_report", {"as": "script"}),
            ],
            start=5,
        ):
            failed, text = _call(client, request_id, tool, arguments)
            assert not failed, text
            assert "--summaries-only" not in text, "said once"
            for path in _written(text):
                assert path.parent == results and path.stat().st_size > 0 and path not in saved.values()
                saved[f"{tool} {arguments} {request_id}"] = path
        assert sorted(results.iterdir()) == sorted(saved.values()), "each file under its name, and nothing else"
        session = next(path for path in results.iterdir() if path.suffix == ".cellucid-session")
        assert "color.by" in list(cellucid.read_session(session).history().steps["type"])
        assert any(path.name.endswith("methods.txt") and "Cellucid" in path.read_text(encoding="utf-8") for path in results.iterdir())
        assert source.read_bytes() == before
        # The script the page saved is the one a session gives by itself, its file named as each was told of it.
        script = next(path for path in results.iterdir() if path.suffix == ".py").read_text(encoding="utf-8")
        ast.parse(script)
        assert 'FILE = "clusters.h5ad"' in script and 'adata = whole[~whole.obs["group"].isin(["b"])].copy()' in script, script
        again = cellucid.read_session(session).script(source, web_source_url=web_app, web_cache_dir=web_cache)
        assert again.split('"""')[2] == script.split('"""')[2], "the same lines; the page beside its own history may call the one opened otherwise"
        # Another folder in the study, and the work gone on with from the session.
        failed, text = _call(client, 20, "cellucid_results", {"folder": "for the paper"})
        assert not failed and json.dumps(str(study.resolve() / "for the paper")) in text, text
        failed, text = _call(client, 21, "cellucid_open", {"path": "clusters.h5ad", "session": str(session)})
        assert not failed, text
        failed, text = _call(client, 22, "history_get")
        assert not failed and "color.by" in text, text
        failed, text = _call(client, 23, "history_share", {"file": "again.cellucid-session"})
        assert _written(text) == [study.resolve() / "for the paper" / "again.cellucid-session"]
        failed, text = _call(client, 24, "cellucid_open", {"path": "nothing.h5ad"})
        assert failed and "Nothing called" in text, text
        failed, text = _call(client, 25, "cellucid_open", {"file": "clusters.h5ad"})
        assert failed and "cellucid_open takes no file; it takes path, session." in text, text
        failed, text = _call(client, 26, "dataset_summary")
        assert not failed and '"total":20' in text, f"what is open stays open: {text}"
    finally:
        assert client.close() == 0


@needs_browser
def test_headless_a_dataset_that_opens_part_by_part_is_answered_once_every_cell_is_open(
    tmp_path: Path, web_app: str, web_cache: Path, clusters: Path
) -> None:
    client = _headless(tmp_path, web_app, web_cache, "--folder", str(tmp_path))
    try:
        client.initialize()
        failed, text = _call(client, 2, "cellucid_open", {"path": "clusters.h5ad"})
        assert not failed and '"open":20' in text, text
        # The page has measured what showing a cell of this file takes: of 20, nearly all of what showing any
        # dataset does. So of the same file with many more it shows a first part and reads the rest after it.
        # It keeps the measure by the file's address, which is free once another file is open.
        _write_clusters(tmp_path / "other.h5ad")
        failed, text = _call(client, 3, "cellucid_open", {"path": "other.h5ad"})
        assert not failed, text
        clusters.unlink()
        _write_clusters(clusters, cells=4000)
        failed, text = _call(client, 4, "cellucid_open", {"path": "clusters.h5ad"})
        assert not failed and '"open":4000' in text and '"opening":null' in text, text
    finally:
        assert client.close() == 0


def _persons_browser(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """What the person's computer opens an address with: a browser of its own profile, whose pid is in the file returned."""
    window, opens = tmp_path / "window.pid", tmp_path / "opens"
    opens.write_text(
        f"#!/bin/sh\necho $$ > {window}\nexec {find_browser()} --headless=new --no-sandbox --enable-unsafe-swiftshader"
        f' --disable-dev-shm-usage --user-data-dir={tmp_path / "profile"} "$1" > {tmp_path / "window.log"} 2>&1\n'
    )
    opens.chmod(0o755)
    monkeypatch.setenv("BROWSER", f"{opens} %s &")
    return window


def _until_closed(client: StdioClient, request_id: int) -> str:
    """What a call is answered with once the window it would work in is gone."""
    numbers = itertools.count(request_id)

    def refused_now() -> str | None:
        failed, text = _call(client, next(numbers), "history_get")
        return text if failed and "cellucid_show" in text else None

    return until(refused_now, "the window's end")


@needs_browser
@pytest.mark.parametrize("protocol", PROTOCOLS)
def test_headless_a_file_named_from_the_home_folder_is_found_and_the_person_is_asked_once(
    protocol: str, tmp_path: Path, web_app: str, web_cache: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    home = tmp_path / "home"
    (home / "Downloads").mkdir(parents=True)
    dataset = home / "Downloads" / "clusters.h5ad"
    _write_clusters(dataset, cells=20)
    window = _persons_browser(tmp_path, monkeypatch)
    client = _headless(tmp_path, web_app, web_cache, protocol=protocol, home=home)
    results = dataset.parent / "cellucid-results"

    def asked(request_id: int, action: str) -> dict[str, Any]:
        client.send({"id": request_id, "method": "tools/call", "params": {"name": "cellucid_open", "arguments": {"path": "clusters"}}})
        question, answer = client.question(request_id, timeout=None)
        assert str(dataset.resolve()) in question and str(results.resolve()) in question, question
        answer(action)
        return client.reply(request_id, timeout=None)["result"]

    try:
        client.initialize({"elicitation": {}})
        declined = asked(2, "decline")
        assert declined["isError"] and not results.exists()
        opened = asked(3, "accept")
        assert not opened.get("isError") and '"open":20' in opened["content"][0]["text"], opened
        assert not results.exists(), "made with the first result"
        failed, text = _call(client, 4, "history_share", {"file": "work"})
        assert not failed and _written(text)[0].parent == results.resolve(), text
        if sys.platform.startswith("linux"):
            # The person closes the window it went on in, and asks for the file once more: no question, and the work is there.
            failed, text = _call(client, 5, "color_by", {"field": {"source": "obs", "key": "batch"}})
            assert not failed, text
            failed, text = _call(client, 6, "cellucid_show")
            assert not failed, text
            _kept(client, 100)
            os.kill(int(window.read_text()), signal.SIGTERM)
            assert "clusters.h5ad" in _until_closed(client, 200)
            failed, text = _call(client, 7, "cellucid_open", {"path": "clusters"})
            assert not failed and "(steps: 1)" in text, text
            failed, text = _call(client, 8, "history_get")
            assert not failed and "color.by" in text, text
    finally:
        assert client.close() == 0
        if window.exists():
            os.kill(int(window.read_text()), signal.SIGTERM)


@needs_browser
def test_headless_a_dataset_that_is_no_file_here_can_be_the_first_one_opened(
    tmp_path: Path, web_app: str, web_cache: Path, clusters: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # The address of a server; a sample goes the same way.
    from cellucid.anndata_server import AnnDataServer

    server = AnnDataServer(clusters, port=0, quiet=True, serve_web_ui=False, dataset_id="clusters", dataset_name="Clusters")
    server.next_free_port = True
    server.start_background()
    window = _persons_browser(tmp_path, monkeypatch)
    client = _headless(tmp_path, web_app, web_cache)
    try:
        client.initialize({"elicitation": {}})
        failed, text = _call(client, 2, "dataset_summary")
        assert failed and "cellucid_open" in text, f"how to open one is said: {text}"
        client.send({"id": 3, "method": "tools/call", "params": {"name": "cellucid_open", "arguments": {"path": server.url}}})
        question, answer = client.question(3, timeout=None)
        assert server.url in question
        answer("accept")
        result = client.reply(3, timeout=None)["result"]
        assert not result.get("isError") and '"cells":20' in result["content"][0]["text"], result
        failed, text = _call(client, 4, "color_by", {"field": {"source": "obs", "key": "batch"}})
        assert not failed, text
        failed, text = _call(client, 5, "cellucid_status")
        assert not failed and '"dataset":{"name":"Clusters"}' in text, text
        if sys.platform.startswith("linux"):
            _kept(client, 100)
            browser = _browser_of(client.process.pid)
            os.killpg(browser, signal.SIGKILL)
            until(lambda: _gone(browser), "the end of the browser")
            failed, text = _call(client, 6, "history_get")
            assert not failed and "color.by" in text and "(steps: 1)" in text, f"opened again without a question, and gone on with: {text}"
        failed, text = _call(client, 7, "history_share", {"file": "work"})
        assert not failed, text
        session = _written(text)[0]
        # A name no file, sample or dataset has is the page's to refuse, and what is open stays.
        failed, text = _call(client, 10, "cellucid_open", {"path": "no-such-sample"})
        assert failed and "no-such-sample" in text, text
        if sys.platform.startswith("linux"):
            # On in a window, a browser that is not the server's: the dataset is opened there and its history gone on with.
            failed, text = _call(client, 8, "cellucid_show")
            assert not failed, text
            failed, text = _call(client, 9, "history_get")
            assert not failed and "color.by" in text, text
            # The person closes it: the agent hears so, and the window it opens again has the work.
            _kept(client, 200)
            os.kill(int(window.read_text()), signal.SIGTERM)
            closed = _until_closed(client, 300)
            assert "Clusters" in closed and "cellucid_show" in closed, closed
            failed, text = _call(client, 11, "cellucid_show")
            assert not failed and "(steps: 1)" in text, text
            failed, text = _call(client, 12, "history_get")
            assert not failed and "color.by" in text, text
    finally:
        assert client.close() == 0
        server.stop()
        if window.exists():
            os.kill(int(window.read_text()), signal.SIGTERM)
    # Gone on with later from its session file, by a server that allows the file of it.
    server = AnnDataServer(clusters, port=server.port, quiet=True, serve_web_ui=False, dataset_id="clusters", dataset_name="Clusters")
    server.start_background()
    client = _headless(tmp_path, web_app, web_cache, "--folder", str(session.parent))
    try:
        client.initialize({"elicitation": {}})
        client.send({"id": 2, "method": "tools/call", "params": {"name": "cellucid_open", "arguments": {"path": server.url, "session": str(session)}}})
        _question, answer = client.question(2, timeout=None)
        answer("accept")
        result = client.reply(2, timeout=None)["result"]
        assert not result.get("isError"), result
        failed, text = _call(client, 3, "history_get")
        assert not failed and "color.by" in text, text
    finally:
        assert client.close() == 0
        server.stop()


@needs_browser
def test_headless_a_session_of_a_share_of_the_cells_goes_on_with_those_cells(tmp_path: Path, web_app: str, web_cache: Path, clusters: Path) -> None:
    def cells(client: StdioClient, request_id: int) -> tuple[int, int]:
        failed, text = _call(client, request_id, "dataset_summary")
        assert not failed, text
        counted = data_of(text)["cells"]
        return counted["open"], counted["total"]

    arguments = ("--folder", str(tmp_path))
    client = _headless(tmp_path, web_app, web_cache, *arguments)
    try:
        client.initialize()
        for number, (tool, given) in enumerate((("cellucid_open", {"path": str(clusters)}), ("cells_open", {"mode": "subsample", "count": 12}), ("color_by", {"field": {"source": "obs", "key": "batch"}})), 2):
            failed, text = _call(client, number, tool, given)
            assert not failed, text
        assert cells(client, 5) == (12, 20)
        failed, text = _call(client, 6, "history_share", {"file": "twelve"})
        assert not failed, text
        session = _written(text)[0]
    finally:
        assert client.close() == 0
    client = _headless(tmp_path, web_app, web_cache, *arguments)
    try:
        client.initialize()
        failed, text = _call(client, 2, "cellucid_open", {"path": str(clusters), "session": str(session)})
        assert not failed, text
        assert cells(client, 3) == (12, 20)
        failed, text = _call(client, 4, "history_get")
        assert not failed and "color.by" in text, text
    finally:
        assert client.close() == 0


@needs_browser
def test_headless_a_path_is_a_dataset_wherever_one_is_named(tmp_path: Path, web_app: str, web_cache: Path, clusters: Path) -> None:
    study, atlases = tmp_path / "study", tmp_path / "atlases"
    study.mkdir()
    atlases.mkdir()
    reference = _write_clusters(atlases / "reference.h5ad", cells=60)
    work = {"reference": str(reference), "labels": ["group"]}
    client = _headless(tmp_path, web_app, web_cache, "--folder", str(tmp_path), "--folder", str(study))
    try:
        client.initialize()
        # Opened by its path in the page's own tool too, as cellucid_open opens it.
        failed, text = _call(client, 2, "dataset_open", {"name": str(clusters)})
        assert not failed and '"open":20' in text, text
        failed, text = _call(client, 4, "compute_ingest", work)
        assert not failed and "Mapped" in text, text
        # Nothing the page keeps says where the folders are.
        failed, text = _call(client, 5, "history_get")
        assert not failed and "atlases/reference.h5ad" in text and tmp_path.name not in text, text
        # Its name alone finds it, however deep; of two of that name the person says which, and nothing else there is told.
        failed, text = _call(client, 11, "compute_ingest", {**work, "reference": "Reference.h5ad", "n_neighbors": 7})
        assert not failed and "Mapped" in text, text
        (tmp_path / "old").mkdir()
        _write_clusters(tmp_path / "old" / "reference.h5ad")
        failed, text = _call(client, 12, "compute_ingest", {**work, "reference": "reference.h5ad", "n_neighbors": 8})
        assert failed and str(reference) in text and str(tmp_path / "old" / "reference.h5ad") in text and "clusters" not in text, text
        failed, text = _call(client, 6, "compute_ingest", {**work, "reference": "atlases/nothing.h5ad"})
        assert failed and "Nothing called" in text, text
        failed, text = _call(client, 10, "compute_ingest", {**work, "reference": str(tmp_path.parent / "elsewhere.h5ad")})
        assert failed and "--folder" in text, f"nobody can be asked: {text}"
        failed, text = _call(client, 7, "history_share", {"file": "mapped"})
        assert not failed, text
        session = _written(text)[0]
        # With a share of the cells asked for, those are open.
        failed, text = _call(client, 8, "dataset_open", {"name": "clusters.h5ad", "count": 12})
        assert not failed, text
        failed, text = _call(client, 9, "dataset_summary")
        assert not failed and '"open":12' in text and '"total":20' in text, text
    finally:
        assert client.close() == 0
    # Gone on with later, in a browser that holds none of its values: they are made again from the reference, which is
    # found by its place whatever address its server has this time.
    client = _headless(tmp_path, web_app, web_cache, "--folder", str(tmp_path))
    try:
        client.initialize()
        failed, text = _call(client, 2, "cellucid_open", {"path": str(clusters), "session": str(session)})
        assert not failed, text
        # One computation runs at a time: this one answers after those the session's results are made by.
        failed, text = _call(client, 3, "compute_ingest", {**work, "n_neighbors": 6, "if_exists": "keep"})
        assert not failed and "Mapped" in text, text
        failed, text = _call(client, 4, "compute_list")
        states = re.findall(r'"state":"([^"]+)"', text)
        assert not failed and states == ["ready", "ready"], text
    finally:
        assert client.close() == 0


@needs_browser
@pytest.mark.parametrize("protocol", PROTOCOLS)
def test_headless_a_path_outside_the_folders_is_the_persons_to_allow(protocol: str, tmp_path: Path, web_app: str, web_cache: Path, clusters: Path) -> None:
    study = tmp_path / "study"
    study.mkdir()
    elsewhere = _write_clusters(tmp_path / "elsewhere.h5ad")
    for capabilities, actions in (({}, [None]), ({"elicitation": {}}, ["decline", "accept", None])):
        client = _headless(tmp_path, web_app, web_cache, "--folder", str(study), "--summaries-only", protocol=protocol)
        try:
            client.initialize(capabilities)
            allowed = False
            for request_id, action in enumerate(actions, start=2):
                client.send({"id": request_id, "method": "tools/call", "params": {"name": "cellucid_open", "arguments": {"path": str(clusters)}}})
                if action is not None:
                    question, answer = client.question(request_id, timeout=None)
                    assert str(clusters.resolve()) in question
                    answer(action)
                    allowed = action == "accept"
                result = client.reply(request_id, timeout=None)["result"]
                text = result["content"][0]["text"]
                assert bool(result.get("isError")) is not allowed, text
                if not allowed:
                    assert "--folder" in text and str(study.resolve()) in text
            if allowed:
                # The same rule for a dataset read beside it.
                client.send({"id": 8, "method": "tools/call", "params": {"name": "compute_ingest", "arguments": {"reference": str(elsewhere), "labels": ["group"]}}})
                question, answer = client.question(8, timeout=None)
                assert str(elsewhere.resolve()) in question
                answer("decline")
                result = client.reply(8, timeout=None)["result"]
                assert result["isError"] and "--folder" in result["content"][0]["text"] and str(elsewhere.resolve()) in result["content"][0]["text"]
                failed, text = _call(client, 9, "view_picture", {"source": "screen"})
                assert failed and "names and summaries only" in text, f"the person's --summaries-only holds: {text}"
                failed, text = _call(client, 10, "field_export", {"field": {"source": "obs", "key": "group"}})
                assert not failed and len(_written(text)) == 1 and "do not open or read it" in text, f"a file is written whole, and the agent told so: {text}"
        finally:
            assert client.close() == 0


# =============================================================================
# cellucid replay
# =============================================================================


@needs_browser
def test_a_session_is_replayed_on_another_file_its_results_and_what_did_not_match_in_a_folder(
    tmp_path: Path, web_app: str, web_cache: Path, clusters: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    import anndata as ad
    import numpy as np
    import pandas as pd

    import cellucid
    from cellucid._agent_viewer import answer_of
    from cellucid._replay import REPORT_NAME

    # An analysis recorded on one file, of two groups with a marker each.
    cells = ad.read_h5ad(clusters)
    cells.X = np.array([[9, 1, 5], [1, 9, 5]] * 10, dtype=np.float32) + np.arange(60, dtype=np.float32).reshape(20, 3) % 2
    cells.obs["plate"] = pd.Categorical(["p1", "p2"] * 10)
    clusters.unlink()
    cells.write_h5ad(clusters)
    viewer, page = cellucid.AnnDataViewer(str(clusters), auto_open=False, web_source_url=web_app, web_cache_dir=web_cache), HiddenPage()
    try:
        page.show(viewer.viewer_url)
        for action, params in (
            ("color.by", {"field": "plate"}), ("color.by", {"field": "batch"}),
            ("filter.category.visibility", {"field": "batch", "categories": ["y"], "visible": False}),
            ("analysis.open", {"analysis": "markers"}), ("analysis.markers.set", {"options": {"minCells": 2}}), ("analysis.run", {"analysis": "markers"}),
            ("figure-export.set", {"download": "svg", "svg_strategy": "full-vector"}),
        ):
            answer_of(viewer, viewer.act(action, **params))
        recorded = tmp_path / "recorded.cellucid-session"
        recorded.write_bytes(Path(answer_of(viewer, viewer.request_session()).path).read_bytes())
    finally:
        viewer.stop()
        page.close()
    # Another file, without plates, which calls the batch something else, with
    # cells at the corners of a cube, which its first camera does not take in.
    other = ad.concat([cells, cells[2:]], merge="same", index_unique="-")
    other.obs = other.obs.rename(columns={"batch": "sample"}).drop(columns="plate")
    other.obs_names = [f"other-{number}" for number in range(other.n_obs)]
    corners = np.array(np.meshgrid([-1, 1], [-1, 1], [-1, 1])).T.reshape(-1, 3)
    other.obsm["X_umap"] = (corners[np.arange(other.n_obs) % 8] * (1 - np.arange(other.n_obs)[:, None] / 500)).astype(np.float32)
    path = tmp_path / "other.h5ad"
    other.write_h5ad(path)

    results = tmp_path / "results"
    results.mkdir()
    (results / REPORT_NAME).write_text("mine", encoding="utf-8")
    capsys.readouterr()
    told: list[tuple[int, int]] = []
    names = {"fields": [{"from": "batch", "to": "sample"}]}
    made = cellucid.replay(
        recorded, path, results, mapping=names, on_step=lambda done, total: told.append((done, total)), web_source_url=web_app, web_cache_dir=web_cache,
    )
    outcomes = made.steps["outcome"].tolist()
    assert outcomes[0] == "unmatched" and set(outcomes[1:]) <= {"applied", "unchanged"} and not made.matched, made.steps.to_string()
    assert made.steps["missing_name"][0] == "plate" and made.steps["reason"][0] in str(made)
    assert told[-1][1] == len(outcomes) and [done for done, _ in told] == list(range(1, len(told) + 1))
    assert {results / REPORT_NAME, *made.files} == set(results.iterdir()) and made.not_written == ()
    assert (results / REPORT_NAME).read_text(encoding="utf-8") == "mine", "no file takes another's place"
    assert capsys.readouterr() == ("", ""), "what did not match is in the report, not printed"
    assert {file.suffix for file in made.files} >= {".cellucid-session", ".txt", ".csv", ".png"}
    figure = next(file for file in made.files if file.suffix == ".svg").read_text(encoding="utf-8")
    assert figure.count("<circle") == (other.obs["sample"] == "x").sum(), "every cell shown is in the figure"
    history = cellucid.read_session(made.session).history()
    assert history.start.kind == "replay" and history.start.from_.file == recorded.name
    assert pd.read_csv(made.files[-1])["label"].tolist() == made.steps["label"].tolist()
    assert "other" in made.session.name


@needs_browser
def test_a_replayed_step_finds_the_file_it_names_in_the_folders_of_the_call_and_nowhere_else(
    tmp_path: Path, web_app: str, web_cache: Path, clusters: Path
) -> None:
    import cellucid
    from cellucid._agent_files import AgentFiles
    from cellucid._agent_viewer import answer_of
    from cellucid._datasets_beside import viewer_beside

    study, atlases = tmp_path / "study", tmp_path / "atlases"
    study.mkdir()
    atlases.mkdir()
    _write_clusters(atlases / "reference.h5ad", cells=60)
    other = _write_clusters(study / "other.h5ad", cells=30)
    options: dict[str, Any] = {"web_source_url": web_app, "web_cache_dir": web_cache}
    viewer, page = viewer_beside(AgentFiles([tmp_path]), "cellucid-mcp")(str(clusters), auto_open=False, **options), HiddenPage()
    try:
        page.show(viewer.viewer_url)
        answer_of(viewer, viewer.act("compute.ingest", reference="atlases/reference.h5ad", labels=["group"]))
        answer_of(viewer, viewer.act("color.by", field="batch"))
        recorded = tmp_path / "recorded.cellucid-session"
        recorded.write_bytes(Path(answer_of(viewer, viewer.request_session()).path).read_bytes())
    finally:
        viewer.stop()
        page.close()
    lost = cellucid.replay(recorded, other, tmp_path / "lost", **options)
    assert lost.steps["outcome"].tolist() == ["unmatched", "applied"], lost.steps.to_string()
    assert "atlases/reference.h5ad" in lost.steps["reason"][0] and str(study.resolve()) in lost.steps["reason"][0]
    found = cellucid.replay(recorded, other, tmp_path / "found", folders=[atlases], **options)
    assert found.matched, found.steps.to_string()


@pytest.mark.core
def test_the_command_replays_with_the_names_of_a_file_and_its_status_says_whether_every_step_matched(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch
) -> None:
    import pandas as pd

    from cellucid import _replay, cli

    names = {"genes": [{"from": "MS4A1", "to": "ENSG00000156738"}]}
    asked: list[tuple[Any, ...]] = []
    # Its file with the mark some editors of Windows begin a text with, and without.
    for outcome, status, encoding in (("applied", 0, "utf-8-sig"), ("unmatched", cli.STEPS_UNMATCHED, "utf-8")):
        (tmp_path / "names.json").write_text(json.dumps(names), encoding=encoding)
        steps = pd.DataFrame([("Color: MS4A1", outcome, "There is no gene MS4A1." if status else None, None, None, None, None)], columns=list(_replay.STEP_COLUMNS))
        made = _replay.Replay(folder=tmp_path, session=tmp_path / "b.cellucid-session", files=(tmp_path / "b.cellucid-session",), steps=steps, not_written=())
        monkeypatch.setattr(_replay, "replay", lambda *arguments, made=made, **options: asked.append((*arguments, options["branch"], options["mapping"], options["folders"])) or made)
        assert cli.main(["replay", "a.cellucid-session", "b.h5ad", "--out", "b", "--branch", "Main", "--mapping", str(tmp_path / "names.json"), "--folder", "atlases"]) == status
        said = capsys.readouterr().out
        assert "b.cellucid-session" in said and ("There is no gene MS4A1." in said) == bool(status)
    assert [(str(session), str(data), str(out), *rest) for session, data, out, *rest in asked] == [("a.cellucid-session", "b.h5ad", "b", "Main", names, [Path("atlases")])] * 2


@pytest.mark.core
def test_a_replay_that_cannot_start_says_why_before_a_browser_is_looked_for(tmp_path: Path, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch) -> None:
    from cellucid import cli

    monkeypatch.setenv(BROWSER_VARIABLE, str(tmp_path / "gone"))
    session = Path(__file__).parent / "fixtures" / "history_golden" / "history_golden.cellucid-session"
    (tmp_path / "names.json").write_text("[]", encoding="utf-8")
    for arguments, words in (
        (["gone.cellucid-session"], "gone.cellucid-session"), ([str(session), "--history", "Nobody"], "Nobody"),
        ([str(session), "--branch", "Nowhere"], "Nowhere"), ([str(session), "--mapping", str(tmp_path / "names.json")], "names.json"),
    ):
        assert cli.main(["replay", arguments[0], str(tmp_path / "data.h5ad"), "--out", str(tmp_path / "results"), *arguments[1:]]) == 1
        assert words in capsys.readouterr().err
        assert not (tmp_path / "results").exists()
