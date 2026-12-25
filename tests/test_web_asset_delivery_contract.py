"""The web app on this computer: what a start fetches of it and keeps, and how a server sends it.

The address it comes from is a real one on this computer (``_web_site.py``,
which cellucid-r's tests use too), so what is asked, how often and over how
many connections is what is asserted.
"""

from __future__ import annotations

import errno
import gzip
import hashlib
import http.client
import itertools
import json
import os
import select
import socket
import sys
import threading
import time
from collections import Counter
from collections.abc import Iterator
from pathlib import Path
from unittest import mock

import pytest
from _refusals import refused
from _web_root import assert_shared_file
from _web_site import LIST, OFFLINE, WebSite, web_site

import cellucid
from cellucid import web_cache
from cellucid._viewer_channel import PROTOCOL_SCHEMA

#: Which answers carry the isolation headers, shared byte for byte with
#: cellucid-r, whose server answers the same requests the same way.
ISOLATION_CONFORMANCE = json.loads(
    (Path(__file__).parent / "fixtures" / "isolation_headers_conformance.json").read_text(encoding="utf-8")
)

#: A build: what the app needs with no network, and what only a page asks for.
BUILD = {
    "index.html": "<!doctype html><title>Cellucid</title>",
    "assets/app.0123.js": "export const build = 1;\n" * 50,
    "assets/app.0123.js.map": '{"version":3}',
    "assets/logo.png": b"\x89PNG as it is",
    "assets/main.css": "body { color: #123456; }\n",
}
NEEDED = ["assets/app.0123.js", "assets/logo.png", "assets/main.css"]


@pytest.fixture
def site(tmp_path: Path) -> Iterator[WebSite]:
    with web_site(tmp_path / "site") as published:
        published.publish(BUILD, offline=NEEDED)
        yield published


def _start(site: WebSite, folder: Path, *, force: bool = True) -> web_cache.WebBuild:
    """What a start does, with what it asked in ``site.asked``."""
    site.asked.clear()
    return web_cache.ensure_web_ui_cached(cache_dir=folder, source_url=site.url, force=force, show_progress=False)


def _digest(content: str | bytes) -> str:
    return hashlib.sha256(content if isinstance(content, bytes) else content.encode()).hexdigest()


def _names(folder: Path) -> set[str]:
    return {place.name for place in (folder / "files").iterdir()}


def _record(folder: Path) -> dict[str, object]:
    return json.loads((folder / "build.json").read_text(encoding="utf-8"))


def _anndata_server(**kwargs: object):
    import anndata as ad
    import numpy as np
    import pandas as pd

    from cellucid.anndata_server import AnnDataServer

    adata = ad.AnnData(
        X=np.ones((2, 1), dtype=np.float32),
        obs=pd.DataFrame(index=["cell-1", "cell-2"]),
        var=pd.DataFrame(index=["gene-1"]),
        obsm={"X_umap": np.zeros((2, 2), dtype=np.float32)},
    )
    return AnnDataServer(
        adata,
        dataset_name="Web assets",
        dataset_id="web-assets",
        port=0,
        **kwargs,
    )


# =============================================================================
# What a start fetches and keeps
# =============================================================================


def _a_day_older(folder: Path) -> None:
    """Every file of the folder as a start of two days ago wrote it."""
    for place in (folder / "files").iterdir():
        os.utime(place, (place.stat().st_mtime - 2 * 24 * 3600,) * 2)


@pytest.mark.core
def test_a_first_start_fetches_what_the_app_needs_with_no_network_compressed_and_over_kept_connections(site: WebSite, tmp_path: Path) -> None:
    build = _start(site, tmp_path / "web")
    # The list of files first, then what it names; no source map, which no page asked for.
    assert site.asked[:2] == [(LIST, 200), (OFFLINE, 200)]
    assert sorted(site.asked[2:]) == [(path, 200) for path in sorted([*NEEDED, "index.html"])]
    assert site.connections < len(site.asked), "a connection carries more than one file"
    assert (build.build_id, build.unreachable, build.downloaded_files) == ("build-1", None, 6)
    files, _ = site.files()
    assert build.downloaded_bytes < sum(len(files[path]) for path in [LIST, OFFLINE, "index.html", *NEEDED])
    # Kept under the digest of the content, as it came: compressed, but for the picture.
    assert _names(tmp_path / "web") == {
        _digest(files[LIST]), f"{_digest(files[OFFLINE])}.gz", _digest(BUILD["assets/logo.png"]),
        *(f"{_digest(BUILD[path])}.gz" for path in ("index.html", "assets/app.0123.js", "assets/main.css")),
    }
    for path in ("index.html", *NEEDED):
        file = build.file(path)
        assert file is not None and file.plain() == files[path], path
    assert build.file("assets/none.js") is None


@pytest.mark.core
def test_a_later_start_asks_one_question_and_fetches_nothing(site: WebSite, tmp_path: Path) -> None:
    _start(site, tmp_path / "web")
    again = _start(site, tmp_path / "web")
    assert site.asked == [(LIST, 304)]
    assert (again.build_id, again.unreachable, again.downloaded_files) == ("build-1", None, 0)


def test_a_new_build_fetches_what_changed_and_the_build_before_stays_until_the_next(site: WebSite, tmp_path: Path) -> None:
    folder = tmp_path / "web"
    _start(site, folder)
    first = _names(folder)
    site.publish({**BUILD, "assets/main.css": "body { color: red; }\n"}, build_id="build-2", offline=NEEDED)
    assert _start(site, folder).build_id == "build-2"
    assert sorted(path for path, _ in site.asked) == sorted([LIST, OFFLINE, "assets/main.css"])
    assert first < _names(folder), "a server that still runs may serve the build before"
    site.publish({**BUILD, "assets/main.css": "body { color: blue; }\n"}, build_id="build-3", offline=NEEDED)
    # What a download cut short left behind goes as well, once it is a day old; a file of a person never does.
    cut, running, own = (folder / "files" / name for name in (".0a1.part", ".0a2.part", "thesis.zip.part"))
    other = folder / "files" / f"{_digest('fetched by another start, which has not said so yet')}.gz"
    for place in (cut, own):
        place.write_bytes(b"half")
    _a_day_older(folder)
    for place in (running, other):
        place.write_bytes(b"half")
    _start(site, folder)
    left = _names(folder)
    assert f"{_digest(BUILD['assets/main.css'])}.gz" not in left and cut.name not in left
    assert {f"{_digest('body { color: red; }' + chr(10))}.gz", running.name, other.name, own.name} <= left


def test_two_starts_that_were_given_different_builds_each_leave_a_whole_one(site: WebSite, tmp_path: Path) -> None:
    folder = tmp_path / "web"
    _start(site, folder)
    _a_day_older(folder)
    missing = web_cache.WebBuild.missing

    def slowly(build: web_cache.WebBuild) -> list[web_cache.WebAsset]:
        """Between one start's first file and its last, another is given a newer build, and ends."""
        if build.build_id == "build-2" and not site.asked.count((LIST, 304)):
            site.publish({**BUILD, "assets/main.css": "body { color: blue; }"}, build_id="build-3", offline=NEEDED, missing=[])
            assert _start(site, folder).build_id == "build-3"
            site.publish(newer, build_id="build-2", offline=NEEDED)
            site.asked.append((LIST, 304))
        return missing(build)

    newer = {**BUILD, "index.html": "<title>2</title>"}
    site.publish(newer, build_id="build-2", offline=NEEDED)
    with mock.patch.object(web_cache.WebBuild, "missing", slowly):
        assert _start(site, folder).build_id == "build-2"
    assert _start(site, folder, force=False).build_id == "build-2"


def test_a_file_the_app_can_do_without_is_fetched_when_a_page_asks_for_it_and_kept(site: WebSite, tmp_path: Path) -> None:
    build = _start(site, tmp_path / "web")
    site.asked.clear()
    path = "assets/app.0123.js.map"
    for _ in range(2):
        file = build.file(path)
        assert file is not None and file.plain().decode() == BUILD[path]
    assert site.asked == [(path, 200)]
    again = _start(site, tmp_path / "web")
    assert again.file(path) is not None
    assert site.asked == [(LIST, 304)]


def test_a_running_server_keeps_its_build_whatever_a_later_start_brings_or_a_person_clears(site: WebSite, tmp_path: Path) -> None:
    build = _start(site, tmp_path / "web")
    site.publish({"index.html": "new", "assets/app.0123.js.map": "{}", "assets/logo.png": b"new"}, build_id="build-2", offline=[])
    _start(site, tmp_path / "web")
    web_cache.clear_web_cache(cache_dir=tmp_path / "web")
    for path in ("index.html", *NEEDED):
        file = build.file(path)
        assert file is not None and _digest(file.plain()) == _digest(BUILD[path]), path
    # What it never had, the address no longer has: said, never another build's file.
    with refused("web-file-missing"):
        build.file("assets/app.0123.js.map")


def test_whatever_goes_wrong_at_the_address_the_build_kept_from_it_is_served_and_the_reason_said(site: WebSite, tmp_path: Path) -> None:
    folder = tmp_path / "web"
    _start(site, folder)
    before = {place.name: place.read_bytes() for place in folder.rglob("*") if place.is_file()}
    newer = {**BUILD, "assets/main.css": "body {}"}
    for wrong in ({"wrong": ["assets/main.css"]}, {"missing": ["assets/main.css"]}, {"missing": [LIST]}):
        site.publish(newer, build_id="build-2", offline=NEEDED, **wrong)
        served = _start(site, folder)
        assert served.build_id == "build-1" and served.unreachable, wrong
        assert before.items() <= {place.name: place.read_bytes() for place in folder.rglob("*") if place.is_file()}.items()
    # With nothing kept there is nothing to serve; what came whole is not fetched again.
    site.publish(newer, build_id="build-2", offline=NEEDED, wrong=["assets/main.css"])
    with refused("web-app-not-published"):
        _start(site, tmp_path / "other")
    site.publish(newer, build_id="build-2", offline=NEEDED)
    assert _start(site, tmp_path / "other").build_id == "build-2"
    assert "assets/main.css" in dict(site.asked) and len(site.asked) < 6


#: The site in the minutes of a release: with the app of the release before it,
#: whose list says neither which protocol it speaks nor what it needs, with one
#: whose page speaks the protocol before this package's, and half replaced.
SITES_OF_A_RELEASE = {
    "the app of before 0.9.9": {"viewer_protocol": None, "missing": [OFFLINE]},
    "the app of a release before": {"viewer_protocol": PROTOCOL_SCHEMA - 1, "offline": NEEDED},
    "its new list beside old files": {"offline": NEEDED, "missing": [OFFLINE]},
    "a file that is still the old one": {"offline": NEEDED, "wrong": ["assets/main.css"]},
}


@pytest.mark.parametrize("before", SITES_OF_A_RELEASE.values(), ids=SITES_OF_A_RELEASE)
def test_a_package_that_is_out_before_its_web_app_says_so_and_the_next_start_works(
    site: WebSite, tmp_path: Path, before: dict[str, object]
) -> None:
    folder = tmp_path / "web"
    site.publish(BUILD, build_id="build-0", **before)
    server = _anndata_server(quiet=True, web_source_url=site.url, web_cache_dir=folder)
    with refused("web-app-not-published") as refusal:
        server.start_background()
    reason = str(refusal.value.__cause__)
    assert str(refusal.value) == web_cache.WEB_APP_NOT_PUBLISHED.format(version=cellucid.__version__, source=site.url, reason=reason)
    assert server.is_running() is False
    assert not (folder / "build.json").exists()
    site.publish(BUILD, build_id="build-1", offline=NEEDED, viewer_protocol=PROTOCOL_SCHEMA)
    build = _start(site, folder)
    assert (build.build_id, build.unreachable, build.unkept) == ("build-1", None, None)
    assert _start(site, folder, force=False).build_id == "build-1"


def test_a_kept_app_older_than_the_package_is_not_served_and_a_new_one_takes_its_place(site: WebSite, tmp_path: Path) -> None:
    folder = tmp_path / "web"
    with mock.patch("cellucid._viewer_channel.PROTOCOL_SCHEMA", PROTOCOL_SCHEMA - 1):
        site.publish(BUILD, build_id="build-0", offline=NEEDED, viewer_protocol=PROTOCOL_SCHEMA - 1)
        assert _start(site, folder).build_id == "build-0"
    with refused("web-inventory-older"):
        _start(site, folder, force=False)
    # The site has not moved yet; the package of the release before, which may share the folder, still finds its app there.
    with refused("web-app-not-published"):
        _start(site, folder)
    with mock.patch("cellucid._viewer_channel.PROTOCOL_SCHEMA", PROTOCOL_SCHEMA - 1):
        assert _start(site, folder, force=False).build_id == "build-0"
    site.publish({**BUILD, "index.html": "<title>1</title>"}, offline=NEEDED, viewer_protocol=PROTOCOL_SCHEMA)
    build = _start(site, folder)
    assert (build.build_id, build.unreachable) == ("build-1", None)


def test_with_no_network_the_kept_build_is_served_and_anything_less_says_what_is_missing(site: WebSite, tmp_path: Path) -> None:
    folder = tmp_path / "web"
    _start(site, folder)
    nowhere = "http://127.0.0.1:9"
    record = _record(folder)
    (folder / "build.json").write_text(json.dumps({**record, "source_url": nowhere}), encoding="utf-8")

    def offline(cache_dir: Path) -> web_cache.WebBuild:
        return web_cache.ensure_web_ui_cached(cache_dir=cache_dir, source_url=nowhere, show_progress=False)

    served = offline(folder)
    assert served.build_id == "build-1" and served.unreachable
    # What is not kept is not asked for either: a page gets its answer at once.
    with refused("web-file-missing"), mock.patch.object(web_cache, "_Source", side_effect=AssertionError("asked")):
        served.file("assets/app.0123.js.map")

    with refused("web-app-unavailable") as refusal:
        offline(tmp_path / "none")
    assert web_cache.WEB_APP_NOT_KEPT.format(cache_dir=tmp_path / "none") in str(refusal.value)
    assert str(refusal.value).endswith(web_cache.WEB_APP_CONNECT)
    # A file changed on the disk is another file.
    changed = "assets/main.css"
    (folder / "files" / f"{_digest(BUILD[changed])}.gz").write_bytes(gzip.compress(b"body { color: black }"))
    with refused("web-app-unavailable") as refusal:
        offline(folder)
    assert changed in str(refusal.value)


def test_an_address_that_forwards_is_refused_with_where_it_leads(site: WebSite, tmp_path: Path) -> None:
    there = "https://viewer.example"
    site.publish(BUILD, offline=NEEDED, moved=there)
    with refused("web-app-unavailable") as refusal:
        _start(site, tmp_path / "web")
    assert there in str(refusal.value)


@pytest.mark.skipif(sys.platform == "win32" or getattr(os, "geteuid", lambda: 1)() == 0, reason="Windows and root write into a folder without the right to")
def test_a_folder_that_cannot_be_written_to_or_read_stops_no_start(site: WebSite, tmp_path: Path) -> None:
    folder = tmp_path / "web"
    _start(site, folder)
    places = [folder, folder / "files"]
    # The build that is kept is served as ever, whatever tag its list has now.
    record = {**_record(folder), "etag": '"other"'}
    (folder / "build.json").write_text(json.dumps(record), encoding="utf-8")
    newer = {**BUILD, "assets/main.css": "body {}"}
    try:
        for place in places:
            place.chmod(0o500)
        same = _start(site, folder)
        assert (same.build_id, same.unreachable, same.unkept, same.downloaded_files) == ("build-1", None, None, 0)
        site.publish(newer, build_id="build-2", offline=NEEDED)
        build = _start(site, folder)
        # It is not the address that failed, so what a page asks for beside is fetched.
        assert (build.build_id, build.unreachable, build.unkept) == ("build-2", None, "Permission denied")
        for path in (*NEEDED, "assets/app.0123.js.map"):
            assert build.file(path) is not None, path
        empty = tmp_path / "empty"
        empty.mkdir(mode=0o500)
        assert _start(site, empty).unkept == "Permission denied"
    finally:
        for place in places:
            place.chmod(0o700)
    assert _start(site, folder, force=False).build_id == "build-1", "the record names a build the folder holds whole"
    # A file this account may not read is fetched like one that is not there.
    (folder / "files" / f"{_digest(BUILD['index.html'])}.gz").chmod(0)
    build = _start(site, folder)
    assert (build.build_id, build.unreachable, build.unkept) == ("build-2", None, None)
    assert "index.html" in dict(site.asked)


def test_a_disk_that_is_full_stops_no_start_and_the_next_one_goes_on(site: WebSite, tmp_path: Path) -> None:
    writing = web_cache._write_whole
    # Which files find no room is said by name: they are written side by side, so a count of those there differs from run to run.
    no_room = {"assets/app.0123.js", "assets/main.css"}
    refused_names = {_digest(BUILD[path]) for path in no_room}

    def full(target: Path, data: bytes) -> bool:
        if target.stem in refused_names:
            raise OSError(errno.ENOSPC, os.strerror(errno.ENOSPC), str(target))
        return writing(target, data)

    with mock.patch.object(web_cache, "_write_whole", full):
        build = _start(site, tmp_path / "web")
    assert (build.build_id, build.unreachable, build.unkept) == ("build-1", None, os.strerror(errno.ENOSPC))
    assert not (tmp_path / "web" / "build.json").exists()
    for path in ("index.html", *NEEDED):
        assert build.file(path) is not None, path
    again = _start(site, tmp_path / "web")
    assert again.unkept is None and again.downloaded_files == 1 + len(no_room) < build.downloaded_files
    assert {path for path, _status in site.asked} == {LIST, *no_room}
    assert (tmp_path / "web" / "build.json").exists()


def test_a_folder_with_another_programs_build_record_is_refused_and_left_as_it_is(site: WebSite, tmp_path: Path) -> None:
    (tmp_path / "build.json").write_text('{"name": "thesis"}', encoding="utf-8")
    for use in (lambda: _start(site, tmp_path), lambda: web_cache.clear_web_cache(cache_dir=tmp_path)):
        with refused("argument-cache-dir"):
            use()
    assert (tmp_path / "build.json").read_text(encoding="utf-8") == '{"name": "thesis"}' and site.asked == []


def test_a_damaged_file_is_fetched_again(site: WebSite, tmp_path: Path) -> None:
    folder = tmp_path / "web"
    _start(site, folder)
    place = folder / "files" / f"{_digest(BUILD['assets/main.css'])}.gz"
    whole = place.read_bytes()
    for damaged in (whole[:-5], whole + b"more", b"", gzip.compress(b"x" * 10_000_000)):
        place.write_bytes(damaged)
        build = _start(site, folder)
        assert build.unreachable is None and place.read_bytes() == whole
        assert site.asked == [(LIST, 200), ("assets/main.css", 200)]


@pytest.mark.parametrize(
    ("code", "change"),
    [
        ("web-cache-missing", lambda folder, record: (folder / "build.json").unlink()),
        ("web-cache-files", lambda folder, record: (folder / "files" / record["inventory"]).unlink()),
        ("web-cache-files", lambda folder, record: (folder / "files" / f"{_digest(BUILD['index.html'])}.gz").unlink()),
        ("web-cache-record", lambda folder, record: (folder / "build.json").write_text("{")),
        ("web-cache-record", lambda folder, record: (folder / "build.json").write_text(json.dumps({**record, "version": 2}))),
        ("web-cache-record", lambda folder, record: (folder / "build.json").write_text(json.dumps({**record, "inventory": "../x"}))),
        ("web-cache-source-other", lambda folder, record: (folder / "build.json").write_text(json.dumps({**record, "source_url": "https://viewer.example"}))),
    ],
)
def test_asked_for_what_is_kept_a_start_says_what_is_wrong_with_it_and_asks_the_address_nothing(
    site: WebSite, tmp_path: Path, code: str, change
) -> None:
    folder = tmp_path / "web"
    _start(site, folder)
    assert _start(site, folder, force=False).build_id == "build-1"
    change(folder, _record(folder))
    with refused(code):
        _start(site, folder, force=False)
    assert site.asked == []
    # A start that may ask mends it.
    assert _start(site, folder).unreachable is None
    assert _start(site, folder, force=False).build_id == "build-1"


def test_two_starts_at_once_leave_one_whole_copy(site: WebSite, tmp_path: Path) -> None:
    built: list[web_cache.WebBuild] = []
    starts = [
        threading.Thread(target=lambda: built.append(web_cache.ensure_web_ui_cached(cache_dir=tmp_path / "web", source_url=site.url, show_progress=False)))
        for _ in range(4)
    ]
    for start in starts:
        start.start()
    for start in starts:
        start.join()
    assert [build.unreachable for build in built] == [None] * 4
    assert _start(site, tmp_path / "web", force=False).build_id == "build-1"
    assert not [name for name in _names(tmp_path / "web") if name.endswith(".part")]


def test_a_file_another_start_reads_is_neither_replaced_nor_removed_and_no_start_fails_for_it(site: WebSite, tmp_path: Path) -> None:
    """Windows moves no file over one that is open, and removes none."""
    folder = tmp_path / "web"
    _start(site, folder)
    replace, unlink = os.replace, os.unlink

    def as_windows(source: Path, target: Path) -> None:
        if Path(target).exists():
            raise PermissionError(13, "The process cannot access the file because it is being used by another process", str(target))
        replace(source, target)

    def held(path: str) -> None:
        if not str(path).endswith(".part"):
            raise PermissionError(13, "used by another process", str(path))
        unlink(path)

    for number in (2, 3):
        site.publish({**BUILD, "index.html": f"<title>{number}</title>"}, build_id=f"build-{number}", offline=NEEDED)
        with mock.patch.object(web_cache.os, "replace", as_windows), mock.patch.object(web_cache.os, "unlink", held):
            build = _start(site, folder)
        assert (build.build_id, build.unreachable) == (f"build-{number}", None)
    assert _start(site, folder).build_id == "build-3"
    assert _start(site, folder, force=False).build_id == "build-3"


def test_a_connection_the_host_closed_is_opened_again(site: WebSite, tmp_path: Path) -> None:
    site.publish(BUILD, offline=NEEDED, requests_a_connection=2)
    assert _start(site, tmp_path / "web").unreachable is None
    assert site.connections >= 3


def test_a_source_that_compresses_nothing_is_kept_as_it_comes(site: WebSite, tmp_path: Path) -> None:
    site.publish(BUILD, offline=NEEDED, gzip=False)
    build = _start(site, tmp_path / "web")
    assert not [name for name in _names(tmp_path / "web") if name.endswith(".gz")]
    file = build.file("index.html")
    assert file is not None and not file.gzipped and file.data == file.plain()


class _Clock:
    """The time of a start, in place of the computer's: it goes by what the start waits while the line stands still, and
    by nothing else. A busy computer that holds the site or the start up is no silent line, however long it does.

    ``files``, for a line that comes back when it is asked again: the clock stops once each of so many files has come or
    was given up, so what the site takes to hear that it is asked again is on no clock."""

    def __init__(self, site: WebSite, monkeypatch: pytest.MonkeyPatch, files: int | None = None) -> None:
        self._site, self._files = site, files
        self._waited, self._ended, self._one_at_a_time = 0.0, 0, threading.Lock()
        file, silent, connect = web_cache._Source.file, web_cache._Source._silent, socket.create_connection

        def came(source: web_cache._Source, asset: web_cache.WebAsset) -> web_cache.WebFile:
            found = file(source, asset)
            self._one_ended()
            return found

        def given_up(source: web_cache._Source) -> TimeoutError:
            self._one_ended()
            return silent(source)

        def connected(address: tuple[str, int], timeout: float, source_address: None = None) -> _Line:
            line = _Line(fileno=connect(address, None, source_address).detach())
            line.settimeout(timeout)
            line.clock = self
            return line

        monkeypatch.setattr(web_cache, "time", self)
        monkeypatch.setattr(web_cache._Source, "file", came)
        monkeypatch.setattr(web_cache._Source, "_silent", given_up)
        monkeypatch.setattr(socket, "create_connection", connected)

    def __getattr__(self, name: str) -> object:
        return getattr(time, name)

    def _one_ended(self) -> None:
        with self._one_at_a_time:
            self._ended += 1

    def monotonic(self) -> float:
        return self._waited

    def sleep(self, seconds: float) -> None:
        time.sleep(seconds)
        with self._one_at_a_time:
            if self._site.still and (self._files is None or self._ended < self._files):
                self._waited += seconds


class _Line(socket.socket):
    """A connection that waits for the site on a start's clock."""

    clock: _Clock

    def recv_into(self, *args: object) -> int:
        begun = self.clock.monotonic()
        while not select.select([self], [], [], 0)[0]:
            if self.clock.monotonic() - begun >= self.gettimeout():
                raise TimeoutError("timed out")
            self.clock.sleep(0.005)
        return super().recv_into(*args)


# What the line brings before it stands still or is cut: the two lists, and one file of the four that follow.
@pytest.mark.parametrize("shown", [True, False])
def test_a_line_that_stands_still_and_comes_back_is_used(
    site: WebSite, tmp_path: Path, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch, shown: bool
) -> None:
    site.publish(BUILD, offline=NEEDED, still=3, back=True)
    _Clock(site, monkeypatch, files=len([OFFLINE, "index.html", *NEEDED]))
    # What comes is written among what is told, each whole: a busy computer may read it late, and the wait begins anew.
    came, tell, one_at_a_time = web_cache._Source._came, web_cache._Source._tell, threading.Lock()

    def written(source: web_cache._Source, path: str, size: int) -> None:
        with one_at_a_time:
            came(source, path, size)
            print("came")

    def told(source: web_cache._Source) -> None:
        with one_at_a_time:
            tell(source)

    monkeypatch.setattr(web_cache._Source, "_came", written)
    monkeypatch.setattr(web_cache._Source, "_tell", told)
    build = web_cache.ensure_web_ui_cached(cache_dir=tmp_path / "web", source_url=site.url, show_progress=shown, timeout=0.6)
    assert (build.build_id, build.unreachable, build.downloaded_files) == ("build-1", None, 6)
    # What had stopped was asked for again, and what was here was not.
    times = [sum(path == asked for asked, _ in site.asked) for path in (LIST, OFFLINE, "index.html", *NEEDED)]
    assert times[:2] == [1, 1] and 2 in times[2:]
    # The person is told once of a standstill that it waits, not again before something came; a quiet start says nothing.
    said = [line.strip() for line in capsys.readouterr().out.splitlines()]
    waiting = web_cache.WEB_APP_WAITING.format(source=site.url, seconds="0.2")
    assert (waiting in said) == shown
    assert (waiting, waiting) not in itertools.pairwise(line for line in said if line in ("came", waiting))
    assert shown or set(said) == {"came"}


@pytest.mark.parametrize(
    "line", [{"still": 3}, {"cut": {"assets/app.0123.js": 20}}], ids=["silent for good", "always cut at one place"]
)
def test_a_line_that_brings_nothing_more_ends_the_start_and_the_next_one_goes_on(
    site: WebSite, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, line: dict[str, object]
) -> None:
    folder = tmp_path / "web"
    _Clock(site, monkeypatch)
    site.publish(BUILD, offline=NEEDED, **line)
    with refused("web-app-unavailable") as refusal:
        web_cache.ensure_web_ui_cached(cache_dir=folder, source_url=site.url, show_progress=False, timeout=0.6)
    # Said as it is: what is here, and that a start goes on from it. The computer is connected.
    here = sum((folder / "files" / f"{_digest(site.files()[0][path])}{end}").exists() for path in (OFFLINE, "index.html", *NEEDED) for end in ("", ".gz"))
    assert 0 < here < 5
    # Every round but the last brought a file, or more of one than those before it.
    assert max(Counter(path for path, _ in site.asked).values()) <= here + 2
    said = str(refusal.value)
    assert web_cache.WEB_APP_PART_KEPT.format(cache_dir=folder, files=here, all=5) in said
    assert said.endswith(web_cache.WEB_APP_GO_ON)
    with refused("web-app-unavailable") as refusal:
        web_cache.ensure_web_ui_cached(cache_dir=folder, source_url="http://127.0.0.1:9", show_progress=False)
    assert web_cache.WEB_APP_SOME_KEPT.format(cache_dir=folder) in str(refusal.value)
    assert str(refusal.value).endswith(web_cache.WEB_APP_CONNECT)
    site.publish(BUILD, offline=NEEDED)
    assert _start(site, folder).downloaded_files == 1 + 5 - here
    # A source that answers, and has no app: no word of a connection.
    site.publish(BUILD, offline=NEEDED, missing=[LIST])
    with refused("web-app-unavailable") as refusal:
        _start(site, tmp_path / "other")
    assert str(refusal.value).endswith(web_cache.WEB_APP_TRY_AGAIN)


def test_an_address_elsewhere_is_asked_through_the_proxy_the_environment_names(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    asked: list[bytes] = []
    with socket.create_server(("127.0.0.1", 0)) as proxy:

        def answer() -> None:
            connection, _ = proxy.accept()
            with connection:
                asked.append(connection.recv(4096))
                connection.sendall(b"HTTP/1.1 407 Proxy Authentication Required\r\n\r\n")

        waiting = threading.Thread(target=answer, daemon=True)
        waiting.start()
        monkeypatch.setenv("https_proxy", f"http://ann:s%20t@127.0.0.1:{proxy.getsockname()[1]}")
        monkeypatch.delenv("no_proxy", raising=False)
        monkeypatch.delenv("NO_PROXY", raising=False)
        with refused("web-app-unavailable"):
            web_cache.ensure_web_ui_cached(cache_dir=tmp_path / "web", source_url="https://viewer.example", show_progress=False)
        waiting.join(10)
    assert asked[0].startswith(b"CONNECT viewer.example:443 ")
    assert b"Proxy-Authorization: Basic YW5uOnMgdA==\r\n" in asked[0]


# =============================================================================
# The list of a build's files
# =============================================================================


@pytest.mark.parametrize(
    ("code", "change"),
    [
        ("web-inventory-record", lambda value: value.pop("version")),
        ("web-inventory-version", lambda value: value.update(version=2)),
        ("web-inventory-record", lambda value: value.update(version=True)),
        ("web-inventory-record", lambda value: value.update(build_id="")),
        ("web-inventory-record", lambda value: value.pop("pages_without_isolation_headers")),
        ("web-inventory-record", lambda value: value.update(assets={})),
        ("web-inventory-record", lambda value: value["assets"][0].update(sha256="A" * 64)),
        ("web-inventory-record", lambda value: value["assets"][0].update(bytes=-1)),
        ("web-inventory-record", lambda value: value["assets"][0].update(content_type="text/css\r\nX: y")),
        ("web-inventory-path", lambda value: value["assets"][0].update(path="/assets/main.css")),
        ("web-inventory-path", lambda value: value["assets"][0].update(path="assets/../main.css")),
        ("web-inventory-path", lambda value: value["assets"][0].update(path="assets/a b.css")),
        ("web-inventory-path", lambda value: value["assets"].append(value["assets"][0])),
        ("web-inventory-path", lambda value: value["assets"].append("index.html")),
        ("web-inventory-needs", lambda value: value.update(assets=[each for each in value["assets"] if each["path"] != "index.html"])),
        ("web-inventory-needs", lambda value: value.update(assets=[each for each in value["assets"] if each["path"] != OFFLINE])),
        ("web-inventory-pages", lambda value: value.update(pages_without_isolation_headers=["assets/none.html"])),
        ("web-inventory-pages", lambda value: value.update(pages_without_isolation_headers=["assets/main.css"])),
        ("web-inventory-pages", lambda value: value.update(pages_without_isolation_headers=[7])),
    ],
)
def test_a_list_of_files_that_is_none_is_refused(site: WebSite, code: str, change) -> None:
    listed = json.loads(site.files()[0][LIST])
    change(listed)
    with refused(code):
        web_cache._served_inventory(json.dumps(listed).encode())


def test_a_list_of_files_may_say_more_than_this_package_knows(site: WebSite) -> None:
    listed = json.loads(site.files()[0][LIST])
    known = web_cache.parse_web_inventory(json.dumps(listed).encode())
    listed["later"] = {"new": True}
    listed["assets"][0]["later"] = 1
    assert web_cache.parse_web_inventory(json.dumps(listed).encode()) == known
    for no_list in (b"<!doctype html>", b"[" * 200_000):
        with refused("web-inventory-json"):
            web_cache.parse_web_inventory(no_list)


@pytest.mark.parametrize("offline", ["{}", '["assets/none.js"]', "[7]", "no json"])
def test_the_files_needed_with_no_network_are_files_of_the_build(site: WebSite, offline: str) -> None:
    listed = web_cache.parse_web_inventory(site.files()[0][LIST])
    if offline == "{}":
        assert {asset.path for asset in web_cache._needed(listed, b"{}")} == {"index.html", OFFLINE}
        return
    with refused("web-inventory-needs"):
        web_cache._needed(listed, offline.encode())


@pytest.mark.core
def test_cellucid_r_keeps_the_same_folder_and_is_tested_against_the_same_site(site: WebSite, tmp_path: Path) -> None:
    """Each package reads what the other wrote: the names in the folder and the
    record are the fixture's, which cellucid-r's tests hold its own folder to."""
    assert_shared_file("tests/_web_site.py", "tests/testthat/python/web_site.py", repository="cellucid-r")
    assert_shared_file("tests/fixtures/web_app_kept.json", "tests/testthat/fixtures/web_app_kept.json", repository="cellucid-r")
    fixture = json.loads((Path(__file__).parent / "fixtures" / "web_app_kept.json").read_text(encoding="utf-8"))
    for number, build in enumerate(fixture["builds"]):
        site.publish(build["files"], **build["site"])
        if number:
            _a_day_older(tmp_path / "web")
        _start(site, tmp_path / "web")
        record = _record(tmp_path / "web")
        assert record.pop("source_url") == site.url, number
        assert record == build["record"], number
        assert _names(tmp_path / "web") == set(build["kept"]), number
    # A folder written by the other package.
    given = tmp_path / "given"
    (given / "files").mkdir(parents=True)
    contents = {**build["files"], **{path: site.files()[0][path] for path in (LIST, OFFLINE)}}
    for content in contents.values():
        data = content if isinstance(content, bytes) else content.encode()
        name = _digest(data)
        zipped = f"{name}.gz" in build["kept"]
        if zipped or name in build["kept"]:
            (given / "files" / (f"{name}.gz" if zipped else name)).write_bytes(gzip.compress(data) if zipped else data)
    (given / "build.json").write_text(json.dumps({**build["record"], "source_url": site.url}), encoding="utf-8")
    assert _start(site, given, force=False).build_id == build["site"]["build_id"]


# =============================================================================
# The address
# =============================================================================


def test_a_slash_at_the_end_of_the_source_url_changes_nothing() -> None:
    from cellucid.web_cache import _require_source_url

    assert _require_source_url("https://viewer.example/") == "https://viewer.example"
    assert _require_source_url("https://viewer.example/app//") == "https://viewer.example/app"
    for nothing in ("https://", "/", ""):
        with refused("argument-web-source-url"):
            _require_source_url(nothing)


@pytest.mark.parametrize(
    "source_url",
    [
        "http://viewer.example",
        "http://viewer.example:8080",
        "http://app.cellucid.com",
        "http://192.168.1.10:4173",
        "http://0.0.0.0:4173",
        # Neither of these is loopback; only an exact match may be exempt.
        "http://localhost.viewer.example",
        "http://127.0.0.1.viewer.example",
        # Integer-encoded 127.0.0.1: not a recognized literal, so not exempt.
        "http://2130706433",
    ],
)
def test_plaintext_http_web_source_is_refused_for_non_loopback_hosts(
    source_url: str,
    tmp_path: Path,
) -> None:
    """The unpinned inventory carries the hashes, so http off-machine is rewritable.

    Every asset is SHA-256 verified against ``cellucid-web-assets.json``, but
    that inventory is fetched from the same origin with nothing pinning it. Over
    plaintext HTTP an on-path attacker serves its own assets *and* its own
    hashes, verification passes, and the result is executed as the viewer UI.
    """
    from cellucid.web_cache import ensure_web_ui_cached

    with refused("argument-web-source-url-plain-http"):
        ensure_web_ui_cached(
            cache_dir=tmp_path / "cache",
            source_url=source_url,
            show_progress=False,
        )


@pytest.mark.parametrize(
    "source_url",
    [
        "http://127.0.0.1:4173",
        "http://127.0.0.1",
        "http://127.1.2.3:9000",
        "http://localhost:4173",
        "http://LOCALHOST:4173",
        "http://[::1]:4173",
        "https://viewer.example",
        "https://app.cellucid.com",
    ],
)
def test_loopback_http_and_any_https_web_source_stay_accepted(source_url: str) -> None:
    """Serving a locally built web app over loopback is a documented path.

    ``docs/user_guide/web_app/b_data_loading/04_server_tutorial.md`` pins
    ``--web-source-url http://127.0.0.1:4173`` for a build from the checked-out
    repository. Loopback traffic never leaves the machine, so there is no
    on-path position for an attacker to occupy.
    """
    from cellucid.web_cache import _require_source_url

    assert _require_source_url(source_url) == source_url


# =============================================================================
# The server
# =============================================================================


def _conformance_site(site: WebSite) -> None:
    """The web build the isolation conformance describes."""
    build = ISOLATION_CONFORMANCE["build"]
    site.publish({path: f"{path}\n" for path in build["files"]}, pages=build["pagesWithoutIsolationHeaders"], offline=list(build["files"]))


def _serving_the_conformance_build(site: WebSite, tmp_path: Path):
    """A server of one small dataset beside the conformance's web build (not started)."""
    _conformance_site(site)
    return _anndata_server(host="127.0.0.1", quiet=True, web_source_url=site.url, web_cache_dir=tmp_path / "web")


def _answer(server, method: str, path: str, headers: dict[str, str] | None = None):
    """One request to a started server: its status and its headers, as sent."""
    host, port = server._server.server_address
    connection = http.client.HTTPConnection(host, port, timeout=10)
    try:
        connection.request(method, path, headers=headers or {})
        response = connection.getresponse()
        response.read()
        return response.status, response.getheaders()
    finally:
        connection.close()


def _isolation_headers_sent(headers: list[tuple[str, str]]) -> dict[str, list[str]]:
    """Every value each isolation header was sent with, by its name; a header not sent is absent."""
    sent: dict[str, list[str]] = {}
    for name in ISOLATION_CONFORMANCE["isolationHeaders"]:
        values = [value for key, value in headers if key.lower() == name.lower()]
        if values:
            sent[name] = values
    return sent


@pytest.mark.core
def test_cellucid_r_holds_the_same_isolation_headers_conformance() -> None:
    assert_shared_file(
        "tests/fixtures/isolation_headers_conformance.json",
        "tests/testthat/fixtures/isolation_headers_conformance.json",
        repository="cellucid-r",
    )


@pytest.mark.core
def test_the_isolation_headers_are_the_ones_the_server_sends() -> None:
    from cellucid._server_base import ISOLATION_HEADERS

    assert dict(ISOLATION_HEADERS) == ISOLATION_CONFORMANCE["isolationHeaders"]


@pytest.mark.core
def test_every_answer_of_the_web_app_carries_the_isolation_headers_and_no_other_does(site: WebSite, tmp_path: Path) -> None:
    """The shared table, case by case: every kind of answer to a path of the
    web app (the page, a script, any other file, a ``HEAD``, an error) carries
    the three headers, the page the inventory lists none, and the server's own
    routes none, read by whichever origin CORS allows."""
    expected_headers = {name: [value] for name, value in ISOLATION_CONFORMANCE["isolationHeaders"].items()}
    servers = {
        True: _serving_the_conformance_build(site, tmp_path),
        False: _anndata_server(host="127.0.0.1", quiet=True, serve_web_ui=False),
    }
    differences: list[str] = []
    try:
        for server in servers.values():
            server.start_background()
        for case in ISOLATION_CONFORMANCE["cases"]:
            server = servers[case["serveWebUi"]]
            store = "/" + server._datasets_document()["datasets"][0]["anndata"]["file"]["url"]
            status, headers = _answer(
                server, case["method"], case["path"].replace("{store}", store), case["requestHeaders"]
            )
            answered = {
                "status": status,
                "isolation": _isolation_headers_sent(headers),
                "allowOrigin": dict(headers).get("Access-Control-Allow-Origin"),
            }
            expected = {
                "status": case["status"],
                "isolation": expected_headers if case["isolated"] else {},
                "allowOrigin": case["allowOrigin"],
            }
            if answered != expected:
                served = "beside the web app" if case["serveWebUi"] else "without the web app"
                differences.append(
                    f"{case['about']} ({case['method']} {case['path']}, {served}): {answered}, expected {expected}"
                )
    finally:
        for server in servers.values():
            server.stop()
    assert not differences, "\n".join(differences)


def test_the_channel_upgrade_and_a_widgets_answers_carry_no_isolation_headers(site: WebSite, tmp_path: Path) -> None:
    """No embedder policy checks a WebSocket, and a widget's page reads the
    dataset through the kernel: neither answer is the web app's."""
    server = _serving_the_conformance_build(site, tmp_path)
    server.start_background()
    try:
        host, port = server._server.server_address
        with socket.create_connection((host, port), timeout=10) as client:
            client.sendall(
                (
                    "GET /_cellucid/ws HTTP/1.1\r\n"
                    f"Host: {host}:{port}\r\n"
                    "Upgrade: websocket\r\nConnection: Upgrade\r\n"
                    "Sec-WebSocket-Key: dGhlIHNhbXBsZSBub25jZQ==\r\nSec-WebSocket-Version: 13\r\n"
                    f"Origin: http://{host}:{port}\r\n\r\n"
                ).encode("ascii")
            )
            head = b""
            while b"\r\n\r\n" not in head:
                received = client.recv(4096)
                assert received, "the server closed the connection before answering the upgrade"
                head += received
        upgrade = head.split(b"\r\n\r\n", 1)[0].decode("ascii").lower()
        assert upgrade.startswith("http/1.1 101 ")
        assert "cross-origin-" not in upgrade

        for path in ("_cellucid/health", "_cellucid/datasets", "nothing"):
            _status, headers, _body = server.answer_request("GET", path, None)
            assert not {name.lower() for name in headers} & {
                name.lower() for name in ISOLATION_CONFORMANCE["isolationHeaders"]
            }
    finally:
        server.stop()


def test_a_file_goes_to_the_browser_as_it_came_under_the_tag_of_its_content(site: WebSite, tmp_path: Path) -> None:
    server = _anndata_server(host="127.0.0.1", quiet=True, web_source_url=site.url, web_cache_dir=tmp_path / "web")
    server.start_background()
    try:
        host, port = server._server.server_address

        def ask(path: str, method: str = "GET", **headers: str) -> tuple[int, dict[str, str], bytes]:
            connection = http.client.HTTPConnection(host, port, timeout=10)
            try:
                connection.request(method, path, headers={name.replace("_", "-"): value for name, value in headers.items()})
                response = connection.getresponse()
                return response.status, dict(response.getheaders()), response.read()
            finally:
                connection.close()

        content = str(BUILD["assets/app.0123.js"]).encode()
        status, zipped, body = ask("/assets/app.0123.js", Accept_Encoding="gzip, deflate, br")
        assert (status, zipped["Content-Encoding"], gzip.decompress(body)) == (200, "gzip", content)
        assert int(zipped["Content-Length"]) == len(body) < len(content) and zipped["Content-Type"] == "text/javascript; charset=utf-8"
        # A client that takes no gzip gets the file as it reads, under another tag.
        status, plain, body = ask("/assets/app.0123.js", Accept_Encoding="identity")
        assert (status, plain.get("Content-Encoding"), body) == (200, None, content)
        assert plain["ETag"] != zipped["ETag"]
        # A page loaded again is sent nothing it holds, and a HEAD nothing at all.
        for headers in ({"Accept_Encoding": "gzip", "If_None_Match": zipped["ETag"]}, {"Accept_Encoding": "identity", "If_None_Match": plain["ETag"]}):
            status, answered, body = ask("/assets/app.0123.js", **headers)
            assert (status, body, answered["Vary"]) == (304, b"", "Accept-Encoding") and "Content-Encoding" not in answered
        for taken, answered in (("br, gzip;q=0.5", True), ("gzip;q=0, identity", False), ("gzip; q=0.00", False), ("GZIP", True)):
            assert ("Content-Encoding" in ask("/assets/app.0123.js", Accept_Encoding=taken)[1]) is answered, taken
        status, answered, body = ask("/assets/app.0123.js", "HEAD", Accept_Encoding="gzip")
        assert (status, answered["Content-Length"], body) == (200, zipped["Content-Length"], b"")
        assert ask("/assets/logo.png", Accept_Encoding="gzip")[2] == BUILD["assets/logo.png"]
        # The page at both its addresses, whatever its query says.
        for path in ("/", "/index.html", "/?viewer=true&viewerId=viewer-1&viewerToken=secret-1"):
            assert ask(path)[2].decode() == BUILD["index.html"], path
        for path in ("/assets/none.js", f"/{LIST}"):
            assert ask(path)[0] == 404, path
        # A file that can no longer be had is an answer that says so.
        site.publish({**BUILD, "assets/app.0123.js.map": "{}"}, build_id="build-2", offline=NEEDED)
        status, _, body = ask("/assets/app.0123.js.map")
        assert status == 503 and b"Start the viewer again" in body
    finally:
        server.stop()


def test_a_running_server_answers_by_the_build_it_started_with(site: WebSite, tmp_path: Path) -> None:
    server = _serving_the_conformance_build(site, tmp_path)
    server.start_background()
    isolated = {name: [value] for name, value in ISOLATION_CONFORMANCE["isolationHeaders"].items()}
    listed, other = "/assets/auth/google.html", "/assets/auth/callback.html"
    try:
        site.publish({**site.files()[0], other[1:]: "new"}, build_id="build-2", pages=[other[1:], "index.html"], offline=[])
        web_cache.ensure_web_ui_cached(cache_dir=tmp_path / "web", source_url=site.url, show_progress=False)
        assert _isolation_headers_sent(_answer(server, "GET", listed)[1]) == {}
        for path in (other, "/"):
            assert _isolation_headers_sent(_answer(server, "GET", path)[1]) == isolated, path
    finally:
        server.stop()


def test_a_start_that_cannot_have_the_app_leaves_no_server(tmp_path: Path) -> None:
    server = _anndata_server(quiet=True, web_source_url="http://127.0.0.1:9", web_cache_dir=tmp_path / "web")
    with refused("web-app-unavailable"):
        server.start_background()
    assert server._server is None
    assert server.is_running() is False


def test_a_server_says_which_copy_it_serves_and_a_kept_one_even_when_quiet(
    site: WebSite, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    printed: list[str] = []
    for name in ("cellucid.anndata_server.console_print", "cellucid._server_base.console_print"):
        monkeypatch.setattr(name, lambda *values, **_: printed.append(" ".join(map(str, values))))

    def said(**options: object) -> str:
        printed.clear()
        server = _anndata_server(host="127.0.0.1", web_source_url=site.url, web_cache_dir=tmp_path / "web", **options)
        server.start_background()
        server.stop()
        return "\n".join(printed)

    told = said(quiet=False)
    assert f"checking the copy of {site.url}" in told and "Web app ready" in told
    assert said(quiet=True) == ""
    site.publish(BUILD, build_id="build-2", offline=NEEDED, missing=[LIST])
    reason = f"{site.url}/{LIST} answered HTTP 404 Not Found"
    assert web_cache.WEB_APP_KEPT_NOTICE.format(source=site.url, reason=reason, build_id="build-1") in said(quiet=True)
    site.publish(BUILD, build_id="build-3", offline=NEEDED)
    monkeypatch.setattr(web_cache, "_write_whole", mock.Mock(side_effect=OSError("no room")))
    assert web_cache.WEB_APP_UNKEPT_NOTICE.format(cache_dir=tmp_path / "web", reason="no room") in said(quiet=True)


def test_cache_cleanup_failure_is_propagated(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    (tmp_path / "web").mkdir()
    failure = OSError("cannot remove cache")
    monkeypatch.setattr("cellucid.web_cache._remove_web_cache_dir", mock.Mock(side_effect=failure))
    with pytest.raises(OSError) as raised:
        web_cache.clear_web_cache(cache_dir=tmp_path / "web")
    assert raised.value is failure
