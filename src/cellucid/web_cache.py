"""The web app a viewer of this package serves: one published build of it, kept on this computer.

The web app's address (https://app.cellucid.com) publishes, beside the app, the
list of the build's files (``cellucid-web-assets.json``: each path with its
SHA-256, length and media type). A start asks for that list, and fetches of the
build what the app needs with no network: the page and the files the build
itself names for it (``assets/offline-files.json``), compressed, over
connections that are kept. Every other file (a source map, the sources, a page
of its own) is fetched when a page asks for it, and kept then.

The folder (``get_web_cache_dir()``) holds:

- ``files/<sha256>``, or ``files/<sha256>.gz`` where the source sent it
  compressed: a file's bytes as they came, under the digest of its content. A
  name says what the bytes must be, so a file is written once, whole, whoever
  writes it, and every build shares the files that did not change.
- ``build.json``: the source, and the list of the build served and of the one
  before it, each by its digest. It is replaced last, in one move: a download
  cut short leaves the build that was there.

A server serves the build it started with to its end, whatever a later start
brings: it reads the files the app needs once, checks each against its digest,
and holds them (7 MB). cellucid-r keeps and serves the app the same way
(``web-cache.R``), and each reads what the other wrote.
"""

from __future__ import annotations

import contextlib
import dataclasses
import hashlib
import ipaddress
import json
import os
import re
import time
import uuid
import zlib
from collections.abc import Callable, Iterable, Iterator
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Any, NamedTuple, TypeVar
from urllib.parse import quote, unquote, urlsplit

from ._addresses import CELLUCID_WEB_URL
from ._contracts import Argument, ArgumentError, WebCacheError, _protected_directories
from ._file_versions import open_shared
from ._plural import plural
from ._server_base import (
    _remove_web_cache_dir,
    _require_web_cache_directory_or_missing,
    _web_cache_dir,
)

if TYPE_CHECKING:
    from concurrent.futures import ThreadPoolExecutor
    from http.client import HTTPConnection, HTTPResponse

_Asked = TypeVar("_Asked")

#: The list of a build's files, as its address publishes it.
WEB_INVENTORY_PATH = "cellucid-web-assets.json"
#: The build's own list of the files the app may need with no network.
WEB_OFFLINE_FILES_PATH = "assets/offline-files.json"

_RECORD = "build.json"
_FILES = "files"
_SHA256 = re.compile(r"[0-9a-f]{64}")
_KEPT_NAME = re.compile(r"([0-9a-f]{64})(\.gz)?")
#: A file still being written, by this package or the R package.
_PART_NAME = re.compile(r"\.[0-9a-f]+\.part")
_ASSET_PATH = re.compile(r"[A-Za-z0-9._-]+(?:/[A-Za-z0-9._-]+)*")
_MEDIA_TYPE = re.compile(
    r"[a-z0-9][a-z0-9!#$&^_.+-]*/[a-z0-9][a-z0-9!#$&^_.+-]*"
    r"(?:; [a-z0-9][a-z0-9!#$&^_.+-]*=[a-z0-9][a-z0-9!#$&^_.+-]*)*"
)
# RFC 6761 reserves this name for the loopback interface. IP literals are
# classified by the stdlib instead, which covers all of 127.0.0.0/8, ::1, and
# the IPv4-mapped forms.
_LOOPBACK_HOST_NAMES = frozenset({"localhost"})

#: Files read or asked for side by side. A browser asks a site for a hundred
#: at a time over one HTTP/2 connection; over connections that carry one file
#: at a time, twelve keep a line with some delay busy, and are few for a host.
_AT_ONCE = 12

#: The age at which a file no build names belongs to no start that runs: before,
#: another start may have fetched it, and not yet said which build it is of.
_ABANDONED_SECONDS = 24 * 3600

# What a start says of the web app, word for word as the R package says it
# (`web-cache.R`; `tests/test_r_python_parity_contract.py` compares the two):
# the kept build served because the source gave no whole one, a build served
# that the folder does not take, a line that stands still, why there is no app
# to serve (`cache`: what the folder holds; `then`: what to do about it), a
# source that has not published this package's app yet, and a file that is not
# here when a page asks for it.
WEB_APP_KEPT_NOTICE = "Could not get the web app from {source} ({reason}); serving the one kept here (build {build_id})."
WEB_APP_UNKEPT_NOTICE = (
    "The web app could not be kept in {cache_dir} ({reason}). It works in this viewer; "
    "each start downloads it again until that folder can be written to."
)
WEB_APP_WAITING = "Waiting for {source}: it has sent nothing for {seconds} seconds."
WEB_APP_SILENT = "it sent nothing for {seconds} seconds"
WEB_APP_UNAVAILABLE = "The Cellucid web app could not be downloaded from {source} ({reason}), and {cache}. {then}"
WEB_APP_NOT_PUBLISHED = (
    "The web app of Cellucid {version} is not published at {source} yet ({reason}). Try again in a few minutes."
)
WEB_APP_NOT_KEPT = "{cache_dir} holds no copy of it"
WEB_APP_PART_KEPT = "{cache_dir} holds {files} of its {all} files so far"
WEB_APP_SOME_KEPT = "{cache_dir} holds only a part of it"
WEB_APP_COPY_UNREADABLE = "the copy in {cache_dir} cannot be served ({problem})"
WEB_APP_GO_ON = "Start the viewer again: the download goes on from there."
WEB_APP_TRY_AGAIN = "Try again in a few minutes, or set web_cache_dir to a folder that holds a whole copy."
WEB_APP_CONNECT = "Connect to the internet once, or set web_cache_dir to a folder that holds a whole copy."
WEB_APP_FILE_MISSING = (
    "This file of the web app (build {build_id}) is not on this computer, and {source} did not send it "
    "({reason}): {path}. Start the viewer again to get the newest build."
)

#: What a source refuses with that publishes another build than this package's
#: whole one: a release puts the packages out some minutes before the site, and
#: a site that is being replaced may send its new list beside its old files.
_NOT_PUBLISHED_YET = frozenset({"web-inventory-older", "web-asset-missing", "web-asset-digest"})


def _is_loopback_host(hostname: str) -> bool:
    """Report whether a URL host unambiguously names this machine's loopback."""
    try:
        return ipaddress.ip_address(hostname).is_loopback
    except ValueError:
        return hostname in _LOOPBACK_HOST_NAMES


@dataclass(frozen=True)
class WebAsset:
    """One file of a build, as the build's list declares it."""

    path: str
    sha256: str
    bytes: int
    content_type: str


@dataclass(frozen=True)
class WebInventory:
    """The list of a build's files (``cellucid-web-assets.json``).

    ``viewer_protocol`` is the number of the viewer protocol the build's page
    speaks; None where the list says none, as those before it did.
    ``pages_without_isolation_headers`` names the pages a host serves without
    the cross-origin isolation headers
    (:data:`cellucid._server_base.ISOLATION_HEADERS`).
    """

    build_id: str
    viewer_protocol: int | None
    assets: dict[str, WebAsset]
    pages_without_isolation_headers: frozenset[str]


@dataclass(frozen=True)
class WebFile:
    """One file of the web app, its bytes as the source sent them (``gzipped``: compressed)."""

    asset: WebAsset
    data: bytes
    gzipped: bool

    def plain(self) -> bytes:
        """The file's content."""
        return _unzipped(self.data, self.asset.bytes) if self.gzipped else self.data

    def is_as_declared(self) -> bool:
        """Whether the bytes are the ones the build's list declares."""
        try:
            return hashlib.sha256(self.plain()).hexdigest() == self.asset.sha256
        except ValueError:
            return False


def _require_source_url(value: str) -> str:
    """The address the web app is published at, without a slash at its end."""
    if (
        not isinstance(value, str)
        or not value
        or value != value.strip()
        or any(character.isspace() for character in value)
    ):
        raise ArgumentError("argument-web-source-url", Argument("web_source_url"), " must be a non-empty URL without surrounding whitespace")
    value = value.rstrip("/")
    parsed = urlsplit(value)
    if parsed.scheme not in {"http", "https"} or not parsed.netloc:
        raise ArgumentError("argument-web-source-url", Argument("web_source_url"), " must be an absolute HTTP or HTTPS URL")
    if parsed.username is not None or parsed.password is not None:
        raise ArgumentError("argument-web-source-url", Argument("web_source_url"), " must not contain credentials")
    if parsed.query or parsed.fragment:
        raise ArgumentError("argument-web-source-url", Argument("web_source_url"), " must not contain a query or fragment")
    try:
        if parsed.hostname is None:
            raise ArgumentError("argument-web-source-url", Argument("web_source_url"), " must contain a hostname")
        _ = parsed.port
    except ValueError as error:
        raise ArgumentError("argument-web-source-url", Argument("web_source_url"), " contains an invalid host or port") from error
    # The inventory carrying every asset's SHA-256 is fetched from this same URL
    # and is not pinned to anything, so over plaintext HTTP an on-path attacker
    # rewrites the assets and rewrites the inventory hashes to match: per-asset
    # verification then confirms the attacker's own build, and those bytes are
    # executed as the application UI. HTTPS is therefore required for any host
    # reachable across a network. Loopback is exempt because the traffic never
    # leaves the machine -- there is no on-path position to occupy, and anyone
    # who can bind 127.0.0.1 already runs code as this user. That exemption is
    # what makes serving a locally built web app work, which is the documented
    # developer path (`--web-source-url http://127.0.0.1:4173`).
    hostname = parsed.hostname or ""
    if parsed.scheme == "http" and not _is_loopback_host(hostname):
        raise ArgumentError(
            "argument-web-source-url-plain-http",
            Argument("web_source_url"), " must use https; plaintext http is accepted only for a "
            f"loopback host (localhost, 127.0.0.0/8, ::1), not {hostname!r}"
        )
    return value


def _protected_cache_directories() -> frozenset[Path]:
    """Return every directory that must never be claimed as the web cache.

    This is the same set ``prepare()`` refuses as ``out_dir``, taken from the
    one place it is defined. Both guards protect the same thing -- a directory
    the caller keeps unrelated work in, or a filesystem landmark -- against the
    same kind of operation, so they must not be able to drift into disagreeing
    about which directories those are.

    ``_contracts`` holds nothing but standard-library rules, so importing it
    keeps this module on the CLI and server startup path that
    ``cellucid/__init__.py`` deliberately keeps free of numpy, pandas, scipy,
    and tqdm.
    """
    return _protected_directories()


def _require_dedicated_cache_dir(value: str | Path, argument: str) -> Path:
    """Require one dedicated cache directory that is safe to remove whole.

    ``clear_web_cache`` removes the named directory with every file it holds.
    A directory nobody set aside for the web app -- the filesystem root, the
    working directory, the home directory, or the directory holding every
    home -- is refused here, where the argument is first resolved and before
    any path is looked at, written or removed, so no web app is ever kept
    where clearing it would take a person's own files.

    A leading ``~`` and every symbolic link are resolved before the
    comparison, both on the whole path and on the parent alone, so neither an
    alias to a protected directory nor a symbolic link standing in for one is
    accepted as a cache directory. ``argument`` is what the caller's caller
    names it.
    """
    if not isinstance(value, str | os.PathLike):
        raise ArgumentError("argument-path", Argument(argument), " must be a native string or os.PathLike path.")
    cache_dir = Path(value)
    expanded = cache_dir.expanduser()
    resolved = expanded.resolve()
    protected = _protected_cache_directories()
    if (
        expanded.name in {"", ".."}
        or resolved.parent == resolved
        or resolved in protected
        or expanded.parent.resolve() / expanded.name in protected
    ):
        raise ArgumentError(
            "argument-cache-dir",
            Argument(argument), f" must name a dedicated web cache directory, not {resolved}. "
            "Clearing the cache removes the whole directory, so the filesystem root, "
            "the current working directory, the home directory, and the directory "
            "holding it are refused. Pass a child directory of your own, such as "
            "'./cellucid-web-cache'."
        )
    return expanded


def _require_cache_dir(value: str | Path | None, argument: str = "web_cache_dir") -> Path:
    # The default location is validated on the same terms as a caller's path:
    # every route to the destructive sinks passes through here, so this is the
    # one place the invariant has to hold.
    selected = _web_cache_dir() if value is None else value
    # The lexical absolute path is preserved deliberately: a cache reached
    # through a symlinked parent is removed at the name the caller gave, not
    # at the name the link resolves to.
    cache_dir = Path(os.path.abspath(_require_dedicated_cache_dir(selected, argument)))
    _require_web_cache_directory_or_missing(cache_dir)
    try:
        record = json.loads((cache_dir / _RECORD).read_bytes())
    except (OSError, ValueError, RecursionError):
        return cache_dir
    if not isinstance(record, dict) or not {"source_url", "inventory"} <= record.keys():
        raise ArgumentError(
            "argument-cache-dir",
            Argument(argument), f" must name a folder of the web app's own: {cache_dir / _RECORD} is another program's file."
        )
    return cache_dir


def _asset_path(value: Any) -> str:
    """The path of a file of the app: from the site's root, in the characters the build writes."""
    if not isinstance(value, str) or not _ASSET_PATH.fullmatch(value) or {".", ".."} & set(value.split("/")):
        raise WebCacheError("web-inventory-path", f"The list of the web app's files names a path that is none: {value!r}")
    return value


def _asset(raw: Any) -> WebAsset:
    record = raw if isinstance(raw, dict) else {}
    path, digest, size, kind = (record.get(key) for key in ("path", "sha256", "bytes", "content_type"))
    asset = WebAsset(path=_asset_path(path), sha256=digest, bytes=size, content_type=kind)  # type: ignore[arg-type]
    if (
        not isinstance(digest, str) or not _SHA256.fullmatch(digest)
        or type(size) is not int or size < 0
        or not isinstance(kind, str) or not _MEDIA_TYPE.fullmatch(kind)
    ):
        raise WebCacheError(
            "web-inventory-record", f"The list of the web app's files says no digest, length and media type for {asset.path}"
        )
    return asset


def parse_web_inventory(payload: bytes) -> WebInventory:
    """Read the list of a build's files.

    ``version`` alone says whether this package can read it. A field it does
    not know is left alone: the web app is published more often than a
    package is updated, so a list may say more than was known when this one
    was made.
    """
    try:
        raw = json.loads(payload)
    except (ValueError, RecursionError) as error:
        raise WebCacheError("web-inventory-json", "The list of the web app's files is no JSON") from error
    if not isinstance(raw, dict) or type(raw.get("version")) is not int:
        raise WebCacheError("web-inventory-record", "The list of the web app's files is no object with a version")
    if raw["version"] != 1:
        raise WebCacheError(
            "web-inventory-version",
            f"The list of the web app's files is of version {raw['version']}, and this Cellucid reads version 1: update the package"
        )
    build_id, listed, pages = (raw.get(key) for key in ("build_id", "assets", "pages_without_isolation_headers"))
    if not isinstance(build_id, str) or not build_id or not isinstance(listed, list) or not isinstance(pages, list):
        raise WebCacheError(
            "web-inventory-record",
            "The list of the web app's files must say build_id, assets and pages_without_isolation_headers"
        )
    assets = {asset.path: asset for asset in map(_asset, listed)}
    if len(assets) != len(listed):
        raise WebCacheError("web-inventory-path", "The list of the web app's files names a path twice")
    # Every other file is served under the headers, and a worker's script must
    # be: a script named here would stop every worker of a page.
    for page in pages:
        if not isinstance(page, str) or page not in assets or not assets[page].content_type.startswith("text/html"):
            raise WebCacheError(
                "web-inventory-pages",
                f"The list of the web app's files names a page without the isolation headers that is no page of it: {page!r}"
            )
    protocol = raw.get("viewer_protocol")
    return WebInventory(
        build_id=build_id, viewer_protocol=protocol if type(protocol) is int else None,
        assets=assets, pages_without_isolation_headers=frozenset(pages),
    )


def _served_inventory(payload: bytes) -> WebInventory:
    """The list of a build this package can serve: one whose page is not older
    than the package, and that says what the app needs. A page that is newer
    says so itself, and how to update the package."""
    from ._viewer_channel import PROTOCOL_SCHEMA

    inventory = parse_web_inventory(payload)
    if inventory.viewer_protocol is None or inventory.viewer_protocol < PROTOCOL_SCHEMA:
        raise WebCacheError("web-inventory-older", f"build {inventory.build_id} is older than this package")
    for path in ("index.html", WEB_OFFLINE_FILES_PATH):
        if path not in inventory.assets:
            raise WebCacheError("web-inventory-needs", f"The list of the web app's files does not hold {path}, which the app needs")
    return inventory


def _needed(inventory: WebInventory, offline_files: bytes) -> tuple[WebAsset, ...]:
    """The files the app needs with no network: the page, the build's list of
    them (``offline_files``, that list's content) and what the list names, each
    at an address that may name its bytes (``?v=``)."""
    try:
        addresses = json.loads(offline_files)
        paths = {address.partition("?")[0]: None for address in addresses}
        named = [inventory.assets[path] for path in {"index.html": None, WEB_OFFLINE_FILES_PATH: None, **paths}]
    except (ValueError, RecursionError, TypeError, AttributeError, KeyError) as error:
        raise WebCacheError(
            "web-inventory-needs", f"{WEB_OFFLINE_FILES_PATH} of the web app is no list of files of its build: {error!r}"
        ) from error
    return tuple(named)


def _unzipped(data: bytes, size: int | None = None) -> bytes:
    """What ``data`` unpacks to, of ``size`` bytes where that is known: no more is ever unpacked."""
    unpacker = zlib.decompressobj(31)  # a gzip header, and the largest window
    try:
        content = unpacker.decompress(data, 0 if size is None else size + 1)
    except zlib.error as error:
        raise WebCacheError("web-asset-digest", f"The bytes are not gzip: {error}") from error
    if not unpacker.eof or unpacker.unused_data or (size is not None and len(content) != size):
        raise WebCacheError("web-asset-digest", "The bytes unpack to another length than declared")
    return content


class _Answer(NamedTuple):
    """What the source answered: a file's bytes as they came, and the tag that names this version of it."""

    data: bytes
    gzipped: bool
    etag: str | None


class _Source:
    """The address the web app is published at, asked over connections that are
    kept, one file at a time each: a build is some hundred files, and a
    connection for each would spend most of a slow line's time on greetings.

    ``timeout`` is how many seconds a line may send nothing; ``say`` is given
    the one line that tells the person that it does. ``answered`` is whether
    the source ever sent anything, and ``begun`` the build it is fetched for.
    """

    def __init__(self, url: str, timeout: float, say: Callable[[str], None] | None = None) -> None:
        self.url = url
        self.answered = False
        self.begun: WebBuild | None = None
        self._timeout = timeout
        self._say = say
        #: The connections made, and those of them that carry nothing now.
        self._made: list[HTTPConnection] = []
        self._free: list[HTTPConnection] = []
        #: When something came last, or a round began.
        self._heard = time.monotonic()
        #: Whether the person was told that the line stands still.
        self._told = False
        #: The most bytes of each file that ever came, and whether this round brought more than the ones before.
        self._furthest: dict[str, int] = {}
        self._further = False

    def __enter__(self) -> _Source:
        return self

    def __exit__(self, *_: object) -> None:
        for connection in self._made:
            connection.close()

    def _connection(self) -> HTTPConnection:
        """A new connection: over the proxy the environment names (as
        ``urllib`` reads it), but for a source on this computer."""
        from http.client import HTTPConnection, HTTPSConnection

        address = urlsplit(self.url)
        host = address.hostname or ""
        if address.scheme == "http":
            made = HTTPConnection(host, address.port, timeout=self._timeout)
        else:
            from urllib.request import getproxies, proxy_bypass

            proxy = None if proxy_bypass(host) else getproxies().get("https")
            if proxy is None:
                made = HTTPSConnection(host, address.port, timeout=self._timeout)
            else:
                through = urlsplit(proxy if "://" in proxy else f"http://{proxy}")
                made = HTTPSConnection(through.hostname or "", through.port, timeout=self._timeout)
                made.set_tunnel(host, address.port, headers=_proxy_authorization(through.username, through.password))
        self._made.append(made)
        return made

    def _came(self, path: str, size: int) -> None:
        """``size`` bytes of the file at ``path`` are here."""
        self._heard, self._told, self.answered = time.monotonic(), False, True
        if size > self._furthest.get(path, 0):
            self._furthest[path], self._further = size, True

    def _received(self, path: str, response: HTTPResponse) -> bytes:
        """What ``response`` carries, each piece counted as it comes."""
        from http.client import IncompleteRead

        pieces: list[bytes] = []
        size = 0
        while response.length != 0 and (waiting := response.peek()):
            pieces.append(response.read(len(waiting)))
            size += len(pieces[-1])
            self._came(path, size)
        if response.length:
            raise IncompleteRead(b"".join(pieces), response.length)
        # Nothing is left: this ends the response, and its connection can carry the next.
        pieces.append(response.read())
        self._came(path, size)
        return b"".join(pieces)

    def each(self, paths: Iterable[str], ask: Callable[[str], _Asked]) -> Iterator[_Asked]:
        """``ask(path)`` of each path, side by side, each answer as it comes.

        A file is given up when its connection is cut, or sends nothing for
        ``timeout`` seconds; when the whole line does, every file is. What was
        given up is asked for again, over new connections, as long as each
        round brings something: a file, or more of one than the rounds before.
        So a line that comes back is used, however often it stands still, and
        a dead one, or one that is always cut at the same place, ends in the
        error it last had. What the source refuses is not asked for again.
        """
        from concurrent.futures import FIRST_COMPLETED, wait

        def one(path: str) -> _Asked:
            if time.monotonic() - self._heard >= self._timeout:
                raise self._silent()
            answer = ask(path)
            self._heard, self._further = time.monotonic(), True
            return answer

        left = list(paths)
        with _threads() as pool:
            while left:
                self._heard, self._further = time.monotonic(), False
                asked = {pool.submit(one, path): path for path in left}
                running, left, failure = set(asked), [], None
                while running:
                    done, running = wait(running, timeout=self._timeout / 15, return_when=FIRST_COMPLETED)
                    for ended in done:
                        failed = ended.exception()
                        if failed is None:
                            yield ended.result()
                        elif isinstance(failed, OSError):
                            left.append(asked[ended])
                            failure = failed
                        else:
                            raise failed
                    self._tell()
                if failure is not None:
                    if not self._further:
                        raise failure
                    while self._free:
                        self._free.pop().close()

    def _tell(self) -> None:
        """Say once of each standstill that the start waits, before anything is given up."""
        silent = self._timeout / 3
        if self._say is not None and not self._told and time.monotonic() - self._heard >= silent:
            self._told = True
            self._say(WEB_APP_WAITING.format(source=self.url, seconds=f"{silent:g}"))

    def _silent(self) -> TimeoutError:
        return TimeoutError(WEB_APP_SILENT.format(seconds=f"{self._timeout:g}"))

    def get(self, path: str, *, etag: str | None = None, listed: bool = False) -> _Answer | None:
        """The file at ``path``; None when it is still the version ``etag``
        names. ``listed``: the build's list names it, so it should be there."""
        from http.client import HTTPException

        target = f"{urlsplit(self.url).path}/{quote(path)}"
        headers = {"User-Agent": "cellucid-python/web-cache", "Accept-Encoding": "gzip"}
        if etag is not None:
            headers["If-None-Match"] = etag
        used = None
        with contextlib.suppress(IndexError):
            used = self._free.pop()
        while True:
            connection = used if used is not None else self._connection()
            try:
                connection.request("GET", target, headers=headers)
                response = connection.getresponse()
                data = self._received(path, response)
                break
            except (HTTPException, OSError) as error:
                connection.close()
                if isinstance(error, TimeoutError):
                    # Another connection may have had its last bytes a moment later. Whether it goes on or the
                    # line is silent is known then, and before that no next file is asked for.
                    heard = self._heard
                    while self._heard == heard and time.monotonic() - heard < self._timeout:
                        time.sleep(self._timeout / 300)
                    raise self._silent() from error
                if not isinstance(error, HTTPException | ConnectionError):
                    raise
                if used is None:
                    raise ConnectionError(f"the connection was cut: {error!r}") from error
                # A host closes a connection that was kept too long: once more, over a new one.
                used = None
        self._free.append(connection)
        if response.status == 304 and etag is not None:
            return None
        if response.status != 200:
            elsewhere = response.headers.get("Location")
            raise WebCacheError(
                "web-asset-missing" if listed and response.status == 404 else "web-response-status",
                f"{self.url}/{path} answered HTTP {response.status} {response.reason}"
                f"{'' if elsewhere is None else f' and leads to {elsewhere}'}"
            )
        encoding = (response.headers.get("Content-Encoding") or "identity").strip().lower()
        if encoding not in {"identity", "gzip"}:
            raise WebCacheError("web-response-encoding", f"{self.url}/{path} came in an encoding that was not asked for: {encoding}")
        return _Answer(data, encoding == "gzip", response.headers.get("ETag"))

    def file(self, asset: WebAsset) -> WebFile:
        """``asset`` from the source, its bytes the ones the build's list declares."""
        answer = self.get(asset.path, listed=True)
        assert answer is not None
        file = WebFile(asset, answer.data, answer.gzipped)
        if not file.is_as_declared():
            # A build that is being published, or an error page a proxy sends as the file.
            raise WebCacheError(
                "web-asset-digest", f"{self.url} sent other bytes for {asset.path} than its list of files declares"
            )
        return file


def _proxy_authorization(user: str | None, password: str | None) -> dict[str, str]:
    if user is None:
        return {}
    from base64 import b64encode

    secret = b64encode(f"{unquote(user)}:{unquote(password or '')}".encode()).decode("ascii")
    return {"Proxy-Authorization": f"Basic {secret}"}


def _kept_name(sha256: str, gzipped: bool) -> str:
    return f"{sha256}.gz" if gzipped else sha256


def _stored(cache_dir: Path, asset: WebAsset) -> WebFile | None:
    """``asset`` as the folder keeps it; None when it does not, has other bytes
    under its name, or keeps it from this account."""
    for gzipped in (True, False):
        try:
            with open_shared(cache_dir / _FILES / _kept_name(asset.sha256, gzipped)) as opened:
                file = WebFile(asset, opened.readall(), gzipped)
        except OSError:
            continue
        if file.is_as_declared():
            return file
    return None


def _write_whole(target: Path, data: bytes) -> bool:
    """Write ``target`` in one move: whoever reads it finds all of it, or what
    was there. Windows moves no file over one that is being read, so False
    says it was not replaced."""
    target.parent.mkdir(parents=True, exist_ok=True)
    partial = target.with_name(f".{uuid.uuid4().hex}.part")
    try:
        partial.write_bytes(data)
        os.replace(partial, target)
    except PermissionError:
        if partial.is_file() and target.is_file():
            return False
        raise
    finally:
        with contextlib.suppress(OSError):
            partial.unlink()
    return True


@dataclass(frozen=True, repr=False)
class WebBuild:
    """One build of the web app, as a server serves it.

    ``unreachable`` is why the source gave no whole build of its own when this
    one, kept from before, is served instead; else None. ``unkept`` is why the
    folder does not take what was fetched: the build is served from memory, and
    the next start fetches it again; else None. ``downloaded_files`` and
    ``downloaded_bytes`` are what this start fetched, as it came over the
    network.
    """

    cache_dir: Path
    source_url: str
    inventory: WebInventory
    needed: tuple[WebAsset, ...]
    timeout: float
    unreachable: str | None = None
    downloaded_files: int = 0
    downloaded_bytes: int = 0
    #: What this build holds, by digest: the bytes as they came, checked, and whether they are gzip.
    _held: dict[str, tuple[bytes, bool]] = field(default_factory=dict, compare=False)
    #: Why a file could not be written, of each that could not.
    _unwritten: list[str] = field(default_factory=list, compare=False)

    def __repr__(self) -> str:
        told = ("build_id", "cache_dir", "source_url", "unreachable", "unkept", "downloaded_files", "downloaded_bytes")
        return f"WebBuild({', '.join(f'{name}={getattr(self, name)!r}' for name in told)})"

    @property
    def build_id(self) -> str:
        return self.inventory.build_id

    @property
    def unkept(self) -> str | None:
        return self._unwritten[0] if self._unwritten else None

    def file(self, path: str) -> WebFile | None:
        """The file of the app at ``path``: from what this build holds, else
        from the folder, else from the source. None for a path the build does
        not have."""
        asset = self.inventory.assets.get(path)
        if asset is None:
            return None
        held = self.held(asset)
        if held is not None:
            return held
        try:
            if self.unreachable is not None:
                raise ConnectionError(self.unreachable)
            with _Source(self.source_url, self.timeout) as source:
                [file] = source.each([path], lambda _: source.file(asset))
        except (OSError, ValueError) as error:
            raise WebCacheError(
                "web-file-missing",
                WEB_APP_FILE_MISSING.format(build_id=self.build_id, source=self.source_url, reason=error, path=path),
            ) from error
        self.keep(file)
        return file

    def held(self, asset: WebAsset) -> WebFile | None:
        """``asset`` from what this build holds or the folder keeps; None when
        neither does, or the folder has other bytes under its name."""
        here = self._held.get(asset.sha256)
        if here is not None:
            return WebFile(asset, *here)
        file = _stored(self.cache_dir, asset)
        if file is not None:
            self._held[asset.sha256] = (file.data, file.gzipped)
        return file

    def keep(self, file: WebFile) -> None:
        """Hold ``file``, and put it in the folder under its digest. One that
        is there and being read has the same bytes."""
        self._held[file.asset.sha256] = (file.data, file.gzipped)
        self.write(f"{_FILES}/{_kept_name(file.asset.sha256, file.gzipped)}", file.data)

    def write(self, name: str, data: bytes) -> bool:
        """Write a file of the folder; False when it was not. A folder that
        cannot be written to stops no start: the build is served from memory."""
        try:
            return _write_whole(self.cache_dir / name, data)
        except OSError as error:
            self._unwritten.append(error.strerror or str(error))
            return False

    def missing(self) -> list[WebAsset]:
        """The needed files the folder does not hold whole, the largest first;
        every other one is read, checked and held."""
        with _threads() as pool:
            found = pool.map(self.held, self.needed)
            lost = [asset for asset, file in zip(self.needed, found, strict=True) if file is None]
        return sorted(lost, key=lambda asset: -asset.bytes)


@contextlib.contextmanager
def _threads() -> Iterator[ThreadPoolExecutor]:
    """Threads that read or fetch files side by side; a failure stops what has not started."""
    from concurrent.futures import ThreadPoolExecutor

    pool = ThreadPoolExecutor(max_workers=_AT_ONCE, thread_name_prefix="cellucid-web-app")
    try:
        yield pool
    finally:
        pool.shutdown(wait=True, cancel_futures=True)


class _Kept(NamedTuple):
    """What ``build.json`` says: the source, the digest of the build's list of
    files, the tag the source gave that list, and the list of the build before."""

    source_url: str
    inventory: str
    etag: str | None
    previous: str | None


def _read_record(cache_dir: Path) -> _Kept | None:
    """What the folder says it holds; None when it holds no web app."""
    place = cache_dir / _RECORD
    try:
        raw = json.loads(place.read_bytes())
    except FileNotFoundError:
        return None
    except (ValueError, RecursionError) as error:
        raise WebCacheError("web-cache-record", f"{place} is no JSON") from error
    digests = _SHA256.fullmatch
    if (
        not isinstance(raw, dict) or raw.get("version") != 1
        or not isinstance(raw.get("source_url"), str)
        or not isinstance(raw.get("inventory"), str) or not digests(raw["inventory"])
        or not isinstance(raw.get("etag"), str | None)
        or not (raw.get("previous") is None or (isinstance(raw["previous"], str) and digests(raw["previous"])))
    ):
        raise WebCacheError("web-cache-record", f"{place} does not say which build of the web app is kept")
    return _Kept(raw["source_url"], raw["inventory"], raw.get("etag"), raw.get("previous"))


def _record_text(kept: _Kept) -> bytes:
    return json.dumps({"version": 1, **kept._asdict()}, indent=1).encode()


def _listing(sha256: str, content: bytes = b"") -> WebFile:
    """A build's list of files as a file of its own, which no list declares: kept as it reads."""
    return WebFile(WebAsset(WEB_INVENTORY_PATH, sha256, len(content), "application/json; charset=utf-8"), content, gzipped=False)


def _kept_build(cache_dir: Path, kept: _Kept, timeout: float) -> WebBuild:
    """The build ``kept`` names, all of its needed files in the folder."""
    build = WebBuild(cache_dir, kept.source_url, WebInventory("", None, {}, frozenset()), (), timeout)
    listed = _stored(cache_dir, _listing(kept.inventory).asset)
    if listed is None:
        raise WebCacheError("web-cache-files", f"{cache_dir} has lost the list of the web app's files")
    build = dataclasses.replace(build, inventory=_served_inventory(listed.plain()))
    needs = build.held(build.inventory.assets[WEB_OFFLINE_FILES_PATH])
    if needs is not None:
        build = dataclasses.replace(build, needed=_needed(build.inventory, needs.plain()))
    lost = [WEB_OFFLINE_FILES_PATH] if needs is None else [asset.path for asset in build.missing()]
    if lost:
        raise WebCacheError("web-cache-files", f"{cache_dir} has lost {len(lost)} {plural(len(lost), 'file')} of the web app, {lost[0]} among them")
    return build


def _sweep(cache_dir: Path, kept: _Kept, build: WebBuild) -> None:
    """Remove the files a day old that neither the build served nor the one
    before it names (a server that still runs may serve the latter), and what a
    download cut short left. A younger one may be of a start that runs."""
    named = {kept.inventory, kept.previous, *(asset.sha256 for asset in build.inventory.assets.values())}
    if kept.previous is not None:
        before = _stored(cache_dir, _listing(kept.previous).asset)
        if before is not None:
            named.update(asset.sha256 for asset in parse_web_inventory(before.plain()).assets.values())
    old = time.time() - _ABANDONED_SECONDS
    with os.scandir(cache_dir / _FILES) as entries:
        for entry in entries:
            match = _KEPT_NAME.fullmatch(entry.name)
            # Another start may have removed it already, and Windows removes
            # none that is being read: the next new build does.
            with contextlib.suppress(OSError):
                if (match[1] not in named if match else _PART_NAME.fullmatch(entry.name)) and entry.stat().st_mtime < old:
                    os.unlink(entry.path)


def _say_beside_progress(line: str) -> None:
    """Print ``line`` above the progress bar, which stays where it is."""
    from tqdm.auto import tqdm

    from ._console import console_print

    with tqdm.external_write_mode():
        console_print("      " + line)


@contextlib.contextmanager
def _progress(files: list[WebAsset], shown: bool) -> Iterator[Any]:
    if not shown or not files:
        yield lambda size: None
        return
    from tqdm.auto import tqdm

    with tqdm(total=sum(asset.bytes for asset in files), desc="Cellucid web app", unit="B", unit_scale=True) as bar:
        yield bar.update


def _published_build(
    source: _Source, cache_dir: Path, held: WebBuild | None, record: _Kept | None, *, timeout: float, show_progress: bool
) -> WebBuild:
    """The build ``source`` publishes now, its needed files in the folder:
    ``held``, kept from before, when it is that build."""
    etag = record.etag if held is not None and record is not None else None
    [answer] = source.each([WEB_INVENTORY_PATH], lambda path: source.get(path, etag=etag))
    if answer is None:
        assert held is not None
        return held
    content = _unzipped(answer.data) if answer.gzipped else answer.data
    digest = hashlib.sha256(content).hexdigest()
    previous = None if record is None else record.previous if record.inventory == digest else record.inventory
    kept = _Kept(source.url, digest, answer.etag, previous)
    if held is not None and record is not None and record.inventory == digest:
        # Every file of it is there: a folder that takes no new tag for the list only has the list sent again.
        with contextlib.suppress(OSError):
            _write_whole(cache_dir / _RECORD, _record_text(kept))
        return held
    build = WebBuild(cache_dir, source.url, _served_inventory(content), (), timeout)
    build.write(f"{_FILES}/{digest}", content)
    fetched: list[int] = [len(answer.data)]

    def fetch(path: str) -> WebFile:
        file = source.file(build.inventory.assets[path])
        build.keep(file)
        fetched.append(len(file.data))
        return file

    offline = build.held(build.inventory.assets[WEB_OFFLINE_FILES_PATH])
    if offline is None:
        [offline] = source.each([WEB_OFFLINE_FILES_PATH], fetch)
    build = source.begun = dataclasses.replace(build, needed=_needed(build.inventory, offline.plain()))
    missing = build.missing()
    with _progress(missing, show_progress) as advance:
        for file in source.each([asset.path for asset in missing], fetch):
            advance(file.asset.bytes)
    # The record names a build whose files are all in the folder. One that
    # another start reads (Windows) is written by the next start.
    if build.unkept is None and build.write(_RECORD, _record_text(kept)):
        # The list of the build before may be one this package cannot read.
        with contextlib.suppress(OSError, WebCacheError):
            _sweep(cache_dir, kept, build)
    return dataclasses.replace(build, downloaded_files=len(fetched), downloaded_bytes=sum(fetched))


def _kept_so_far(cache_dir: Path, source: _Source) -> str | None:
    """What the folder holds of the app after a download that did not end; None for nothing."""
    begun = source.begun
    if begun is not None:
        here = 0 if begun.unkept is not None else len(begun.needed) - len(begun.missing())
        return WEB_APP_PART_KEPT.format(cache_dir=cache_dir, files=here, all=len(begun.needed)) if here else None
    with contextlib.suppress(OSError):
        if any(_KEPT_NAME.fullmatch(name) for name in os.listdir(cache_dir / _FILES)):
            return WEB_APP_SOME_KEPT.format(cache_dir=cache_dir)
    return None


def get_web_cache_dir() -> Path:
    """Return this user's default web cache directory (it may not exist yet).

    ``~/.cache/cellucid/web`` on Linux (``$XDG_CACHE_HOME`` when set),
    ``~/Library/Caches/cellucid/web`` on macOS and
    ``%LOCALAPPDATA%\\cellucid\\web`` on Windows: each user of a shared
    machine has their own. Pass ``web_cache_dir=`` to a viewer or server to
    use another directory.
    """
    return _web_cache_dir()


def clear_web_cache(*, cache_dir: str | Path | None = None) -> Path:
    """Delete the web app kept on this computer; the next viewer fetches it again.

    ``cache_dir`` must name a directory dedicated to the web app, because the
    whole directory is removed. The filesystem root, the current working
    directory, the home directory, and the directory holding every home are
    refused before anything is inspected or removed, whether they are named
    directly, through ``~``, or through a symbolic link.

    Parameters
    ----------
    cache_dir : str or Path, optional
        The cache directory to remove; :func:`get_web_cache_dir` when None.

    Returns
    -------
    Path
        The absolute path of the directory removed (or already absent).
    """
    resolved = _require_cache_dir(cache_dir, "cache_dir")
    _remove_web_cache_dir(resolved)
    return resolved


def ensure_web_ui_cached(
    *,
    cache_dir: str | Path | None = None,
    source_url: str = CELLUCID_WEB_URL,
    force: bool = True,
    show_progress: bool = True,
    timeout: float = 15.0,
) -> WebBuild:
    """The web app to serve: the build ``source_url`` publishes now.

    The files the app needs with no network are in ``cache_dir`` once this
    returns; what was there already is not fetched again. When the source gives
    no whole build (no network, a build that is being published), the one kept
    from it is served, and :attr:`WebBuild.unreachable` says why
    (``WEB_APP_KEPT_NOTICE`` is what a server prints). With no build to serve,
    the :class:`~cellucid.WebCacheError` says what is missing and how to get it. Its
    ``code`` is ``"web-app-not-published"`` in the minutes after a release in
    which the site still has the app of the one before: try again then.

    A file that got nothing for ``timeout`` seconds is given up and asked for
    again, as long as anything comes: a line that stands still and comes back is
    used, and one that stays silent ends the start. ``show_progress`` says when a
    start waits. What came is kept, and the next start goes on from there.

    A folder that cannot be written to stops no start: the build is served from
    memory, and :attr:`WebBuild.unkept` says why (``WEB_APP_UNKEPT_NOTICE``).
    ``force=False`` asks the source for nothing: the kept build, or the error
    that says why there is none.

    ``cache_dir`` must name a directory dedicated to the web app: the
    directories :func:`clear_web_cache` refuses are refused here too.
    """
    if type(force) is not bool:
        raise ArgumentError("argument-flag", "force must be a boolean")
    if type(show_progress) is not bool:
        raise ArgumentError("argument-flag", "show_progress must be a boolean")
    source = _require_source_url(source_url)
    folder = _require_cache_dir(cache_dir)
    if not isinstance(timeout, int | float) or isinstance(timeout, bool) or timeout <= 0:
        raise ArgumentError("argument-timeout", "timeout must be a positive number")

    record: _Kept | None = None
    held: WebBuild | None = None
    problem: Exception | None = None
    try:
        record = _read_record(folder)
        if record is None:
            raise WebCacheError("web-cache-missing", WEB_APP_NOT_KEPT.format(cache_dir=folder))
        if record.source_url != source:
            raise WebCacheError("web-cache-source-other", f"it came from {record.source_url}, not from {source}")
        held = _kept_build(folder, record, timeout)
    except (OSError, ValueError) as error:
        problem = error
    if not force:
        if held is None:
            assert problem is not None
            raise problem
        return held
    asked = _Source(source, timeout, _say_beside_progress if show_progress else None)
    try:
        with asked:
            return _published_build(asked, folder, held, record, timeout=timeout, show_progress=show_progress)
    except (OSError, ValueError) as error:
        reason = str(error) or type(error).__name__
        if held is not None:
            return dataclasses.replace(held, unreachable=reason)
        if isinstance(error, WebCacheError) and error.code in _NOT_PUBLISHED_YET:
            from . import __version__

            raise WebCacheError(
                "web-app-not-published", WEB_APP_NOT_PUBLISHED.format(version=__version__, source=source, reason=reason)
            ) from error
        part = _kept_so_far(folder, asked) if record is None or asked.begun is not None else None
        cache = part or (
            WEB_APP_NOT_KEPT.format(cache_dir=folder)
            if record is None
            else WEB_APP_COPY_UNREADABLE.format(cache_dir=folder, problem=problem)
        )
        then = WEB_APP_CONNECT if not asked.answered else WEB_APP_TRY_AGAIN if part is None else WEB_APP_GO_ON
        said = WEB_APP_UNAVAILABLE.format(source=source, reason=reason, cache=cache, then="")
        before, *named = re.split("(web_cache_dir)", then)
        raise WebCacheError("web-app-unavailable", said + before, *(Argument(text) if text == "web_cache_dir" else text for text in named)) from error
